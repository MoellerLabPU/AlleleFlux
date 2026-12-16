"""The allele-frequency cache as the single per-site source after QC."""

import os

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from alleleflux.scripts.analysis.allele_frequency._allele_freq_common import (
    empty_cache_table,
)
from alleleflux.scripts.utilities.cache_io import (
    cache_path,
    cache_samples,
    load_cache_sites,
)
from tests.text_columns import is_plain_text

COLS = [
    "contig",
    "position",
    "gene_id",
    "ref_base",
    "total_coverage",
    "A",
    "C",
    "G",
    "T",
    "sample_id",
    "group",
    "subjectID",
    "replicate",
    "A_frequency",
    "T_frequency",
    "G_frequency",
    "C_frequency",
    "time",
]


def _frame(rows, timepoint):
    """rows: (contig, position, sample, group, subject, A, C, G, T); frequencies derived,
    ref_base fixed at "A" (the cache stores the reference base, dictionary-encoded)."""
    recs = []
    for contig, pos, sample, group, subject, a, c, g, t in rows:
        tot = a + c + g + t
        recs.append(
            dict(
                contig=contig,
                position=pos,
                ref_base="A",
                gene_id="g1",
                total_coverage=tot,
                A=a,
                C=c,
                G=g,
                T=t,
                sample_id=sample,
                group=group,
                subjectID=subject,
                replicate=subject,
                A_frequency=a / tot,
                T_frequency=t / tot,
                G_frequency=g / tot,
                C_frequency=c / tot,
                time=timepoint,
            )
        )
    df = pd.DataFrame(recs, columns=COLS)
    for col in ("sample_id", "group", "subjectID", "replicate", "ref_base"):
        df[col] = df[col].astype("category")  # as the cache writer stores them
    return df


def write_cache(cache_dir, mag, timepoint, rows):
    """One cache file written like the pipeline does (one row group per call)."""
    path = cache_path(cache_dir, mag, timepoint)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    _frame(rows, timepoint).to_parquet(path, index=False)
    return path


def write_cache_in_batches(cache_dir, mag, timepoint, batches):
    """Several row groups with their own dictionaries, as the streaming writer produces."""
    path = cache_path(cache_dir, mag, timepoint)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    writer = None
    for rows in batches:
        table = pa.Table.from_pandas(_frame(rows, timepoint), preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(path, table.schema, use_dictionary=True)
        writer.write_table(table)
    writer.close()
    return path


@pytest.fixture
def cache(tmp_path):
    d = str(tmp_path / "allele_freq_cache")
    write_cache(
        d,
        "MAG_A",
        "pre",
        [
            ("c1", 1, "s1_pre", "20", "m1", 25, 0, 5, 0),
            ("c1", 2, "s1_pre", "20", "m1", 30, 0, 0, 0),
            ("c1", 1, "s2_pre", "20", "m2", 30, 0, 0, 0),
        ],
    )
    write_cache(d, "MAG_A", "end", [("c1", 1, "s1_end", "20", "m1", 6, 0, 24, 0)])
    return d


def test_cache_path_layout():
    assert (
        cache_path("/x", "MAG_A", "pre") == "/x/pre/MAG_A_pre_allele_frequency.parquet"
    )


def test_sites_and_timepoints_are_filtered(cache):
    sites = pd.DataFrame({"contig": ["c1"], "position": [1]})
    got = load_cache_sites(cache, "MAG_A", ["pre", "end"], sites=sites)
    assert sorted(zip(got["sample_id"], got["timepoint"])) == [
        ("s1_end", "end"),
        ("s1_pre", "pre"),
        ("s2_pre", "pre"),
    ]
    assert set(got["position"]) == {1}
    assert (
        is_plain_text(got["sample_id"]) and got["group"].tolist()[0] == "20"
    )  # labels as str


def test_sample_filter_and_column_projection(cache):
    got = load_cache_sites(
        cache, "MAG_A", ["pre"], sample_ids=["s2_pre"], columns=["A", "total_coverage"]
    )
    assert got["sample_id"].tolist() == ["s2_pre"]
    assert set(got.columns) == {
        "contig",
        "position",
        "sample_id",
        "timepoint",
        "A",
        "total_coverage",
    }


def test_no_sites_means_every_position(cache):
    got = load_cache_sites(cache, "MAG_A", ["pre"])
    assert len(got) == 3


def test_missing_cache_file_raises(cache):
    with pytest.raises(FileNotFoundError, match="MAG_B_pre_allele_frequency.parquet"):
        load_cache_sites(cache, "MAG_B", ["pre"])


def test_nothing_matches_gives_an_empty_frame_with_keys(cache):
    got = load_cache_sites(
        cache, "MAG_A", ["pre"], sites=pd.DataFrame({"contig": ["c9"], "position": [1]})
    )
    assert len(got) == 0 and {"contig", "position", "sample_id", "timepoint"} <= set(
        got.columns
    )


def test_cache_samples_is_the_qc_passing_roster(cache):
    assert cache_samples(cache, "MAG_A", "pre") == ["s1_pre", "s2_pre"]


def test_batches_are_filtered_independently(tmp_path):
    """Row groups carry their own dictionaries; both samples must come back as plain strings."""
    d = str(tmp_path / "allele_freq_cache")
    write_cache_in_batches(
        d,
        "MAG_A",
        "pre",
        [
            [("c1", 1, "s1_pre", "20", "m1", 10, 0, 0, 0)],
            [("c1", 1, "s2_pre", "40", "m2", 0, 0, 10, 0)],
        ],
    )
    got = load_cache_sites(
        d, "MAG_A", ["pre"], sites=pd.DataFrame({"contig": ["c1"], "position": [1]})
    )
    assert sorted(got["sample_id"]) == ["s1_pre", "s2_pre"] and sorted(
        got["group"]
    ) == ["20", "40"]
    assert cache_samples(d, "MAG_A", "pre") == ["s1_pre", "s2_pre"]


def test_zero_row_cache_has_no_samples_and_no_sites(cache):
    """A genome with no QC-passing sample at a timepoint gets a cache with the
    normal columns and zero rows (``alleleflux-cache-allele-freq
    --allow_empty``).  The readers see a timepoint with nobody in it: no
    sample, no row, and the other timepoints are read as usual."""
    path = cache_path(cache, "MAG_A", "mid")
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pq.write_table(empty_cache_table("longitudinal"), path)

    assert cache_samples(cache, "MAG_A", "mid") == []
    alone = load_cache_sites(cache, "MAG_A", ["mid"])
    assert len(alone) == 0 and {"contig", "position", "sample_id", "timepoint"} <= set(
        alone.columns
    )
    # Filters are applied to an empty file without tripping over it.
    filtered = load_cache_sites(
        cache,
        "MAG_A",
        ["mid"],
        sites=pd.DataFrame({"contig": ["c1"], "position": [1]}),
        sample_ids=["s1_pre"],
        columns=["A"],
    )
    assert len(filtered) == 0
    # Next to populated timepoints it adds nothing.
    with_mid = load_cache_sites(cache, "MAG_A", ["pre", "mid", "end"])
    without = load_cache_sites(cache, "MAG_A", ["pre", "end"])
    pd.testing.assert_frame_equal(with_mid, without)


# ---------------------------------------------------------------------------
# Site matching with integers, and several readings of one pass
# ---------------------------------------------------------------------------

import numpy as np

from alleleflux.scripts.utilities import cache_io
from alleleflux.scripts.utilities.cache_io import (
    SiteMatcher,
    iter_cache_batches,
    iter_cache_views,
)


def _key_batch(contigs, positions, as_dictionary=False, position_type=pa.int32()):
    """A record batch with the two site columns, contig stored either way."""
    contig = pa.array(contigs, type=pa.string())
    if as_dictionary:
        contig = contig.dictionary_encode()
    return pa.record_batch(
        {"contig": contig, "position": pa.array(positions, type=position_type)}
    )


def _sites(pairs):
    return pd.DataFrame(pairs, columns=["contig", "position"])


class TestSiteMatcher:
    """ "Is this row at one of the wanted sites?" answered for a whole batch
    with integer comparisons.  The answer must be exactly the row-by-row one:
    the pair (contig, position) is among the wanted pairs."""

    @pytest.mark.parametrize("as_dictionary", [False, True])
    def test_agrees_with_a_row_by_row_lookup_on_random_rows(self, as_dictionary):
        names = ["c1", "c2", "c10", "7", "long_contig_name_3"]
        matched = 0
        for seed in range(25):
            rng = np.random.default_rng(seed)
            contigs = rng.choice(names, size=400).tolist()
            positions = rng.integers(0, 60, size=400).tolist()
            # wanted: 40 random pairs, some on a contig the batch never shows
            wanted = {
                (str(rng.choice(names + ["absent"])), int(rng.integers(0, 60)))
                for _ in range(40)
            }
            got = SiteMatcher(_sites(sorted(wanted))).mask(
                _key_batch(contigs, positions, as_dictionary)
            )
            expected = [(c, p) in wanted for c, p in zip(contigs, positions)]
            assert got.dtype == bool and got.tolist() == expected
            matched += sum(expected)
        assert matched > 100  # the comparison is not vacuous

    def test_the_same_position_on_another_contig_is_not_a_match(self):
        got = SiteMatcher(_sites([("c1", 5)])).mask(
            _key_batch(["c1", "c2", "c1"], [5, 5, 6])
        )
        assert got.tolist() == [True, False, False]

    def test_contig_names_compare_as_text(self):
        """A sites table whose contig column was read as numbers still finds
        the cache's text contig "7" (labels are compared as text everywhere)."""
        got = SiteMatcher(_sites([(7, 3)])).mask(_key_batch(["7", "70"], [3, 3]))
        assert got.tolist() == [True, False]

    def test_positions_far_apart_do_not_collide(self):
        """One wanted position is 0, another a million million: packing the
        pair into one number must not make (c2, 0) look like a wanted site."""
        big = 10**12
        matcher = SiteMatcher(_sites([("c1", 0), ("c2", big)]))
        batch = _key_batch(
            ["c1", "c2", "c1", "c2", "c1"],
            [0, 0, big, big, 5],
            position_type=pa.int64(),
        )
        assert matcher.mask(batch).tolist() == [True, False, False, True, False]

    def test_no_wanted_site_matches_nothing(self):
        matcher = SiteMatcher(_sites([]))
        assert matcher.mask(_key_batch(["c1"], [1])).tolist() == [False]
        assert matcher.n_sites == 0

    def test_an_empty_batch_gives_an_empty_mask(self):
        got = SiteMatcher(_sites([("c1", 1)])).mask(_key_batch([], []))
        assert got.tolist() == []

    def test_a_row_without_a_position_raises(self):
        """The cache writer never leaves a position blank; a blank one would
        silently turn into a number, so it stops the read."""
        with pytest.raises(ValueError, match="position"):
            SiteMatcher(_sites([("c1", 1)])).mask(_key_batch(["c1", "c1"], [1, None]))


@pytest.fixture
def three_sample_cache(tmp_path):
    """One file, one row group per sample (as the cache writer makes them)."""
    d = str(tmp_path / "allele_freq_cache")
    write_cache_in_batches(
        d,
        "MAG_A",
        "pre",
        [
            [("c1", p, "s1_pre", "20", "m1", 10 + p, 0, 0, 0) for p in (1, 2, 3, 4)],
            [("c1", p, "s2_pre", "40", "m2", 0, 0, 20 + p, 0) for p in (1, 2, 3)],
            [("c1", p, "s3_pre", "40", "m3", 30 + p, 0, 0, 1) for p in (2, 4)],
        ],
    )
    return d


def _count_opens(monkeypatch):
    """Record every cache file that is opened from here on."""
    opened = []
    real_open = cache_io._open

    def counting_open(cache_dir, mag_id, timepoint):
        opened.append((mag_id, timepoint))
        return real_open(cache_dir, mag_id, timepoint)

    monkeypatch.setattr(cache_io, "_open", counting_open)
    return opened


class TestSeveralReadingsOfOnePass:
    """A caller that needs two different slices of one cache file (every row
    of some samples AND the rows at some sites) gets both from ONE read."""

    def test_one_pass_gives_what_two_separate_reads_give(
        self, three_sample_cache, monkeypatch
    ):
        d = three_sample_cache
        sites = _sites([("c1", 2), ("c1", 4)])
        views = {
            "coverage": dict(
                sample_ids=["s1_pre", "s3_pre"], columns=["total_coverage"]
            ),
            "candidates": dict(sites=sites, columns=["A", "G", "group"]),
        }
        # the two separate reads, before the opens are counted
        expected = {
            "coverage": load_cache_sites(
                d,
                "MAG_A",
                ["pre"],
                sample_ids=["s1_pre", "s3_pre"],
                columns=["total_coverage"],
            ),
            "candidates": load_cache_sites(
                d, "MAG_A", ["pre"], sites=sites, columns=["A", "G", "group"]
            ),
        }
        opened = _count_opens(monkeypatch)
        per_batch = list(iter_cache_views(d, "MAG_A", "pre", views))
        assert opened == [("MAG_A", "pre")]  # the file was opened once
        for name in views:
            got = pd.concat(
                [got[name] for got in per_batch if name in got], ignore_index=True
            )
            pd.testing.assert_frame_equal(got, expected[name])
        # 6 rows of two samples; 5 rows at the two sites over three samples
        assert len(expected["coverage"]) == 6 and len(expected["candidates"]) == 5

    def test_a_reading_with_no_row_in_a_batch_is_left_out(self, three_sample_cache):
        """Sample s2 has no row at position 4, and is not a coverage sample:
        its batch yields nothing at all; no empty frame is handed out."""
        views = {
            "coverage": dict(sample_ids=["s1_pre"], columns=["total_coverage"]),
            "candidates": dict(sites=_sites([("c1", 4)]), columns=["A"]),
        }
        per_batch = list(iter_cache_views(three_sample_cache, "MAG_A", "pre", views))
        assert [sorted(got) for got in per_batch] == [
            ["candidates", "coverage"],  # s1: a coverage sample with a row at 4
            ["candidates"],  # s3: a row at 4 only
        ]
        assert all(len(frame) > 0 for got in per_batch for frame in got.values())

    def test_no_wanted_site_reads_nothing(self, three_sample_cache, monkeypatch):
        """An empty list of sites cannot match any row, so the file's rows are
        not read at all (a large cache file takes minutes to decode)."""

        class NeverRead:
            def iter_batches(self, *args, **kwargs):
                raise AssertionError("the rows were read although no site is wanted")

        real_open = cache_io._open

        def open_but_refuse_to_read(cache_dir, mag_id, timepoint):
            real_open(cache_dir, mag_id, timepoint)  # a missing file still raises
            return NeverRead()

        monkeypatch.setattr(cache_io, "_open", open_but_refuse_to_read)
        assert (
            list(
                iter_cache_batches(three_sample_cache, "MAG_A", "pre", sites=_sites([]))
            )
            == []
        )

    def test_no_wanted_site_still_needs_the_file(self, three_sample_cache):
        """...but a missing cache file is an error all the same: the caller
        was promised a cache at every timepoint it names."""
        with pytest.raises(FileNotFoundError, match="MAG_B_pre_allele_frequency"):
            list(
                iter_cache_batches(three_sample_cache, "MAG_B", "pre", sites=_sites([]))
            )


class TestSiteRows:
    """ "WHICH wanted site is this row at?": the row number of the site in the
    frame the matcher was made from, or -1.  The storing side of a reader uses
    it to file a row under its site without building text per row."""

    @pytest.mark.parametrize("as_category", [False, True])
    def test_agrees_with_a_row_by_row_lookup_on_random_rows(self, as_category):
        names = ["c1", "c2", "c10", "7", "long_contig_name_3"]
        found = 0
        for seed in range(25):
            rng = np.random.default_rng(seed)
            contigs = rng.choice(names, size=400)
            positions = rng.integers(0, 60, size=400)
            wanted = sorted(
                {
                    (str(rng.choice(names + ["absent"])), int(rng.integers(0, 60)))
                    for _ in range(40)
                }
            )
            rng.shuffle(wanted)  # the frame's own order, not a sorted one
            wanted = [(str(c), int(p)) for c, p in wanted]
            row_of = {pair: k for k, pair in enumerate(wanted)}
            contig = pd.Series(contigs)
            if as_category:
                contig = contig.astype("category")
            got = SiteMatcher(_sites(wanted)).site_rows(contig, positions)
            expected = [
                row_of.get((str(c), int(p)), -1) for c, p in zip(contigs, positions)
            ]
            assert got.tolist() == expected
            found += sum(e >= 0 for e in expected)
        assert found > 100  # the comparison is not vacuous

    def test_a_site_listed_twice_is_its_first_row(self):
        matcher = SiteMatcher(_sites([("c1", 5), ("c2", 7), ("c1", 5)]))
        got = matcher.site_rows(pd.Series(["c1", "c2", "c1"]), np.array([5, 7, 6]))
        assert got.tolist() == [0, 1, -1]

    def test_a_row_without_a_contig_is_at_no_site(self):
        contig = pd.Series(["c1", None, "c1"]).astype("category")
        got = SiteMatcher(_sites([("c1", 5)])).site_rows(contig, np.array([5, 5, 5]))
        assert got.tolist() == [0, -1, 0]

    def test_no_wanted_site_and_no_row(self):
        none = SiteMatcher(_sites([]))
        assert none.site_rows(pd.Series(["c1"]), np.array([5])).tolist() == [-1]
        some = SiteMatcher(_sites([("c1", 5)]))
        assert some.site_rows(pd.Series([], dtype=object), np.array([])).tolist() == []


class TestLabelsAsCategories:
    """A reading may ask for the label columns in the compact form they are
    stored in (a short list of names plus one small number per row) instead
    of text for every row: a batch is one sample's rows, so the text is the
    same few words repeated a million times."""

    COLUMNS = ["A", "group", "subjectID", "replicate"]
    LABELS = ["contig", "sample_id", "group", "subjectID", "replicate", "timepoint"]

    def test_the_values_are_the_text_reading_s_values(self, three_sample_cache):
        d = three_sample_cache
        as_text = list(
            iter_cache_views(d, "MAG_A", "pre", {"r": dict(columns=self.COLUMNS)})
        )
        compact = list(
            iter_cache_views(
                d, "MAG_A", "pre", {"r": dict(columns=self.COLUMNS, labels="category")}
            )
        )
        assert len(as_text) == len(compact) == 3  # one batch per sample
        for text, cat in zip(as_text, compact):
            text, cat = text["r"], cat["r"]
            assert list(cat.columns) == list(text.columns)
            for col in self.LABELS:
                assert isinstance(cat[col].dtype, pd.CategoricalDtype), col
                assert is_plain_text(text[col]), col
            pd.testing.assert_frame_equal(
                cat.astype({col: str for col in self.LABELS}), text
            )

    def test_text_stays_the_default(self, three_sample_cache):
        got = next(iter_cache_views(three_sample_cache, "MAG_A", "pre", {"r": {}}))["r"]
        assert is_plain_text(got["sample_id"]) and is_plain_text(got["timepoint"])

    def test_an_unknown_form_raises(self, three_sample_cache):
        with pytest.raises(ValueError, match="labels"):
            list(
                iter_cache_views(
                    three_sample_cache, "MAG_A", "pre", {"r": dict(labels="codes")}
                )
            )


# ---------------------------------------------------------------------------
# Only the blocks of the wanted samples are read
# ---------------------------------------------------------------------------
#
# A cache file is a row of blocks (Parquet "row groups"); the writer puts one
# sample's rows after the other, so a block holds one sample (a large sample
# is cut into several blocks).  Each block's footer entry says the lowest and
# highest sample name inside it.  A read that names its samples uses that to
# open only the blocks that can hold one of them, instead of walking the
# whole file and throwing most rows away.  The rows handed out must be
# exactly the rows a full walk hands out.

from itertools import combinations


class _RecordingReader:
    """The real cache reader, noting which blocks each read asked for."""

    def __init__(self, real, asked):
        self._real, self._asked = real, asked

    def __getattr__(self, name):  # everything else is the real reader's
        return getattr(self._real, name)

    def iter_batches(self, *args, **kwargs):
        # None = no block named = every block of the file is read
        self._asked.append(kwargs.get("row_groups"))
        return self._real.iter_batches(*args, **kwargs)


def _record_blocks(monkeypatch):
    """From here on, note the ``row_groups`` of every read of a cache file."""
    asked = []
    real_open = cache_io._open

    def recording_open(cache_dir, mag_id, timepoint):
        return _RecordingReader(real_open(cache_dir, mag_id, timepoint), asked)

    monkeypatch.setattr(cache_io, "_open", recording_open)
    return asked


def _full_scan(cache_dir, mag, timepoint, sample_ids):
    """The rows of ``sample_ids`` found the slow, obvious way: read the WHOLE
    file, then keep the wanted samples.  Labels as text and a ``timepoint``
    column, as the reader hands them out."""
    whole = pq.read_table(cache_path(cache_dir, mag, timepoint)).to_pandas()
    for col in ("contig", "sample_id", "group", "subjectID", "replicate", "ref_base"):
        whole[col] = whole[col].astype(str)
    whole["timepoint"] = timepoint
    return whole[whole["sample_id"].isin(list(sample_ids))].reset_index(drop=True)


# The awkward file's blocks, in order.  Sample names are chosen so that the
# name range of block 2 (s2_pre .. s4_pre) also covers s3_pre, which lives in
# block 3: the footer cannot rule block 2 out for s3_pre.
_MIXED_BLOCKS = [
    [("c1", p, "s1_pre", "20", "m1", 10 + p, 0, 0, 0) for p in (1, 2)],  # s1, part 1
    [("c1", p, "s1_pre", "20", "m1", 10 + p, 0, 0, 0) for p in (3, 4)],  # s1, part 2
    [("c1", 1, "s2_pre", "40", "m2", 0, 0, 21, 0)]
    + [("c1", p, "s4_pre", "40", "m4", 0, 5, 0, 40 + p) for p in (1, 3)],  # s2 + s4
    [("c1", p, "s3_pre", "40", "m3", 30 + p, 0, 0, 1) for p in (2, 4)],  # s3
    [("c1", 2, "s5_pre", "20", "m5", 0, 50, 0, 0)],  # s5
]
_MIXED_SAMPLES = ["s1_pre", "s2_pre", "s3_pre", "s4_pre", "s5_pre"]


@pytest.fixture
def mixed_block_cache(tmp_path):
    """One file with blocks as awkward as a cache may have them (see above)."""
    d = str(tmp_path / "allele_freq_cache")
    write_cache_in_batches(d, "MAG_A", "pre", _MIXED_BLOCKS)
    return d


class TestBlocksThatCanHoldASample:
    """``row_groups_holding``: the blocks a read of some samples must open."""

    def test_one_sample_per_block_gives_exactly_that_sample_s_blocks(
        self, three_sample_cache
    ):
        # three_sample_cache: block 0 = s1_pre, block 1 = s2_pre, block 2 = s3_pre
        block_of = {"s1_pre": 0, "s2_pre": 1, "s3_pre": 2}
        reader = cache_io._open(three_sample_cache, "MAG_A", "pre")
        # every subset of the three samples, the empty one included
        for size in range(4):
            for wanted in combinations(block_of, size):
                assert cache_io.row_groups_holding(reader, wanted) == sorted(
                    block_of[s] for s in wanted
                ), wanted

    def test_a_sample_cut_into_two_blocks_gets_both(self, mixed_block_cache):
        reader = cache_io._open(mixed_block_cache, "MAG_A", "pre")
        assert cache_io.row_groups_holding(reader, ["s1_pre"]) == [0, 1]

    def test_a_block_that_might_hold_the_sample_is_kept(self, mixed_block_cache):
        reader = cache_io._open(mixed_block_cache, "MAG_A", "pre")
        # block 2 holds s2_pre and s4_pre; s3_pre sorts between them, so the
        # footer cannot say it is absent there: block 2 is kept besides s3's own
        assert cache_io.row_groups_holding(reader, ["s3_pre"]) == [2, 3]
        assert cache_io.row_groups_holding(reader, ["s4_pre", "s5_pre"]) == [2, 4]

    def test_a_sample_outside_every_block_s_range_gets_no_block(
        self, mixed_block_cache
    ):
        reader = cache_io._open(mixed_block_cache, "MAG_A", "pre")
        assert cache_io.row_groups_holding(reader, ["s9_pre"]) == []
        assert cache_io.row_groups_holding(reader, []) == []

    def test_numbers_are_compared_as_text(self, tmp_path):
        # a sheet may name samples with digits only; the cache stores text
        d = str(tmp_path / "allele_freq_cache")
        write_cache_in_batches(
            d,
            "MAG_A",
            "pre",
            [
                [("c1", 1, "101", "20", "m1", 10, 0, 0, 0)],
                [("c1", 1, "102", "20", "m2", 0, 0, 10, 0)],
            ],
        )
        reader = cache_io._open(d, "MAG_A", "pre")
        assert cache_io.row_groups_holding(reader, [102]) == [1]

    def test_names_beyond_plain_ascii_in_a_shared_block_are_found(self, tmp_path):
        # The footer's lowest and highest name are picked by the file format's
        # own ordering of text.  If the reader ordered names differently, a
        # wanted sample inside a SHARED block could look as if it were outside
        # the block's range and its rows would be dropped without a word.
        # Accented, Greek and CJK names share blocks with plain ones here, and
        # every subset must give the rows of a full scan.
        d = str(tmp_path / "allele_freq_cache")
        names = ["b_pre", "é_pre", "Z_pre", "ω_pre", "名_pre", "a_pre"]
        blocks = [
            [("c1", 1, "b_pre", "20", "m1", 10, 0, 0, 0)]
            + [("c1", 1, "é_pre", "20", "m2", 0, 11, 0, 0)],
            [("c1", 1, "Z_pre", "20", "m3", 0, 0, 12, 0)]
            + [("c1", 1, "ω_pre", "20", "m4", 0, 0, 0, 13)]
            + [("c1", 2, "名_pre", "20", "m5", 14, 0, 0, 0)],
            [("c1", 1, "a_pre", "20", "m6", 15, 0, 0, 0)],
        ]
        write_cache_in_batches(d, "MAG_A", "pre", blocks)
        block_of = {"b_pre": 0, "é_pre": 0, "Z_pre": 1, "ω_pre": 1, "名_pre": 1}
        block_of["a_pre"] = 2
        reader = cache_io._open(d, "MAG_A", "pre")
        for size in range(len(names) + 1):
            for wanted in combinations(names, size):
                # every block that really holds a wanted sample must be listed
                listed = cache_io.row_groups_holding(reader, wanted)
                assert {block_of[s] for s in wanted} <= set(listed), wanted
                got = load_cache_sites(d, "MAG_A", ["pre"], sample_ids=list(wanted))
                expected = _full_scan(d, "MAG_A", "pre", wanted)
                if expected.empty:
                    assert len(got) == 0, wanted
                else:
                    pd.testing.assert_frame_equal(got, expected)

    def test_without_footer_statistics_every_block_is_kept(self, tmp_path):
        # A file written without statistics says nothing about its blocks, so
        # none can be ruled out.
        d = str(tmp_path / "allele_freq_cache")
        path = cache_path(d, "MAG_A", "pre")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        writer = None
        for rows in _MIXED_BLOCKS:
            table = pa.Table.from_pandas(_frame(rows, "pre"), preserve_index=False)
            if writer is None:
                writer = pq.ParquetWriter(path, table.schema, write_statistics=False)
            writer.write_table(table)
        writer.close()
        reader = cache_io._open(d, "MAG_A", "pre")
        assert cache_io.row_groups_holding(reader, ["s5_pre"]) == [0, 1, 2, 3, 4]
        # ...and the read still hands out the sample's rows only
        got = load_cache_sites(d, "MAG_A", ["pre"], sample_ids=["s5_pre"])
        pd.testing.assert_frame_equal(got, _full_scan(d, "MAG_A", "pre", ["s5_pre"]))


class TestOnlyTheWantedSamplesBlocksAreRead:
    """The reader opens the blocks ``row_groups_holding`` names, and hands out
    the same rows as a walk of the whole file."""

    def test_a_read_naming_samples_asks_only_for_their_blocks(
        self, three_sample_cache, monkeypatch
    ):
        asked = _record_blocks(monkeypatch)
        got = load_cache_sites(
            three_sample_cache, "MAG_A", ["pre"], sample_ids=["s2_pre"]
        )
        assert asked == [[1]]  # one read, of block 1 (s2_pre's) only
        assert got["sample_id"].tolist() == ["s2_pre"] * 3
        assert got["position"].tolist() == [1, 2, 3]

    def test_a_read_naming_no_sample_reads_every_block(
        self, three_sample_cache, monkeypatch
    ):
        asked = _record_blocks(monkeypatch)
        got = load_cache_sites(three_sample_cache, "MAG_A", ["pre"])
        assert asked == [None]  # no block named: the whole file
        assert len(got) == 9

    def test_several_readings_read_the_blocks_of_all_their_samples(
        self, three_sample_cache, monkeypatch
    ):
        asked = _record_blocks(monkeypatch)
        views = {
            "first": dict(sample_ids=["s1_pre"], columns=["A"]),
            "second": dict(sample_ids=["s3_pre"], sites=_sites([("c1", 4)])),
        }
        per_batch = list(iter_cache_views(three_sample_cache, "MAG_A", "pre", views))
        assert asked == [[0, 2]]  # s1's block and s3's block, never s2's
        first = pd.concat([got["first"] for got in per_batch if "first" in got])
        second = pd.concat([got["second"] for got in per_batch if "second" in got])
        assert first["sample_id"].tolist() == ["s1_pre"] * 4
        assert second[["sample_id", "position"]].values.tolist() == [["s3_pre", 4]]

    def test_one_reading_without_sample_names_keeps_every_block(
        self, three_sample_cache, monkeypatch
    ):
        # "candidates" wants its sites in EVERY sample, so no block can go
        asked = _record_blocks(monkeypatch)
        views = {
            "coverage": dict(sample_ids=["s1_pre"], columns=["total_coverage"]),
            "candidates": dict(sites=_sites([("c1", 2)]), columns=["A"]),
        }
        per_batch = list(iter_cache_views(three_sample_cache, "MAG_A", "pre", views))
        assert asked == [None]
        candidates = pd.concat([got["candidates"] for got in per_batch])
        assert sorted(candidates["sample_id"]) == ["s1_pre", "s2_pre", "s3_pre"]

    def test_a_sample_that_is_not_in_the_file_reads_no_block(
        self, three_sample_cache, monkeypatch
    ):
        asked = _record_blocks(monkeypatch)
        got = load_cache_sites(
            three_sample_cache, "MAG_A", ["pre"], sample_ids=["s9_pre"]
        )
        assert asked == []  # no block can hold it: nothing is read
        assert len(got) == 0 and {"contig", "position", "sample_id"} <= set(got.columns)

    def test_every_set_of_samples_gives_the_rows_of_a_full_scan(
        self, mixed_block_cache
    ):
        # All 32 subsets of the five samples (the empty one included), each
        # also with a sample the file does not hold: same rows, same order,
        # same values as reading the whole file and filtering afterwards.
        d = mixed_block_cache
        checked = 0
        for size in range(len(_MIXED_SAMPLES) + 1):
            for subset in combinations(_MIXED_SAMPLES, size):
                for wanted in (list(subset), list(subset) + ["s9_pre"]):
                    got = load_cache_sites(d, "MAG_A", ["pre"], sample_ids=wanted)
                    expected = _full_scan(d, "MAG_A", "pre", wanted)
                    if expected.empty:
                        assert len(got) == 0, wanted
                    else:
                        pd.testing.assert_frame_equal(got, expected)
                    checked += 1
        assert checked == 64
