"""Read the allele-frequency cache: the single per-site source after QC.

The cache (``alleleflux-cache-allele-freq``) holds, per MAG and timepoint, every
QC-passing sample's rows after the site-depth filter, in Parquet.  Everything
that needs per-site counts after QC (baseline presence, dN/dS, pairwise ANI,
the plotting tools) reads it through this module, so "QC-passing samples only"
and "site-filtered" hold by construction and the filter is applied exactly once.
Only the cache writer reads raw profiles.

Files are streamed in batches and filtered per batch.  The writer appends one
sample after the other (a sample's rows in genome order, cut into row groups),
so each sample spans the whole genome and Parquet statistics cannot skip any
group by position; a whole-file read of a large cache (measured: 1.1 GB, 180 M
rows for one genome at one timepoint) does not fit in memory, a batch does.
They CAN skip by sample: a row group holds one sample (a large sample is cut
into several), and its footer entry gives the lowest and highest sample name
inside.  A read that names its samples opens only the row groups that can
hold one of them (``row_groups_holding``); measured on a 574-sample file of
679 row groups (421 million rows), one sample's 890,004 rows came back in
0.47 s instead of 15.8 s, and a sample that is not in the file cost 0.01 s.
What is left is turning the sample's own rows into a table.
Label columns arrive dictionary-encoded (a per-row-group codebook, "0 =
s1_pre"); pyarrow filters them as they are and pandas receives them as
categories, which are cast to plain ``str`` on the way out.

Two things keep a pass cheap, because every row of the file goes through them:

* the site filter compares INTEGERS (``SiteMatcher``): the contig column is
  read as codes plus a short codebook, each code is translated once per batch,
  and (contig number, position) is looked up as one number.  Turning every
  row's contig into text first took a third of a gene-level job's time;
* a caller that needs two slices of one file (``iter_cache_views``: every row
  of some samples AND the rows at some sites) gets both from one pass.

Example: candidate sites of MAG_A at c1:1 across pre and end ->
``load_cache_sites(cache_dir, "MAG_A", ["pre", "end"], sites)`` returns one row
per (sample, site) with the counts, plus ``timepoint`` naming the file each
row came from.
"""

from __future__ import annotations

import bisect
import os

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

# Columns the writer stores dictionary-encoded (pandas category); handed out
# as plain str so no consumer has to think about categories.
STR_COLUMNS = ("sample_id", "group", "subjectID", "replicate", "ref_base")
KEYS = ["contig", "position", "sample_id"]
BATCH_ROWS = 5_000_000  # ~200 MB of decoded int32/str columns per batch


def cache_path(cache_dir: str, mag_id: str, timepoint: str) -> str:
    """``{cache_dir}/{timepoint}/{mag}_{timepoint}_allele_frequency.parquet`` (the writer's layout)."""
    return os.path.join(
        cache_dir, timepoint, f"{mag_id}_{timepoint}_allele_frequency.parquet"
    )


def _open(cache_dir: str, mag_id: str, timepoint: str) -> pq.ParquetFile:
    """The cache file as a batch reader; a missing file raises, naming the path."""
    path = cache_path(cache_dir, mag_id, timepoint)
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"no cache for MAG {mag_id} at timepoint {timepoint}: {path}"
        )
    # read_dictionary: hand the contig column out as codes plus a codebook
    # instead of one text value per row; the site filter works on the codes.
    return pq.ParquetFile(path, read_dictionary=["contig"])


class SiteMatcher:
    """Which rows of a batch sit at one of the wanted sites, by integer lookup.

    ``sites`` is a frame with ``contig`` and ``position`` (other columns
    ignored; contig compared as text, position as a whole number; duplicates
    are harmless).  Each wanted contig gets a number 0..k-1 and each wanted
    site becomes ONE number, ``contig number * span + (position - lowest
    wanted position)``, where ``span`` is the width of the wanted positions.
    A batch row is looked up the same way, so no text is built per row.

    Example: wanted (c1, 5) and (c2, 7) -> lowest position 5, span 3, keys
    {0 * 3 + 0, 1 * 3 + 2} = {0, 5}.  Batch rows (c1, 5), (c2, 5), (c9, 7),
    (c2, 7) -> c9 is not a wanted contig; the others give 0, 3, 5 ->
    ``mask`` [True, False, False, True]; ``site_rows`` [0, -1, -1, 1] (the
    row of each wanted site in ``sites``).
    """

    def __init__(self, sites: pd.DataFrame):
        contig = sites["contig"].astype(str).to_numpy()
        position = sites["position"].astype("int64").to_numpy()
        names, number = np.unique(contig, return_inverse=True)
        self._number_of = {str(name): i for i, name in enumerate(names)}
        # Positions are packed relative to the lowest wanted one, so the
        # packing is exact for any whole numbers, not only small positive ones.
        self._lowest = int(position.min()) if len(position) else 0
        self._span = (int(position.max()) - self._lowest + 1) if len(position) else 1
        if len(names) * self._span >= 2**62:
            raise ValueError(
                f"cannot pack the wanted sites into one number each: {len(names)} "
                f"contigs x a position range of {self._span}"
            )
        # Sorted and without duplicates: looked up with a binary search.
        # _first_row[k] = the first row of ``sites`` that holds key k, so a
        # match can also say WHICH wanted site it is (site_rows).
        self._keys, first_row = np.unique(
            number.astype(np.int64) * self._span + (position - self._lowest),
            return_index=True,
        )
        self._first_row = first_row.astype(np.int64)
        self.n_sites = int(len(self._keys))

    def _contig_numbers(self, words, codes: np.ndarray) -> np.ndarray:
        """Per row the wanted-contig number (-1 = not a wanted contig).

        ``words`` is the batch's short codebook (the contigs of one genome),
        ``codes`` point into it, a negative code meaning "no contig".  Each
        word is translated once, never once per row.
        """
        number_of_word = np.array(
            [
                -1 if word is None else self._number_of.get(str(word), -1)
                for word in words
            ]
            + [-1],  # the slot a row without a contig is pointed at
            dtype=np.int64,
        )
        codes = np.asarray(codes).astype(np.int64, copy=True)
        codes[codes < 0] = len(number_of_word) - 1
        return number_of_word[codes]

    def _find(self, row_contig: np.ndarray, position: np.ndarray) -> np.ndarray:
        """Per row the place of its site among the sorted keys, or -1."""
        at_key = np.full(len(position), -1, dtype=np.int64)
        if len(position) == 0 or self.n_sites == 0:
            return at_key
        # Only rows on a wanted contig and inside the wanted position range can
        # match; the packed number is built for those rows only.
        candidate = (
            (row_contig >= 0)
            & (position >= self._lowest)
            & (position < self._lowest + self._span)
        )
        if candidate.any():
            keys = row_contig[candidate] * self._span + (
                position[candidate] - self._lowest
            )
            at = np.searchsorted(self._keys, keys)
            at[at == len(self._keys)] = 0  # past the end: compare with any key
            at_key[candidate] = np.where(self._keys[at] == keys, at, -1)
        return at_key

    def mask(self, batch: pa.RecordBatch) -> np.ndarray:
        """One bool per batch row: True where (contig, position) is a wanted site.

        The contig column may arrive as text or as codes plus a codebook (the
        cache reader asks for the latter).  A row without a position raises:
        the cache writer never leaves one blank.
        """
        position_column = batch.column("position")
        if position_column.null_count:
            raise ValueError(
                f"{position_column.null_count} cache row(s) without a position; "
                "the cache writer never leaves a position blank"
            )
        if batch.num_rows == 0 or self.n_sites == 0:
            return np.zeros(batch.num_rows, dtype=bool)
        contig = batch.column("contig")
        if not pa.types.is_dictionary(contig.type):
            contig = pc.dictionary_encode(contig)  # text -> codes, once per batch
        codes = contig.indices
        if codes.null_count:
            # a row without a contig: pointed at "no contig" (a negative code)
            codes = codes.fill_null(-1)
        row_contig = self._contig_numbers(
            contig.dictionary.to_pylist(), codes.to_numpy(zero_copy_only=False)
        )
        position = position_column.to_numpy(zero_copy_only=False).astype(
            np.int64, copy=False
        )
        return self._find(row_contig, position) >= 0

    def site_rows(self, contig, position) -> np.ndarray:
        """Per row the row number of its site in ``sites``, or -1 (int64).

        For rows already in pandas (a frame ``iter_cache_views`` handed out):
        ``contig`` is a Series or array, as categories (codes plus a short
        list of names, the ``labels="category"`` form) or as text;
        ``position`` holds whole numbers.  A site listed more than once in
        ``sites`` answers with its first row.

        Example: sites [(c2, 7), (c1, 5)], rows (c1, 5), (c1, 6), (c2, 7) ->
        [1, -1, 0].
        """
        contig = pd.Series(contig)
        if not isinstance(contig.dtype, pd.CategoricalDtype):
            contig = contig.astype("category")  # text -> codes, once per batch
        row_contig = self._contig_numbers(
            list(contig.cat.categories), contig.cat.codes.to_numpy()
        )
        position = np.asarray(position).astype(np.int64, copy=False)
        at_key = self._find(row_contig, position)
        rows = np.full(len(at_key), -1, dtype=np.int64)
        rows[at_key >= 0] = self._first_row[at_key[at_key >= 0]]
        return rows


def _as_bytes(name) -> bytes:
    """A sample name as the bytes Parquet stores (UTF-8); bytes pass through."""
    return name if isinstance(name, bytes) else str(name).encode("utf-8")


def row_groups_holding(reader: pq.ParquetFile, sample_ids) -> list[int]:
    """The row groups of a cache file that CAN hold a row of ``sample_ids``.

    Args:
        reader: the open cache file (``_open``).
        sample_ids: the wanted samples (any iterable; each id is compared as
            text, so ``102`` finds the sample the cache stores as ``"102"``).

    Returns:
        Row-group numbers in file order.  A group is listed when one wanted
        name lies between the lowest and the highest ``sample_id`` its footer
        entry records, or when the footer records none (nothing can be ruled
        out then).  ``[]`` when no sample is wanted, the file has no row
        group, or no group's name range covers a wanted name.

    This only rules groups OUT, and only on proof: the footer's two names are
    bounds of every name in the group, so a wanted sample outside them cannot
    be inside.  A listed group may still hold no wanted row (two samples
    sharing a group, with a wanted name sorting between them); the caller's
    per-row sample filter drops those rows as before.  So reading the listed
    groups hands out exactly the rows a walk of the whole file hands out.

    Raises ``ValueError`` when the file has no ``sample_id`` column.

    Example: groups holding s1 | s1 | s2 and s4 | s3 | s5, in that order.
    Wanted s1 -> ``[0, 1]``; wanted s3 -> ``[2, 3]`` (s3 sorts between s2 and
    s4, so group 2 cannot be ruled out); wanted s9 -> ``[]``.
    """
    # Names are compared as UTF-8 bytes, lowest byte value first (how Python
    # orders bytes).  The comparison must order names the way the file's
    # writer did when it recorded each group's lowest and highest name, or a
    # wanted sample inside a shared group could look as if it were outside.
    # The tests check that on a file where accented, Greek and CJK names
    # share groups with plain ones.
    wanted = sorted({str(sample_id).encode("utf-8") for sample_id in sample_ids})
    metadata = reader.metadata
    if not wanted or metadata.num_row_groups == 0:
        return []
    column_names = reader.schema.names
    if "sample_id" not in column_names:
        raise ValueError(
            f"cache file without a sample_id column (columns: {column_names})"
        )
    column = column_names.index("sample_id")
    holding = []
    for number in range(metadata.num_row_groups):
        statistics = metadata.row_group(number).column(column).statistics
        if statistics is None or not statistics.has_min_max:
            # The footer says nothing about this group's names: keep it.
            holding.append(number)
            continue
        lowest, highest = _as_bytes(statistics.min), _as_bytes(statistics.max)
        # The first wanted name that is not below the group's lowest name; the
        # group can hold a wanted sample only if that name is not above its
        # highest one.  (wanted is sorted, so one binary search per group.)
        at = bisect.bisect_left(wanted, lowest)
        if at < len(wanted) and wanted[at] <= highest:
            holding.append(number)
    return holding


_VIEW_KEYS = {"sites", "sample_ids", "columns", "labels"}
_LABEL_FORMS = ("text", "category")


def iter_cache_views(cache_dir, mag_id, timepoint, views):
    """ONE pass over one cache file, several filtered readings of every batch.

    Parameters
    ----------
    views : ``{name: {"sites": ..., "sample_ids": ..., "columns": ...,
        "labels": ...}}``; each entry is one reading.  Its three (optional)
        filters mean what they mean in ``load_cache_sites``: ``sites`` = frame
        with contig and position (None = every position), ``sample_ids``
        (None = every sample), ``columns`` = extra columns besides contig,
        position, sample_id (None = every column).  ``labels`` is the form of
        the label columns (contig, sample_id, group, subjectID, replicate,
        ref_base, timepoint) in the frames: ``"text"`` (the default) = one
        ``str`` per row; ``"category"`` = pandas categories, a short list of
        names plus one small number per row, as the file stores them.  A
        batch is mostly one sample's rows, so text repeats the same few words
        a million times: a caller that reads every row of a large genome asks
        for ``"category"`` (it took half the reader's time otherwise).

    Yields one dict per batch, ``{name: frame}``, holding only the readings
    with at least one matching row in that batch (a batch nobody matches is
    skipped).  Frames are what ``iter_cache_batches`` yields: labels as
    ``str`` unless asked otherwise, a ``timepoint`` column, columns in the
    file's order.

    The file is decoded once, with the union of the readings' columns.  A
    reading whose ``sites`` is an EMPTY frame can never match; when no reading
    can match, no row is read at all.  When EVERY reading names its samples,
    only the row groups that can hold one of those samples are opened
    (``row_groups_holding``; a file is written one sample after the other, so
    one mouse's rows are a sliver of it); as soon as one reading wants every
    sample, every row group is read.  Either way the frames hold the same
    rows.  A missing cache file raises FileNotFoundError naming it in every
    case, also when nothing would be read.

    Example: ``{"coverage": {"sample_ids": paired, "columns":
    ["total_coverage"]}, "candidates": {"sites": sites, "columns": ["A", "T"]}}``
    -> per batch (one sample's rows) the sample's coverage rows if it is a
    paired sample, and its rows at the candidate sites.
    """
    reader = _open(cache_dir, mag_id, timepoint)
    # The predicates, prepared once per reading: wanted sites as packed
    # integers, wanted samples as an arrow array (ids coerced to str:
    # numeric-looking ids like 20 would otherwise never match the cache's
    # strings), the reading's columns as a set.
    plans = {}
    read_columns: list[str] | None = list(KEYS)
    # Every sample some reading asks for; None as soon as one reading wants
    # every sample (then no row group can be skipped).
    wanted_samples: set[str] | None = set()
    for name, view in views.items():
        unknown = set(view) - _VIEW_KEYS
        if unknown:
            raise ValueError(
                f"reading {name!r}: unknown filter(s) {sorted(unknown)}; "
                f"expected a subset of {sorted(_VIEW_KEYS)}"
            )
        sites, sample_ids, columns = (
            view.get(k) for k in ("sites", "sample_ids", "columns")
        )
        label_form = view.get("labels", "text")
        if label_form not in _LABEL_FORMS:
            raise ValueError(
                f"reading {name!r}: labels={label_form!r}; expected one of "
                f"{list(_LABEL_FORMS)}"
            )
        matcher = None if sites is None else SiteMatcher(sites)
        if matcher is not None and matcher.n_sites == 0:
            continue  # no wanted site: this reading cannot match any row
        keep_samples = (
            None
            if sample_ids is None
            else pa.array([str(s) for s in set(sample_ids)], type=pa.string())
        )
        wanted_columns = None if columns is None else set(KEYS) | set(columns)
        plans[name] = (matcher, keep_samples, wanted_columns, label_form)
        if sample_ids is None:
            wanted_samples = None
        elif wanted_samples is not None:
            wanted_samples.update(str(s) for s in sample_ids)
        if wanted_columns is None:
            read_columns = None  # some reading wants every column
        elif read_columns is not None:
            read_columns += [c for c in columns if c not in read_columns]
    if not plans:
        return
    # None = every row group.  With every reading naming its samples, only the
    # groups that can hold one of them; the per-row sample filter below stays,
    # so a group kept "just in case" costs time and never a wrong row.
    row_groups = None
    if wanted_samples is not None:
        row_groups = row_groups_holding(reader, wanted_samples)
        if not row_groups:
            return  # no group can hold a wanted sample: nothing to read
    for batch in reader.iter_batches(
        batch_size=BATCH_ROWS, row_groups=row_groups, columns=read_columns
    ):
        got = {}
        for name, (matcher, keep_samples, wanted_columns, label_form) in plans.items():
            mask = np.ones(batch.num_rows, dtype=bool)
            if matcher is not None:
                mask &= matcher.mask(batch)
            if keep_samples is not None:
                # Works directly on the dictionary-encoded column (verified on a
                # real 230-row-group file, every batch), so no decoding step.
                mask &= pc.is_in(
                    batch.column("sample_id"), value_set=keep_samples
                ).to_numpy(zero_copy_only=False)
            if not mask.any():
                continue
            part = batch
            if wanted_columns is not None and len(wanted_columns) < batch.num_columns:
                # this reading's own columns, kept in the file's order
                part = batch.select(
                    [c for c in batch.schema.names if c in wanted_columns]
                )
            # Filter in arrow BEFORE converting: only the survivors become pandas.
            df = part.filter(pa.array(mask)).to_pandas()
            for col in STR_COLUMNS + ("contig",):
                if col not in df.columns:
                    continue
                is_category = isinstance(df[col].dtype, pd.CategoricalDtype)
                if label_form == "text" and is_category:
                    # category -> plain str (contig arrives as codes, see _open)
                    df[col] = df[col].astype(str)
                elif label_form == "category" and not is_category:
                    # a file that stores this label as plain text
                    df[col] = df[col].astype("category")
            if label_form == "text":
                df["timepoint"] = timepoint
            else:
                # one name, every row pointing at it
                df["timepoint"] = pd.Categorical.from_codes(
                    np.zeros(len(df), dtype=np.int8), categories=[timepoint]
                )
            got[name] = df
        if got:
            yield got


def iter_cache_batches(
    cache_dir, mag_id, timepoint, sites=None, sample_ids=None, columns=None
):
    """Stream one cache file in filtered batches (frames with labels as ``str``).

    The building block of every cache read: ``load_cache_sites`` concatenates
    these; pairwise ANI scatters them into dense arrays as they come, so a
    1 GB file never has to fit in memory at once.  ``sites`` / ``sample_ids``
    / ``columns`` as in ``load_cache_sites``.  Yields nothing for a batch with
    no matching row, and reads no row at all when ``sites`` is an empty frame.
    A missing cache file raises FileNotFoundError naming it.

    One reading of ``iter_cache_views``; a caller that needs two different
    slices of the same file asks that function for both in one pass.
    """
    view = {"sites": sites, "sample_ids": sample_ids, "columns": columns}
    for got in iter_cache_views(cache_dir, mag_id, timepoint, {"rows": view}):
        yield got["rows"]


def load_cache_sites(
    cache_dir, mag_id, timepoints, sites=None, sample_ids=None, columns=None
):
    """Rows of ``mag_id``'s cache at ``timepoints``, at ``sites`` and for ``sample_ids``.

    Parameters
    ----------
    sites : DataFrame with ``contig`` and ``position`` (other columns ignored),
        or None = every position.
    sample_ids : iterable of sample ids, or None = every QC-passing sample.
    columns : extra columns to read besides ``contig, position, sample_id``, or
        None = every column.

    Returns a frame with labels as ``str`` and a ``timepoint`` column naming the
    file each row came from; empty (with the key columns) when nothing matches.
    A missing cache file raises FileNotFoundError naming it.

    Example: ``load_cache_sites(d, "MAG_A", ["pre"], sample_ids=["s2_pre"],
    columns=["A", "total_coverage"])`` -> s2_pre's rows with exactly the columns
    contig, position, sample_id, A, total_coverage, timepoint.
    """
    frames = [
        df
        for tp in timepoints
        for df in iter_cache_batches(
            cache_dir, mag_id, tp, sites=sites, sample_ids=sample_ids, columns=columns
        )
    ]
    if not frames:
        return pd.DataFrame(columns=KEYS + ["timepoint"])
    return pd.concat(frames, ignore_index=True)


def cache_samples(cache_dir, mag_id, timepoint) -> list[str]:
    """The distinct sample ids of one cache file: its QC-passing roster for that MAG.

    Reads the ``sample_id`` column only.  Example: a cache holding rows of
    s1_pre and s2_pre -> ``["s1_pre", "s2_pre"]``.
    """
    roster: set[str] = set()
    reader = _open(cache_dir, mag_id, timepoint)
    for batch in reader.iter_batches(batch_size=BATCH_ROWS, columns=["sample_id"]):
        # to_pylist() on a dictionary column yields the words, not the codes.
        roster.update(batch.column("sample_id").unique().to_pylist())
    return sorted(roster)
