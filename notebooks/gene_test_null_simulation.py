#!/usr/bin/env python3
"""Does the gene-against-genome test (Test A) keep its promise when nothing is going on?

The promise: with a q-value cut-off of 0.05, at most about 5 % of the genes it
calls are false.  This script checks that on made-up counts in which NO gene is
special, so every call is a false one.  It measures, per scenario, in what share
of simulated comparisons the test calls at least one gene.  When nothing is
going on, that share is the false-discovery rate, and it should not exceed 0.05.

Test A reports three p-values, all one-sided ("more events than the gene's
share?"), and each is corrected with Benjamini-Hochberg over every examined
gene (every gene with a non-zero expectation, hit or not).  The three are
measured side by side:

* ``exact``  the Poisson upper tail of the group's total events against the
             total expected.  THE RULE THAT SHIPS, and the only one the pass
             rule reads.
* ``chi2``   the discounted likelihood-ratio statistic, read one-sided off the
             normal curve.  A second opinion.
* ``f``      the same statistic read one-sided off the t curve with the spare
             cages.  A second opinion; a gene with a single informative cage
             has none and is left out of this column's correction.

Every design decision below (the model, the scenario grid, the number of
simulated comparisons, the seed and the pass rule) was written down in
``docs/superpowers/plans/2026-12-03-gene-tests-exact-p-values-plan.md``
(Task 6) before this script was run.  The model and the grid are those of the
2026-12-01 run; the seed is new.  Do not change one of them to make a scenario
pass; a failing scenario is a finding.

The model, in plain words
-------------------------
One simulated comparison = 20 genomes of 2,000 genes each, one group of 8 or 16
cages.  Gene lengths are lognormal (median 900 bases); 12 % of each genome lies
between genes.  Every cage reads a random 50 to 100 % of each gene.  Lengths and
readable fractions are the DESIGN: they are drawn once per scenario and then
held fixed, the way a real comparison has one fixed set of genes and coverage.
Only the events are redrawn for each simulated comparison.

Events fall on readable bases at one rate per cage and genome, the same for
every base: no gene is special (the null).  ``events_per_cage`` is the mean
number of events one cage collects in one genome.  The expected count of a gene
in a cage is then built exactly the way the pipeline builds it: the cage's own
total events in that genome times the gene's share of the cage's readable
genome.

Three kinds of scenario:

* ``no_signal``  (the word for a null scenario; spelled this way because pandas
             reads the bare word n-u-l-l in a table as a blank)
             16 scenarios: events per cage 0.3 / 1 / 3 / 10, cages 8 / 16, cage
             rates equal or multiplied by a Gamma(1, 1) draw per genome and
             cage.  2,000 simulated comparisons each.  THE PASS RULE APPLIES
             HERE: for ``exact`` the lower end of the exact 95 %
             interval of the share of comparisons with a call must be at or
             below 0.05.
* ``burst``  4 scenarios, recorded without a pass rule: events arrive in bursts
             (each arrival puts 1 + Poisson(1) events into the same gene and
             cage; arrivals are halved so the mean number of events is
             unchanged).  READ THESE ROWS TOO: the exact p treats every
             event as independent and has no discount for a burst; only the
             chi2 and f columns do.  A pass means "safe when events are
             independent", not "safe with bursts".
* ``power``  12 scenarios, recorded without a pass rule: one planted gene of 900
             bases in the first genome mutates 10, 30 or 100 times faster than
             its genome in every cage.  500 simulated comparisons each.

Usage
-----
    python notebooks/gene_test_null_simulation.py --self-check-only
    python notebooks/gene_test_null_simulation.py [--processes 4]   # the full run

The full run writes ``notebooks/gene_test_null_simulation_results.tsv``.
"""

from __future__ import annotations

import argparse
import multiprocessing
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, norm, poisson
from scipy.stats import t as t_dist
from statsmodels.stats.multitest import multipletests

from alleleflux.scripts.statistics.poisson_rate_tests import gene_vs_genome

# ----------------------------------------------------------------------------
# Fixed by the plan (Task 6).  Not knobs: changing one changes the experiment.
# ----------------------------------------------------------------------------
SEED = 20261203  # the run's one random seed (new: the 2026-12-01 run used 20261201)
ALPHA = 0.05  # the q-value cut-off whose promise is on trial
N_GENOMES = 20  # genomes in one simulated comparison
N_GENES = 2000  # genes per genome, so 40,000 genes per comparison
MEDIAN_GENE_BP = 900.0  # median of the lognormal gene length
GENE_BP_SIGMA = 0.6  # its spread on the log scale
MIN_GENE_BP = 150.0  # shortest gene
INTERGENIC_SHARE = 0.12  # share of a genome that lies between genes
MIN_READABLE = 0.5  # a cage reads between this fraction and all of a gene
N_NULL_COMPARISONS = 2000  # simulated comparisons per null or burst scenario
N_POWER_COMPARISONS = 500  # simulated comparisons per power scenario
# the rule that ships first, then the two second opinions recorded beside it
RULES = ("exact", "chi2", "f")


# ----------------------------------------------------------------------------
# The test's formula, for many genes at once
# ----------------------------------------------------------------------------
def vs_genome_p_values(observed: np.ndarray, expected: np.ndarray) -> dict:
    """Test A's three p-values for many genes at once: the array form of ``gene_vs_genome``.

    Args:
        observed: events per gene and cage, shape (genes, cages).
        expected: expected events per gene and cage, same shape.

    Returns:
        A dict of arrays, one value per gene, all one-sided ("more than its
        share?"): ``exact``, ``chi2`` and ``f``.  NaN in all three for a gene
        whose every cage expects 0 (no exposure: the pipeline does not test
        such a gene either); NaN in ``f`` alone for a gene with one
        informative cage (no spare cage).

    The steps are the ones of ``gene_vs_genome``, row by row.  Drop the cages
    that expect 0.  ``exact``: the Poisson chance of sum(o) or more events at
    mean sum(e); 1 for a gene with no event.  The two lookups: rate ratio
    rr = sum(o) / sum(e), statistic 2 * (sum(o) * ln rr - (rr - 1) * sum(e))
    (which is 2 * sum(e) at zero events), dispersion = max(1, Pearson X2 /
    (cages kept - 1)); the square root of statistic / dispersion gets a plus
    sign when rr > 1 and a minus sign otherwise, and its upper tail is read
    off the normal curve (``chi2``) and the t curve with cages kept - 1
    degrees of freedom (``f``).  ``self_check`` proves all three agree with
    the package.

    Example: o = [[3, 0, 1]], e = [[0.2, 0.14, 0.5]] -> exact 0.0107,
    chi2 0.0736, f 0.142.
    """
    o = np.asarray(observed, dtype="float64")
    e = np.asarray(expected, dtype="float64")
    kept = e > 0  # a cage that expects 0 carries no information about the gene
    n_kept = kept.sum(axis=1)
    total_o = np.where(kept, o, 0.0).sum(axis=1)
    total_e = e.sum(axis=1)  # cages with e = 0 add nothing
    tested = n_kept > 0
    df_resid = n_kept - 1
    # The exact p: sum(o) or more events where sum(e) were due.  poisson.sf at
    # -1 is 1, which is the answer for a gene with no event.
    exact = np.full(len(o), np.nan)
    exact[tested] = poisson.sf(total_o[tested] - 1.0, total_e[tested])
    # The statistic after the discount, and the side the gene is on.
    stat = np.full(len(o), np.nan)
    above = np.zeros(len(o), dtype=bool)
    quiet = tested & (total_o == 0)
    stat[quiet] = 2.0 * total_e[quiet]  # no event: statistic 2 * sum(e), dispersion 1
    hit = tested & (total_o > 0)
    if hit.any():
        oh, eh = o[hit], e[hit]
        big_o, big_e = total_o[hit], total_e[hit]
        rr = big_o / big_e
        lrt = 2.0 * (big_o * np.log(rr) - (rr - 1.0) * big_e)
        fitted = rr[:, None] * eh  # what each cage is predicted under the best story
        with np.errstate(divide="ignore", invalid="ignore"):
            cells = np.where(fitted > 0, (oh - fitted) ** 2 / fitted, 0.0)
            phi = np.where(
                df_resid[hit] > 0,
                np.maximum(1.0, cells.sum(axis=1) / df_resid[hit]),
                1.0,
            )
        stat[hit] = lrt / phi
        above[hit] = rr > 1.0
    # signed root: plus for a gene above its share, minus for one at or below
    z = np.where(above, 1.0, -1.0) * np.sqrt(np.maximum(stat, 0.0))
    chi2_p = np.full(len(o), np.nan)
    chi2_p[tested] = norm.sf(z[tested])
    f_p = np.full(len(o), np.nan)
    spare = tested & (df_resid > 0)
    f_p[spare] = t_dist.sf(z[spare], df_resid[spare])
    return {"exact": exact, "chi2": chi2_p, "f": f_p}


def self_check(rng: np.random.Generator, n_genes: int = 300) -> None:
    """Stop unless ``vs_genome_p_values`` equals ``gene_vs_genome`` gene by gene.

    The simulation uses the array form for speed.  This check runs first, every
    time, so the simulation can never be run on a copy of the formulas that has
    drifted from the pipeline's.  The random genes cover the awkward cases on
    purpose: no event at all, a single event, cages that expect 0, a single
    cage, and a gene with no exposure.  All three p-values are compared.
    """
    n_cages = 9
    expected = rng.gamma(0.5, 0.2, size=(n_genes, n_cages))
    expected[rng.random((n_genes, n_cages)) < 0.25] = 0.0  # cages expecting 0
    expected[0] = 0.0  # a gene with no exposure at all
    expected[1, 1:] = 0.0  # a gene with one informative cage
    expected[1, 0] = 0.3
    boost = rng.choice([0.0, 1.0, 5.0, 30.0], size=(n_genes, 1))
    observed = rng.poisson(expected * boost).astype("float64")
    observed[2] = 0.0  # a gene with no event
    fast = vs_genome_p_values(observed, expected)
    for i in range(n_genes):
        ref = gene_vs_genome(observed[i], expected[i])
        for rule, slow in (
            ("exact", ref.p_value_exact),
            ("chi2", ref.p_value_chi2),
            ("f", ref.p_value_f),
        ):
            same = (np.isnan(slow) and np.isnan(fast[rule][i])) or np.isclose(
                slow, fast[rule][i], rtol=1e-10, atol=0.0
            )
            if not same:
                raise AssertionError(
                    f"gene {i}, {rule}: gene_vs_genome says {slow}, the array form "
                    f"says {fast[rule][i]} (observed {observed[i].tolist()}, "
                    f"expected {expected[i].tolist()})"
                )
    kinds = {
        "no exposure": int(np.isnan(fast["exact"]).sum()),
        "no event": int(((observed.sum(axis=1) == 0) & ~np.isnan(fast["exact"])).sum()),
        "one event": int((observed.sum(axis=1) == 1).sum()),
        "no spare cage": int((np.isnan(fast["f"]) & ~np.isnan(fast["exact"])).sum()),
    }
    print(f"self-check passed on {n_genes} genes ({kinds})")


# ----------------------------------------------------------------------------
# One scenario's fixed design, and one simulated comparison on it
# ----------------------------------------------------------------------------
def draw_design(
    rng: np.random.Generator, n_cages: int, hot_multiplier: float | None
) -> dict:
    """The fixed part of a scenario: who can be hit, and how likely each gene is.

    Returns a dict with, per genome (first axis):
        share        (genomes, genes, cages): the gene's share of the cage's
                     readable genome.  This is the pipeline's "fair share"; the
                     expected count is the cage's total events times it.
        landing_cdf  (genomes, cages, genes + 1): cumulative probability that an
                     arrival lands in gene 0, 1, ..., or between genes (the last
                     slot), used to place events.  Equal to the cumulative
                     ``share`` under the null; in a power scenario the planted
                     gene's slot is ``hot_multiplier`` times wider.
        arrival_scale (genomes, cages): how many arrivals a cage gets per
                     nominal event.  1 under the null; above 1 in a power
                     scenario, because the planted gene adds events on top.

    Example of the fair share: a gene readable over 450 bases in a cage that
    reads 900,000 bases of the genome has share 0.0005; if that cage collects 2
    events in the genome, the gene expects 0.001.
    """
    gene_bp = np.maximum(
        MIN_GENE_BP,
        rng.lognormal(np.log(MEDIAN_GENE_BP), GENE_BP_SIGMA, size=(N_GENOMES, N_GENES)),
    )
    if hot_multiplier is not None:
        gene_bp[0, 0] = MEDIAN_GENE_BP  # the planted gene: 900 bases, first genome
    genic = gene_bp.sum(axis=1)  # bases inside genes, per genome
    intergenic_bp = genic * INTERGENIC_SHARE / (1.0 - INTERGENIC_SHARE)
    # Each cage reads its own random fraction of each gene and of the stretch
    # between genes.  Drawn per gene AND cage: one draw per cage would cancel
    # out of every gene's share and make all cages identical for the test.
    readable = rng.uniform(MIN_READABLE, 1.0, size=(N_GENOMES, N_GENES, n_cages))
    gene_cov = gene_bp[:, :, None] * readable
    inter_cov = intergenic_bp[:, None] * rng.uniform(
        MIN_READABLE, 1.0, size=(N_GENOMES, n_cages)
    )
    total_cov = gene_cov.sum(axis=1) + inter_cov  # (genomes, cages)
    share = gene_cov / total_cov[:, None, :]

    # Where an arrival lands: proportional to readable bases, the planted gene
    # counting hot_multiplier times.
    weight = np.concatenate(
        [np.swapaxes(gene_cov, 1, 2), inter_cov[:, :, None]], axis=2
    )  # (genomes, cages, genes + 1)
    arrival_scale = np.ones((N_GENOMES, n_cages))
    if hot_multiplier is not None:
        extra = (hot_multiplier - 1.0) * weight[0, :, 0]
        arrival_scale[0] = (total_cov[0] + extra) / total_cov[0]
        weight[0, :, 0] *= hot_multiplier
    landing_cdf = np.cumsum(weight, axis=2)
    landing_cdf /= landing_cdf[:, :, -1:]
    return {
        "share": share,
        "landing_cdf": landing_cdf,
        "arrival_scale": arrival_scale,
        "n_cages": n_cages,
    }


def simulate_comparison(
    rng: np.random.Generator,
    design: dict,
    *,
    events_per_cage: float,
    heterogeneous: bool,
    burst: bool,
) -> tuple[np.ndarray, np.ndarray]:
    """One simulated comparison: events per gene and cage, and their expectations.

    Args:
        design: ``draw_design``'s output (fixed for the scenario).
        events_per_cage: mean events one cage collects in one genome.
        heterogeneous: multiply each (genome, cage) rate by a Gamma(1, 1) draw.
        burst: events arrive in bursts of 1 + Poisson(1) into one gene and cage,
            with half as many arrivals, so the mean number of events is the same.

    Returns:
        (observed, expected), each of shape (genomes * genes, cages), genomes
        stacked along the first axis.  ``expected`` is the pipeline's: the
        cage's total events in the genome (between genes included) times the
        gene's share of the cage's readable genome.
    """
    n_cages = design["n_cages"]
    rate = np.full((N_GENOMES, n_cages), events_per_cage)
    if heterogeneous:
        rate = rate * rng.gamma(1.0, 1.0, size=rate.shape)
    rate = rate * design["arrival_scale"]
    arrivals = rng.poisson(rate / 2.0 if burst else rate)  # (genomes, cages)

    observed = np.zeros((N_GENOMES, N_GENES, n_cages))
    totals = np.zeros(
        (N_GENOMES, n_cages)
    )  # every event of the cage, as the pipeline counts
    genome_idx, cage_idx = np.nonzero(arrivals)
    for g, c in zip(genome_idx, cage_idx):
        n = int(arrivals[g, c])
        # which gene each arrival lands in; the last slot is "between genes"
        slot = np.searchsorted(design["landing_cdf"][g, c], rng.random(n), side="right")
        size = 1 + rng.poisson(1.0, size=n) if burst else np.ones(n, dtype=int)
        totals[g, c] = size.sum()
        in_gene = slot < N_GENES
        np.add.at(observed[g, :, c], slot[in_gene], size[in_gene])
    expected = design["share"] * totals[:, None, :]
    return (
        observed.reshape(N_GENOMES * N_GENES, n_cages),
        expected.reshape(N_GENOMES * N_GENES, n_cages),
    )


def judge_comparison(observed: np.ndarray, expected: np.ndarray) -> dict:
    """Run Test A and its correction on one simulated comparison, under each rule.

    Each of the three p-values is corrected with BH over every gene that has
    one (``test_every_gene`` does the same: a column's family is its tested
    genes).  Returns the counts the scenario table is built from: genes called
    under each rule, single-event genes and how many of them were called, and
    whether gene 0 (the planted gene of a power scenario) was called.
    """
    p = vs_genome_p_values(observed, expected)
    events = observed.sum(axis=1)
    single = ~np.isnan(p["exact"]) & (events == 1)
    out = {"single_event_genes": int(single.sum())}
    for rule in RULES:
        members = ~np.isnan(p[rule])  # every examined gene with this p-value
        called = np.zeros(len(events), dtype=bool)
        if members.any():
            called[members] = (
                multipletests(p[rule][members], method="fdr_bh")[1] < ALPHA
            )
        out[f"genes_called_{rule}"] = int(called.sum())
        out[f"single_event_called_{rule}"] = int((called & single).sum())
        out[f"gene0_called_{rule}"] = bool(called[0])
    return out


# ----------------------------------------------------------------------------
# The scenario grid and the run
# ----------------------------------------------------------------------------
def scenario_grid() -> list[dict]:
    """The plan's 32 scenarios, in a fixed order (the order feeds the seeds)."""
    grid = []
    for events in (0.3, 1.0, 3.0, 10.0):
        for cages in (8, 16):
            for heterogeneous in (False, True):
                grid.append(
                    dict(
                        kind="no_signal",
                        events_per_cage=events,
                        n_cages=cages,
                        heterogeneous=heterogeneous,
                        burst=False,
                        hot_multiplier=None,
                        n_comparisons=N_NULL_COMPARISONS,
                    )
                )
    for events in (1.0, 10.0):
        for cages in (8, 16):
            grid.append(
                dict(
                    kind="burst",
                    events_per_cage=events,
                    n_cages=cages,
                    heterogeneous=False,
                    burst=True,
                    hot_multiplier=None,
                    n_comparisons=N_NULL_COMPARISONS,
                )
            )
    for events in (1.0, 10.0):
        for cages in (8, 16):
            for multiplier in (10.0, 30.0, 100.0):
                grid.append(
                    dict(
                        kind="power",
                        events_per_cage=events,
                        n_cages=cages,
                        heterogeneous=False,
                        burst=False,
                        hot_multiplier=multiplier,
                        n_comparisons=N_POWER_COMPARISONS,
                    )
                )
    return grid


def run_scenario(job: tuple[int, dict]) -> dict:
    """Simulate one scenario and boil it down to one row of the results table."""
    index, scenario = job
    t0 = time.time()
    rng = np.random.default_rng([SEED, index])  # one independent stream per scenario
    design = draw_design(rng, scenario["n_cages"], scenario["hot_multiplier"])
    rows = []
    for _ in range(scenario["n_comparisons"]):
        observed, expected = simulate_comparison(
            rng,
            design,
            events_per_cage=scenario["events_per_cage"],
            heterogeneous=scenario["heterogeneous"],
            burst=scenario["burst"],
        )
        rows.append(judge_comparison(observed, expected))
    runs = pd.DataFrame(rows)
    n = len(runs)
    row = {
        "scenario": index,
        "kind": scenario["kind"],
        "events_per_cage": scenario["events_per_cage"],
        "n_cages": scenario["n_cages"],
        "cage_rates": "gamma" if scenario["heterogeneous"] else "equal",
        "hot_multiplier": scenario["hot_multiplier"],
        "n_comparisons": n,
        "mean_single_event_genes": runs["single_event_genes"].mean(),
    }
    for rule in RULES:
        if scenario["kind"] == "power":
            # a call of an unplanted gene is the false one here
            false_calls = runs[f"genes_called_{rule}"] - runs[f"gene0_called_{rule}"]
        else:
            false_calls = runs[f"genes_called_{rule}"]
        with_call = int((false_calls > 0).sum())
        interval = binomtest(with_call, n).proportion_ci(
            confidence_level=0.95, method="exact"
        )
        row[f"share_with_false_call_{rule}"] = with_call / n
        row[f"ci_low_{rule}"] = interval.low
        row[f"ci_high_{rule}"] = interval.high
        row[f"mean_false_calls_{rule}"] = false_calls.mean()
        row[f"mean_single_event_called_{rule}"] = runs[
            f"single_event_called_{rule}"
        ].mean()
        row[f"planted_gene_called_share_{rule}"] = (
            runs[f"gene0_called_{rule}"].mean()
            if scenario["kind"] == "power"
            else np.nan
        )
    # The pass rule, for the no-signal scenarios and the rule that ships only.
    row["passes"] = (
        "yes"
        if scenario["kind"] == "no_signal" and row["ci_low_exact"] <= ALPHA
        else "no" if scenario["kind"] == "no_signal" else "not_judged"
    )
    row["seconds"] = round(time.time() - t0)
    return row


def put_the_test_on_trial(out_path: Path, processes: int) -> pd.DataFrame:
    """Run every scenario, save the table after each one, return it in grid order.

    Scenarios run side by side; each has its own random stream (seeded by its
    place in the grid), so the table is the same whatever ``processes`` is.
    """
    jobs = list(enumerate(scenario_grid()))
    done = []
    start = time.time()
    with multiprocessing.Pool(processes) as pool:
        for row in pool.imap_unordered(run_scenario, jobs):
            done.append(row)
            table = pd.DataFrame(done).sort_values("scenario")
            table.to_csv(out_path, sep="\t", index=False)
            print(
                f"[{len(done):>2}/{len(jobs)}] scenario {row['scenario']:>2} {row['kind']:<9} "
                f"events {row['events_per_cage']:>4} cages {row['n_cages']:>2} "
                f"{row['cage_rates']} x{row['hot_multiplier']}: {row['seconds']} s "
                f"(elapsed {(time.time() - start) / 60:.1f} min)",
                flush=True,
            )
    return pd.DataFrame(done).sort_values("scenario").reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--self-check-only",
        action="store_true",
        help="compare the array form of the formulas with gene_vs_genome and stop",
    )
    parser.add_argument(
        "--processes", type=int, default=1, help="scenarios simulated at once"
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).with_name("gene_test_null_simulation_results.tsv"),
        help="where the results table is written",
    )
    args = parser.parse_args()
    self_check(np.random.default_rng([SEED, 999]))
    if args.self_check_only:
        return
    table = put_the_test_on_trial(args.out, args.processes)
    null = table[table["kind"] == "no_signal"]
    print(f"\nwrote {len(table)} scenarios to {args.out}")
    print(
        f"no-signal scenarios passing the rule for the exact p-value: "
        f"{int((null['passes'] == 'yes').sum())} of {len(null)}"
    )
    # the burst rows cannot fail the rule, so they are printed where they
    # cannot be missed: the exact p has no discount for events that arrive
    # together
    burst = table[table["kind"] == "burst"]
    print("burst scenarios (no pass rule), share of comparisons with a false call:")
    for _, row in burst.iterrows():
        print(
            f"  events {row['events_per_cage']:>4} cages {row['n_cages']:>2}: "
            + ", ".join(
                f"{rule} {row[f'share_with_false_call_{rule}']:.3f}" for rule in RULES
            )
        )


if __name__ == "__main__":
    main()
