#!/usr/bin/env python3
"""Put the between-group gene test (Test B) and its correction family on trial.

The question.  ``poisson_rate_tests.test_every_gene`` reports an exact p-value
for Test B (the two-sided binomial test of how a gene's events split between
the groups) and corrects it only over the genes that could reach significance
at all (Tarone's rule on each gene's best possible exact p-value).  Does that
keep its promise?  Under "no gene differs between the groups" a comparison
should hold a gene at q < 0.05 at most 5 % of the time.  This is checked here
on made-up counts, where the truth is known.

What is simulated.  Two groups of cages, 20 genomes of 2,000 genes each.  Every
cage reads its own random part of every gene.  Events fall on readable bases at
ONE rate per base, the same in both groups (the null: no gene is special, no
group is special).  Then, per simulated comparison:

    1. Test B's three p-values for every gene with an event: the exact one
       (the result) and the discounted statistic on chi-square and on F (the
       two second opinions), all in array form; ``self_check`` proves they
       equal the package's.
    2. Each such gene's best possible exact p.
    3. Tarone's family from those best cases (``tarone_family``, the
       package's own function), and BH over that family for each of the
       three p-values.
    4. Any gene at q < 0.05 is a false call.

Four rules are recorded side by side:

* ``exact``         the exact p over the exact family.  THE RULE THAT SHIPS,
                    and the only one the pass rule reads.
* ``chi2``, ``f``   the two second opinions over the same family.
* ``f_own_family``  the F p-value with the family found from its own F best
                    case.  This is the rule that failed on 2026-12-02 (6.45 %
                    and 9.65 % false calls in two scenarios); it is kept so
                    the reason for the switch to the exact p stays
                    reproducible.

Besides the no-signal scenarios there are burst scenarios (events arrive
several at a time in one gene and cage, recorded, no pass rule) and power
scenarios (one planted gene whose rate in group a is 10, 30 or 100 times its
rate in group b).  READ THE BURST ROWS TOO: the exact p treats every event as
independent, so nothing in it discounts a burst; only the chi2 and F columns
do.  A pass below means "safe when events are independent", not "safe with
bursts".

The grid, the seed and the pass rule are fixed in the plan
(docs/superpowers/plans/2026-12-03-gene-tests-exact-p-values-plan.md, Task 6)
and must not be changed to make a scenario pass.  The models and the grid are
those of the 2026-12-02 run; the seed is new, so the verdict comes from counts
nobody has looked at.

Pass rule: for the ``exact`` rule, in each of the 28 no-signal scenarios, the
lower end of the exact 95 % interval of "share of comparisons with at least
one false call" is at or below 0.05.

Added on 2026-12-03 (the plan's addendum, declared before the run).  In the
first 16 no-signal scenarios the family was empty in most comparisons (always
at 0.3 and 1 event per cage and genome), so the rule was hardly tried there.
Two additions:

* 12 denser no-signal scenarios (30, 50 and 100 events per cage and genome),
  appended as positions 32 to 43 so the first 32 rows keep their random
  streams and come out unchanged.
* An exact calculation with no random draw (``exact_chance_of_any_call``):
  for a family of a few genes every combination of splits is listed and the
  chance that BH calls any gene is added up.  ``--exact-families-only`` writes
  it for a declared grid of made-up families.  Its pass rule: at or below
  0.05 in every family that can exist.

Usage:
    python notebooks/gene_test_between_groups_simulation.py --self-check-only
    python notebooks/gene_test_between_groups_simulation.py --exact-families-only
    python notebooks/gene_test_between_groups_simulation.py [--processes 4]
"""

from __future__ import annotations

import argparse
import itertools
import multiprocessing
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import binom, binomtest, chi2
from scipy.stats import f as f_dist
from statsmodels.stats.multitest import multipletests

from alleleflux.scripts.statistics.poisson_rate_tests import (
    best_possible_p_between,
    exact_p_between,
    tarone_family,
    test_every_gene,
)

SEED = 20261203  # the run's one random seed (new: the 2026-12-02 run used 20261202)
ALPHA = 0.05  # the q-value cut-off whose promise is on trial
N_GENOMES = 20  # genomes in one simulated comparison
N_GENES = 2000  # genes per genome, so 40,000 genes per comparison
MEDIAN_GENE_BP = 900.0  # median of the lognormal gene length
GENE_BP_SIGMA = 0.6  # its spread on the log scale
MIN_GENE_BP = 150.0  # shortest gene
INTERGENIC_SHARE = 0.12  # share of a genome that lies between genes
MIN_READABLE = 0.5  # a cage reads between this fraction and all of a gene
N_NULL_COMPARISONS = 2000  # simulated comparisons per no-signal or burst scenario
N_POWER_COMPARISONS = 500  # simulated comparisons per power scenario
CAGE_LAYOUTS = ((8, 8), (16, 12))  # (cages in group a, cages in group b)
# The denser no-signal levels added on 2026-12-03 (plan addendum).  At the
# first run's levels (0.3 to 10 events per cage and genome) the family was
# empty in most comparisons, so the rule was hardly tried; a sizing pilot that
# read the family size only gave mean families of 0.75 to 60 genes here.
DENSER_EVENTS = (30.0, 50.0, 100.0)
# The exact calculation's grid of made-up families (plan addendum, part 2):
# m identical genes, each with n events, group a holding this share of the
# gene's readable bases (16 / 28 is the 16 + 12 cage layout with equal bases).
EXACT_FAMILY_SIZES = (1, 2, 3, 4, 5, 6)
EXACT_EVENTS_PER_GENE = (5, 6, 8, 10, 12, 20)
EXACT_SHARES = (0.5, 0.503, 16 / 28)
# the rule that ships first, then the three recorded beside it
RULES = ("exact", "chi2", "f", "f_own_family")
# scipy's two-sided binomial rule counts a split as "no more likely than the
# one seen" up to this relative slack, so that exact ties are not lost to
# rounding; the array form below must use the same number
TIE_SLACK = 1.0 + 1e-7


# ----------------------------------------------------------------------------
# The test's formulas, for many genes at once
# ----------------------------------------------------------------------------
def exact_two_sided(
    events_a: np.ndarray, n_events: np.ndarray, share_a: np.ndarray
) -> np.ndarray:
    """The exact between-group p for many genes: array form of ``exact_p_between``.

    Args:
        events_a: the gene's events in group a (whole numbers).
        n_events: the gene's events in both groups together (at least 1).
        share_a: group a's share of the gene's readable bases (0 to 1).

    Returns:
        One p-value per gene: the summed binomial probability of every split
        of the gene's events that is no more likely than the split seen.

    Genes are handled together by their number of events: for n events there
    are n + 1 possible splits, so one small table of probabilities per group
    of genes.  Example: 5 events, all in group a, equal shares -> the splits
    5-0 and 0-5 each have probability 0.03125 and nothing is rarer: 0.0625.
    """
    k = np.asarray(events_a, dtype=np.int64)
    n = np.asarray(n_events, dtype=np.int64)
    share = np.asarray(share_a, dtype="float64")
    out = np.empty(len(n))
    for total in np.unique(n):
        rows = np.flatnonzero(n == total)
        j = np.arange(total + 1)
        # log of the binomial probability of j events in group a, per gene
        log_choose = gammaln(total + 1) - gammaln(j + 1) - gammaln(total - j + 1)
        log_pmf = (
            log_choose[None, :]
            + j[None, :] * np.log(share[rows, None])
            + (total - j)[None, :] * np.log1p(-share[rows, None])
        )
        pmf = np.exp(log_pmf)
        seen = pmf[np.arange(len(rows)), k[rows]]
        as_rare = pmf <= seen[:, None] * TIE_SLACK
        out[rows] = np.minimum(1.0, (pmf * as_rare).sum(axis=1))
    return out


def between_groups_p_values(
    observed: np.ndarray, bases: np.ndarray, in_a: np.ndarray
) -> dict:
    """Test B's numbers for many genes at once.

    Args:
        observed: events per gene and cage, shape (genes, cages); every gene
            given here must hold at least one event.
        bases: readable bases per gene and cage, same shape, all above 0.
        in_a: boolean per cage, True for the cages of group a.

    Returns:
        A dict of arrays, one value per gene:
        ``exact``       the exact p (``exact_p_between``), the result;
        ``chi2``, ``f`` the discounted statistic on chi-square(1) and on
                        F(1, cages - 2), the second opinions;
        ``best``        the smallest exact p any split of the gene's events
                        could give (``best_possible_p_between``): the smaller
                        of "all in a" and "all in b";
        ``best_f``      the F best case of the rule that failed on 2026-12-02:
                        the statistic 2 * n * ln(1 / smaller share of bases)
                        on F(1, cages - 2).  Recorded variant only.

    The second opinions follow ``group_vs_group`` row by row: one rate per
    group (events over readable bases), the pooled rate, the statistic
    2 * (O_a ln(r_a / r_0) + O_b ln(r_b / r_0)) with a zero count adding
    nothing, the dispersion max(1, Pearson X2 / (cages - 2)) against each
    cage's fitted count.  ``self_check`` proves everything but ``best_f``
    agrees with the package gene by gene.

    Example: 8 + 8 cages of 100 bases, one event in each of four cages of
    group a -> exact = best = 2 * 0.5 ** 4 = 0.125; statistic 2 * 4 ln 2 =
    5.55, dispersion 1, chi2 0.0185, f = best_f = F.sf(5.55, 1, 14) = 0.034.
    """
    o = np.asarray(observed, dtype="float64")
    length = np.asarray(bases, dtype="float64")
    df_resid = o.shape[1] - 2
    big_oa, big_ob = o[:, in_a].sum(axis=1), o[:, ~in_a].sum(axis=1)
    big_la, big_lb = length[:, in_a].sum(axis=1), length[:, ~in_a].sum(axis=1)
    n = big_oa + big_ob
    share_a = big_la / (big_la + big_lb)
    exact = exact_two_sided(big_oa, n, share_a)
    # the gene's best case: every event in one group, whichever is rarer
    best = np.minimum(
        exact_two_sided(n, n, share_a), exact_two_sided(np.zeros_like(n), n, share_a)
    )
    rate_a, rate_b = big_oa / big_la, big_ob / big_lb
    pooled = n / (big_la + big_lb)
    # each event votes ln(own group's rate / pooled rate); a group with no
    # event casts no vote (0 * ln 0 is 0 in the limit)
    with np.errstate(divide="ignore", invalid="ignore"):
        vote_a = np.where(big_oa > 0, big_oa * np.log(rate_a / pooled), 0.0)
        vote_b = np.where(big_ob > 0, big_ob * np.log(rate_b / pooled), 0.0)
    lrt = 2.0 * (vote_a + vote_b)
    # cage agreement: every cage against its own group's rate times its bases
    fitted = np.where(in_a[None, :], rate_a[:, None], rate_b[:, None]) * length
    with np.errstate(divide="ignore", invalid="ignore"):
        cells = np.where(fitted > 0, (o - fitted) ** 2 / fitted, 0.0)
    phi = np.maximum(1.0, cells.sum(axis=1) / df_resid)
    smaller_share = np.minimum(big_la, big_lb) / (big_la + big_lb)
    return {
        "exact": exact,
        "chi2": chi2.sf(lrt / phi, 1),
        "f": f_dist.sf(lrt / phi, 1, df_resid),
        "best": best,
        "best_f": f_dist.sf(2.0 * n * np.log(1.0 / smaller_share), 1, df_resid),
    }


def calls_under_each_rule(p: dict) -> tuple[dict, dict]:
    """Which genes each rule calls at q < ALPHA, and the two families' sizes.

    ``p`` is ``between_groups_p_values``'s output.  The three shipped columns
    (exact, chi2, f) are corrected with BH over ONE family, Tarone's rule on
    the exact best case, exactly as ``test_every_gene`` does.  The recorded
    variant ``f_own_family`` corrects the F p-value over Tarone's family of
    the F best case.

    Returns (called, family): ``called[rule]`` is a boolean array over the
    genes; ``family`` holds ``size``, ``K`` (exact family) and ``size_f_own``,
    ``K_f_own``.
    """
    in_family, k = tarone_family(p["best"], ALPHA)
    in_family_f, k_f = tarone_family(p["best_f"], ALPHA)
    plan = {
        "exact": (p["exact"], in_family),
        "chi2": (p["chi2"], in_family),
        "f": (p["f"], in_family),
        "f_own_family": (p["f"], in_family_f),
    }
    called = {}
    for rule, (values, members) in plan.items():
        hit = np.zeros(len(values), dtype=bool)
        if members.any():
            hit[members] = multipletests(values[members], method="fdr_bh")[1] < ALPHA
        called[rule] = hit
    family = {
        "size": int(in_family.sum()),
        "K": int(k),
        "size_f_own": int(in_family_f.sum()),
        "K_f_own": int(k_f),
    }
    return called, family


def self_check(rng: np.random.Generator, n_genes: int = 300) -> None:
    """Stop unless the array formulas give the package's table, gene by gene.

    300 random genes over 9 + 7 cages with unequal readable bases: counts of 0
    to 3 per cage, at least one event per gene, so single-event genes, genes
    with all events in one group and genes with events piled in one cage all
    occur.  The same genes are handed to the package's ``test_every_gene`` as
    one genome, and its table must agree with this script on the three
    p-values, the best case, who is in the family, and who is called under
    each shipped column.  Raises AssertionError on the first difference.
    """
    n_a, n_b = 9, 7
    n_cages = n_a + n_b
    in_a = np.arange(n_cages) < n_a
    bases = rng.uniform(100.0, 2000.0, size=(n_genes, n_cages))
    observed = rng.poisson(0.15, size=(n_genes, n_cages)).astype(float)
    observed[observed.sum(axis=1) == 0, 0] = 1.0  # every gene holds an event
    observed[:20, 3] += 5.0  # some genes with a pile in one cage (dispersion > 1)
    # ten genes with two extra events in every cage of group a: lopsided enough
    # to be called, so the comparison of calls below is not a comparison of
    # two empty sets
    observed[20:30, :n_a] += 2.0
    p = between_groups_p_values(observed, bases, in_a)
    called, family = calls_under_each_rule(p)
    # the same genes as the package's two input tables (one genome, "M")
    cage = np.tile(np.arange(n_cages), n_genes)
    gene = np.repeat(np.arange(n_genes), n_cages)
    gene_cage = pd.DataFrame(
        {
            "mag_id": "M",
            "gene_id": [f"g{i:04d}" for i in gene],
            "group": np.where(in_a[cage], "a", "b"),
            "replicate": [f"c{c:02d}" for c in cage],
            "n_de_novo": observed.ravel(),
            "n_de_novo_strict": observed.ravel(),
            "covered_bp": bases.ravel(),
            "gene_length": 2000,
            "entered": True,
            "covered_fraction": bases.ravel() / 2000.0,
        }
    )
    cage_totals = pd.DataFrame(
        {
            "mag_id": "M",
            "group": np.where(in_a, "a", "b"),
            "replicate": [f"c{c:02d}" for c in range(n_cages)],
            "n_de_novo_total": observed.sum(axis=0),
            "covered_bp_total": bases.sum(axis=0) * 3.0,
        }
    )
    table = test_every_gene(
        gene_cage,
        cage_totals,
        ("a", "b"),
        min_cages=min(n_a, n_b),
        fdr_by_mag=False,
        alpha=ALPHA,
    )
    assert table["gene_id"].tolist() == [f"g{i:04d}" for i in range(n_genes)]
    for kind in ("exact", "chi2", "f"):
        want = table[f"p_value_{kind}_between"].to_numpy()
        assert np.allclose(p[kind], want, rtol=1e-9, atol=0), (kind, p[kind], want)
        q = table[f"q_value_{kind}_between"].to_numpy()
        # NaN < ALPHA is False, so a gene outside the family is never "called"
        with np.errstate(invalid="ignore"):
            assert np.array_equal(called[kind], q < ALPHA), kind
    assert np.allclose(
        p["best"], table["p_value_best_between"].to_numpy(), rtol=1e-9, atol=0
    )
    # who is in the family, gene by gene (the same genes, not only as many)
    in_package_family = table["q_value_exact_between"].notna().to_numpy()
    in_script_family, _ = tarone_family(p["best"], ALPHA)
    assert np.array_equal(in_package_family, in_script_family)
    assert int(in_package_family.sum()) == family["size"]
    assert (p["exact"] >= p["best"] * (1 - 1e-9)).all()
    assert called["exact"].sum() >= 10, "the lopsided genes were not called"
    print(
        f"self-check passed on {n_genes} genes (family of {family['size']}, "
        f"K {family['K']}; called by exact {int(called['exact'].sum())}, "
        f"chi2 {int(called['chi2'].sum())}, f {int(called['f'].sum())})"
    )


# ----------------------------------------------------------------------------
# One scenario's fixed design, and one simulated comparison on it
# ----------------------------------------------------------------------------
# ----------------------------------------------------------------------------
# The exact calculation: a family's false-call chance without any random draw
# ----------------------------------------------------------------------------
def exact_chance_of_any_call(totals, share_a, alpha: float = ALPHA) -> float:
    """The exact chance that BH calls any gene of one family when no gene differs.

    Args:
        totals: each family gene's events in both groups together.
        share_a: group a's share of each gene's readable bases (0 to 1).
        alpha: the q-value cut-off.

    Returns:
        The probability, under "no group difference", that at least one gene
        of the family reads q < alpha.

    Why this can be computed instead of simulated.  The family is chosen from
    the totals, so it is fixed here.  With no group difference each of a
    gene's events lands in group a with chance ``share_a``, so its count in
    group a is binomial, independently of the other genes.  Every combination
    of splits is listed, its probability is the product of the genes'
    binomial probabilities, and the probabilities of the combinations in
    which BH calls a gene are added up.  No random number is used.

    One shortcut, which changes nothing: all of a gene's splits with p at or
    above alpha are lumped into one outcome with p = 1.  Such a gene cannot be
    called (q is never below p), and in BH's formula ``q_(i) = min over j >= i
    of p_(j) * m / j`` its own term is at least alpha, so it cannot pull
    another gene's q below alpha either.

    Example: two genes of 6 events with equal shares.  Each has two splits
    below 0.05 (6-0 and 0-6, p 0.03125, probability 0.015625 each).  One
    extreme gene: q = 0.0625, no call.  Both extreme: q = 0.03125, a call.
    Chance = (2 * 0.015625) ** 2 = 0.00098.
    """
    outcomes = []  # per gene: (the p-values it can show, their probabilities)
    for n, share in zip(totals, share_a):
        n, share = int(n), float(share)
        in_a = np.arange(n + 1)
        chance = binom.pmf(in_a, n, share)
        # the package's own exact p for every split of this gene's events
        p = np.array(
            [exact_p_between(int(k), n - int(k), share, 1.0 - share) for k in in_a]
        )
        small = p < alpha
        outcomes.append(
            (
                list(p[small]) + [1.0],  # the lump: every split that cannot matter
                list(chance[small]) + [float(chance[~small].sum())],
            )
        )
    # Every combination of the genes' outcomes.  Six genes of 20 events have
    # 13 outcomes each, 4.8 million combinations, so they are judged as arrays:
    # the first gene's outcomes one at a time, the other genes' as one grid.
    rest_p = np.array(list(itertools.product(*(v for v, _ in outcomes[1:]))))
    rest_chance = np.prod(
        np.array(list(itertools.product(*(c for _, c in outcomes[1:])))), axis=1
    )
    total = 0.0
    for p_first, chance_first in zip(*outcomes[0]):
        p_values = np.column_stack([np.full(len(rest_p), p_first), rest_p])
        called = bh_calls_any_gene(p_values, alpha)
        total += chance_first * float(rest_chance[called].sum())
    return total


def bh_calls_any_gene(p_values: np.ndarray, alpha: float = ALPHA) -> np.ndarray:
    """Per row of p-values (one row = one family): does BH call any gene at q < alpha?

    BH's q-value of the j-th smallest of m p-values is the smallest
    ``p_(i) * m / i`` over i >= j, so some q is below alpha exactly when some
    ``p_(i) * m / i`` is.  Sorting each row and dividing by ``i / m`` answers
    that for millions of rows at once.  ``check_the_exact_calculator`` proves
    it equal to ``multipletests(..., "fdr_bh")`` row by row.

    Example, m = 2: p = (0.03125, 1) -> 0.0625 and 1, no call;
    p = (0.03125, 0.03125) -> 0.0625 and 0.03125, a call.
    """
    p_values = np.atleast_2d(np.asarray(p_values, dtype="float64"))
    m = p_values.shape[1]
    return (np.sort(p_values, axis=1) / (np.arange(1, m + 1) / m) < alpha).any(axis=1)


def tabulate_the_exact_chances() -> pd.DataFrame:
    """The exact false-call chance for every made-up family of the declared grid.

    One row per (genes in the family, events per gene, share): the gene's best
    possible p, whether m such genes can form a family at all, and the exact
    chance of any false call.  Tarone's rule keeps a gene only when its best
    case is at or below ``ALPHA / K`` and the family never holds more than K
    genes, so m identical genes can be a family only when their best case is
    at or below ``ALPHA / m``; the other rows are kept in the table, marked,
    with a blank chance.
    """
    rows = []
    for m in EXACT_FAMILY_SIZES:
        for n in EXACT_EVENTS_PER_GENE:
            for share in EXACT_SHARES:
                best = best_possible_p_between(n, share, 1.0 - share)
                possible = best <= ALPHA / m
                rows.append(
                    {
                        "genes_in_family": m,
                        "events_per_gene": n,
                        "share_a": round(share, 6),
                        "best_possible_p": best,
                        "can_be_a_family": "yes" if possible else "no",
                        "chance_of_any_false_call": (
                            exact_chance_of_any_call([n] * m, [share] * m)
                            if possible
                            else np.nan
                        ),
                    }
                )
    return pd.DataFrame(rows)


def check_the_exact_calculator(rng: np.random.Generator) -> None:
    """Prove ``exact_chance_of_any_call`` on families small enough to do by hand.

    Three closed forms and one comparison with random draws; raises
    AssertionError on the first difference.

    * One gene, 6 events, equal shares.  Alone in its family, q = p.  Only the
      splits 6-0 and 0-6 read below 0.05 (0.03125), so the chance of a call is
      their summed probability, 2 * 0.5 ** 6 = 0.03125.
    * One gene, 5 events, share 0.503.  Only "all five in b" reads below 0.05
      (0.0303; "all five in a" reads 0.0625), so the chance is 0.497 ** 5.
    * Two genes of 6 events, equal shares.  One extreme gene reads q =
      0.03125 * 2 = 0.0625, no call; both extreme read q = 0.03125 each.  So
      the chance is 0.03125 ** 2.
    * Three unlike genes against 20,000 random comparisons (the draws'
      standard error is about 0.001, so 0.005 is a wide margin).
    """
    assert np.isclose(exact_chance_of_any_call([6], [0.5]), 2 * 0.5**6, rtol=1e-12)
    assert np.isclose(exact_chance_of_any_call([5], [0.503]), 0.497**5, rtol=1e-12)
    assert np.isclose(
        exact_chance_of_any_call([6, 6], [0.5, 0.5]), 0.03125**2, rtol=1e-12
    )
    totals = np.array([6, 8, 10])
    shares = np.array([0.5, 0.55, 0.45])
    exact = exact_chance_of_any_call(totals, shares)
    n_draws = 20_000
    in_a = rng.binomial(totals, shares, size=(n_draws, len(totals)))
    with_call = 0
    for row in in_a:
        p_values = exact_two_sided(row, totals, shares)
        by_library = bool((multipletests(p_values, method="fdr_bh")[1] < ALPHA).any())
        # the calculator's own way of asking must agree on every single draw
        assert bh_calls_any_gene(p_values).item() == by_library, p_values
        with_call += by_library
    drawn = with_call / n_draws
    assert abs(drawn - exact) < 0.005, (drawn, exact)
    print(
        f"exact calculator check passed (three-gene family: exact {exact:.5f}, "
        f"{n_draws:,} draws {drawn:.5f})"
    )


def draw_design(
    rng: np.random.Generator, n_a: int, n_b: int, hot_multiplier: float | None
) -> dict:
    """The fixed part of a scenario: gene sizes, what each cage reads, where events land.

    Returns a dict with:
        gene_cov     (genomes, genes, cages): readable bases of each gene in
                     each cage (the test's denominator).
        landing_cdf  (genomes, cages, genes + 1): cumulative probability that an
                     arrival in that cage lands in gene 0, 1, ... or between
                     genes (the last slot).  Proportional to readable bases, so
                     every base has the same rate; in a power scenario the
                     planted gene's slot is ``hot_multiplier`` times wider in
                     the cages of group a only.
        arrival_scale (genomes, cages): arrivals per nominal event.  1 except in
                     a power scenario, where the planted gene adds events on top
                     in group a so that every other gene keeps its rate.
        in_a         (cages,): True for the cages of group a (the first n_a).

    Example: a gene readable over 450 bases in a cage that reads 900,000 bases
    of its genome catches an arrival with probability 0.0005.
    """
    n_cages = n_a + n_b
    in_a = np.arange(n_cages) < n_a
    gene_bp = np.maximum(
        MIN_GENE_BP,
        rng.lognormal(np.log(MEDIAN_GENE_BP), GENE_BP_SIGMA, size=(N_GENOMES, N_GENES)),
    )
    if hot_multiplier is not None:
        gene_bp[0, 0] = MEDIAN_GENE_BP  # the planted gene: 900 bases, first genome
    genic = gene_bp.sum(axis=1)
    intergenic_bp = genic * INTERGENIC_SHARE / (1.0 - INTERGENIC_SHARE)
    # each cage reads its own random fraction of each gene and of the stretch
    # between genes (one draw per gene AND cage, so cages differ gene by gene)
    readable = rng.uniform(MIN_READABLE, 1.0, size=(N_GENOMES, N_GENES, n_cages))
    gene_cov = gene_bp[:, :, None] * readable
    inter_cov = intergenic_bp[:, None] * rng.uniform(
        MIN_READABLE, 1.0, size=(N_GENOMES, n_cages)
    )
    total_cov = gene_cov.sum(axis=1) + inter_cov  # (genomes, cages)
    weight = np.concatenate(
        [np.swapaxes(gene_cov, 1, 2), inter_cov[:, :, None]], axis=2
    )  # (genomes, cages, genes + 1)
    arrival_scale = np.ones((N_GENOMES, n_cages))
    if hot_multiplier is not None:
        # the planted gene mutates hot_multiplier times faster in group a only
        extra = (hot_multiplier - 1.0) * weight[0, :, 0] * in_a
        arrival_scale[0] = (total_cov[0] + extra) / total_cov[0]
        weight[0, in_a, 0] *= hot_multiplier
    landing_cdf = np.cumsum(weight, axis=2)
    landing_cdf /= landing_cdf[:, :, -1:]
    return {
        "gene_cov": gene_cov,
        "landing_cdf": landing_cdf,
        "arrival_scale": arrival_scale,
        "in_a": in_a,
    }


def simulate_comparison(
    rng: np.random.Generator,
    design: dict,
    *,
    events_per_cage: float,
    heterogeneous: bool,
    burst: bool,
) -> np.ndarray:
    """One simulated comparison: events per genome, gene and cage.

    Args:
        design: ``draw_design``'s output (fixed for the scenario).
        events_per_cage: mean events one cage collects in one genome.
        heterogeneous: multiply each (genome, cage) rate by a Gamma(1, 1) draw,
            so cages differ a lot while the two groups stay alike on average.
        burst: events arrive in bursts of 1 + Poisson(1) into one gene and cage,
            with half as many arrivals, so the mean number of events is the same.

    Returns:
        observed, shape (genomes, genes, cages).  Events that land between
        genes belong to no gene and are dropped (Test B never reads them).
    """
    n_cages = design["in_a"].size
    rate = np.full((N_GENOMES, n_cages), events_per_cage)
    if heterogeneous:
        rate = rate * rng.gamma(1.0, 1.0, size=rate.shape)
    rate = rate * design["arrival_scale"]
    arrivals = rng.poisson(rate / 2.0 if burst else rate)
    observed = np.zeros((N_GENOMES, N_GENES, n_cages))
    for g, c in zip(*np.nonzero(arrivals)):
        n = int(arrivals[g, c])
        # which gene each arrival lands in; the last slot is "between genes"
        slot = np.searchsorted(design["landing_cdf"][g, c], rng.random(n), side="right")
        size = 1 + rng.poisson(1.0, size=n) if burst else np.ones(n, dtype=int)
        in_gene = slot < N_GENES
        np.add.at(observed[g, :, c], slot[in_gene], size[in_gene])
    return observed


def judge_comparison(observed: np.ndarray, design: dict) -> dict:
    """Run Test B and its correction on one simulated comparison, under each rule.

    One family over the whole comparison (all genomes together), as in a run
    with ``fdr_group_by_mag_id`` off.  Returns the counts one scenario row is
    built from: tested genes, the two families' sizes and K, genes called
    under each rule, and whether the planted gene (genome 0, gene 0) was
    called.
    """
    flat = observed.reshape(N_GENOMES * N_GENES, -1)
    tested = np.flatnonzero(flat.sum(axis=1) > 0)  # Test B needs an event
    out = {
        "tested_genes": int(tested.size),
        "single_event_genes": int((flat[tested].sum(axis=1) == 1).sum()),
    }
    if tested.size == 0:
        out.update(family_size=0, K=1, family_size_f_own=0, K_f_own=1)
        for rule in RULES:
            out[f"genes_called_{rule}"] = 0
            out[f"gene0_called_{rule}"] = False
        return out
    bases = design["gene_cov"].reshape(N_GENOMES * N_GENES, -1)[tested]
    p = between_groups_p_values(flat[tested], bases, design["in_a"])
    called, family = calls_under_each_rule(p)
    out.update(
        family_size=family["size"],
        K=family["K"],
        family_size_f_own=family["size_f_own"],
        K_f_own=family["K_f_own"],
    )
    for rule in RULES:
        out[f"genes_called_{rule}"] = int(called[rule].sum())
        # the planted gene is flat index 0; it is in `tested` only with an event
        out[f"gene0_called_{rule}"] = bool(tested[0] == 0 and called[rule][0])
    return out


# ----------------------------------------------------------------------------
# The scenario grid and the run
# ----------------------------------------------------------------------------
def scenario_grid() -> list[dict]:
    """The plan's 44 scenarios in a fixed order (the position feeds the seed)."""
    grid = []
    for events in (0.3, 1.0, 3.0, 10.0):
        for cages in CAGE_LAYOUTS:
            for heterogeneous in (False, True):
                grid.append(
                    dict(
                        kind="no_signal",
                        events_per_cage=events,
                        cages=cages,
                        heterogeneous=heterogeneous,
                        burst=False,
                        hot_multiplier=None,
                        n_comparisons=N_NULL_COMPARISONS,
                    )
                )
    for events in (1.0, 10.0):
        for cages in CAGE_LAYOUTS:
            grid.append(
                dict(
                    kind="burst",
                    events_per_cage=events,
                    cages=cages,
                    heterogeneous=False,
                    burst=True,
                    hot_multiplier=None,
                    n_comparisons=N_NULL_COMPARISONS,
                )
            )
    for events in (1.0, 10.0):
        for cages in CAGE_LAYOUTS:
            for multiplier in (10.0, 30.0, 100.0):
                grid.append(
                    dict(
                        kind="power",
                        events_per_cage=events,
                        cages=cages,
                        heterogeneous=False,
                        burst=False,
                        hot_multiplier=multiplier,
                        n_comparisons=N_POWER_COMPARISONS,
                    )
                )
    # Positions 32 to 43: the denser no-signal scenarios of 2026-12-03.  They
    # come LAST on purpose: each scenario's random stream is [SEED, position],
    # so the 32 rows above come out exactly as they did before these existed.
    for events in DENSER_EVENTS:
        for cages in CAGE_LAYOUTS:
            for heterogeneous in (False, True):
                grid.append(
                    dict(
                        kind="no_signal",
                        events_per_cage=events,
                        cages=cages,
                        heterogeneous=heterogeneous,
                        burst=False,
                        hot_multiplier=None,
                        n_comparisons=N_NULL_COMPARISONS,
                    )
                )
    return grid


def run_scenario(job: tuple[int, dict]) -> dict:
    """Simulate one scenario and boil it down to one row of the results table."""
    index, scenario = job
    t0 = time.time()
    rng = np.random.default_rng([SEED, index])  # one independent stream per scenario
    n_a, n_b = scenario["cages"]
    design = draw_design(rng, n_a, n_b, scenario["hot_multiplier"])
    runs = pd.DataFrame(
        [
            judge_comparison(
                simulate_comparison(
                    rng,
                    design,
                    events_per_cage=scenario["events_per_cage"],
                    heterogeneous=scenario["heterogeneous"],
                    burst=scenario["burst"],
                ),
                design,
            )
            for _ in range(scenario["n_comparisons"])
        ]
    )
    n = len(runs)
    row = {
        "scenario": index,
        "kind": scenario["kind"],
        "events_per_cage": scenario["events_per_cage"],
        "cages_a": n_a,
        "cages_b": n_b,
        "cage_rates": "gamma" if scenario["heterogeneous"] else "equal",
        "hot_multiplier": scenario["hot_multiplier"],
        "n_comparisons": n,
        "mean_tested_genes": runs["tested_genes"].mean(),
        "mean_single_event_genes": runs["single_event_genes"].mean(),
        # the family that ships (Tarone on the exact best case) ...
        "mean_family_size": runs["family_size"].mean(),
        "mean_K": runs["K"].mean(),
        "share_with_empty_family": float((runs["family_size"] == 0).mean()),
        # ... and the family of the recorded F variant
        "mean_family_size_f_own": runs["family_size_f_own"].mean(),
        "mean_K_f_own": runs["K_f_own"].mean(),
    }
    for rule in RULES:
        calls = runs[f"genes_called_{rule}"]
        planted = runs[f"gene0_called_{rule}"].astype(int)
        # in a power scenario a call of the planted gene is the true one
        false_calls = calls - planted if scenario["kind"] == "power" else calls
        with_call = int((false_calls > 0).sum())
        interval = binomtest(with_call, n).proportion_ci(
            confidence_level=0.95, method="exact"
        )
        row[f"share_with_false_call_{rule}"] = with_call / n
        row[f"ci_low_{rule}"] = interval.low
        row[f"ci_high_{rule}"] = interval.high
        row[f"mean_false_calls_{rule}"] = false_calls.mean()
        row[f"planted_gene_called_share_{rule}"] = (
            planted.mean() if scenario["kind"] == "power" else np.nan
        )
    # the pass rule: the no-signal scenarios and the rule that ships, only
    row["passes"] = (
        "yes"
        if scenario["kind"] == "no_signal" and row["ci_low_exact"] <= ALPHA
        else "no" if scenario["kind"] == "no_signal" else "not_judged"
    )
    row["seconds"] = round(time.time() - t0)
    return row


def put_the_between_group_test_on_trial(out_path: Path, processes: int) -> pd.DataFrame:
    """Run every scenario, save the table after each one, return it in grid order."""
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
                f"events {row['events_per_cage']:>4} cages {row['cages_a']}+{row['cages_b']} "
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
        help="compare the array formulas with the package's functions and stop",
    )
    parser.add_argument(
        "--exact-families-only",
        action="store_true",
        help="write the exact false-call chance of the made-up families and stop",
    )
    parser.add_argument(
        "--processes", type=int, default=1, help="scenarios simulated at once"
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).with_name(
            "gene_test_between_groups_simulation_results.tsv"
        ),
        help="where the results table is written",
    )
    args = parser.parse_args()
    self_check(np.random.default_rng([SEED, 999]))
    check_the_exact_calculator(np.random.default_rng([SEED, 998]))
    if args.self_check_only:
        return
    if args.exact_families_only:
        exact_out = args.out.with_name(
            "gene_test_between_groups_exact_families_results.tsv"
        )
        exact = tabulate_the_exact_chances()
        exact.to_csv(exact_out, sep="\t", index=False)
        kept = exact[exact["can_be_a_family"] == "yes"]
        print(
            f"wrote {len(exact)} made-up families to {exact_out}: {len(kept)} can be "
            f"a family; largest exact chance of a false call "
            f"{kept['chance_of_any_false_call'].max():.5f} (promise {ALPHA})"
        )
        return
    table = put_the_between_group_test_on_trial(args.out, args.processes)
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
            f"  events {row['events_per_cage']:>4} cages {row['cages_a']}+{row['cages_b']}: "
            + ", ".join(
                f"{rule} {row[f'share_with_false_call_{rule}']:.3f}" for rule in RULES
            )
        )


if __name__ == "__main__":
    main()
