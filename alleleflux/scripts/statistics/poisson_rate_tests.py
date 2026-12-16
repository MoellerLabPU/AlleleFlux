"""Two rate tests for de novo events per gene, cage as the replicate.

The question (plan decision 1).  Each cage reports how many new alleles
landed in a gene and how many bases of that gene it could search.  Counts
of 0, 1, 2 over a known amount of searched sequence are Poisson material.

* ``gene_vs_genome`` (Test A, within one group): is this gene a hotspot of
  its own genome?  Per cage, the expected count is the cage's genome-wide
  event rate times the gene's readable bases; the test asks whether the
  gene holds MORE events than that share (one-sided).
* ``group_vs_group`` (Test B, across groups): does the gene collect events
  per readable base faster in one group than in the other (two-sided)?

Three p-values per test.  Genes hold few events (most hold one), and at 3 to
5 events a curve lookup is too rough: five events all in one group read
0.0085 on chi-square where the true probability is 0.0625.  So each test
reports

* ``p_value_exact``, THE RESULT: an exact probability from the counts
  themselves.  Test A: the Poisson upper tail, "this many events or more
  where so many were expected" (``exact_p_excess``).  Test B: the two-sided
  binomial test of how the gene's events split between the groups
  (``exact_p_between``).  Right for any count.  It treats every event as
  independent, so it cannot tell ten events in one cage from ten events in
  ten cages.
* ``p_value_chi2`` and ``p_value_f``, two SECOND OPINIONS: a
  likelihood-ratio test of Poisson counts with an exposure offset, in
  closed form (one or two rate parameters, so no fit can fail), with one
  concession to cages that disagree with each other, an overdispersion
  scale.  They are the only numbers that ask whether the cages agree.

Which genes Test A tests.  Every gene with a non-zero expectation, whether
it collected an event or not.  A gene nobody hit was still examined: it had
the chance to be hit, so it belongs in the multiple-testing family.  Leaving
such genes out would correct only over the genes that were hit, which is
judging luck among the winners.  Example: 200 genes of equal length, eight
cages, three cages hold one event each in three different genes.  Each hit
gene reads exact p = 0.0149.  Corrected over the 3 hit genes, q = 0.0149 and
all three are called; corrected over the 200 examined genes,
q = 0.0149 * 200 / 3 = 0.99 and none is.  A gene with no event has rate
ratio 0 and exact p 1.  Every Test A column is one-sided, so such a gene can
never be called, however many events were expected.  (Test B still leaves a
gene with no event in either group untested: it has nothing to compare.)

Overdispersion (the second opinions only).  A Poisson model trusts its
counts exactly; a cage with a burst of events would make it overconfident.
Pearson's X2 over the residual degrees of freedom estimates how much noisier
the cages are than Poisson predicts (the quasi-Poisson idea); the statistic
is divided by that scale, floored at 1 (cages quieter than Poisson never
make a test MORE confident), and read off two curves: chi-square with 1
degree of freedom, and F(1, spare cages), which also charges for the scale
having been estimated from few cages.  A random cage effect was deliberately
not fitted: with four cages per group its variance estimate is unusable (the
LMM lesson of 2026-10).

Worked case (Test A): three cages observe 3, 0, 1 events where 0.2, 0.14
and 0.5 were expected.  Exact: 4 or more events where 0.84 were due,
p = 0.0107.  Second opinions: rate ratio 4 / 0.84 = 4.76; LRT 6.17; the
cages disagree (X2 5.87 over 2 df -> scale 2.94), so the scaled statistic is
2.10 and the one-sided lookups read 0.074 (chi-square) and 0.142 (F).  The
gap between 0.0107 and 0.142 is one cage with 3 events where 0.2 were
expected while another cage with a similar expectation saw none: the exact
p cannot see that, the second opinions can.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.stats import binomtest, chi2
from scipy.stats import f as f_dist
from scipy.stats import norm, poisson
from scipy.stats import t as t_dist
from statsmodels.stats.multitest import multipletests

NOTE_NO_EVENTS = "no_events"
NOTE_NO_EXPOSURE = "no_exposure"
NOTE_NO_RESIDUAL_DF = (
    "no_residual_df"  # tested, but the dispersion could not be estimated
)


@dataclass(frozen=True)
class RateTest:
    """One test's result: an effect size, the working numbers, three p-values.

    rate_ratio
        Test A: the gene's event rate over its genome's (``sum(o) / sum(e)``);
        Test B: group a's rate over group b's (``inf`` when b has no events,
        ``0`` when a has none).
    deviance
        The likelihood-ratio statistic, 2 * (log-likelihood ratio), before
        the cage-agreement discount.
    dispersion
        The discount: ``max(1, Pearson X2 / df_resid)``.  With no spare cage
        to estimate it from (``df_resid`` 0): 1 in Test A (one kept cage; the
        F lookup is then NaN), NaN in Test B (one cage per group; the gene is
        not tested, note ``no_residual_df``).
    n
        Cages used (after dropping cages with no exposure in Test A).
    note
        ``""`` when tested, else why not: ``no_exposure`` (either test);
        ``no_events`` (Test B only: neither group has an event in the gene;
        Test A tests such a gene, see ``gene_vs_genome``);
        ``no_residual_df`` for Test B with one cage per group (no replicate:
        untestable, effect size still reported).
    df_resid
        Residual degrees of freedom the dispersion was estimated on (cages
        minus rates estimated); the second parameter of the F / t curve.
    p_value_exact
        THE RESULT.  Test A: ``exact_p_excess`` (Poisson upper tail of the
        group's total events against the total expected).  Test B:
        ``exact_p_between`` (two-sided binomial test of how the gene's events
        split between the groups).  Right for any count, 1 event or 100.  It
        counts events as independent, so it cannot tell ten events in one
        cage from ten events in ten cages.  NaN when untestable.
    p_value_chi2, p_value_f
        Two second opinions on the same counts, kept for comparison.  Both
        read ONE number, the statistic after the discount
        (``deviance / dispersion``), off two curves: chi-square with 1 df and
        F(1, df_resid).  They are the only columns that ask whether the cages
        agree, and they are rough when a gene holds few events (five events
        all in one group, equal bases: exact 0.0625, chi-square 0.0085).  The
        F curve also charges for the discount having been estimated from few
        cages, so it is the more cautious of the two; it is NaN when there is
        no spare cage.  Test A's two lookups are one-sided like its exact p
        (see ``_one_sided_lookups``); Test B's are two-sided.
    """

    rate_ratio: float
    deviance: float
    dispersion: float
    n: int
    note: str = ""
    df_resid: int = 0
    p_value_exact: float = math.nan
    p_value_chi2: float = math.nan
    p_value_f: float = math.nan


def _untestable(note: str, n: int) -> RateTest:
    """No effect size and no p-value of any kind, with the reason in ``note``."""
    return RateTest(math.nan, math.nan, math.nan, n, note, 0)


def _as_float(name: str, values) -> np.ndarray:
    arr = np.asarray(values, dtype="float64").ravel()
    if np.isnan(arr).any() or (arr < 0).any():
        raise ValueError(f"{name} must be non-negative numbers, got {values}")
    return arr


def _as_counts(name: str, values) -> np.ndarray:
    """Per-cage event counts as floats, refused unless each is a whole number >= 0.

    The exact tests check the gene's TOTAL count (``_whole_count``), but a
    total can be whole while its cages are not: 0.5 + 0.5 + 1 = 2.  Half an
    event in a cage means something upstream is wrong, so every cage is
    checked here, before any arithmetic, and nothing is rounded.  An
    infinite count is refused for the same reason.
    """
    arr = _as_float(name, values)
    if not np.isfinite(arr).all() or (arr != np.floor(arr)).any():
        raise ValueError(f"{name} must be whole numbers >= 0, got {values}")
    return arr


def _both_curves(stat: float, df_resid: int) -> tuple[float, float]:
    """One statistic, two reference curves: (chi-square with 1 df, F(1, df_resid)).

    The F curve needs at least one spare cage; without one it returns NaN.
    Example: stat 5.55, df_resid 6 -> (0.0185, 0.0567).
    """
    p_chi2 = float(chi2.sf(stat, 1))
    p_f = float(f_dist.sf(stat, 1, df_resid)) if df_resid > 0 else math.nan
    return p_chi2, p_f


def _one_sided_lookups(
    rate_ratio: float, stat: float, df_resid: int
) -> tuple[float, float]:
    """One statistic as two ONE-SIDED p-values: (normal curve, t curve with ``df_resid``).

    Test A asks only "MORE events than the gene's share?".  ``stat`` (the
    statistic after the discount) says how far the gene is from its share but
    not on which side; ``rate_ratio`` does.  So give the square root of the
    statistic the side as its sign,

        z = +sqrt(stat) when rate_ratio > 1, -sqrt(stat) when below

    and read the upper tail: ``norm.sf(z)`` and ``t.sf(z, df_resid)``.  These
    are the one-sided forms of the chi-square(1) and F(1, df_resid) lookups (a
    normal squared is chi-square with 1 df, a t squared is F with 1 df on
    top): half the two-sided p for a gene above its share, one minus that
    half for a gene below it.

    Examples.  A hot gene, stat 2.10 with 2 spare cages, rate ratio 4.76:
    z = 1.45 -> (0.0736, 0.142); two-sided they were (0.147, 0.284).  A gene
    with no event where 4.8 were expected over 8 cages, stat 9.6, rate ratio
    0: z = -3.10 -> (0.999, 0.991); two-sided it read 0.0019 on chi-square, a
    cold gene called as if it were hot.  A gene exactly on its share: z = 0,
    both 0.5.  The t lookup needs a spare cage and is NaN without one.
    """
    # the statistic cannot be negative, but a gene sitting on its share can
    # come out as -1e-17 from rounding; the square root must not see that
    z = math.copysign(math.sqrt(max(stat, 0.0)), rate_ratio - 1.0)
    p_normal = float(norm.sf(z))
    p_t = float(t_dist.sf(z, df_resid)) if df_resid > 0 else math.nan
    return p_normal, p_t


def _dispersion(observed: np.ndarray, fitted: np.ndarray, df_resid: int) -> float:
    """Pearson X2 / df_resid, floored at 1; cells with fitted 0 contribute 0."""
    if df_resid <= 0:
        return 1.0
    with np.errstate(divide="ignore", invalid="ignore"):
        cells = np.where(fitted > 0, (observed - fitted) ** 2 / fitted, 0.0)
    return max(1.0, float(cells.sum()) / df_resid)


def _whole_count(name: str, value: float) -> int:
    """``value`` as an int, when it already is a whole number >= 0.

    Event counts reach the exact tests as floats (they are summed from float
    arrays).  Half an event is not a count: it means something upstream is
    wrong, so it raises here and is never rounded.
    """
    number = float(value)
    # isfinite is False for NaN and for infinity: neither is a count
    if not math.isfinite(number) or number < 0 or number != math.floor(number):
        raise ValueError(f"{name} must be a whole number >= 0, got {value}")
    return int(number)


def exact_p_excess(n_events: float, expected: float) -> float:
    """Test A's exact p: the chance of ``n_events`` or more where ``expected`` were due.

    The question is one-sided, "does this gene hold MORE events than its
    share?".  If the gene were ordinary, its event count would be Poisson
    with mean ``expected`` (the summed fair share of the group's cages), so
    the p-value is the upper tail

        P(Poisson(expected) >= n_events) = poisson.sf(n_events - 1, expected)

    No curve is looked up and nothing is approximated, so the number is right
    for 1 event as much as for 100.  This is the per-gene excess test of Good
    et al. 2017 (doi 10.1038/nature24287).

    Worked numbers: 4 events where 0.84 were expected -> 0.0107 (one minus
    the chance of 0, 1, 2 or 3 events); 1 event where 0.005 were expected ->
    0.00499; 3 where 0.4 -> 0.00793.  A gene with no event reads exactly 1,
    however many were expected: "zero or more" is certain, so a gene nobody
    hit can never be called.

    It treats every event as independent of the others; it has no way to
    notice that several events sit in one cage.

    Raises unless ``n_events`` is a whole number >= 0 and ``expected > 0``.
    """
    k = _whole_count("n_events", n_events)
    if not expected > 0:  # written this way so NaN is refused too
        raise ValueError(f"expected must be above 0, got {expected}")
    if k == 0:
        return 1.0
    return float(poisson.sf(k - 1, expected))


def exact_p_between(
    events_a: float, events_b: float, bases_a: float, bases_b: float
) -> float:
    """Test B's exact p: how unusual the split of a gene's events between two groups is.

    Take the gene's ``n = events_a + events_b`` events as given.  If both
    groups collect events at the same pace per readable base, each event
    lands in group a with chance ``share_a = bases_a / (bases_a + bases_b)``,
    so the count in group a is binomial(n, share_a).  The p-value is the
    two-sided binomial test of the count seen (the conditional test for two
    Poisson rates, Han 2008, doi 10.1002/pst.289):

        binomtest(events_a, n, share_a, alternative="two-sided").pvalue

    Two-sided rule (scipy's): add up the probability of every split that is
    no more likely than the one seen.  Example, 5 events and equal bases: the
    split 5-0 has probability 0.5 ** 5 = 0.03125 and only 0-5 is as unlikely,
    so p = 0.0625.

    Worked numbers: 10 against 0, equal bases -> 0.00195.  Group a holding
    37 % of the bases: 5 against 0 -> 0.37 ** 5 = 0.00693; 0 against 5 ->
    0.165 (all five in the bigger group is far less surprising); 3 against 2
    -> 0.366.

    Like ``exact_p_excess`` it treats the events as independent: ten events
    in one cage and ten events in ten cages read the same.

    Raises unless both counts are whole numbers >= 0 with at least one event
    between them and both groups have readable bases.
    """
    ka = _whole_count("events_a", events_a)
    kb = _whole_count("events_b", events_b)
    if ka + kb < 1:
        raise ValueError("no event in either group: there is no split to test")
    if not (bases_a > 0 and bases_b > 0):  # NaN is refused too
        raise ValueError(
            f"both groups need readable bases, got {bases_a} and {bases_b}"
        )
    share_a = bases_a / (bases_a + bases_b)
    return float(binomtest(ka, ka + kb, share_a, alternative="two-sided").pvalue)


def gene_vs_genome(observed, expected) -> RateTest:
    """Test A: does the gene hold more events than its share of its genome's?

    ``expected[c]`` is ``n_de_novo_total_c * covered_bp_gene_c /
    covered_bp_total_c`` (the gene's fair share of the cage's events).  Cages
    with ``expected == 0`` (nothing readable in the gene, or a genome with no
    events) are dropped first: they carry no information about this gene.
    Such a cage observing an event is impossible by construction (the gene
    tables zero a gene the cage did not read) and raises.

    Three p-values, all one-sided ("more than its share?"):

    * ``p_value_exact``, the result: the chance of the group's total events
      or more when the total expected were due (``exact_p_excess``).
    * ``p_value_chi2`` and ``p_value_f``, the second opinions.  The model is
      Poisson with log(expected) as the offset and one free parameter, the
      rate ratio ``rr = sum(o) / sum(e)``; the likelihood-ratio statistic
      against ``rr = 1`` is ``2 * (sum(o) * ln rr - (rr - 1) * sum(e))``.  It
      is divided by the dispersion (how much the cages disagree) and read
      one-sided off the normal and the t curve (``_one_sided_lookups``).

    A gene with no event at all is tested like any other (it was examined, so
    it belongs in the multiple-testing family): rate ratio 0, statistic
    ``2 * sum(e)`` (the limit of the formula above), dispersion 1, exact p 1.
    Being one-sided, no column can call it, however many events were
    expected.  Untestable is only a gene with no exposure (note
    ``no_exposure``): no kept cage, so nothing to compare against.

    Examples: o = [3, 0, 1], e = [0.2, 0.14, 0.5] -> rr 4.76, exact 0.0107,
    LRT 6.17, dispersion 2.94, chi2 0.0736, f 0.142.  o = [0, 0, 0, 0],
    e = [0.3] * 4 -> rr 0, exact 1, LRT 2.4, dispersion 1, chi2 0.939,
    f 0.890.
    """
    o = _as_counts("observed", observed)
    e = _as_float("expected", expected)
    if len(o) != len(e):
        raise ValueError(
            f"observed and expected differ in length: {len(o)} vs {len(e)}"
        )
    # A cage with expected 0 read none of the gene (or had no events anywhere),
    # so it cannot hold an event of this gene: an observed count there means
    # the gene table and the cage table disagree, which is a bug upstream, not
    # a cage to skip quietly.
    orphan = (e == 0) & (o > 0)
    if orphan.any():
        raise ValueError(
            f"{int(orphan.sum())} cage(s) observe events where expected 0: "
            f"observed {o[orphan].tolist()} with no readable bases in the gene"
        )
    keep = e > 0
    o, e = o[keep], e[keep]
    n = int(len(o))
    if n == 0:
        return _untestable(NOTE_NO_EXPOSURE, 0)
    total_o, total_e = float(o.sum()), float(e.sum())
    df_resid = max(n - 1, 0)
    # THE RESULT.  Hand case used throughout: o = [3, 0, 1], e = [0.2, 0.14,
    # 0.5].  Pool the group's cages: 4 events seen where 0.84 were due.  If
    # the gene were ordinary, 4 or more would turn up 1.07 % of the time
    # (one minus the Poisson chance of 0, 1, 2 or 3 events at mean 0.84), so
    # p = 0.0107.  No curve, no approximation.  A total that is not a whole
    # number raises here.
    p_exact = exact_p_excess(total_o, total_e)
    if total_o == 0:
        # Nobody hit the gene, but it WAS examined: every kept cage could have
        # hit it.  It therefore gets p-values like any other gene, and with
        # them a place in the BH family.  Leaving it out (the rule until
        # 2026-12) corrected only over the genes that had been hit, which is
        # judging luck among the winners: with 3 single-event genes among 200
        # examined (each expecting 0.015 events, exact p 0.0149), each hit
        # gene read q 0.0149 and was called, where 0.0149 * 200 / 3 = 0.99 is
        # the honest number.
        #
        # Its exact p is 1 ("zero or more events" is certain).  The numbers
        # for the two lookups are the limits of the formulas below as the
        # count goes to zero.  Rate ratio: 0 / sum(e) = 0.  Statistic: the
        # best story (rate ratio 0) gives the observed zeros probability 1,
        # the boring story (rate ratio 1) gives each cage exp(-e), so
        # 2 * ln(best / boring) = 2 * sum(e).  Dispersion: every cage is
        # predicted 0 and saw 0, there is nothing to disagree about, so the
        # floor of 1 applies.  The gene is BELOW its share, so the one-sided
        # lookups read near 1: four cages each expecting 0.3 give statistic
        # 2.4 and 0.939 / 0.890 (two-sided they would read 0.121 / 0.219, and
        # with 4.8 expected 0.0019: a cold gene called as a hotspot, which is
        # why no column is two-sided any more).
        lrt = 2.0 * total_e
        p_chi2, p_f = _one_sided_lookups(0.0, lrt, df_resid)
        return RateTest(
            rate_ratio=0.0,
            deviance=lrt,
            dispersion=1.0,
            n=n,
            note="",
            df_resid=df_resid,
            p_value_exact=p_exact,
            p_value_chi2=p_chi2,
            p_value_f=p_f,
        )
    # THE SECOND OPINIONS, in four steps (same hand case).
    #
    # 1. The rate ratio.  4 events seen where 0.84 were due, so the gene
    #    collects at 4 / 0.84 = 4.76 times its genome's pace.  This is the
    #    effect size; 1 means "an ordinary gene".
    rr = total_o / total_e
    # 2. The surprise score (likelihood-ratio statistic, "lrt").  Two stories
    #    explain the counts: the boring one, rr = 1 (each cage predicted its
    #    fair share e), and the best-fitting one, rr = 4.76 (each cage
    #    predicted rr * e).  Each story gives the data a probability; the
    #    score is 2 * ln(best / boring).  For Poisson counts that log ratio
    #    collapses to the one line below: the o * ln(o) terms are identical in
    #    both stories and cancel.  Hand case: 2 * (4 ln 4.76 - 3.76 * 0.84)
    #    = 6.17.  Zero means the stories fit equally well; bigger means the
    #    "hot gene" story explains the counts better.
    lrt = 2.0 * (total_o * math.log(rr) - (rr - 1.0) * total_e)
    # 3. The dispersion (cage agreement check).  The score only sees the
    #    group total, exactly like the exact p; it cannot tell one loud cage
    #    from several agreeing cages.  Under the best story each cage is
    #    predicted rr * e: 0.95, 0.67, 2.38.  Pearson's X2 adds up
    #    (seen - predicted)^2 / predicted over the cages (5.87) and divides by
    #    the spare degrees of freedom, cages minus the one quantity estimated
    #    from them (3 - 1 = 2): 2.94.  About 1 means the cages wobble no more
    #    than count luck predicts; 2.94 means one cage shouted (3 where 0.95
    #    was predicted) while another stayed silent (0 where 0.67 was
    #    predicted).  Floored at 1: cages quieter than luck never make the
    #    lookups MORE confident.
    phi = _dispersion(o, rr * e, n - 1)
    # 4. The two lookups.  Discount the surprise by the disagreement
    #    (6.17 / 2.94 = 2.10) and read it one-sided off the normal curve and
    #    the t curve with 2 spare cages: 0.0736 and 0.142.  The exact p said
    #    0.0107: the gap is the loud cage, which the exact p cannot see.
    #    When the two agree the result does not lean on one cage.
    p_chi2, p_f = _one_sided_lookups(rr, lrt / phi, df_resid)
    return RateTest(
        rate_ratio=rr,
        deviance=lrt,
        dispersion=phi,
        n=n,
        note="",
        df_resid=df_resid,
        p_value_exact=p_exact,
        p_value_chi2=p_chi2,
        p_value_f=p_f,
    )


def group_vs_group(observed_a, exposure_a, observed_b, exposure_b) -> RateTest:
    """Test B: does the gene collect events faster in one group than in the other?

    ``observed_*`` are the per-cage event counts in the gene and
    ``exposure_*`` the per-cage readable bases of the gene.  Rates
    ``r_a = O_a / L_a``, ``r_b = O_b / L_b`` (group totals), pooled
    ``r_0 = (O_a + O_b) / (L_a + L_b)``.

    Three p-values, all two-sided (either group may be the faster one):

    * ``p_value_exact``, the result: the two-sided binomial test of how the
      gene's events split between the groups, given each group's share of
      the readable bases (``exact_p_between``).
    * ``p_value_chi2`` and ``p_value_f``, the second opinions.  The
      likelihood-ratio statistic for "one rate" against "two rates" is
      ``2 * (O_a ln(r_a / r_0) + O_b ln(r_b / r_0))``, a zero count
      contributing 0.  It is divided by the dispersion (Pearson X2 over every
      cage against its group's fitted ``r_g * L_cg``, over cages minus 2) and
      read off chi-square(1) and F(1, cages - 2).

    ``rate_ratio`` is ``r_a / r_b``: ``inf`` when only a has events, ``0``
    when only b has.  Untestable: no events in either group (``no_events``),
    a group with no readable bases at all (``no_exposure``), or one cage per
    group (``no_residual_df``: no replicate, so no p-value of any kind).

    Example: four treatment cages with one event each over 100 bases, four
    control cages with none -> r_a 0.01, r_b 0, exact 2 * 0.5 ** 4 = 0.125;
    LRT 2 * 4 ln 2 = 5.55, X2 = 0 so dispersion 1, chi2 0.0185, f 0.057.  At
    four events the two curves are bolder than the truth, which is why the
    exact p is the result.
    """
    oa, la = _as_counts("observed_a", observed_a), _as_float("exposure_a", exposure_a)
    ob, lb = _as_counts("observed_b", observed_b), _as_float("exposure_b", exposure_b)
    if len(oa) != len(la) or len(ob) != len(lb):
        raise ValueError(
            f"observed and exposure differ in length: a {len(oa)} vs {len(la)}, "
            f"b {len(ob)} vs {len(lb)}"
        )
    n = int(len(oa) + len(ob))
    big_oa, big_la, big_ob, big_lb = (float(v.sum()) for v in (oa, la, ob, lb))
    if big_la == 0 or big_lb == 0:
        return _untestable(NOTE_NO_EXPOSURE, n)
    if big_oa + big_ob == 0:
        return _untestable(NOTE_NO_EVENTS, n)
    # Planted case used throughout: four treatment cages with 1 event each
    # over 100 readable bases, four control cages with 0 over 100.
    #
    # 1. The three paces.  Treatment 4 / 400 = 0.010 events per base, control
    #    0 / 400 = 0, and the pooled pace as if the groups were one river,
    #    4 / 800 = 0.005.  Boring story: both groups run at 0.005.  Best
    #    story: treatment 0.010, control 0.
    ra, rb = big_oa / big_la, big_ob / big_lb
    r0 = (big_oa + big_ob) / (big_la + big_lb)

    def term(count: float, rate: float) -> float:
        # Each event is a vote for the best story, worth ln(own pace / pooled
        # pace): an event in a group running twice the pooled pace adds
        # ln 2 = +0.69, one in a group at half the pace adds ln 0.5 = -0.69
        # (logs turn the product of per-event probabilities into a sum, so
        # votes add).  A group with no events casts no votes: 0 * ln(0) is 0
        # in the limit, so return 0 instead of asking for the log of zero.
        return 0.0 if count == 0 else count * math.log(rate / r0)

    # 2. The surprise score: 2 * ln(best / boring) = twice the summed votes.
    #    Planted case: 2 * (4 * ln 2 + 0) = 5.55.  Burst case (treatment
    #    10, 0, 0, 0): 2 * 10 * ln 2 = 13.86, bigger, because the totals are.
    lrt = 2.0 * (term(big_oa, ra) + term(big_ob, rb))
    # 3. The dispersion (cage agreement check).  The score only sees group
    #    totals; this is the one place the cage-as-replicate rule lives.
    #    Under the best story each cage is predicted its group's pace times
    #    its bases: 1 for every treatment cage, 0 for every control cage.
    #    Pearson's X2 = sum of (seen - predicted)^2 / predicted over the
    #    cages, divided by the spare degrees of freedom, cages minus the two
    #    paces estimated (8 - 2 = 6), floored at 1.  Planted case: every cage
    #    sits on its prediction, X2 = 0, dispersion 1 (siblings).  Burst
    #    case: predictions 2.5 each, misses 22.5 + 3 * 2.5 = 30, 30 / 6 = 5
    #    (strangers): one cage had a wild month, the group did not change.
    fitted = np.concatenate([ra * la, rb * lb])
    phi = _dispersion(np.concatenate([oa, ob]), fitted, n - 2)
    # 4. One cage per group: no spare cage to estimate the dispersion from
    #    and no replicate at all, so no p-value of any kind, the exact one
    #    included (no replicate, no verdict); the effect size is still worth
    #    reporting.
    df_resid = n - 2
    ratio = math.inf if rb == 0 else ra / rb
    if df_resid <= 0:
        return RateTest(
            rate_ratio=ratio,
            deviance=lrt,
            dispersion=math.nan,
            n=n,
            note=NOTE_NO_RESIDUAL_DF,
            df_resid=0,
        )
    # 5. THE RESULT: the exact p.  Take the gene's events as given and ask
    #    how unusual their split is.  Planted case: the groups hold equal
    #    bases, so each event had a 50 % chance of landing in treatment; all
    #    four there, or all four in control, happens 2 * 0.5 ** 4 = 12.5 % of
    #    the time: p = 0.125.  Burst case (10, 0, 0, 0 against nothing):
    #    2 * 0.5 ** 10 = 0.002.  It counts ten independent events and cannot
    #    see that they share one cage.  A total that is not a whole number
    #    raises here.
    p_exact = exact_p_between(big_oa, big_ob, big_la, big_lb)
    # 6. THE SECOND OPINIONS: surprise / dispersion on two curves.  One claim
    #    is on trial ("the two paces are equal"), hence 1 degree of freedom on
    #    chi-square; the F curve also charges for the dispersion having been
    #    estimated from only cages - 2 spare cages.  Planted: 5.55 / 1 ->
    #    0.0185 (chi-square) and 0.057 (F(1, 6)), both bolder than the exact
    #    0.125: with four events the curves are too rough (in the no-signal
    #    rows of notebooks/gene_test_between_groups_simulation_results.tsv the
    #    F lookup, corrected over its own family, called a gene in up to 9.5 %
    #    of comparisons where 5 % was promised; the exact p stayed at or
    #    below 2.0 %).  Burst: 13.86 / 5 = 2.77 -> 0.096 and 0.147, far above
    #    the exact 0.002: here the curves are the ones to listen to, because
    #    they are the only numbers that noticed the single loud cage.
    p_chi2, p_f = _both_curves(lrt / phi, df_resid)
    return RateTest(
        rate_ratio=ratio,
        deviance=lrt,
        dispersion=phi,
        n=n,
        note="",
        df_resid=df_resid,
        p_value_exact=p_exact,
        p_value_chi2=p_chi2,
        p_value_f=p_f,
    )


# ---------------------------------------------------------------------------
# Test B's correction family: which genes could reach significance at all
# ---------------------------------------------------------------------------


def best_possible_p_between(n_events: float, bases_a: float, bases_b: float) -> float:
    """The smallest exact p Test B could give a gene with ``n_events`` in all.

    The question it answers: "had every one of this gene's events landed in
    one group, how small could its p-value get?"  It reads only the gene's
    TOTAL events and the readable bases of each group (``bases_a``,
    ``bases_b``, summed over the entered cages).  It never reads which group
    the events fell in, which is why it may be used to decide who is in the
    correction family (see ``tarone_family``).

    Formula.  The exact p (``exact_p_between``) is a count-based test, so for
    a given total it can only take a few values, one per split, and the
    smallest belongs to one of the two most lopsided splits: all events in
    group a, or all in group b.  So

        best = min(exact p with all n in a, exact p with all n in b)

    which is the split into the group holding the smaller share of the bases
    (checked against every split by brute force in the tests).

    Worked numbers.  One group holds 37 % of the bases: all n events there
    has probability 0.37 ** n and nothing else is as unlikely, so 1 event
    0.37, 2 events 0.137, 5 events 0.0069, 10 events 0.000048.  A gene with a
    single event can never get under 0.37 there.  Equal bases: the two
    lopsided splits tie and each counts the other, 2 * 0.5 ** n (3 events
    0.25).

    NaN when the gene has no event or a group has no readable base: the test
    gives no p-value in those cases either.
    """
    if n_events <= 0 or bases_a <= 0 or bases_b <= 0:
        return math.nan
    return min(
        exact_p_between(n_events, 0, bases_a, bases_b),
        exact_p_between(0, n_events, bases_a, bases_b),
    )


def tarone_family(p_best: np.ndarray, alpha: float) -> tuple[np.ndarray, int]:
    """Tarone's rule: the tests that could reach significance, and the factor K.

    ``p_best`` holds, per test, the smallest p-value that test could ever
    give (``best_possible_p_between``).  Returns ``(in_family, K)``:
    ``in_family`` is a boolean array over ``p_best``; NaN entries (tests that
    did not run) are never in the family.

    The rule (Tarone 1990, Biometrics 46:515-22).  A test whose best possible
    p is above the bar can never be significant, so it need not be counted
    in the correction.  But the bar depends on how many tests are counted, so
    the two are found together:

        M(k) = number of tests with p_best <= alpha / k
        K    = the smallest k >= 1 with M(k) <= k
        family = the tests with p_best <= alpha / K

    At that K the family holds at most K tests, each of which could beat
    ``alpha / K``; every test left out could not, whatever its data.  There
    is no number to choose besides ``alpha``.

    Example, six tests, alpha 0.05, p_best = 0.5, 0.3, 0.2, 0.04, 0.008,
    0.004.  k = 1: bar 0.05, three tests could beat it (3 > 1, go on).
    k = 2: bar 0.025, two could (2 <= 2, stop).  K = 2 and the family is the
    last two tests.  With plain Bonferroni all six would be counted and each
    would have to beat 0.05 / 6 = 0.0083.

    Edge cases: no test with p_best <= alpha gives K = 1 and an empty family;
    tests tied exactly at the bar all stay in.

    Why the family may be chosen this way: ``p_best`` comes from each gene's
    total events and readable bases, which carry no information on which
    group the events fell in, so choosing by it is independent of the test
    under "no difference" (the independent-filtering condition of Bourgon,
    Gentleman and Huber 2010, PNAS 107:9546-51).
    """
    if not 0.0 < alpha < 1.0:
        raise ValueError(f"alpha must be strictly between 0 and 1, got {alpha}")
    p_best = np.asarray(p_best, dtype="float64")
    testable = p_best[~np.isnan(p_best)]
    # M(k) can only fall as k grows, and M(m) <= m, so the loop always ends
    # at or before k = number of tests (k = 1 when there is no test at all).
    k = 1
    while int((testable <= alpha / k).sum()) > k:
        k += 1
    # NaN <= bar is False, so tests that did not run stay out by themselves
    with np.errstate(invalid="ignore"):
        in_family = p_best <= alpha / k
    return in_family, k


# ---------------------------------------------------------------------------
# Task 5: the per-gene driver (expected counts, cage floors, BH)
# ---------------------------------------------------------------------------

NOTE_BELOW_FLOOR = "below_cage_floor"
# Test B only: the gene was tested (it has p-values) but even its best
# possible exact p does not beat the family's bar ``alpha / K`` (Tarone's
# rule, ``tarone_family``), so it is left out of the correction.  That bar is
# stricter than BH itself needs: a gene whose best case lies between
# ``alpha / K`` and ``alpha`` is left out as well.
NOTE_OUT_OF_REACH = "out_of_reach"

# The clump flag's two words (blank = no cage holds 2 or more of the gene's
# events).  See ``_clump_flag``.
FLAG_CLUMP_NO_DISCOUNT = "clump_no_discount"
FLAG_CLUMP_DISCOUNTED = "clump_discounted"

# The three p-values every test reports, in table order: the result first,
# then the two second opinions.  Each gets its own q-value.
P_VALUE_KINDS = ("exact", "chi2", "f")


# How far above 1 the cage disagreement must sit before the flag says the
# discount reacted.  The disagreement is a sum of floating-point terms
# divided by the spare cages: a lone pair in equal groups is exactly 1 on
# paper and comes out as 1.0000000000000002 for some cage counts (5 + 5 and
# 15 + 15 among them).  That is rounding, not a discount.  1e-9 is a million
# times that rounding and far below any disagreement that moves a p-value
# (a disagreement of 1 + 1e-9 changes the statistic by one part in 1e9).
DISCOUNT_ROUNDING = 1e-9


def _clump_flag(max_events_one_cage: int, dispersion: float) -> str:
    """One word on whether a cage holds several of the gene's events.

    Two facts go in: the biggest pile (``max_events_one_cage``, the largest
    event count of the gene in one entered cage) and the test's discount
    (``dispersion``, how much the cages disagree; NaN when no test ran).

    * ``""``: no cage holds 2 or more of the gene's events.  The events are
      spread out; read the exact p.
    * ``clump_no_discount``: a cage holds 2 or more, and the discount is 1 or
      was not computed.  The chi2 and F columns did not react to the pile,
      so they give no protection here; weigh the counts yourself.
    * ``clump_discounted``: a cage holds 2 or more, and the discount is above
      1.  The chi2 and F columns were made more cautious because of it;
      compare them with the exact p.  Exact small and F not small means the
      result leans on one cage.

    Both rules are definitions (more than one event in a cage; discount on or
    off), nothing is tuned.  The word changes no p-value, q-value or family.

    The word says only WHETHER the discount moved, not by how much: a
    discount of 1.003 and one of 5 both read ``clump_discounted``.  The size
    is in the ``dispersion_*`` column.

    Examples (8 cages per group, all events in one group).  Cages holding
    1, 1, 1, 1, 1: biggest pile 1 -> ``""``.  One cage holding 2: discount
    exactly 1.00 -> ``clump_no_discount`` (a pair is invisible to the
    discount when the groups are the same size and every cage reads the same
    number of bases; with unequal groups or bases a pair gives a discount a
    little above 1, e.g. 1.15 for a pair in the larger group of 16 + 12
    cages, and reads ``clump_discounted``).  One cage holding 5: discount
    2.5 -> ``clump_discounted``.
    """
    if max_events_one_cage < 2:
        return ""
    # "above 1" means above 1 by more than rounding (DISCOUNT_ROUNDING).
    # NaN > anything is False: a pile in a gene that was not tested is
    # "no discount".
    reacted = dispersion > 1.0 + DISCOUNT_ROUNDING
    return FLAG_CLUMP_DISCOUNTED if reacted else FLAG_CLUMP_NO_DISCOUNT


def _events_per_cage(replicates, counts) -> str:
    """The gene's piles, cage by cage, as one line of text for the table.

    ``replicates`` are the names of a group's entered cages and ``counts``
    the gene's events in each (same order).  Returns ``"name:count"`` for
    every cage that holds at least one event, joined by ``", "``, the
    largest pile first; equal piles are listed by cage name, so the same
    counts always give the same text.  Cages without an event are left out
    (``n_cages_{group}`` says how many cages there are).  No event at all
    gives ``""``.

    Why the table carries it: ``n_cages_hit`` and ``max_events_one_cage``
    are two summaries of this list, and twenty events as 10, 3, 2, 2, 2, 1
    read very differently from 4, 3, 3, 3, 3, 2, 2 although both tests give
    the two genes the same exact p.  The names matter too: a cage that
    leads the list in gene after gene of one genome runs hot across that
    genome, which no single gene's counts can show.

    Reported only.  No statistic reads it.

    Example: cages c1, c2, c3, c4 holding 2, 0, 1, 2 -> ``"c1:2, c4:2, c3:1"``.
    """
    counts = np.asarray(counts)
    hit = np.flatnonzero(counts > 0)
    # most genes hold no event in a group: answer before building anything
    if hit.size == 0:
        return ""
    names = np.asarray(replicates, dtype=str)
    piles = [(str(names[i]), int(counts[i])) for i in hit]
    # largest pile first; among equal piles the cage name decides
    piles.sort(key=lambda pile: (-pile[1], pile[0]))
    return ", ".join(f"{name}:{n}" for name, n in piles)


def _group_columns(group: str) -> list[str]:
    """Test A's block for one group.

    The counts first (cages, events, and four columns that show clumping:
    ``n_cages_hit``, ``max_events_one_cage``, ``events_per_cage``,
    ``clump_flag``), then the working numbers, then the three p-values each
    followed by its q-value (exact first: it is the result), then the note.
    ``n_de_novo_strict_{group}``, ``n_cages_hit_{group}``,
    ``max_events_one_cage_{group}``, ``events_per_cage_{group}`` and
    ``clump_flag_{group}`` are reported only: no statistic reads them (see
    ``test_every_gene``).
    """
    return (
        [
            f"n_cages_{group}",
            f"n_de_novo_{group}",
            f"n_de_novo_strict_{group}",
            f"n_cages_hit_{group}",
            f"max_events_one_cage_{group}",
            f"events_per_cage_{group}",
            f"clump_flag_{group}",
            f"expected_{group}",
            f"rate_ratio_vs_genome_{group}",
            f"dispersion_{group}",
            f"df_resid_vs_genome_{group}",
            f"lrt_vs_genome_{group}",
        ]
        + [
            f"{letter}_value_{kind}_vs_genome_{group}"
            for kind in P_VALUE_KINDS
            for letter in ("p", "q")
        ]
        + [f"note_{group}"]
    )


def result_columns(groups: tuple[str, str]) -> list[str]:
    """The tests table's columns for a (group a, group b) comparison, in order."""
    a, b = groups
    return (
        ["mag_id", "gene_id", "gene_length", "min_covered_fraction"]
        + _group_columns(a)
        + _group_columns(b)
        + [
            f"rate_{a}",
            f"rate_{b}",
            f"rate_ratio_{a}_vs_{b}",
            "dispersion_between",
            "df_resid_between",
            "lrt_between",
            "clump_flag_between",
            # the smallest exact p the gene could get from its total events
            # alone; decides whether it is in Test B's correction family
            "p_value_best_between",
        ]
        + [
            f"{letter}_value_{kind}_between"
            for kind in P_VALUE_KINDS
            for letter in ("p", "q")
        ]
        + ["note_between"]
    )


def _bh(
    frame: pd.DataFrame,
    p_col: str,
    q_col: str,
    by_mag: bool,
    family: pd.Series | None = None,
) -> None:
    """Benjamini-Hochberg over the tested (non-NaN) p-values of one family, in place.

    ``family`` (a boolean Series on ``frame``'s index) narrows the correction
    to the rows where it is True; the other rows keep a NaN q.  Test B passes
    its Tarone family here (``_between_group_family``); Test A passes nothing.

    One family = one column; genes whose test did not run (NaN p) are left
    out of the correction and keep a NaN q.  Those are the genes below the
    cage floor, the genes with no exposure and, for Test B only, the genes
    with no event in either group.  For Test A a gene with no event IS tested
    (``gene_vs_genome``; its exact p is 1), so its family is every examined
    gene, never just the genes that were hit.  ``by_mag`` corrects each
    genome's genes on their own (mirrors ``statistics.fdr_group_by_mag_id``);
    otherwise every gene of the comparison, over all its genomes, is one
    family.
    """
    frame[q_col] = np.nan
    keys = frame["mag_id"] if by_mag else pd.Series("all", index=frame.index)
    for _, idx in frame.groupby(keys, sort=False).indices.items():
        rows = frame.index[idx]
        keep = frame.loc[rows, p_col].notna().to_numpy()
        if family is not None:
            # A NEW array, not ``keep &= ...``: from pandas 3 on, ``to_numpy()``
            # can hand out a read-only view of the frame's own data, and
            # writing into it raises "output array is read-only".
            keep = keep & family.loc[rows].to_numpy(dtype=bool)
        tested = rows[keep]
        if len(tested):
            frame.loc[tested, q_col] = multipletests(
                frame.loc[tested, p_col].to_numpy(), method="fdr_bh"
            )[1]


def _between_group_family(frame: pd.DataFrame, by_mag: bool, alpha: float) -> pd.Series:
    """Which rows are in Test B's correction family (Tarone's rule per BH group).

    One group is one genome when ``by_mag`` is on, else the whole comparison,
    the same grouping ``_bh`` uses.  Within a group ``tarone_family`` reads
    the genes' ``p_value_best_between``; a gene without one (not tested) is
    never in the family.  Returns a boolean Series on ``frame``'s index.

    Example: a genome with two genes that could reach 0.0005 and 0.002 (12
    and 10 events, groups of equal size) and forty single-event genes whose
    best case is 1 -> K = 2, the family is the two genes, and BH runs over
    two p-values, not forty-two.
    """
    in_family = pd.Series(False, index=frame.index)
    keys = frame["mag_id"] if by_mag else pd.Series("all", index=frame.index)
    for _, idx in frame.groupby(keys, sort=False).indices.items():
        rows = frame.index[idx]
        mask, _ = tarone_family(
            frame.loc[rows, "p_value_best_between"].to_numpy(dtype="float64"), alpha
        )
        in_family.loc[rows] = mask
    return in_family


def test_every_gene(
    gene_cage: pd.DataFrame,
    cage_totals: pd.DataFrame,
    groups: tuple[str, str],
    *,
    min_cages: int,
    fdr_by_mag: bool,
    alpha: float,
) -> pd.DataFrame:
    """Run both tests for every gene of every genome; one row per (genome, gene).

    ``gene_cage`` and ``cage_totals`` are the two tables of
    ``gene_de_novo.gene_tables`` (possibly several genomes stacked).  For a
    gene and a group, the cages that ENTERED (``entered`` True: readable bases
    in the gene above the coverage knob) are the replicates:

    * Test A (``gene_vs_genome``), once per group: observed = the cage's
      events in the gene; expected = the cage's genome-wide events times the
      gene's share of the cage's readable genome, ``n_de_novo_total_c *
      covered_bp_cg / covered_bp_total_c``.  Columns ``*_{group}``.
    * Test B (``group_vs_group``), once: per-cage events and readable bases of
      the gene in group a against group b.  Columns ``*_between`` plus
      ``rate_{a}``, ``rate_{b}`` (pooled events / pooled bases) and
      ``rate_ratio_{a}_vs_{b}``.

    Which p-value to read.  Each test reports three, each with its own
    q-value:

    * ``p_value_exact_*`` / ``q_value_exact_*``: THE RESULT.  Exact for any
      event count; treats events as independent.
    * ``p_value_f_*`` / ``q_value_f_*``: a second opinion that asks whether
      the cages agree (the statistic is divided by ``dispersion_*``).  Rough
      when a gene holds few events.
    * ``p_value_chi2_*`` / ``q_value_chi2_*``: the same second opinion on a
      bolder curve.

    Exact small and F small is the strongest result.  Exact small and F not:
    look at the clump columns, one loud cage may be carrying the gene.

    Counts per group, all over the entered cages and all filled below the
    cage floor too: ``n_cages_{group}``, ``n_de_novo_{group}`` (the events in
    the gene; the number both tests use) and five REPORTED-ONLY columns that
    no expectation, statistic, p-value or q-value reads:

    * ``n_de_novo_strict_{group}``: how many of those events are worded
      exactly ``de_novo`` (no covered earlier sample holds a single read of
      the allele; the rest carry ``de_novo_below_detection``).  Example: 4
      events of which 2 are strict gives ``n_de_novo`` 4, ``n_de_novo_strict``
      2, and the same p-values as 4 strict ones.
    * ``n_cages_hit_{group}``: cages with at least one event in the gene.
    * ``max_events_one_cage_{group}``: the biggest pile, the largest event
      count in one cage.  1 means no clump; 2 or more means one.  Cages
      holding 2, 0, 1, 0 read ``n_cages_hit`` 2 and ``max_events_one_cage`` 2.
    * ``events_per_cage_{group}``: the piles themselves as text, cage name
      and count, largest pile first, cages without an event left out
      (``_events_per_cage``).  Cages c1 to c4 holding 2, 0, 1, 0 read
      ``"c1:2, c3:1"``; a group with no event reads ``""``.  The two counts
      above summarise this list; the names show when the same cage leads in
      gene after gene.
    * ``clump_flag_{group}`` (and ``clump_flag_between`` for Test B, which
      looks at both groups' cages): ``""``, ``clump_no_discount`` or
      ``clump_discounted``, from the biggest pile and that test's
      ``dispersion`` (``_clump_flag``).

    Cage floor (decision 8): Test A for a group needs at least ``min_cages``
    entered cages of that group, Test B needs both groups at the floor;
    below it the note reads ``below_cage_floor`` and the statistics are NaN.
    ``min_covered_fraction`` is the smallest covered fraction among the
    entered cages of both groups (NaN when none entered).

    BH (decision 9): one run per p-value column, per genome when
    ``fdr_by_mag`` else over the whole comparison.  Test A corrects over
    every gene it tested: every gene at the cage floor with a non-zero
    expectation, events or not, so a gene that was examined and not hit still
    counts in the correction (its exact p is 1).  Test B tests a gene only
    when at least one group has an event in it, and corrects over the family
    below.

    Test B's family (``alpha``).  Most genes hold one event in both groups
    together, and one event can never give a small p, yet under plain BH each
    such gene raises the bar for the few genes that could.  So Test B corrects
    only over the genes that could reach significance at all:
    ``p_value_best_between`` is the smallest exact p the gene could get from
    its total events and each group's readable bases
    (``best_possible_p_between``), and ``tarone_family`` keeps the genes whose
    best case beats ``alpha / K``.  The rule was written for exactly this kind
    of test: a count-based exact test has a smallest p it can ever give.  A
    gene left out keeps its three p-values, gets NaN in the three
    between-group q columns and the note ``out_of_reach``: its best case does
    not beat the family's bar ``alpha / K``, which says nothing about the
    groups.  That bar is the Bonferroni-style one of Tarone's rule and is
    stricter than BH itself needs, so a gene whose best case lies between
    ``alpha / K`` and ``alpha`` is left out as well (8 + 8 cages, equal bases,
    genes with 10, 9 and 6 events: K = 2, bar 0.025, and the 6-event gene,
    best case 0.031, is ``out_of_reach``).  K is not stored in the table.  The
    three columns share the one family (so the three calculators are compared
    on the same genes), found per genome when ``fdr_by_mag`` else once.
    ``alpha`` is the significance level the q-values are read against (the
    workflow passes ``statistics.p_value_threshold``).  Example with equal
    readable bases in the two groups: 1,000 tested genes, 990 with one event
    (best case 1), 6 with four events (best case 0.125) and 4 with eight
    events (best case 0.0078) -> K = 4, a family of the 4 eight-event genes
    and a top-rank bar of 0.05 / 4, where plain BH asked 0.05 / 1,000.  Test
    A is not affected.

    Worked case (the regression plant's shape, 4 cages per group, a 100-base
    gene in a 1,000-base genome where each treatment cage's only event is in
    that gene): treatment o = [1,1,1,1], e = [0.1]*4 -> rate ratio 10,
    exact p 7.8e-4 (4 or more events where 0.4 were expected); every other
    gene of the genome has no treatment event and expects its own share of
    the four, so it is tested too (exact p 1) and counts in the treatment
    family; control has no event anywhere in the genome, so every
    expectation there is 0 -> ``no_exposure``, nothing tested; between: 4 over
    400 vs 0 over 400 -> ratio inf, exact p 2 * 0.5 ** 4 = 0.125, which is
    also the gene's best possible p, so at alpha 0.05 it is ``out_of_reach``;
    the same pattern over 8 cages per group gives 2 * 0.5 ** 8 = 0.0078 and
    the gene is in the family.
    """
    if not 0.0 < alpha < 1.0:
        raise ValueError(f"alpha must be strictly between 0 and 1, got {alpha}")
    a, b = (str(g) for g in groups)
    cols = result_columns((a, b))
    gc = gene_cage.copy()
    for col in ("mag_id", "gene_id", "group", "replicate"):
        gc[col] = gc[col].astype(str)
    tot = cage_totals.copy()
    for col in ("mag_id", "group", "replicate"):
        tot[col] = tot[col].astype(str)
    if gc.empty:
        return pd.DataFrame(columns=cols)
    present = set(gc["group"]) | set(tot["group"])
    missing = [g for g in (a, b) if g not in present]
    if missing:
        raise ValueError(
            f"group(s) {missing} not in the gene tables (groups present: {sorted(present)})"
        )
    # Cage totals keyed by (mag, group, replicate); every cage of the gene table
    # must have one, otherwise the expected counts cannot be formed.
    totals = tot.set_index(["mag_id", "group", "replicate"])
    if totals.index.has_duplicates:
        raise ValueError("cage_totals has more than one row for a cage")
    cage_keys = gc.set_index(["mag_id", "group", "replicate"]).index.unique()
    orphan = cage_keys.difference(totals.index)
    if len(orphan):
        raise ValueError(f"cages without a totals row: {list(orphan)[:5]}")
    # Every entered cage must hold a whole number of events.  The two test
    # functions check their own input, but a gene below the cage floor never
    # reaches them and its counts would be cut down to a whole number when
    # they are written to n_de_novo_{g}.  One pass over the table instead;
    # the error names the first gene and cage that is wrong.
    entered_rows = gc[gc["entered"].astype(bool)]
    counts = entered_rows["n_de_novo"].to_numpy(dtype="float64")
    not_a_count = ~np.isfinite(counts) | (counts < 0) | (counts != np.floor(counts))
    if not_a_count.any():
        bad = entered_rows[not_a_count].iloc[0]
        raise ValueError(
            f"n_de_novo must be a whole number >= 0 in every entered cage; "
            f"{int(not_a_count.sum())} row(s) are not, the first: MAG {bad['mag_id']} "
            f"gene {bad['gene_id']} cage {bad['group']}|{bad['replicate']} "
            f"holds {bad['n_de_novo']}"
        )

    records = []
    for (mag, gene), sub in gc.groupby(["mag_id", "gene_id"], sort=True):
        rec = {"mag_id": mag, "gene_id": gene}
        rec["gene_length"] = int(sub["gene_length"].iloc[0])
        entered = sub[sub["entered"].astype(bool)]
        rec["min_covered_fraction"] = (
            float(entered["covered_fraction"].min()) if len(entered) else np.nan
        )
        per_group = {}
        for g in (a, b):
            cages = entered[entered["group"] == g]
            o = cages["n_de_novo"].to_numpy(dtype="float64")
            bases = cages["covered_bp"].to_numpy(dtype="float64")
            t = (
                totals.loc[[(mag, g, r) for r in cages["replicate"]]]
                if len(cages)
                else None
            )
            # Fair share: the cage's genome-wide events, times the fraction of
            # its readable genome that this gene is.  A cage whose genome has
            # no readable base at all gets 0 (it was dropped by Task 3 anyway).
            if t is not None:
                denom = t["covered_bp_total"].to_numpy(dtype="float64")
                with np.errstate(divide="ignore", invalid="ignore"):
                    e = np.where(
                        denom > 0,
                        t["n_de_novo_total"].to_numpy(dtype="float64") * bases / denom,
                        0.0,
                    )
            else:
                e = np.zeros(0)
            per_group[g] = (o, bases, e)
            rec[f"n_cages_{g}"] = int(len(cages))
            rec[f"n_de_novo_{g}"] = int(o.sum())
            # Reported only: how many of those events are worded exactly
            # "de_novo".  Summed over the same entered cages; no statistic
            # below reads it.
            rec[f"n_de_novo_strict_{g}"] = int(cages["n_de_novo_strict"].sum())
            # Reported only: how the events sit in the cages.  Cages holding
            # 2, 0, 1, 0 -> two cages hit, biggest pile 2 (a clump).  A group
            # with no entered cage reads 0 and 0.
            rec[f"n_cages_hit_{g}"] = int((o > 0).sum())
            rec[f"max_events_one_cage_{g}"] = int(o.max()) if len(o) else 0
            # Reported only: the same piles written out with their cage
            # names, e.g. "cage_7:2, cage_3:1" ("" when the group has no
            # event in the gene).
            rec[f"events_per_cage_{g}"] = _events_per_cage(cages["replicate"], o)
            rec[f"expected_{g}"] = float(e.sum())
            if len(cages) < min_cages:
                rec.update(
                    {
                        f"rate_ratio_vs_genome_{g}": np.nan,
                        f"dispersion_{g}": np.nan,
                        f"df_resid_vs_genome_{g}": 0,
                        f"lrt_vs_genome_{g}": np.nan,
                        f"p_value_exact_vs_genome_{g}": np.nan,
                        f"p_value_chi2_vs_genome_{g}": np.nan,
                        f"p_value_f_vs_genome_{g}": np.nan,
                        f"note_{g}": NOTE_BELOW_FLOOR,
                    }
                )
            else:
                r = gene_vs_genome(o, e)
                rec.update(
                    {
                        f"rate_ratio_vs_genome_{g}": r.rate_ratio,
                        f"dispersion_{g}": r.dispersion,
                        f"df_resid_vs_genome_{g}": r.df_resid,
                        f"lrt_vs_genome_{g}": r.deviance,
                        f"p_value_exact_vs_genome_{g}": r.p_value_exact,
                        f"p_value_chi2_vs_genome_{g}": r.p_value_chi2,
                        f"p_value_f_vs_genome_{g}": r.p_value_f,
                        f"note_{g}": r.note,
                    }
                )
            # the biggest pile in this group's cages against Test A's own
            # discount (NaN when the test did not run: "no discount")
            rec[f"clump_flag_{g}"] = _clump_flag(
                rec[f"max_events_one_cage_{g}"], rec[f"dispersion_{g}"]
            )
        oa, la, _ = per_group[a]
        ob, lb, _ = per_group[b]
        rec[f"rate_{a}"] = float(oa.sum() / la.sum()) if la.sum() > 0 else np.nan
        rec[f"rate_{b}"] = float(ob.sum() / lb.sum()) if lb.sum() > 0 else np.nan
        if len(oa) < min_cages or len(ob) < min_cages:
            rec.update(
                {
                    f"rate_ratio_{a}_vs_{b}": np.nan,
                    "dispersion_between": np.nan,
                    "df_resid_between": 0,
                    "lrt_between": np.nan,
                    "p_value_best_between": np.nan,
                    "p_value_exact_between": np.nan,
                    "p_value_chi2_between": np.nan,
                    "p_value_f_between": np.nan,
                    "note_between": NOTE_BELOW_FLOOR,
                }
            )
        else:
            r = group_vs_group(oa, la, ob, lb)
            rec.update(
                {
                    f"rate_ratio_{a}_vs_{b}": r.rate_ratio,
                    "dispersion_between": r.dispersion,
                    "df_resid_between": r.df_resid,
                    "lrt_between": r.deviance,
                    # The gene's best case, only where the test gave a
                    # verdict: all its events in the group with the smaller
                    # share of the readable bases.  Total events and bases
                    # only, never which group the events fell in.
                    "p_value_best_between": (
                        best_possible_p_between(
                            float(oa.sum() + ob.sum()),
                            float(la.sum()),
                            float(lb.sum()),
                        )
                        if not math.isnan(r.p_value_exact)
                        else math.nan
                    ),
                    "p_value_exact_between": r.p_value_exact,
                    "p_value_chi2_between": r.p_value_chi2,
                    "p_value_f_between": r.p_value_f,
                    "note_between": r.note,
                }
            )
        # Test B looks at both groups' cages, so its flag reads the biggest
        # pile in either group against the between-group discount.
        rec["clump_flag_between"] = _clump_flag(
            max(rec[f"max_events_one_cage_{a}"], rec[f"max_events_one_cage_{b}"]),
            rec["dispersion_between"],
        )
        records.append(rec)
    out = pd.DataFrame(records)
    # One BH run per p-value column.  Test A corrects each of its three
    # columns over every gene it tested.  Test B corrects over its Tarone
    # family only (the genes whose best exact p is at or below alpha / K),
    # one family shared by its three columns so they stay comparable.
    in_family = _between_group_family(out, fdr_by_mag, alpha)
    for kind in P_VALUE_KINDS:
        for g in (a, b):
            stem = f"{kind}_vs_genome_{g}"
            _bh(out, f"p_value_{stem}", f"q_value_{stem}", fdr_by_mag)
        _bh(
            out,
            f"p_value_{kind}_between",
            f"q_value_{kind}_between",
            fdr_by_mag,
            family=in_family,
        )
    # A gene that was tested between the groups but is not in the family says
    # so in its note; untested genes keep the note they already have.
    left_out = out["p_value_exact_between"].notna() & ~in_family
    out.loc[left_out, "note_between"] = NOTE_OUT_OF_REACH
    return out[cols].reset_index(drop=True)
