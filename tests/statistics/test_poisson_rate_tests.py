"""Tests for the two Poisson rate tests (statistics/poisson_rate_tests.py).

Both tests compare Poisson counts of de novo events per cage against an
exposure, and each gives THREE p-values: an exact one (the result) and two
lookups of the likelihood-ratio statistic after the cage-agreement discount
``max(1, Pearson X2 / df_resid)`` (second opinions).

Test A, gene vs genome within a group (``gene_vs_genome``): observed events
``o_c`` per cage against expected ``e_c`` = the cage's genome-wide rate times
the gene's readable bases.  One rate ratio ``rr = sum(o) / sum(e)``;
LRT = 2 * (sum(o) * ln rr - (rr - 1) * sum(e)).  "Too many" only: the exact p
is the Poisson chance of ``sum(o)`` or more events at mean ``sum(e)``; the
lookups read the signed root of LRT / discount on the normal and the t curve.

Test B, gene across groups (``group_vs_group``): per-cage counts and
readable bases in two groups; rates r_a, r_b, pooled r_0;
LRT = 2 * (O_a ln(r_a / r_0) + O_b ln(r_b / r_0)) with 0 ln 0 = 0.  Two-sided:
the exact p is the binomial test of group a's events among all events against
group a's share of the readable bases; the lookups read LRT / discount on
chi-square(1) and F(1, df_resid).

The likelihood-ratio numbers were computed by hand and checked against scipy
/ statsmodels on 2026-11-01; the exact p-values and the one-sided lookups
(2026-12-03) are closed forms written out in each test or taken from
scipy.stats.
"""

from __future__ import annotations

import dataclasses
import inspect
import math

import numpy as np
import pytest
from scipy.stats import chi2
from scipy.stats import f as f_dist
from scipy.stats import poisson

from alleleflux.scripts.statistics.poisson_rate_tests import (
    RateTest,
    exact_p_between,
    exact_p_excess,
    gene_vs_genome,
    group_vs_group,
    result_columns,
)


class TestExactPExcess:
    """Test A's result: the chance of ``k`` or more events where ``E`` were expected."""

    def test_hand_numbers(self):
        # 4 events where 0.84 were expected: 1 - P(0..3) = 0.0107, and so on
        for k, e, want in (
            (4, 0.84, 0.0106991),
            (1, 0.005, 0.00498752),
            (3, 0.4, 0.00792633),
        ):
            assert exact_p_excess(k, e) == pytest.approx(want, rel=1e-5)

    def test_no_event_reads_one_however_many_were_expected(self):
        # "zero or more events" is certain: a gene nobody hit is never a hotspot
        assert exact_p_excess(0, 0.3) == 1.0 and exact_p_excess(0, 50.0) == 1.0

    def test_matches_the_summed_probabilities(self):
        # brute force: one minus the Poisson probabilities of 0 .. k - 1 events
        for e in (0.01, 0.5, 3.0):
            for k in range(8):
                below = sum(math.exp(-e) * e**j / math.factorial(j) for j in range(k))
                assert exact_p_excess(k, e) == pytest.approx(1.0 - below, abs=1e-12)

    def test_refuses_what_is_not_a_count(self):
        # half an event, a negative count, nothing expected: never rounded
        for args in ((1.5, 0.3), (-1, 0.3), (2, 0.0)):
            with pytest.raises(ValueError):
                exact_p_excess(*args)

    def test_an_infinite_count_is_refused_as_not_a_count(self):
        with pytest.raises(ValueError, match="whole number"):
            exact_p_excess(math.inf, 1.0)


class TestExactPBetween:
    """Test B's result: how unusual the split of the gene's events between the groups is."""

    def test_hand_numbers(self):
        # (events a, events b, bases a, bases b, p): 5 against 0 with equal
        # bases is 2 * 0.5 ** 5 = 0.0625; with 37 % of the bases in a, all 5
        # in a is 0.37 ** 5 = 0.0069
        cases = (
            (5, 0, 50.0, 50.0, 0.0625),
            (10, 0, 50.0, 50.0, 0.00195312),
            (5, 0, 37.0, 63.0, 0.0069344),
            (0, 5, 37.0, 63.0, 0.165214),
            (3, 2, 37.0, 63.0, 0.366256),
        )
        for a, b, la, lb, want in cases:
            assert exact_p_between(a, b, la, lb) == pytest.approx(want, rel=1e-5)

    def test_matches_the_definition_by_brute_force(self):
        # every split of 1..9 events at three shares: sum the splits that are
        # no more likely than the one seen
        for n in range(1, 10):
            for share in (0.2, 0.37, 0.5):
                pmf = [
                    math.comb(n, j) * share**j * (1 - share) ** (n - j)
                    for j in range(n + 1)
                ]
                for k in range(n + 1):
                    want = sum(p for p in pmf if p <= pmf[k] * (1 + 1e-7))
                    got = exact_p_between(k, n - k, share * 1000, (1 - share) * 1000)
                    assert got == pytest.approx(want, abs=1e-12)

    def test_swapping_the_groups_changes_nothing(self):
        assert exact_p_between(4, 1, 30.0, 70.0) == pytest.approx(
            exact_p_between(1, 4, 70.0, 30.0)
        )

    def test_a_large_count_is_fine(self):
        assert 0.0 <= exact_p_between(6000, 4000, 50.0, 50.0) < 1e-50

    def test_refuses_what_cannot_be_tested(self):
        # no event at all, half an event, a group with no bases, a negative count
        for args in (
            (0, 0, 10.0, 10.0),
            (2.5, 1, 10.0, 10.0),
            (2, 1, 0.0, 10.0),
            (-1, 3, 10.0, 10.0),
        ):
            with pytest.raises(ValueError):
                exact_p_between(*args)


def _binomial_two_sided(k: int, n: int, share: float) -> float:
    """The two-sided binomial p by brute force: every split no more likely than the one seen."""
    pmf = [math.comb(n, j) * share**j * (1 - share) ** (n - j) for j in range(n + 1)]
    return sum(p for p in pmf if p <= pmf[k] * (1 + 1e-7))


class TestRateTestFields:
    def test_three_p_values_and_nothing_raw(self):
        # exact is the result; chi2 and f are the two second opinions.  The
        # generic p_value and every "raw" twin are gone.
        names = {f.name for f in dataclasses.fields(RateTest)}
        assert names == {
            "rate_ratio",
            "deviance",
            "dispersion",
            "n",
            "note",
            "df_resid",
            "p_value_exact",
            "p_value_chi2",
            "p_value_f",
        }
        assert not any("raw" in name for name in names)


class TestGeneVsGenome:
    def test_hand_case_three_cages(self):
        # o = [3, 0, 1], e = [0.2, 0.14, 0.5]; sum o 4, sum e 0.84, rr 4.7619
        # LRT = 2*[4 ln 4.7619 - 3.7619*0.84] = 2*[6.2426 - 3.1600] = 6.1652
        # mu = rr*e = [0.952, 0.667, 2.381]
        # X2 = (3-.952)^2/.952 + .667 + (1-2.381)^2/2.381 = 4.403 + 0.667 + 0.801 = 5.870
        # phi = 5.870 / 2 = 2.935; discounted statistic 6.1652 / 2.935 = 2.10
        r = gene_vs_genome(np.array([3, 0, 1]), np.array([0.2, 0.14, 0.5]))
        assert isinstance(r, RateTest)
        assert r.rate_ratio == pytest.approx(4.7619, rel=1e-3)
        assert r.deviance == pytest.approx(6.1652, rel=1e-3)
        assert r.dispersion == pytest.approx(2.935, rel=1e-3)
        assert r.n == 3 and r.note == "" and r.df_resid == 2
        # The result: 4 or more events where 0.84 were expected.
        assert r.p_value_exact == pytest.approx(0.0106991, rel=1e-5)
        # The two second opinions are one-sided too ("more than its share?"):
        # the gene is above its share, so each is HALF the two-sided lookup
        # of the discounted statistic (0.1472 on chi-square, 0.2843 on F(1, 2)).
        assert r.p_value_chi2 == pytest.approx(0.0736, abs=5e-4)
        assert r.p_value_f == pytest.approx(0.142, abs=1e-3)
        assert r.p_value_chi2 == pytest.approx(
            0.5 * chi2.sf(6.1652 / 2.935, 1), rel=1e-3
        )
        assert r.p_value_f == pytest.approx(
            0.5 * f_dist.sf(6.1652 / 2.935, 1, 2), rel=1e-3
        )
        # one loud cage: the exact p is small, the cage-aware lookups are not
        assert r.p_value_exact < 0.05 < r.p_value_chi2 < r.p_value_f

    def test_underdispersed_case_keeps_dispersion_at_one(self):
        # o = [1,1,1,1], e = [0.1]*4: rr 10, LRT = 2*(4 ln 10 - 9*0.4) = 11.2207,
        # X2 = 0 -> phi floored at 1; two-sided chi2.sf(11.2207, 1) = 8.09e-4,
        # one-sided half of it.  Exact: 4 or more where 0.4 were expected.
        r = gene_vs_genome(np.ones(4), np.full(4, 0.1))
        assert r.rate_ratio == pytest.approx(10.0)
        assert r.deviance == pytest.approx(11.2207, rel=1e-4)
        assert r.dispersion == 1.0
        assert r.p_value_chi2 == pytest.approx(8.09e-4 / 2, rel=1e-2)
        below = sum(math.exp(-0.4) * 0.4**j / math.factorial(j) for j in range(4))
        assert r.p_value_exact == pytest.approx(1.0 - below, rel=1e-9)

    def test_observed_equal_to_expected_is_null(self):
        # exactly its share: the signed root is 0, so both lookups read 0.5;
        # the exact p is "3 or more where 3 were expected" = 0.5768
        r = gene_vs_genome(np.array([1.0, 2.0]), np.array([1.0, 2.0]))
        assert r.rate_ratio == pytest.approx(1.0)
        assert r.deviance == pytest.approx(0.0, abs=1e-12)
        assert r.p_value_chi2 == pytest.approx(0.5) and r.p_value_f == pytest.approx(
            0.5
        )
        assert r.p_value_exact == pytest.approx(1 - math.exp(-3) * 8.5, rel=1e-9)

    def test_no_events_is_tested_and_reads_no_excess(self):
        # A gene nobody hit was still examined: every cage with an expectation
        # could have hit it.  So it gets p-values (and with them a place in
        # the BH family), not a "no_events" note.  Four cages each expecting
        # 0.3: statistic 2 * 1.2 = 2.4, nothing to disagree about.
        r = gene_vs_genome(np.zeros(4), np.full(4, 0.3))
        assert r.note == "" and r.n == 4 and r.df_resid == 3
        assert r.rate_ratio == 0.0 and r.dispersion == 1.0
        assert r.deviance == pytest.approx(2.4)
        # "zero or more events" is certain
        assert r.p_value_exact == 1.0
        # below its share: one minus half the two-sided lookups (0.121335 on
        # chi-square, 0.219102 on F(1, 3))
        assert r.p_value_chi2 == pytest.approx(1 - 0.121335 / 2, rel=1e-5)
        assert r.p_value_f == pytest.approx(1 - 0.219102 / 2, rel=1e-5)
        assert r.p_value_chi2 == pytest.approx(0.939, abs=1e-3)
        assert r.p_value_f == pytest.approx(0.890, abs=1e-3)

    def test_zero_event_deviance_is_the_poisson_log_likelihood_ratio(self):
        # Brute force.  The best story (rate ratio 0) gives the observed zeros
        # probability 1 (log-likelihood 0); the boring story (rate ratio 1)
        # gives each cage exp(-e).  Twice the difference is 2 * sum(e).
        e = np.array([0.02, 0.4, 1.3, 0.07])
        assert gene_vs_genome(np.zeros(4), e).deviance == pytest.approx(
            -2 * poisson.logpmf(0, e).sum()
        )

    def test_no_events_where_many_were_expected_is_never_a_hit(self):
        # The test is one-sided in every column.  Nothing seen where 4.8 were
        # expected used to read 0.0019 (two-sided chi-square): a cold gene
        # called as if it were hot.  Now all three say "no excess".
        r = gene_vs_genome(np.zeros(8), np.full(8, 0.6))
        assert r.rate_ratio == 0.0 and r.deviance == pytest.approx(9.6)
        assert r.p_value_exact == 1.0
        assert r.p_value_chi2 == pytest.approx(0.999, abs=1e-3)
        assert r.p_value_f == pytest.approx(0.991, abs=1e-3)
        assert r.p_value_chi2 == pytest.approx(1 - chi2.sf(9.6, 1) / 2, rel=1e-9)

    def test_one_sided_lookups_are_half_the_two_sided_ones(self):
        # 300 random genes.  Above its share a gene's lookup is half of the
        # two-sided p of the discounted statistic; below, one minus that half.
        rng = np.random.default_rng(7)
        checked_above = checked_below = 0
        for _ in range(300):
            n = int(rng.integers(2, 12))
            e = rng.uniform(0.05, 1.5, size=n)
            o = rng.poisson(e * rng.choice([0.3, 1.0, 3.0])).astype(float)
            r = gene_vs_genome(o, e)
            stat = r.deviance / r.dispersion
            half_chi2 = 0.5 * chi2.sf(stat, 1)
            half_f = 0.5 * f_dist.sf(stat, 1, r.df_resid)
            if r.rate_ratio > 1:
                checked_above += 1
                assert r.p_value_chi2 == pytest.approx(half_chi2, rel=1e-9)
                assert r.p_value_f == pytest.approx(half_f, rel=1e-9)
            else:
                checked_below += 1
                assert r.p_value_chi2 == pytest.approx(1 - half_chi2, rel=1e-9)
                assert r.p_value_f == pytest.approx(1 - half_f, rel=1e-9)
            assert r.p_value_exact == pytest.approx(
                poisson.sf(o.sum() - 1, e.sum()) if o.sum() else 1.0, rel=1e-12
            )
        assert checked_above > 50 and checked_below > 50

    def test_no_events_uses_only_the_cages_with_an_expectation(self):
        # cages expecting 0 are dropped first, as for a gene with events
        r = gene_vs_genome(np.zeros(4), np.array([0.3, 0.0, 0.5, 0.0]))
        assert r.n == 2 and r.df_resid == 1
        assert r.deviance == pytest.approx(1.6)
        assert r.p_value_chi2 == pytest.approx(1 - 0.205903 / 2, rel=1e-5)
        # one cage left: no spare cage, so no F lookup; the other two stay
        one = gene_vs_genome(np.zeros(1), np.array([0.7]))
        assert one.n == 1 and one.df_resid == 0 and math.isnan(one.p_value_f)
        assert one.p_value_chi2 == pytest.approx(1 - 0.236724 / 2, rel=1e-5)
        assert one.p_value_exact == 1.0

    def test_no_events_with_a_huge_expectation_gives_a_number(self):
        # every column must stay a number so BH can use it
        r = gene_vs_genome(np.zeros(8), np.full(8, 100.0))
        assert r.p_value_exact == 1.0 and r.note == ""
        assert r.p_value_chi2 == pytest.approx(1.0) and r.p_value_f == pytest.approx(
            1.0
        )

    def test_no_exposure_is_untestable(self):
        # no cage read any of the gene, so no cage can have hit it either
        r = gene_vs_genome(np.zeros(2), np.zeros(2))
        assert math.isnan(r.p_value_exact) and math.isnan(r.rate_ratio)
        assert math.isnan(r.p_value_chi2) and math.isnan(r.p_value_f)
        assert r.note == "no_exposure"

    def test_cages_with_zero_expected_and_zero_observed_are_dropped_first(self):
        # the third cage searched nothing in this gene: it cannot contribute
        full = gene_vs_genome(np.array([3, 0]), np.array([0.2, 0.14]))
        padded = gene_vs_genome(np.array([3, 0, 0]), np.array([0.2, 0.14, 0.0]))
        assert padded.n == 2
        assert padded.deviance == pytest.approx(full.deviance)
        assert padded.p_value_exact == pytest.approx(full.p_value_exact)
        assert padded.p_value_chi2 == pytest.approx(full.p_value_chi2)

    def test_an_event_where_nothing_was_expected_is_a_contract_violation(self):
        # expected is 0 only when the cage read none of the gene or had no
        # events anywhere; an observed event there means the tables disagree
        with pytest.raises(ValueError, match="expected 0"):
            gene_vs_genome(np.array([3, 0, 5]), np.array([0.2, 0.14, 0.0]))

    def test_half_an_event_is_refused(self):
        # counts are whole numbers; 2.5 events means a bug upstream
        with pytest.raises(ValueError, match="whole number"):
            gene_vs_genome(np.array([2.5, 0.0]), np.array([0.2, 0.14]))

    def test_half_events_that_add_up_to_a_whole_number_are_refused(self):
        # 0.5 + 0.5 + 1 = 2 looks like a count once it is summed; each cage
        # still has to hold a whole number of events, or something upstream
        # is wrong
        with pytest.raises(ValueError, match="whole number"):
            gene_vs_genome(np.array([0.5, 0.5, 1.0]), np.array([0.2, 0.2, 0.2]))

    def test_one_cage_has_no_dispersion_estimate_and_uses_one(self):
        r = gene_vs_genome(np.array([3]), np.array([0.5]))
        assert r.n == 1 and r.dispersion == 1.0
        assert r.deviance == pytest.approx(2 * (3 * math.log(6) - 5 * 0.5), rel=1e-6)
        # no spare cage: exact and chi-square exist, the F lookup cannot
        assert r.df_resid == 0
        assert r.p_value_exact == pytest.approx(poisson.sf(2, 0.5), rel=1e-12)
        assert not math.isnan(r.p_value_chi2) and math.isnan(r.p_value_f)

    def test_mismatched_lengths_raise(self):
        with pytest.raises(ValueError, match="length"):
            gene_vs_genome(np.array([1, 2]), np.array([0.5]))


class TestGroupVsGroup:
    def test_all_events_in_one_group(self):
        # o_a = [1,1,1,1], L_a = [100]*4; o_b = [0]*4, L_b = [100]*4
        # r_a = 0.01, r_b = 0, r_0 = 0.005; LRT = 2 * 4 ln 2 = 5.5452
        # X2 = 0 (every cage sits on its group's rate) -> phi 1
        r = group_vs_group(
            np.ones(4), np.full(4, 100.0), np.zeros(4), np.full(4, 100.0)
        )
        assert r.rate_ratio == math.inf
        assert r.deviance == pytest.approx(5.5452, rel=1e-4)
        assert r.dispersion == 1.0
        assert r.n == 8 and r.note == "" and r.df_resid == 6
        # The result: 4 against 0 with equal bases, 2 * 0.5 ** 4.
        assert r.p_value_exact == pytest.approx(0.125)
        # The two lookups of the same statistic: chi-square(1) and F(1, 6).
        # Both are bolder than the exact p at so few events.
        assert r.p_value_chi2 == pytest.approx(0.0185, rel=1e-2)
        assert r.p_value_f == pytest.approx(0.0567, rel=1e-2)

    def test_eight_cages_per_group_one_event_each(self):
        # LRT = 2 * 8 ln 2 = 11.09; F.sf(11.09, 1, 14) = 0.0050;
        # exact 2 * 0.5 ** 8 = 0.0078
        r = group_vs_group(
            np.ones(8), np.full(8, 100.0), np.zeros(8), np.full(8, 100.0)
        )
        assert r.p_value_f == pytest.approx(0.0050, rel=2e-2)
        assert r.p_value_exact == pytest.approx(2 * 0.5**8)
        assert r.df_resid == 14

    def test_all_events_in_the_other_group_gives_ratio_zero_same_p(self):
        r = group_vs_group(
            np.zeros(4), np.full(4, 100.0), np.ones(4), np.full(4, 100.0)
        )
        assert r.rate_ratio == 0.0
        assert r.p_value_f == pytest.approx(0.0567, rel=1e-2)
        assert r.p_value_exact == pytest.approx(0.125)

    def test_regular_case_matches_statsmodels_glm(self):
        # o_a=[2,0,1,3], L_a=[120,80,100,150]; o_b=[0,1,0,1], L_b=[100,100,90,110]
        # r_a = 6/450 = 0.013333, r_b = 2/400 = 0.005, LRT = 1.64959,
        # X2 = 3.568 -> 3.568/6 < 1 so phi = 1, F.sf(1.64959, 1, 6) = 0.2464
        oa, la = np.array([2, 0, 1, 3.0]), np.array([120, 80, 100, 150.0])
        ob, lb = np.array([0, 1, 0, 1.0]), np.array([100, 100, 90, 110.0])
        r = group_vs_group(oa, la, ob, lb)
        assert r.rate_ratio == pytest.approx(0.013333 / 0.005, rel=1e-4)
        assert r.deviance == pytest.approx(1.64959, rel=1e-4)
        assert r.dispersion == 1.0
        assert r.p_value_f == pytest.approx(0.2464, rel=1e-3)
        # exact: 6 of the 8 events in the group holding 450 / 850 of the bases
        assert r.p_value_exact == pytest.approx(
            _binomial_two_sided(6, 8, 450 / 850), rel=1e-9
        )
        sm = pytest.importorskip("statsmodels.api")
        o = np.concatenate([oa, ob])
        x = sm.add_constant(np.concatenate([np.ones(4), np.zeros(4)]))
        fit = sm.GLM(
            o, x, family=sm.families.Poisson(), offset=np.log(np.concatenate([la, lb]))
        ).fit()
        assert r.deviance == pytest.approx(fit.null_deviance - fit.deviance, abs=1e-6)

    def test_overdispersed_case_inflates_the_scale(self):
        # one burst cage in group a: counts [10, 0, 0, 0] over equal exposure
        r = group_vs_group(
            np.array([10, 0, 0, 0.0]), np.full(4, 100.0), np.zeros(4), np.full(4, 100.0)
        )
        # r_a = 0.025, mu_a = 2.5 each: X2 = (7.5^2 + 3*2.5^2)/2.5 = (56.25+18.75)/2.5 = 30; group b adds 0
        # phi = 30 / (8 - 2) = 5
        assert r.dispersion == pytest.approx(5.0)
        plain = 2 * 10 * math.log(0.025 / 0.0125)  # 13.863
        assert r.deviance == pytest.approx(plain, rel=1e-4)
        assert r.p_value_f == pytest.approx(f_dist.sf(plain / 5.0, 1, 6), rel=1e-6)
        assert r.p_value_chi2 == pytest.approx(chi2.sf(plain / 5.0, 1), rel=1e-6)
        # the exact p counts ten independent events and cannot see the cage
        assert r.p_value_exact == pytest.approx(2 * 0.5**10)
        assert r.p_value_exact < 1e-2 < r.p_value_chi2 < r.p_value_f

    def test_a_loud_cage_and_ten_agreeing_cages_read_the_same_exact_p(self):
        # The exact test's blind spot, pinned.  15 cages per group, ten events
        # in group a and none in b.  All ten in ONE cage: the cages disagree
        # (dispersion 5), the lookups back off, the exact p does not.  One in
        # each of ten cages: nothing to discount, all three are small.
        bases = np.full(15, 100.0)
        loud = np.zeros(15)
        loud[0] = 10
        r = group_vs_group(loud, bases, np.zeros(15), bases)
        assert r.dispersion == pytest.approx(5.0)
        assert r.p_value_exact == pytest.approx(0.00195, rel=5e-3)
        assert r.p_value_chi2 == pytest.approx(0.0959, rel=5e-3)
        assert r.p_value_f == pytest.approx(0.107, rel=5e-3)
        spread = np.zeros(15)
        spread[:10] = 1
        s = group_vs_group(spread, bases, np.zeros(15), bases)
        assert s.dispersion == 1.0
        assert s.p_value_exact == pytest.approx(r.p_value_exact)
        assert s.p_value_chi2 == pytest.approx(0.000197, rel=5e-3)
        assert s.p_value_f == pytest.approx(0.000878, rel=5e-3)

    def test_one_cage_per_group_is_untestable_there_is_no_replicate(self):
        # 2 cages - 2 rates = 0 spare cages: a cage-as-replicate test has no
        # replicate, so no p-value of any kind, the exact one included
        r = group_vs_group(
            np.array([3.0]), np.array([100.0]), np.array([0.0]), np.array([100.0])
        )
        assert r.df_resid == 0
        assert math.isnan(r.dispersion)
        assert r.note == "no_residual_df"
        assert r.rate_ratio == math.inf  # the effect size is still reported
        assert math.isnan(r.p_value_exact)
        assert math.isnan(r.p_value_chi2) and math.isnan(r.p_value_f)

    def test_no_events_anywhere_is_untestable(self):
        r = group_vs_group(np.zeros(3), np.full(3, 50.0), np.zeros(3), np.full(3, 50.0))
        assert math.isnan(r.p_value_exact) and math.isnan(r.rate_ratio)
        assert math.isnan(r.p_value_chi2) and math.isnan(r.p_value_f)
        assert r.note == "no_events"

    def test_a_group_with_no_exposure_is_untestable(self):
        r = group_vs_group(
            np.array([1.0]), np.array([10.0]), np.array([0.0]), np.array([0.0])
        )
        assert math.isnan(r.p_value_exact)
        assert r.note == "no_exposure"

    def test_half_an_event_is_refused(self):
        with pytest.raises(ValueError, match="whole number"):
            group_vs_group(
                np.array([1.5, 0.0, 0.0]),
                np.full(3, 10.0),
                np.array([1.0, 0.0, 0.0]),
                np.full(3, 10.0),
            )

    def test_half_events_that_add_up_to_a_whole_number_are_refused(self):
        with pytest.raises(ValueError, match="whole number"):
            group_vs_group(
                np.array([0.5, 0.5, 0.0]),
                np.full(3, 10.0),
                np.array([1.0, 0.0, 0.0]),
                np.full(3, 10.0),
            )

    def test_one_cage_per_group_still_checks_the_counts(self):
        # no p-value of any kind is given with one cage per group, but half
        # an event is refused there too, before the "no replicate" answer
        with pytest.raises(ValueError, match="whole number"):
            group_vs_group(
                np.array([1.5]), np.array([10.0]), np.array([0.0]), np.array([10.0])
            )

    def test_mismatched_lengths_raise(self):
        with pytest.raises(ValueError, match="length"):
            group_vs_group(
                np.array([1.0, 2.0]),
                np.array([10.0]),
                np.array([0.0]),
                np.array([10.0]),
            )


# ---------------------------------------------------------------------------
# Test B's correction family: the best p a gene could ever get, and Tarone's
# counting rule that keeps only the genes that could reach significance
# ---------------------------------------------------------------------------

from alleleflux.scripts.statistics.poisson_rate_tests import (
    best_possible_p_between,
    tarone_family,
)


class TestBestPossibleP:
    def test_the_worked_numbers(self):
        # one group holds 37 % of the readable bases; the best case puts all n
        # events there, and no other split is as unlikely: 0.37 ** n
        for n, want in ((1, 0.37), (2, 0.1369), (5, 0.0069344), (10, 4.80858e-05)):
            assert best_possible_p_between(n, 37.0, 63.0) == pytest.approx(
                want, rel=1e-5
            )

    def test_it_does_not_matter_which_group_holds_the_smaller_share(self):
        assert best_possible_p_between(5, 37.0, 63.0) == pytest.approx(
            best_possible_p_between(5, 63.0, 37.0), rel=1e-12
        )

    def test_equal_shares_tie(self):
        # with equal bases "all in a" and "all in b" are equally unlikely, so
        # each counts the other: 2 * 0.5 ** n (3 events: 0.25; 1 event: 1)
        assert best_possible_p_between(3, 50.0, 50.0) == pytest.approx(0.25)
        for n in range(1, 9):
            assert best_possible_p_between(n, 50.0, 50.0) == pytest.approx(
                min(1.0, 2 * 0.5**n)
            )

    def test_no_split_beats_it_and_one_split_equals_it(self):
        # brute force: every split of 1..9 events at three shares
        for n in range(1, 10):
            for share in (0.2, 0.37, 0.5):
                la, lb = share * 1000, (1 - share) * 1000
                best = best_possible_p_between(n, la, lb)
                every = [exact_p_between(k, n - k, la, lb) for k in range(n + 1)]
                assert all(p >= best * (1 - 1e-12) for p in every)
                assert min(every) == pytest.approx(best, rel=1e-12)

    def test_it_is_the_tests_own_p_for_the_extreme_split(self):
        # 18 cages of 100 bases with no event, 13 cages of 80 bases of which 5
        # hold one event each: all 5 events sit in the group with fewer bases,
        # so the test's exact p IS the best case
        hit = np.array([1.0] * 5 + [0.0] * 8)
        r = group_vs_group(np.zeros(18), np.full(18, 100.0), hit, np.full(13, 80.0))
        assert best_possible_p_between(5, 1800.0, 1040.0) == pytest.approx(
            r.p_value_exact, rel=1e-12
        )

    def test_it_reads_total_events_and_bases_only(self):
        # no cage count, and never which group the events fell in
        assert list(inspect.signature(best_possible_p_between).parameters) == [
            "n_events",
            "bases_a",
            "bases_b",
        ]

    def test_more_events_can_only_lower_it(self):
        ps = [best_possible_p_between(n, 40.0, 60.0) for n in range(1, 12)]
        assert all(later < earlier for earlier, later in zip(ps, ps[1:]))

    def test_untestable_inputs_give_nan(self):
        # no event, or a group without readable bases
        for args in ((0, 10.0, 10.0), (3, 0.0, 10.0), (3, 10.0, 0.0)):
            assert math.isnan(best_possible_p_between(*args))


class TestTaroneFamily:
    def test_the_six_gene_example(self):
        # k = 1: bar 0.05, three genes could beat it (3 > 1).
        # k = 2: bar 0.025, two genes could (2 <= 2): stop, K = 2.
        mask, k = tarone_family(np.array([0.5, 0.3, 0.2, 0.04, 0.008, 0.004]), 0.05)
        assert k == 2
        assert mask.tolist() == [False, False, False, False, True, True]

    def test_nobody_can_reach_alpha(self):
        mask, k = tarone_family(np.array([0.3, 0.06, np.nan]), 0.05)
        assert k == 1 and not mask.any()

    def test_one_gene_that_can_reach_alpha_is_a_family_of_one(self):
        mask, k = tarone_family(np.array([0.3, 0.04, 0.9]), 0.05)
        assert k == 1 and mask.tolist() == [False, True, False]

    def test_ties_at_the_bar_all_stay(self):
        # k = 1: three genes at or under 0.05 (3 > 1).  k = 2: bar 0.025, the
        # two tied genes sit exactly on it and both count (2 <= 2).
        mask, k = tarone_family(np.array([0.025, 0.025, 0.04, 0.9]), 0.05)
        assert k == 2 and mask.tolist() == [True, True, False, False]

    def test_matches_the_definition_by_brute_force(self):
        rng = np.random.default_rng(7)
        for _ in range(200):
            size = int(rng.integers(1, 40))
            p = rng.uniform(1e-6, 1, size=size) ** rng.uniform(1, 6)
            mask, k = tarone_family(p, 0.05)
            counts = [(p <= 0.05 / j).sum() for j in range(1, size + 1)]
            want = next(j for j, c in enumerate(counts, start=1) if c <= j)
            assert k == want
            assert (mask == (p <= 0.05 / want)).all()

    def test_the_family_never_holds_more_genes_than_k(self):
        rng = np.random.default_rng(11)
        for _ in range(100):
            p = rng.uniform(0, 0.2, size=int(rng.integers(1, 60)))
            mask, k = tarone_family(p, 0.05)
            assert mask.sum() <= k

    def test_nan_never_enters(self):
        mask, k = tarone_family(np.array([np.nan, 1e-9]), 0.05)
        assert k == 1 and mask.tolist() == [False, True]

    def test_empty_input(self):
        mask, k = tarone_family(np.array([]), 0.05)
        assert k == 1 and mask.shape == (0,)

    def test_bad_alpha_raises(self):
        for bad in (0.0, 1.0, 1.5, -0.1):
            with pytest.raises(ValueError, match="alpha"):
                tarone_family(np.array([0.01]), bad)


# ---------------------------------------------------------------------------
# Task 5: the per-gene driver (floors + BH)
# ---------------------------------------------------------------------------

import pandas as pd
from statsmodels.stats.multitest import multipletests

from alleleflux.scripts.statistics.poisson_rate_tests import (
    test_every_gene as every_gene,  # aliased: pytest would collect the bare name
)

GROUPS = ("treatment", "control")
CAGES = [("treatment", c) for c in "ABCD"] + [("control", c) for c in "EFGH"]


def _gene_cage(rows, mag="M"):
    """rows: (gene_id, group, replicate, n_de_novo, covered_bp, gene_length) -> Task 3's gene x cage frame.

    ``n_de_novo_strict`` (the counted events worded exactly ``de_novo``) is set
    equal to ``n_de_novo``: every event of these fixtures is a clean de novo
    unless a test overwrites the column.
    """
    df = pd.DataFrame(
        rows,
        columns=[
            "gene_id",
            "group",
            "replicate",
            "n_de_novo",
            "covered_bp",
            "gene_length",
        ],
    )
    df["n_de_novo_strict"] = df["n_de_novo"]
    df["mag_id"] = mag
    df["entered"] = df["covered_bp"] > 0
    df["covered_fraction"] = df["covered_bp"] / df["gene_length"]
    return df


def _cage_totals(rows, mag="M"):
    """rows: (group, replicate, n_de_novo_total, covered_bp_total)."""
    df = pd.DataFrame(
        rows, columns=["group", "replicate", "n_de_novo_total", "covered_bp_total"]
    )
    df["mag_id"] = mag
    return df


def _plant_fixture(hot_events=(1, 1, 1, 1), gene_bp=100, genome_bp=1000):
    """Three genes x eight cages.  gX: one event per treatment cage (the
    regression plant's shape), none in control; gY: nothing anywhere;
    gZ: one event in one control cage.  Every gene is fully readable in every
    cage; each cage's genome-wide total is exactly its events in these genes."""
    gene_rows, totals = [], []
    for group, rep in CAGES:
        x = hot_events["ABCD".index(rep)] if group == "treatment" else 0
        z = 1 if (group, rep) == ("control", "E") else 0
        gene_rows += [
            ("gX", group, rep, x, gene_bp, gene_bp),
            ("gY", group, rep, 0, gene_bp, gene_bp),
            ("gZ", group, rep, z, gene_bp, gene_bp),
        ]
        totals.append((group, rep, x + z, genome_bp))
    return _gene_cage(gene_rows), _cage_totals(totals)


RARE_CAGES = [("treatment", c) for c in "ABCDEFGH"] + [
    ("control", c) for c in "IJKLMNOP"
]


def _rare_event_fixture(mag="M", hits=(("g000", "A"), ("g001", "B"), ("g002", "C"))):
    """200 genes of 100 bases (a 20,000-base genome), 8 cages per group, events rare.

    ``hits`` lists the (gene, treatment cage) pairs that hold ONE event each;
    by default three cages hold one event each, in three different genes.
    Control has no event.  Every gene is fully readable in every cage, and each
    cage's genome-wide total is exactly its events in these genes.

    Worked numbers for the default: a hit gene expects 1 * 100 / 20,000 = 0.005
    in each of the three cages that saw an event (0 in the other five, which
    are dropped), so 0.015 in total against 1 observed: rate ratio 66.7,
    statistic 6.43, dispersion 1, exact p 1 - exp(-0.015) = 0.0149, chi-square
    lookup 0.0056 (half of the two-sided 0.0112).  A gene with no event expects
    the same 0.015: statistic 0.03, exact p 1, chi-square lookup 0.569 (one
    minus half of the two-sided 0.862).
    """
    hit = {(gene, cage): 1 for gene, cage in hits}
    gene_rows, totals = [], []
    for group, rep in RARE_CAGES:
        for i in range(200):
            gene = f"g{i:03d}"
            n = hit.get((gene, rep), 0) if group == "treatment" else 0
            gene_rows.append((gene, group, rep, n, 100, 100))
        in_cage = sum(1 for (_, cage) in hit if cage == rep and group == "treatment")
        totals.append((group, rep, in_cage, 20000))
    return _gene_cage(gene_rows, mag=mag), _cage_totals(totals, mag=mag)


class TestTestEveryGene:
    def test_hot_gene_and_empty_gene_on_the_plant(self):
        gc, tot = _plant_fixture()
        out = every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
        assert list(out.columns) == result_columns(GROUPS)
        assert list(out.gene_id) == ["gX", "gY", "gZ"]
        x = out.set_index("gene_id").loc["gX"]
        # Test A, treatment: each treatment cage has 1 event over 1,000 bases,
        # so gX (100 bases) is owed 0.1 per cage: o = [1,1,1,1], e = [0.1]*4
        ra = gene_vs_genome(np.ones(4), np.full(4, 0.1))
        assert x["n_cages_treatment"] == 4
        assert x["n_de_novo_treatment"] == 4
        assert x["expected_treatment"] == pytest.approx(0.4)
        assert x["rate_ratio_vs_genome_treatment"] == pytest.approx(10.0)
        assert x["lrt_vs_genome_treatment"] == pytest.approx(ra.deviance)
        assert x["df_resid_vs_genome_treatment"] == 3
        # the result: 4 or more events where 0.4 were expected
        below = sum(math.exp(-0.4) * 0.4**j / math.factorial(j) for j in range(4))
        assert x["p_value_exact_vs_genome_treatment"] == pytest.approx(1 - below)
        # the two one-sided lookups of the discounted statistic (dispersion 1)
        assert x["p_value_chi2_vs_genome_treatment"] == pytest.approx(
            0.5 * chi2.sf(ra.deviance, 1)
        )
        assert x["p_value_f_vs_genome_treatment"] == pytest.approx(
            0.5 * f_dist.sf(ra.deviance, 1, 3)
        )
        assert x["note_treatment"] == ""
        # Test A, control: gX has no event there, but it was examined, so it is
        # tested.  Control's only event is gZ's in cage E, so gX expects 0.1 in
        # that cage and 0 in the others: exact p 1 (no excess), the chi-square
        # lookup one minus half of chi2.sf(0.2, 1) = 0.654721, and no F lookup
        # (one informative cage, no spare one).
        assert x["n_de_novo_control"] == 0
        assert x["note_control"] == ""
        assert x["rate_ratio_vs_genome_control"] == 0.0
        assert x["p_value_exact_vs_genome_control"] == 1.0
        assert x["p_value_chi2_vs_genome_control"] == pytest.approx(
            1 - 0.654721 / 2, rel=1e-5
        )
        assert math.isnan(x["p_value_f_vs_genome_control"])
        # Test B: 4 cages x 1 event over 100 bases vs 4 cages x 0 over 100
        assert x["rate_treatment"] == pytest.approx(4 / 400)
        assert x["rate_control"] == 0.0
        assert x["rate_ratio_treatment_vs_control"] == math.inf
        assert x["lrt_between"] == pytest.approx(5.5452, rel=1e-4)
        assert x["df_resid_between"] == 6
        assert x["p_value_exact_between"] == pytest.approx(0.125)  # 2 * 0.5 ** 4
        assert x["p_value_chi2_between"] == pytest.approx(0.0185, rel=1e-2)
        assert x["p_value_f_between"] == pytest.approx(0.0567, rel=1e-2)
        # 4 against 0 IS the most extreme split four events can show, so the
        # gene's best possible p is its own exact p.  That is above 0.05: four
        # events can never be significant between two groups of equal size,
        # so the gene is left out of the correction and gets no q-value.
        assert x["p_value_best_between"] == pytest.approx(x["p_value_exact_between"])
        assert x["note_between"] == "out_of_reach"
        for q_col in BETWEEN_Q_COLUMNS:
            assert math.isnan(x[q_col]), q_col
        # All three genes are tested in treatment (gY and gZ with no event
        # there), so gX's q is corrected over three p-values, not over its own:
        # the smallest of three is p * 3 / 1, in every one of the three columns.
        for kind in ("exact", "chi2", "f"):
            family = out[f"p_value_{kind}_vs_genome_treatment"].to_numpy()
            assert not np.isnan(family).any()
            assert out[f"q_value_{kind}_vs_genome_treatment"].to_numpy() == (
                pytest.approx(multipletests(family, method="fdr_bh")[1])
            ), kind
            assert x[f"q_value_{kind}_vs_genome_treatment"] == pytest.approx(
                3 * x[f"p_value_{kind}_vs_genome_treatment"]
            )
        # gY: no event anywhere.  The within-group test still examined it, so
        # it has p-values in each group (treatment expects 4 x 0.1, control
        # 0.1 in cage E), all of them saying "no excess"; the between-group
        # test has nothing to compare.
        y = out.set_index("gene_id").loc["gY"]
        assert y["rate_ratio_vs_genome_treatment"] == 0.0
        assert y["lrt_vs_genome_treatment"] == pytest.approx(0.8)
        assert y["p_value_exact_vs_genome_treatment"] == 1.0
        assert y["q_value_exact_vs_genome_treatment"] == 1.0
        assert y["p_value_chi2_vs_genome_treatment"] == pytest.approx(
            1 - 0.371093 / 2, rel=1e-5
        )
        assert y["p_value_f_vs_genome_treatment"] == pytest.approx(
            1 - 0.436998 / 2, rel=1e-5
        )
        assert y["p_value_exact_vs_genome_control"] == 1.0
        assert not math.isnan(y["q_value_chi2_vs_genome_control"])
        for col in (
            "lrt_between",
            "p_value_best_between",
            "p_value_exact_between",
            "p_value_chi2_between",
            "p_value_f_between",
            *BETWEEN_Q_COLUMNS,
        ):
            assert math.isnan(y[col]), col
        assert (y["note_treatment"], y["note_control"], y["note_between"]) == (
            "",
            "",
            "no_events",
        )
        # gZ: one control event in cage E; control's genome total there is 1, so
        # gZ's expected in E is 0.1 and 0 elsewhere: 1 or more where 0.1 were
        # expected, 1 - exp(-0.1)
        z = out.set_index("gene_id").loc["gZ"]
        assert z["n_de_novo_control"] == 1 and z["note_control"] == ""
        assert z["p_value_exact_vs_genome_control"] == pytest.approx(1 - math.exp(-0.1))
        assert z["rate_ratio_treatment_vs_control"] == 0.0
        assert z["min_covered_fraction"] == 1.0
        # one event in all and equal bases: either split is as likely as the
        # other, so the exact p and the best case are both 1
        assert z["p_value_exact_between"] == 1.0
        assert z["p_value_best_between"] == 1.0
        assert z["note_between"] == "out_of_reach"

    def test_bh_runs_per_family_over_the_tested_genes_only(self):
        gc, tot = _plant_fixture()
        out = every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
        # between the groups: nobody can reach 0.05 here, so nobody is corrected
        assert out[BETWEEN_Q_COLUMNS].isna().all().all()
        # the within-group family is corrected on its own
        pa = out["p_value_exact_vs_genome_treatment"]
        assert out.loc[
            pa.notna(), "q_value_exact_vs_genome_treatment"
        ].to_numpy() == pytest.approx(multipletests(pa[pa.notna()], method="fdr_bh")[1])

    def test_single_event_genes_are_not_called_when_events_are_rare(self):
        # The case the wide family exists for.  Three genes hold one event
        # each, 197 examined genes hold none.  A hit gene expects 0.015 in
        # all, so its exact p is 1 - exp(-0.015) = 0.0149.  Corrected over the
        # 3 hit genes alone it would be called; corrected over all 200 genes
        # that had the chance to be hit, q = 0.0149 * 200 / 3 = 0.99.
        gc, tot = _rare_event_fixture()
        out = every_gene(
            gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05
        ).set_index("gene_id")
        hit = out.loc[["g000", "g001", "g002"]]
        p_hit = 1 - math.exp(-0.015)
        assert hit["p_value_exact_vs_genome_treatment"].tolist() == pytest.approx(
            [p_hit] * 3
        )
        assert hit["q_value_exact_vs_genome_treatment"].tolist() == pytest.approx(
            [p_hit * 200 / 3] * 3
        )
        # the chi-square lookup is bolder (half of 0.0112246), and still not called
        assert hit["p_value_chi2_vs_genome_treatment"].tolist() == pytest.approx(
            [0.0112246 / 2] * 3, rel=1e-4
        )
        for kind in ("exact", "chi2", "f"):
            q = out[f"q_value_{kind}_vs_genome_treatment"]
            assert q.notna().sum() == 200 and (q < 0.05).sum() == 0, kind
        # a gene with no event: expects 0.015, exact p 1, q 1, note blank
        quiet = out.loc["g100"]
        assert quiet["note_treatment"] == "" and quiet["n_de_novo_treatment"] == 0
        assert quiet["p_value_exact_vs_genome_treatment"] == 1.0
        assert quiet["q_value_exact_vs_genome_treatment"] == 1.0
        assert quiet["p_value_chi2_vs_genome_treatment"] == pytest.approx(
            1 - 0.862490 / 2, rel=1e-5
        )
        # control has no event anywhere in the genome: nothing to compare
        # against, so no gene is tested there and none joins a family
        assert (out["note_control"] == "no_exposure").all()
        assert out["q_value_exact_vs_genome_control"].isna().all()

    def test_fdr_by_mag_puts_a_zero_event_gene_in_its_own_genome_family(self):
        # Two genomes stacked: M1 with three single-event genes, M2 with one.
        # Corrected per genome, each genome's 200 genes are one family.
        gc1, tot1 = _rare_event_fixture(mag="M1")
        gc2, tot2 = _rare_event_fixture(mag="M2", hits=(("g000", "A"),))
        gc2["gene_id"] = "n" + gc2["gene_id"]
        gc = pd.concat([gc1, gc2], ignore_index=True)
        tot = pd.concat([tot1, tot2], ignore_index=True)
        out = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=True, alpha=0.05)
        p_col, q_col = (
            "p_value_exact_vs_genome_treatment",
            "q_value_exact_vs_genome_treatment",
        )
        for mag in ("M1", "M2"):
            rows = out[out.mag_id == mag]
            assert rows[p_col].notna().sum() == 200
            assert rows[q_col].to_numpy() == pytest.approx(
                multipletests(rows[p_col], method="fdr_bh")[1]
            )
        # pooled, the 400 genes are one family, so the q-values differ
        pooled = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        assert pooled[q_col].to_numpy() == pytest.approx(
            multipletests(pooled[p_col], method="fdr_bh")[1]
        )
        assert not np.allclose(pooled[q_col], out[q_col])

    def test_a_zero_event_gene_with_a_huge_expectation_is_never_called(self):
        # 4 x 10,000 events expected and none seen: every column reads 1 (no
        # excess) and stays a number, so BH takes it
        gc, tot = _plant_fixture(gene_bp=100, genome_bp=1000)
        tot.loc[tot.group == "treatment", "n_de_novo_total"] = 100_000
        out = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        ).set_index("gene_id")
        y = out.loc["gY"]
        assert y["rate_ratio_vs_genome_treatment"] == 0.0
        for kind in ("exact", "chi2", "f"):
            assert y[f"p_value_{kind}_vs_genome_treatment"] == pytest.approx(1.0)
            assert y[f"q_value_{kind}_vs_genome_treatment"] == pytest.approx(1.0)
            assert out[f"q_value_{kind}_vs_genome_treatment"].notna().all()

    def test_cage_floor_blocks_a_group_with_too_few_entered_cages(self):
        gc, tot = _plant_fixture()
        # control cage H never read gX: three entered control cages for gX
        gc.loc[
            (gc.gene_id == "gX") & (gc.replicate == "H"), ["covered_bp", "entered"]
        ] = [0, False]
        out = every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
        x = out.set_index("gene_id").loc["gX"]
        assert x["n_cages_control"] == 3
        assert x["note_control"] == "below_cage_floor"
        for kind in ("exact", "chi2", "f"):
            assert math.isnan(x[f"p_value_{kind}_vs_genome_control"])
            # Test B needs both groups at the floor
            assert math.isnan(x[f"p_value_{kind}_between"])
            assert math.isnan(x[f"q_value_{kind}_between"])
        assert x["note_between"] == "below_cage_floor"
        # treatment still has its four cages
        assert x["note_treatment"] == ""
        # a floor of 3 lets it through again
        out3 = every_gene(gc, tot, GROUPS, min_cages=3, fdr_by_mag=False, alpha=0.05)
        x3 = out3.set_index("gene_id").loc["gX"]
        # Treatment holds 4 of the 7 cages' bases, control 3 (share 3 / 7).
        # The gene's best case is all four events in CONTROL, the smaller
        # share: (3 / 7) ** 4 = 0.034.  That can reach 0.05, so the gene is in
        # the family (blank note), although its own four events sit in
        # treatment and read a larger p: (4 / 7) ** 4 + (3 / 7) ** 4 = 0.140.
        assert x3["df_resid_between"] == 5
        assert x3["p_value_best_between"] == pytest.approx((3 / 7) ** 4)
        assert x3["p_value_exact_between"] == pytest.approx((4 / 7) ** 4 + (3 / 7) ** 4)
        assert x3["p_value_best_between"] < 0.05 < x3["p_value_exact_between"]
        assert x3["note_between"] == ""
        # a family of one: q is p, in each of the three columns
        for kind in ("exact", "chi2", "f"):
            assert x3[f"q_value_{kind}_between"] == pytest.approx(
                x3[f"p_value_{kind}_between"]
            )

    def test_fdr_by_mag_corrects_each_genome_separately(self):
        gc1, tot1 = _plant_fixture()
        gc2, tot2 = _plant_fixture(hot_events=(1, 1, 0, 0))  # a weaker hot gene
        gc2["mag_id"] = tot2["mag_id"] = "N"
        gc2["gene_id"] = gc2["gene_id"] + "2"
        gc = pd.concat([gc1, gc2], ignore_index=True)
        tot = pd.concat([tot1, tot2], ignore_index=True)
        pooled = every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
        by_mag = every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=True, alpha=0.05)
        p_col, q_col = (
            "p_value_exact_vs_genome_treatment",
            "q_value_exact_vs_genome_treatment",
        )
        # Test A, treatment: one family over both genomes, or one per genome
        p = pooled[p_col]
        assert pooled.loc[p.notna(), q_col].to_numpy() == pytest.approx(
            multipletests(p[p.notna()], method="fdr_bh")[1]
        )
        for mag in ("M", "N"):
            sub = by_mag[by_mag.mag_id == mag]
            ps = sub[p_col]
            assert sub.loc[ps.notna(), q_col].to_numpy() == pytest.approx(
                multipletests(ps[ps.notna()], method="fdr_bh")[1]
            )
        assert not np.allclose(pooled[q_col].fillna(-1), by_mag[q_col].fillna(-1))
        # (Test B's per-genome families: TestBetweenGroupFamily below)

    def test_min_covered_fraction_is_over_entered_cages(self):
        gc, tot = _plant_fixture()
        gc.loc[
            (gc.gene_id == "gX") & (gc.replicate == "A"),
            ["covered_bp", "covered_fraction"],
        ] = [40, 0.4]
        gc.loc[
            (gc.gene_id == "gX") & (gc.replicate == "H"),
            ["covered_bp", "entered", "covered_fraction"],
        ] = [0, False, 0.0]
        out = every_gene(gc, tot, GROUPS, min_cages=3, fdr_by_mag=False, alpha=0.05)
        assert out.set_index("gene_id").loc[
            "gX", "min_covered_fraction"
        ] == pytest.approx(0.4)

    def test_unknown_group_name_raises(self):
        gc, tot = _plant_fixture()
        with pytest.raises(ValueError, match="fat"):
            every_gene(
                gc, tot, ("fat", "control"), min_cages=4, fdr_by_mag=False, alpha=0.05
            )

    def test_no_genes_gives_an_empty_frame_with_the_columns(self):
        gc, tot = _plant_fixture()
        out = every_gene(
            gc.iloc[0:0], tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        )
        assert out.empty and list(out.columns) == result_columns(GROUPS)

    # ---- the strict count: how many of a group's counted events are worded
    # exactly "de_novo".  A reported number; no statistic reads it.
    def test_strict_count_is_summed_per_group_and_never_tested(self):
        gc, tot = _plant_fixture()
        # gX holds one event in each of the four treatment cages.  Say only
        # the ones of cages A and C are clean de novo; B and D carry the
        # weaker word.  Every other row has no strict event.
        mixed = gc.copy()
        mixed["n_de_novo_strict"] = 0
        clean = (
            (mixed.gene_id == "gX")
            & (mixed.group == "treatment")
            & mixed.replicate.isin(["A", "C"])
        )
        mixed.loc[clean, "n_de_novo_strict"] = 1
        out = every_gene(mixed, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
        x = out.set_index("gene_id").loc["gX"]
        assert (x["n_de_novo_treatment"], x["n_de_novo_strict_treatment"]) == (4, 2)
        assert (x["n_de_novo_control"], x["n_de_novo_strict_control"]) == (0, 0)
        # gZ's single control event carries the weaker word here
        z = out.set_index("gene_id").loc["gZ"]
        assert (z["n_de_novo_control"], z["n_de_novo_strict_control"]) == (1, 0)
        # Reported only: with all events clean (the fixture as built) the
        # strict counts differ, and every other column is the same to the bit.
        all_clean = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        )
        strict_cols = ["n_de_novo_strict_treatment", "n_de_novo_strict_control"]
        assert all_clean.set_index("gene_id").loc["gX", strict_cols].tolist() == [4, 0]
        pd.testing.assert_frame_equal(
            out.drop(columns=strict_cols), all_clean.drop(columns=strict_cols)
        )

    def test_strict_count_reads_the_entered_cages_only(self):
        # the same cages as the counted events: cage D did not enter for gX,
        # so neither of its numbers is added
        gc, tot = _plant_fixture()
        gc.loc[(gc.gene_id == "gX") & (gc.replicate == "D"), "entered"] = False
        out = every_gene(gc, tot, GROUPS, min_cages=3, fdr_by_mag=False, alpha=0.05)
        x = out.set_index("gene_id").loc["gX"]
        assert (
            x["n_cages_treatment"],
            x["n_de_novo_treatment"],
            x["n_de_novo_strict_treatment"],
        ) == (3, 3, 3)

    def test_strict_count_is_reported_below_the_cage_floor(self):
        # four cages against a floor of eight: no test runs, the counts stay
        gc, tot = _plant_fixture()
        out = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        x = out.set_index("gene_id").loc["gX"]
        assert x["note_treatment"] == "below_cage_floor"
        assert (x["n_de_novo_treatment"], x["n_de_novo_strict_treatment"]) == (4, 4)


# ---------------------------------------------------------------------------
# Clumps: several of a gene's events in one cage.  Two counts per group show
# them, and one flag word per test says whether the discount reacted.
# ---------------------------------------------------------------------------


def _one_gene_fixture(treatment, control, total_per_cage=None):
    """One 100-base gene ``g`` in a 1,000-base genome; a cage per listed count.

    ``treatment`` and ``control`` are the gene's events per cage.  Each cage's
    genome-wide total is its events in the gene unless ``total_per_cage``
    gives one number for every cage (events elsewhere in the genome).
    """
    gene_rows, totals = [], []
    for group, counts in (("treatment", treatment), ("control", control)):
        for i, n in enumerate(counts):
            rep = f"{group[0]}{i:02d}"
            gene_rows.append(("g", group, rep, n, 100, 100))
            totals.append(
                (group, rep, n if total_per_cage is None else total_per_cage, 1000)
            )
    return _gene_cage(gene_rows), _cage_totals(totals)


def _one_row(treatment, control, min_cages, total_per_cage=None):
    gc, tot = _one_gene_fixture(treatment, control, total_per_cage)
    out = every_gene(gc, tot, GROUPS, min_cages=min_cages, fdr_by_mag=False, alpha=0.05)
    assert len(out) == 1
    return out.iloc[0]


class TestClumpColumns:
    def test_events_spread_over_cages_are_not_a_clump(self):
        row = _one_row([1, 1, 1, 0], [0, 0, 0, 0], min_cages=4)
        assert row["n_cages_hit_treatment"] == 3
        assert row["max_events_one_cage_treatment"] == 1
        assert row["clump_flag_treatment"] == "" and row["clump_flag_between"] == ""
        # a group nobody hit: no cage hit, no pile
        assert row["n_cages_hit_control"] == 0
        assert row["max_events_one_cage_control"] == 0
        assert row["clump_flag_control"] == ""

    def test_a_pair_the_discount_does_not_see(self):
        # cages hold 2, 0, 1, 0: two cages hit, the biggest pile is 2.
        # Between the groups each treatment cage is predicted 0.75: X2 =
        # (1.25^2 + 0.75^2 + 0.25^2 + 0.75^2) / 0.75 = 3.67 over 6 spare cages
        # = 0.61, floored at 1.  The discount did nothing, and the word says so.
        row = _one_row([2, 0, 1, 0], [0, 0, 0, 0], min_cages=4)
        assert row["n_cages_hit_treatment"] == 2
        assert row["max_events_one_cage_treatment"] == 2
        assert row["dispersion_between"] == 1.0
        assert row["clump_flag_between"] == "clump_no_discount"
        # within treatment only cages A and C have an expectation (2 and 1
        # events where 0.2 and 0.1 were due): they agree, dispersion 1
        assert row["dispersion_treatment"] == 1.0
        assert row["clump_flag_treatment"] == "clump_no_discount"
        assert row["clump_flag_control"] == ""

    def test_a_pile_the_discount_reacts_to(self):
        # ten events in one cage of fifteen, none in the other group's fifteen:
        # each treatment cage is predicted 0.667, X2 = 140 over 28 spare
        # cages = 5.  The lookups back off; the word tells the reader.
        row = _one_row([10] + [0] * 14, [0] * 15, min_cages=8)
        assert row["n_cages_hit_treatment"] == 1
        assert row["max_events_one_cage_treatment"] == 10
        assert row["dispersion_between"] == pytest.approx(5.0)
        assert row["clump_flag_between"] == "clump_discounted"
        assert row["p_value_exact_between"] < 0.01 < row["p_value_f_between"]
        # Within treatment only the loud cage has an expectation (the other
        # cages hold no event anywhere), so there is no spare cage and no
        # disagreement to measure: a clump, not discounted.
        assert row["dispersion_treatment"] == 1.0
        assert row["clump_flag_treatment"] == "clump_no_discount"

    @pytest.mark.parametrize("n_cages", range(2, 41))
    def test_a_lone_pair_is_never_called_discounted_by_rounding(self, n_cages):
        # Two events in one cage, nothing anywhere else, groups of the same
        # size, every cage reading the same bases.  On paper the cage
        # disagreement is exactly 1 for every group size: each of the n
        # treatment cages is predicted 2 / n, so X2 = (2 - 2/n)^2 / (2/n) +
        # (n - 1) * (2/n) = 2 (n - 1), over 2n - 2 spare cages = 1.  In
        # floating point that sum comes out as 1.0000000000000002 for some n
        # (5 and 15 among them).  That is rounding, not a discount, so the
        # word must be the same for every n.
        row = _one_row([2] + [0] * (n_cages - 1), [0] * n_cages, min_cages=2)
        assert row["dispersion_between"] == pytest.approx(1.0, abs=1e-12)
        assert row["clump_flag_between"] == "clump_no_discount"

    def test_a_fractional_count_below_the_cage_floor_is_refused(self):
        # below the cage floor no test runs, so the per-test check never sees
        # the counts; half an event must still stop the table, not be cut
        # down to a whole number in n_de_novo
        gc, tot = _one_gene_fixture([0.5, 1, 0, 0], [0, 0, 0, 0])
        with pytest.raises(ValueError, match="whole number"):
            every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)

    def test_test_a_has_its_own_discount(self):
        # every cage holds 10 events genome-wide, so the gene is owed 1 per
        # cage; treatment shows 5, 0, 0, 0.  Rate ratio 1.25, each cage
        # predicted 1.25: X2 = (3.75^2 + 3 * 1.25^2) / 1.25 = 15 over 3 spare
        # cages = 5.
        row = _one_row([5, 0, 0, 0], [1, 1, 1, 1], min_cages=4, total_per_cage=10)
        assert row["dispersion_treatment"] == pytest.approx(5.0)
        assert row["clump_flag_treatment"] == "clump_discounted"
        # control: one event in every cage, nothing piled up
        assert row["max_events_one_cage_control"] == 1
        assert row["clump_flag_control"] == ""

    def test_a_clump_in_the_second_group_flags_the_between_column(self):
        row = _one_row([0, 0, 0, 0], [0, 3, 0, 0], min_cages=4)
        assert row["clump_flag_treatment"] == ""
        assert row["max_events_one_cage_control"] == 3
        # 3 events in one cage of four against none: X2 = 9 over 6 = 1.5
        assert row["dispersion_between"] == pytest.approx(1.5)
        assert row["clump_flag_between"] == "clump_discounted"

    def test_counts_and_flag_are_filled_below_the_cage_floor(self):
        # four cages against a floor of eight: nothing is tested, so no
        # discount was computed; the counts and the plain word still show
        row = _one_row([2, 0, 1, 0], [0, 0, 0, 0], min_cages=8)
        assert row["note_treatment"] == "below_cage_floor"
        assert row["note_between"] == "below_cage_floor"
        assert row["n_cages_hit_treatment"] == 2
        assert row["max_events_one_cage_treatment"] == 2
        assert row["clump_flag_treatment"] == "clump_no_discount"
        assert row["clump_flag_between"] == "clump_no_discount"

    def test_only_entered_cages_are_counted(self):
        # the cage holding the pair did not enter (too little of the gene was
        # readable there): its events are not counted, so there is no clump
        gc, tot = _one_gene_fixture([2, 1, 1, 0, 0], [0, 0, 0, 0, 0])
        gc.loc[gc.replicate == "t00", "entered"] = False
        row = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        ).iloc[0]
        assert row["n_cages_treatment"] == 4
        assert row["n_cages_hit_treatment"] == 2
        assert row["max_events_one_cage_treatment"] == 1
        assert row["clump_flag_treatment"] == "" and row["clump_flag_between"] == ""

    def test_a_group_with_no_entered_cage_reads_zero(self):
        gc, tot = _one_gene_fixture([1, 1, 1, 1], [0, 0, 0, 0])
        gc.loc[gc.group == "control", "entered"] = False
        row = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        ).iloc[0]
        assert row["n_cages_control"] == 0
        assert row["n_cages_hit_control"] == 0
        assert row["max_events_one_cage_control"] == 0
        assert row["clump_flag_control"] == ""

    def test_the_flag_changes_no_number(self):
        # the same totals with and without a pile: every exact p-value and
        # every family is the same; only the counts, the flag and the
        # cage-aware lookups differ
        piled = _one_row([4, 0, 0, 0, 0, 0, 0, 0], [0] * 8, min_cages=8)
        spread = _one_row([1, 1, 1, 1, 0, 0, 0, 0], [0] * 8, min_cages=8)
        for col in (
            "p_value_exact_between",
            "p_value_best_between",
            "lrt_between",
            "n_de_novo_treatment",
        ):
            assert piled[col] == pytest.approx(spread[col]), col
        assert (piled["clump_flag_between"], spread["clump_flag_between"]) == (
            "clump_discounted",
            "",
        )


# ---------------------------------------------------------------------------
# The piles themselves: which cage holds how many of the gene's events.  The
# two counts above are summaries of this list; the list lets a reader see the
# whole spread, and the cage names show when the same cage leads gene after
# gene (a cage that runs hot across the genome).
# ---------------------------------------------------------------------------


class TestEventsPerCage:
    def test_cages_are_listed_largest_pile_first_and_empty_cages_left_out(self):
        # the fixture names treatment cages t00, t01, ...: they hold 2, 0, 1,
        # 0, 3 events -> three cages listed, the cage with 3 first
        row = _one_row([2, 0, 1, 0, 3], [0, 0, 0, 0, 0], min_cages=4)
        assert row["events_per_cage_treatment"] == "t04:3, t00:2, t02:1"
        # a group nobody hit lists nothing
        assert row["events_per_cage_control"] == ""

    def test_equal_piles_are_listed_by_cage_name(self):
        # 1, 1, 2, 1: the pair first, then the three singles in name order,
        # so the same counts always give the same text
        row = _one_row([1, 1, 2, 1], [0, 0, 0, 0], min_cages=4)
        assert row["events_per_cage_treatment"] == "t02:2, t00:1, t01:1, t03:1"

    def test_each_group_lists_its_own_cages(self):
        row = _one_row([1, 0, 0, 0], [0, 2, 0, 1], min_cages=4)
        assert row["events_per_cage_treatment"] == "t00:1"
        assert row["events_per_cage_control"] == "c01:2, c03:1"

    def test_the_list_agrees_with_the_three_counts(self):
        # the list is the long form of n_de_novo, n_cages_hit and
        # max_events_one_cage: its counts add up to the first, its length is
        # the second, its first entry is the third
        row = _one_row([2, 0, 5, 1, 0, 1], [0] * 6, min_cages=4)
        piles = [
            int(item.split(":")[1])
            for item in row["events_per_cage_treatment"].split(", ")
        ]
        assert sum(piles) == row["n_de_novo_treatment"] == 9
        assert len(piles) == row["n_cages_hit_treatment"] == 4
        assert piles[0] == row["max_events_one_cage_treatment"] == 5

    def test_only_entered_cages_are_listed(self):
        # the cage holding the pair did not enter (too little of the gene was
        # readable there): its events are not counted, so it is not listed
        gc, tot = _one_gene_fixture([2, 1, 1, 0, 0], [0, 0, 0, 0, 0])
        gc.loc[gc.replicate == "t00", "entered"] = False
        row = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        ).iloc[0]
        assert row["events_per_cage_treatment"] == "t01:1, t02:1"

    def test_the_list_is_filled_below_the_cage_floor(self):
        # four cages against a floor of eight: nothing is tested, the piles
        # still show (like the counts beside them)
        row = _one_row([2, 0, 1, 0], [0, 0, 0, 0], min_cages=8)
        assert row["note_treatment"] == "below_cage_floor"
        assert row["events_per_cage_treatment"] == "t00:2, t02:1"

    def test_a_group_with_no_entered_cage_lists_nothing(self):
        gc, tot = _one_gene_fixture([1, 1, 1, 1], [0, 0, 0, 0])
        gc.loc[gc.group == "control", "entered"] = False
        row = every_gene(
            gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05
        ).iloc[0]
        assert row["events_per_cage_control"] == ""

    def test_the_list_changes_no_number(self):
        # the same events in other cages: the text differs, every statistic
        # that does not look at cages is the same (reported only)
        one = _one_row([1, 1, 1, 1, 0, 0, 0, 0], [0] * 8, min_cages=8)
        other = _one_row([0, 0, 0, 0, 1, 1, 1, 1], [0] * 8, min_cages=8)
        assert one["events_per_cage_treatment"] == "t00:1, t01:1, t02:1, t03:1"
        assert other["events_per_cage_treatment"] == "t04:1, t05:1, t06:1, t07:1"
        for col in (
            "p_value_exact_between",
            "p_value_best_between",
            "p_value_exact_vs_genome_treatment",
            "p_value_f_between",
            "n_de_novo_treatment",
        ):
            assert one[col] == pytest.approx(other[col]), col


# ---------------------------------------------------------------------------
# Test B's correction family inside the tests table
# ---------------------------------------------------------------------------

BIG_CAGES = [("treatment", c) for c in "ABCDEFGH"] + [
    ("control", c) for c in "IJKLMNOP"
]
BETWEEN_Q_COLUMNS = [f"q_value_{kind}_between" for kind in ("exact", "chi2", "f")]
BETWEEN_P_COLUMNS = [f"p_value_{kind}_between" for kind in ("exact", "chi2", "f")]


def _reachable_fixture(mag="M", with_big_genes=True, n_single=40):
    """8 treatment and 8 control cages; every gene is 100 bases, read in full.

    ``gBIGA``: 12 events, all in treatment (2, 2, 2, 2, 1, 1, 1, 1 over the
    cages).  ``gBIGB``: 10 events, all in control (2, 2, 1, 1, 1, 1, 1, 1).
    ``s00`` ... : genes with ONE event each, in treatment cage A (even
    numbers) or control cage I (odd numbers).

    Both groups hold half the bases of every gene, so a gene's best possible
    exact p is 2 * 0.5 ** n: 1 for one event, 0.00195 for ten, 0.00049 for
    twelve.  Tarone at 0.05: two genes could beat 0.05 (2 > 1), the same two
    could beat 0.025 (2 <= 2), so K = 2 and the family is the two big genes.
    """
    big_a = dict(zip("ABCDEFGH", (2, 2, 2, 2, 1, 1, 1, 1)))
    big_b = dict(zip("IJKLMNOP", (2, 2, 1, 1, 1, 1, 1, 1)))
    singles = [f"s{i:02d}" for i in range(n_single)]
    gene_rows, totals = [], []
    for group, rep in BIG_CAGES:
        in_cage = 0
        if with_big_genes:
            a = big_a.get(rep, 0)
            b = big_b.get(rep, 0)
            gene_rows += [
                ("gBIGA", group, rep, a, 100, 100),
                ("gBIGB", group, rep, b, 100, 100),
            ]
            in_cage += a + b
        for i, gene in enumerate(singles):
            n = int((i % 2 == 0 and rep == "A") or (i % 2 == 1 and rep == "I"))
            gene_rows.append((gene, group, rep, n, 100, 100))
            in_cage += n
        n_genes = n_single + (2 if with_big_genes else 0)
        totals.append((group, rep, in_cage, 100 * n_genes))
    return _gene_cage(gene_rows, mag=mag), _cage_totals(totals, mag=mag)


class TestBetweenGroupFamily:
    def test_the_family_is_the_reachable_genes_only(self):
        gc, tot = _reachable_fixture()
        out = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        out = out.set_index("gene_id")
        big, single = out.loc[["gBIGA", "gBIGB"]], out.drop(["gBIGA", "gBIGB"])
        assert len(single) == 40
        # every gene's best case, from its total events and the bases alone
        assert big.loc["gBIGA", "p_value_best_between"] == pytest.approx(2 * 0.5**12)
        assert big.loc["gBIGB", "p_value_best_between"] == pytest.approx(2 * 0.5**10)
        assert single["p_value_best_between"].to_numpy() == pytest.approx(1.0)
        # Tarone on that column gives the family the table used
        mask, k = tarone_family(out["p_value_best_between"].to_numpy(), 0.05)
        assert k == 2 and out.index[mask].tolist() == ["gBIGA", "gBIGB"]
        # the 40 single-event genes: tested, reported, not corrected
        assert single[BETWEEN_P_COLUMNS].notna().all().all()
        assert (single["note_between"] == "out_of_reach").all()
        assert single[BETWEEN_Q_COLUMNS].isna().all().all()
        # the two big genes: a blank note, and BH over a family of two in
        # each of the three columns, so the three are compared on the same genes
        assert (big["note_between"] == "").all()
        for p_col, q_col in zip(BETWEEN_P_COLUMNS, BETWEEN_Q_COLUMNS):
            assert big[q_col].to_numpy() == pytest.approx(
                multipletests(big[p_col].to_numpy(), method="fdr_bh")[1]
            ), q_col
        # here both sit at their best case (all events in one group)
        assert big["p_value_exact_between"].to_numpy() == pytest.approx(
            big["p_value_best_between"].to_numpy()
        )
        # with all 42 tested genes in the correction neither would have passed
        # as easily: the bar for the top gene would be 0.05 / 42
        all_q = multipletests(out["p_value_exact_between"].to_numpy(), method="fdr_bh")[
            1
        ]
        assert all_q.min() > big["q_value_exact_between"].min()

    def test_a_family_with_no_gene(self):
        # only single-event genes: nobody can reach 0.05, nothing is corrected
        gc, tot = _reachable_fixture(with_big_genes=False)
        out = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        assert out[BETWEEN_P_COLUMNS].notna().all().all()
        assert (out["note_between"] == "out_of_reach").all()
        assert out[BETWEEN_Q_COLUMNS].isna().all().all()

    def test_the_family_is_found_per_genome_when_fdr_by_mag(self):
        gc1, tot1 = _reachable_fixture(mag="M")
        gc2, tot2 = _reachable_fixture(mag="N", with_big_genes=False, n_single=10)
        gc = pd.concat([gc1, gc2], ignore_index=True)
        tot = pd.concat([tot1, tot2], ignore_index=True)
        by_mag = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=True, alpha=0.05)
        alone = every_gene(gc1, tot1, GROUPS, min_cages=8, fdr_by_mag=True, alpha=0.05)
        # genome M reads exactly as when it is run alone
        pd.testing.assert_frame_equal(
            by_mag[by_mag.mag_id == "M"].reset_index(drop=True), alone
        )
        # genome N has no reachable gene: its own family is empty
        n = by_mag[by_mag.mag_id == "N"]
        assert (n["note_between"] == "out_of_reach").all()
        assert n[BETWEEN_Q_COLUMNS].isna().all().all()

    def test_one_family_over_the_comparison_counts_every_genome(self):
        # two genomes with two reachable genes each: pooled, four genes could
        # beat 0.05 / 4 (best cases 0.00049 and 0.00195), so K = 4 and BH runs
        # over four genes; per genome it runs over two
        gc1, tot1 = _reachable_fixture(mag="M")
        gc2, tot2 = _reachable_fixture(mag="N")
        gc = pd.concat([gc1, gc2], ignore_index=True)
        tot = pd.concat([tot1, tot2], ignore_index=True)
        pooled = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        fam = pooled[pooled["q_value_exact_between"].notna()]
        assert sorted(fam.gene_id) == ["gBIGA", "gBIGA", "gBIGB", "gBIGB"]
        assert fam["q_value_exact_between"].to_numpy() == pytest.approx(
            multipletests(fam["p_value_exact_between"].to_numpy(), method="fdr_bh")[1]
        )

    def test_alpha_moves_only_the_between_group_family(self):
        gc, tot = _reachable_fixture()
        loose = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.05)
        # At 0.002 both big genes could beat the first bar (best cases 0.00049
        # and 0.00195), so the count moves to 2 and the bar to 0.001, which
        # only gBIGA can beat: K = 2 and a family of one.
        strict = every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=0.002)
        moved = BETWEEN_Q_COLUMNS + ["note_between"]
        pd.testing.assert_frame_equal(
            loose.drop(columns=moved), strict.drop(columns=moved)
        )
        s = strict.set_index("gene_id")
        assert s.index[s["q_value_exact_between"].notna()].tolist() == ["gBIGA"]
        assert s.loc["gBIGA", "q_value_exact_between"] == pytest.approx(
            s.loc["gBIGA", "p_value_exact_between"]
        )
        assert s.loc["gBIGB", "note_between"] == "out_of_reach"

    def test_untested_genes_have_no_best_case(self):
        # below the cage floor, or no event in either group: no p, no best case
        gc, tot = _reachable_fixture()
        out = every_gene(gc, tot, GROUPS, min_cages=9, fdr_by_mag=False, alpha=0.05)
        assert (out["note_between"] == "below_cage_floor").all()
        assert out["p_value_best_between"].isna().all()
        gc, tot = _plant_fixture()
        y = (
            every_gene(gc, tot, GROUPS, min_cages=4, fdr_by_mag=False, alpha=0.05)
            .set_index("gene_id")
            .loc["gY"]
        )
        assert y["note_between"] == "no_events"
        assert math.isnan(y["p_value_best_between"])

    def test_alpha_is_required_and_checked(self):
        gc, tot = _reachable_fixture()
        with pytest.raises(TypeError):
            every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False)
        with pytest.raises(ValueError, match="alpha"):
            every_gene(gc, tot, GROUPS, min_cages=8, fdr_by_mag=False, alpha=5)


class TestResultColumns:
    def test_the_full_list_in_order(self):
        # per group: the counts (with the two clump counts and the flag word),
        # the working numbers, then the three p-values each followed by its q
        # (exact first: it is the result), then the note
        def block(g):
            return [
                f"n_cages_{g}",
                f"n_de_novo_{g}",
                f"n_de_novo_strict_{g}",
                f"n_cages_hit_{g}",
                f"max_events_one_cage_{g}",
                f"events_per_cage_{g}",
                f"clump_flag_{g}",
                f"expected_{g}",
                f"rate_ratio_vs_genome_{g}",
                f"dispersion_{g}",
                f"df_resid_vs_genome_{g}",
                f"lrt_vs_genome_{g}",
                f"p_value_exact_vs_genome_{g}",
                f"q_value_exact_vs_genome_{g}",
                f"p_value_chi2_vs_genome_{g}",
                f"q_value_chi2_vs_genome_{g}",
                f"p_value_f_vs_genome_{g}",
                f"q_value_f_vs_genome_{g}",
                f"note_{g}",
            ]

        cols = result_columns(("a", "b"))
        assert cols == (
            ["mag_id", "gene_id", "gene_length", "min_covered_fraction"]
            + block("a")
            + block("b")
            + [
                "rate_a",
                "rate_b",
                "rate_ratio_a_vs_b",
                "dispersion_between",
                "df_resid_between",
                "lrt_between",
                "clump_flag_between",
                "p_value_best_between",
                "p_value_exact_between",
                "q_value_exact_between",
                "p_value_chi2_between",
                "q_value_chi2_between",
                "p_value_f_between",
                "q_value_f_between",
                "note_between",
            ]
        )
        assert len(cols) == 57 and len(set(cols)) == 57

    def test_no_raw_column_and_no_unnamed_p_value(self):
        cols = result_columns(("a", "b"))
        assert not any("raw" in c for c in cols)
        # every p and q column says which test it is
        for bare in (
            "p_value_vs_genome_a",
            "q_value_vs_genome_a",
            "p_value_between",
            "q_value_between",
        ):
            assert bare not in cols
        for c in cols:
            if c.startswith(("p_value_", "q_value_")):
                assert c.split("_")[2] in ("exact", "chi2", "f", "best"), c
