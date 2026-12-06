"""Measurement-planning anchors: the closed-form relative scatter of
the jitter estimate is held against a seeded Monte Carlo with
exponentially distributed periodogram bins (the actual one-shot
periodogram statistics) averaged n_avg times; and `averages_for_jitter`
is an exact two-sided inversion -- n meets the target, n-1 fails it."""
import numpy as np
import pytest

from fracpll import averages_for_jitter, jitter_relative_sigma

# np.trapezoid is NumPy >= 2.0; np.trapz is the same rule before that.
_trapezoid = getattr(np, "trapezoid", None) or np.trapz


def _grid():
    f = np.geomspace(1e3, 1e7, 400)
    s = 1e-9 / f ** 2 + 1e-14          # 1/f^2 plus a floor
    return f, s


def test_closed_form_vs_seeded_monte_carlo():
    f, s = _grid()
    n_avg = 16
    pred = jitter_relative_sigma(f, s, n_avg)
    rng = np.random.default_rng(20260918)
    trials = 4000
    # each bin: mean of n_avg exponential draws with mean S_i
    draws = rng.exponential(1.0, size=(trials, n_avg, f.size))
    s_hat = s[None, :] * draws.mean(axis=1)
    # trapezoid-integrate each trial, propagate to J = sqrt(var)
    var = _trapezoid(s_hat, f, axis=1)
    j = np.sqrt(var)
    emp = j.std(ddof=1) / j.mean()
    # exponential bins have unit relative variance -> matches the
    # e_i/sqrt(n) model; MC error ~ 1/sqrt(2*trials) ~ 1.1 %
    assert abs(emp / pred - 1.0) < 0.06


def test_inversion_is_two_sided():
    f, s = _grid()
    tgt = 0.01
    n, achieved = averages_for_jitter(tgt, f, s)
    assert achieved <= tgt
    if n > 1:
        assert jitter_relative_sigma(f, s, n - 1) > tgt
    # 1/sqrt(n) law: quadrupling n halves the error bar
    assert np.isclose(jitter_relative_sigma(f, s, 4),
                      0.5 * jitter_relative_sigma(f, s, 1))


def test_refusals():
    f, s = _grid()
    with pytest.raises(ValueError, match=">= 1"):
        jitter_relative_sigma(f, s, 0)
    with pytest.raises(ValueError, match="increasing"):
        jitter_relative_sigma(f[::-1], s, 4)
    with pytest.raises(ValueError, match=">= 0"):
        jitter_relative_sigma(f, -s, 4)
    with pytest.raises(ValueError, match="zero"):
        jitter_relative_sigma(f, np.zeros_like(f), 4)
    with pytest.raises(ValueError, match="positive"):
        averages_for_jitter(-0.1, f, s)


def test_metadata():
    import fracpll
    assert fracpll.__version__ == "0.10.0"
    assert len(fracpll.__all__) == len(set(fracpll.__all__))
    for name in fracpll.__all__:
        assert hasattr(fracpll, name)


def test_inversion_is_minimal_when_the_target_is_met_exactly():
    """0.5.0 fix.  `averages_for_jitter` rounded (sigma_1/target)^2 up
    with ceil.  When the target is exactly the error bar of some n
    (here n = 8), rounding made the ratio slightly above 8 and it
    returned 9 averages, although 8 already meet the target: target
    0.01888422011962381 gave n = 9 (0.017804...) before, n = 8 now.
    Independent check: the answer is the smallest n whose
    jitter_relative_sigma meets the target, found by direct search."""
    f, s = _grid()
    for n_true in range(1, 60):
        tgt = jitter_relative_sigma(f, s, n_true)
        n, achieved = averages_for_jitter(tgt, f, s)
        brute = next(k for k in range(1, 200)
                     if jitter_relative_sigma(f, s, k) <= tgt)
        assert n == brute == n_true
        assert achieved <= tgt
    tgt8 = jitter_relative_sigma(f, s, 8)
    assert averages_for_jitter(tgt8, f, s)[0] == 8
