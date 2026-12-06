"""Choose the loop bandwidth for the least jitter (new in 0.10.0).

A wider loop suppresses more of the oscillator's own noise; a narrower
one passes less of the reference, phase-detector, charge-pump and
delta-sigma noise, and the loop-filter resistors add noise of their own
that depends on the filter, and so on the bandwidth. `optimize_bandwidth`
designs the filter (`design_loop_filter`, at your phase margin and,
for third- and fourth-order filters, your pole and capacitor ratios) for
each trial bandwidth, assembles the output phase noise
(`synthesizer_psd`, with the resistor noise of `loop_filter_noise`),
integrates it (`rms_jitter`, log-log rule) and returns the bandwidth
with the least RMS jitter.

Search: a scan on a logarithmic grid of bandwidths, then golden-section
refinement between the neighbors of the best grid point. A jitter curve
with several minima narrower than the grid spacing could hide the true
minimum; the returned `scan` shows the whole curve so this can be seen.
The tests compare the result with a dense brute-force scan.
"""
from __future__ import annotations

import math

import numpy as np

from .design import design_loop_filter
from .filters import (fourth_order_impedance, loop_filter_impedance,
                      loop_filter_noise, third_order_impedance)
from .loop import open_loop
from .noise import filter_phase_noise, rms_jitter, synthesizer_psd

__all__ = ["optimize_bandwidth"]


def _filter_z(d):
    c1, br = d["c_shunt"], d["branches"]
    if "r4" in d:
        r2, c2 = br[0]
        return lambda w: fourth_order_impedance(w, c1, r2, c2, d["r3"],
                                                d["c3"], d["r4"], d["c4"])
    if "r3" in d:
        r2, c2 = br[0]
        return lambda w: third_order_impedance(w, c1, r2, c2, d["r3"],
                                               d["c3"])
    return lambda w: loop_filter_impedance(w, c1, br)


def _evaluate(fc, f, args, kw, noise, f0, temperature_k, resistor_noise):
    icp, kv, nd, f_ref, pm = args
    d = design_loop_filter(fc, pm, icp, kv, nd, f_ref, **kw)
    zf = _filter_z(d)
    lg = open_loop(2.0 * np.pi * f, icp, kv, nd, zf)
    s_filter = None
    if resistor_noise:
        nz = loop_filter_noise(f, d["c_shunt"], d["branches"],
                               r3=d.get("r3"), c3=d.get("c3"),
                               r4=d.get("r4"), c4=d.get("c4"),
                               temperature_k=temperature_k)
        s_filter = filter_phase_noise(f, nz["s_v"], kv)
    parts = synthesizer_psd(f, lg, nd, s_filter=s_filter, **noise)
    return rms_jitter(f, parts["s_out"], f0, method="loglog"), d, parts


def optimize_bandwidth(f_hz, f0_hz: float, icp: float,
                       kvco_hz_per_v: float, n_div: float,
                       f_ref_hz: float, phase_margin_deg: float, *,
                       s_vco=None, s_inband=None, s_dsm=None,
                       fc_range_hz=None, resistor_noise: bool = True,
                       temperature_k: float = 300.0, n_scan: int = 41,
                       t3_over_t1=None, c3_over_c1=None, t4_over_t3=None,
                       c4_over_c1=None, rtol: float = 1e-4) -> dict:
    """The loop bandwidth with the least RMS jitter (see the module
    docstring).

    f_hz : the offset grid of the jitter integral (Hz), increasing, > 0;
        its ends are the integration limits.
    f0_hz : the output frequency (Hz), for the jitter in seconds.
    icp, kvco_hz_per_v, n_div, f_ref_hz, phase_margin_deg : as for
        `design_loop_filter`, and the pole and capacitor ratios for a
        third- or fourth-order filter.
    s_vco, s_inband, s_dsm : the noise on f_hz, as for `synthesizer_psd`
        (one-sided rad^2/Hz arrays; a `NoiseSpec` is evaluated with its
        `psd`).
    fc_range_hz : (low, high) bandwidths to search; default from
        f_hz[0] to just below f_ref/10 (the averaged model's limit).
    resistor_noise : include the loop-filter resistors' thermal noise at
        temperature_k (default True).
    n_scan : points of the logarithmic scan (>= 5); rtol : relative
        accuracy of the refined bandwidth.

    Returns a dict: f_c_hz, jitter_s (RMS, over f_hz), at_limit (True
        when the best bandwidth is at an end of fc_range_hz, so the true
        minimum may lie beyond it), design (the
    filter, from `design_loop_filter`), parts (the PSDs of
    `synthesizer_psd` at the optimum), and scan (a list of
    (f_c_hz, jitter_s) of the grid, for a look at the whole curve).
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    if f.size < 2 or not np.all(np.isfinite(f)) or np.any(f <= 0) \
            or np.any(np.diff(f) <= 0):
        raise ValueError("f_hz must be a finite, positive, increasing grid")
    noise = {}
    for name, v in (("s_vco", s_vco), ("s_inband", s_inband),
                    ("s_dsm", s_dsm)):
        if v is None:
            continue
        noise[name] = v.psd(f) if hasattr(v, "psd") else \
            np.asarray(v, dtype=float)
    if not noise and not resistor_noise:
        raise ValueError("give at least one noise source")
    if int(n_scan) != n_scan or n_scan < 5:
        raise ValueError("n_scan must be a whole number >= 5")
    if not (math.isfinite(rtol) and 0 < rtol < 0.1):
        raise ValueError("rtol must lie between 0 and 0.1")
    f_ref = float(f_ref_hz)
    lo, hi = (f[0], 0.1 * f_ref * (1 - 1e-6)) if fc_range_hz is None \
        else (float(fc_range_hz[0]), float(fc_range_hz[1]))
    if not (0 < lo < hi < 0.1 * f_ref):
        raise ValueError("fc_range_hz must satisfy 0 < low < high < "
                         "f_ref/10")
    kw = {k: v for k, v in (("t3_over_t1", t3_over_t1),
                            ("c3_over_c1", c3_over_c1),
                            ("t4_over_t3", t4_over_t3),
                            ("c4_over_c1", c4_over_c1)) if v is not None}
    args = (icp, kvco_hz_per_v, n_div, f_ref, phase_margin_deg)

    def jit(lfc):
        return _evaluate(10.0 ** lfc, f, args, kw, noise, f0_hz,
                         temperature_k, resistor_noise)[0]

    grid = np.linspace(math.log10(lo), math.log10(hi), int(n_scan))
    vals = np.array([jit(g) for g in grid])
    i = int(np.argmin(vals))
    a = grid[max(i - 1, 0)]
    b = grid[min(i + 1, grid.size - 1)]
    g = (math.sqrt(5.0) - 1.0) / 2.0
    x1, x2 = b - g * (b - a), a + g * (b - a)
    f1, f2 = jit(x1), jit(x2)
    while (b - a) > rtol / math.log(10.0):
        if f1 < f2:
            b, x2, f2 = x2, x1, f1
            x1 = b - g * (b - a)
            f1 = jit(x1)
        else:
            a, x1, f1 = x1, x2, f2
            x2 = a + g * (b - a)
            f2 = jit(x2)
    best = 0.5 * (a + b)
    cands = [(jit(best), best), (vals[i], grid[i])]
    jbest, lbest = min(cands)
    j, d, parts = _evaluate(10.0 ** lbest, f, args, kw, noise, f0_hz,
                            temperature_k, resistor_noise)
    edge = 1e-3 / math.log(10.0)
    at_limit = bool(lbest - grid[0] < edge or grid[-1] - lbest < edge)
    return {"f_c_hz": float(10.0 ** lbest), "jitter_s": float(j),
            "at_limit": at_limit, "design": d, "parts": parts,
            "scan": [(float(10.0 ** x), float(v)) for x, v in
                     zip(grid, vals)]}
