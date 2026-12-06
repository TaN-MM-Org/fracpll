"""Passive charge-pump loop filters, as impedances.

The filter of a charge-pump PLL is a one-port: the pump injects its
current into it and the control voltage is the voltage across it, so
everything the loop needs to know is the impedance Z(jw).  This module
computes Z(jw) for the family that covers the standard second- and
third-order passive filters and the varactor-branch filter of the
GaN-on-SOI study this package is distilled from: a shunt capacitor in
parallel with any number of series R-C branches,

    Z(jw) = 1 / ( jw C_shunt + sum_k 1/(R_k + 1/(jw C_k)) ).

The classic second-order filter (integrating C1 shunted by R2+C2) is
the special case of one branch, and its textbook closed form

    Z(s) = (1 + s R2 C2) / ( s (C1+C2) (1 + s R2 C1C2/(C1+C2)) )

is held against the general expression in the tests -- two code paths,
one impedance.

Since 0.6.0, `third_order_impedance` adds the common third-order
filter: the second-order filter followed by an R3-C3 low-pass section
at the oscillator input (the topology of W. O. Keese, "An Analysis and
Performance Evaluation of a Passive Filter Design Technique for Charge
Pump Phase-Locked Loops", National Semiconductor Application Note
AN-1001 (1996)).  It is a two-port, so what the loop needs is its
TRANSIMPEDANCE, control voltage at C3 per pump current,

    Z(s) = (1 + s R2 C2) / ( s (A0 + A1 s + A2 s^2) ),
    A0 = C1 + C2 + C3,
    A1 = R2 C2 (C1 + C3) + R3 C3 (C1 + C2),
    A2 = C1 C2 C3 R2 R3,

found by nodal analysis; the tests hold the code against this
polynomial, against a nodal-matrix solve and against the R3 -> 0
limit.  It plugs into the averaged model (`open_loop`, `stability`,
`synthesizer_psd`).  Since 0.8.0 the per-cycle and edge-by-edge
models take the same section through their `r3` and `c3` inputs, and
since 0.9.0 so do `lock_transient` and `design_loop_filter`.

Honest limits: these are ideal passive elements.  Element temperature
or voltage dependence (a varactor C2, say) enters by evaluating the
filter at the operating point; the tests and `fracpll.lock` treat the
elements as constant over one analysis.
"""
from __future__ import annotations

from typing import Sequence

import numpy as np
from numpy.typing import ArrayLike

__all__ = ["loop_filter_impedance", "second_order_impedance",
           "third_order_impedance", "fourth_order_impedance",
           "loop_filter_noise"]


def _check_w(w):
    w = np.atleast_1d(np.asarray(w, dtype=float))
    if not np.all(np.isfinite(w)) or np.any(w <= 0.0):
        raise ValueError("angular frequencies w must be finite and "
                         "positive (evaluate DC limits analytically, "
                         "not numerically)")
    return w


def loop_filter_impedance(w: ArrayLike, c_shunt: float,
                          branches: Sequence[tuple[float, float]] = ()
                          ) -> np.ndarray:
    """Impedance of a shunt capacitor with series R-C branches.

    w : angular frequency array (rad/s), positive.
    c_shunt : the shunt capacitance to ground (F), > 0.
    branches : sequence of (R, C) series branches in parallel with it,
        R >= 0 (ohm), C > 0 (F).

    Returns complex Z(jw) with the same shape as w.
    """
    w = _check_w(w)
    c_shunt = float(c_shunt)
    if not (np.isfinite(c_shunt) and c_shunt > 0.0):
        raise ValueError("c_shunt must be finite and positive; a loop "
                         "filter with no shunt path has no defined "
                         "high-frequency impedance")
    s = 1j * w
    y = s * c_shunt
    for k, (r, c) in enumerate(branches):
        r, c = float(r), float(c)
        if not (np.isfinite(r) and r >= 0.0):
            raise ValueError(f"branch {k}: R must be finite and >= 0")
        if not (np.isfinite(c) and c > 0.0):
            raise ValueError(f"branch {k}: C must be finite and > 0")
        y = y + 1.0 / (r + 1.0 / (s * c))
    return 1.0 / y


def second_order_impedance(w: ArrayLike, c1: float, r2: float,
                           c2: float) -> np.ndarray:
    """The textbook closed form of the classic second-order filter.

    C1 to ground in parallel with a series R2-C2 branch:

        Z(s) = (1 + s R2 C2) / ( s (C1+C2) (1 + s R2 Cp) ),
        Cp   = C1 C2 / (C1 + C2).

    Kept as an independent code path for the tests; use
    `loop_filter_impedance` for computation.
    """
    w = _check_w(w)
    for name, v in (("c1", c1), ("c2", c2)):
        if not (np.isfinite(float(v)) and float(v) > 0.0):
            raise ValueError(f"{name} must be finite and positive")
    if not (np.isfinite(float(r2)) and float(r2) >= 0.0):
        raise ValueError("r2 must be finite and >= 0")
    s = 1j * w
    cp = c1 * c2 / (c1 + c2)
    return (1.0 + s * r2 * c2) / (s * (c1 + c2) * (1.0 + s * r2 * cp))


def third_order_impedance(w: ArrayLike, c1: float, r2: float, c2: float,
                          r3: float, c3: float) -> np.ndarray:
    """Transimpedance of the third-order passive loop filter.

    C1 to ground, in parallel with a series R2-C2 branch, at the pump
    node; then R3 in series to C3 to ground, whose voltage drives the
    oscillator.  Returns V(C3) / I(pump) (ohm) at the angular
    frequencies w (rad/s), as a complex array:

        Z = Z_node / (1 + j w R3 C3),

    with Z_node the impedance at the pump node, C1 || (R2 + C2) ||
    (R3 + C3) (`loop_filter_impedance` with both branches).  The closed
    polynomial form is in the module docstring.  R3 = 0 gives the
    second-order filter with C1 + C3 to ground.

    c1, c2, c3 : capacitances (F), finite and > 0.
    r2, r3 : resistances (ohm), finite and >= 0.

    Use it as `zfilter` of the averaged model, for example
    ``stability(icp, kvco, n, lambda w: third_order_impedance(w, ...),
    f_ref)``.  The per-cycle (`sampled_*`, `simulate_sampled`) and
    edge-by-edge (`simulate_pll`) models take the same filter as
    `c_shunt=c1, branches=[(r2, c2)], r3=r3, c3=c3` (since 0.8.0; the
    docstring said otherwise until 0.9.0).
    """
    w = _check_w(w)
    for name, v in (("c1", c1), ("c2", c2), ("c3", c3)):
        if not (np.isfinite(float(v)) and float(v) > 0.0):
            raise ValueError(f"{name} must be finite and positive")
    for name, v in (("r2", r2), ("r3", r3)):
        if not (np.isfinite(float(v)) and float(v) >= 0.0):
            raise ValueError(f"{name} must be finite and >= 0")
    z_node = loop_filter_impedance(w, c1, [(r2, c2), (r3, c3)])
    return z_node / (1.0 + 1j * w * float(r3) * float(c3))


def fourth_order_impedance(w: ArrayLike, c1: float, r2: float, c2: float,
                           r3: float, c3: float, r4: float,
                           c4: float) -> np.ndarray:
    """Transimpedance of the fourth-order passive loop filter (new in
    0.10.0): the third-order filter followed by a second low-pass
    section, R4 in series to C4 to ground, whose voltage drives the
    oscillator. Returns V(C4) / I(pump) (ohm) at the angular
    frequencies w (rad/s):

        Z(s) = (1 + s R2 C2) / ( s (A0 + A1 s + A2 s^2 + A3 s^3) ),
        A0 = C1 + C2 + C3 + C4,
        A1 = C1 C2 R2 + C1 C3 R3 + C1 C4 R3 + C1 C4 R4 + C2 C3 R2
             + C2 C3 R3 + C2 C4 R2 + C2 C4 R3 + C2 C4 R4 + C3 C4 R4,
        A2 = C1 C2 C3 R2 R3 + C1 C2 C4 R2 R3 + C1 C2 C4 R2 R4
             + C1 C3 C4 R3 R4 + C2 C3 C4 R2 R4 + C2 C3 C4 R3 R4,
        A3 = C1 C2 C3 C4 R2 R3 R4,

    from nodal analysis (derived with SymPy for this release; the tests
    hold the code against a separate chain-matrix computation and the
    R4 -> 0 limit, the third-order filter with C3 + C4). It plugs into
    the averaged model (`open_loop`, `stability`, `closed_loop_response`,
    `synthesizer_psd`) as `zfilter`. The per-cycle and edge-by-edge
    models take filters up to the third order.

    c1 ... c4 : capacitances (F), finite and > 0.
    r2, r3, r4 : resistances (ohm), finite and >= 0.
    """
    w = _check_w(w)
    for name, v in (("c1", c1), ("c2", c2), ("c3", c3), ("c4", c4)):
        if not (np.isfinite(float(v)) and float(v) > 0.0):
            raise ValueError(f"{name} must be finite and positive")
    for name, v in (("r2", r2), ("r3", r3), ("r4", r4)):
        if not (np.isfinite(float(v)) and float(v) >= 0.0):
            raise ValueError(f"{name} must be finite and >= 0")
    C1, R2, C2, R3, C3, R4, C4 = (float(v) for v in
                                  (c1, r2, c2, r3, c3, r4, c4))
    a0 = C1 + C2 + C3 + C4
    a1 = (C1 * C2 * R2 + C1 * C3 * R3 + C1 * C4 * R3 + C1 * C4 * R4
          + C2 * C3 * R2 + C2 * C3 * R3 + C2 * C4 * R2 + C2 * C4 * R3
          + C2 * C4 * R4 + C3 * C4 * R4)
    a2 = (C1 * C2 * C3 * R2 * R3 + C1 * C2 * C4 * R2 * R3
          + C1 * C2 * C4 * R2 * R4 + C1 * C3 * C4 * R3 * R4
          + C2 * C3 * C4 * R2 * R4 + C2 * C3 * C4 * R3 * R4)
    a3 = C1 * C2 * C3 * C4 * R2 * R3 * R4
    sj = 1j * w
    return (1.0 + sj * R2 * C2) / (sj * (a0 + sj * (a1 + sj * (a2 + sj
                                                               * a3))))


_KB = 1.380649e-23                  # J/K, exact (SI 2019)


def loop_filter_noise(f_hz: ArrayLike, c_shunt: float,
                      branches: Sequence = (), r3: float | None = None,
                      c3: float | None = None, r4: float | None = None,
                      c4: float | None = None,
                      temperature_k: float = 300.0) -> dict:
    """Thermal noise of the loop-filter resistors at the oscillator's
    control input (new in 0.10.0).

    Each resistor R carries the Johnson-Nyquist noise current 4 k T / R
    (A^2/Hz, one-sided) in parallel with it; the charge pump is a
    current source and the oscillator input draws no current, so both
    are open circuits for the noise. The voltage at the control node is
    found by nodal analysis at every frequency, resistor by resistor.

    f_hz : offset frequencies (Hz), > 0.
    c_shunt, branches : the filter at the pump node, as for
        `loop_filter_impedance` (C1 and the series R-C branches).
    r3, c3 : an R3-C3 section after it (third order), and r4, c4 a
        second section after that (fourth order; needs r3, c3).
    temperature_k : the resistors' temperature (K), > 0.

    Returns a dict:
        s_v : total one-sided voltage noise at the control input
            (V^2/Hz) on f_hz;
        by_resistor : {label: V^2/Hz array}, labels "R2" (one per
            branch: "R2", "R2b", ...), "R3", "R4"; they add up to s_v.

    Check (in the tests): by Nyquist's theorem the noise voltage of a
    passive network at one temperature, at a port where nothing else is
    connected, is 4 k T Re(Z_port), with Z_port the driving-point
    impedance seen into that port; the sum over resistors agrees with
    it. For the phase noise it causes, `filter_phase_noise` (in
    `fracpll.noise`) turns s_v into the oscillator's open-loop phase
    noise, which the loop then shapes like the oscillator's own.
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    if not np.all(np.isfinite(f)) or np.any(f <= 0.0):
        raise ValueError("f_hz must be finite and positive")
    t = float(temperature_k)
    if not (np.isfinite(t) and t > 0.0):
        raise ValueError("temperature_k must be finite and > 0")
    c0 = float(c_shunt)
    if not (np.isfinite(c0) and c0 > 0.0):
        raise ValueError("c_shunt must be finite and positive")
    if (r3 is None) != (c3 is None) or (r4 is None) != (c4 is None):
        raise ValueError("give r3 with c3 and r4 with c4")
    if r4 is not None and r3 is None:
        raise ValueError("the R4-C4 section needs the R3-C3 section")
    # nodes: 0 pump node, one per branch capacitor, then C3, C4
    caps = [c0]
    res = []                          # (label, node a, node b, R)
    for k, (r, c) in enumerate(branches):
        r, c = float(r), float(c)
        if not (np.isfinite(r) and r > 0.0 and np.isfinite(c) and c > 0.0):
            raise ValueError(f"branch {k}: R and C must be finite and > 0")
        caps.append(c)
        lab = "R2" if k == 0 else "R2" + "bcdefghij"[k - 1]
        res.append((lab, 0, len(caps) - 1, r))
    out = 0
    for lab, r, c, prev in (("R3", r3, c3, None), ("R4", r4, c4, None)):
        if r is None:
            continue
        r, c = float(r), float(c)
        if not (np.isfinite(r) and r > 0.0 and np.isfinite(c) and c > 0.0):
            raise ValueError(f"{lab} and its capacitor must be finite and "
                             "> 0")
        caps.append(c)
        res.append((lab, out, len(caps) - 1, r))
        out = len(caps) - 1
    n = len(caps)
    g = np.zeros((n, n))
    for _, a, b, r in res:
        g[a, a] += 1.0 / r
        g[b, b] += 1.0 / r
        g[a, b] -= 1.0 / r
        g[b, a] -= 1.0 / r
    w = 2.0 * np.pi * f
    y = g[None, :, :] + 1j * w[:, None, None] * np.diag(caps)[None, :, :]
    # column `out` of Z = Y^-1 (Y is symmetric): the voltage at every
    # node per unit current into `out`, so Z[:, out, a] by reciprocity
    e = np.zeros((f.size, n), dtype=complex)
    e[:, out] = 1.0
    zcol = np.linalg.solve(y, e[:, :, None])[:, :, 0]
    by = {}
    for lab, a, b, r in res:
        tr = zcol[:, a] - zcol[:, b]
        by[lab] = 4.0 * _KB * t / r * np.abs(tr) ** 2
    s_v = np.zeros(f.size)
    for v in by.values():
        s_v = s_v + v
    return {"s_v": s_v, "by_resistor": by}
