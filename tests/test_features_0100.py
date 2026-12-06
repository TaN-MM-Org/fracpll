"""Tests for 0.10.0: the fourth-order filter and its design, the
loop-filter resistor noise and the phase noise it causes, and the
bandwidth with the least jitter."""
import math

import numpy as np
import pytest

import fracpll as fp
from fracpll.optimize import _evaluate

KB = 1.380649e-23
PARTS4 = (1e-9, 2e3, 10e-9, 5e3, 0.2e-9, 8e3, 0.1e-9)
W = 2 * np.pi * np.geomspace(1e2, 1e8, 300)


def _chain4(w, c1, r2, c2, r3, c3, r4, c4):
    # separate route: impedances of the ladder, then voltage dividers
    s = 1j * w
    zc4 = 1 / (s * c4)
    zx = 1 / (s * c3 + 1 / (r4 + zc4))
    zn0 = 1 / (s * c1 + 1 / (r2 + 1 / (s * c2)) + 1 / (r3 + zx))
    v3 = zn0 * zx / (r3 + zx)
    return v3 * zc4 / (r4 + zc4)


def test_fourth_order_impedance_two_routes_and_limit():
    z = fp.fourth_order_impedance(W, *PARTS4)
    assert np.max(np.abs(z / _chain4(W, *PARTS4) - 1)) < 1e-12
    c1, r2, c2, r3, c3, r4, c4 = PARTS4
    z3 = fp.third_order_impedance(W, c1, r2, c2, r3, c3 + c4)
    z4 = fp.fourth_order_impedance(W, c1, r2, c2, r3, c3, 0.0, c4)
    assert np.max(np.abs(z4 / z3 - 1)) < 1e-12
    with pytest.raises(ValueError):
        fp.fourth_order_impedance(W, 0, r2, c2, r3, c3, r4, c4)


def _port(w, order, p=PARTS4):
    """Driving-point impedance at the oscillator node, built separately."""
    c1, r2, c2, r3, c3, r4, c4 = p
    s = 1j * w
    zn = 1 / (s * c1 + 1 / (r2 + 1 / (s * c2)))
    if order == 2:
        return zn
    z3 = 1 / (s * c3 + 1 / (r3 + zn))
    if order == 3:
        return z3
    return 1 / (s * c4 + 1 / (r4 + z3))


@pytest.mark.parametrize("order", [2, 3, 4])
def test_resistor_noise_is_nyquist(order):
    c1, r2, c2, r3, c3, r4, c4 = PARTS4
    f = W / (2 * np.pi)
    kw = {} if order == 2 else ({"r3": r3, "c3": c3} if order == 3 else
                                {"r3": r3, "c3": c3, "r4": r4, "c4": c4})
    for t in (300.0, 77.0):
        n = fp.loop_filter_noise(f, c1, [(r2, c2)], temperature_k=t, **kw)
        nyq = 4 * KB * t * _port(W, order).real
        assert np.max(np.abs(n["s_v"] / nyq - 1)) < 1e-12
        tot = sum(n["by_resistor"].values())
        assert np.allclose(tot, n["s_v"], rtol=1e-14)
    assert set(n["by_resistor"]) == set(["R2", "R3", "R4"][:order - 1])


def test_resistor_noise_of_two_branches_and_equipartition():
    # a star filter with two branches: still Nyquist at the pump node
    f = np.geomspace(1e1, 1e9, 200)
    br = [(2e3, 10e-9), (30e3, 1e-9)]
    n = fp.loop_filter_noise(f, 1e-9, br)
    z = fp.loop_filter_impedance(2 * np.pi * f, 1e-9, br)
    assert np.max(np.abs(n["s_v"] / (4 * KB * 300 * z.real) - 1)) < 1e-12
    assert set(n["by_resistor"]) == {"R2", "R2b"}
    # second order: the total noise voltage on C1, over all frequencies,
    # is kT (1/C1 - 1/(C1 + C2)) -- equipartition with the total charge
    # held (the charge mode is not excited by the resistor)
    c1, r2, c2 = 1e-9, 2e3, 10e-9
    f = np.geomspace(1e-2, 1e13, 200001)
    sv = fp.loop_filter_noise(f, c1, [(r2, c2)])["s_v"]
    integral = np.sum(0.5 * (sv[1:] + sv[:-1]) * np.diff(f))
    want = KB * 300 * (1 / c1 - 1 / (c1 + c2))
    assert abs(integral / want - 1) < 1e-3


def test_filter_phase_noise_and_its_place_in_the_loop():
    f = np.geomspace(1e3, 1e7, 50)
    sv = np.full(f.size, 1e-17)
    s = fp.filter_phase_noise(f, sv, 50e6)
    assert np.allclose(s, (50e6 / f) ** 2 * 1e-17, rtol=1e-15)
    zf = lambda w: fp.loop_filter_impedance(w, 1e-9, [(2e3, 10e-9)])  # noqa
    lg = fp.open_loop(2 * np.pi * f, 1e-3, 50e6, 100, zf)
    vco = np.full(f.size, 1e-12)
    a = fp.synthesizer_psd(f, lg, 100, s_vco=vco)
    b = fp.synthesizer_psd(f, lg, 100, s_vco=vco, s_filter=s)
    he2 = np.abs(fp.error_transfer(lg)) ** 2
    assert np.allclose(b["s_filter_closed"], he2 * s, rtol=1e-14)
    assert np.allclose(b["s_out"], a["s_out"] + he2 * s, rtol=1e-14)
    assert np.all(a["s_filter_closed"] == 0)


def test_fourth_order_design_reads_back():
    fc, pm = 100e3, 50.0
    icp, kv, nd, f_ref = 1e-3, 50e6, 100, 10e6
    d = fp.design_loop_filter(fc, pm, icp, kv, nd, f_ref, t3_over_t1=0.3,
                              c3_over_c1=0.1, t4_over_t3=0.5,
                              c4_over_c1=0.05)
    c1, r2, c2, r3, c3, r4, c4 = (d[k] for k in ("c1", "r2", "c2", "r3",
                                                 "c3", "r4", "c4"))
    assert abs(d["averaged"]["f_crossover_hz"] / fc - 1) < 1e-9
    assert abs(d["averaged"]["phase_margin_deg"] - pm) < 1e-7
    assert abs(c3 / c1 - 0.1) < 1e-12 and abs(c4 / c1 - 0.05) < 1e-12
    assert abs(r2 * c2 / d["t2_s"] - 1) < 1e-12
    # the poles of the built filter, from its own polynomial
    a1 = (c1 * c2 * r2 + c1 * c3 * r3 + c1 * c4 * r3 + c1 * c4 * r4
          + c2 * c3 * r2 + c2 * c3 * r3 + c2 * c4 * r2 + c2 * c4 * r3
          + c2 * c4 * r4 + c3 * c4 * r4)
    a2 = (c1 * c2 * c3 * r2 * r3 + c1 * c2 * c4 * r2 * r3
          + c1 * c2 * c4 * r2 * r4 + c1 * c3 * c4 * r3 * r4
          + c2 * c3 * c4 * r2 * r4 + c2 * c3 * c4 * r3 * r4)
    a3 = c1 * c2 * c3 * c4 * r2 * r3 * r4
    taus = np.sort(-1 / np.roots([a3, a2, a1, c1 + c2 + c3 + c4]).real)
    want = np.sort([d["t1_s"], d["t3_s"], d["t4_s"]])
    assert np.allclose(taus, want, rtol=1e-6)
    assert abs(d["t3_s"] / d["t1_s"] - 0.3) < 1e-12
    assert abs(d["t4_s"] / d["t3_s"] - 0.5) < 1e-12
    # the phase peaks at the crossover
    zf = lambda w: fp.fourth_order_impedance(w, c1, r2, c2, r3, c3, r4,
                                             c4)  # noqa: E731
    h = 1e-4
    ph = [np.angle(fp.open_loop(np.array([2 * np.pi * fc * math.exp(e)]),
                                icp, kv, nd, zf))[0] for e in (-h, h)]
    assert abs((ph[1] - ph[0]) / (2 * h)) < 1e-6
    assert d["per_cycle"] is None
    with pytest.raises(ValueError, match="positive"):
        fp.design_loop_filter(fc, pm, icp, kv, nd, f_ref, t3_over_t1=5.0,
                              c3_over_c1=5.0, t4_over_t3=5.0,
                              c4_over_c1=5.0)
    with pytest.raises(ValueError, match="needs t3_over_t1"):
        fp.design_loop_filter(fc, pm, icp, kv, nd, f_ref, t4_over_t3=0.5,
                              c4_over_c1=0.05)


def _noise(f):
    vco = fp.dbc_to_psd(-100 - 20 * np.log10(f / 1e5)) + fp.dbc_to_psd(-155)
    inb = np.full(f.size, fp.dbc_to_psd(-145))
    return vco, inb


def test_bandwidth_optimum_against_brute_force():
    f = np.geomspace(1e3, 1e8, 400)
    vco, inb = _noise(f)
    args = dict(f0_hz=1e9, icp=1e-3, kvco_hz_per_v=50e6, n_div=100,
                f_ref_hz=10e6, phase_margin_deg=50)
    r = fp.optimize_bandwidth(f, s_vco=vco, s_inband=inb, **args)
    fcs = np.geomspace(r["f_c_hz"] / 1.5, r["f_c_hz"] * 1.5, 301)
    js = [_evaluate(fc, f, (1e-3, 50e6, 100, 10e6, 50), {},
                    {"s_vco": vco, "s_inband": inb}, 1e9, 300, True)[0]
          for fc in fcs]
    assert r["jitter_s"] <= min(js) * (1 + 1e-9)
    assert not r["at_limit"]
    # with VCO noise falling 20 dB/decade against a flat in-band floor the
    # best bandwidth sits near where the two meet (178 kHz)
    assert 1.4e5 < r["f_c_hz"] < 2.3e5
    # resistor noise counted: it raises the jitter
    r0 = fp.optimize_bandwidth(f, s_vco=vco, s_inband=inb,
                               resistor_noise=False, **args)
    assert r0["jitter_s"] < r["jitter_s"]


def test_bandwidth_optimum_with_noisespec_and_limit_flag():
    f = np.geomspace(1e3, 1e8, 200)
    spec = fp.NoiseSpec((1e3, 1e5, 1e8), (-60.0, -100.0, -160.0),
                        reference="synthetic test oscillator, 2026")
    args = dict(f0_hz=1e9, icp=1e-3, kvco_hz_per_v=50e6, n_div=100,
                f_ref_hz=10e6, phase_margin_deg=50)
    # a very quiet in-band floor: the widest allowed loop is best
    r = fp.optimize_bandwidth(f, s_vco=spec,
                              s_inband=np.full(f.size, fp.dbc_to_psd(-190)),
                              fc_range_hz=(1e4, 5e5), **args)
    assert r["at_limit"] and abs(r["f_c_hz"] / 5e5 - 1) < 1e-3
    with pytest.raises(ValueError, match="f_ref/10"):
        fp.optimize_bandwidth(f, s_vco=spec, fc_range_hz=(1e4, 2e6), **args)


def test_crossover_on_a_grid_point_is_found():
    """0.9.1 refused to design this one bandwidth (1 in about 20000 of a
    scan): the crossing fell on a grid point of `stability`'s scan and a
    scalar evaluation rounded the other way."""
    fc = float(np.geomspace(1e4, 5e5, 41)[30])   # 188030.15... Hz
    d = fp.design_loop_filter(fc, 50, 1e-3, 50e6, 100, 10e6)
    assert abs(d["averaged"]["f_crossover_hz"] / fc - 1) < 1e-9
    assert abs(d["averaged"]["phase_margin_deg"] - 50) < 1e-7
