# Examples

Each example below runs as written, and the output shown is what it
printed with fracpll 0.9.0. The circuit values are illustrative
design values, not a recommended design.

## 1. Is the loop stable?

```python
from fracpll import loop_filter_impedance, stability

# Loop filter: 100 pF to ground, in parallel with 4.7 kOhm in series with 1.5 nF.
zf = lambda w: loop_filter_impedance(w, c_shunt=100e-12,
                                     branches=[(4.7e3, 1.5e-9)])

rep = stability(icp=100e-6,           # charge-pump current: 100 uA
                kvco_hz_per_v=20e6,   # oscillator gain: 20 MHz per volt
                n_div=40.0,           # divide ratio
                zfilter=zf,
                f_ref_hz=50e6)        # reference: 50 MHz
print(f"loop bandwidth {rep['f_crossover_hz']:.0f} Hz, "
      f"phase margin {rep['phase_margin_deg']:.1f} degrees")
```

```
loop bandwidth 40014 Hz, phase margin 54.2 degrees
```

A loop filter is described by one capacitor to ground (`c_shunt`) and
any number of resistor-capacitor pairs in parallel with it
(`branches`, each `(R, C)` in series).

## 2. Output noise and jitter from your measured parts

```python
import numpy as np
from fracpll import (loop_filter_impedance, open_loop, NoiseSpec,
                     white_floor, dsm_phase_psd, synthesizer_psd,
                     rms_jitter, averages_for_jitter)

zf = lambda w: loop_filter_impedance(w, c_shunt=100e-12,
                                     branches=[(4.7e3, 1.5e-9)])
f = np.geomspace(1e4, 1e7, 800)                  # offsets 10 kHz .. 10 MHz
lg = open_loop(2 * np.pi * f, 100e-6, 20e6, 40.0, zf)

# Your measured free-running oscillator noise (dBc/Hz at each offset).
# The numbers here are placeholders: put yours in, and say in
# `reference` where they came from (instrument and date, or a citation).
vco = NoiseSpec((1e4, 1e5, 1e6, 1e7), (-65.0, -92.0, -115.0, -135.0),
                reference="illustrative VCO noise points, not a measurement")
pfd = white_floor(-102.0, "illustrative PFD+CP floor, not a measurement")

out = synthesizer_psd(f, lg, 40.0,
                      s_vco=vco.psd(f),
                      s_inband=pfd.psd(f),
                      s_dsm=dsm_phase_psd(f, 50e6, 3))   # 3rd-order delta-sigma
jit = rms_jitter(f, out["s_out"], 2.0e9)                  # 2 GHz output
print(f"RMS jitter (10 kHz to 10 MHz): {jit * 1e12:.2f} ps")

n_avg, achieved = averages_for_jitter(0.01, f, out["s_out"])
print(f"averages for a 1 % error bar: {n_avg} (gives {achieved * 100:.3f} %)")
```

```
RMS jitter (10 kHz to 10 MHz): 10.82 ps
averages for a 1 % error bar: 9 (gives 0.993 %)
```

The output noise is built from three sources: the oscillator's own
noise (the loop suppresses it at low offsets), the noise floor of the
phase detector and charge pump (the loop passes it at low offsets,
multiplied by `N` squared), and the delta-sigma divider's switching
noise (the loop passes it at low offsets and filters it at high ones).
`out` also holds each of the three separately.

`NoiseSpec` joins your measured points with straight lines on a log-log
plot and refuses offsets outside the measured range. The measurement
plan in the last two lines treats each point of the offset grid `f` as
one analyzer reading averaged `n` times, with independent readings.

## 3. Will it lock, and how fast?

```python
from fracpll import fit_tuning, lock_transient

# Your measured tuning curve: control voltage (V) -> frequency (Hz).
curve = fit_tuning(vc=[0.0, 1.0, 2.0, 3.0],
                   f_hz=[4.8e9, 5.2e9, 5.6e9, 6.0e9],
                   reference="illustrative tuning points, not a measurement")

res = lock_transient(curve, n_div=100.0, f_ref_hz=50e6, icp=200e-6,
                     c_shunt=50e-12, branches=[(4.7e3, 1.5e-9)],
                     i_leak=2e-6)                  # 2 uA leakage
print("locked:", res["locked"])
print(f"settles in {res['t_settle'] * 1e6:.1f} us")
print(f"phase error left by the leakage: {res['phi_static']:.4f} rad")
```

```
locked: True
settles in 29.0 us
phase error left by the leakage: 0.0628 rad
```

The phase error is at the phase detector, in reference radians (2 pi is
one reference period), so 0.0628 rad is 1 % of a 20 ns reference period,
or 0.2 ns.

The run starts from the bottom of the measured voltage range and uses
the averaged model, which is written for a positive Kvco (for a
falling tuning curve it refuses and points to `simulate_pll`). It
replaces the phase detector's exact behavior with a smooth curve
(a tanh), so the settling time is an estimate; `simulate_pll` gives
the edge-accurate transient. The settling time is the last moment the
phase error is more than `settle_tol_rad` (default 0.05 rad) away from
its final value. Since 0.4.0 it is found on the solver's continuous
solution; before, it was rounded up to the next of 2000 output
samples, and this example printed 31.8 us.

The leftover phase error is a closed-form value,
`2 pi atanh(I_leak / Icp)` here (it also includes pump mismatch when
you give one), and the test suite checks that the simulated transient
settles onto it.

## 4. Edge by edge: leakage, reset delay and pump mismatch

```python
from fracpll import LinearVCO, simulate_pll, pfd_static_offset

vco = LinearVCO(f0_hz=4.8e9, kvco_hz_per_v=400e6,
                reference="illustrative design values, not a datasheet")

# 2 uA leakage, 100 ps reset delay, DN current 5 % weaker than UP.
run = simulate_pll(vco, n_int=100, f_ref_hz=50e6, icp=200e-6,
                   c_shunt=50e-12, branches=[(4.7e3, 1.5e-9)],
                   n_cycles=6000, i_leak=2e-6, i_dn=190e-6,
                   t_reset=100e-12)
print(f"simulated timing offset at lock: {run.time_error()[-1] * 1e12:.6f} ps")

exact = pfd_static_offset(50e6, 200e-6, i_dn=190e-6, i_leak=2e-6,
                          t_reset=100e-12)
print(f"exact charge-balance answer:     {exact['dt_s'] * 1e12:.6f} ps")
print("cycle slips:", run.slips)
```

```
simulated timing offset at lock: 195.000000 ps
exact charge-balance answer:     195.000000 ps
cycle slips: 0
```

The timing offset is the divider edge minus the reference edge. Once
locked, the charge the pump adds each cycle must exactly replace what
leakage and mismatch remove; `pfd_static_offset` solves that balance
directly, and the simulator reaches the same value on its own.

## 5. A fast loop the averaged model cannot judge

```python
from fracpll import loop_filter_impedance, stability, sampled_stability

loop = dict(icp=0.5e-3, kvco_hz_per_v=400e6, n_div=10, f_ref_hz=50e6)
zf = lambda w: loop_filter_impedance(w, 2e-12, [(20e3, 200e-12)])

try:
    stability(zfilter=zf, **loop)
except ValueError as err:
    print("averaged model:", err)

st = sampled_stability(c_shunt=2e-12, branches=[(20e3, 200e-12)], **loop)
print("per-cycle model: stable =", st["stable"],
      f"(growth factor per cycle {st['spectral_radius']:.5f}; below 1 means stable)")
```

```
averaged model: crossover 1.566e+07 Hz exceeds f_ref/10 = 5e+06 Hz: the averaged continuous-time model is no longer trustworthy this close to the reference (Gardner, IEEE Trans. Commun. 28, 1849 (1980)); this averaged model refuses here. Use fracpll.sampled_stability for the exact sampled-data answer at any bandwidth, or fracpll.simulate_pll for the edge-level loop
per-cycle model: stable = True (growth factor per cycle 0.99501; below 1 means stable)
```

The averaged model treats the current bursts as a smooth current. That
is only accurate when the loop is much slower than the reference, so
it refuses here. The per-cycle model steps the loop once per reference
cycle exactly and answers at any speed. "Stable" is not the same as
"well designed": example 8 shows that this loop has almost no margin.

## 6. Spurs from a first-order divider

```python
import numpy as np
from fracpll import (mash_line_spectrum, closed_loop_lines,
                     loop_filter_impedance, open_loop)

# A first-order divider with fraction 3/64 repeats every 64 cycles, so its
# error is a set of pure tones (spurs) at multiples of 50 MHz / 64.
lines = mash_line_spectrum(num=3, den=64, m=1, f_ref_hz=50e6)

zf = lambda w: loop_filter_impedance(w, 100e-12, [(4.7e3, 1.5e-9)])
lg = open_loop(2 * np.pi * lines["f_hz"], 100e-6, 20e6, 40.0, zf)
spurs = closed_loop_lines(lines["f_hz"], lines["line_rad2"], lg)

for f, dbc in zip(lines["f_hz"][:3], spurs["sideband_dbc"][:3]):
    print(f"spur at {f / 1e6:.5f} MHz: {dbc:.2f} dBc")
```

```
spur at 0.78125 MHz: -59.19 dBc
spur at 1.56250 MHz: -70.97 dBc
spur at 2.34375 MHz: -52.82 dBc
```

A divider pattern of any MASH order repeats exactly after a fixed
number of cycles, so its error is a set of exact tones.
`mash_line_spectrum` finds that repeat length and every tone (for
repeat lengths up to 2^22 cycles by default; longer ones are refused).
`closed_loop_lines` then passes them through the loop to the output.
A dBc value is only meaningful for a small tone, so it is given only
where the tone's phase swing is 0.2 rad or less and is `NaN` elsewhere.

## 7. Why the noise near the loop bandwidth is higher than a linear model says

```python
import numpy as np
from scipy import signal
from fracpll import simulate_sampled, simulate_pll, LinearVCO

design = dict(icp=100e-6, f_ref_hz=50e6, c_shunt=100e-12,
              branches=[(4.7e3, 1.5e-9)])
frac = dict(n_int=40, num=104857, den=2**20, mash_order=3,
            n_cycles=(1 << 16) + 2048)
n_mean = 40 + 104857 / 2**20          # the average divide ratio

# Fast per-cycle model, first order (linear) and second order.
lin = simulate_sampled(kvco_hz_per_v=20e6, n_div=n_mean, order=1, **design, **frac)
full = simulate_sampled(kvco_hz_per_v=20e6, n_div=n_mean, order=2, **design, **frac)

# The same loop, edge by edge.
vco = LinearVCO(f0_hz=1.995e9, kvco_hz_per_v=20e6,
                reference="design value for this example")
edge = simulate_pll(vco, **design, **frac)

def level_db(psi_cycles, lo=2e4, hi=5e4):
    """Average phase noise between lo and hi (dB rad^2/Hz)."""
    f, p = signal.welch(2 * np.pi * psi_cycles, fs=50e6,
                        nperseg=1 << 14, detrend="linear")
    return 10 * np.log10(p[(f >= lo) & (f < hi)].mean())

keep = slice(8192, None)              # drop the start-up
for name, psi in [("edge by edge", edge.psi_ref),
                  ("per cycle, order 1", lin["psi"]),
                  ("per cycle, order 2", full["psi"])]:
    print(f"{name:20s} {level_db(psi[keep]):7.1f} dB  (20-50 kHz)")
```

```
edge by edge          -145.3 dB  (20-50 kHz)
per cycle, order 1    -160.3 dB  (20-50 kHz)
per cycle, order 2    -145.3 dB  (20-50 kHz)
```

With a delta-sigma divider, the edge-by-edge simulator shows more
noise near the loop bandwidth than a linear model predicts (15 dB more
in this example), even with perfectly matched pumps. The cause is the
width of the current bursts. A burst of width `tau` delivers its charge
centered `tau/2` after the reference edge, not at the edge. The
resulting error grows with `tau` squared, and because the delta-sigma
divider makes `tau` jump around from cycle to cycle, squaring it moves
some of the divider's high-frequency noise down to low frequencies,
where the loop does not filter it. `simulate_sampled(order=2)` includes
this effect with no fitted numbers and matches the edge-by-edge result;
`order=1` is the linear model. (Welch and `signal` above come from
SciPy and are used only to measure the spectra.)

## 8. Phase and gain margin of a fast loop

```python
from fracpll import sampled_margins

loop = dict(icp=0.5e-3, kvco_hz_per_v=400e6, n_div=10, f_ref_hz=50e6)
m = sampled_margins(c_shunt=2e-12, branches=[(20e3, 200e-12)], **loop)
print(f"loop bandwidth {m['f_crossover_hz'] / 1e6:.2f} MHz, "
      f"phase margin {m['phase_margin_deg']:.2f} degrees")
print(f"gain margin {m['gain_margin_db']:.2f} dB "
      f"(at {m['f_phase_crossover_hz'] / 1e6:.1f} MHz), stable = {m['stable']}")

slow = sampled_margins(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0,
                       f_ref_hz=50e6, c_shunt=100e-12,
                       branches=[(4.7e3, 1.5e-9)])
print(f"example 1 loop: {slow['f_crossover_hz']:.0f} Hz, "
      f"{slow['phase_margin_deg']:.1f} degrees, "
      f"gain margin {slow['gain_margin_db']:.1f} dB")
```

```
loop bandwidth 22.68 MHz, phase margin 2.06 degrees
gain margin 0.18 dB (at 25.0 MHz), stable = True
example 1 loop: 40015 Hz, 54.2 degrees, gain margin 86.0 dB
```

`sampled_margins` works from the exact per-cycle loop gain
(`sampled_open_loop`), so it answers at any loop speed. The fast loop
of example 5 is stable, but only just: 2 degrees of phase margin, and
a pump current only 2 % (0.18 dB) higher would make it oscillate at
half the reference frequency. For the slow loop of example 1 it agrees
with the averaged model (40014 Hz and 54.2 degrees in example 1). A
sampled loop also has a finite gain margin, which the averaged model
cannot give: its phase always returns to -180 degrees at half the
reference frequency.

## 9. Measured noise from a file, integrated exactly

```python
import numpy as np
from fracpll import read_noise_csv, rms_jitter, dbc_to_psd

# A small file of the kind an analyzer or a bench script saves:
# a header line, then one "offset, dBc/Hz" row per point.
with open("vco_noise.csv", "w") as fh:
    fh.write("Offset (Hz),Phase noise (dBc/Hz)\n"
             "1e4,-65\n1e5,-92\n1e6,-115\n1e7,-135\n")

vco = read_noise_csv("vco_noise.csv",
                     reference="illustrative decade points, not a measurement")
var = vco.phase_variance(1e4, 1e7)          # rad^2, exact between points
print(f"jitter of these points at 2 GHz: "
      f"{np.sqrt(var) / (2 * np.pi * 2e9) * 1e12:.3f} ps")

f = np.array(vco.f_offset_hz)
s = dbc_to_psd(np.array(vco.dbc_per_hz))
print(f"same four points, log-log rule: "
      f"{rms_jitter(f, s, 2e9, method='loglog') * 1e12:.3f} ps")
print(f"same four points, trapezoid:    {rms_jitter(f, s, 2e9) * 1e12:.3f} ps")
```

```
jitter of these points at 2 GHz: 4.869 ps
same four points, log-log rule: 4.869 ps
same four points, trapezoid:    13.579 ps
```

`read_noise_csv` skips the header line, reads the rows and builds a
`NoiseSpec` (the `reference` is still required). `phase_variance`
integrates the noise exactly as the spec draws it: straight lines
between the points on a log-log plot. Given only a few points far
apart, the ordinary trapezoid rule (straight lines on linear axes,
the default of `rms_jitter`) overstates the jitter badly, here by a
factor of 2.8; `method="loglog"` avoids that. On a dense grid the
two rules agree: on the 800 points of example 2 they differ by about
1 part in 10^5.
`read_tuning_csv` does the same for a (control voltage, frequency)
file and returns a fitted tuning curve.

## 10. From measured tuning points to a phase margin with an error bar

```python
from fracpll import fit_linear_vco, margin_uncertainty

# Measured tuning points around the lock voltage: control voltage (V)
# and frequency counter reading (Hz), each reading good to 0.1 MHz.
vc = [0.30, 0.40, 0.50, 0.60, 0.70]
f_hz = [1.99607e9, 1.99797e9, 2.00010e9, 2.00197e9, 2.00406e9]
fit = fit_linear_vco(vc, f_hz, f_sigma_hz=0.1e6,
                     reference="illustrative tuning points, not a measurement")
kv, u_kv = fit["kvco_hz_per_v"], fit["u_kvco_hz_per_v"]
print(f"Kvco = {kv / 1e6:.2f} +- {u_kv / 1e6:.2f} MHz/V "
      f"(straight-line test: p = {fit['p_value']:.2f})")

# Carry that, the pump-current calibration and the part tolerances
# through to the loop of example 1.
r = margin_uncertainty(icp=100e-6, kvco_hz_per_v=kv, n_div=40.0,
                       f_ref_hz=50e6, c_shunt=100e-12,
                       branches=[(4.7e3, 1.5e-9)],
                       u_icp=0.02,                     # 2 % calibration
                       u_kvco=u_kv / kv,               # from the fit
                       u_c_shunt=0.05 / 3 ** 0.5,      # +-5 % capacitor
                       u_branches=[(0.01 / 3 ** 0.5,   # +-1 % resistor
                                    0.05 / 3 ** 0.5)], # +-5 % capacitor
                       n_mc=2000, seed=1)
fc, pm = r["nominal"]["f_crossover_hz"], r["nominal"]["phase_margin_deg"]
print(f"loop bandwidth {fc:.0f} +- {r['u']['f_crossover_hz']:.0f} Hz")
print(f"phase margin {pm:.1f} +- {r['u']['phase_margin_deg']:.1f} degrees")
big = max(r["contributions"],
          key=lambda k: abs(r["contributions"][k]["phase_margin_deg"]))
print("largest share of the phase margin uncertainty:", big)
mc = r["mc"]["phase_margin_deg"]
print(f"Monte Carlo: {mc['std']:.1f} degrees, 95 % of draws in "
      f"[{mc['p2.5']:.1f}, {mc['p97.5']:.1f}]")
```

```
Kvco = 19.98 +- 0.32 MHz/V (straight-line test: p = 0.69)
loop bandwidth 39983 +- 844 Hz
phase margin 54.2 +- 0.8 degrees
largest share of the phase margin uncertainty: branch0_c
Monte Carlo: 0.8 degrees, 95 % of draws in [52.6, 55.7]
```

`fit_linear_vco` fits the straight line f = f0 + Kvco Vc by least
squares and gives Kvco with its standard uncertainty (the `+-` is one
standard deviation). It also tests whether a straight line describes
the points: with stated reading uncertainties (`f_sigma_hz`) by a
chi-square test, and without them by testing for a curved (quadratic)
term. If the test fails (p below 0.001 by default), it refuses and
suggests fitting a narrower voltage window (`vc_window`) or using
`fit_tuning`. Without `f_sigma_hz`, the uncertainty comes from the
scatter of the points about the line, and with only a few points it
is itself uncertain (`fit["dof"]` gives its degrees of freedom).
`fit["vco"]` is a `LinearVCO` ready for `simulate_pll`.

`margin_uncertainty` moves each input by one standard uncertainty in
each direction and combines the effects by the standard law of
propagation of uncertainty (the GUM, JCGM 100:2008). Each `u_` value
is a relative standard uncertainty: 0.02 means 2 %. A tolerance of
+-5 % with nothing else known about it counts as a rectangular
distribution, whose standard uncertainty is 5 %/sqrt(3) (GUM 4.3.7),
as written above. `r["contributions"]` shows how much each input adds
(`branch0_c` is the capacitor of the first branch). With `n_mc` it
also draws the inputs at random (the Monte Carlo method of JCGM
101:2008) as a check. It refuses when one standard uncertainty in
any input can make the loop unstable or take it outside the model,
and when the result is too curved for the straight-line method (then
it points to `n_mc`). With `model="sampled"` it uses the per-cycle
model, at any loop bandwidth, and adds the gain margin.

## 11. Design the filter for a bandwidth and a phase margin

```python
from fracpll import design_loop_filter

d = design_loop_filter(f_c_hz=40e3, phase_margin_deg=55.0, icp=100e-6,
                       kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)
print(f"C1 = {d['c1'] * 1e12:.1f} pF, R2 = {d['r2']:.0f} Ohm, "
      f"C2 = {d['c2'] * 1e9:.4f} nF")
a, p = d["averaged"], d["per_cycle"]
print(f"averaged model:  {a['f_crossover_hz']:.1f} Hz, "
      f"{a['phase_margin_deg']:.3f} degrees")
print(f"per-cycle model: {p['f_crossover_hz']:.1f} Hz, "
      f"{p['phase_margin_deg']:.3f} degrees, "
      f"gain margin {p['gain_margin_db']:.1f} dB")
```

```
C1 = 249.6 pF, R2 = 5581 Ohm, C2 = 2.2610 nF
averaged model:  40000.0 Hz, 55.000 degrees
per-cycle model: 40000.1 Hz, 55.000 degrees, gain margin 94.0 dB
```

`design_loop_filter` is the reverse of `stability`. Give it the loop
bandwidth and phase margin you want, and your pump current, Kvco and
`N`, and it returns the second-order filter (`c_shunt` = C1 and
`branches` = [(R2, C2)]) that meets both exactly in the averaged
model. It places the peak of the loop phase at the bandwidth, the
classic method of W. O. Keese (National Semiconductor application
note AN-1001, 1996). It also reads the result back with `stability`
and with the exact per-cycle model (`sampled_margins`). The per-cycle
margin moves away from the target as the bandwidth approaches the
reference: the same loop designed for 4.99 MHz at 55 degrees has a
per-cycle phase margin of 50.1 degrees. The design
refuses a bandwidth of `f_ref/10` or more, and a phase margin outside
0 to 90 degrees. Round the values to parts you can buy and check
the rounded filter again (the first tutorial below does this).
Example 17 designs a third-order filter the same way.

## 12. A third-order filter

```python
import numpy as np
from fracpll import loop_filter_impedance, stability, third_order_impedance

loop = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)

# The filter of example 1, then R3 = 10 kOhm in series to C3 = 10 pF.
zf3 = lambda w: third_order_impedance(w, c1=100e-12, r2=4.7e3, c2=1.5e-9,
                                      r3=10e3, c3=10e-12)
rep = stability(zfilter=zf3, **loop)
print(f"third order: {rep['f_crossover_hz']:.0f} Hz, "
      f"{rep['phase_margin_deg']:.1f} degrees")

# What the R3-C3 section buys: less ripple on v_c at the reference.
w_ref = 2 * np.pi * 50e6
z2 = loop_filter_impedance(w_ref, 100e-12, [(4.7e3, 1.5e-9)])[0]
z3 = zf3(w_ref)[0]
print(f"extra attenuation at 50 MHz: {20 * np.log10(abs(z2 / z3)):.1f} dB")

# Too much: R3 = 20 kOhm, C3 = 1 nF puts an 8 kHz pole below the crossover.
zbad = lambda w: third_order_impedance(w, 100e-12, 4.7e3, 1.5e-9, 20e3, 1e-9)
try:
    stability(zfilter=zbad, **loop)
except ValueError as err:
    print("refused:", str(err).split(":")[0])
```

```
third order: 39762 Hz, 52.1 degrees
extra attenuation at 50 MHz: 29.9 dB
refused: phase margin -23.15 deg at crossover 1.784e+04 Hz
```

Many designs add a resistor R3 and a capacitor C3 after the
second-order filter, to filter the reference frequency out of the
control voltage. `third_order_impedance` gives what the loop needs:
the control voltage at C3 per unit of pump current. Use it in the
averaged model (`stability`, `open_loop`, `synthesizer_psd`). Since
0.8.0 the per-cycle model, the edge-by-edge simulator,
`reference_spurs` and `margin_uncertainty` take the same section as
`r3` and `c3` (example 15). Keese's
note suggests C3 at most C1/10 and R3 at least twice R2, so that the
new pole does not interact with the main poles of the filter. The last case breaks
that rule. Its loop phase passes -180 degrees, and the loop is
unstable. Before 0.6.0, `stability` reported it as stable with a
"phase margin" of 336.85 degrees (see the 0.6.0 corrections below);
example 20 shows the 0.9.0 correction of the same kind.

## 13. Closed-loop bandwidth and peaking

```python
from fracpll import closed_loop_response, loop_filter_impedance, third_order_impedance

loop = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)
zf2 = lambda w: loop_filter_impedance(w, 100e-12, [(4.7e3, 1.5e-9)])
zf3 = lambda w: third_order_impedance(w, 100e-12, 4.7e3, 1.5e-9, 10e3, 10e-12)
for name, zf in [("example 1 filter", zf2), ("with R3-C3      ", zf3)]:
    r = closed_loop_response(zfilter=zf, **loop)
    print(f"{name}: -3 dB at {r['f_3db_hz'] / 1e3:.1f} kHz, "
          f"peaking {r['peaking_db']:.2f} dB at {r['f_peak_hz'] / 1e3:.1f} kHz")
```

```
example 1 filter: -3 dB at 59.9 kHz, peaking 2.86 dB at 24.7 kHz
with R3-C3      : -3 dB at 61.3 kHz, peaking 3.01 dB at 25.3 kHz
```

The loop bandwidth of examples 1 and 8 is the crossover of the open
loop (40 kHz here). A measurement of the closed loop, for example of
how jitter on the reference reaches the output, shows `L/(1+L)`
instead. Its -3 dB point lies above the crossover, and because the
loop filter integrates (a "type 2" loop), the response rises above
0 dB before it falls: that rise is the peaking, which amplifies
reference and phase detector noise near 25 kHz here.
`closed_loop_response` first checks the loop with `stability` (and
refuses what it refuses), then finds the peak and the -3 dB point by
root finding. It uses the averaged model and refuses a -3 dB point
above `f_ref/10`. The R3-C3 section of example 12 costs a little phase
margin, so it raises the peaking. Example 16 gives the same numbers
for the per-cycle model, at any loop speed.

## 14. Reference spurs from leakage and pump mismatch

```python
from fracpll import reference_spurs

# Example 4's loop, locked: 2 uA leakage, DN 5 % weaker than UP,
# 100 ps reset delay.
loop = dict(f_ref_hz=50e6, icp=200e-6, kvco_hz_per_v=400e6, n_div=100,
            c_shunt=50e-12, branches=[(4.7e3, 1.5e-9)])
sp = reference_spurs(**loop, i_dn=190e-6, i_leak=2e-6, t_reset=100e-12,
                     n_harmonics=3)
print(f"locked timing offset {sp['dt_s'] * 1e12:.1f} ps")
for f, dbc, v in zip(sp["f_hz"], sp["sideband_dbc"], sp["ripple_v"]):
    print(f"spur at {f / 1e6:.0f} MHz: {dbc:.1f} dBc "
          f"(control-voltage ripple {v * 1e6:.1f} uV)")

# The same loop with a matched pump and no leakage has no spur at all.
print(reference_spurs(**loop, t_reset=100e-12)["sideband_dbc"][0])
```

```
locked timing offset 195.0 ps
spur at 50 MHz: -59.8 dBc (control-voltage ripple 254.6 uV)
spur at 100 MHz: -71.9 dBc (control-voltage ripple 127.2 uV)
spur at 150 MHz: -78.9 dBc (control-voltage ripple 84.7 uV)
-inf
```

Once an integer-N loop is locked, every reference period is the same.
The pump fires the same short pulses each cycle to replace the charge
that leakage drains, so the control voltage ripples at the reference
frequency and its harmonics, and that ripple puts tones on both sides
of the output. `reference_spurs` takes the locked timing offset from
the exact charge balance (`pfd_static_offset`, the same 195 ps as
example 4), the pulses from the phase detector's rules (reset delay
and dead zone included), and the ripple from the filter's impedance at
each harmonic. No small-pulse approximation is made. The spur level
uses the same dBc rule as the divider tones of example 6. It first
checks that the loop is stable (with the per-cycle model, at any
bandwidth), since an unstable loop has no locked state. With `r3` and
`c3` it adds the R3-C3 section of example 12, which is what that
section is for; the third tutorial below uses it to meet a spur limit.
Pass the slope of a measured tuning curve at the lock voltage as
`kvco_hz_per_v`.

## 15. A third-order filter in a fast loop

```python
from fracpll import LinearVCO, reference_spurs, sampled_margins, simulate_pll

# The filter of a 4 MHz design with the pump current doubled: the loop
# now crosses over above f_ref/10, where the averaged model refuses.
loop = dict(icp=1e-3, kvco_hz_per_v=400e6, n_div=10, f_ref_hz=50e6,
            c_shunt=8.2e-12, branches=[(1.3e3, 110e-12)])
pump = dict(i_dn=0.98e-3, i_leak=2e-6, t_reset=100e-12)
section = dict(r3=10e3, c3=0.82e-12)
for name, extra in [("second order", {}), ("with R3-C3  ", section)]:
    m = sampled_margins(**loop, **extra)
    sp = reference_spurs(**loop, **extra, **pump, n_harmonics=1)
    print(f"{name}: {m['f_crossover_hz'] / 1e6:.2f} MHz, "
          f"{m['phase_margin_deg']:.1f} degrees, "
          f"gain margin {m['gain_margin_db']:.1f} dB, "
          f"spur at 50 MHz {sp['sideband_dbc'][0]:.1f} dBc")

# The same loop with the section, edge by edge.
vco = LinearVCO(f0_hz=4.0e8, kvco_hz_per_v=400e6,
                reference="illustrative design values, not a datasheet")
run = simulate_pll(vco, n_int=10, f_ref_hz=50e6, icp=1e-3,
                   c_shunt=8.2e-12, branches=[(1.3e3, 110e-12)],
                   n_cycles=3000, **pump, **section)
print(f"locked timing offset: simulated {run.time_error()[-1] * 1e12:.4f} ps, "
      f"exact {sp['dt_s'] * 1e12:.4f} ps")
```

```
second order: 7.69 MHz, 48.1 degrees, gain margin 8.4 dB, spur at 50 MHz -44.6 dBc
with R3-C3  : 6.77 MHz, 36.7 degrees, gain margin 13.7 dB, spur at 50 MHz -53.6 dBc
locked timing offset: simulated 38.0000 ps, exact 38.0000 ps
```

Since 0.8.0 the per-cycle model (`sampled_loop_map`,
`sampled_stability`, `sampled_open_loop`, `sampled_margins`,
`simulate_sampled`), the edge-by-edge simulator (`simulate_pll`),
`reference_spurs` and `margin_uncertainty` all take the R3-C3 section
of example 12 as `r3` and `c3`. The section is one more series
resistor-capacitor branch of the same filter network; the only
difference is that the oscillator is driven by the voltage on C3
instead of the voltage at the pump. So the exact per-cycle answers of
examples 5 and 8 now cover third-order filters too, at any loop speed.
Here the section lowers the 50 MHz spur by 9 dB and raises the gain
margin by 5 dB, at the cost of 11 degrees of phase margin. The
averaged model refuses both loops (its crossover is 7.1 MHz without
the section and 6.6 MHz with it), and in 0.7.0 `reference_spurs`
refused the loop with the section for the same reason. The last line
shows the edge-by-edge simulator, run with the section, settling on
the exact charge-balance offset (`pfd_static_offset`, as in example
4).

## 16. Closed-loop bandwidth and peaking of a fast loop

```python
from fracpll import closed_loop_response, loop_filter_impedance, sampled_closed_loop_response

# The slow loop of example 13, in both models.
slow = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)
zf = lambda w: loop_filter_impedance(w, 100e-12, [(4.7e3, 1.5e-9)])
a = closed_loop_response(zfilter=zf, **slow)
p = sampled_closed_loop_response(c_shunt=100e-12, branches=[(4.7e3, 1.5e-9)], **slow)
for name, r in [("averaged ", a), ("per cycle", p)]:
    print(f"{name}: -3 dB at {r['f_3db_hz'] / 1e3:.2f} kHz, "
          f"peaking {r['peaking_db']:.3f} dB")

# The fast loop of example 15, which the averaged model refuses.
fast = dict(icp=1e-3, kvco_hz_per_v=400e6, n_div=10, f_ref_hz=50e6,
            c_shunt=8.2e-12, branches=[(1.3e3, 110e-12)])
for name, extra in [("second order", {}), ("with R3-C3  ", dict(r3=10e3, c3=0.82e-12))]:
    r = sampled_closed_loop_response(**fast, **extra)
    print(f"{name}: -3 dB at {r['f_3db_hz'] / 1e6:.2f} MHz, "
          f"peaking {r['peaking_db']:.2f} dB at {r['f_peak_hz'] / 1e6:.2f} MHz")
```

```
averaged : -3 dB at 59.87 kHz, peaking 2.860 dB
per cycle: -3 dB at 59.88 kHz, peaking 2.860 dB
second order: -3 dB at 18.49 MHz, peaking 1.82 dB at 6.74 MHz
with R3-C3  : -3 dB at 12.60 MHz, peaking 4.03 dB at 7.05 MHz
```

`sampled_closed_loop_response` (new in 0.9.0) reads the closed loop
`G/(1+G)` of the exact per-cycle loop gain of example 8, so it works
at any loop speed. It is the response of the output phase at the
reference edges to a phase change at the divider (or at the
reference, divided by `N`), and it is defined up to half the
reference frequency. For the slow loop it agrees with
`closed_loop_response` of example 13 to a few parts in 10^5. For the
fast loop of example 15 the averaged model refuses; the per-cycle
model shows that the R3-C3 section, which lowers the reference spur,
also narrows the closed loop and raises its peaking. A loop with
almost no gain margin, such as the loop of example 8, peaks at half
the reference frequency and has no -3 dB point below it; that is
refused, and the message gives the peak (33.6 dB there).

## 17. Design a third-order filter

```python
from fracpll import (design_loop_filter, fit_tuning, lock_transient,
                     third_order_impedance, stability)

loop = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)
d = design_loop_filter(40e3, 55.0, t3_over_t1=0.25, c3_over_c1=0.1, **loop)
(r2, c2), = d["branches"]
print(f"C1 = {d['c1'] * 1e12:.1f} pF, R2 = {r2:.0f} Ohm, C2 = {c2 * 1e9:.4f} nF, "
      f"R3 = {d['r3']:.0f} Ohm, C3 = {d['c3'] * 1e12:.2f} pF")
a, p = d["averaged"], d["per_cycle"]
print(f"averaged model:  {a['f_crossover_hz']:.1f} Hz, {a['phase_margin_deg']:.3f} degrees")
print(f"per-cycle model: {p['f_crossover_hz']:.1f} Hz, {p['phase_margin_deg']:.3f} degrees, "
      f"gain margin {p['gain_margin_db']:.1f} dB")

# Round to parts you can buy and check again.
parts = dict(c1=180e-12, r2=5.1e3, c2=2.2e-9, r3=16e3, c3=18e-12)
zf = lambda w: third_order_impedance(w, **parts)
r = stability(zfilter=zf, **loop)
print(f"rounded: {r['f_crossover_hz']:.0f} Hz, {r['phase_margin_deg']:.1f} degrees")

# Lock from a cold start with the rounded filter.
curve = fit_tuning([0.0, 1.0, 2.0, 3.0], [1.96e9, 1.98e9, 2.00e9, 2.02e9],
                   reference="illustrative tuning points, not a measurement")
res = lock_transient(curve, n_div=40.0, f_ref_hz=50e6, icp=100e-6,
                     c_shunt=parts["c1"], branches=[(parts["r2"], parts["c2"])],
                     r3=parts["r3"], c3=parts["c3"], vc0=1.0)
print("locked:", res["locked"], f"settles in {res['t_settle'] * 1e6:.0f} us")
```

```
C1 = 173.1 pF, R2 = 5340 Ohm, C2 = 2.3208 nF, R3 = 15940 Ohm, C3 = 17.31 pF
averaged model:  40000.0 Hz, 55.000 degrees
per-cycle model: 40000.0 Hz, 55.000 degrees, gain margin 25.5 dB
rounded: 38569 Hz, 53.2 degrees
locked: True settles in 63 us
```

With `t3_over_t1` and `c3_over_c1` (new in 0.9.0), `design_loop_filter`
returns the third-order filter of example 12 for a target bandwidth
and phase margin. The two ratios are yours to choose: where the
R3-C3 pole sits (its time constant over that of the main filter pole,
0.25 here) and how big C3 is next to C1 (0.1 here, the most that
Keese's note suggests). As for the second-order filter, the phase of
the loop gain peaks at the bandwidth. The design rule is worked out
in the docstring of `fracpll.design`; it is derived from the
filter's circuit equations, not copied from a published procedure.
When the two ratios cannot be built with positive parts, it refuses
and asks for smaller ones. `lock_transient` now also takes the R3-C3
section (`r3`, `c3`); here it locks the rounded filter from 1.0 V.
Its settling time is the same kind of estimate as in example 3.

## 18. Correlated part tolerances

```python
from fracpll import margin_uncertainty

loop = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6,
            c_shunt=100e-12, branches=[(4.7e3, 1.5e-9)])
u = dict(u_icp=0.02, u_kvco=0.016, u_c_shunt=0.05 / 3 ** 0.5,
         u_branches=[(0.01 / 3 ** 0.5, 0.05 / 3 ** 0.5)])

# The two capacitors come from the same reel: if one is high, so is
# the other (correlation 0.9, an assumed value for this example).
same_reel = {("c_shunt", "branch0_c"): 0.9}
for name, corr in [("independent", None), ("same reel  ", same_reel)]:
    r = margin_uncertainty(**loop, **u, correlations=corr, n_mc=2000, seed=1)
    print(f"{name}: bandwidth +- {r['u']['f_crossover_hz']:.0f} Hz, "
          f"phase margin +- {r['u']['phase_margin_deg']:.2f} degrees "
          f"(Monte Carlo {r['mc']['phase_margin_deg']['std']:.2f})")
```

```
independent: bandwidth +- 848 Hz, phase margin +- 0.77 degrees (Monte Carlo 0.77)
same reel  : bandwidth +- 860 Hz, phase margin +- 0.61 degrees (Monte Carlo 0.60)
```

By default `margin_uncertainty` treats every input as independent.
With `correlations` (new in 0.9.0) you give the correlation
coefficient of any pair of inputs, from -1 to +1. The combined
uncertainty then follows the GUM's rule for correlated inputs
(JCGM 100:2008, 5.2.2), and the Monte Carlo draws are correlated the
same way. The phase margin depends strongly on the ratio C2/C1 of the
two capacitors, so when both move together its uncertainty shrinks. The
0.9 here is an assumption made for the example, not a measured
value; use a correlation only when you have a reason for it, such as
parts measured together or taken from one batch.

## 19. A file with a decimal comma, and a plan for the log-log rule

```python
import numpy as np
from fracpll import read_noise_csv, rms_jitter, dbc_to_psd, averages_for_jitter

# A file saved with European settings: semicolons between the columns
# and a decimal comma.
with open("vco_noise_eu.csv", "w") as fh:
    fh.write("Offset (Hz);Phase noise (dBc/Hz)\n"
             "1e4;-65,5\n1e5;-92,25\n1e6;-115\n1e7;-135,75\n")

vco = read_noise_csv("vco_noise_eu.csv", decimal=",",
                     reference="illustrative decade points, not a measurement")
print("read:", ", ".join(f"{x:g}" for x in vco.dbc_per_hz), "dBc/Hz")

f = np.array(vco.f_offset_hz)
s = dbc_to_psd(np.array(vco.dbc_per_hz))
print(f"jitter at 2 GHz (log-log rule): {rms_jitter(f, s, 2e9, method='loglog') * 1e12:.3f} ps")
for method in ("trapezoid", "loglog"):
    n, got = averages_for_jitter(0.05, f, s, method=method)
    print(f"averages for a 5 % error bar, {method:9s}: {n} (gives {got * 100:.2f} %)")
```

```
read: -65.5, -92.25, -115, -135.75 dBc/Hz
jitter at 2 GHz (log-log rule): 4.632 ps
averages for a 5 % error bar, trapezoid: 96 (gives 4.98 %)
averages for a 5 % error bar, loglog   : 62 (gives 4.97 %)
```

`decimal=","` (new in 0.9.0) reads files written with a decimal comma.
The comma then cannot also separate the columns, so the separator is
found among semicolon, tab and spaces. A number written with a point
in such a file is refused with its line number, because the point
could be a decimal point or a thousands separator.

The measurement plan (`jitter_relative_sigma`, `averages_for_jitter`)
now also takes `method="loglog"`, for jitter integrated with the
log-log rule of example 9. On a few points far apart the two rules
weigh the points differently, and so need different numbers of
averages (here 96 and 62); on a dense trace they agree.

## 20. A loop whose phase passes -360 degrees

```python
import numpy as np
from fracpll import loop_filter_impedance, stability

loop = dict(icp=100e-6, kvco_hz_per_v=20e6, n_div=40.0, f_ref_hz=50e6)

# Example 1's filter followed by four more poles at 8 kHz, for example
# four buffered R-C sections: far too much filtering.
wp = 2 * np.pi * 8e3
zf = lambda w: (loop_filter_impedance(w, 100e-12, [(4.7e3, 1.5e-9)])
                / (1 + 1j * w / wp) ** 4)
try:
    stability(zfilter=zf, **loop)
except ValueError as err:
    print("refused:", str(err).split(":")[0])
```

```
refused: phase margin -188.86 deg at crossover 1.066e+04 Hz
```

Four extra poles at 8 kHz turn the loop phase by almost another 360
degrees before the 10.7 kHz crossover: it is -368.86 degrees there,
and the closed loop is unstable. Up to 0.8.0, `stability` read the
phase at the crossover alone, where -368.86 and -8.86 degrees look the
same, and reported this loop as stable with a phase margin of 171.14
degrees. Since 0.9.0 it follows the phase along its frequency scan,
from the low end up to the crossover. For the filters of examples 1
and 12 nothing changes.

## 21. The bandwidth with the least jitter, and the noise of the filter itself

```python
import numpy as np
from fracpll import (dbc_to_psd, design_loop_filter, filter_phase_noise,
                     loop_filter_noise, optimize_bandwidth)

loop = dict(icp=1e-3, kvco_hz_per_v=50e6, n_div=100.0, f_ref_hz=10e6)
f = np.geomspace(1e3, 1e8, 400)            # jitter from 1 kHz to 100 MHz
# Illustrative noise, not a measurement: an oscillator at -100 dBc/Hz at
# 100 kHz falling 20 dB/decade onto a -155 dBc/Hz floor, and an in-band
# floor of -145 dBc/Hz at the phase detector (-105 dBc/Hz at the output).
vco = dbc_to_psd(-100 - 20 * np.log10(f / 1e5)) + dbc_to_psd(-155)
inband = np.full(f.size, dbc_to_psd(-145))

for label, ratios in (("second order", {}),
                      ("third order ", dict(t3_over_t1=0.3, c3_over_c1=0.1)),
                      ("fourth order", dict(t3_over_t1=0.3, c3_over_c1=0.1,
                                            t4_over_t3=0.5, c4_over_c1=0.05))):
    r = optimize_bandwidth(f, 1e9, phase_margin_deg=50, s_vco=vco,
                           s_inband=inband, **loop, **ratios)
    p = r["parts"]
    area = lambda s: np.sum(0.5 * (s[1:] + s[:-1]) * np.diff(f))
    share = {k: area(p[k]) / area(p["s_out"])
             for k in ("s_vco_closed", "s_inband_closed", "s_filter_closed")}
    print(f"{label}: f_c = {r['f_c_hz'] / 1e3:.0f} kHz, jitter = "
          f"{r['jitter_s'] * 1e15:.0f} fs; shares: oscillator "
          f"{share['s_vco_closed']:.2f}, in-band {share['s_inband_closed']:.2f}, "
          f"filter resistors {share['s_filter_closed']:.2f}")

d = design_loop_filter(178e3, 50, **loop, t3_over_t1=0.3, c3_over_c1=0.1,
                       t4_over_t3=0.5, c4_over_c1=0.05)
n = loop_filter_noise([10e3, 1e6], d["c_shunt"], d["branches"], r3=d["r3"],
                      c3=d["c3"], r4=d["r4"], c4=d["c4"])
for k, v in n["by_resistor"].items():
    print(f"{k} = {d[k.lower()] / 1e3:.1f} kOhm: {np.sqrt(v[0]) * 1e9:.1f} nV/rtHz "
          f"at 10 kHz, {np.sqrt(v[1]) * 1e9:.2f} nV/rtHz at 1 MHz")
s = filter_phase_noise([10e3], n["s_v"][:1], loop["kvco_hz_per_v"])
print(f"open-loop phase noise from the filter at 10 kHz: "
      f"{10 * np.log10(s[0] / 2):.1f} dBc/Hz")
```

```
second order: f_c = 178 kHz, jitter = 1195 fs; shares: oscillator 0.49, in-band 0.49, filter resistors 0.01
third order : f_c = 177 kHz, jitter = 1260 fs; shares: oscillator 0.46, in-band 0.46, filter resistors 0.09
fourth order: f_c = 176 kHz, jitter = 1553 fs; shares: oscillator 0.30, in-band 0.30, filter resistors 0.39
R2 = 2.2 kOhm: 5.9 nV/rtHz at 10 kHz, 3.22 nV/rtHz at 1 MHz
R3 = 37.7 kOhm: 24.9 nV/rtHz at 10 kHz, 14.83 nV/rtHz at 1 MHz
R4 = 34.6 kOhm: 23.9 nV/rtHz at 10 kHz, 18.14 nV/rtHz at 1 MHz
open-loop phase noise from the filter at 10 kHz: -78.1 dBc/Hz
```

New in 0.10.0. `optimize_bandwidth` designs the filter for each trial
bandwidth (at the phase margin and ratios you give), adds up the
oscillator noise, the in-band noise and the thermal noise of the
filter's own resistors (`loop_filter_noise`, turned into phase noise
by `filter_phase_noise` and shaped by the loop like the oscillator's
noise), and returns the bandwidth with the least RMS jitter. Here it
lands where the oscillator noise meets the in-band floor (about
178 kHz), where the two contribute equally. The extra low-pass
sections of the third- and fourth-order filters need larger
resistors, whose noise reaches the oscillator directly: for these
ratios the fourth-order filter (`fourth_order_impedance`, also new)
adds 30 % to the jitter, with R3 and R4 each giving about four times
the noise voltage of R2. Whether the extra suppression of reference
spurs is worth that is a design choice; this shows its price. The
noise numbers are illustrative, not a measurement.
