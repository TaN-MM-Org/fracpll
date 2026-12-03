# Words, units and conventions

## A short guide to the words used here

A synthesizer of this kind is a feedback loop. Going around the loop:

- **Reference**: a clean, fixed input frequency (`f_ref`), for
  example from a crystal oscillator.
- **Oscillator (VCO)**: makes the output. Its frequency is set by a
  control voltage `v_c`. **Kvco** is how many hertz the frequency moves
  per volt. It can be negative (frequency falls as voltage rises). A
  loop built around such an oscillator also reverses the direction of
  its pump current, and the two sign flips cancel. So:
  `fit_tuning` accepts a falling curve; `sampled_loop_map`,
  `sampled_stability`, `simulate_sampled` and `simulate_pll` take the
  negative Kvco together with `pump_polarity=-1`; and the
  averaged-model functions (`open_loop`, `stability`,
  `continuous_closed_loop_poles`, `lock_transient`) need Kvco as a
  positive number and refuse a negative one.
- **Tuning curve**: the measured relation between control voltage
  and oscillator frequency.
- **Divider**: divides the output frequency by `N` so it can be
  compared with the reference. In a **fractional-N** synthesizer the
  divider switches among a few nearby whole numbers (from `N-3` to
  `N+4` for a third-order MASH) so that `N` is a fraction on average
  (for example 40.1). The switching pattern comes from a
  **delta-sigma modulator**; the kind used here is called
  **MASH**, and its **order** (1, 2 or 3) says how strongly it pushes
  its switching noise to high frequencies.
- **Phase detector and charge pump (PFD/CP)**: each reference cycle
  they compare the timing of the reference edge with the divider edge,
  and push a short burst of current (the **pump current**, `Icp`) into
  or out of the loop filter. The burst lasts as long as the timing gap
  (plus a short **reset delay**, if the circuit has one, during which
  both the UP and DN currents flow). The timing gap is called the
  **pulse width** here.
- **Loop filter**: a few resistors and capacitors that turn those
  current bursts into a smooth control voltage.
- **Loop bandwidth**: roughly, how fast the loop reacts. Below it the
  loop follows the reference; above it the oscillator runs on its own.
  **Phase margin**, in degrees, measures how far the loop is from
  oscillating: more is safer, and zero or less means it is unstable.
  **Gain margin**, in dB, says how much the loop gain (for example the
  pump current) could grow before the loop becomes unstable.
- **Phase noise**: small random wobbles in the output timing, given
  as a spectrum over offset frequency. It is quoted in **dBc/Hz**
  (decibels relative to the output, per hertz of bandwidth). Inside the
  package the same noise is held as `S_phi`: the noise power per hertz,
  counted over positive offsets only ("one-sided"), in rad^2/Hz. The
  two are related by the standard rule dBc/Hz = 10 log10(`S_phi`/2)
  (IEEE Std 1139), and `dbc_to_psd` / `psd_to_dbc` convert.
  **Jitter** is the same wobble expressed as a time spread in seconds.
- **Spur**: an unwanted pure tone next to the output, quoted in
  **dBc**.
- **Leakage**: a small current that drains the loop filter. The loop
  cancels it by holding a small permanent timing offset.

## Install

```
pip install fracpll
```

It needs Python 3.9 or newer, NumPy 1.22 or newer and SciPy 1.8 or
newer, and nothing else. Units are SI: hertz, volts, amperes, ohms,
farads, seconds. Phases come on three scales:

- **Reference radians**, where 2 pi is one reference period: phase
  errors at the phase detector (`lock_transient`'s `phi_e` and
  `phi_static`, `pfd_static_offset`'s `phase_ref_rad`).
- **Oscillator radians**, where 2 pi is one oscillator period (`N`
  times more radians for the same time shift): the noise spectra,
  spur tones and `SimResult.phase_rad()`.
- **Oscillator cycles**: names containing `cycles` or `psi`.

## Three ways to model the loop

The package offers three models of the same loop. They trade speed
for detail, and each one is checked against the others where they
overlap.

| Model | What it treats as smooth | Good for | Main functions |
|---|---|---|---|
| **Averaged** | The current bursts are averaged over each reference cycle | Stability, phase noise and jitter, lock-in, when the loop bandwidth is well below the reference (below `f_ref/10`) | `stability`, `synthesizer_psd`, `lock_transient` |
| **Per cycle** | Nothing is averaged; one step per reference cycle, small deviations from lock | Stability, phase margin and gain margin at any bandwidth; fast noise runs that include the finite pulse width | `sampled_margins`, `sampled_stability`, `simulate_sampled` |
| **Edge by edge** | Nothing; every reference and divider edge time is solved for (exactly for a straight-line tuning curve, by accurate numerical integration for a measured one) | Large disturbances, pull-in with skipped cycles, pump mismatch, leakage, dead zone, measured tuning curves | `simulate_pll` |

Rule of thumb: start with the averaged model. If it refuses because
the loop is too fast, use the per-cycle model. If you need behavior
far from lock or circuit non-idealities, use the edge-by-edge
simulator.
