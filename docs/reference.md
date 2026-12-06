# What is in the package

**Loop and stability** (averaged model)

- `loop_filter_impedance(w, c_shunt, branches)`: the impedance of
  a passive loop filter: one capacitor to ground plus any number of
  series resistor-capacitor branches. `second_order_impedance` is the
  textbook two-capacitor, one-resistor formula, kept as an independent
  check.
- `open_loop(w, icp, kvco_hz_per_v, n_div, zfilter)`: the loop gain
  `L = Icp * Kvco * Z / (j w N)`; `error_transfer` and
  `lowpass_transfer` give `1/(1+L)` and `L/(1+L)`.
- `stability(...)`: loop bandwidth and phase margin.
- `third_order_impedance(w, c1, r2, c2, r3, c3)`: the third-order
  filter (an R3-C3 section after the second-order filter), as the
  control voltage per unit of pump current, for the averaged model
  (example 12). The other models take the same section as `r3` and
  `c3` (example 15).
- `fourth_order_impedance(w, c1, r2, c2, r3, c3, r4, c4)` (new in
  0.10.0): the fourth-order filter (a second section R4-C4), for the
  averaged model; its polynomial form is in the docstring.
- `loop_filter_noise(f_hz, c_shunt, branches, r3=None, c3=None,
  r4=None, c4=None, temperature_k=300)` (new in 0.10.0): the thermal
  noise of the filter's resistors at the oscillator input (V^2/Hz),
  in total and resistor by resistor, by nodal analysis; it equals
  Nyquist's 4 k T Re(Z) of the port (checked in the tests).
- `closed_loop_response(icp, kvco_hz_per_v, n_div, zfilter, f_ref_hz)`:
  the -3 dB bandwidth and the peaking of the closed loop `L/(1+L)`
  (example 13); `sampled_closed_loop_response` gives the same for the
  per-cycle model (example 16).

**Designing the filter**

- `design_loop_filter(f_c_hz, phase_margin_deg, icp, kvco_hz_per_v,
  n_div, f_ref_hz)`: the second-order filter for a target loop
  bandwidth and phase margin, read back in the averaged and per-cycle
  models (example 11); with `t3_over_t1` and `c3_over_c1`, the
  third-order filter (example 17); with `t4_over_t3` and `c4_over_c1`
  as well, the fourth-order filter (since 0.10.0; averaged model only,
  `per_cycle` is then None).
- `optimize_bandwidth(f_hz, f0_hz, icp, kvco_hz_per_v, n_div, f_ref_hz,
  phase_margin_deg, s_vco=..., s_inband=..., s_dsm=...,
  fc_range_hz=None, resistor_noise=True, ...)` (new in 0.10.0): the
  loop bandwidth with the least RMS jitter, with the filter designed at
  each trial bandwidth and its resistor noise included; returns the
  bandwidth, the jitter, `at_limit` (True when the best is at an end of
  the searched range), the design, the noise parts and the whole scan
  (example 21).

**Delta-sigma divider**

- `mash_sequence(num, den, m, n_steps)`: the exact divider pattern
  of an order-`m` MASH, computed with whole-number arithmetic, so the
  average fraction is exactly `num/den`.
- `dsm_phase_psd(f_hz, f_ref_hz, m)`: the smooth noise spectrum of that
  pattern (orders 2 and 3; order 1 makes tones, not smooth noise, and
  is refused with a pointer to the next item).
- `mash_period`, `mash_line_spectrum`: the exact repeat length and
  exact tones of any order-1, 2 or 3 pattern.
- `MASH_RANGE`: the smallest and largest divider step each order
  can produce.

**Noise and jitter**

- `NoiseSpec`, `white_floor`: your measured noise, each with a
  required `reference` saying where it came from.
- `synthesizer_psd`: the output noise from the three sources, and
  since 0.10.0 a fourth, `s_filter`, the loop-filter resistor noise
  from `filter_phase_noise(f_hz, s_v, kvco_hz_per_v)` (`(Kvco/f)^2 s_v`),
  shaped like the oscillator's noise.
- `closed_loop_lines`: divider tones as output spurs.
- `reference_spurs(f_ref_hz, icp, kvco_hz_per_v, n_div, c_shunt,
  branches, ...)`: the spurs at the reference frequency and its
  harmonics of a locked integer-N loop, from leakage, unequal UP and
  DN currents, reset delay and dead zone, with an optional R3-C3
  section (example 14).
- `rms_jitter`: jitter in seconds from a noise spectrum;
  `method="loglog"` integrates exactly between points joined by
  straight lines on a log-log plot (use it for a few measured points).
- `NoiseSpec.phase_variance(f_lo, f_hi)`: the exact integrated
  phase noise (rad^2) of a measured spec, with no grid.
- `dbc_to_psd`, `psd_to_dbc`: conversions between dBc/Hz and
  rad^2/Hz, using dBc/Hz = 10 log10(`S_phi`/2).

**Tuning curves and lock**

- `fit_tuning`, `TuningCurve`, `TuningFamily`: a smooth,
  never-folding curve through your measured (voltage, frequency)
  points, its slope (Kvco), and straight-line blending between curves
  measured at different temperatures. Negative Kvco is supported.
- `fit_linear_vco`: a straight-line Kvco (and f0) from measured
  tuning points, with standard uncertainties, a test that a straight
  line describes the points, and a ready `LinearVCO` (example 10).
- `lock_transient`, `static_offset`: lock-in from a cold start on
  the measured curve (with an optional R3-C3 section, `r3` and `c3`),
  and the phase error that leakage and mismatch leave behind.

**Uncertainty of the loop**

- `margin_uncertainty`: the standard uncertainty of the loop
  bandwidth and phase margin (and of the gain margin, with
  `model="sampled"`) from the uncertainties of the pump current, Kvco
  and each filter part (an R3-C3 section included, with `u_r3` and
  `u_c3`), with each input's share and an optional Monte Carlo check
  (example 10); `correlations` gives the correlation of any pair of
  inputs (example 18).

**Reading measured data**

- `read_noise_csv`, `read_tuning_csv`: a `NoiseSpec` or a fitted
  tuning curve from a text file (comma, semicolon, tab or space
  separated; header lines skipped; choose the columns and the
  frequency unit; `decimal=","` for a decimal comma). Text inside the
  data, repeated or unsorted points and missing values are refused
  with the line number.

**Measurement planning**

- `jitter_relative_sigma`, `averages_for_jitter`: how uncertain a
  measured jitter value is after `n` averages, and how many averages a
  target uncertainty needs, for the trapezoid or (`method="loglog"`)
  the log-log integration rule.

**Per-cycle model** (any loop bandwidth)

- `sampled_loop_map`, `sampled_stability`: the exact one-cycle
  step of the loop for small deviations from lock, and stability from
  it.
- `sampled_open_loop`, `sampled_margins`: the exact per-cycle loop
  gain, and the phase margin and gain margin read from it, at any
  loop bandwidth.
- `continuous_closed_loop_poles`: the averaged model's poles, for
  comparison.
- `simulate_sampled(..., order=1 or 2)`: a fast cycle-by-cycle
  noise run; `order=2` adds the pulse-width effect of example 7.
- `pulse_doublet_vector`: the building block of that effect.
- `sampled_closed_loop_response`: the -3 dB bandwidth and peaking
  of the per-cycle closed loop, at any loop speed (example 16).
- All of these take an R3-C3 section as `r3` and `c3` (example 15;
  `pulse_doublet_vector` and `sampled_closed_loop_response` since
  0.9.0).

**Edge-by-edge simulator**

- `simulate_pll(vco, ...)` with `LinearVCO` or a measured
  `TuningCurve`: supports a phase detector reset delay, a dead zone,
  unequal UP and DN currents, leakage, negative Kvco, fractional
  division, optional reference timing noise, an R3-C3 section (`r3`,
  `c3`), and counts skipped cycles (cycle slips).
- `SimResult`: the recorded edge times, control voltage and phase;
  `time_error()`, `nearest_edge_error()` and `phase_rad()` read them.
- `pfd_static_offset`: the exact locked timing offset from charge
  balance.

Each function's docstring (`help(fracpll.stability)`, for example)
gives its inputs, units and conventions.
