# Limits, and when it refuses

## When it refuses, and why

`fracpll` raises an error instead of guessing when:

- the averaged model's loop bandwidth passes `f_ref/10`, where that
  model stops being accurate (Gardner, IEEE Trans. Commun. 28, 1849
  (1980)); the message points to the per-cycle model;
- the loop gain does not fall through 1 within the scanned band
  (by default `f_ref/10^6` to `f_ref/2`), or the phase margin is zero
  or negative (`stability`); for `sampled_margins`, when the loop gain
  is still 1 or more at `f_ref/2` (such a loop is always unstable);
- a negative Kvco is given to an averaged-model function (pass its
  size; the sign belongs in `pump_polarity` for the other models);
- smooth noise is asked of a first-order divider (it makes tones; use
  `mash_line_spectrum`);
- a noise value or tuning-curve value is asked outside the measured
  range;
- a measured tuning curve folds back (the error names the voltage
  where it happens);
- the lock target frequency, or the starting control voltage of
  `lock_transient`, is outside the oscillator's measured range;
- leakage or mismatch is too large for the pump to cancel;
- the phase detector has no locked state (for example inside a dead
  zone with nothing to push it out);
- a measured value is given without saying where it came from;
- a data file has text inside its data, repeated or unsorted points,
  or missing values (the message gives the line number);
- a delta-sigma pattern would ask the divider for fewer than one
  oscillator cycle (`simulate_pll` with a small `n_int`);
- a straight line does not describe the tuning points given to
  `fit_linear_vco` (the message gives the test result), or points lie
  exactly on a line with no stated uncertainty;
- a filter design is asked for a bandwidth of `f_ref/10` or more, or
  for a phase margin outside 0 to 90 degrees (`design_loop_filter`);
- one standard uncertainty in any input of `margin_uncertainty` can
  make the loop unstable or take it outside the model, the result is
  too curved for the straight-line method, or some Monte Carlo draws
  fail (the message gives how many);
- a number is NaN or infinite where it would otherwise give a NaN
  result, a NumPy error or (in `simulate_pll`, for `f_ref_hz`) a run
  that never finishes: the inputs of `simulate_pll`, the spectra
  given to `rms_jitter`, `psd_to_dbc` and the measurement planning
  functions, the loop values of the per-cycle model, and (since
  0.6.0) the offsets given to `NoiseSpec.psd`, the divider phase
  given to `simulate_sampled`, the loop gain given to
  `synthesizer_psd` and `closed_loop_lines`, `N` given to
  `synthesizer_psd`, and the temperature given to `TuningFamily`;
- a filter part is zero, negative or not a number in
  `continuous_closed_loop_poles` (as in every other model);
- (since 0.7.0) `reference_spurs` is asked about a loop with no locked
  state: the per-cycle model finds it unstable (since 0.8.0 also with
  an R3-C3 section, which 0.7.0 checked with the averaged model), or
  the phase detector has no locked operating point;
- (since 0.7.0) `closed_loop_response` finds no peak inside the
  scanned band (for example a filter with no capacitor) or a -3 dB
  point above `f_ref/10`;
- (since 0.7.0) `pump_polarity` is anything but +1 or -1 (1.5 used to
  run as +1), `simulate_sampled`'s `order` is not 1 or 2, or a
  simulator is asked for fewer than one reference cycle;
- (since 0.8.0) a whole number is given as a fraction: `num`, `den`,
  `n_int`, the MASH order, a number of cycles or steps, or `n_avg`
  (`n_int=40.5` used to run at N = 40, and `num=3.7` as 3);
- (since 0.8.0) `simulate_sampled` gets a fraction `num` with
  `mash_order=0` (it used to run integer-N with no divider phase, as
  `simulate_pll` already refused);
- (since 0.8.0) `r3` is given without `c3`, or the reverse, or `r3` is
  0 in the per-cycle model or the edge-by-edge simulator (C3 is then
  in parallel with C1: add it to `c_shunt`);
- (since 0.8.0) a tuning curve is asked about a control voltage that
  is NaN or infinite (it used to return NaN);
- (since 0.9.0) `stability` finds the loop phase at the crossover
  past -360 degrees (it used to read it modulo 360 and could report
  such a loop as stable, example 20), or `n_grid`, `n_eval`, `n_mc` or
  a file column is given as a fraction (they used to be cut toward
  zero);
- (since 0.9.0) `sampled_closed_loop_response` finds the loop
  unstable, its largest response at half the reference frequency, or
  no -3 dB point below it;
- (since 0.9.0) a third-order design is asked for ratios that cannot
  be built with positive parts;
- (since 0.9.0) `correlations` names an unknown input, pairs an input
  with itself, gives a pair twice or a coefficient outside -1 to +1,
  or gives coefficients that cannot all hold at once;
- (since 0.9.0) a file read with `decimal=","` has a number written
  with a point, or is also given `delimiter=","`.

## Limits

- The averaged model is valid only for loops much slower than the
  reference. It says so and refuses beyond `f_ref/10`; use
  `sampled_margins` for stability margins of faster loops.
- `lock_transient` replaces the phase detector with a smooth tanh
  curve, so for a large start-up transient its settling time is only
  an estimate of the real loop's; the tests check it against an exact
  solution only in the small-signal limit. Use `simulate_pll` for an
  edge-accurate transient.
- The per-cycle model covers small deviations from lock, with equal
  UP and DN currents, no leakage, no dead zone and a constant Kvco.
  `order=2` keeps effects up to the square of the pulse width and
  drops smaller ones (cube and higher); in the tested designs these
  are 60 dB or more below the second-order effect.
  `sampled_open_loop` and `sampled_margins` use the linear
  (first-order) per-cycle model; the pulse-width effect of
  `order=2` is not part of the margins.
- In the edge-by-edge simulator, the pump switches instantly apart
  from the stated delays. The dead zone is modeled as a turn-on delay,
  not as transistor physics. The only noise the simulator itself
  injects is the delta-sigma divider's and any reference timing noise
  you supply; other noise sources are added in the frequency domain
  with `synthesizer_psd`.
- The smooth delta-sigma noise formula is an approximation: it
  ignores that the divider pattern repeats exactly. The tests confirm
  it within 10 % for long repeat lengths; for short ones, use
  `mash_line_spectrum` for the exact tones.
- `rms_jitter` keeps the trapezoid rule as its default, so existing
  results do not change; on a few widely spaced points it overstates
  a falling spectrum, and `method="loglog"` is the right choice there.
  The measurement plan (`jitter_relative_sigma`,
  `averages_for_jitter`) uses the trapezoid weights by default, which
  suits a dense analyzer trace; with `method="loglog"` it uses the
  first-order sensitivities of the log-log rule, which hold for small
  scatter (a few averages or more).
- The file readers do not know any instrument's file format; you
  choose the columns and the frequency unit. A decimal comma (`1,5`)
  is read with `decimal=","`, but a thousands separator is not.
- `fit_linear_vco` fits a straight line. Over a wide voltage range a
  real tuning curve bends, and the test then refuses; fit a window
  around the operating point. Its uncertainties assume independent
  readings with the stated (or a common) standard deviation.
- `design_loop_filter` designs the second-order filter, or the
  third-order one for the two ratios you choose, and only in the
  averaged model; its result is exact for the values it returns, not
  for the rounded parts you buy. It does not choose the ratios for
  you: no rule for them is built in. The R3-C3 section of
  `third_order_impedance` is the one network beyond a capacitor to
  ground with series resistor-capacitor branches that the other
  models take (as `r3` and `c3`). With the section,
  `simulate_sampled(order=2)` is checked against the edge-by-edge
  simulator for two sections in the loop of example 12, not as widely
  as without it.
- `stability` follows the loop phase along its frequency scan
  (`n_grid` points from `f_lo`). A filter whose phase turns by more
  than 180 degrees between two neighboring scan points (a very sharp
  resonance) needs a larger `n_grid`. The phase at `f_lo` is taken
  between -360 and 0 degrees, which holds for a loop gain that starts
  with the oscillator's integration.
- `margin_uncertainty` treats the inputs as independent unless you
  give their correlations, and takes `f_ref` and `N` as exact. It
  cannot know which of your parts are correlated or how strongly;
  that has to come from your own data. It is a first-order method;
  the curvature check and the optional Monte Carlo say when that is
  not enough. It knows only the uncertainties you give it, and the
  model it calls (`stability` or `sampled_margins`) keeps its own
  limits.
- `reference_spurs` covers an integer-N loop in its locked steady
  state. A fractional-N divider changes the pulse width every cycle,
  which this function does not model. The pump switches instantly
  apart from the stated delays, as in `simulate_pll`. Kvco is one
  number, the slope at the lock voltage, so the result is exact for a
  straight-line tuning law and a small-ripple estimate for a measured
  curve. The loop is checked for stability with the per-cycle model
  (with the current of the pump whose pulse the phase error moves),
  with or without an R3-C3 section. Only the reference spurs
  from the pump are computed: coupling of the reference into the
  oscillator by other paths is not modeled.
- `closed_loop_response` uses the averaged model and refuses a -3 dB
  point above `f_ref/10`; for faster loops,
  `sampled_closed_loop_response` gives the per-cycle closed loop. That
  is the response at the reference edges only, of the linear
  per-cycle model (no pulse-width effect), up to `f_ref/2`.
- The fourth-order filter (since 0.10.0) is in the averaged model
  only: its impedance, its design and its resistor noise. The
  per-cycle and edge-by-edge models, `lock_transient`,
  `margin_uncertainty` and `reference_spurs` take filters up to the
  third order. Active (op-amp) loop filters are not modeled.
- `loop_filter_noise` counts the resistors' thermal noise only:
  capacitor leakage, the charge pump's own noise current and the
  oscillator input's noise are not in it (give the pump's noise as
  part of the in-band floor). The resistors are at one temperature.
- `optimize_bandwidth` varies the bandwidth only, at the phase margin
  and ratios you give; it does not choose the ratios or the margin.
  It searches between the ends of `fc_range_hz` (by default up to just
  below f_ref/10) and reports `at_limit` when the best is at an end.
  Its jitter uses the noise you give on your grid; outside that grid
  nothing is counted.
- No transistor models, device physics or foundry data ship with the
  package. Your measured tuning curves and noise carry the technology,
  each with a required `reference` field.
