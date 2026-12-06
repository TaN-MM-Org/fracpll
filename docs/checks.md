# How the results are checked

321 automated tests run on every change, on Python 3.9 to 3.14,
and once more on Python 3.9 with the oldest NumPy (1.22.0) and SciPy
(1.8.0) the package allows. Each numerical check compares the package
with something independent of it: an exact formula, a second
calculation done a different way, or a published result; none
compares against a number stored from an earlier run. The rest check
that the refusals fire, that the tutorials print what this README
shows (a check of the documentation, not of the physics), plus one
check of the version number and the list of exported names. The lock settling
time is checked against an exact solution only in the small-signal
limit (below); for a large start-up transient such as example 3 it
remains the tanh model's estimate. The main checks:

**New in 0.10.0**
- The fourth-order transimpedance against a separate ladder
  computation (impedances and voltage dividers, 1e-12) and its R4 -> 0
  limit (the third-order filter with C3 + C4).
- The resistor noise of second-, third- and fourth-order filters and of
  a two-branch filter equals Nyquist's 4 k T Re(Z_port) with the
  driving-point impedance built separately (1e-12), at 300 K and
  77 K; the resistor contributions add up to the total; and for the
  second-order filter the noise integrated over all frequencies is
  k T (1/C1 - 1/(C1 + C2)), equipartition with the total charge held
  (1e-3).
- `filter_phase_noise` is (Kvco/f)^2 s_v, and `synthesizer_psd` shapes it
  with |1/(1 + L)|^2 and leaves every earlier result unchanged.
- The fourth-order design reads back its bandwidth (1e-9) and phase
  margin (1e-7), puts the phase peak at the bandwidth, and the poles
  of the built filter (roots of its own polynomial) are the designed
  ones (1e-6); impossible ratios are refused.
- `optimize_bandwidth` finds a jitter at most that of a 301-point
  brute-force scan around it, at the crossing of the oscillator noise
  and the in-band floor; it reports `at_limit` when the best is at an
  end of the range.
- A crossover that falls on a grid point of the scan in `stability`
  is found (0.9.1 refused one bandwidth in about 20000 of a scan,
  188030.15 Hz in the test).


**Averaged model**

- The general filter formula equals the textbook second-order formula
  to 1 part in 10^12.
- The reported bandwidth and phase margin agree with a direct search
  over 400 000 frequencies.
- The divider pattern's average fraction is checked with exact
  fractions.
- The smooth delta-sigma noise formula agrees within 15 % with the
  measured spectrum of the actual divider pattern.
- The jitter calculation matches exact results for flat and
  falling-slope noise. The log-log rule matches the exact integral of
  a power law, for slopes from -3 to +1.5 including -1 (a
  logarithm), to 1 part in 10^12, and a dense-grid integration of a
  measured spec to 1 part in 10^8.
- The measurement-planning formula agrees within 6 % with 4000
  simulated measurements.
- The lock transient settles onto its closed-form phase error to
  10^-6 rad, with the oscillator on `N * f_ref` to 1 part in 10^9.
- For a small phase step from lock on a straight-line tuning curve,
  where the averaged model is linear, the transient matches the
  matrix-exponential solution of that linear system to 10^-5 of the
  step, and the settling time to 3 parts in 10^5. The settling time
  no longer changes with the number of output samples (to 1 part in
  10^9).
- The dBc/Hz conversion reproduces the printed form of the delta-sigma
  noise formula (eq. 3.7 of W. Rhee's thesis, University of Illinois,
  2001), and spur dBc values use the same rule.

**Reading data files**

- Numbers written to a file with 17 significant digits read back
  bit for bit, with any of the four separators, a header, a byte-order
  mark, a chosen column or a unit scale; a file of an exact power law
  integrates to the closed form to 1 part in 10^12; each refusal is
  checked to name the right line.

**Divider tones**

- For a first-order divider, the exact tones match a known closed form
  to 1 part in 10^12, and they add up to the total variance.
- For long patterns, the exact tones agree with the smooth formula
  within 10 % in every band.

**Edge-by-edge simulator**

- The locked timing offset matches the exact charge balance to 1 part
  in 10^6, in five cases covering leakage, mismatch, reset delay and
  dead zone.
- After a small nudge, it follows the exact per-cycle model cycle by
  cycle, to 1 part in 10^5.
- With the pump current 10 % below the stability limit that the
  per-cycle model predicts, the simulated loop settles; 10 % above, it
  oscillates with growing size. The averaged model refuses this case.
- The measured-curve path matches the exact straight-line path to
  10^-18 s.
- A fractional lock keeps the average ratio `N + num/den`, drifting
  by less than 10^-6 cycles per reference cycle.
- It locks after skipping cycles, and it works with negative Kvco.
- In a fractional-N pull-in with 60 skipped cycles, every divider
  count equals a separately generated MASH pattern, to the last edge,
  and the run ends locked on the fractional ratio.
- Its delta-sigma noise at high offsets matches the averaged formula
  (ratio between 0.85 and 1.2), and would be off by `N` squared (1600)
  with the error that version 0.1.0 had (the test asserts more than
  1000; see below).
- Its first-order spurs match the exact tones through the loop within
  0.5 dB.
- Unequal UP and DN currents raise the low-offset noise by more than
  20 dB, and a small deliberate offset current lowers it by more than
  6 dB. This known effect is checked here qualitatively (T.-H. Lin,
  C.-L. Ti and Y.-H. Liu, IEEE Trans. Circuits Syst. I 56, 877
  (2009)).

**Per-cycle model and pulse-width effect**

- The per-cycle loop gain equals the averaged loop gain summed over
  all its aliases (shifts by multiples of `f_ref`, an exact identity)
  to 1 part in 10^10, for the slow loop of example 1 and the fast
  loop of example 5, and, for a filter that is a single capacitor, a
  closed form to 1 part in 10^9; for that filter the phase margin and
  the gain margin are both 0 whatever the scan grid.
- The margins are checked by eigenvalues: shifting the phase of the
  loop gain by the phase margin, or scaling it by the gain margin,
  puts a pole of
  the per-cycle map on the unit circle at the matching frequency (to
  10^-8). In the fast loop, the pump current times the gain margin
  equals the current at which the loop becomes unstable (found
  separately from the poles) to 1 part in 10^9. For the slow loop the
  margins agree with the averaged model (bandwidth to 10^-4, phase
  margin to 0.01 degrees).
- Driven by a sine wave, or by the exact tones of a first-order
  divider in a fast loop the averaged model refuses, the per-cycle
  simulation gives the output that the per-cycle loop gain predicts
  (to 1 part in 10^9 and 10^6 respectively).

- For a slow loop, the per-cycle and averaged models predict the same
  settling behavior: their poles match after the conversion
  `z = exp(s T)` with `T = 1/f_ref`, to 0.1 % of each pole's distance
  from 1.
- `simulate_sampled(order=2)` matches the edge-by-edge simulator,
  cycle by cycle, more than 1000 times more closely than the linear
  model. For two values of the capacitor to ground, `c_shunt` (100 pF
  and 400 pF), its pulse widths also agree to 10^-15 s and its
  low-offset noise within 0.5 dB. With negative Kvco, the 1000-times
  match is checked.
- `order=1` equals the linear per-cycle model to 1 part in 10^12.
- Making the pulses half as wide in the same loop lowers the effect by
  about 6 dB (the test allows 4.5 to 7.5 dB), in both the simulator
  and `order=2`.

**Kvco fit and uncertainty of the loop**

- `fit_linear_vco` recovers an exact line; with equal stated
  uncertainties its Kvco uncertainty equals the closed form
  sigma/sqrt(sum (Vc - mean)^2) to 1 part in 10^12. Its weighted fit
  and covariance equal NumPy's `polyfit`, and its fit from the scatter
  equals SciPy's `linregress`, two independent least-squares codes.
- Its test p-values equal closed forms: exp(-chi2/2) for 2 degrees of
  freedom, and 1 - |t|/sqrt(2 + t^2) (Student's t with 2 degrees of
  freedom) for the curvature test on 5 points. In 3000 simulated
  measurements, the scatter of the fitted Kvco matches the reported
  uncertainty within 5 %. Curved points are refused.
- For the second-order filter, the sensitivities of the loop
  bandwidth and phase margin to the pump current and Kvco equal
  closed forms derived from |L| = 1 at the crossover, to 1 part in
  10^6. Scaling every capacitor and the pump current up by the same
  factor, and every resistor down by it, leaves the loop unchanged;
  the sensitivities obey the sum rule this implies, to 10^-6.
- In the fast loop of example 8, the gain margin moves exactly with
  the pump current (to 1 part in 10^9), because the loop gain at half
  the reference frequency is proportional to it. In a slow loop the
  per-cycle and averaged uncertainties agree within 0.2 %. A Monte
  Carlo run of 1000 draws agrees with the linear propagation within
  10 %, and the number of failed draws it reports equals a count made
  independently from the same random draws.

**Filter design and the third-order filter** (new in 0.6.0)

- `design_loop_filter` gives the same parts, to 1 part in 10^12, as
  a separate derivation in the test (the phase peak written in its
  half-angle form, and |L| = 1 solved on the textbook second-order
  impedance). On that impedance the designed loop has |L| = 1 and
  the target phase margin at the target bandwidth (to 10^-10
  degrees), with the phase at its peak there. `stability` reads the
  designed loop back to 1 part in 10^9 and 10^-9 degrees, for five
  designs from 1 kHz to 2.5 MHz and from 10 to 89 degrees.
- `third_order_impedance` equals the polynomial form found by nodal
  analysis (1 part in 10^11) and a direct solve of the three-node
  circuit (10^9), and with R3 = 0 it is the second-order filter with
  C1 + C3 to ground (10^12). For the loop of example 12, the margin
  from `stability` equals the polynomial form's phase at the
  crossover, and the poles of the closed loop (roots of its
  characteristic polynomial) all lie in the left half plane. For the
  refused loop, one pole lies in the right half plane.

**Reference spurs and the closed loop** (new in 0.7.0)

- `reference_spurs` is held against a separate time-domain
  calculation made in the test: the filter's circuit equations,
  stepped exactly over each piece of one reference period with a
  constant current, closed into a repeating solution, and its
  harmonics found by numerical integration. They agree to 10^-9 of
  the largest harmonic (10^-8 dB), for second- and third-order
  filters, with leakage, unequal pumps, reset delay and dead zone.
  For example 4's loop, five ways (leakage only, mismatch, dead zone
  with either edge first, and a reversed pump with negative Kvco), the
  locked timing offset equals the edge-by-edge simulator's to 1 part
  in 10^8, and the simulator's control voltage at the reference edge
  equals that time-domain solution to 10^-8 of the ripple. In the
  limit of very short pulses the ripple is the leakage current times
  the filter impedance at each harmonic (to 10^-9). With matched
  pumps and no leakage the spur is exactly zero.
- `closed_loop_response` matches the textbook second-order loop (a
  resistor in series with a capacitor) in closed form, derived in the
  test: the -3 dB frequency to 1 part in 10^12 and the peaking to
  10^-9 dB, for damping factors from 0.3 to 5; the frequency of the
  peak, which sits on a flat maximum, to 2 parts in 10^6. For the
  filters of examples 1 and 12 it agrees with a scan of a million
  points that uses a separate impedance formula.

**Faster code, same results** (new in 0.6.0 and 0.7.0)

- The 0.5.0 code is kept in the tests as the reference. The divider
  patterns and repeat lengths equal it exactly (whole numbers), the
  crossover of `stability` to 1 part in 10^12 and its phase margin to
  10^-9 degrees, and `simulate_sampled` to 10^-12 of the largest
  value.
- The 0.6.1 `sampled_margins` is kept in the tests as the reference
  for the 0.7.0 one: crossovers and spectral radius to 1 part in
  10^12, margins to 10^-9 degrees and dB, on 4 fixed and 25 random
  loops (on this machine the results were identical, on 300 loops).

**Third-order filter in the per-cycle and edge-by-edge models** (new
in 0.8.0)

- The per-cycle loop gain with an R3-C3 section equals the averaged
  loop gain built on `third_order_impedance` summed over all its
  aliases (the exact identity used for the second-order filter above)
  to 1 part in 10^10, for the slow loop of example 12 and a fast loop
  the averaged model refuses (observed: 1 part in 10^13). For the slow
  loop the margins agree with `stability` to 1 part in 10^6 in
  bandwidth and 10^-4 degrees (observed: 8 parts in 10^9 and
  5 x 10^-7 degrees).
- The margins pass the eigenvalue checks of the second-order filter:
  the rotated or scaled loop gain puts a pole on the unit circle at
  the matching frequency (to 10^-8), and in the fast loop the pump
  current times the gain margin is the current at which the loop
  becomes unstable (to 1 part in 10^9).
- At low bandwidth the poles of the per-cycle map are exp(s T) of the
  roots of the third-order characteristic polynomial, written in the
  test from the filter's node equations (to 10^-4 of each pole's
  distance from 1). `continuous_closed_loop_poles` with `r3`
  and `c3`, which builds its polynomial a different way, gives the
  same roots to rounding.
- The edge-by-edge simulator, run with the section, follows the
  per-cycle map cycle by cycle after a small nudge (to 1 part in 10^6
  in a slow loop, 10^5 in a fast one), and it settles or grows on the
  two sides of the stability limit the per-cycle model predicts.
- With a third-order MASH divider, `simulate_sampled(order=2)` with the
  section matches the edge-by-edge simulator more than 1000 times more
  closely than the linear model (two sections), and its pulse widths
  agree to 10^-15 s.
- With R3 close to zero the margins become those of the filter with
  C1 + C3 to ground.
- In a fast loop with a section, which 0.7.0's `reference_spurs`
  refused, the spurs equal the separate time-domain calculation in the
  tests (to 10^-9 of the largest harmonic); the locked offset equals
  the edge-by-edge simulator's to 1 part in 10^8, and the simulator's
  C3 voltage equals the time-domain one to 10^-8 of the ripple.
- `margin_uncertainty` with the section obeys the sum rule of the
  impedance scaling (to 10^-6), and its per-cycle and averaged
  answers agree in a slow loop (within 0.2 %).

**New in 0.9.0**

- `sampled_closed_loop_response` is held against a separate route to
  the per-cycle loop gain (the averaged gain summed over all its
  aliases, as above): there the response at the reported -3 dB point
  is -3 dB to 1 part in 10^9 and the peak value agrees to 10^-8 dB
  (observed: 10^-14 and 2 x 10^-13 dB), and the response 0.1 % to
  either side of the peak is lower. Two filters, with and without an
  R3-C3 section, slow and fast. In the time domain, a sine wave of
  divider phase at the -3 dB point and at the peak, run through the
  per-cycle simulation of the fast loop, comes out with exactly that
  gain (to 1 part in 10^9; observed 6 parts in 10^15). For the slow
  loop it agrees with the averaged `closed_loop_response` to
  1 part in 10^4 (observed 2.5 parts in 10^5).
- A third-order design, read back with `third_order_impedance` and
  `stability`, has the target bandwidth (to 1 part in 10^12) and phase
  margin (to 10^-10 degrees), with the phase at its peak there (slope
  by finite differences below 10^-7 rad per unit of ln f), for five
  designs from 1 kHz to 2.5 MHz. Its parts have the chosen C3/C1, and
  the poles found from the parts by the polynomial form have the
  chosen T3/T1. With both ratios near zero it becomes the second-order
  design (to 1 part in 10^5; observed 2 parts in 10^7).
- `lock_transient` with an R3-C3 section, for a small phase step,
  equals the matrix exponential of the linear four-state system
  written in the test from the node equations (to 10^-5 of the step;
  observed 1.8 x 10^-6), and it settles onto the closed-form phase
  offset and onto `N * f_ref`.
- `pulse_doublet_vector` with the section has a zero oscillator row,
  and e^{Mt} M B follows the impulse response of
  `third_order_impedance` found from its poles and residues (to 1 part
  in 10^8; observed 1.5 parts in 10^9).
- `margin_uncertainty` with `correlations`: Icp and Kvco enter the
  averaged loop only as their product, so their contributions are
  equal; with correlation +1 the uncertainty is twice one of them,
  with +1/2 it is sqrt(3) times one (both to 1 part in 10^12), and
  with -1 it is zero, while the Monte Carlo spread is the second-order
  value sqrt(2) u times one contribution (within 25 % for 200 draws;
  observed 3 %). The impedance-scaling rule above, written as
  correlations, cancels to first order. A 4000-draw correlated Monte
  Carlo agrees with the formula within 5 % (observed 0.5 % and 2 %).
  Without correlations every result is unchanged, bit for bit.
- Files with a decimal comma read back bit for bit, with a semicolon,
  tab or space between the columns.
- The log-log measurement plan: its weights match finite differences
  (to 1 part in 10^6) and add up to the integral itself (to 1 part in
  10^12), and its error bar agrees with 20000 simulated measurements
  within 4 % (observed 0.6 %). On a dense grid it equals the
  trapezoid plan to 1 part in 10^4 (observed 9 parts in 10^7).

**Fixes in this version**

- Each fix listed under 0.9.0 below has a test that fails with the
  old code and passes with the new.

## Corrections in earlier versions

**0.2.0 fixed a noise error in 0.1.0.** Version 0.1.0 multiplied the
delta-sigma divider noise by `N` squared in `synthesizer_psd`. That was
wrong. The divider noise formula already describes the error at the
oscillator, so it reaches the output through the loop alone, with no
factor of `N` squared. This agrees with eq. (3.7) of W. Rhee's
thesis (University of Illinois, 2001) and with the edge-by-edge
simulator. The error overstated delta-sigma noise by `N` squared (32 dB
at `N = 40`). The phase detector and charge pump floor does keep its
`N` squared. If you used 0.1.0 with a delta-sigma term, please re-run
that analysis.

**0.3.0 explained an effect that 0.2.0 only reported.** 0.2.0 noted
extra low-offset noise in the edge-by-edge simulator without a cause.
0.3.0 identifies the cause (example 7).

**0.3.1 fixed three problems found in a review of 0.3.0.**

- `dbc_to_psd` turned dBc/Hz into rad^2/Hz without the standard factor
  of 2, while the delta-sigma formula and the spur dBc values used it.
  Measured oscillator noise and noise floors were therefore counted
  3 dB too low next to the delta-sigma noise, and jitter computed from
  them came out too small by a factor of about 1.41 (example 2 printed
  7.65 ps before the fix and 10.82 ps after). If you converted measured
  dBc/Hz values with 0.3.0 or earlier, please re-run those results.
- The averaged-model functions accepted a negative Kvco and returned
  results for a loop with positive feedback (for example a phase
  margin above 180 degrees), and `lock_transient` returned an
  unlocked run for a falling tuning curve. Both are now refused with
  a pointer to the right tool.
- `rms_jitter` used a NumPy function that only exists from NumPy 2.0,
  although the package allows NumPy 1.22. It now works on both, and
  NumPy 1.22.0 with SciPy 1.8.0 is tested.

**0.4.0 fixed the lock settling time and tightened input checks.**

- `lock_transient` rounded its settling time up to the next output
  sample (by default 2000 samples over about 32 ms, so 15.9 us
  steps). Example 3 printed 31.8 us, exactly two samples; the settling
  time is 29.0 us. It is now found on the solver's continuous
  solution, whatever `n_eval` is. The transient itself (`t`, `phi_e`,
  `vc`, `locked`) is unchanged, bit for bit.
- `lock_transient` accepted a starting control voltage outside the
  measured tuning curve (holding the oscillator at the curve's edge
  while the filter voltage came back into range) and a negative
  capacitor (returning a meaningless run); `pfd_static_offset`
  returned NaN for a NaN input and raised a division-by-zero error for
  `f_ref_hz = 0`; `stability` scanned a reversed band and gave a
  misleading message. All are now refused with a clear message.

**0.5.0 fixed three silent errors and tightened input checks.**

- `simulate_pll` made the delta-sigma divider pattern only 8 entries
  longer than the number of reference cycles. A pull-in from above
  makes one extra divider edge per skipped cycle, so after more than
  8 skipped cycles the last divider edges silently used the integer
  ratio `N` instead of the pattern, and the end of the record (where
  you read the locked state) was pulled toward `N` times the
  reference. In a test run with 60 skipped cycles, the last 52 counts
  were wrong, and the control voltage ended at 0.4754 V instead of
  0.4998 V (the lock voltage is 0.5000 V). The pattern now grows as
  needed. Runs with 8 or fewer skipped cycles are unchanged, bit for
  bit.
- `simulate_pll` accepted an integer ratio so small that the pattern
  asked the divider for 0 or a negative number of oscillator cycles
  (for example `n_int=1` with a third-order MASH gave counts of -1 and
  reported 63 skipped cycles). This is now refused.
- `averages_for_jitter` could return one average too many. Asked for
  exactly the error bar that 8 averages give (here 1.888 %), it
  rounded 8 up to just above 8 and answered 9. It now returns the
  smallest number that meets the target, as documented.
- `simulate_pll` with `f_ref_hz` set to NaN never finished, and NaN
  pump currents, spectra or loop values gave NaN results or a NumPy
  error in several functions. These are now refused with a message
  that names the value.

**0.6.0 fixed a wrong stability verdict and three crashes or silent
NaNs.**

- `stability` reported the phase margin as 180 degrees plus the angle
  of the loop gain, an angle that NumPy gives between -180 and 180
  degrees. When the loop phase had passed -180 degrees, the angle
  wrapped around and the "margin" came out above 180 degrees, so an
  unstable loop was reported as stable. This cannot happen with the
  filters of `loop_filter_impedance`, whose phase stays above -180
  degrees, but it can with any other filter you pass, such as a
  third-order filter. In example 12's refused loop, 0.5.0 returned a
  phase margin of 336.85 degrees; the margin is -23.15 degrees, and
  the loop has a pole in the right half plane. The margin is now
  given between -180 and 180 degrees, as `sampled_margins` already
  did, and this loop is refused as unstable. No result for the
  filters of `loop_filter_impedance` changes.
- `simulate_pll` with reference timing noise (`ref_jitter_s`) of
  exactly `n_cycles + 1` entries, the length the check asks for,
  crashed with an IndexError at the end of the run. It read one entry
  past the last reference edge, which the run never uses. It now runs,
  and gives the same result, bit for bit, as with a longer array.
- `TuningFamily` accepted temperatures written as text (`"300"`, as
  read from a file header) and then failed with a KeyError when
  evaluated. They are now read as numbers. A temperature given twice
  is refused, and a NaN temperature, which returned NaN, is refused.
- `NoiseSpec.psd`, `simulate_sampled`, `synthesizer_psd` and
  `closed_loop_lines` returned NaN for a NaN input, and
  `continuous_closed_loop_poles` returned the poles of a filter with a
  negative capacitor. `sampled_margins` with `n_grid=1` refused with
  the misleading reason that the loop gain does not cross 1. All are
  now refused with a clear message.

**0.7.0 fixed a crash and tightened input checks.**

- `mash_line_spectrum` crashed with an OverflowError (under NumPy 2)
  for a modulus `den` of 2^63 or more, which the other divider
  functions accept. It now sums the phase in Python's whole numbers
  from `den` = 2^44 on, and gives exactly the same tones as the same
  fraction written with a small modulus (3/64 and 3 x 2^58 / 2^64,
  for example).
- `pump_polarity` was rounded toward zero to a whole number, so 1.5
  ran as +1 and -1.2 as -1 without a word, in `simulate_pll`,
  `simulate_sampled`, `sampled_margins`, `sampled_open_loop` and
  `margin_uncertainty`. Anything but +1 or -1 is now refused.
  `simulate_sampled(order=2.5)` ran as order 2 and is now refused.
  `simulate_pll` with zero or fewer cycles returned an empty run, and
  `simulate_sampled` returned empty arrays or NumPy's "negative
  dimensions" error; both now say that at least one cycle is needed.

**0.8.0 fixed three kinds of silent error in the inputs.**

- Whole numbers were cut toward zero without a word: `num`, `den`,
  `n_int`, the MASH order and the numbers of cycles of `simulate_pll`
  and `simulate_sampled`, the inputs of `mash_sequence`, `mash_period`
  and `mash_line_spectrum`, the order of `dsm_phase_psd`, and `n_avg`
  of `jitter_relative_sigma`. So `simulate_pll(..., n_int=40.5)` ran at
  N = 40 (2.000 GHz instead of 2.025 GHz at 50 MHz), `mash_sequence`
  with `num=3.7, den=64` gave the pattern of 3/64, `dsm_phase_psd` with
  order 2.5 gave the second-order spectrum, and `jitter_relative_sigma`
  with 2.5 averages gave the error bar of 2 averages (2.107 % for the
  spectrum of example 2, where its 1/sqrt(n) rule gives 1.885 % at
  2.5). A fraction is now refused. A whole number written as 40.0, as
  a NumPy integer or as text ("64") is accepted as before.
- `simulate_sampled` with a fraction `num` and `mash_order=0` (and no
  `n_int`) ignored `num` and returned an integer-N run with no divider
  phase at all (`psi` exactly 0). It now refuses, as `simulate_pll`
  did already.
- `TuningCurve.frequency` and `.kvco`, and so `TuningFamily`, returned
  NaN for a NaN control voltage. They now refuse it, as
  `NoiseSpec.psd` has refused a NaN offset since 0.6.0.

No result of a valid call changes.

**0.9.0 fixed a wrong stability verdict and more silent truncations.**

- `stability` read the loop phase at the crossover alone, modulo 360
  degrees. A loop whose phase had fallen past -360 degrees there was
  read as having a large positive margin. Example 20's loop (example
  1's filter with four extra poles at 8 kHz) was reported as stable
  with 171.14 degrees; the margin is -188.86 degrees, and the closed
  loop has poles in the right half plane. The phase is now followed
  along the frequency scan. Where the old reading was right the result
  is the same, bit for bit (checked on 57 random loops, second and
  third order).
- `n_grid` of `stability`, `closed_loop_response` and
  `sampled_margins`, `n_eval` of `lock_transient`, `n_mc` of
  `margin_uncertainty` and the `columns` of the file readers were cut
  toward zero without a word, as the inputs fixed in 0.8.0 were:
  `n_mc=2.9` ran 2 draws, and `columns=(0.7, 1.9)` read columns 0
  and 1. A fraction is now refused.
- The docstrings of `third_order_impedance` and `fracpll.filters` still
  said that the per-cycle and edge-by-edge models do not take the
  third-order filter, which they have done since 0.8.0.

No README example's output changes.

The full history is in [CHANGELOG.md](../CHANGELOG.md).
