# Tutorials

Three scripts in [`examples/`](../examples) go from data to a final result
with uncertainties. Each runs in a few seconds, uses only `fracpll`
(and NumPy), makes its "measured" data with a fixed random seed, and
prints the output shown here (a test checks that it still does).

**`examples/tutorial_design_and_margins.py`**: tuning points measured
around the lock voltage give Kvco with its uncertainty
(`fit_linear_vco`); `design_loop_filter` designs the filter for
100 kHz and 55 degrees; the parts are rounded to two digits and the
rounded loop is checked in both models; and `margin_uncertainty`
carries the pump current calibration, the Kvco uncertainty and the
part tolerances to the bandwidth and the phase margin.

```
Kvco = 50.06 +- 0.13 MHz/V (chi-square test p = 0.47)
designed: C1 = 399.8 pF, R2 = 1394 Ohm, C2 = 3.622 nF
rounded:  C1 = 400 pF, R2 = 1400 Ohm, C2 = 3.6 nF
rounded loop (averaged):  100.31 kHz, 54.90 degrees
rounded loop (per cycle): 100.32 kHz, 54.90 degrees, gain margin 66.0 dB
loop bandwidth 100.3 +- 1.8 kHz
phase margin 54.9 +- 0.6 degrees
largest share of the phase margin uncertainty: c_shunt
Monte Carlo (2000 draws): phase margin 95 % in [53.6, 56.1] degrees
```

**`examples/tutorial_jitter_from_trace.py`**: a third-order loop is
modeled; an output phase-noise trace, averaged 16 times on the
analyzer, is read from a CSV file (`read_noise_csv`); its RMS jitter
gets a standard uncertainty from the number of averages
(`jitter_relative_sigma`); it is compared with the model; and
`averages_for_jitter` plans the averages for a 0.5 % error bar. The
trace is synthetic: the model spectrum times the scatter of a reading
averaged 16 times.

```
loop: 39.68 kHz bandwidth, 52.1 degrees phase margin
read 400 points from 10 kHz to 10 MHz
measured jitter 10.98 +- 0.12 ps (16 averages)
model jitter    10.99 ps
difference      -0.1 standard uncertainties
averages for a 0.5 % error bar: 79 (gives 0.500 %)
```

**`examples/tutorial_reference_spurs.py`** (new in 0.7.0): repeated
bench readings of the UP and DN pump currents and of the leakage at
the control node are averaged to means with standard uncertainties; a
second-order filter is designed for 100 kHz and 55 degrees and
rounded; `reference_spurs` gives the spurs of the locked loop, with a
Monte Carlo uncertainty that draws each current from the distribution
JCGM 101:2008 (Table 1 and 6.4.9.2) gives the mean of a few readings
(a t-distribution with n - 1 degrees of freedom); an R3-C3 section
brings the 50 MHz spur below a -90 dBc limit; and
`closed_loop_response` shows what that section costs in phase margin,
closed-loop bandwidth and peaking.

```
UP current   199.95 +- 0.10 uA (8 readings)
DN current   195.98 +- 0.08 uA (8 readings)
leakage      1.861 +- 0.039 uA (12 readings)
filter: C1 = 640 pF, R2 = 870 Ohm, C2 = 5.8 nF
locked timing offset: 0.180 ns (reference leads)
second order: spur at 50 MHz -82.6 +- 0.2 dBc, at 100 MHz -94.7 +- 0.2 dBc
with R3 = 4.7 kOhm, C3 = 6.8 pF: spur at 50 MHz -102.7 +- 0.2 dBc
limit -90 dBc at 50 MHz: second order fails, third order passes
              phase margin  -3 dB bandwidth  peaking
second order  55.0 degrees  162.1 kHz        2.10 dB
third order   53.7 degrees  165.1 kHz        2.17 dB
```
