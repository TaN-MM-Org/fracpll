# fracpll

[![PyPI](https://img.shields.io/pypi/v/fracpll.svg)](https://pypi.org/project/fracpll/) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.22829473-blue)](https://doi.org/10.5281/zenodo.22829473) [![tests](https://github.com/TaN-MM-Org/fracpll/actions/workflows/ci.yml/badge.svg)](https://github.com/TaN-MM-Org/fracpll/actions)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

`fracpll` is a Python package for designing and checking a
**fractional-N frequency synthesizer**: the circuit that turns one clean
reference frequency into a precise, adjustable output frequency (for
example 50 MHz in, 2.005 GHz out, a ratio of 40.1). It works from the
numbers you have measured or designed (your oscillator's tuning curve,
your noise measurements, your pump current, your filter parts) and
answers the questions every design has to answer:

- Is the loop stable, and with how much safety margin?
- Which filter parts (second, third or fourth order) give the loop
  bandwidth and phase margin I want, and which bandwidth gives the
  least jitter?
- How much noise does the output have, including the thermal noise of
  the filter's own resistors, and how much timing jitter does that
  give?
- Will the loop lock from a cold start, how fast, and how large a
  steady timing offset does leakage leave once it is locked?
- What unwanted tones (spurs) does the fractional divider create?
- How long must the measurement instrument average before the jitter
  number is trustworthy?
- How well are the loop bandwidth and the margins known, given how
  well the pump current, Kvco and the filter parts are known, also
  when some of them are correlated?
- Once locked, how strong are the tones at the reference frequency
  (reference spurs) that leakage and unequal pump currents create?
- What closed-loop bandwidth and peaking will a jitter-transfer
  measurement show, at any loop speed?

It also reads your measured noise traces and tuning curves straight
from text files (CSV and similar, with a decimal point or a decimal
comma), and fits a straight-line Kvco to
measured tuning points with its uncertainty. Three worked tutorials go
from data to a final result with error bars (see [Tutorials](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/tutorials.md)).

The main results are checked by automated tests against independent
calculations (see [How the results are checked](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/checks.md)).
One exception is stated there: the lock settling time is an estimate.
When a question falls outside what a model can answer reliably, the
package stops with an error message that says why and what to use
instead, rather than returning a number that looks fine but is not.

## Install

```
pip install fracpll
```

It needs Python 3.9 or newer, NumPy 1.22 or newer and SciPy 1.8 or
newer, and nothing else. Units are SI: hertz, volts, amperes, ohms,
farads, seconds. Phases come on three scales:

Units and conventions are listed in [the guide](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/guide.md).

## A first look

**1. Is the loop stable?**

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

More in [the examples](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/examples.md).

## Where to read on

- [Examples](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/examples.md): 20 short examples, each with the output it prints.
- [Tutorials](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/tutorials.md): complete analyses, from data to a result with error bars.
- [Words, units and conventions](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/guide.md): the terms used here, explained in plain words, and every unit and sign convention.
- [What is in the package](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/reference.md): every function, grouped by task.
- [How the results are checked](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/checks.md): what each test compares with and how closely, and the mistakes fixed in earlier versions.
- [Limits](https://github.com/TaN-MM-Org/fracpll/blob/main/docs/limits.md): when the package refuses an input and why, and what it deliberately does not do.
- [CHANGELOG](https://github.com/TaN-MM-Org/fracpll/blob/main/CHANGELOG.md): what changed in each version.

## Where it comes from

The methods were first written for the loop model of a study of a
single-chip GaN-on-SOI fractional-N PLL in which every block is built
from enhancement-mode GaN transistors:

> T. M. Mahim, M. M. Rahman and N. Chowdhury, "Device-physics design
> rules for wide-temperature enhancement-mode gallium nitride
> integrated circuits, revealed by transistor-anchored machine
> learning", manuscript under review (2026). Code and circuit-level
> results: [doi:10.5281/zenodo.23284701](https://doi.org/10.5281/zenodo.23284701).

In that study the oscillator's tuning curves come from transistor-level
simulation, not from a formula. fracpll likewise works from the
tuning curves and noise numbers you give it. The parts that apply to
any technology that uses a charge-pump loop (CMOS, SiGe, GaN, or board
level) are here. The study's machine-learning and optimization parts
stay with the study, and its foundry design-kit files are licensed
material that is not included. One term differs from the study's loop
model: here the delta-sigma noise carries no N^2 factor, because it is
already referred to the oscillator (see `fracpll.noise`).

## Citing, support and license

If `fracpll` helps your work, please cite it with the concept DOI
[10.5281/zenodo.22829473](https://doi.org/10.5281/zenodo.22829473),
which always points to the latest release; each release also has its
own DOI on Zenodo. [CITATION.cff](CITATION.cff) has the details. If
your work is about the GaN circuit itself, please also cite the study
above.

Written and maintained by Tanvir Mahmud Mahim (Department of
Electrical and Electronic Engineering, BRAC University), who reviews
every change and decides on scope and releases. Questions and bug
reports are welcome in the
[issue tracker](https://github.com/TaN-MM-Org/fracpll/issues). A
docstring that leaves a unit or convention unclear counts as a
documentation bug. Changes that touch the physics come with a test,
and claims come with a source; see [CONTRIBUTING.md](CONTRIBUTING.md).
Until version 1.0 the programming interface may still change between
minor versions; any such change is listed in the release notes.

Licensed under Apache-2.0.
