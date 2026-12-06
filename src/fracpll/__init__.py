"""fracpll: charge-pump fractional-N PLL design from measured pieces.

The loop, noise, delta-sigma, tuning-curve and lock machinery of a
(fractional-)N synthesizer, distilled from the loop model of the monolithic GaN-on-SOI
PLL study (T. M. Mahim, M. M. Rahman and N. Chowdhury; see the README
for the citation) into a NumPy/SciPy engine that runs on YOUR
measured tuning curves and noise numbers -- and refuses, with an
explanation, wherever its own model stops being trustworthy.  Where
the averaged model stops, version 0.2 goes on: an edge-accurate
event-driven simulator (`simulate_pll`), the exact sampled-data
stability map (`sampled_stability`), the exact tri-state-PFD static
offset (`pfd_static_offset`) and the exact MASH line spectrum
(`mash_line_spectrum`).  Version 0.4 adds the exact per-cycle loop
gain with phase and gain margins at any bandwidth
(`sampled_open_loop`, `sampled_margins`), exact log-log integration of
measured phase noise (`rms_jitter(method="loglog")`,
`NoiseSpec.phase_variance`), readers for measured data files
(`read_noise_csv`, `read_tuning_csv`), and a lock settling time that
no longer depends on the output sampling.  Version 0.5 adds a
straight-line Kvco fit of measured tuning points with its standard
uncertainty and a test of the line (`fit_linear_vco`), and the
propagation of measured input uncertainties (pump current, Kvco,
filter parts) to the loop bandwidth and margins
(`margin_uncertainty`).  Version 0.6 adds the design of a
second-order loop filter for a target bandwidth and phase margin
(`design_loop_filter`) and the third-order filter with an R3-C3
section (`third_order_impedance`) for the averaged model.  Version 0.7
adds the reference spurs of a locked integer-N loop from leakage, pump
mismatch, reset delay and dead zone (`reference_spurs`) and the
closed-loop -3 dB bandwidth and peaking (`closed_loop_response`).
Version 0.8 takes the third-order filter (an R3-C3 section, `r3` and
`c3`) into the per-cycle model, the edge-by-edge simulator,
`reference_spurs` and `margin_uncertainty`, and refuses whole-number
inputs given as fractions instead of cutting them.  Version 0.9 adds
the closed-loop bandwidth and peaking of the exact per-cycle loop
(`sampled_closed_loop_response`), the design of the third-order filter
(`design_loop_filter` with `t3_over_t1` and `c3_over_c1`), the R3-C3
section in `lock_transient` and `pulse_doublet_vector`, correlated
inputs in `margin_uncertainty`, files with a decimal comma, and a
measurement plan for the log-log jitter rule; `stability` now follows
the loop phase continuously, so a phase past -360 degrees is no longer
read as a margin.
"""

from .design import design_loop_filter
from .filters import (fourth_order_impedance, loop_filter_impedance,
                      loop_filter_noise, second_order_impedance,
                      third_order_impedance)
from .lock import lock_transient, static_offset
from .loop import (closed_loop_response, error_transfer,
                   lowpass_transfer, open_loop, stability)
from .eventsim import LinearVCO, SimResult, simulate_pll
from .mash import (MASH_RANGE, dsm_phase_psd, mash_line_spectrum,
                   mash_period, mash_sequence)
from .noise import (NoiseSpec, closed_loop_lines, dbc_to_psd,
                    filter_phase_noise, psd_to_dbc, rms_jitter,
                    synthesizer_psd, white_floor)
from .pfd import pfd_static_offset
from .sampled import (continuous_closed_loop_poles, pulse_doublet_vector,
                      sampled_closed_loop_response, sampled_loop_map,
                      sampled_margins, sampled_open_loop,
                      sampled_stability, simulate_sampled)
from .plan import averages_for_jitter, jitter_relative_sigma
from .readers import read_noise_csv, read_tuning_csv
from .spurs import reference_spurs
from .tuning import TuningCurve, TuningFamily, fit_linear_vco, fit_tuning
from .uncertainty import margin_uncertainty
from .optimize import optimize_bandwidth

__version__ = "0.10.0"

__all__ = [
    "loop_filter_impedance", "second_order_impedance",
    "third_order_impedance", "fourth_order_impedance",
    "loop_filter_noise", "filter_phase_noise", "optimize_bandwidth",
    "design_loop_filter",
    "open_loop", "error_transfer", "lowpass_transfer", "stability",
    "closed_loop_response", "reference_spurs",
    "mash_sequence", "dsm_phase_psd", "MASH_RANGE",
    "mash_period", "mash_line_spectrum",
    "NoiseSpec", "white_floor", "synthesizer_psd", "rms_jitter",
    "dbc_to_psd", "psd_to_dbc", "closed_loop_lines",
    "LinearVCO", "SimResult", "simulate_pll", "pfd_static_offset",
    "sampled_loop_map", "sampled_stability",
    "sampled_open_loop", "sampled_margins",
    "sampled_closed_loop_response",
    "continuous_closed_loop_poles", "simulate_sampled",
    "pulse_doublet_vector",
    "fit_tuning", "fit_linear_vco", "TuningCurve", "TuningFamily",
    "lock_transient", "static_offset",
    "jitter_relative_sigma", "averages_for_jitter",
    "read_noise_csv", "read_tuning_csv",
    "margin_uncertainty",
    "__version__",
]
