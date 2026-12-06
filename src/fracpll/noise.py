"""Closed-loop phase noise and jitter, from YOUR measured pieces.

The synthesizer output phase noise assembles three paths through the
loop transfers, as in the loop model of the GaN-on-SOI PLL study this
package is distilled from (the README gives the citation), except that
the delta-sigma term here carries no N^2 (see below):

    S_out(f) = |1/(1+L)|^2 S_vco(f)
             + |L/(1+L)|^2 ( N^2 S_inband(f) + S_dsm(f) ),

with S_vco the open-loop oscillator noise, S_inband the in-band
reference/PFD/CP floor referred to the phase-detector input (hence the
N^2), and S_dsm the MASH quantization noise of `fracpll.mash`, which is
ALREADY oscillator-referred (a divider count error is an oscillator
cycle) and so carries no N^2.  fracpll 0.1.0 multiplied S_dsm by N^2
as well -- a bug, found by the edge-level simulator of
`fracpll.eventsim`, whose measured fractional-N phase noise matches
this assembly and not the old one; the tests hold that comparison.  All PSDs in
this package are ONE-SIDED, in rad^2/Hz, and RMS jitter is

    sigma_t = sqrt( integral S_out df ) / (2 pi f0)      [seconds]

-- integrate once; the one/two-sided factor already lives in the PSDs.
Measured phase noise in dBc/Hz is L(f) = S_phi(f)/2 (IEEE Std 1139);
`dbc_to_psd` and `psd_to_dbc` convert with that factor of 2.

House rule: no oscillator noise numbers ship with this package.  A
`NoiseSpec` is built from YOUR measured (offset, dBc/Hz) points and a
mandatory literature-or-lab reference for where they came from; it
interpolates log-log between the points and REFUSES outside the
measured range rather than extrapolating a slope it was never shown.
`white_floor` is the one deliberate modeling shortcut -- a flat floor
from a single measured number -- and says so in its record.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from numpy.typing import ArrayLike

from .loop import error_transfer, lowpass_transfer

# np.trapezoid is NumPy >= 2.0; np.trapz is the same rule before that.
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

__all__ = ["NoiseSpec", "white_floor", "synthesizer_psd", "rms_jitter",
           "dbc_to_psd", "psd_to_dbc", "closed_loop_lines",
           "filter_phase_noise"]


def dbc_to_psd(dbc_per_hz: ArrayLike) -> np.ndarray:
    """dBc/Hz -> one-sided S_phi in rad^2/Hz.

    Uses the standard definition L(f) = S_phi(f)/2 (IEEE Std 1139),
    the same convention as `fracpll.mash` (W. Rhee's eq. 3.7 is printed
    as L(f) and `dsm_phase_psd` returns 2 L(f)) and as the dBc values
    of `mash_line_spectrum` / `closed_loop_lines`.  So S_phi = 2 x
    10^(L/10).  (fracpll 0.3.0 and earlier used S_phi = 10^(L/10) here,
    3 dB below the rest of the package.)
    """
    return 2.0 * 10.0 ** (np.asarray(dbc_per_hz, dtype=float) / 10.0)


def psd_to_dbc(s_phi: ArrayLike) -> np.ndarray:
    """One-sided S_phi (rad^2/Hz) -> dBc/Hz, L(f) = S_phi(f)/2."""
    s = np.asarray(s_phi, dtype=float)
    if np.any(s <= 0.0) or not np.all(np.isfinite(s)):
        raise ValueError("PSD values must be finite and positive")
    return 10.0 * np.log10(s / 2.0)


@dataclass(frozen=True)
class NoiseSpec:
    """Measured phase-noise points with provenance.

    f_offset_hz : measured offsets (Hz), strictly increasing, >= 2 pts.
    dbc_per_hz : measured single-sideband noise at those offsets.
    reference : where the numbers come from -- an instrument and date,
        or a citation.  Mandatory, >= 8 characters; this package does
        not ship uncited noise.
    """
    f_offset_hz: tuple
    dbc_per_hz: tuple
    reference: str
    label: str = ""
    _logf: np.ndarray = field(init=False, repr=False, compare=False,
                              default=None)
    _ldb: np.ndarray = field(init=False, repr=False, compare=False,
                             default=None)

    def __post_init__(self):
        f = np.asarray(self.f_offset_hz, dtype=float)
        d = np.asarray(self.dbc_per_hz, dtype=float)
        if not isinstance(self.reference, str) \
                or len(self.reference.strip()) < 8:
            raise ValueError("a NoiseSpec requires a real reference "
                             "(instrument+date or citation, >= 8 "
                             "characters); this package does not ship "
                             "uncited noise")
        if f.size < 2 or f.size != d.size:
            raise ValueError("need >= 2 (offset, dBc/Hz) points of "
                             "equal length")
        if not np.all(np.isfinite(f)) or np.any(f <= 0.0) \
                or np.any(np.diff(f) <= 0.0):
            raise ValueError("offsets must be finite, positive and "
                             "strictly increasing")
        if not np.all(np.isfinite(d)):
            raise ValueError("dBc/Hz values must be finite")
        object.__setattr__(self, "_logf", np.log10(f))
        object.__setattr__(self, "_ldb", d)

    def psd(self, f_hz: ArrayLike) -> np.ndarray:
        """One-sided S_phi (rad^2/Hz), log-log interpolated.

        Refuses outside the measured offset range: this spec was never
        shown a slope there, and will not invent one.
        """
        f = np.atleast_1d(np.asarray(f_hz, dtype=float))
        if not np.all(np.isfinite(f)):
            raise ValueError("offsets must be finite (a NaN offset used "
                             "to return a NaN PSD before 0.6.0)")
        lo, hi = 10.0 ** self._logf[0], 10.0 ** self._logf[-1]
        if np.any(f < lo * (1 - 1e-12)) or np.any(f > hi * (1 + 1e-12)):
            raise ValueError(
                f"offset outside the measured range [{lo:.4g}, "
                f"{hi:.4g}] Hz of this NoiseSpec ({self.reference}); "
                "measure there, or add points, instead of "
                "extrapolating")
        db = np.interp(np.log10(f), self._logf, self._ldb)
        return dbc_to_psd(db)

    def phase_variance(self, f_lo_hz: float, f_hi_hz: float) -> float:
        """Integrated phase noise (rad^2) of this spec from f_lo to f_hi.

        The exact integral of the spec's own interpolation (straight
        lines on log-log axes between the measured points), with no
        grid: each segment is a power law and is integrated in closed
        form.  RMS jitter follows as sqrt(variance) / (2 pi f0).  Like
        `psd`, it refuses limits outside the measured range.
        """
        lo, hi = float(f_lo_hz), float(f_hi_hz)
        if not (np.isfinite(lo) and np.isfinite(hi) and 0.0 < lo < hi):
            raise ValueError("need 0 < f_lo_hz < f_hi_hz")
        fm = 10.0 ** self._logf
        inner = fm[(fm > lo) & (fm < hi)]
        nodes = np.concatenate(([lo], inner, [hi]))
        return _loglog_integral(nodes, self.psd(nodes))


def white_floor(dbc_per_hz: float, reference: str, f_lo_hz: float = 1.0,
                f_hi_hz: float = 1e9) -> NoiseSpec:
    """A flat noise floor from one measured number.

    This is a deliberate modeling assumption (white over the band),
    recorded as such in the returned spec's label.
    """
    return NoiseSpec((float(f_lo_hz), float(f_hi_hz)),
                     (float(dbc_per_hz), float(dbc_per_hz)),
                     reference=reference,
                     label="white-floor assumption")


def filter_phase_noise(f_hz: ArrayLike, s_v: ArrayLike,
                       kvco_hz_per_v: float) -> np.ndarray:
    """Open-loop phase noise that a control-voltage noise s_v (V^2/Hz,
    one-sided; for example `loop_filter_noise(...)["s_v"]`) gives the
    oscillator (new in 0.10.0): S_phi = (Kvco / f)^2 s_v, since
    d phi/dt = 2 pi Kvco v. Pass it to `synthesizer_psd` as `s_filter`:
    inside the loop it is shaped by |1/(1 + L)|^2, like the oscillator's
    own noise (the pump is a current source and does not load the
    filter)."""
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    sv = np.atleast_1d(np.asarray(s_v, dtype=float))
    kv = float(kvco_hz_per_v)
    if not np.all(np.isfinite(f)) or np.any(f <= 0.0):
        raise ValueError("f_hz must be finite and positive")
    if sv.shape != f.shape or np.any(sv < 0.0) \
            or not np.all(np.isfinite(sv)):
        raise ValueError("s_v must be finite and >= 0 on the same grid")
    if not (np.isfinite(kv) and kv != 0.0):
        raise ValueError("kvco_hz_per_v must be finite and nonzero")
    return (kv / f) ** 2 * sv


def synthesizer_psd(f_hz: ArrayLike, lg: ArrayLike, n_div: float,
                    s_vco: ArrayLike | None = None,
                    s_inband: ArrayLike | None = None,
                    s_dsm: ArrayLike | None = None,
                    s_filter: ArrayLike | None = None
                    ) -> dict[str, np.ndarray]:
    """Assemble the output phase-noise PSD from its pieces.

    f_hz : offset grid (Hz).
    lg : open-loop gain L(j 2 pi f) on that grid (`fracpll.loop`).
    n_div : mean division ratio (multiplies the PFD-referred in-band
        floor by N^2; NOT applied to s_dsm).
    s_vco : open-loop oscillator PSD; s_inband : PFD-referred floor;
    s_dsm : oscillator-referred delta-sigma PSD, e.g. `dsm_phase_psd`.
    s_filter : (since 0.10.0) open-loop phase noise from the loop
        filter's resistors, `filter_phase_noise`; shaped like s_vco.
        One-sided rad^2/Hz arrays on the grid (None = path absent).

    Returns dict(s_out, s_vco_closed, s_inband_closed, s_dsm_closed,
    and since 0.10.0 s_filter_closed).
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    lg = np.asarray(lg, dtype=complex)
    if lg.shape != f.shape:
        raise ValueError("lg must be evaluated on the same grid as f")
    if not np.all(np.isfinite(lg)):
        raise ValueError("lg must be finite")
    nd = float(n_div)
    if not (np.isfinite(nd) and nd >= 1.0):
        raise ValueError(f"n_div must be finite and >= 1, got {n_div!r}")
    n2 = nd ** 2
    he2 = np.abs(error_transfer(lg)) ** 2
    hl2 = np.abs(lowpass_transfer(lg)) ** 2
    zero = np.zeros_like(f)
    v = zero if s_vco is None else np.asarray(s_vco, dtype=float)
    ib = zero if s_inband is None else np.asarray(s_inband, dtype=float)
    dq = zero if s_dsm is None else np.asarray(s_dsm, dtype=float)
    sf = zero if s_filter is None else np.asarray(s_filter, dtype=float)
    for name, arr in (("s_vco", v), ("s_inband", ib), ("s_dsm", dq),
                      ("s_filter", sf)):
        if arr.shape != f.shape or np.any(arr < 0.0) \
                or not np.all(np.isfinite(arr)):
            raise ValueError(f"{name} must be finite, >= 0, on the "
                             "same grid as f")
    out = {"s_vco_closed": he2 * v,
           "s_inband_closed": hl2 * n2 * ib,
           "s_dsm_closed": hl2 * dq,
           "s_filter_closed": he2 * sf}
    out["s_out"] = (out["s_vco_closed"] + out["s_inband_closed"]
                    + out["s_dsm_closed"])
    if s_filter is not None:
        out["s_out"] = out["s_out"] + out["s_filter_closed"]
    return out


def _loglog_integral(f, s):
    """Exact integral of the curve that joins (f_i, s_i) by straight
    lines on log-log axes (a power law s_i (f/f_i)^a_i per segment).

    Segment i gives s_i f_i L (e^x - 1)/x with L = ln(f_(i+1)/f_i),
    a_i = ln(s_(i+1)/s_i)/L and x = (a_i + 1) L; x -> 0 (a slope of
    exactly -1) is the limit s_i f_i L, and expm1 keeps it accurate
    near there.  Needs f > 0 and s > 0."""
    L = np.log(f[1:] / f[:-1])
    x = np.log((s[1:] * f[1:]) / (s[:-1] * f[:-1]))    # (a + 1) L
    small = np.abs(x) < 1e-12
    ratio = np.where(small, 1.0, np.expm1(x) / np.where(small, 1.0, x))
    return float(np.sum(s[:-1] * f[:-1] * L * ratio))


def rms_jitter(f_hz: ArrayLike, s_out: ArrayLike, f0_hz: float,
               method: str = "trapezoid") -> float:
    """RMS absolute jitter (s): sqrt(int S df) / (2 pi f0).

    One-sided convention -- the integral is taken ONCE.

    method : how the PSD is integrated between the grid points.
        "trapezoid" (the default, unchanged since 0.1.0) joins them by
        straight lines on linear axes.  It is accurate on a dense grid
        but overestimates a falling PSD given at a few points far
        apart (for example at decade offsets).  "loglog" joins them by
        straight lines on log-log axes -- a power law per segment, the
        same rule `NoiseSpec` interpolates with -- and integrates that
        exactly; it needs f > 0 and S > 0.  The tests hold the
        trapezoid against the closed forms for a flat and a 1/f^2 PSD,
        and "loglog" against the closed-form power-law integrals.
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    s = np.atleast_1d(np.asarray(s_out, dtype=float))
    f0 = float(f0_hz)
    if f.size < 2 or not np.all(np.isfinite(f)) \
            or np.any(np.diff(f) <= 0.0):
        raise ValueError("need a finite, strictly increasing offset grid "
                         "with >= 2 points")
    if s.shape != f.shape or np.any(s < 0.0) \
            or not np.all(np.isfinite(s)):
        raise ValueError("s_out must be finite and >= 0 on the same grid "
                         "as f")
    if not (np.isfinite(f0) and f0 > 0.0):
        raise ValueError("f0_hz must be finite and positive")
    if method == "trapezoid":
        var = _trapezoid(s, f)
    elif method == "loglog":
        if f[0] <= 0.0 or np.any(s <= 0.0) or not np.all(np.isfinite(s)):
            raise ValueError("method='loglog' needs positive offsets and "
                             "a positive, finite PSD at every point (a "
                             "power law cannot pass through zero)")
        var = _loglog_integral(f, s)
    else:
        raise ValueError("method must be 'trapezoid' or 'loglog'")
    return float(np.sqrt(var) / (2.0 * np.pi * f0))


def closed_loop_lines(f_hz: ArrayLike, line_rad2: ArrayLike,
                      lg: ArrayLike) -> dict[str, np.ndarray]:
    """Divider spur lines at the synthesizer output.

    f_hz, line_rad2 : line frequencies and one-sided powers from
        `fracpll.mash.mash_line_spectrum` (oscillator-referred).
    lg : open-loop gain L(j 2 pi f) evaluated AT those frequencies.

    Returns dict(line_rad2, sideband_dbc): each line times
    |L/(1+L)|^2, and its single-sideband level in dBc where the
    small-angle approximation holds (NaN elsewhere; see
    `fracpll.mash.mash_line_spectrum`).
    """
    f = np.atleast_1d(np.asarray(f_hz, dtype=float))
    p = np.atleast_1d(np.asarray(line_rad2, dtype=float))
    lg = np.asarray(lg, dtype=complex)
    if f.shape != p.shape or lg.shape != f.shape:
        raise ValueError("f_hz, line_rad2 and lg must share one grid")
    if not (np.all(np.isfinite(f)) and np.all(np.isfinite(p))
            and np.all(np.isfinite(lg))) or np.any(p < 0.0):
        raise ValueError("f_hz, lg and line_rad2 must be finite, and "
                         "line_rad2 >= 0")
    from .mash import _small_angle_dbc
    out = np.abs(lowpass_transfer(lg)) ** 2 * p
    return {"line_rad2": out, "sideband_dbc": _small_angle_dbc(out)}
