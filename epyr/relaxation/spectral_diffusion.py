"""
Three-pulse stimulated echo with spectral diffusion (Mims model).

The stimulated echo is recorded as a 2D map S(Tw, tau): waiting time Tw between
the second and third pulse, and pulse spacing tau. Spectral diffusion broadens
the effective homogeneous width while the spins wait, so the decay versus tau
gets faster as Tw grows.

References: W. B. Mims, Phys. Rev. 168, 370 (1968);
T. Boettger, C. W. Thiel, Y. Sun, R. L. Cone, Phys. Rev. B 73, 075101 (2006).
"""

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

from ..baseline import baseline_polynomial_1d
from .fitting import RelaxationFitResult

PARAM_NAMES = ["A", "C", "T1", "Gamma0", "GammaSD", "R"]


@dataclass
class StimulatedEchoFitResult(RelaxationFitResult):
    """RelaxationFitResult for a 2D fit, with the axes and data kept for plotting.

    ``fitted_curve``, ``residuals`` and ``y_data`` have shape (len(Tw), len(tau)).
    """

    Tw: Optional[np.ndarray] = None
    tau: Optional[np.ndarray] = None
    y_data: Optional[np.ndarray] = None


def stimulated_echo_sd(Tw, tau, A, C, T1, Gamma0, GammaSD, R):
    r"""Compute the stimulated-echo amplitude with spectral diffusion.

    .. math::

        S = C + A \exp[-T_w/T_1 - 2\pi\tau\Gamma_\mathrm{eff}], \quad
        \Gamma_\mathrm{eff} = \Gamma_0
        + \tfrac{1}{2}\Gamma_\mathrm{SD}(R\tau + 1 - e^{-R T_w})

    Tw, tau and T1 share one time unit; Gamma0, GammaSD (linewidths, cycles per
    time unit, Hz if times are in s) and R (rate) are in the inverse unit.
    Tw and tau broadcast against each other.
    """
    Gamma_eff = Gamma0 + 0.5 * GammaSD * (R * tau + 1.0 - np.exp(-R * Tw))
    return C + A * np.exp(-Tw / T1 - 2.0 * np.pi * tau * Gamma_eff)


def _initial_guess(Tw, tau, Y):
    """Order-of-magnitude starting values from the axis spans and the first Tw row."""
    # Decay along tau at the shortest Tw gives Gamma_eff ~ Gamma0
    first_row = np.abs(Y[0, :])
    keep = first_row > 0.05 * first_row.max()
    if keep.sum() >= 2:
        slope = np.polyfit(tau[keep], np.log(first_row[keep]), 1)[0]
        Gamma0 = max(-slope / (2 * np.pi), 1.0 / (2 * np.pi * np.ptp(tau)))
    else:
        Gamma0 = 1.0 / (2 * np.pi * np.ptp(tau))
    Tw_span = float(np.max(Tw))
    return {
        "A": float(np.nanmax(np.abs(Y))),
        "C": 0.0,
        "T1": Tw_span / 5,
        "Gamma0": Gamma0,
        "GammaSD": 10 * Gamma0,
        "R": 5.0 / Tw_span,
    }


def fit_stimulated_echo_2d(
    Tw: np.ndarray,
    tau: np.ndarray,
    Y: np.ndarray,
    sigma: Optional[np.ndarray] = None,
    initial_params: Optional[Dict[str, float]] = None,
    bounds: Optional[Dict[str, Tuple[float, float]]] = None,
    fixed: Optional[Dict[str, float]] = None,
    plot: bool = False,
    **fit_kwargs,
) -> StimulatedEchoFitResult:
    """Fit a 2D stimulated-echo map with the Mims spectral-diffusion model.

    See :func:`stimulated_echo_sd` for the equation. Units are the caller's:
    with Tw and tau in s, T1 comes out in s, Gamma0 and GammaSD in Hz, R in s^-1.

    Parameters
    ----------
    Tw : np.ndarray
        Waiting times, shape (n_Tw,).
    tau : np.ndarray
        Pulse spacings, same unit as Tw, shape (n_tau,).
    Y : np.ndarray
        Echo amplitude (real), Y[i, j] = S(Tw[i], tau[j]). NaN points are ignored.
    sigma : np.ndarray or float, optional
        Noise on each point (scalar or Y's shape). Weights the fit and the
        reduced chi2. Errors are scaled by the reduced chi2 either way.
    initial_params : dict, optional
        Starting values for A, C, T1, Gamma0, GammaSD, R; missing ones are
        estimated from the axis spans and the first Tw row.
    bounds : dict, optional
        {name: (lower, upper)}. Default: C free, all others >= 0.
    fixed : dict, optional
        {name: value} held constant, e.g. {"C": 0} after baseline removal.
    plot : bool, optional
        Show :func:`plot_waterfall` (default False).
    **fit_kwargs
        Passed to scipy.optimize.curve_fit (e.g. max_nfev).

    Returns
    -------
    StimulatedEchoFitResult
        parameters, parameter_errors (1 sigma, 0 for fixed ones), fitted_curve,
        residuals, chi_squared (reduced, weighted by sigma), success.
    """
    Tw = np.asarray(Tw, dtype=float)
    tau = np.asarray(tau, dtype=float)
    Y = np.asarray(Y, dtype=float)
    fixed = dict(fixed or {})
    p0 = _initial_guess(Tw, tau, Y)
    p0.update(initial_params or {})
    p0.update(fixed)
    limits = {name: (0.0, np.inf) for name in PARAM_NAMES}
    limits["C"] = (-np.inf, np.inf)
    limits.update(bounds or {})
    free = [name for name in PARAM_NAMES if name not in fixed]

    Tw_grid, tau_grid = np.meshgrid(Tw, tau, indexing="ij")
    s = np.broadcast_to(1.0 if sigma is None else sigma, Y.shape)
    ok = np.isfinite(Y)

    def model(xy, *values):
        p = dict(fixed, **dict(zip(free, values)))
        return stimulated_echo_sd(xy[0], xy[1], **p)

    xy = (Tw_grid[ok], tau_grid[ok])
    try:
        popt, pcov = curve_fit(
            model,
            xy,
            Y[ok],
            p0=[p0[n] for n in free],
            sigma=s[ok],
            bounds=([limits[n][0] for n in free], [limits[n][1] for n in free]),
            x_scale="jac",
            **fit_kwargs,
        )
    except (RuntimeError, ValueError) as error:
        return StimulatedEchoFitResult(
            "stimulated_echo_sd", {}, {}, None, None, np.nan, np.nan,
            False, str(error), Tw=Tw, tau=tau, y_data=Y,
        )  # fmt: skip

    params = dict(fixed, **dict(zip(free, popt)))
    errors = {n: 0.0 for n in fixed}
    errors.update(dict(zip(free, np.sqrt(np.diag(pcov)))))
    result = _evaluate_fit(Tw, tau, Y, s, params, errors, pcov)
    if plot:
        plot_waterfall(result)
    return result


def _evaluate_fit(Tw, tau, Y, s, params, errors, pcov):
    """Model map, residuals, reduced chi2 (weighted by s) and R2 of a converged fit."""
    params = {n: float(params[n]) for n in PARAM_NAMES}
    Tw_grid, tau_grid = np.meshgrid(Tw, tau, indexing="ij")
    fitted = stimulated_echo_sd(Tw_grid, tau_grid, **params)
    residuals = Y - fitted
    ok = np.isfinite(Y)
    dof = ok.sum() - len(pcov)
    chi2 = np.sum((residuals[ok] / s[ok]) ** 2) / dof if dof > 0 else np.nan
    r2 = 1 - np.sum(residuals[ok] ** 2) / np.sum((Y[ok] - Y[ok].mean()) ** 2)
    return StimulatedEchoFitResult(
        "stimulated_echo_sd", params, errors, fitted, residuals, r2, chi2,
        True, "converged", pcov, Tw=Tw, tau=tau, y_data=Y,
    )  # fmt: skip


def echo_magnitude(
    t: np.ndarray,
    Y: np.ndarray,
    baseline_order: int = 0,
    exclude_ratio: Optional[Tuple[float, float]] = None,
    manual_regions: Optional[List[Tuple[float, float]]] = None,
    axis: int = -1,
) -> np.ndarray:
    """Remove a polynomial baseline from Re and Im separately, then take |Y|.

    The baseline is fitted along `axis` (the time axis `t`) on the points left
    outside the signal region, given by `exclude_ratio` (fractions of the
    points, e.g. (0, 0.95): the last 5 % are baseline) or `manual_regions`
    ((t_low, t_high) intervals excluded from the fit). With neither, no
    baseline is removed and only the magnitude is returned.

    The magnitude is biased upward at low signal-to-noise: with Gaussian noise
    of standard deviation s on each quadrature, |Y| follows a Rice
    distribution whose mean tends to s*sqrt(pi/2), not 0, where the echo has
    decayed. A fit then sees a false offset and a slower tail. When the echo
    phase is stable, :func:`phase_correct` keeps the noise centered on zero.

    Parameters
    ----------
    t : np.ndarray
        Time axis along `axis`, any unit.
    Y : np.ndarray
        Complex echo data, 1D or 2D.
    baseline_order : int, optional
        Polynomial order of the baseline (default 0: constant offset).
    exclude_ratio, manual_regions : optional
        Signal region, excluded from the baseline fit (see above).
    axis : int, optional
        Axis of Y along which `t` runs (default -1).

    Returns
    -------
    np.ndarray
        |Y| after baseline removal, float, same shape as Y.
    """
    Y = np.moveaxis(np.atleast_1d(np.asarray(Y, dtype=complex)), axis, -1)
    if exclude_ratio is None and manual_regions is None:
        return np.moveaxis(np.abs(Y), -1, axis)

    out = np.zeros(Y.shape, dtype=float)
    for index in np.ndindex(Y.shape[:-1]):
        parts = []
        for part in (Y[index].real, Y[index].imag):
            corrected, _ = baseline_polynomial_1d(
                t,
                part,
                None,
                order=baseline_order,
                exclude_center=False,
                exclude_ratio=exclude_ratio,
                manual_regions=manual_regions,
            )
            parts.append(corrected)
        out[index] = np.hypot(parts[0], parts[1])
    return np.moveaxis(out, -1, axis)


def phase_correct(Y: np.ndarray) -> np.ndarray:
    """Rotate complex echo data onto the real axis and return the real part.

    One global phase, chosen so that the sum of all points is real and
    positive: points with large signal dominate the phase estimate. Unlike the
    magnitude, the real part keeps zero-mean noise (no Rice bias), but it
    assumes the echo phase does not drift across the data set.
    """
    Y = np.asarray(Y, dtype=complex)
    phase = np.angle(np.nansum(Y))
    return (Y * np.exp(-1j * phase)).real


def plot_waterfall(result: StimulatedEchoFitResult, ax=None, time_unit: str = ""):
    """Plot data, fit and residuals versus Tw, one offset curve per tau.

    `ax` : sequence of three Axes, or None to create a figure. Returns the figure.
    """
    if ax is None:
        fig, ax = plt.subplots(1, 3, figsize=(12, 4), constrained_layout=True)
    fig = ax[0].figure
    Y, fit, res = result.y_data, result.fitted_curve, result.residuals
    n_tau = len(result.tau)
    step = 0.2 * (np.nanmax(Y) - np.nanmin(Y))
    step_res = 0.12 * (np.nanmax(res) - np.nanmin(res))
    colors = plt.colormaps["viridis"](np.linspace(0.05, 0.95, n_tau))
    for j in range(n_tau):
        ax[0].plot(result.Tw, Y[:, j] + j * step, color=colors[j], lw=0.7)
        ax[1].plot(result.Tw, fit[:, j] + j * step, color=colors[j], lw=1.2)
        ax[2].plot(result.Tw, res[:, j] + j * step_res, color=colors[j], lw=0.7)
    unit = f" ({time_unit})" if time_unit else ""
    for a, name in zip(ax, ["Data", "Fit", "Residuals"]):
        a.set(title=name, xlabel=f"$T_w${unit}", ylabel="Signal (offset per tau)")
        a.grid(alpha=0.25)
    return fig


def plot_selected_curves(
    result: StimulatedEchoFitResult, n: int = 5, ax=None, time_unit: str = ""
):
    """Plot n curves (data as dots, fit as lines) versus Tw on a log axis.

    The n tau values are spread evenly over the tau axis. Returns the figure.
    """
    if ax is None:
        fig, ax = plt.subplots(constrained_layout=True)
    picks = np.linspace(0, len(result.tau) - 1, min(n, len(result.tau)), dtype=int)
    colors = plt.colormaps["viridis"](np.linspace(0.1, 0.9, len(picks)))
    for color, j in zip(colors, picks):
        label = f"tau = {result.tau[j]:.3g} {time_unit}"
        ax.semilogy(
            result.Tw,
            result.y_data[:, j],
            "o",
            ms=2,
            color=color,
            alpha=0.55,
            label=label,
        )
        ax.semilogy(result.Tw, result.fitted_curve[:, j], "-", color=color)
    unit = f" ({time_unit})" if time_unit else ""
    ax.set(xlabel=f"$T_w${unit}", ylabel="Signal")
    ax.grid(alpha=0.3, which="both")
    ax.legend(loc="best")
    return ax.figure


def results_table(
    results: Sequence[RelaxationFitResult], labels: Sequence[str]
) -> pd.DataFrame:
    """One row per fit: label, success, reduced chi2, each parameter and its error."""
    rows = []
    for result, label in zip(results, labels):
        row = {
            "label": label,
            "success": result.success,
            "chi2_red": result.chi_squared,
        }
        for name, value in result.parameters.items():
            row[name] = value
            row[name + "_err"] = result.parameter_errors.get(name, np.nan)
        rows.append(row)
    return pd.DataFrame(rows)
