"""
Instantaneous diffusion: echo decay rate versus refocusing-pulse flip angle.

The refocusing pulse flips the neighbouring resonant spins as well, which
changes the dipolar field each spin feels and dephases the echo. The decay
rate grows linearly with the fraction of flipped spins:

    1/T2 = Gamma_ID * <sin^2(theta/2)> + Gamma_0

and the slope Gamma_ID is proportional to the resonant spin density.

References: K. M. Salikhov, S. A. Dzuba, A. M. Raitsimring, J. Magn. Reson. 42,
255 (1981); A. M. Tyryshkin et al., Nat. Mater. 11, 143 (2012).
"""

from typing import Callable, Sequence, Union

import matplotlib.pyplot as plt
import numpy as np
from scipy import constants
from scipy.integrate import trapezoid

from .fitting import RelaxationFitResult, fit_relaxation

# Fitted parameter holding the phase-memory time, and how to turn it into T2
_T2_FROM_MODEL = {
    "mono_exponential": ("T", False),
    "stretched_exponential": ("T", False),
    "gamma_gaussian_decay": ("Gamma0", True),  # T2 = 1 / Gamma0
}


def sin2_average(
    t_p: Union[float, np.ndarray],
    rabi_freq: float,
    line_shape: Union[Callable, np.ndarray],
    detuning: np.ndarray,
) -> np.ndarray:
    r"""Average of sin^2(theta/2) over the EPR line, for pulses of length t_p.

    A spin detuned by delta from the carrier nutates at
    :math:`\Omega_\mathrm{eff} = \sqrt{\Omega^2+\delta^2}` and is flipped with
    efficiency :math:`\Omega^2/(\Omega^2+\delta^2)`:

    .. math::

        \langle\sin^2(\theta/2)\rangle = \int g(\delta)\,
        \frac{\Omega^2}{\Omega^2+\delta^2}
        \sin^2(\pi t_p \Omega_\mathrm{eff})\, d\delta, \quad \int g = 1

    with Omega and delta as cyclic frequencies (Rabi angle theta = 2 pi Omega t_p).

    Parameters
    ----------
    t_p : float or np.ndarray
        Pulse length(s), e.g. in us.
    rabi_freq : float
        Rabi frequency Omega, in the inverse unit of t_p (MHz for us).
    line_shape : callable or np.ndarray
        Line shape g versus detuning. A function g(detuning) must be area
        normalised (epyr lineshapes are): spins in tails outside the grid then
        still count as not flipped. An array of values on `detuning` (e.g. a
        measured echo-detected field sweep converted to frequency) is
        normalised over the grid, so the grid must cover the whole line.
    detuning : np.ndarray
        Detuning grid, same unit as rabi_freq.

    Returns
    -------
    np.ndarray
        One value per pulse length, between 0 and 1.
    """
    delta = np.asarray(detuning, dtype=float)
    if callable(line_shape):
        g = line_shape(delta)
    else:
        g = np.asarray(line_shape, dtype=float) / trapezoid(line_shape, delta)
    efficiency = rabi_freq**2 / (rabi_freq**2 + delta**2)
    rabi_eff = np.sqrt(rabi_freq**2 + delta**2)
    t = np.atleast_1d(np.asarray(t_p, dtype=float))[:, None]
    flip = efficiency * np.sin(np.pi * t * rabi_eff) ** 2
    return trapezoid(flip * g, delta, axis=1)


def fit_decays_vs_pulse(
    t: np.ndarray,
    curves: Sequence[np.ndarray],
    t_p: np.ndarray,
    model: str,
    time_axis: str,
    initial_params: dict = None,
    plot: bool = False,
) -> dict:
    """Fit one echo decay per refocusing-pulse length and collect T2.

    Each curve is fitted with :func:`fit_relaxation`; each fit starts from the
    result of the previous one, since T2 changes smoothly with t_p.

    Parameters
    ----------
    t : np.ndarray
        Time axis shared by all curves.
    curves : sequence of np.ndarray
        Real echo decays, e.g. from echo_magnitude.
    t_p : np.ndarray
        Pulse length of each curve. Give it explicitly, or read it from the
        file axis when the 2D file stores it (``x[1]`` from eprload).
    model : str
        'mono_exponential', 'stretched_exponential' (T2 = T) or
        'gamma_gaussian_decay' (T2 = 1/Gamma0, exponential part only).
    time_axis : {'2tau', 'tau'}
        What `t` is. The decay is written exp(-2 tau / T2), so with
        time_axis='tau' the fitted constant is doubled. A wrong choice gives
        T2 off by a factor 2.
    initial_params : dict, optional
        Starting values for the first curve (see fit_relaxation).
    plot : bool, optional
        Show :func:`plot_decays_vs_pulse` (default False).

    Returns
    -------
    dict
        't_p', 'T2', 'T2_err' (arrays, same unit as t, NaN for failed fits)
        and 'fits' (list of RelaxationFitResult).
    """
    if time_axis not in ("2tau", "tau"):
        raise ValueError("time_axis must be '2tau' or 'tau'")
    name, inverse = _T2_FROM_MODEL[model]
    factor = 2.0 if time_axis == "tau" else 1.0

    fits, T2, T2_err = [], [], []
    guess = initial_params
    for curve in curves:
        fit = fit_relaxation(t, curve, model, initial_params=guess, plot=False)
        fits.append(fit)
        if not fit.success:
            T2.append(np.nan)
            T2_err.append(np.nan)
            continue
        guess = fit.parameters
        value, error = fit.parameters[name], fit.parameter_errors.get(name, np.nan)
        if inverse:
            value, error = 1 / value, error / value**2
        T2.append(factor * value)
        T2_err.append(factor * error)

    result = dict(
        t_p=np.asarray(t_p, dtype=float),
        T2=np.array(T2),
        T2_err=np.array(T2_err),
        fits=fits,
    )
    if plot:
        plot_decays_vs_pulse(t, curves, result)
    return result


def plot_decays_vs_pulse(t, curves, result, ncols: int = 6):
    """Grid of data and fit, one panel per pulse length. Returns the figure."""
    n_rows = int(np.ceil(len(curves) / ncols))
    fig, axes = plt.subplots(
        n_rows,
        ncols,
        sharex=True,
        sharey=True,
        squeeze=False,
        figsize=(2 * ncols, 1.6 * n_rows),
        constrained_layout=True,
    )
    axes = axes.ravel()
    for ax, curve, fit, tp in zip(axes, curves, result["fits"], result["t_p"]):
        ax.plot(t, curve, "o", ms=2, alpha=0.3)
        if fit.success:
            ax.plot(fit.t_fit, fit.fitted_curve, "k-")
        ax.text(
            0.95,
            0.95,
            f"$t_p$ = {tp:.3g}",
            ha="right",
            va="top",
            transform=ax.transAxes,
        )
    for ax in axes[len(curves) :]:
        ax.axis("off")
    return fig


def fit_instantaneous_diffusion(
    t_p: np.ndarray,
    T2: np.ndarray,
    T2_err: np.ndarray,
    rabi_freq: float,
    line_shape: Union[Callable, np.ndarray],
    detuning: np.ndarray,
    skip_first: int = 0,
    weighted: bool = True,
    plot: bool = False,
) -> RelaxationFitResult:
    """Fit 1/T2 = Gamma_ID * <sin^2(theta/2)> + Gamma_0 by weighted linear regression.

    Gamma_ID and Gamma_0 are decay rates in the inverse unit of T2 (s^-1 for T2
    in s), not angular frequencies. The matching homogeneous linewidths are
    Gamma/pi. Pass Gamma_ID in s^-1 to :func:`spin_density_from_id`.

    Parameters
    ----------
    t_p, T2, T2_err : np.ndarray
        Pulse lengths and T2 with 1-sigma errors (output of fit_decays_vs_pulse).
    rabi_freq, line_shape, detuning
        See :func:`sin2_average`; rabi_freq in the inverse unit of t_p.
    skip_first : int, optional
        Number of shortest pulses left out of the fit (default 0).
    weighted : bool, optional
        Weight by 1/err(1/T2)^2 and take the errors as absolute (default True).
        If False, unweighted fit with errors scaled by the residual scatter.
    plot : bool, optional
        Show :func:`plot_instantaneous_diffusion` (default False).

    Returns
    -------
    RelaxationFitResult
        parameters {'Gamma_ID', 'Gamma_0'}; t_fit holds <sin^2(theta/2)> of
        the fitted points, fitted_curve and residuals the rates 1/T2.
    """
    T2 = np.asarray(T2, dtype=float)
    rate = 1 / T2
    rate_err = np.asarray(T2_err, dtype=float) / T2**2
    x = sin2_average(t_p, rabi_freq, line_shape, detuning)

    used = (
        (np.arange(len(T2)) >= skip_first) & np.isfinite(rate) & np.isfinite(rate_err)
    )
    if weighted:
        coef, cov = np.polyfit(
            x[used], rate[used], 1, w=1 / rate_err[used], cov="unscaled"
        )
    else:
        coef, cov = np.polyfit(x[used], rate[used], 1, cov=True)
    fitted = np.polyval(coef, x[used])
    residuals = rate[used] - fitted
    s = rate_err[used] if weighted else 1.0
    dof = used.sum() - 2
    chi2 = np.sum((residuals / s) ** 2) / dof if dof > 0 else np.nan
    ss_tot = np.sum((rate[used] - rate[used].mean()) ** 2)
    errors = np.sqrt(np.diag(cov))
    result = RelaxationFitResult(
        "instantaneous_diffusion",
        {"Gamma_ID": float(coef[0]), "Gamma_0": float(coef[1])},
        {"Gamma_ID": float(errors[0]), "Gamma_0": float(errors[1])},
        fitted, residuals, 1 - np.sum(residuals**2) / ss_tot, chi2,
        True, "linear regression", cov, x[used],
    )  # fmt: skip
    if plot:
        plot_instantaneous_diffusion(x, rate, rate_err, result)
    return result


def plot_instantaneous_diffusion(x, rate, rate_err, result, ax=None):
    """Plot 1/T2 versus <sin^2(theta/2)> with the fitted line. Returns the figure."""
    if ax is None:
        fig, ax = plt.subplots(constrained_layout=True)
    ax.errorbar(x, rate, yerr=rate_err, marker="o", mfc="none", ls="", label="data")
    x_line = np.linspace(0, max(np.nanmax(x), 1e-12), 100)
    p = result.parameters
    ax.plot(x_line, p["Gamma_ID"] * x_line + p["Gamma_0"], label="linear fit")
    ax.set(xlabel=r"$\langle\sin^2(\theta/2)\rangle$", ylabel=r"$1/T_2$")
    ax.legend(loc="best")
    return ax.figure


def spin_density_from_id(slope: float, g: float) -> float:
    r"""Resonant spin density n (m^-3) from the instantaneous-diffusion slope.

    .. math::

        \frac{1}{T_\mathrm{ID}} = \frac{\pi \mu_0 g^2 \mu_B^2 n}{9\sqrt{3}\hbar}
        \langle\sin^2(\theta/2)\rangle

    (Salikhov et al. 1981; Tyryshkin et al., Nat. Mater. 11, 143 (2012)).

    Isotropic g assumed; for an anisotropic center use the effective g of the
    transition at the measuring field. n counts only the spins the pulse can
    flip: one hyperfine line, one site, one isotope. The total concentration
    is n divided by that fraction of the spins.

    Parameters
    ----------
    slope : float
        Gamma_ID from fit_instantaneous_diffusion, in s^-1.
    g : float
        g-factor of the excited transition.
    """
    mu_B = constants.physical_constants["Bohr magneton"][0]
    prefactor = (
        np.pi * constants.mu_0 * g**2 * mu_B**2 / (9 * np.sqrt(3) * constants.hbar)
    )
    return slope / prefactor


def concentration_ppm(n: float, site_density: float) -> float:
    """Concentration in ppm of the substituted sites: 1e6 * n / site_density.

    Both in m^-3. Example, Ca sites of CaWO4 (scheelite, 4 Ca per tetragonal
    cell, a = 5.2432 A, c = 11.3737 A): site_density = 4 / (a**2 * c)
    = 1.28e28 m^-3.
    """
    return 1e6 * n / site_density
