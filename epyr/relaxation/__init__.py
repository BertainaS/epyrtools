"""
EPyR Tools - Relaxation Fitting Module

Time-domain decay and recovery models for T1/T2 EPR relaxation measurements,
with a curve-fitting layer mirroring epyr.lineshapes.fitting.
"""

from .fitting import (
    RelaxationFitComparison,
    RelaxationFitResult,
    fit_multiple_decays,
    fit_relaxation,
)
from .instantaneous_diffusion import (
    concentration_ppm,
    fit_decays_vs_pulse,
    fit_instantaneous_diffusion,
    plot_decays_vs_pulse,
    plot_instantaneous_diffusion,
    sin2_average,
    spin_density_from_id,
)
from .models import (
    biexponential,
    gamma_gaussian_decay,
    inversion_recovery,
    mono_exponential,
    saturation_recovery,
    stretched_exponential,
)
from .spectral_diffusion import (
    StimulatedEchoFitResult,
    echo_magnitude,
    fit_stimulated_echo_2d,
    phase_correct,
    plot_selected_curves,
    plot_waterfall,
    results_table,
    stimulated_echo_sd,
)

__all__ = [
    "mono_exponential",
    "stretched_exponential",
    "biexponential",
    "inversion_recovery",
    "saturation_recovery",
    "gamma_gaussian_decay",
    "fit_relaxation",
    "fit_multiple_decays",
    "RelaxationFitResult",
    "RelaxationFitComparison",
    "stimulated_echo_sd",
    "fit_stimulated_echo_2d",
    "StimulatedEchoFitResult",
    "echo_magnitude",
    "phase_correct",
    "plot_waterfall",
    "plot_selected_curves",
    "results_table",
    "sin2_average",
    "fit_decays_vs_pulse",
    "plot_decays_vs_pulse",
    "fit_instantaneous_diffusion",
    "plot_instantaneous_diffusion",
    "spin_density_from_id",
    "concentration_ppm",
]
