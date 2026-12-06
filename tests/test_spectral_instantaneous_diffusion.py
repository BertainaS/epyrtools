"""Tests for stimulated-echo (spectral diffusion) and instantaneous-diffusion tools."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np
import pytest

from epyr.relaxation import (
    concentration_ppm,
    echo_magnitude,
    fit_decays_vs_pulse,
    fit_instantaneous_diffusion,
    fit_stimulated_echo_2d,
    phase_correct,
    plot_selected_curves,
    plot_waterfall,
    results_table,
    sin2_average,
    spin_density_from_id,
    stimulated_echo_sd,
    stretched_exponential,
)

# CaWO4 Ca sites: 4 per tetragonal cell, a = 5.2432 A, c = 11.3737 A
CA_DENSITY = 4 / (5.2432e-10**2 * 11.3737e-10)
LOCAL = Path(__file__).resolve().parent.parent / "local"
TRUE_3P = dict(A=1.0, C=0.0, T1=1e-3, Gamma0=4e3, GammaSD=3e4, R=5e3)


def synthetic_3p(noise=0.005, seed=0):
    Tw = np.linspace(1e-6, 5e-3, 300)  # s
    tau = np.linspace(1e-6, 20e-6, 15)  # s
    Tw_grid, tau_grid = np.meshgrid(Tw, tau, indexing="ij")
    Y = stimulated_echo_sd(Tw_grid, tau_grid, **TRUE_3P)
    Y = Y + np.random.default_rng(seed).normal(0, noise, Y.shape)
    return Tw, tau, Y


@pytest.mark.smoke
class TestStimulatedEcho:
    def test_recovers_known_parameters_within_2_sigma(self):
        Tw, tau, Y = synthetic_3p()
        r = fit_stimulated_echo_2d(Tw, tau, Y, sigma=0.005, fixed={"C": 0.0})
        assert r.success
        assert r.fitted_curve.shape == Y.shape
        assert r.chi_squared == pytest.approx(1.0, abs=0.1)
        for name in ["A", "T1", "Gamma0", "GammaSD", "R"]:
            err = r.parameter_errors[name]
            assert abs(r.parameters[name] - TRUE_3P[name]) < 2 * err, name
        assert r.parameters["C"] == 0.0 and r.parameter_errors["C"] == 0.0

    def test_free_offset(self):
        Tw, tau, Y = synthetic_3p()
        r = fit_stimulated_echo_2d(Tw, tau, Y + 0.05, sigma=0.005)
        assert abs(r.parameters["C"] - 0.05) < 2 * r.parameter_errors["C"]

    def test_plots_and_table(self):
        Tw, tau, Y = synthetic_3p()
        r = fit_stimulated_echo_2d(Tw, tau, Y, fixed={"C": 0.0}, plot=True)
        assert plot_selected_curves(r, n=3) is not None
        assert plot_waterfall(r, time_unit="s") is not None
        table = results_table([r, r], ["a", "b"])
        assert list(table["label"]) == ["a", "b"]
        assert "GammaSD_err" in table.columns


@pytest.mark.smoke
class TestEchoMagnitude:
    def test_removes_complex_offset_before_magnitude(self):
        t = np.linspace(0, 10, 500)
        echo = np.exp(-t / 0.5)  # fully decayed in the last 20 %
        Y = np.vstack([echo * np.exp(1j * 0.7) + (0.1 - 0.2j)] * 3)
        out = echo_magnitude(t, Y, exclude_ratio=(0, 0.8))
        assert out.shape == Y.shape
        assert np.allclose(out, echo, atol=1e-3)

    def test_axis_and_no_baseline(self):
        t = np.linspace(0, 10, 200)
        Y = np.exp(-t / 2)[:, None] * np.ones((1, 4)) * 1j
        assert np.allclose(echo_magnitude(t, Y, axis=0), np.abs(Y))

    def test_phase_correct(self):
        signal = np.exp(-np.linspace(0, 5, 100))
        assert np.allclose(phase_correct(signal * np.exp(1j * 2.0)), signal)


def lorentzian_area_1(delta, hwhm=0.5):
    return hwhm / np.pi / (delta**2 + hwhm**2)


@pytest.mark.smoke
class TestInstantaneousDiffusion:
    def test_sin2_narrow_line_is_on_resonance_value(self):
        t_p = np.array([0.01, 0.025, 0.05])  # us
        detuning = np.linspace(-0.1, 0.1, 2001)  # MHz, line much narrower than Rabi
        values = sin2_average(t_p, 10.0, np.ones_like(detuning), detuning)
        assert np.allclose(values, np.sin(np.pi * 10.0 * t_p) ** 2, atol=1e-4)

    def test_sin2_function_and_array_agree(self):
        detuning = np.linspace(-200, 200, 40001)  # MHz
        f = sin2_average(0.05, 10.0, lorentzian_area_1, detuning)
        a = sin2_average(0.05, 10.0, lorentzian_area_1(detuning), detuning)
        assert f == pytest.approx(a, rel=1e-2)

    def test_fit_decays_time_axis_factor_2(self):
        t = np.linspace(0, 50, 300)
        curves = [stretched_exponential(t, 1.0, T, 1.2) for T in (10.0, 12.0)]
        r2 = fit_decays_vs_pulse(t, curves, [1, 2], "stretched_exponential", "2tau")
        r1 = fit_decays_vs_pulse(t, curves, [1, 2], "stretched_exponential", "tau")
        assert np.allclose(r2["T2"], [10.0, 12.0], rtol=1e-4)
        assert np.allclose(r1["T2"], 2 * r2["T2"])
        with pytest.raises(ValueError):
            fit_decays_vs_pulse(t, curves, [1, 2], "stretched_exponential", "2t")

    def test_linear_fit_recovers_slope(self):
        detuning = np.linspace(-200, 200, 40001)
        t_p = np.linspace(0.005, 0.05, 10)
        x = sin2_average(t_p, 10.0, lorentzian_area_1, detuning)
        rate = 2e4 * x + 3e3  # s^-1
        rng = np.random.default_rng(1)
        T2_err = 0.01 / rate
        T2 = 1 / rate + rng.normal(0, 1, rate.size) * T2_err
        r = fit_instantaneous_diffusion(
            t_p, T2, T2_err, 10.0, lorentzian_area_1, detuning, plot=True
        )
        assert abs(r.parameters["Gamma_ID"] - 2e4) < 2 * r.parameter_errors["Gamma_ID"]
        assert abs(r.parameters["Gamma_0"] - 3e3) < 2 * r.parameter_errors["Gamma_0"]

    def test_concentration_matches_reference(self):
        # 100 ppm Na Yb:CaWO4, 20 ns exp x Gauss: 19.12 kHz, g = 1.05 -> 6.56 ppm
        n = spin_density_from_id(19.12e3, 1.05)
        assert concentration_ppm(n, CA_DENSITY) == pytest.approx(6.56, abs=0.01)


FILE_3P = (
    LOCAL / "2025_10_15_171YbCaWO4_100ppm_5p6K_6624G_160ns160ns160ns_3p_singleS.DTA"
)
FILE_ID = LOCAL / "2025_10_14_171YbCaWO4_100ppm_5p5K_6623G_20nstheta2D_ID.DTA"
FILE_FID = LOCAL / "2025_10_15_171YbCaWO4_100ppm_5p6K_6623G_fidS_3000NS.DTA"


@pytest.mark.standard
@pytest.mark.skipif(not FILE_3P.exists(), reason="local 3p data not present")
def test_regression_3p_160ns():
    """results/spectral_diffusion_3p.csv, 100 ppm Na, 160 ns (lmfit, leastsq)."""
    from epyr import eprload

    x, y, _, _ = eprload(str(FILE_3P), plot_if_possible=False, return_type="default")
    Tw, tau = x[0] * 1e-9, x[1] * 1e-9
    Y = echo_magnitude(Tw, y, exclude_ratio=(0, 0.977)).T
    Y = Y / np.nanmax(Y)
    r = fit_stimulated_echo_2d(Tw, tau, Y, sigma=np.std(Y[:, -3:]), fixed={"C": 0})
    reference = dict(
        T1=(0.9464e-3, 1e-6),
        Gamma0=(4070.0, 22.4),
        GammaSD=(31611.2, 68.9),
        R=(4672.2, 23.1),
    )
    for name, (value, err) in reference.items():
        assert abs(r.parameters[name] - value) < err, name


@pytest.mark.standard
@pytest.mark.skipif(not FILE_ID.exists(), reason="local ID data not present")
def test_regression_id_slope_20ns():
    """results/instantaneous_diffusion.csv, 100 ppm Na, 20 ns pulses, Rabi 11 MHz."""
    import epyr

    h, efs, _, _ = epyr.eprload(str(FILE_FID), plot_if_possible=False)
    fid = epyr.lineshapes.fit_epr_signal(h, np.real(efs), shape_type="pseudo_voigt")
    width = epyr.mt_to_mhz(fid.parameters["width"] / 10, 1.05)  # G -> MHz
    eta = fid.parameters["alpha"]

    def line(delta):
        return epyr.pseudo_voigt(delta, 0, width, eta)

    detuning = np.linspace(-300, 300, 10000) / (2 * np.pi)  # MHz
    x, y, _, _ = epyr.eprload(
        str(FILE_ID), plot_if_possible=False, return_type="default"
    )
    cases = [
        (
            "stretched_exponential",
            slice(5, -5),
            (16.04e3, 0.05e3),
            dict(amplitude=1, T=1e5, beta=1.5, offset=0),
        ),
        (
            "gamma_gaussian_decay",
            slice(10, -1),
            (19.12e3, 0.18e3),
            dict(amplitude=1, Gamma0=1e-5, GammaG=1e-5, offset=0),
        ),
    ]
    for model, rows, (slope, err), p0 in cases:
        r = np.arange(y.shape[0])[rows]
        curves = [np.abs(y[k]) / np.abs(y[k]).max() for k in r]
        t_p = (4 + 2 * r) * 1e-3  # us, this PulseSPEL program steps t_p by 2 ns
        d = fit_decays_vs_pulse(x[0], curves, t_p, model, "2tau", initial_params=p0)
        res = fit_instantaneous_diffusion(
            t_p, d["T2"] * 1e-9, d["T2_err"] * 1e-9, 11.0, line, detuning, skip_first=1
        )
        assert abs(res.parameters["Gamma_ID"] - slope) < err, model
