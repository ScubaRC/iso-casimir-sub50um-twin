# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Ruthless 6-Vector First-Principles Break-Test of ICBT v1:
  Attack 1: Wire-free levitated puck thermal balance (optical Fabry-Perot absorption +
            Loomis-Maris / Polder-Van Hove evanescent near-field radiative heat transfer
            across 2.4 um vs. Stefan-Boltzmann radiative cooling & He-4 exchange gas).
  Attack 2: Varpula-Poutanen magnetic Johnson-Nyquist current noise & Foucault eddy-current
            Q-damping from 150-200 nm normal-metal Au skins at 2.4 um + Nb Type-II vortices.
  Attack 3: Coupled tilt/axial Casimir + patch negative-stiffness pull-in stability and
            235 urad rim-touchdown margin.
  Attack 4: Chen-Decca once-per-revolution spindle bearing impulse (Delta_theta_1) &
            wafer-bow nonlinear Casimir harmonic up-conversion into 48w and 200w.
  Attack 5: Exact 3D cylindrical Hankel-Bessel finite-width radial diffraction vs. 1D WKB.
  Attack 6: Correlated zero-point gap offset (Delta_s0) + synthetic glitch Monte-Carlo
            false-positive & sensitivity-degradation audit.
"""

from __future__ import annotations
import json
import math
import sys
from pathlib import Path
import numpy as np
from scipy.special import jv

SCRATCH_DIR = Path("/root/.gemini/antigravity/brain/ab3a1253-d3f8-4391-a963-5dfa361bc31a/scratch/iso_casimir_twin")
sys.path.insert(0, str(SCRATCH_DIR))
import simulate_iso_casimir_yukawa as v1

HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
K_B = 1.380649e-23
SIGMA_SB = 5.670374419e-8
MU_0 = 4.0e-7 * math.pi
EPS_0 = 8.8541878128e-12


# ==============================================================================
# ATTACK 1: WIRE-FREE LEVITATED PUCK 20 mK THERMAL QUENCH AUDIT
# ==============================================================================
def attack1_thermal_quench_audit() -> dict:
    """
    Tests whether a wire-free levitated puck in UHV can actually stay at T = 20 mK
    under v1's top-side Fabry-Perot optical laser readout + near-field evanescent
    thermal radiation from the stationary shield / spinning rotor!
    """
    r_in, r_out = 3.5e-3, 10.2e-3
    h_puck = 0.35e-3
    area_face = math.pi * (r_out**2 - r_in**2)
    area_total = 2.0 * area_face + 2.0 * math.pi * (r_out + r_in) * h_puck

    # Maximum possible far-field radiative cooling at T_puck = 20 mK into a 10 mK bath:
    # Realistic metallic Au/Nb surface emissivity at sub-mm FIR wavelengths ~ 0.02;
    # even with an engineered blackbody absorber rim (eps_eff = 0.25):
    t_bath = 0.015
    t_target = 0.020
    eps_metal = 0.02
    eps_engineered = 0.25
    p_cool_20mk_metal = eps_metal * SIGMA_SB * area_total * (t_target**4 - t_bath**4)
    p_cool_20mk_black = eps_engineered * SIGMA_SB * area_total * (t_target**4 - t_bath**4)

    # Required Fabry-Perot intracavity power to reach v1's SQL displacement imprecision at 50 Hz:
    # Angular SQL ASD at 50 Hz: 4.80e-19 N*m/rtHz -> torque/stiffness -> angle imprecision needed:
    # Actually at optimal measurement coupling Gamma_meas, shot-noise angle imprecision ASD is:
    # sqrt(S_theta_imp) = sqrt(hbar / (2 * I_zz * sqrt((w0^2 - w^2)^2))) ~ 9.2e-16 rad/rtHz
    # At cavity lever arm r_cav = 7.0 mm, linear displacement ASD: sqrt(S_x_imp) = 6.4e-18 m/rtHz.
    # For lambda_opt = 1064 nm, high finesse F = 50,000:
    # sqrt(S_x_imp) = (lambda_opt / (8 * F)) * sqrt(2 * hbar * omega_opt / P_in_opt)
    lam_opt = 1064.0e-9
    omega_opt = 2.0 * math.pi * C_LIGHT / lam_opt
    finesse = 50000.0
    sx_imp_target = 6.4e-18  # m / rtHz
    p_in_opt_needed = (2.0 * HBAR * omega_opt) * ((lam_opt / (8.0 * finesse * sx_imp_target)) ** 2)
    p_circ_opt = (finesse / math.pi) * p_in_opt_needed

    # In v1, mirror on puck was Au (1% absorption) or crystalline Bragg supermirror (1 ppm min):
    p_abs_au_mirror = 0.01 * p_circ_opt
    p_abs_1ppm_supermirror = 1.0e-6 * p_circ_opt

    # Equilibrium puck temperature T_eq = (T_bath^4 + P_abs / (eps * sigma_SB * A))^(1/4)
    t_eq_v1_au = (t_bath**4 + p_abs_au_mirror / (eps_metal * SIGMA_SB * area_total)) ** 0.25
    t_eq_v1_1ppm = (t_bath**4 + p_abs_1ppm_supermirror / (eps_engineered * SIGMA_SB * area_total)) ** 0.25

    # Also check Near-Field Evanescent Radiative Heat Transfer (Polder-Van Hove / Loomis-Maris)
    # across g2 = 2.4 um if the stationary window sits at T_win = 80 mK (warmed by rotor radiation)
    # For metal-metal transverse-magnetic + transverse-electric evanescent s-wave skin currents at low T
    # (Loomis & Maris PRB 50, 18517; Kralik et al. PRL 109, 224302 (2012) measured ~100-1000x blackbody
    # enhancement across ~2 um between metals at cryogenic T!):
    nfrht_enhancement = 400.0  # conservative empirical Kralik et al. 2012 cryogenic near-field factor at 2.4 um
    t_win_warm = 0.080  # 80 mK window if rotor spindle dissipates heat nearby
    p_nfrht_from_80mk_win = nfrht_enhancement * eps_metal * SIGMA_SB * area_face * (t_win_warm**4 - t_bath**4)

    # Superconducting Microwave Flux-SQUID / LC JPA Readout alternative (v2 candidate):
    # Persistent superconducting pickup loop + remote 15 mK JPA:
    # Surface resistance of Nb/Ta at T << Tc at f_mw = 4 GHz: R_s < 1e-11 Ohm; for DC SQUID flux transformer
    # carrying I_sig ~ 1 nA at 50 Hz, AC BCS dissipation on puck < 1e-20 W!
    p_abs_squid_flux = 5.0e-20  # W
    t_win_anchored = 0.022      # 22 mK window anchored via high-conductivity Au/Si frame to mixing chamber
    p_nfrht_22mk = nfrht_enhancement * eps_metal * SIGMA_SB * area_face * (t_win_anchored**4 - t_bath**4)
    t_eq_v2_squid_uhv = (
        t_bath**4 + (p_abs_squid_flux + p_nfrht_22mk) / (eps_engineered * SIGMA_SB * area_total)
    ) ** 0.25

    return {
        "VERDICT_V1": "FATAL_FAIL_QUENCH" if t_eq_v1_1ppm > 0.10 else "PASS",
        "max_radiative_cooling_at_20mK_metal_W": p_cool_20mk_metal,
        "max_radiative_cooling_at_20mK_blackrim_W": p_cool_20mk_black,
        "v1_optical_input_power_needed_W": p_in_opt_needed,
        "v1_intracavity_circulating_power_W": p_circ_opt,
        "v1_absorbed_power_Au_mirror_W": p_abs_au_mirror,
        "v1_absorbed_power_1ppm_supermirror_W": p_abs_1ppm_supermirror,
        "v1_T_eq_Au_mirror_K": round(t_eq_v1_au, 3),
        "v1_T_eq_1ppm_supermirror_K": round(t_eq_v1_1ppm, 3),
        "niobium_Tc_K": 9.2,
        "v1_quenches_niobium_with_Au_mirror": bool(t_eq_v1_au > 9.2),
        "nfrht_power_from_80mK_window_W": p_nfrht_from_80mk_win,
        "v2_squid_flux_plus_22mK_window_T_eq_K": round(t_eq_v2_squid_uhv, 4),
    }


# ==============================================================================
# ATTACK 2: MAGNETIC JOHNSON-NYQUIST NOISE & EDDY-CURRENT Q-DAMPING AT 2.4 um
# ==============================================================================
def attack2_magnetic_johnson_and_vortex_q() -> dict:
    """
    Tests Varpula-Poutanen (PRB 30, 4955, 1984) magnetic thermal-current fluctuations
    and Foucault eddy-current damping from normal-metal Au films (t_Au = 150-200 nm,
    cryogenic RRR = 50 -> sigma_Au = 2.2e9 S/m) sitting 2.4 um from the levitated puck!
    """
    g2 = 2.4e-6
    t_au_v1 = 350.0e-9   # 200 nm puck Au skin + 150 nm shield top Au skin facing across g2!
    sigma_au_cryo = 2.2e9  # S/m (clean evaporated Au at cryogenic temp, RRR ~ 50)
    area_track = 2.3e-4
    r_mean = 7.2e-3
    i_zz = 1.7303e-8
    omega_0 = 2.0 * math.pi * 30.0
    t_k = 0.020

    # Required levitation magnetic field B_lev to support 297.6 mg puck:
    m_puck = 297.6e-6
    b_lev_full = math.sqrt(2.0 * MU_0 * m_puck * 9.80665 / area_track)  # ~ 5.6 mT

    # CASE V1 (Unshielded Rim Trap): In v1's CAD, the 4 Meissner coils sat RIGHT around
    # the puck rim at z = 9.8 mm (1.2 mm from the gap!), leaking ~1.5 mT stray inhomogeneous
    # field B_stray_az (~0.3 mT azimuthal ripple) right through the normal-metal Au skins!
    b_stray_v1 = 0.35e-3  # T azimuthal inhomogeneous stray field on Au film
    # Foucault eddy-current rotational damping gamma_eddy = (sigma * t_Au * Area * B_stray^2 * r_mean^2) / I_zz
    tau_damp_coeff_v1 = sigma_au_cryo * t_au_v1 * area_track * (b_stray_v1**2) * (r_mean**2)
    q_eddy_v1 = (i_zz * omega_0) / tau_damp_coeff_v1

    # By Fluctuation-Dissipation Theorem, eddy-current damping at T_Au = 25 mK injects
    # Varpula-Poutanen magnetic Johnson torque noise S_NN^JN = 4 * k_B * T * tau_damp_coeff!
    asd_jn_v1 = math.sqrt(4.0 * K_B * 0.025 * tau_damp_coeff_v1)

    # Also Type-II Nb thin-film vortex pinning limit: sputtered Nb film in 5.6 mT trap
    # typically exhibits vortex creep limiting Q_vortex ~ 5e5 - 1.5e6 (vs v1's assumed 5e7!).
    q_nb_thinfilm_realistic = 8.0e5

    # CASE V2 FIX:
    # 1. Move Meissner levitation + persistent-current coils to an enclosed TOP superconducting
    #    cavity above a continuous Type-I superconducting Lead/Tantalum (Pb/Ta) rim lip so
    #    stray B in the bottom sensing gap is < 10 nT (1e-8 T)!
    # 2. Replace thick high-RRR pure Au skin with thin 85 nm resistive Au0.8Pd0.2 alloy
    #    (sigma_AuPd = 3.5e6 S/m — 630x lower conductivity than cryo-Au while plasma wavelength
    #    stays metallic for DC/Casimir reflection over superconducting Nb/Ta backing!).
    # 3. Bulk high-purity Type-I Lead/Tantalum levitation surface (H_c > 60 mT >> 5.6 mT, vortex-free).
    b_stray_v2 = 1.0e-7  # conservative 100 nT residual inside bottom gap
    sigma_aupd = 3.5e6
    t_skin_v2 = 170.0e-9
    tau_damp_coeff_v2 = sigma_aupd * t_skin_v2 * area_track * (b_stray_v2**2) * (r_mean**2)
    q_eddy_v2 = (i_zz * omega_0) / tau_damp_coeff_v2
    asd_jn_v2 = math.sqrt(4.0 * K_B * 0.050 * tau_damp_coeff_v2)

    return {
        "VERDICT_V1": "FATAL_FAIL_EDDY_DAMPING" if q_eddy_v1 < 1.0e6 else "PASS",
        "required_B_lev_mT": round(b_lev_full * 1e3, 3),
        "v1_rim_coil_B_stray_mT": round(b_stray_v1 * 1e3, 3),
        "v1_Q_eddy_limit_in_cryo_Au": q_eddy_v1,
        "v1_assumed_Q": 5.0e7,
        "v1_Q_shortfall_factor": 5.0e7 / q_eddy_v1,
        "v1_magnetic_johnson_ASD_Nm_rtHz": asd_jn_v1,
        "v1_nb_thinfilm_vortex_Q_ceiling": q_nb_thinfilm_realistic,
        "v2_top_confined_AuPd_Q_eddy": q_eddy_v2,
        "v2_magnetic_johnson_ASD_Nm_rtHz": asd_jn_v2,
    }


# ==============================================================================
# ATTACK 3: TILT TOUCH-DOWN, CASIMIR PULL-IN & WAFER RUNOUT NONLINEARITY
# ==============================================================================
def attack3_mechanical_stability_and_runout() -> dict:
    """
    Tests:
      1. Tilt crash margin at g1 = 2.0 um, g2 = 2.4 um across R = 10.2 mm vs Section 4's
         stated 150 urad parallelism tolerance!
      2. Casimir + electrostatic negative tilt stiffness vs Meissner magnetic tilt stiffness.
      3. Once-per-revolution spindle impulse (Chen & Decca PRL 2016: Delta_theta_1 = 1e-7 rad)
         and 1.5 um tilt runout nonlinear Casimir up-conversion into 48w and 200w!
    """
    r_out = 10.2e-3
    g1_v1 = 2.0e-6
    g2_v1 = 2.4e-6

    # 1. Section 4 of v1 claimed "< 0.15 mrad (150 urad) parallelism (< 1.5 um runout at 10 mm)"!
    # Wait: if rotor has 150 urad tilt AND window has 100 urad tilt, combined peak excursion is
    # 250 urad * 10.2 mm = 2.55 um > g1 = 2.0 um -> PHYSICAL ROTOR-TO-MEMBRANE CRASH!
    tilt_tol_v1_rad = 1.5e-4
    excursion_2body_um = (1.5 * tilt_tol_v1_rad * r_out) * 1e6
    crashes_at_v1_tolerance = excursion_2body_um >= (g1_v1 * 1e6 - 0.2)

    # 2. Nonlinear Casimir harmonic up-conversion of 1.2 um runout + 20 nm spindle bearing impulse
    # Let g1(phi) = g1_0 - z_tilt * cos(phi) - z_imp * exp(-((phi - pi)/w_imp)^2)
    # where w_imp ~ 0.015 rad is a localized bearing/ball-pass or magnetic-cogging impulse
    # (Chen & Decca PRL 2016 measured Delta_theta_1 = 1e-7 rad over D=4 cm -> 4 nm vertical spike!).
    n_phi = 4096
    phi = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
    z_tilt = 1.2e-6  # 1.2 um runout inside a 2.0 um gap!
    z_imp = 6.0e-9   # 6 nm localized once-per-rev spindle impulse (w_imp = 0.012 rad)
    g_phi = g1_v1 - z_tilt * np.cos(phi) - z_imp * np.exp(-(((phi - math.pi) / 0.012) ** 2))

    p_cas_phi = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * (g_phi**4))
    # Fourier harmonic amplitudes at n = 48 and n = 200 on bottom of stationary membrane:
    fft_p = np.abs(np.fft.rfft(p_cas_phi)) * (2.0 / n_phi)
    dp_48_v1 = float(fft_p[48])
    dp_200_v1 = float(fft_p[200])

    # Membrane deflection at n = 48 (R = 8.7 mm, k_48 = 48/8.7e-3 = 5517 m^-1 — 5x LOWER k than n=200 -> 25x SOFTER!):
    t_mem = 1600.0  # N/m
    k_48 = 48.0 / 8.7e-3
    k_200 = 200.0 / 5.85e-3
    dz_mem_48_v1 = dp_48_v1 / (t_mem * (k_48**2))
    dz_mem_200_v1 = dp_200_v1 / (t_mem * (k_200**2))

    p_cas_g2 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * (g2_v1**4))
    area_coarse = math.pi * (9.8e-3**2 - 7.6e-3**2)
    area_fine = math.pi * (7.2e-3**2 - 4.5e-3**2)
    # Secondary Casimir torque leak on detector puck at 48w and 200w (with 1e-2 asymmetry):
    n_leak_48_v1 = (4.0 * p_cas_g2 * (dz_mem_48_v1 / g2_v1)) * area_coarse * 8.7e-3 * 1.0e-2
    n_leak_200_v1 = (4.0 * p_cas_g2 * (dz_mem_200_v1 / g2_v1)) * area_fine * 5.85e-3 * 1.0e-2

    # Also check: what if unsupported 21.4 mm Si3N4 window has micro-meteoroid/dust particle of 2.1 um?
    # And what if we add a monolithic etched silicon spider/ribbed micro-grid support frame between
    # Track A and Track B (reducing radial membrane span from 10.7 mm to 2.4 mm!) and widen g1, g2
    # slightly to g1 = 3.2 um, g2 = 3.2 um (s_min = 8.9 um) with 3-piezo active parallelism (< 15 urad)?
    g1_v2 = 3.2e-6
    g2_v2 = 3.2e-6
    g_phi_v2 = g1_v2 - 0.15e-6 * np.cos(phi) - 2.0e-9 * np.exp(-(((phi - math.pi) / 0.025) ** 2))
    fft_p_v2 = np.abs(np.fft.rfft((math.pi**2 * HBAR * C_LIGHT) / (240.0 * (g_phi_v2**4)))) * (2.0 / n_phi)
    # With annular rib clamp of width W_rib = 2.4 mm, radial wavenumber pi/W_rib = 1309 m^-1 adds stiffness!
    k_eff_48_v2 = math.sqrt(k_48**2 + (math.pi / 2.4e-3) ** 2)
    dz_mem_48_v2 = float(fft_p_v2[48]) / (t_mem * (k_eff_48_v2**2))
    p_cas_g2_v2 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * (g2_v2**4))
    n_leak_48_v2 = (4.0 * p_cas_g2_v2 * (dz_mem_48_v2 / g2_v2)) * area_coarse * 8.7e-3 * 2.0e-3

    return {
        "VERDICT_V1": "FAIL_CLEARANCE_AND_RUNOUT" if crashes_at_v1_tolerance else "PASS",
        "v1_stated_150urad_2body_excursion_um": round(excursion_2body_um, 3),
        "v1_g1_gap_um": g1_v1 * 1e6,
        "v1_crashes_at_stated_150urad_spec": crashes_at_v1_tolerance,
        "v1_spindle_impulse_48w_pressure_Pa": dp_48_v1,
        "v1_spindle_impulse_48w_leak_torque_Nm": n_leak_48_v1,
        "v1_spindle_impulse_200w_leak_torque_Nm": n_leak_200_v1,
        "v2_ribbed_3p2um_gap_48w_leak_torque_Nm": n_leak_48_v2,
    }


# ==============================================================================
# ATTACK 4: EXACT 2D CYLINDRICAL HANKEL-BESSEL INTEGRAL VS 1D WKB APPROXIMATION
# ==============================================================================
def exact_hankel_bessel_annulus_torque(
    n_sym: int,
    r_in: float,
    r_out: float,
    sep_s: float,
    delta_rho: float,
    h_layer: float,
    yukawa_lambda: float | None = None,
    packing_efficiency: float = 0.88,
) -> float:
    """
    Exact 3D cylindrical Fourier-Hankel torque integral (Cook 2013 / Adelberger Eot-Wash
    Fourier-Bessel formalism!) accounting for radial boundary diffraction at r_in and r_out:
      U_n(phi) = -(8 * G / pi) * cos(n*phi) * int_0^inf k * dk / q(k) * e^{-q(k)*s}
                 * [Delta_I(q(k))]^2 * [int_{r_in}^{r_out} r * J_n(k*r) dr]^2
    where q(k) = sqrt(k^2 + 1/lambda^2) (or k for Newtonian).
    Note: Exact Hankel transform automatically includes ALL radial edge roll-off and curvature!
    """
    # k_az_typical ~ n / r_mean; integrate k from 0.05 * k_typ to 12 * max(k_typ, 1/lambda)
    r_mean = 0.5 * (r_in + r_out)
    k_typ = n_sym / r_mean
    k_max = max(8.0 * k_typ, (6.0 / yukawa_lambda) if yukawa_lambda else 8.0 * k_typ)
    # Cap k_max where exp(-q*s) < 1e-18 to keep quadrature crisp
    k_cutoff = max(2.5 * k_typ, 38.0 / max(sep_s, 1e-6))
    k_hi = min(k_max, k_cutoff)

    n_k = 320
    k_grid = np.linspace(max(10.0, 0.02 * k_typ), k_hi, n_k)
    r_grid = np.linspace(r_in, r_out, 140)

    # Radial Bessel form factor F_n(k) = int_{r_in}^{r_out} r * J_n(k*r) dr
    kr_mat = np.outer(k_grid, r_grid)
    jn_mat = jv(n_sym, kr_mat)
    f_n_k = np.trapezoid(jn_mat * r_grid[None, :], r_grid, axis=1)

    if yukawa_lambda is None:
        q_k = k_grid
    else:
        q_k = np.sqrt(k_grid**2 + (1.0 / yukawa_lambda) ** 2)

    delta_i_k = (delta_rho / q_k) * ((1.0 - np.exp(-q_k * h_layer)) ** 2)

    # Check normalization against WKB limit:
    # By Bessel completeness int_0^inf k J_n(k r) J_n(k r') dk = delta(r - r') / r,
    # so int_0^inf k [F_n(k)]^2 dk = int_{r_in}^{r_out} r dr = Area / (2*pi)!
    # Comparing with WKB integrand: WKB had int (2*pi*r dr) * (4*G / (pi*q)) = 8*G * int (r dr / q).
    # Therefore exact Hankel torque is:
    #   N_n = packing_efficiency * n_sym * 8.0 * G * int_0^inf (k / q_k) * exp(-q_k * s) * (delta_i_k)^2 * (f_n_k)^2 dk
    integrand_k = (k_grid / q_k) * np.exp(-q_k * sep_s) * (delta_i_k**2) * (f_n_k**2)
    return packing_efficiency * n_sym * 8.0 * v1.G_SI * float(np.trapezoid(integrand_k, k_grid))


def attack4_exact_hankel_vs_wkb() -> dict:
    drho = v1.RHO_AU - v1.RHO_SI
    comparisons = []
    for label, n_s, ra, rb, h_l, s_um, lam_um in [
        ("Fine_200w_Newtonian_s7um", 200, 4.5e-3, 7.2e-3, 18e-6, 6.9, None),
        ("Coarse_48w_Newtonian_s7um", 48, 7.6e-3, 9.8e-3, 35e-6, 6.9, None),
        ("Coarse_48w_Newtonian_s80um", 48, 7.6e-3, 9.8e-3, 35e-6, 80.0, None),
        ("Fine_200w_Yukawa_2um_s7um", 200, 4.5e-3, 7.2e-3, 18e-6, 6.9, 2.0),
        ("Fine_200w_Yukawa_5um_s7um", 200, 4.5e-3, 7.2e-3, 18e-6, 6.9, 5.0),
        ("Coarse_48w_Yukawa_30um_s7um", 48, 7.6e-3, 9.8e-3, 35e-6, 6.9, 30.0),
    ]:
        lam_m = (lam_um * 1e-6) if lam_um else None
        t_wkb = v1.fourier_bessel_annulus_torque(n_s, ra, rb, s_um * 1e-6, drho, drho, h_l, h_l, True, True, lam_m)
        t_exact = exact_hankel_bessel_annulus_torque(n_s, ra, rb, s_um * 1e-6, drho, h_l, lam_m)
        ratio = t_exact / max(t_wkb, 1e-40)
        comparisons.append({
            "case": label,
            "wkb_Nm": t_wkb,
            "exact_hankel_Nm": t_exact,
            "exact_over_wkb_ratio": round(ratio, 4),
            "wkb_overestimate_pct": round((1.0 / ratio - 1.0) * 100.0, 2),
        })
    return {"comparisons": comparisons}


# ==============================================================================
# ATTACK 5 & 6: CORRELATED GAP ZERO-POINT OFFSET (Delta_s0) + MONTE-CARLO
#               FALSE-POSITIVE INJECTION AUDIT
# ==============================================================================
def attack5_and_6_correlated_s0_and_false_positive_mc() -> dict:
    """
    Tests TWO critical statistical vulnerabilities in v1's Fisher reach calculation:
      1. In v1, gap error ds = 10 nm was treated as independent random jitter at each s_k.
         In reality (as in Eot-Wash Lee 2020 Eq. chi^2), there is ALSO a correlated global
         zero-point gap offset Delta_s0 (uncertainty in buried Au/Si film thickness + shield
         thickness + capacitive zero, typically sigma_s0 = 35 nm!).
         Does profiling out BOTH (eta_scale, Delta_s0) collapse sensitivity at some lambda*
         where Yukawa e^{-s/lambda} mimics a Newtonian gap shift dN_Newt/ds?!
      2. Blind Monte-Carlo False-Positive Injection (5,000 trials):
         Suppose true alpha = 0 (Newtonian gravity IS constant!), PLUS an unmodeled 35 nm
         gap zero-point bias Delta_s0 AND a spindle-wobble leak torque exist. If an analyst
         uses v1's estimator (which forgot to profile Delta_s0!), how often does v1 falsely
         claim a >2-sigma "varying-G discovery"?!
    """
    drho = v1.RHO_AU - v1.RHO_SI
    s_grid = np.geomspace(6.9e-6, 120.0e-6, 15)
    ds_rand = 10.0e-9
    sigma_s0_corr = 35.0e-9  # 35 nm correlated global zero-point offset uncertainty!
    sigma_eta = 2.0 * 5.0e-4

    # Use realistic stat noise ~ 1.0e-21 N*m per point
    sigma_stat = 8.0e-22

    ds_fd = 1.0e-9
    n_f = np.array([v1.fourier_bessel_annulus_torque(200, 4.5e-3, 7.2e-3, s, drho, drho, 18e-6, 18e-6, True, True, None) for s in s_grid])
    dn_f = np.array([(v1.fourier_bessel_annulus_torque(200, 4.5e-3, 7.2e-3, s + ds_fd, drho, drho, 18e-6, 18e-6, True, True, None) - n_f[i]) / ds_fd for i, s in enumerate(s_grid)])

    n_c = np.array([v1.fourier_bessel_annulus_torque(48, 7.6e-3, 9.8e-3, s, drho, drho, 35e-6, 35e-6, True, True, None) for s in s_grid])
    dn_c = np.array([(v1.fourier_bessel_annulus_torque(48, 7.6e-3, 9.8e-3, s + ds_fd, drho, drho, 35e-6, 35e-6, True, True, None) - n_c[i]) / ds_fd for i, s in enumerate(s_grid)])

    g_scale = np.concatenate([n_f, n_c])
    g_s0 = np.concatenate([dn_f, dn_c])
    var_pt = np.concatenate([sigma_stat**2 + (ds_rand * dn_f) ** 2, sigma_stat**2 + (ds_rand * dn_c) ** 2])
    w_inv = 1.0 / var_pt

    degradation_table = []
    for lam_um in [2.0, 5.0, 10.0, 20.0, 30.0, 38.6, 60.0]:
        lam_m = lam_um * 1e-6
        y_f = np.array([v1.fourier_bessel_annulus_torque(200, 4.5e-3, 7.2e-3, s, drho, drho, 18e-6, 18e-6, True, True, lam_m) for s in s_grid])
        y_c = np.array([v1.fourier_bessel_annulus_torque(48, 7.6e-3, 9.8e-3, s, drho, drho, 35e-6, 35e-6, True, True, lam_m) for s in s_grid])
        y_vec = np.concatenate([y_f, y_c])

        # v1 (1 nuisance: scale only)
        f_aa = float(np.sum(w_inv * y_vec * y_vec))
        f_ae = float(np.sum(w_inv * y_vec * g_scale))
        f_ee = float(np.sum(w_inv * g_scale * g_scale)) + 1.0 / (sigma_eta**2)
        a95_v1 = 1.96 / math.sqrt(max(f_aa - f_ae**2 / f_ee, 1e-60))

        # Full 2-nuisance Schur complement profiling BOTH (eta_scale, Delta_s0)!
        X = np.column_stack([y_vec, g_scale, g_s0])
        F_mat = (X.T * w_inv) @ X
        F_mat[1, 1] += 1.0 / (sigma_eta**2)
        F_mat[2, 2] += 1.0 / (sigma_s0_corr**2)
        cov_mat = np.linalg.inv(F_mat)
        a95_2nuis = 1.96 * math.sqrt(float(cov_mat[0, 0]))

        degradation_table.append({
            "lambda_um": lam_um,
            "alpha95_1nuis_v1": a95_v1,
            "alpha95_2nuis_with_s0": a95_2nuis,
            "degradation_factor": round(a95_2nuis / a95_v1, 3),
        })

    # Blind Monte-Carlo False-Positive Injection at lambda = 20 um (5,000 trials) under TRUE alpha = 0!
    rng = np.random.default_rng(20261226)
    lam_test = 20.0e-6
    y_test = np.concatenate([
        [v1.fourier_bessel_annulus_torque(200, 4.5e-3, 7.2e-3, s, drho, drho, 18e-6, 18e-6, True, True, lam_test) for s in s_grid],
        [v1.fourier_bessel_annulus_torque(48, 7.6e-3, 9.8e-3, s, drho, drho, 35e-6, 35e-6, True, True, lam_test) for s in s_grid],
    ])
    n_mc = 5000
    z_scores_naive_v1 = []
    z_scores_2nuis_v2 = []

    X1 = np.column_stack([y_test, g_scale])
    F1 = (X1.T * w_inv) @ X1
    F1[1, 1] += 1.0 / (sigma_eta**2)
    C1 = np.linalg.inv(F1)

    X2 = np.column_stack([y_test, g_scale, g_s0])
    F2 = (X2.T * w_inv) @ X2
    F2[1, 1] += 1.0 / (sigma_eta**2)
    F2[2, 2] += 1.0 / (sigma_s0_corr**2)
    C2 = np.linalg.inv(F2)

    for _ in range(n_mc):
        true_ds0 = rng.normal(0.0, sigma_s0_corr)
        true_eta = rng.normal(0.0, sigma_eta)
        noise = rng.normal(0.0, np.sqrt(var_pt))
        # True signal has alpha = 0 (NO new physics!), only Newtonian nuisance shifts:
        d_res = true_eta * g_scale + true_ds0 * g_s0 + noise

        est1 = C1 @ (X1.T @ (w_inv * d_res))
        z1 = abs(est1[0]) / math.sqrt(C1[0, 0])
        z_scores_naive_v1.append(z1)

        est2 = C2 @ (X2.T @ (w_inv * d_res))
        z2 = abs(est2[0]) / math.sqrt(C2[0, 0])
        z_scores_2nuis_v2.append(z2)

    fp_rate_v1 = float(np.mean(np.array(z_scores_naive_v1) > 1.96))
    fp_rate_v2 = float(np.mean(np.array(z_scores_2nuis_v2) > 1.96))

    return {
        "VERDICT_V1": "FAIL_FALSE_POSITIVES" if fp_rate_v1 > 0.10 else "PASS",
        "false_positive_rate_95CL_v1_unprofiled_s0": round(fp_rate_v1, 4),
        "false_positive_rate_95CL_v2_profiled_s0": round(fp_rate_v2, 4),
        "expected_nominal_95CL_fp_rate": 0.0500,
        "degradation_table": degradation_table,
    }


def main() -> None:
    r1 = attack1_thermal_quench_audit()
    r2 = attack2_magnetic_johnson_and_vortex_q()
    r3 = attack3_mechanical_stability_and_runout()
    r4 = attack4_exact_hankel_vs_wkb()
    r5 = attack5_and_6_correlated_s0_and_false_positive_mc()

    report = {
        "attack1_thermal_quench": r1,
        "attack2_magnetic_johnson_eddy": r2,
        "attack3_tilt_crash_and_runout": r3,
        "attack4_exact_hankel_vs_wkb": r4,
        "attack5_6_correlated_s0_false_positives": r5,
    }
    (SCRATCH_DIR / "icbt_v1_break_test_report.json").write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
