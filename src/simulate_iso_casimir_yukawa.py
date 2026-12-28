# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Calibrated 3D Fourier-Bessel Yukawa + Newtonian Torque, Casimir Print-Through,
Speake-Trenkel Patch Potential + Seismic Cross-Coupling, Exact Caves-Braginsky
Broadband Off-Resonance SQL + Variational Squeezing, and Full Profile-Fisher
Systematic Covariance Solver for the Iso-Casimir Bilayer Subsurface Twin (ICBT).

Benchmarked directly against Eot-Wash Generation-2 (Lee et al., PRL 124, 101101, 2020)
and compared across 0.5 - 100 um against:
  1. IUPUI Casimir-less Au/Si rotor (Chen, Decca et al., PRL 116, 221102, 2016)
  2. Stanford Cryogenic Microcantilever (Geraci et al., PRD 78, 022002, 2008)
  3. Stanford Optically Levitated Microsphere (Blakemore PRD 2021; Venugopalan Sci Rep 2026)
  4. Eot-Wash 18w/120w Torsion Balance (Lee, Adelberger et al., PRL 124, 101101, 2020)
  5. HUST Dual-Modulation Pendulum (Tan et al., PRL 124, 051301, 2020)
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np

# Physical constants (CODATA 2022)
G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
HBAR = 1.054571817e-34      # J s
C_LIGHT = 299792458.0       # m / s
K_B = 1.380649e-23          # J / K
EPS_0 = 8.8541878128e-12    # F / m

# Material densities (kg/m^3) & volume magnetic susceptibilities (SI dimensionless)
RHO_PT = 21450.0
RHO_AU = 19300.0
RHO_SI = 2329.0
RHO_GLUE = 1150.0
RHO_SIN = 3170.0
RHO_NB = 8570.0

CHI_PT = +2.79e-4
CHI_AU = -3.45e-5
CHI_SI = -4.20e-6


def fourier_bessel_annulus_torque(
    n_sym: int,
    r_in: float,
    r_out: float,
    sep_s: float,
    delta_rho_det: float,
    delta_rho_att: float,
    h_det: float,
    h_att: float,
    bilayer_det: bool,
    bilayer_att: bool,
    yukawa_lambda: float | None = None,
    packing_efficiency: float = 0.88,
    n_radial_pts: int = 256,
) -> float:
    """
    Fundamental n-fold azimuthal harmonic torque amplitude N_n(s) [N*m]
    between two coaxial patterned annular gratings over r in [r_in, r_out] separated
    face-to-face by active-mass separation sep_s.
    """
    r_grid = np.linspace(r_in, r_out, n_radial_pts)
    k_az = n_sym / r_grid
    if yukawa_lambda is None:
        q = k_az
    else:
        mu = 1.0 / yukawa_lambda
        q = np.sqrt(k_az**2 + mu**2)

    if bilayer_det:
        i_det = (delta_rho_det / q) * (1.0 - np.exp(-q * h_det)) ** 2
    else:
        i_det = (delta_rho_det / q) * (1.0 - np.exp(-q * h_det))

    if bilayer_att:
        i_att = (delta_rho_att / q) * (1.0 - np.exp(-q * h_att)) ** 2
    else:
        i_att = (delta_rho_att / q) * (1.0 - np.exp(-q * h_att))

    integrand = (
        (2.0 * math.pi * r_grid)
        * (4.0 * G_SI / (math.pi * q))
        * np.exp(-q * sep_s)
        * i_det
        * i_att
    )
    return packing_efficiency * n_sym * float(np.trapezoid(integrand, r_grid))


def benchmark_eotwash_2020() -> dict:
    """First-principles check against Eot-Wash Gen-2 (Lee et al., PRL 124, 101101, 2020)."""
    delta_rho = RHO_PT - RHO_GLUE
    n120_s52 = fourier_bessel_annulus_torque(
        120, 19.8e-3, 26.0e-3, 52.0e-6, delta_rho, delta_rho, 54.0e-6, 99.0e-6, False, False, None, 0.86
    )
    n18_s52 = fourier_bessel_annulus_torque(
        18, 11.0e-3, 18.2e-3, 52.0e-6, delta_rho, delta_rho, 54.0e-6, 99.0e-6, False, False, None, 0.86
    )
    return {
        "predicted_N120_s52_fNm": round(n120_s52 * 1e15, 3),
        "measured_Lee2020_N120_s52_fNm": 1.75,
        "rel_err_N120_pct": round(abs(n120_s52 * 1e15 - 1.75) / 1.75 * 100.0, 2),
        "predicted_N18_s52_fNm": round(n18_s52 * 1e15, 3),
        "measured_Lee2020_N18_s52_fNm": 1.08,
    }


def casimir_patch_and_shield_systematic_budget(
    g1_attr_to_shield: float = 2.0e-6,
    t_shield_sin: float = 1.6e-6,
    t_shield_nb: float = 0.20e-6,
    t_shield_au_each: float = 0.15e-6,
    g2_shield_to_det: float = 2.4e-6,
    t_skin_rotor_au: float = 0.20e-6,
    t_skin_det_au: float = 0.20e-6,
    sigma_sin_pa: float = 1.0e9,
    cte_ripple_nm: float = 90.0,
    r_mean: float = 7.2e-3,
    n_sym: int = 200,
    area_track: float = 2.3e-4,
    b_res_tesla: float = 1.0e-9,
    v_patch_rms: float = 5.0e-3,
    l_patch_grain: float = 200.0e-9,
) -> dict:
    """
    Full non-commutator systematic audit:
      1. Unshielded 1 nm CMP/CTE print-through false Casimir torque at d = 4.0 um.
      2. Stationary tensioned Au/Nb/Si3N4/Au shield print-through from 90 nm cryogenic CTE ripple.
      3. Speake-Trenkel electrostatic patch pressure + Casimir gradient coupled to
         differential vertical seismic gap jitter (explaining Eot-Wash's <30 um wall and
         quantifying our monolithic 450 Hz Meissner vertical-stiffness rejection).
      4. Residual magnetic dipole-dipole torque under <1 nT + 200 nm Nb London screen.
    """
    t_shield_total = t_shield_sin + t_shield_nb + 2.0 * t_shield_au_each
    s_min_mass_to_mass = (
        t_skin_rotor_au + g1_attr_to_shield + t_shield_total + g2_shield_to_det + t_skin_det_au
    )

    # 1. Unshielded single-overcoat print-through defect (1.0 nm height ripple at d = 4.0 um)
    d_unshielded = 4.0e-6
    dh_unshielded = 1.0e-9
    p_cas_4um = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * d_unshielded**4)
    dp_unshielded = 4.0 * p_cas_4um * (dh_unshielded / d_unshielded)
    n_false_unshielded = dp_unshielded * area_track * r_mean * 1.0e-3

    # 2. Stationary tensioned shield window mediated Casimir print-through
    p_cas_g1 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * g1_attr_to_shield**4)
    dh_cte = cte_ripple_nm * 1.0e-9
    dp_g1 = 4.0 * p_cas_g1 * (dh_cte / g1_attr_to_shield)

    tension_t = sigma_sin_pa * t_shield_sin
    k_az = n_sym / r_mean
    dz_shield = dp_g1 / (tension_t * k_az**2)

    p_cas_g2 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * g2_shield_to_det**4)
    dp_g2_leak = 4.0 * p_cas_g2 * (dz_shield / g2_shield_to_det)
    n_cas_leak_torque = dp_g2_leak * area_track * r_mean * 1.0e-2

    # 3. Speake-Trenkel long-wavelength patch-potential pressure & gradient at g2
    p_patch_g2 = (EPS_0 * (v_patch_rms**2) / (2.0 * g2_shield_to_det**2)) * (
        (l_patch_grain / g2_shield_to_det) ** 2
    )
    grad_p_total = 4.0 * (p_cas_g2 + p_patch_g2) / g2_shield_to_det  # Pa / m
    # Cryogenic seismic floor ~2e-11 m/rtHz at 12-50 Hz attenuated by monolithic common-mode
    # vertical Meissner trap stiffness (f_z = 450 Hz -> (50/450)^2 = 1.23e-2 rejection -> 2.5e-13 m/rtHz)
    dz_seis_asd = 2.5e-13  # m / rtHz
    eps_parallelism = 2.0e-4  # 200 urad tilt/asymmetry coupling normal force jitter to torsion
    asd_seismic_casimir_patch_Nm_rtHz = (
        grad_p_total * area_track * r_mean * eps_parallelism * dz_seis_asd
    )

    # 4. Magnetic dipole-dipole torque scaling from Lee et al. 2020
    b_scale = (b_res_tesla / 65.0e-6) ** 2
    chi_scale = (abs(CHI_AU - CHI_SI) / CHI_PT) ** 2
    nb_meissner_atten = math.exp(-t_shield_nb / 39.0e-9)
    n_mag_leak_torque = 1.65e-17 * b_scale * chi_scale * nb_meissner_atten

    return {
        "s_min_mass_to_mass_um": round(s_min_mass_to_mass * 1e6, 3),
        "t_shield_total_um": round(t_shield_total * 1e6, 3),
        "g1_attr_to_shield_um": round(g1_attr_to_shield * 1e6, 3),
        "g2_shield_to_det_um": round(g2_shield_to_det * 1e6, 3),
        "unshielded_1nm_printthrough_pressure_Pa": dp_unshielded,
        "unshielded_false_torque_Nm": n_false_unshielded,
        "shield_deflection_from_90nm_CTE_m": dz_shield,
        "shielded_casimir_leak_pressure_Pa": dp_g2_leak,
        "shielded_casimir_leak_torque_Nm": n_cas_leak_torque,
        "p_casimir_g2_Pa": p_cas_g2,
        "p_patch_g2_Pa": p_patch_g2,
        "asd_seismic_casimir_patch_Nm_rtHz": asd_seismic_casimir_patch_Nm_rtHz,
        "magnetic_leak_torque_Nm": n_mag_leak_torque,
        "suppression_factor_vs_unshielded": n_false_unshielded / max(n_cas_leak_torque, 1e-40),
    }


def caves_braginsky_quantum_torque_psd(
    i_zz: float, omega_0: float, q_mech: float, omega_sig: float, squeeze_db: float
) -> float:
    """
    Exact Caves-Braginsky single-sided quantum readout torque PSD (imprecision + backaction)
    at signal frequency omega_sig under frequency-dependent variational squeezing (squeeze_db):
        S_NN^quant(Omega) = 2 * hbar * I_zz * sqrt((omega_0^2 - Omega^2)^2 + (omega_0*Omega/Q)^2) * 10^(-dB/10)
    """
    inv_chi_mag = i_zz * math.sqrt(
        (omega_0**2 - omega_sig**2) ** 2 + (omega_0 * omega_sig / q_mech) ** 2
    )
    return 2.0 * HBAR * inv_chi_mag * (10.0 ** (-squeeze_db / 10.0))


def compute_meissner_squeezed_noise_and_reach(asd_seis_cas: float) -> dict:
    """
    Computes the 95% CL Yukawa exclusion curves |alpha|(lambda) across lambda in [0.5, 100] um
    with simultaneous dual-track broadband readout (f_rot = 0.25 Hz, f_0 = 30.0 Hz;
    Track B coarse n1=48 at 12.0 Hz, Track A fine n2=200 at 50.0 Hz):
      - Stage 1 (4.2 K Cryogenic Baseline, Q = 2e6, 0 dB unsqueezed, s_min = 8.5 um, ds = 25 nm, 14 d)
      - Stage 2 (20 mK Dilution- Fridge Squeezed Flagship, Q = 5e7, 10 dB variational squeezing,
                 s_min = 6.9 um, ds = 10 nm, 30 d)
      - Also quantifies the Stage-2 WITHOUT squeezing control (0 dB at 20 mK) to prove how
        off-resonance Caves-Braginsky quantum backaction limits broadband simultaneous readout!
    """
    r_puck_in = 3.5e-3
    r_puck_out = 10.2e-3
    t_si_carrier = 250.0e-6
    area_puck = math.pi * (r_puck_out**2 - r_puck_in**2)
    m_si = area_puck * t_si_carrier * RHO_SI
    area_track_fine = math.pi * (7.2e-3**2 - 4.5e-3**2)
    area_track_coarse = math.pi * (9.8e-3**2 - 7.6e-3**2)
    m_fine = area_track_fine * (2.0 * 18.0e-6) * 0.5 * (RHO_AU + RHO_SI)
    m_coarse = area_track_coarse * (2.0 * 35.0e-6) * 0.5 * (RHO_AU + RHO_SI)
    m_total = m_si + m_fine + m_coarse
    i_zz = 0.5 * m_total * (r_puck_out**2 + r_puck_in**2)

    f_torsion = 30.0  # Hz Meissner torsional spring; sits between 12 Hz (48w) and 50 Hz (200w)
    omega_0 = 2.0 * math.pi * f_torsion
    f_rot = 0.25      # Hz rotor speed -> f_coarse = 12.0 Hz, f_fine = 50.0 Hz
    omega_coarse = 2.0 * math.pi * (48.0 * f_rot)
    omega_fine = 2.0 * math.pi * (200.0 * f_rot)

    delta_rho = RHO_AU - RHO_SI
    lambdas_um = np.geomspace(0.5, 100.0, 120)

    configs = {
        "stage1_4K_unsqueezed": {
            "T_K": 4.2,
            "Q": 2.0e6,
            "squeeze_dB": 0.0,
            "s_min_um": 8.5,
            "ds_metrology_m": 25.0e-9,
            "dh_rel": 1.5e-3,
            "seis_scale": 5.0,
            "total_days": 14.0,
            "n_sep_steps": 12,
        },
        "stage2_20mK_0dB_SQL_limited": {
            "T_K": 0.020,
            "Q": 5.0e7,
            "squeeze_dB": 0.0,
            "s_min_um": 6.9,
            "ds_metrology_m": 10.0e-9,
            "dh_rel": 5.0e-4,
            "seis_scale": 1.0,
            "total_days": 30.0,
            "n_sep_steps": 15,
        },
        "stage2_20mK_10dB_squeezed": {
            "T_K": 0.020,
            "Q": 5.0e7,
            "squeeze_dB": 10.0,
            "s_min_um": 6.9,
            "ds_metrology_m": 10.0e-9,
            "dh_rel": 5.0e-4,
            "seis_scale": 1.0,
            "total_days": 30.0,
            "n_sep_steps": 15,
        },
    }

    results_by_stage = {}
    for stage_name, cfg in configs.items():
        s_nn_th = 4.0 * K_B * cfg["T_K"] * i_zz * omega_0 / cfg["Q"]
        s_nn_q_fine = caves_braginsky_quantum_torque_psd(
            i_zz, omega_0, cfg["Q"], omega_fine, cfg["squeeze_dB"]
        )
        s_nn_q_coarse = caves_braginsky_quantum_torque_psd(
            i_zz, omega_0, cfg["Q"], omega_coarse, cfg["squeeze_dB"]
        )
        s_nn_seis = (asd_seis_cas * cfg["seis_scale"]) ** 2

        asd_fine = math.sqrt(s_nn_th + s_nn_q_fine + s_nn_seis)
        asd_coarse = math.sqrt(s_nn_th + s_nn_q_coarse + s_nn_seis)

        t_per_step = (cfg["total_days"] * 86400.0) / cfg["n_sep_steps"]
        sigma_stat_fine = asd_fine / math.sqrt(t_per_step)
        sigma_stat_coarse = asd_coarse / math.sqrt(t_per_step)

        s_grid = np.geomspace(cfg["s_min_um"] * 1e-6, 120.0e-6, cfg["n_sep_steps"])
        ds_fd = 1.0e-9

        n_newt_fine = np.array([
            fourier_bessel_annulus_torque(
                200, 4.5e-3, 7.2e-3, s, delta_rho, delta_rho, 18.0e-6, 18.0e-6, True, True, None
            )
            for s in s_grid
        ])
        dn_ds_fine = np.array([
            (
                fourier_bessel_annulus_torque(
                    200, 4.5e-3, 7.2e-3, s + ds_fd, delta_rho, delta_rho, 18.0e-6, 18.0e-6, True, True, None
                )
                - n_newt_fine[idx]
            )
            / ds_fd
            for idx, s in enumerate(s_grid)
        ])

        n_newt_coarse = np.array([
            fourier_bessel_annulus_torque(
                48, 7.6e-3, 9.8e-3, s, delta_rho, delta_rho, 35.0e-6, 35.0e-6, True, True, None
            )
            for s in s_grid
        ])
        dn_ds_coarse = np.array([
            (
                fourier_bessel_annulus_torque(
                    48, 7.6e-3, 9.8e-3, s + ds_fd, delta_rho, delta_rho, 35.0e-6, 35.0e-6, True, True, None
                )
                - n_newt_coarse[idx]
            )
            / ds_fd
            for idx, s in enumerate(s_grid)
        ])

        var_fine = sigma_stat_fine**2 + (cfg["ds_metrology_m"] * dn_ds_fine) ** 2
        var_coarse = sigma_stat_coarse**2 + (cfg["ds_metrology_m"] * dn_ds_coarse) ** 2

        alpha_95_curve = []
        alpha_stat_only_curve = []

        for lam_um in lambdas_um:
            lam_m = float(lam_um) * 1e-6
            y_fine = np.array([
                fourier_bessel_annulus_torque(
                    200, 4.5e-3, 7.2e-3, s, delta_rho, delta_rho, 18.0e-6, 18.0e-6, True, True, lam_m
                )
                for s in s_grid
            ])
            y_coarse = np.array([
                fourier_bessel_annulus_torque(
                    48, 7.6e-3, 9.8e-3, s, delta_rho, delta_rho, 35.0e-6, 35.0e-6, True, True, lam_m
                )
                for s in s_grid
            ])

            y_vec = np.concatenate([y_fine, y_coarse])
            g_nuis = np.concatenate([n_newt_fine, n_newt_coarse])
            w_inv = 1.0 / np.concatenate([var_fine, var_coarse])

            f_aa = float(np.sum(w_inv * y_vec * y_vec))
            f_ae = float(np.sum(w_inv * y_vec * g_nuis))
            sigma_eta = 2.0 * cfg["dh_rel"]
            f_ee = float(np.sum(w_inv * g_nuis * g_nuis)) + 1.0 / (sigma_eta**2)

            f_eff = max(f_aa - (f_ae**2) / f_ee, 1e-60)
            alpha_95 = 1.96 / math.sqrt(f_eff)

            f_stat = float(
                np.sum((y_fine**2) / (sigma_stat_fine**2))
                + np.sum((y_coarse**2) / (sigma_stat_coarse**2))
            )
            alpha_95_stat = 1.96 / math.sqrt(max(f_stat, 1e-60))

            alpha_95_curve.append(alpha_95)
            alpha_stat_only_curve.append(alpha_95_stat)

        arr_a = np.array(alpha_95_curve)
        cross_idx = np.where(arr_a <= 1.0)[0]
        if len(cross_idx) > 0 and cross_idx[0] > 0:
            i0 = cross_idx[0] - 1
            i1 = cross_idx[0]
            t_frac = (0.0 - math.log10(arr_a[i0])) / (
                math.log10(arr_a[i1]) - math.log10(arr_a[i0])
            )
            lam_alpha1 = 10.0 ** (
                math.log10(lambdas_um[i0])
                + t_frac * (math.log10(lambdas_um[i1]) - math.log10(lambdas_um[i0]))
            )
        else:
            lam_alpha1 = None

        def interp_at(target_um: float) -> float:
            return float(
                10.0 ** np.interp(math.log10(target_um), np.log10(lambdas_um), np.log10(arr_a))
            )

        results_by_stage[stage_name] = {
            "T_K": cfg["T_K"],
            "Q": cfg["Q"],
            "squeeze_dB": cfg["squeeze_dB"],
            "s_min_um": cfg["s_min_um"],
            "asd_thermal_Nm_rtHz": math.sqrt(s_nn_th),
            "asd_quantum_fine_Nm_rtHz": math.sqrt(s_nn_q_fine),
            "asd_quantum_coarse_Nm_rtHz": math.sqrt(s_nn_q_coarse),
            "asd_seismic_casimir_Nm_rtHz": math.sqrt(s_nn_seis),
            "asd_total_fine_Nm_rtHz": asd_fine,
            "asd_total_coarse_Nm_rtHz": asd_coarse,
            "sigma_stat_fine_per_step_Nm": sigma_stat_fine,
            "N_newt_fine_smin_Nm": float(n_newt_fine[0]),
            "N_newt_coarse_smin_Nm": float(n_newt_coarse[0]),
            "lambda_at_alpha_eq_1_um": round(lam_alpha1, 2) if lam_alpha1 else None,
            "alpha95_at_1um": interp_at(1.0),
            "alpha95_at_2um": interp_at(2.0),
            "alpha95_at_3um": interp_at(3.0),
            "alpha95_at_5um": interp_at(5.0),
            "alpha95_at_10um": interp_at(10.0),
            "alpha95_at_20um": interp_at(20.0),
            "alpha95_at_38p6um": interp_at(38.6),
            "lambdas_um": [round(float(x), 4) for x in lambdas_um],
            "alpha95": [float(x) for x in alpha_95_curve],
            "alpha95_stat_only": [float(x) for x in alpha_stat_only_curve],
        }

    return {
        "puck_mass_mg": round(m_total * 1e6, 3),
        "puck_Izz_kg_m2": i_zz,
        "f_torsion_Hz": f_torsion,
        "f_rot_Hz": f_rot,
        "f_coarse_48w_Hz": 48.0 * f_rot,
        "f_fine_200w_Hz": 200.0 * f_rot,
        "stages": results_by_stage,
    }


def published_exclusion_curves() -> dict:
    """
    Unified digitized 95% CL |alpha|(lambda) exclusion curves matching Figure 2a
    (`audit_weakening_and_fab_cliffs.py`):
      - Chen et al. (IUPUI), Phys. Rev. Lett. 116, 221102 (2016), Fig. 4
      - Geraci et al. (Stanford), Phys. Rev. D 78, 022002 (2008), Table V
      - Blakemore et al., Phys. Rev. D 104, 062003 (2021); Venugopalan et al., Sci. Rep. 16, 5180 (2026)
      - Lee et al. (Eot-Wash), Phys. Rev. Lett. 124, 101101 (2020), Fig. 5
      - Tan et al. (HUST), Phys. Rev. Lett. 124, 051301 (2020), Fig. 4
    """
    return {
        "IUPUI_2016_Chen_Decca": [
            (0.5, 1.4e7),
            (1.0, 1.8e6),
            (2.0, 6.5e4),
            (4.0, 1.8e4),
            (6.0, 9.5e3),
            (8.0, 6.5e3),
            (12.0, 4.5e3),
            (20.0, 3.5e3),
        ],
        "Stanford_2008_Geraci_TableV": [
            (3.0, 1.4e4),
            (4.18, 3.8e3),
            (6.0, 1.2e3),
            (10.0, 3.4e2),
            (18.0, 1.1e2),
            (34.0, 4.5e1),
            (66.0, 2.5e1),
            (100.0, 2.0e1),
        ],
        "Stanford_2021_Blakemore_MS": [
            (1.5, 1.0e11),
            (2.0, 1.5e10),
            (3.0, 1.5e9),
            (5.0, 2.5e8),
            (10.0, 8.5e7),
            (20.0, 5.5e7),
            (50.0, 4.5e7),
            (100.0, 4.2e7),
        ],
        "Stanford_2026_Venugopalan_MS": [
            (1.0, 6.0e10),
            (2.0, 2.2e8),
            (3.0, 4.0e7),
            (5.0, 1.0e7),
            (10.0, 1.6e6),
            (20.0, 1.25e6),
            (50.0, 1.15e6),
            (100.0, 1.15e6),
        ],
        "EotWash_2020_Lee_Adelberger": [
            (5.0, 1.7e3),
            (7.1, 3.8e2),
            (7.5, 3.1e2),
            (10.0, 9.2e1),
            (15.0, 1.5e1),
            (20.0, 5.2e0),
            (30.0, 1.75e0),
            (38.6, 1.0e0),
            (48.0, 6.2e-1),
            (60.0, 3.5e-1),
            (75.0, 1.9e-1),
            (100.0, 9.5e-2),
        ],
        "HUST_2020_Tan": [
            (15.0, 1.2e2),
            (25.0, 6.5e0),
            (38.6, 1.4e0),
            (48.0, 6.2e-1),
            (70.0, 1.2e-1),
            (100.0, 3.5e-2),
        ],
    }


def main() -> None:
    out_dir = Path(__file__).resolve().parent.parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    ew_bench = benchmark_eotwash_2020()
    cas_sys = casimir_patch_and_shield_systematic_budget()
    reach = compute_meissner_squeezed_noise_and_reach(cas_sys["asd_seismic_casimir_patch_Nm_rtHz"])
    pub = published_exclusion_curves()

    payload = {
        "eotwash_2020_calibration_benchmark": ew_bench,
        "casimir_patch_and_shield_budget": cas_sys,
        "iso_casimir_bilayer_twin_reach": reach,
        "published_exclusion_curves": pub,
    }
    out_json = out_dir / "iso_casimir_yukawa_results.json"
    out_json.write_text(json.dumps(payload, indent=2))

    print("=== 1. EOT-WASH 2020 CALIBRATION BENCHMARK ===")
    print(json.dumps(ew_bench, indent=2))
    print("\n=== 2. CASIMIR, PATCH & MEISSNER SHIELD BUDGET ===")
    for k, v in cas_sys.items():
        print(f"  {k}: {v:.4e}" if isinstance(v, float) and (abs(v) < 1e-2 or abs(v) > 1e4) else f"  {k}: {v}")
    print("\n=== 3. ISO-CASIMIR BILAYER TWIN (ICBT) REACH SUMMARY ===")
    for sname, sdata in reach["stages"].items():
        print(f"\n  [{sname}]")
        print(
            f"    ASD fine (50 Hz):   total={sdata['asd_total_fine_Nm_rtHz']:.3e} "
            f"(th={sdata['asd_thermal_Nm_rtHz']:.3e}, q_CB={sdata['asd_quantum_fine_Nm_rtHz']:.3e}, seis={sdata['asd_seismic_casimir_Nm_rtHz']:.3e})"
        )
        print(
            f"    ASD coarse (12 Hz): total={sdata['asd_total_coarse_Nm_rtHz']:.3e} "
            f"(th={sdata['asd_thermal_Nm_rtHz']:.3e}, q_CB={sdata['asd_quantum_coarse_Nm_rtHz']:.3e}, seis={sdata['asd_seismic_casimir_Nm_rtHz']:.3e})"
        )
        print(f"    Gravitational-strength boundary (|alpha|=1): lambda = {sdata['lambda_at_alpha_eq_1_um']} um (vs 38.6 um Eot-Wash 2020)")
        print(f"    |alpha|_95 at  1.0 um: {sdata['alpha95_at_1um']:.3e} (vs 1.8e6 IUPUI 2016)")
        print(f"    |alpha|_95 at  2.0 um: {sdata['alpha95_at_2um']:.3e} (vs 6.5e4 IUPUI 2016, 2.2e8 Stanford 2026)")
        print(f"    |alpha|_95 at  5.0 um: {sdata['alpha95_at_5um']:.3e} (vs 1.7e3 Eot-Wash 2020, 1.0e7 Stanford 2026)")
        print(f"    |alpha|_95 at 10.0 um: {sdata['alpha95_at_10um']:.3e} (vs 9.2e1 Eot-Wash 2020)")
        print(f"    |alpha|_95 at 20.0 um: {sdata['alpha95_at_20um']:.3e} (vs 5.2e0 Eot-Wash 2020)")
        print(f"    |alpha|_95 at 38.6 um: {sdata['alpha95_at_38p6um']:.3e} (vs 1.0e0 Eot-Wash 2020)")


if __name__ == "__main__":
    main()
