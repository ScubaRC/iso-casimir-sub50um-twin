# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Fast-Vectorized (<1s) ICBT v2 (Post-Break-Test Hardened Architecture) Exact 3D Cylindrical
Hankel-Bessel, Thermal-Balance, Eddy/Johnson-Verified, and 2-Nuisance (eta_scale, Delta_s0) Solver.
Precomputes the radial Bessel form factor F_n(k) = int_{r_in}^{r_out} r J_n(k r) dr once per track.
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import jv

G_SI = 6.67430e-11
HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
K_B = 1.380649e-23
SIGMA_SB = 5.670374419e-8
MU_0 = 4.0e-7 * math.pi
EPS_0 = 8.8541878128e-12

RHO_AU = 19300.0
RHO_SI = 2329.0
RHO_PT = 21450.0
RHO_GLUE = 1150.0
RHO_TA = 16650.0


def build_hankel_track_cache(n_sym: int, r_in: float, r_out: float, s_min_ref: float = 6.0e-6) -> tuple[np.ndarray, np.ndarray]:
    """Precomputes (k_grid, f_n_k_sq) once for an annular track [r_in, r_out]."""
    k_onset = max(5.0, 0.60 * n_sym / r_out)
    k_typ = n_sym / (0.5 * (r_in + r_out))
    k_hi = max(4.5 * k_typ, k_typ + 26.0 / s_min_ref)
    dk_lobe = math.pi / (r_out - r_in)
    n_k = min(5000, max(1800, int(math.ceil((k_hi - k_onset) / (dk_lobe / 10.0)))))

    k_grid = np.linspace(k_onset, k_hi, n_k)
    r_grid = np.linspace(r_in, r_out, 160)
    f_n_k = np.trapezoid(jv(n_sym, np.outer(k_grid, r_grid)) * r_grid[None, :], r_grid, axis=1)
    return k_grid, f_n_k**2


def eval_cached_hankel_torque(
    n_sym: int,
    k_grid: np.ndarray,
    fn_sq: np.ndarray,
    sep_s: np.ndarray | float,
    delta_rho: float,
    h_det: float,
    h_att: float | None = None,
    bilayer: bool = True,
    yukawa_lambda: float | None = None,
    packing_efficiency: float = 0.88,
) -> np.ndarray | float:
    """Vectorized exact 3D Hankel-Bessel evaluation across scalar or 1D array sep_s."""
    if h_att is None:
        h_att = h_det
    if yukawa_lambda is None:
        q_k = k_grid
    else:
        q_k = np.sqrt(k_grid**2 + (1.0 / yukawa_lambda) ** 2)

    if bilayer:
        i_det = (delta_rho / q_k) * ((1.0 - np.exp(-q_k * h_det)) ** 2)
        i_att = (delta_rho / q_k) * ((1.0 - np.exp(-q_k * h_att)) ** 2)
    else:
        i_det = (delta_rho / q_k) * (1.0 - np.exp(-q_k * h_det))
        i_att = (delta_rho / q_k) * (1.0 - np.exp(-q_k * h_att))

    base_k = (k_grid / q_k) * i_det * i_att * fn_sq
    s_arr = np.atleast_1d(np.asarray(sep_s, dtype=np.float64))
    integrand = np.exp(-np.outer(s_arr, q_k)) * base_k[None, :]
    res = packing_efficiency * n_sym * 8.0 * G_SI * np.trapezoid(integrand, k_grid, axis=1)
    return float(res[0]) if np.ndim(sep_s) == 0 else res


def verify_v2_physics_and_reach() -> dict:
    k_ew, fn_ew = build_hankel_track_cache(120, 19.8e-3, 26.0e-3, 52.0e-6)
    ew_120 = float(
        eval_cached_hankel_torque(
            120, k_ew, fn_ew, 52.0e-6, RHO_PT - RHO_GLUE, 54.0e-6, 99.0e-6, False, None, 0.86
        )
    )

    r_in, r_out = 3.5e-3, 10.2e-3
    area_puck = math.pi * (r_out**2 - r_in**2)
    m_si = area_puck * 220.0e-6 * RHO_SI
    m_ta_cup = area_puck * 35.0e-6 * RHO_TA
    area_fine = math.pi * (7.1e-3**2 - 4.5e-3**2)
    area_coarse = math.pi * (9.8e-3**2 - 7.7e-3**2)
    m_fine = area_fine * (2.0 * 18.0e-6) * 0.5 * (RHO_AU + RHO_SI)
    m_coarse = area_coarse * (2.0 * 35.0e-6) * 0.5 * (RHO_AU + RHO_SI)
    m_total = m_si + m_ta_cup + m_fine + m_coarse
    i_zz = 0.5 * m_total * (r_out**2 + r_in**2)

    t_bath = 0.015
    t_win = 0.022
    area_total = 2.0 * area_puck + 2.0 * math.pi * (r_out + r_in) * 0.32e-3
    p_squid_diss = 5.0e-20
    p_nfrht = 250.0 * 0.015 * SIGMA_SB * area_puck * (t_win**4 - t_bath**4)
    t_eq_v2 = (t_bath**4 + (p_squid_diss + p_nfrht) / (0.25 * SIGMA_SB * area_total)) ** 0.25
    t_design_v2 = max(0.045, round(t_eq_v2 * 1.15, 3))

    sigma_aupd = 3.5e6
    t_skins = 170.0e-9
    b_stray_gap = 1.0e-7
    r_mean = 7.2e-3
    f_0 = 30.0
    omega_0 = 2.0 * math.pi * f_0
    tau_eddy = sigma_aupd * t_skins * (area_fine + area_coarse) * (b_stray_gap**2) * (r_mean**2)
    q_eddy_v2 = (i_zz * omega_0) / tau_eddy
    asd_mag_johnson_v2 = math.sqrt(4.0 * K_B * t_design_v2 * tau_eddy)

    g1, g2 = 3.0e-6, 3.0e-6
    t_win_tot = 1.5e-6 + 0.16e-6 + 2.0 * 0.085e-6
    s_min_v2 = 0.085e-6 + g1 + t_win_tot + g2 + 0.085e-6

    rim_excursion_um = (2.0 * 25.0e-6 * r_out) * 1e6
    p_cas_g1 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * g1**4)
    dp_cte_90nm = 4.0 * p_cas_g1 * (90.0e-9 / g1)
    t_mem = 1.0e9 * 1.5e-6
    k_eff_200 = math.sqrt((200.0 / 5.8e-3) ** 2 + (math.pi / 2.6e-3) ** 2)
    dz_win_cte = dp_cte_90nm / (t_mem * k_eff_200**2)
    p_cas_g2 = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * g2**4)
    n_cas_leak_v2 = 4.0 * p_cas_g2 * (dz_win_cte / g2) * area_fine * 5.8e-3 * 5.0e-3

    p_patch_g2 = (EPS_0 * (5.0e-3**2) / (2.0 * g2**2)) * ((200.0e-9 / g2) ** 2)
    grad_p = 4.0 * (p_cas_g2 + p_patch_g2) / g2
    asd_seis_v2 = grad_p * (area_fine + area_coarse) * r_mean * 1.0e-4 * 2.5e-13

    drho = RHO_AU - RHO_SI
    lambdas_um = np.geomspace(0.5, 100.0, 100)

    k_fine, fn_fine = build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    k_coarse, fn_coarse = build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)

    stages_cfg = {
        "v2_stage1_4K_unsqueezed": {
            "T_K": 4.2,
            "Q": 2.0e6,
            "squeeze_dB": 0.0,
            "s_min_um": 9.5,
            "ds_rand_m": 20.0e-9,
            "sigma_s0_corr_m": 45.0e-9,
            "dh_rel": 1.5e-3,
            "days": 14.0,
            "n_steps": 12,
        },
        "v2_stage2_45mK_10dB_JPA_squeezed": {
            "T_K": t_design_v2,
            "Q": 1.0e7,
            "squeeze_dB": 10.0,
            "s_min_um": 8.0,
            "ds_rand_m": 10.0e-9,
            "sigma_s0_corr_m": 30.0e-9,
            "dh_rel": 5.0e-4,
            "days": 30.0,
            "n_steps": 15,
        },
    }

    f_rot = 0.25
    w_coarse = 2.0 * math.pi * (48.0 * f_rot)
    w_fine = 2.0 * math.pi * (200.0 * f_rot)

    stages_out = {}
    for sname, cfg in stages_cfg.items():
        s_th = 4.0 * K_B * cfg["T_K"] * i_zz * omega_0 / cfg["Q"]
        s_q_fine = (
            2.0 * HBAR * i_zz * math.sqrt((omega_0**2 - w_fine**2) ** 2 + (omega_0 * w_fine / cfg["Q"]) ** 2)
            * (10.0 ** (-cfg["squeeze_dB"] / 10.0))
        )
        s_q_coarse = (
            2.0 * HBAR * i_zz * math.sqrt((omega_0**2 - w_coarse**2) ** 2 + (omega_0 * w_coarse / cfg["Q"]) ** 2)
            * (10.0 ** (-cfg["squeeze_dB"] / 10.0))
        )
        asd_f = math.sqrt(s_th + s_q_fine + asd_seis_v2**2 + asd_mag_johnson_v2**2)
        asd_c = math.sqrt(s_th + s_q_coarse + asd_seis_v2**2 + asd_mag_johnson_v2**2)

        t_step = (cfg["days"] * 86400.0) / cfg["n_steps"]
        sig_f = asd_f / math.sqrt(t_step)
        sig_c = asd_c / math.sqrt(t_step)

        s_grid = np.geomspace(cfg["s_min_um"] * 1e-6, 120.0e-6, cfg["n_steps"])
        ds_fd = 2.0e-9

        nf = eval_cached_hankel_torque(200, k_fine, fn_fine, s_grid, drho, 18e-6, None, True, None)
        dnf = (eval_cached_hankel_torque(200, k_fine, fn_fine, s_grid + ds_fd, drho, 18e-6, None, True, None) - nf) / ds_fd

        nc = eval_cached_hankel_torque(48, k_coarse, fn_coarse, s_grid, drho, 35e-6, None, True, None)
        dnc = (eval_cached_hankel_torque(48, k_coarse, fn_coarse, s_grid + ds_fd, drho, 35e-6, None, True, None) - nc) / ds_fd

        g_scale = np.concatenate([nf, nc])
        g_s0 = np.concatenate([dnf, dnc])
        var_vec = np.concatenate([
            sig_f**2 + (cfg["ds_rand_m"] * dnf) ** 2,
            sig_c**2 + (cfg["ds_rand_m"] * dnc) ** 2,
        ])
        w_inv = 1.0 / var_vec
        sig_eta = 2.0 * cfg["dh_rel"]
        sig_s0 = cfg["sigma_s0_corr_m"]

        a95_2nuis = []
        for lam_um in lambdas_um:
            lam_m = float(lam_um) * 1e-6
            yf = eval_cached_hankel_torque(200, k_fine, fn_fine, s_grid, drho, 18e-6, None, True, lam_m)
            yc = eval_cached_hankel_torque(48, k_coarse, fn_coarse, s_grid, drho, 35e-6, None, True, lam_m)
            yv = np.concatenate([yf, yc])

            X = np.column_stack([yv, g_scale, g_s0])
            F = (X.T * w_inv) @ X
            F[1, 1] += 1.0 / (sig_eta**2)
            F[2, 2] += 1.0 / (sig_s0**2)
            C = np.linalg.inv(F)
            a95_2nuis.append(1.96 * math.sqrt(max(float(C[0, 0]), 1e-60)))

        arr_a = np.array(a95_2nuis)
        cross = np.where(arr_a <= 1.0)[0]
        if len(cross) > 0 and cross[0] > 0:
            i0, i1 = cross[0] - 1, cross[0]
            tf = (0.0 - math.log10(arr_a[i0])) / (math.log10(arr_a[i1]) - math.log10(arr_a[i0]))
            lam1 = 10.0 ** (math.log10(lambdas_um[i0]) + tf * (math.log10(lambdas_um[i1]) - math.log10(lambdas_um[i0])))
        else:
            lam1 = None

        def at_l(lu: float) -> float:
            return float(10.0 ** np.interp(math.log10(lu), np.log10(lambdas_um), np.log10(arr_a)))

        stages_out[sname] = {
            "T_K": cfg["T_K"],
            "Q": cfg["Q"],
            "squeeze_dB": cfg["squeeze_dB"],
            "s_min_um": cfg["s_min_um"],
            "sigma_s0_corr_nm": round(cfg["sigma_s0_corr_m"] * 1e9, 1),
            "asd_thermal_Nm_rtHz": math.sqrt(s_th),
            "asd_quantum_fine_Nm_rtHz": math.sqrt(s_q_fine),
            "asd_quantum_coarse_Nm_rtHz": math.sqrt(s_q_coarse),
            "asd_total_fine_Nm_rtHz": asd_f,
            "asd_total_coarse_Nm_rtHz": asd_c,
            "sigma_stat_fine_per_step_Nm": sig_f,
            "lambda_at_alpha_eq_1_um": round(lam1, 2) if lam1 else None,
            "alpha95_at_1um": at_l(1.0),
            "alpha95_at_2um": at_l(2.0),
            "alpha95_at_3um": at_l(3.0),
            "alpha95_at_5um": at_l(5.0),
            "alpha95_at_10um": at_l(10.0),
            "alpha95_at_20um": at_l(20.0),
            "alpha95_at_38p6um": at_l(38.6),
            "lambdas_um": [round(float(x), 4) for x in lambdas_um],
            "alpha95_2nuisance_hankel": [float(x) for x in a95_2nuis],
        }

    return {
        "eotwash_120w_exact_hankel_fNm": round(ew_120 * 1e15, 3),
        "puck_mass_mg": round(m_total * 1e6, 3),
        "puck_Izz_kg_m2": i_zz,
        "verified_UHV_T_eq_K": round(t_eq_v2, 4),
        "conservative_design_T_K": t_design_v2,
        "q_eddy_AuPd_top_cup": q_eddy_v2,
        "asd_mag_johnson_Nm_rtHz": asd_mag_johnson_v2,
        "asd_seismic_casimir_patch_Nm_rtHz": asd_seis_v2,
        "s_min_v2_um": round(s_min_v2 * 1e6, 3),
        "rim_excursion_at_25urad_um": round(rim_excursion_um, 3),
        "clearance_safety_factor": round((g1 * 1e6) / rim_excursion_um, 2),
        "ribbed_window_90nm_CTE_deflection_m": dz_win_cte,
        "ribbed_window_casimir_leak_torque_Nm": n_cas_leak_v2,
        "stages": stages_out,
    }


def main() -> None:
    out_dir = Path("/root/.gemini/antigravity/brain/ab3a1253-d3f8-4391-a963-5dfa361bc31a/scratch/iso_casimir_twin")
    res = verify_v2_physics_and_reach()
    (out_dir / "icbt_v2_hardened_results.json").write_text(json.dumps(res, indent=2))
    print(f"Fast vectorized v2 run complete! lambda(|alpha|=1): Stage-1 = {res['stages']['v2_stage1_4K_unsqueezed']['lambda_at_alpha_eq_1_um']} um, Stage-2 = {res['stages']['v2_stage2_45mK_10dB_JPA_squeezed']['lambda_at_alpha_eq_1_um']} um")


if __name__ == "__main__":
    main()
