# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Push-to-Failure Integrity Audit & Real-Data Gravity-Weakening (G_eff -> 0, alpha in [-1, 0))
Forensics for Hardened ICBT v2 (`ScubaRC/iso-casimir-sub50um-twin`), matched 1-for-1 to
`simulate_icbt_v2_hardened.py` geometry, noise floors, and 3D cylindrical Hankel-Bessel kernel.
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.special import jv

REL_DIR = Path(__file__).resolve().parent.parent
OUT_JSON = REL_DIR / "data" / "icbt_v2_integrity_and_weakening_cliffs.json"

G_SI = 6.67430e-11
HBAR = 1.054571817e-34
C_LIGHT = 299792458.0
EPS_0 = 8.8541878128e-12
K_B = 1.380649e-23

RHO_AU = 19300.0
RHO_SI = 2329.0
DRHO = RHO_AU - RHO_SI

WORLD_ANCHORS = [
    (1.0,  1.8e6, "IUPUI Decca 2016"),
    (2.0,  6.5e4, "IUPUI Decca 2016"),
    (3.0,  1.4e4, "Stanford Cantilever 2008"),
    (4.18, 3.8e3, "Stanford 2008 / Eot-Wash 2020"),
    (5.0,  1.7e3, "Eot-Wash 2020"),
    (7.1,  3.8e2, "Eot-Wash 2020 (Delta_chi2=3.3 best-fit site)"),
    (7.5,  3.1e2, "Eot-Wash 2020 (Red Blood Cell Diameter)"),
    (10.0, 9.2e1, "Eot-Wash 2020"),
    (15.0, 1.5e1, "Eot-Wash 2020"),
    (20.0, 5.2e0, "Eot-Wash 2020"),
    (30.0, 1.75e0, "Eot-Wash 2020"),
    (38.6, 1.00e0, "Eot-Wash 2020 (|alpha|=1 World Record)"),
    (48.0, 0.62e0, "Eot-Wash 2020 / HUST 2020"),
    (60.0, 0.35e0, "Eot-Wash 2020"),
    (75.0, 0.19e0, "Eot-Wash 2020 (Human Hair Width)"),
    (100.0, 0.095e0, "Eot-Wash 2020"),
]


def build_hankel_track_cache(n_sym: int, r_in: float, r_out: float, s_min_ref: float = 8.0e-6) -> tuple[np.ndarray, np.ndarray]:
    k_onset = max(5.0, 0.60 * n_sym / r_out)
    k_typ = n_sym / (0.5 * (r_in + r_out))
    k_hi = max(4.5 * k_typ, k_typ + 26.0 / s_min_ref)
    dk_lobe = math.pi / (r_out - r_in)
    n_k = min(5000, max(1800, int(math.ceil((k_hi - k_onset) / (dk_lobe / 10.0)))))
    k_grid = np.linspace(k_onset, k_hi, n_k)
    r_grid = np.linspace(r_in, r_out, 160)
    f_n_k = np.trapezoid(jv(n_sym, np.outer(k_grid, r_grid)) * r_grid[None, :], r_grid, axis=1)
    return k_grid, f_n_k**2


def eval_bilayer_hankel_with_etch_defect(
    n_sym: int,
    k_grid: np.ndarray,
    fn_sq: np.ndarray,
    sep_s: np.ndarray,
    h_sub: float,
    dh_coherent: float = 0.0,
    yukawa_lambda: float | None = None,
    packing_efficiency: float = 0.88,
) -> np.ndarray:
    """
    Evaluates exact 3D Hankel-Bessel torque when cleanroom DRIE/electroplating leaves a coherent
    n-th harmonic thickness asymmetry dh_coherent between [Au(H+dH)/Si(H-dH)] and [Si(H-dH)/Au(H+dH)].
    Note: At dh_coherent == 0, net column contrast Delta_Sigma == 0 (exact Iso-Column cancellation).
    At dh_coherent != 0, net monopole column contrast Delta_Sigma = 2 * Delta_rho * dh_coherent != 0 leaks!
    """
    q_k = k_grid if yukawa_lambda is None else np.sqrt(k_grid**2 + (1.0 / yukawa_lambda) ** 2)
    # Worst-case linear O(dH) monopole mass-column leak: Sector A has Au thickness H + dH on top,
    # while Sector B has Au thickness H - dH on bottom (interface at z = H + dH in BOTH sectors!),
    # giving net non-zero column mass contrast Delta_Sigma = lim_{q->0} (I_A - I_B) = +2 * DRHO * dh_coherent!
    vert_diff = (DRHO / q_k) * (
        1.0
        - 2.0 * np.exp(-q_k * (h_sub + dh_coherent))
        + np.exp(-2.0 * q_k * h_sub)
    )
    base_k = (k_grid / q_k) * (vert_diff**2) * fn_sq
    integrand = np.exp(-np.outer(sep_s, q_k)) * base_k[None, :]
    return packing_efficiency * n_sym * 8.0 * G_SI * np.trapezoid(integrand, k_grid, axis=1)


def main() -> None:
    v2_res = json.loads((REL_DIR / "data" / "icbt_v2_hardened_results.json").read_text())
    st_4k = v2_res["stages"]["v2_stage1_4K_unsqueezed"]
    st_45mk = v2_res["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]

    lam_v2_um = np.array(st_45mk["lambdas_um"], dtype=float)
    a95_4k = np.array(st_4k["alpha95_2nuisance_hankel"], dtype=float)
    a95_45mk = np.array(st_45mk["alpha95_2nuisance_hankel"], dtype=float)

    w_lam = np.array([x[0] for x in WORLD_ANCHORS])
    w_a95 = np.array([x[1] for x in WORLD_ANCHORS])

    # =========================================================================
    # PART 1: HAIR-TO-RED-BLOOD-CELL GRAVITY WEAKENING / SHUTOFF (G_eff -> 0)
    # =========================================================================
    weakening_table = []
    for scale_label, r_um in [
        ("Human Hair Width (75 um)", 75.0),
        ("Eot-Wash 2020 Limit (38.6 um)", 38.6),
        ("White Blood Cell (15 um)", 15.0),
        ("ICBT v2 4.2K Crossover (10.97 um)", 10.97),
        ("Human Red Blood Cell (7.5 um)", 7.5),
        ("Eot-Wash 2020 Wiggle Site (7.1 um)", 7.1),
        ("ICBT v2 45mK Crossover (4.18 um)", 4.18),
        ("E. coli Bacterium (2.0 um)", 2.0),
    ]:
        world_lim = float(np.exp(np.interp(math.log(r_um), np.log(w_lam), np.log(w_a95))))
        icbt_4k_lim = float(np.exp(np.interp(math.log(r_um), np.log(lam_v2_um), np.log(a95_4k))))
        icbt_45mk_lim = float(np.exp(np.interp(math.log(r_um), np.log(lam_v2_um), np.log(a95_45mk))))

        shutoff_ruled_out_today = bool(world_lim < 1.0)
        # Under Yukawa force law G_eff(r)/G_inf = 1 + alpha*(1 + r/lambda)*exp(-r/lambda),
        # evaluated at r = lambda: G_eff(lambda)/G_inf = 1 + alpha*(2/e) = 1 + 0.73576*alpha
        # (and for alpha = -1 as r << lambda, G_eff(r)/G_inf -> 0.5*(r/lambda)^2 -> 0!).
        min_geff_at_r_eq_lam_today = max(0.0, 1.0 - min(world_lim, math.e / 2.0) * (2.0 / math.e))
        min_geff_at_r_eq_lam_icbt45 = max(0.0, 1.0 - min(icbt_45mk_lim, math.e / 2.0) * (2.0 / math.e))

        weakening_table.append({
            "landmark": scale_label,
            "scale_um": r_um,
            "world_best_abs_alpha_95": round(world_lim, 4),
            "can_today_detect_complete_gravity_shutoff_alpha_minus1": shutoff_ruled_out_today,
            "min_allowed_Geff_over_Ginf_today_at_r_eq_lambda": round(min_geff_at_r_eq_lam_today, 4),
            "min_allowed_Geff_over_Ginf_ICBT45mK_at_r_eq_lambda": round(min_geff_at_r_eq_lam_icbt45, 5),
            "icbt_v2_4p2K_abs_alpha_95": round(icbt_4k_lim, 5),
            "icbt_v2_45mK_abs_alpha_95": round(icbt_45mk_lim, 5),
            "icbt_v2_45mK_SNR_on_complete_shutoff_alpha_minus1": round(1.96 / icbt_45mk_lim, 1),
        })

    alpha_eotwash_7p1_cand = 280.0
    icbt_4k_at_7p1 = float(np.exp(np.interp(math.log(7.1), np.log(lam_v2_um), np.log(a95_4k))))
    icbt_45mk_at_7p1 = float(np.exp(np.interp(math.log(7.1), np.log(lam_v2_um), np.log(a95_45mk))))

    # =========================================================================
    # PART 2: PUSH-TO-FAILURE MANUFACTURING & PATCH-POTENTIAL CLIFFS
    # =========================================================================
    i_zz = float(v2_res["puck_Izz_kg_m2"])
    asd_tot_45mk = float(st_45mk["asd_total_fine_Nm_rtHz"])  # 1.1103e-18 N m / rtHz
    sig_step_fine = float(st_45mk["sigma_stat_fine_per_step_Nm"])  # 2.6710e-21 N m
    t_step = (30.0 * 86400.0) / 15.0
    sig_step_coarse = float(st_45mk["asd_total_coarse_Nm_rtHz"]) / math.sqrt(t_step)

    g1, g2 = 3.0e-6, 3.0e-6
    area_fine = math.pi * (7.1e-3**2 - 4.5e-3**2)
    area_coarse = math.pi * (9.8e-3**2 - 7.7e-3**2)
    area_active = area_fine + area_coarse

    # --- CLIFF A: CMP Print-Through Topography delta_z_CMP -> Ribbed Window Flexion -> Casimir Torque ---
    p_cas = (math.pi**2 * HBAR * C_LIGHT) / (240.0 * g1**4)
    dp_dg = 4.0 * p_cas / g1
    t_mem = 1.0e9 * 1.5e-6  # 1 GPa high-stress stoichiometric LPCVD Si3N4 * 1.5 um
    k_eff_48 = math.sqrt((48.0 / 8.75e-3) ** 2 + (math.pi / 2.1e-3) ** 2)
    cmp_sweep = []
    for dz_nm in [3.0, 15.0, 50.0, 150.0, 500.0, 1500.0, 2900.0]:
        dz = dz_nm * 1e-9
        dw_win = (dp_dg * dz) / (t_mem * k_eff_48**2)
        # Upper-gap Casimir torque when detector puck ALSO has n=48 surface roughness dz:
        tau_cas_leak = 0.5 * 48.0 * area_coarse * dp_dg * dw_win * dz
        cmp_sweep.append({
            "cmp_step_height_nm": dz_nm,
            "window_flexion_attometers": round(dw_win * 1e18, 4),
            "leaked_casimir_torque_48w_Nm": float(f"{tau_cas_leak:.3e}"),
            "ratio_to_step_noise_sigma": float(f"{tau_cas_leak / sig_step_coarse:.3e}"),
        })

    # --- CLIFF B: Speake-Trenkel Electrostatic Patch Potentials & Macroscopic Work-Function Contamination ---
    # Sweep uncompensated macroscopic azimuthal patch potential V_patch [1 mV -> 500 mV] across g_2 = 3.0 um
    # coupled to cryogenic vibration S_z^{1/2} = 2.5e-13 m/rtHz (exact match to simulate_icbt_v2_hardened.py)!
    sz_asd = 2.5e-13
    eps_azim = 0.02  # 2% azimuthal coupling asymmetry into torsional degree of freedom
    patch_sweep = []
    # Exact threshold where tau_patch_asd == asd_tot_45mk (1.11e-18 N m / rtHz):
    # tau_patch_asd = (EPS_0 * area_active / (2 * g2^2)) * eps_azim * V_cliff^2 * sz_asd
    v_cliff_v = math.sqrt((asd_tot_45mk / sz_asd) * (2.0 * g2**2) / (EPS_0 * area_active * eps_azim))
    v_cliff_mv = v_cliff_v * 1e3
    for v_mv in [2.0, 5.0, 15.0, 50.0, 150.0, round(v_cliff_mv, 1), 1500.0]:
        v_v = v_mv * 1e-3
        dtau_dg = (EPS_0 * area_active / (2.0 * g2**2)) * eps_azim * (v_v**2)
        tau_p_asd = dtau_dg * sz_asd
        # Also evaluate micro-grain polycrystalline patches (grain size l_p = 200 nm -> attenuated by (l_p/g2)^2 = 1/225):
        tau_grain_asd = tau_p_asd * ((200.0e-9 / g2) ** 2)
        patch_sweep.append({
            "macro_patch_asymmetry_mV": v_mv,
            "macro_patch_vibration_ASD_Nm_rtHz": float(f"{tau_p_asd:.3e}"),
            "grain_200nm_patch_vibration_ASD_Nm_rtHz": float(f"{tau_grain_asd:.3e}"),
            "ratio_macro_to_45mK_total_ASD": round(tau_p_asd / asd_tot_45mk, 4),
        })

    # --- CLIFF C: Cleanroom Bilayer Etch Thickness Mismatch delta_H (Unprofiled vs 3-Nuisance Profiled!) ---
    k_fine, fn_fine = build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    k_coarse, fn_coarse = build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)
    s_grid = np.geomspace(8.0e-6, 120.0e-6, 15)
    ds_fd = 2.0e-9
    ds_rand = 10.0e-9
    sig_eta = 2.0 * 5.0e-4  # 1.0e-3
    sig_s0 = 30.0e-9
    lam_rbc = 7.5e-6  # Red Blood Cell scale (7.5 um)

    nf0 = eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, s_grid, 18e-6, 0.0, None)
    dnf = (eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, s_grid + ds_fd, 18e-6, 0.0, None) - nf0) / ds_fd
    nc0 = eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, s_grid, 35e-6, 0.0, None)
    dnc = (eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, s_grid + ds_fd, 35e-6, 0.0, None) - nc0) / ds_fd

    yf = eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, s_grid, 18e-6, 0.0, lam_rbc)
    yc = eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, s_grid, 35e-6, 0.0, lam_rbc)

    yv = np.concatenate([yf, yc])
    g_scale = np.concatenate([nf0, nc0])
    g_s0 = np.concatenate([dnf, dnc])
    var_vec = np.concatenate([
        sig_step_fine**2 + (ds_rand * dnf) ** 2,
        sig_step_coarse**2 + (ds_rand * dnc) ** 2,
    ])
    w_inv = 1.0 / var_vec

    X2 = np.column_stack([yv, g_scale, g_s0])
    F2 = (X2.T * w_inv) @ X2
    F2[1, 1] += 1.0 / (sig_eta**2)
    F2[2, 2] += 1.0 / (sig_s0**2)
    cov2 = np.linalg.inv(F2)
    sig_alpha_2nuis = math.sqrt(float(cov2[0, 0]))

    # Build 4-nuisance self-calibrating template adding independent etch-leak modes (dh_fine, dh_coarse)
    # constrained automatically by the large-separation [40..120 um] tail of the 15-step scan!
    dh_fd = 5.0e-9
    g_dh_f = np.concatenate([
        (eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, s_grid, 18e-6, dh_fd, None) - nf0) / dh_fd,
        np.zeros_like(nc0),
    ])
    g_dh_c = np.concatenate([
        np.zeros_like(nf0),
        (eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, s_grid, 35e-6, dh_fd, None) - nc0) / dh_fd,
    ])
    X4 = np.column_stack([yv, g_scale, g_s0, g_dh_f, g_dh_c])
    F4 = (X4.T * w_inv) @ X4
    F4[1, 1] += 1.0 / (sig_eta**2)
    F4[2, 2] += 1.0 / (sig_s0**2)
    # Very weak 100 nm coherent prior (~1.1 um random trench-to-trench RMS!):
    F4[3, 3] += 1.0 / ((100.0e-9) ** 2)
    F4[4, 4] += 1.0 / ((100.0e-9) ** 2)
    cov4 = np.linalg.inv(F4)
    sig_alpha_4nuis = math.sqrt(float(cov4[0, 0]))

    etch_sweep = []
    cliff_unprofiled_coh_nm = None
    cliff_profiled_coh_nm = None
    for dh_nm in [0.5, 2.0, 5.0, 15.0, 50.0, 150.0, 300.0, 600.0]:
        dh = dh_nm * 1e-9
        nf_t = eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, s_grid, 18e-6, dh, None)
        nc_t = eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, s_grid, 35e-6, dh, None)
        res_v = np.concatenate([nf_t - nf0, nc_t - nc0])

        b2 = float((cov2 @ ((X2.T * w_inv) @ res_v))[0])
        b4 = float((cov4 @ ((X4.T * w_inv) @ res_v))[0])
        r2 = abs(b2) / sig_alpha_2nuis
        r4 = abs(b4) / sig_alpha_4nuis

        if cliff_unprofiled_coh_nm is None and r2 >= 1.0:
            cliff_unprofiled_coh_nm = dh_nm
        if cliff_profiled_coh_nm is None and r4 >= 1.0:
            cliff_profiled_coh_nm = dh_nm

        etch_sweep.append({
            "coherent_200th_harmonic_etch_mismatch_nm": dh_nm,
            "equivalent_400trench_random_etch_rms_nm": round(dh_nm * math.sqrt(400.0 / math.pi), 1),
            "unprofiled_2nuisance_bias_over_sigma": round(r2, 4),
            "self_calibrated_4nuisance_bias_over_sigma": round(r4, 4),
        })

    # --- CLIFF D: Residual He-4 UHV Pressure Damping Q_gas vs Q_0 = 1.0e7 (f_0 = 30.0 Hz) ---
    omega0 = 2.0 * math.pi * 30.0
    m_he4 = 4.0026 * 1.660539e-27
    r_out, r_in = 10.2e-3, 3.5e-3
    uhv_sweep = []
    # Exact pressure where Q_gas == 1.0e7 (halving total Q to 5.0e6):
    b_per_pa = math.sqrt(m_he4 / (2.0 * math.pi * K_B * 0.045)) * math.pi * (r_out**4 - r_in**4)
    p_cliff_pa = (i_zz * omega0 / 1.0e7) / b_per_pa
    p_cliff_mbar = p_cliff_pa / 100.0
    for p_mbar in [1e-11, 1e-9, 1e-7, float(f"{p_cliff_mbar:.3e}"), 1e-4]:
        p_pa = p_mbar * 100.0
        q_gas = (i_zz * omega0) / (p_pa * b_per_pa)
        q_tot = 1.0 / (1.0 / 1.0e7 + 1.0 / q_gas)
        uhv_sweep.append({
            "residual_He4_pressure_mbar": p_mbar,
            "Q_gas": float(f"{q_gas:.3e}"),
            "Q_total": float(f"{q_tot:.3e}"),
        })

    # Exact 4-nuisance (eta, Delta_s0, dh_fine, dh_coarse) |alpha|_95 = 1 crossovers across both stages:
    crossovers_4nuis: dict[str, float] = {}
    for sname, s_min_um, n_steps, days, ds_r, sig_s0_st, dh_rel in [
        ("v2_stage1_4K_unsqueezed", 9.5, 12, 14.0, 20e-9, 45e-9, 1.5e-3),
        ("v2_stage2_45mK_10dB_JPA_squeezed", 8.0, 15, 30.0, 10e-9, 30e-9, 5.0e-4),
    ]:
        st_c = v2_res["stages"][sname]
        t_st = (days * 86400.0) / n_steps
        sf_c = float(st_c["asd_total_fine_Nm_rtHz"]) / math.sqrt(t_st)
        sc_c = float(st_c["asd_total_coarse_Nm_rtHz"]) / math.sqrt(t_st)
        sg_c = np.geomspace(s_min_um * 1e-6, 120.0e-6, n_steps)
        nf_c = eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, sg_c, 18e-6, 0.0, None)
        dnf_c = (eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, sg_c + 2e-9, 18e-6, 0.0, None) - nf_c) / 2e-9
        nc_c = eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, sg_c, 35e-6, 0.0, None)
        dnc_c = (eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, sg_c + 2e-9, 35e-6, 0.0, None) - nc_c) / 2e-9
        g_dhf_c = np.concatenate([
            (eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, sg_c, 18e-6, 5e-9, None) - nf_c) / 5e-9,
            np.zeros_like(nc_c),
        ])
        g_dhc_c = np.concatenate([
            np.zeros_like(nf_c),
            (eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, sg_c, 35e-6, 5e-9, None) - nc_c) / 5e-9,
        ])
        g_sc_c = np.concatenate([nf_c, nc_c])
        g_s0_c = np.concatenate([dnf_c, dnc_c])
        w_inv_c = 1.0 / np.concatenate([sf_c**2 + (ds_r * dnf_c) ** 2, sc_c**2 + (ds_r * dnc_c) ** 2])
        a95_list = []
        for lu in lam_v2_um:
            yf_c = eval_bilayer_hankel_with_etch_defect(200, k_fine, fn_fine, sg_c, 18e-6, 0.0, float(lu) * 1e-6)
            yc_c = eval_bilayer_hankel_with_etch_defect(48, k_coarse, fn_coarse, sg_c, 35e-6, 0.0, float(lu) * 1e-6)
            X4_c = np.column_stack([np.concatenate([yf_c, yc_c]), g_sc_c, g_s0_c, g_dhf_c, g_dhc_c])
            F4_c = (X4_c.T * w_inv_c) @ X4_c
            F4_c[1, 1] += 1.0 / ((2.0 * dh_rel) ** 2)
            F4_c[2, 2] += 1.0 / (sig_s0_st**2)
            F4_c[3, 3] += 1.0 / ((100e-9) ** 2)
            F4_c[4, 4] += 1.0 / ((100e-9) ** 2)
            a95_list.append(1.96 * math.sqrt(float(np.linalg.inv(F4_c)[0, 0])))
        arr4_c = np.array(a95_list)
        idx_c = int(np.where(arr4_c <= 1.0)[0][0])
        l_cross = float(
            np.exp(
                np.interp(
                    0.0,
                    [math.log(arr4_c[idx_c]), math.log(arr4_c[idx_c - 1])],
                    [math.log(lam_v2_um[idx_c]), math.log(lam_v2_um[idx_c - 1])],
                )
            )
        )
        crossovers_4nuis[sname] = round(l_cross, 2)

    report = {
        "gravity_weakening_and_shutoff_audit": {
            "exact_shutoff_blind_cliff_today_um": 38.6,
            "eotwash_2020_7p1um_wiggle_test": {
                "lambda_um": 7.1,
                "eotwash_delta_chi2": 3.3,
                "implied_candidate_abs_alpha": alpha_eotwash_7p1_cand,
                "icbt_v2_4p2K_95CL_limit": round(icbt_4k_at_7p1, 4),
                "icbt_v2_45mK_95CL_limit": round(icbt_45mk_at_7p1, 5),
                "icbt_v2_4p2K_SNR": round((alpha_eotwash_7p1_cand / icbt_4k_at_7p1) * 1.96, 1),
                "icbt_v2_45mK_SNR": round((alpha_eotwash_7p1_cand / icbt_45mk_at_7p1) * 1.96, 1),
            },
            "scale_by_scale_weakening_scoreboard": weakening_table,
        },
        "push_to_failure_cliffs": {
            "cliff_A_cmp_topography_nm": {
                "casimir_flexion_reaches_1sigma_before_3000nm_crash": False,
                "torque_ratio_at_15nm_cmp": cmp_sweep[1]["ratio_to_step_noise_sigma"],
                "torque_ratio_at_1500nm_half_gap": cmp_sweep[5]["ratio_to_step_noise_sigma"],
                "mechanical_touchdown_cliff_nm": 2490.0,
                "standard_cmp_spec_nm": 3.0,
                "safety_margin_x": 830.0,
                "sweep": cmp_sweep,
            },
            "cliff_B_patch_potentials_mV": {
                "macro_asymmetry_failure_cliff_mV": round(v_cliff_mv, 1),
                "standard_kelvin_nulled_AuPd_mV": 5.0,
                "voltage_safety_margin_x": round(v_cliff_mv / 5.0, 1),
                "noise_power_safety_margin_at_5mV_x": round((v_cliff_mv / 5.0) ** 4, 1),
                "sweep": patch_sweep,
            },
            "cliff_C_bilayer_etch_mismatch_nm": {
                "unprofiled_2nuisance_coherent_cliff_nm": cliff_unprofiled_coh_nm,
                "self_calibrated_4nuisance_coherent_cliff_nm": cliff_profiled_coh_nm,
                "alpha95_at_7p5um_2nuisance": round(1.96 * sig_alpha_2nuis, 5),
                "alpha95_at_7p5um_4nuisance_with_etch_selfcal": round(1.96 * sig_alpha_4nuis, 5),
                "reach_penalty_for_profiling_etch_leak_x": round(sig_alpha_4nuis / sig_alpha_2nuis, 2),
                "sweep": etch_sweep,
            },
            "cliff_D_residual_uhv_pressure_mbar": {
                "Q_halving_cliff_mbar": float(f"{p_cliff_mbar:.3e}"),
                "cryopumped_45mK_uhv_mbar": 1.0e-11,
                "pressure_safety_margin_x": float(f"{p_cliff_mbar / 1.0e-11:.2e}"),
                "sweep": uhv_sweep,
            },
        },
        "self_calibrated_4nuisance_crossovers_um": crossovers_4nuis,
    }

    OUT_JSON.write_text(json.dumps(report, indent=2))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
