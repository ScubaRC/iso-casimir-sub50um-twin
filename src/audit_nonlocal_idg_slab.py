# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
# ]
# ///
"""
Finite-Slab 3D Cylindrical erfc Green's Function Sensitivity Analysis for Nonlocal
Infinite-Derivative Gravity (IDG) in the Cryogenic Iso-Casimir Bilayer Torsion Apparatus.

Extends the static point-mass nonlocal IDG potential Phi(r) = -(G M / r) erf(r / (2 l_c))
derived by Edholm, Koshelev & Mazumdar (2016, Phys. Rev. D 94, 104033) and analyzed by
Perivolaropoulos (2017, Phys. Rev. D 95, 084050) to finite-thickness annular gratings across
a nonzero face-to-face separation s, comparing Eot-Wash 2020 (s_min = 52 um) against the
simulated ICBT v2 bilayer design (s_min = 8.0 um, 4.2 K and 45 mK, 4-nuisance etch-calibrated).
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.special import erfc, erfcx, jv

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

G_0 = 6.67430e-11
RHO_AU = 19300.0
RHO_SI = 2329.0
DRHO = RHO_AU - RHO_SI

WORLD_YUKAWA_95 = [
    (1.0, 1.80e6),
    (2.0, 6.50e4),
    (3.0, 1.40e4),
    (4.18, 3.80e3),
    (5.0, 1.70e3),
    (7.1, 3.80e2),
    (7.5, 3.10e2),
    (10.0, 92.0),
    (15.0, 15.0),
    (18.05, 7.25),
    (18.79, 6.32),
    (20.0, 5.20),
    (30.0, 1.75),
    (38.6, 1.00),
    (48.0, 0.62),
    (60.0, 0.35),
    (75.0, 0.19),
    (100.0, 0.095),
]


def igf_vertical_green(k_perp: np.ndarray, dz: np.ndarray, lc: float) -> np.ndarray:
    """
    Overflow-safe exact 1D vertical Fourier transform of the 3D nonlocal IDG propagator:
      I_GF(k, dz; lc) = (1/pi) * int_{-inf}^{+inf} exp(-lc^2*(k^2 + kz^2)) * exp(i*kz*dz) / (k^2 + kz^2) dkz
                      = [exp(-k*dz)*erfc(lc*k - dz/(2*lc)) + exp(+k*dz)*erfc(lc*k + dz/(2*lc))] / (2*k)
    """
    k = np.asarray(k_perp, dtype=float)
    z = np.asarray(dz, dtype=float)
    if lc <= 0.0:
        return np.exp(-k * z) / k
    a = lc * k
    b = z / (2.0 * lc)
    u_minus = a - b
    u_plus = a + b
    gauss_pref = np.exp(-(a**2) - (b**2))
    term1 = np.where(
        u_minus >= 0.0,
        gauss_pref * erfcx(np.maximum(u_minus, 0.0)),
        np.exp(-k * z) * erfc(np.minimum(u_minus, 0.0)),
    )
    term2 = gauss_pref * erfcx(u_plus)
    return 0.5 * (term1 + term2) / k


def verify_igf_quadrature() -> dict[str, float | bool]:
    test_cases = [
        (4.0e4, 8.0e-6, 18.4e-6),
        (1.5e4, 25.0e-6, 18.4e-6),
        (8.0e3, 60.0e-6, 18.4e-6),
        (1.2e5, 10.0e-6, 18.4e-6),
    ]
    max_rel_err = 0.0
    for kp, dz, lc in test_cases:
        ana = float(igf_vertical_green(np.array([kp]), np.array([dz]), lc)[0])
        num, _ = quad(
            lambda kz: (2.0 / math.pi)
            * math.exp(-(lc**2) * (kp**2 + kz**2))
            * math.cos(kz * dz)
            / (kp**2 + kz**2),
            0.0,
            25.0 / lc,
            limit=400,
            epsabs=1e-18,
            epsrel=1e-13,
        )
        max_rel_err = max(max_rel_err, abs(ana - num) / max(abs(num), 1e-30))
    return {
        "max_relative_quadrature_error": max_rel_err,
        "verified_machine_precision": bool(max_rel_err < 1e-11),
    }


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


def eval_bilayer_newton_or_yukawa(
    n_sym: int,
    k_grid: np.ndarray,
    fn_sq: np.ndarray,
    sep_s: np.ndarray,
    h_sub: float,
    dh_coherent: float = 0.0,
    yukawa_lambda: float | None = None,
    packing_efficiency: float = 0.88,
) -> np.ndarray:
    q_k = k_grid if yukawa_lambda is None else np.sqrt(k_grid**2 + (1.0 / yukawa_lambda) ** 2)
    vert_diff = (DRHO / q_k) * (1.0 - 2.0 * np.exp(-q_k * (h_sub + dh_coherent)) + np.exp(-2.0 * q_k * h_sub))
    base_k = (k_grid / q_k) * (vert_diff**2) * fn_sq
    integrand = np.exp(-np.outer(sep_s, q_k)) * base_k[None, :]
    return packing_efficiency * n_sym * 8.0 * G_0 * np.trapezoid(integrand, k_grid, axis=1)


def eval_bilayer_nonlocal_idg_anomaly(
    n_sym: int,
    k_grid: np.ndarray,
    fn_sq: np.ndarray,
    sep_s: np.ndarray,
    h_sub: float,
    lc: float,
    n_z: int = 16,
    packing_efficiency: float = 0.88,
) -> np.ndarray:
    xi, wi = np.polynomial.legendre.leggauss(n_z)
    segs = [
        (0.0, h_sub, lambda u: u),
        (h_sub, 2.0 * h_sub, lambda u: 4.0 * h_sub - 3.0 * u),
        (2.0 * h_sub, 3.0 * h_sub, lambda u: 3.0 * u - 8.0 * h_sub),
        (3.0 * h_sub, 4.0 * h_sub, lambda u: 4.0 * h_sub - u),
    ]
    u_all, w_all = [], []
    for a_s, b_s, w_fn in segs:
        u_seg = 0.5 * (b_s - a_s) * xi + 0.5 * (a_s + b_s)
        j_seg = 0.5 * (b_s - a_s) * wi
        u_all.append(u_seg)
        w_all.append(j_seg * w_fn(u_seg) * (DRHO**2))
    u_sum = np.concatenate(u_all)
    w_pair = np.concatenate(w_all)

    out_anom = np.zeros(len(sep_s), dtype=float)
    kp_row = k_grid[None, :]
    for idx_s, s_val in enumerate(sep_s):
        dz_vec = s_val + u_sum[:, None]
        delta_i = igf_vertical_green(kp_row, dz_vec, lc) - (np.exp(-kp_row * dz_vec) / kp_row)
        slab_k = w_pair @ delta_i
        out_anom[idx_s] = packing_efficiency * n_sym * 8.0 * G_0 * float(np.trapezoid(k_grid * slab_k * fn_sq, k_grid))
    return out_anom


def main() -> None:
    quad_check = verify_igf_quadrature()
    assert quad_check["verified_machine_precision"], f"Quadrature parity failed: {quad_check}"

    v2_res = json.loads((DATA_DIR / "icbt_v2_hardened_results.json").read_text())
    st_4k = v2_res["stages"]["v2_stage1_4K_unsqueezed"]
    st_45 = v2_res["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]

    t_step_4k = (14.0 * 86400.0) / 12.0
    t_step_45 = (30.0 * 86400.0) / 15.0
    sig_4k_f = float(st_4k["asd_total_fine_Nm_rtHz"]) / math.sqrt(t_step_4k)
    sig_4k_c = float(st_4k["asd_total_coarse_Nm_rtHz"]) / math.sqrt(t_step_4k)
    sig_45_f = float(st_45["asd_total_fine_Nm_rtHz"]) / math.sqrt(t_step_45)
    sig_45_c = float(st_45["asd_total_coarse_Nm_rtHz"]) / math.sqrt(t_step_45)

    k_fine, fn_fine = build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    k_coarse, fn_coarse = build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)
    s_grid_4k = np.geomspace(9.5e-6, 120.0e-6, 12)
    s_grid_45 = np.geomspace(8.0e-6, 120.0e-6, 15)

    def build_4nuis_snr_fn(s_grid: np.ndarray, sig_f: float, sig_c: float, ds_rand: float, sig_eta: float, sig_s0: float):
        nf0 = eval_bilayer_newton_or_yukawa(200, k_fine, fn_fine, s_grid, 18e-6, 0.0, None)
        nc0 = eval_bilayer_newton_or_yukawa(48, k_coarse, fn_coarse, s_grid, 35e-6, 0.0, None)
        dnf = (eval_bilayer_newton_or_yukawa(200, k_fine, fn_fine, s_grid + 2e-9, 18e-6, 0.0, None) - nf0) / 2e-9
        dnc = (eval_bilayer_newton_or_yukawa(48, k_coarse, fn_coarse, s_grid + 2e-9, 35e-6, 0.0, None) - nc0) / 2e-9
        g_sc = np.concatenate([nf0, nc0])
        g_s0 = np.concatenate([dnf, dnc])
        g_dh_f = np.concatenate([(eval_bilayer_newton_or_yukawa(200, k_fine, fn_fine, s_grid, 18e-6, 5e-9, None) - nf0) / 5e-9, np.zeros_like(nc0)])
        g_dh_c = np.concatenate([np.zeros_like(nf0), (eval_bilayer_newton_or_yukawa(48, k_coarse, fn_coarse, s_grid, 35e-6, 5e-9, None) - nc0) / 5e-9])
        w_inv = 1.0 / np.concatenate([sig_f**2 + (ds_rand * dnf) ** 2, sig_c**2 + (ds_rand * dnc) ** 2])

        def snr_for_lc(lc_m: float) -> float:
            anom = np.concatenate([
                eval_bilayer_nonlocal_idg_anomaly(200, k_fine, fn_fine, s_grid, 18e-6, lc_m, n_z=14),
                eval_bilayer_nonlocal_idg_anomaly(48, k_coarse, fn_coarse, s_grid, 35e-6, lc_m, n_z=14),
            ])
            X = np.column_stack([anom, g_sc, g_s0, g_dh_f, g_dh_c])
            F = (X.T * w_inv) @ X
            F[1, 1] += 1.0 / (sig_eta**2)
            F[2, 2] += 1.0 / (sig_s0**2)
            F[3, 3] += 1.0 / ((100e-9) ** 2)
            F[4, 4] += 1.0 / ((100e-9) ** 2)
            return 1.0 / math.sqrt(float(np.linalg.inv(F)[0, 0]))

        return snr_for_lc

    snr_4k_fn = build_4nuis_snr_fn(s_grid_4k, sig_4k_f, sig_4k_c, 20e-9, 3.0e-3, 45e-9)
    snr_45_fn = build_4nuis_snr_fn(s_grid_45, sig_45_f, sig_45_c, 10e-9, 1.0e-3, 30e-9)

    # Eot-Wash 2020 single-slab ratio (s >= 52 um, t = 55 um)
    k_ew, fn_ew = build_hankel_track_cache(120, 16.0e-3, 23.5e-3, 52.0e-6)
    s_ew = np.geomspace(52.0e-6, 200.0e-6, 10)
    w_lam = np.array([x[0] for x in WORLD_YUKAWA_95])
    w_a95 = np.array([x[1] for x in WORLD_YUKAWA_95])

    def eotwash_idg_snr(lc_um: float) -> float:
        lm = lc_um * 1e-6
        qk = np.sqrt(k_ew**2 + (1.0 / lm) ** 2)
        t_ew = 55.0e-6
        vy = ((1.0 - np.exp(-qk * t_ew)) / qk) ** 2
        ew_y = 120 * 8.0 * G_0 * (19300.0**2) * np.trapezoid(np.exp(-np.outer(s_ew, qk)) * (k_ew / qk) * vy * fn_ew, k_ew, axis=1)

        xi, wi = np.polynomial.legendre.leggauss(12)
        ua, wa = [], []
        for a_s, b_s, w_fn in [(0.0, t_ew, lambda u: u), (t_ew, 2.0 * t_ew, lambda u: 2.0 * t_ew - u)]:
            us = 0.5 * (b_s - a_s) * xi + 0.5 * (a_s + b_s)
            ua.append(us)
            wa.append(0.5 * (b_s - a_s) * wi * w_fn(us) * (19300.0**2))
        u_sum, w_pair = np.concatenate(ua), np.concatenate(wa)
        ew_gf = np.zeros(len(s_ew))
        kp_r = k_ew[None, :]
        for idx_s, sv in enumerate(s_ew):
            di = igf_vertical_green(kp_r, sv + u_sum[:, None], lm) - (np.exp(-kp_r * (sv + u_sum[:, None])) / kp_r)
            ew_gf[idx_s] = 120 * 8.0 * G_0 * float(np.trapezoid(k_ew * (w_pair @ di) * fn_ew, k_ew))
        ew_a95 = float(np.exp(np.interp(math.log(lc_um), np.log(w_lam), np.log(w_a95))))
        return (1.96 / ew_a95) * float(np.linalg.norm(ew_gf) / max(np.linalg.norm(ew_y), 1e-300))

    lc_scan = np.array([3.5, 5.0, 6.0, 8.0, 10.0, 12.5, 15.0, 18.42, 22.0, 30.0, 38.6, 48.0])
    s_ew_arr = [round(eotwash_idg_snr(float(lu)), 5) for lu in lc_scan]
    s_4k_arr = [round(snr_4k_fn(float(lu) * 1e-6), 3) for lu in lc_scan]
    s_45_arr = [round(snr_45_fn(float(lu) * 1e-6), 3) for lu in lc_scan]

    def cross_95(arr: list[float]) -> float:
        y = np.maximum(np.array(arr, dtype=float), 1e-12)
        return round(float(np.exp(np.interp(math.log(1.96), np.log(y), np.log(lc_scan)))), 2)

    out = {
        "prior_art_references": [
            "Edholm, Koshelev & Mazumdar, Phys. Rev. D 94, 104033 (2016) [arXiv:1604.01989]",
            "Perivolaropoulos, Phys. Rev. D 95, 084050 (2017) [arXiv:1611.07293]",
        ],
        "quadrature_verification": quad_check,
        "nonlocal_idg_95CL_min_detectable_lc_um": {
            "eotwash_2020_52um_foil": cross_95(s_ew_arr),
            "icbt_v2_stage1_4p2K_4nuisance": cross_95(s_4k_arr),
            "icbt_v2_stage2_45mK_4nuisance": cross_95(s_45_arr),
        },
        "benchmark_18p42um_SNR_sigma": {
            "eotwash_2020_52um_foil": s_ew_arr[7],
            "icbt_v2_stage1_4p2K_4nuisance": s_4k_arr[7],
            "icbt_v2_stage2_45mK_4nuisance": s_45_arr[7],
        },
        "lc_scan_um": lc_scan.tolist(),
        "eotwash_2020_SNR": s_ew_arr,
        "icbt_v2_4p2K_4nuisance_SNR": s_4k_arr,
        "icbt_v2_45mK_4nuisance_SNR": s_45_arr,
    }
    (DATA_DIR / "icbt_v2_nonlocal_idg_slab_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out["nonlocal_idg_95CL_min_detectable_lc_um"], indent=2))
    print("Benchmark 18.42 um SNR:", json.dumps(out["benchmark_18p42um_SNR_sigma"]))


if __name__ == "__main__":
    main()
