# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Timothy E. Herbin, Scuba Research Collective (ScubaRC)
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
#   "matplotlib>=3.8",
# ]
# ///
"""
Verifies exact 4-nuisance (eta, Delta_s0, dH_fine, dH_coarse) projected design
crossover wavelengths against pinned data/icbt_v2_integrity_and_weakening_cliffs.json
and renders the 2-panel companion figure:
  cad/icbt_v2_weakening_and_failure_cliffs.png
Panel (a): Projected ICBT v2 Signed Design Lower Bound on G_eff(r=lambda)/G_N >= 1 - (2/e)|alpha|_95(lambda)
           for |alpha| <= |alpha|_95(lambda) (display clipped at y = 0: once |alpha|_95 > e/2 ~= 1.359,
           1 - (2/e)|alpha|_95 < 0 and positive G_eff(lambda) is unconstrained), explicitly marking
           1 - 2/e ~= 0.2642 at r = lambda for alpha = -1 (while complete screening G_eff(r)/G_N -> 0
           holds only in the short-range limit r/lambda -> 0) and showing only primary-text Lee et al. (2020)
           scalar benchmarks (zero plot-read envelopes).
Panel (b): Simulated Push-to-Failure Cleanroom Cliffs (Unprofiled 2-Nuisance vs Self-Calibrated
           4-Nuisance Bilayer Etch Asymmetry dH, plus CMP, Patch-Potential, and UHV design margins).
"""

from __future__ import annotations
import json
import math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import jv

REL_DIR = Path(__file__).resolve().parent.parent
CLIFF_JSON = REL_DIR / "data" / "icbt_v2_integrity_and_weakening_cliffs.json"

G_SI = 6.67430e-11
DRHO = 19300.0 - 2329.0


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


def eval_bilayer(n_sym: int, k_grid: np.ndarray, fn_sq: np.ndarray, sep_s: np.ndarray, h_sub: float, dh: float = 0.0, lam: float | None = None) -> np.ndarray:
    q_k = k_grid if lam is None else np.sqrt(k_grid**2 + (1.0 / lam) ** 2)
    vd = (DRHO / q_k) * (1.0 - 2.0 * np.exp(-q_k * (h_sub + dh)) + np.exp(-2.0 * q_k * h_sub))
    base_k = (k_grid / q_k) * (vd**2) * fn_sq
    return 0.88 * n_sym * 8.0 * G_SI * np.trapezoid(np.exp(-np.outer(sep_s, q_k)) * base_k[None, :], k_grid, axis=1)


def main() -> None:
    v2_res = json.loads((REL_DIR / "data" / "icbt_v2_hardened_results.json").read_text(encoding="utf-8"))
    cliff_res = json.loads(CLIFF_JSON.read_text(encoding="utf-8"))

    k_fine, fn_fine = build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    k_coarse, fn_coarse = build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)

    lambdas_um = np.array(v2_res["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]["lambdas_um"], dtype=float)
    curves_4nuis = {}
    crossovers_4nuis = {}

    for sname, s_min_um, n_steps, days, ds_rand, sig_s0, dh_rel in [
        ("v2_stage1_4K_unsqueezed", 9.5, 12, 14.0, 20e-9, 45e-9, 1.5e-3),
        ("v2_stage2_45mK_10dB_JPA_squeezed", 8.0, 15, 30.0, 10e-9, 30e-9, 5.0e-4),
    ]:
        st = v2_res["stages"][sname]
        t_step = (days * 86400.0) / n_steps
        sig_f = float(st["asd_total_fine_Nm_rtHz"]) / math.sqrt(t_step)
        sig_c = float(st["asd_total_coarse_Nm_rtHz"]) / math.sqrt(t_step)
        s_grid = np.geomspace(s_min_um * 1e-6, 120.0e-6, n_steps)

        nf0 = eval_bilayer(200, k_fine, fn_fine, s_grid, 18e-6, 0.0, None)
        dnf = (eval_bilayer(200, k_fine, fn_fine, s_grid + 2e-9, 18e-6, 0.0, None) - nf0) / 2e-9
        nc0 = eval_bilayer(48, k_coarse, fn_coarse, s_grid, 35e-6, 0.0, None)
        dnc = (eval_bilayer(48, k_coarse, fn_coarse, s_grid + 2e-9, 35e-6, 0.0, None) - nc0) / 2e-9

        g_dh_f = np.concatenate([(eval_bilayer(200, k_fine, fn_fine, s_grid, 18e-6, 5e-9, None) - nf0) / 5e-9, np.zeros_like(nc0)])
        g_dh_c = np.concatenate([np.zeros_like(nf0), (eval_bilayer(48, k_coarse, fn_coarse, s_grid, 35e-6, 5e-9, None) - nc0) / 5e-9])
        g_sc = np.concatenate([nf0, nc0])
        g_s0 = np.concatenate([dnf, dnc])
        w_inv = 1.0 / np.concatenate([sig_f**2 + (ds_rand * dnf) ** 2, sig_c**2 + (ds_rand * dnc) ** 2])

        a95_4 = []
        for lu in lambdas_um:
            yf = eval_bilayer(200, k_fine, fn_fine, s_grid, 18e-6, 0.0, float(lu) * 1e-6)
            yc = eval_bilayer(48, k_coarse, fn_coarse, s_grid, 35e-6, 0.0, float(lu) * 1e-6)
            X4 = np.column_stack([np.concatenate([yf, yc]), g_sc, g_s0, g_dh_f, g_dh_c])
            F4 = (X4.T * w_inv) @ X4
            F4[1, 1] += 1.0 / ((2.0 * dh_rel) ** 2)
            F4[2, 2] += 1.0 / (sig_s0**2)
            F4[3, 3] += 1.0 / ((100e-9) ** 2)
            F4[4, 4] += 1.0 / ((100e-9) ** 2)
            a95_4.append(1.96 * math.sqrt(float(np.linalg.inv(F4)[0, 0])))
        arr4 = np.array(a95_4)
        curves_4nuis[sname] = arr4
        idx_c = int(np.where(arr4 <= 1.0)[0][0])
        l_cross = float(np.exp(np.interp(0.0, [math.log(arr4[idx_c]), math.log(arr4[idx_c - 1])], [math.log(lambdas_um[idx_c]), math.log(lambdas_um[idx_c - 1])])))
        crossovers_4nuis[sname] = round(l_cross, 2)

    pinned_cross = cliff_res.get("self_calibrated_4nuisance_crossovers_um", {})
    assert crossovers_4nuis == pinned_cross, f"4-nuisance crossover mismatch: {crossovers_4nuis} vs {pinned_cross}"
    print("Verified 4-nuisance |alpha|=1 projected crossovers (um):", crossovers_4nuis)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.1,
        "axes.titlesize": 10.1,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.4,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.35), facecolor="white")
    fig.subplots_adjust(left=0.065, right=0.98, top=0.865, bottom=0.13, wspace=0.22)
    fig.suptitle(
        "Projected ICBT v2 Design Sensitivity: Short-Range Yukawa Coupling at r = λ & Cleanroom Tolerance Cliffs",
        fontsize=11.6,
        fontweight="bold",
        y=0.962,
        color="#0F172A",
    )

    # --- Panel (a): Projected ICBT v2 Signed Lower Bound on G_eff(r=lambda)/G_N (Zero Empirical Envelopes) ---
    r_plot = np.geomspace(2.0, 100.0, 900)
    a2_45 = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(v2_res["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]["alpha95_2nuisance_hankel"])))
    a4_45 = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(curves_4nuis["v2_stage2_45mK_10dB_JPA_squeezed"])))
    a4_4k = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(curves_4nuis["v2_stage1_4K_unsqueezed"])))

    # At r = lambda, G_eff(lambda)/G_N = 1 + alpha*(2/e); for signed |alpha| <= |alpha|_95,
    # the exact algebraic lower bound is 1 - (2/e)*|alpha|_95 (negative once |alpha|_95 > e/2 ~= 1.35914).
    geff_alpha_minus1_at_lam = 1.0 - (2.0 / math.e)
    gmin_4k = 1.0 - (2.0 / math.e) * a4_4k
    gmin_45_4nuis = 1.0 - (2.0 / math.e) * a4_45
    gmin_45_2nuis = 1.0 - (2.0 / math.e) * a2_45

    ax1.fill_between(
        r_plot, 0.0, gmin_45_4nuis,
        where=(gmin_45_4nuis >= 0.0), interpolate=True,
        color="#DBEAFE", alpha=0.50,
        label="Projected ICBT v2 positive-bound region (45 mK, 4-nuis., |α|₉₅ < e/2)"
    )
    ax1.plot(
        r_plot, gmin_4k, color="#059669", lw=2.0, ls="-.",
        label=f"Projected ICBT v2 (4.2 K, 4-nuis., λ₁={crossovers_4nuis['v2_stage1_4K_unsqueezed']:.2f} μm)"
    )
    ax1.plot(
        r_plot, gmin_45_4nuis, color="#1D4ED8", lw=2.4,
        label=f"Projected ICBT v2 (45 mK, 4-nuis., λ₁={crossovers_4nuis['v2_stage2_45mK_10dB_JPA_squeezed']:.2f} μm)"
    )
    ax1.plot(
        r_plot, gmin_45_2nuis, color="#1E3A8A", lw=1.4, ls=":",
        label="Projected ICBT v2 (45 mK, 2-nuis., λ₁=4.18 μm)"
    )

    ax1.axhline(
        geff_alpha_minus1_at_lam, color="#9333EA", ls="--", lw=1.35,
        label=f"α=−1 at r=λ: 1−2/e ≈ {geff_alpha_minus1_at_lam:.4f} (G_eff→0 as r/λ→0)"
    )

    # Primary-text scalar reference points ONLY from Lee et al. (2020)
    ax1.scatter(
        [38.6], [geff_alpha_minus1_at_lam], color="#0EA5E9", marker="D", s=58, zorder=8,
        edgecolor="#0F172A", lw=1.0,
        label="Lee et al. (2020) text |α|=1 (λ=38.6 μm); s_min=52 μm"
    )
    ax1.axvline(52.0, color="#0284C7", ls="--", lw=1.25, alpha=0.85)
    ax1.axvline(7.1, color="#DC2626", ls="-.", lw=1.35, alpha=0.88, label="Lee et al. (2020) text Δχ²=3.3 (λ=7.1 μm)")

    ax1.annotate(
        "Lee et al. (2020) text |α|=1\n(λ = 38.6 μm, 1−2/e ≈ 0.2642)",
        xy=(38.6, geff_alpha_minus1_at_lam),
        xytext=(15.5, 0.36),
        arrowprops=dict(arrowstyle="->", color="#0369A1", lw=1.15),
        fontsize=6.85, fontweight="bold", color="#0C4A6E",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="#F0F9FF", edgecolor="#7DD3FC", alpha=0.95),
    )

    ax1.text(
        0.975, 0.67,
        "Apparatus Design Projection (Not Empirical Data)\n"
        "• Signed bound (|α| ≤ |α|₉₅): G_eff(λ)/G_N ≥ 1 − (2/e)|α|₉₅\n"
        "• Display clipped at y = 0: once |α|₉₅ > e/2 ≈ 1.359,\n"
        "  1 − (2/e)|α|₉₅ < 0 (positive G_eff(λ) unconstrained)\n"
        "• α = −1 at r = λ gives 1 − 2/e ≈ 0.2642 (G_eff → 0 as r/λ → 0)\n"
        "• λ = 7.1 μm: |α|₉₅ = 0.114 (2-nuis.); λ = 7.5 μm: G_eff/G_N ≥ 0.88 (4-nuis.)",
        transform=ax1.transAxes,
        ha="right", va="center", zorder=9,
        fontsize=6.55, fontweight="bold", color="#1E293B",
        bbox=dict(boxstyle="round,pad=0.25", facecolor="#F8FAFC", edgecolor="#93C5FD", alpha=0.98),
    )

    ax1.axhline(1.0, color="#0F172A", ls=":", lw=1.0)
    ax1.set_xscale("log")
    ax1.set_xlim(2.0, 100.0)
    ax1.set_ylim(0.0, 1.08)
    ax1.set_xlabel("Evaluated Yukawa Range Scale r = λ [μm]")
    ax1.set_ylabel("Signed Lower Bound  1 − (2/e)|α|₉₅  on  G_eff(λ)/G_N  (clipped at y=0)", fontsize=8.55)
    ax1.set_title("(a) Projected Signed Lower Bound on G_eff(r=λ)/G_N (Clipped at y = 0)")
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=6.25, labelspacing=0.26, borderpad=0.35, framealpha=0.95)

    # --- Panel (b): Simulated Push-to-Failure Cleanroom Cliffs ---
    sw = cliff_res["push_to_failure_cliffs"]["cliff_C_bilayer_etch_mismatch_nm"]["sweep"]
    dh_x = np.array([r["coherent_200th_harmonic_etch_mismatch_nm"] for r in sw])
    b2_y = np.array([r["unprofiled_2nuisance_bias_over_sigma"] for r in sw])
    b4_y = np.array([r["self_calibrated_4nuisance_bias_over_sigma"] for r in sw])

    ax2.axhline(1.0, color="#DC2626", ls="--", lw=1.5, label="1.0σ Systematic Failure Threshold (|Δα_bias| = σ_α)")
    ax2.plot(dh_x, b2_y, color="#D97706", marker="o", lw=2.0, label="Simulated Unprofiled 2-Nuisance Fit (crosses 1σ near δH_coh ≈ 9.5 nm)")
    ax2.plot(dh_x, b4_y, color="#059669", marker="s", lw=2.2, label="Simulated 4-Nuisance Large-Gap Self-Calibrated Fit (<1σ past 600 nm)")

    ax2.axvline(15.0, color="#475569", ls=":", lw=1.3)
    ax2.annotate(
        "Simulated ±15 nm Etch Offset:\n• Unprofiled 2-nuis.: 1.57σ bias\n• 4-nuis. self-cal.: 0.024σ bias (66× lower)",
        xy=(15.0, 1.57),
        xytext=(0.65, 5.2),
        arrowprops=dict(arrowstyle="->", color="#92400E", lw=1.2),
        fontsize=7.35,
        fontweight="bold",
        color="#78350F",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFFBEB", edgecolor="#FCD34D"),
    )

    other_cliffs_txt = (
        "Projected Cleanroom Failure Cliffs (45 mK Design):\n"
        "• CMP Roughness: touchdown at 2,490 nm before\n"
        "  Casimir flexion hits 0.05σ (830× > 3 nm spec)\n"
        "• Voltage Patches: 1σ cliff at 1,465.5 mV macro\n"
        "  asymmetry (293× > 5 mV Kelvin-nulled AuPd)\n"
        "• Residual ⁴He UHV: Q halves at 3.5×10⁻⁶ mbar\n"
        "  (349,000× > 10⁻¹¹ mbar cryopumped UHV)"
    )
    ax2.text(
        0.035,
        0.37,
        other_cliffs_txt,
        transform=ax2.transAxes,
        ha="left",
        va="top",
        fontsize=7.25,
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.95),
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.4, 800.0)
    ax2.set_ylim(5e-4, 120.0)
    ax2.set_xlabel("Coherent 200th-Harmonic Etch Asymmetry δH_coh [nm] (15 nm = 169.3 nm rand RMS)", fontsize=8.7)
    ax2.set_ylabel("Simulated False Yukawa Bias at 7.5 μm  (|Δα_bias| / σ_α)")
    ax2.set_title("(b) Simulated Cleanroom Tolerance Cliffs & 4-Nuisance Self-Calibration")
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.2, framealpha=0.94)

    out_png = REL_DIR / "cad" / "icbt_v2_weakening_and_failure_cliffs.png"
    fig.savefig(out_png, dpi=240)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
