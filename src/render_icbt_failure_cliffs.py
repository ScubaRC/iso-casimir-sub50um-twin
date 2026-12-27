# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
#   "matplotlib>=3.8",
# ]
# ///
"""
Computes exact 4-nuisance (eta, Delta_s0, dH_fine, dH_coarse) crossover wavelengths
and renders the 2-panel companion figure:
  iso_casimir_twin_release/cad/icbt_v2_weakening_and_failure_cliffs.png
Panel (a): Hair-to-Red-Blood-Cell Gravity-Weakening / Shutoff Canyon (G_eff(r)/G_inf vs r,
           showing where complete G -> 0 shutoff hides below 38.6 um today vs ICBT v2 2-nuisance & 4-nuisance).
Panel (b): Push-to-Failure Manufacturing Cliffs (Unprofiled 2-Nuisance vs Self-Calibrated 4-Nuisance
           Bilayer Etch Asymmetry dH, plus CMP, Patch-Potential, and UHV safety margins).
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

BASE_DIR = Path("/root/.gemini/antigravity/brain/ab3a1253-d3f8-4391-a963-5dfa361bc31a")
REL_DIR = BASE_DIR / "iso_casimir_twin_release"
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
    v2_res = json.loads((REL_DIR / "data" / "icbt_v2_hardened_results.json").read_text())
    cliff_res = json.loads(CLIFF_JSON.read_text())

    k_fine, fn_fine = build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    k_coarse, fn_coarse = build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)

    # Compute full 4-nuisance |alpha|_95(lambda) curve across [1.0, 100.0] um for both 4.2K and 45mK!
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
        # Interpolate |alpha|_95 == 1.0 crossover:
        idx_c = int(np.where(arr4 <= 1.0)[0][0])
        l_cross = float(np.exp(np.interp(0.0, [math.log(arr4[idx_c]), math.log(arr4[idx_c - 1])], [math.log(lambdas_um[idx_c]), math.log(lambdas_um[idx_c - 1])])))
        crossovers_4nuis[sname] = round(l_cross, 2)

    cliff_res["self_calibrated_4nuisance_crossovers_um"] = crossovers_4nuis
    CLIFF_JSON.write_text(json.dumps(cliff_res, indent=2))
    print("4-nuisance |alpha|=1 crossovers (um):", crossovers_4nuis)

    # =========================================================================
    # RENDER 2-PANEL COMPANION FIGURE
    # =========================================================================
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.2,
        "axes.titlesize": 10.4,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), facecolor="white")
    fig.subplots_adjust(left=0.065, right=0.98, top=0.87, bottom=0.13, wspace=0.22)
    fig.suptitle(
        "Upfront Bound-Integrity Audit: Hair-to-Red-Blood-Cell Gravity-Shutoff Canyon & Push-to-Failure Manufacturing Cliffs",
        fontsize=11.8,
        fontweight="bold",
        y=0.965,
        color="#0F172A",
    )

    # --- Panel (a): Minimum Allowed G_eff(r)/G_inf Under Short-Range Yukawa Screening (r = lambda) ---
    w_anch = [
        (1.0, 1.8e6), (2.0, 6.5e4), (3.0, 1.4e4), (4.18, 3.8e3), (5.0, 1.7e3),
        (7.1, 380.0), (7.5, 310.0), (10.0, 92.0), (15.0, 15.0), (20.0, 5.2),
        (30.0, 1.75), (38.6, 1.00), (48.0, 0.62), (60.0, 0.35), (75.0, 0.19), (100.0, 0.095),
    ]
    r_plot = np.geomspace(2.0, 100.0, 300)
    w_interp = np.exp(np.interp(np.log(r_plot), np.log([x[0] for x in w_anch]), np.log([x[1] for x in w_anch])))
    a2_45 = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(v2_res["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]["alpha95_2nuisance_hankel"])))
    a4_45 = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(curves_4nuis["v2_stage2_45mK_10dB_JPA_squeezed"])))
    a4_4k = np.exp(np.interp(np.log(r_plot), np.log(lambdas_um), np.log(curves_4nuis["v2_stage1_4K_unsqueezed"])))

    # Minimum allowed G_eff(r=lambda)/G_inf >= max(0, 1 - (2/e)*|alpha|_95)
    gmin_world = np.maximum(0.0, 1.0 - (2.0 / math.e) * w_interp)
    gmin_4k = np.maximum(0.0, 1.0 - (2.0 / math.e) * a4_4k)
    gmin_45_4nuis = np.maximum(0.0, 1.0 - (2.0 / math.e) * a4_45)
    gmin_45_2nuis = np.maximum(0.0, 1.0 - (2.0 / math.e) * a2_45)

    ax1.fill_between(r_plot, 0.0, gmin_world, color="#CBD5E1", alpha=0.55, label="Ruled out today (Eöt-Wash 2020 + HUST 2020)")
    ax1.fill_between(r_plot, gmin_world, gmin_45_4nuis, color="#DBEAFE", alpha=0.65, label="New G→0 shutoff canyon closed by ICBT v2 (4-nuisance)")
    ax1.plot(r_plot, gmin_world, color="#475569", lw=2.2, label="Today's floor: G_eff = 0 allowed everywhere below 28.4–38.6 μm!")
    ax1.plot(r_plot, gmin_4k, color="#059669", lw=1.8, ls="-.", label=f"ICBT v2 (4.2 K, 4-nuisance): |α|=1 at {crossovers_4nuis['v2_stage1_4K_unsqueezed']:.2f} μm")
    ax1.plot(r_plot, gmin_45_4nuis, color="#1D4ED8", lw=2.3, label=f"ICBT v2 (45 mK, 4-nuisance etch-immune): |α|=1 at {crossovers_4nuis['v2_stage2_45mK_10dB_JPA_squeezed']:.2f} μm")
    ax1.plot(r_plot, gmin_45_2nuis, color="#1E3A8A", lw=1.3, ls=":", label="ICBT v2 (45 mK, 2-nuisance ideal etch): |α|=1 at 4.18 μm")

    # Vertical biological scale landmarks: Human Hair (75 um) vs Red Blood Cell (7.5 um)!
    ax1.axvline(75.0, color="#7C2D12", ls="--", lw=1.2, alpha=0.8)
    ax1.text(71.0, 0.58, "Human Hair\n(75 μm)\nG ≥ 0.86 G₀ today", ha="right", va="center", fontsize=7.8, fontweight="bold", color="#7C2D12", bbox=dict(boxstyle="round,pad=0.24", facecolor="#FEF3C7", edgecolor="#F59E0B"))

    ax1.axvline(7.5, color="#DC2626", ls="--", lw=1.45)
    ax1.text(8.0, 0.45, "Red Blood Cell (7.5 μm)\n• Today: G_eff = 0 allowed!\n  (Eöt-Wash 7.1 μm Δχ²=3.3)\n• ICBT v2: G ≥ 0.88 G₀\n  (4,806σ test of 7.1 μm hint!)", ha="left", va="center", fontsize=7.55, fontweight="bold", color="#7F1D1D", bbox=dict(boxstyle="round,pad=0.26", facecolor="#FEF2F2", edgecolor="#FCA5A5"))

    ax1.axhline(1.0, color="#0F172A", ls=":", lw=1.0)
    ax1.set_xscale("log")
    ax1.set_xlim(2.0, 100.0)
    ax1.set_ylim(-0.03, 1.08)
    ax1.set_xlabel("Interaction Distance Scale r = λ [μm]   (Red Blood Cell = 7.5 μm  ↔  Human Hair = 75 μm)")
    ax1.set_ylabel("Minimum Allowed Gravity Strength  G_eff(r) / G_∞  (95% CL)")
    ax1.set_title("(a) Where Gravity Could Weakly Fade to Zero Today (α < 0 Canyon)")
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    ax1.legend(loc="lower right", fontsize=7.25, framealpha=0.94)

    # --- Panel (b): Push-to-Failure Manufacturing Cliffs (Etch Asymmetry dH + Summary Bar Table) ---
    sw = cliff_res["push_to_failure_cliffs"]["cliff_C_bilayer_etch_mismatch_nm"]["sweep"]
    dh_x = np.array([r["coherent_200th_harmonic_etch_mismatch_nm"] for r in sw])
    b2_y = np.array([r["unprofiled_2nuisance_bias_over_sigma"] for r in sw])
    b4_y = np.array([r["self_calibrated_4nuisance_bias_over_sigma"] for r in sw])

    ax2.axhline(1.0, color="#DC2626", ls="--", lw=1.5, label="1.0σ Systematic Failure Cliff (False Yukawa Bias = Statistical σ)")
    ax2.plot(dh_x, b2_y, color="#D97706", marker="o", lw=2.0, label="Unprofiled 2-Nuisance Fit (breaks at δH_coh = 9.5 nm / 108 nm rand RMS!)")
    ax2.plot(dh_x, b4_y, color="#059669", marker="s", lw=2.2, label="4-Nuisance Large-Gap Self-Calibrated Fit (survives past 630 nm / 7.1 μm RMS!)")

    ax2.axvline(15.0, color="#475569", ls=":", lw=1.3)
    ax2.annotate(
        "Referee ±15 nm Etch Attack:\n• Unprofiled 2-nuis: 1.57σ FAIL!\n• 4-nuis self-cal: 0.024σ PASS (66× cleaner!)",
        xy=(15.0, 1.57),
        xytext=(0.65, 5.2),
        arrowprops=dict(arrowstyle="->", color="#92400E", lw=1.2),
        fontsize=7.45,
        fontweight="bold",
        color="#78350F",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFFBEB", edgecolor="#FCD34D"),
    )

    other_cliffs_txt = (
        "All Other Push-to-Failure Cliffs (45 mK):\n"
        "• CMP Roughness: crashes at 2,490 nm BEFORE\n"
        "  Casimir flexion hits 0.05σ (830× > 3 nm spec)\n"
        "• Voltage Patches: breaks at 1,466 mV macro\n"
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
        fontsize=7.35,
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.95),
    )

    ax2.set_xscale("log")
    ax2.set_yscale("log")
    ax2.set_xlim(0.4, 800.0)
    ax2.set_ylim(5e-4, 120.0)
    ax2.set_xlabel("Coherent 200th-Harmonic Etch Asymmetry δH_coh [nm] (15 nm = 169 nm rand RMS)", fontsize=8.8)
    ax2.set_ylabel("False Yukawa Bias at 7.5 μm  (|Δα_bias| / σ_α)")
    ax2.set_title("(b) Push-to-Failure Cleanroom Cliffs & 4-Nuisance Etch Self-Calibration")
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    ax2.legend(loc="upper left", fontsize=7.3, framealpha=0.94)

    out_png = REL_DIR / "cad" / "icbt_v2_weakening_and_failure_cliffs.png"
    fig.savefig(out_png, dpi=240)
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == "__main__":
    main()
