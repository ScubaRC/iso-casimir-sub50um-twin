# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Timothy E. Herbin, Scuba Research Collective (ScubaRC)
# /// script
# requires-python = ">=3.11"
# dependencies = [
#   "numpy>=1.26",
#   "scipy>=1.12",
#   "trimesh>=4.4",
#   "mujoco>=3.2",
#   "matplotlib>=3.8",
#   "Pillow>=10.3",
# ]
# ///
"""Renders the ICBT v2 4-panel apparatus design & projected sensitivity sheet.

All sensitivity curves are analytical/numerical apparatus design projections
(not empirical laboratory hardware measurements). Published experimental context
from Lee et al. (Phys. Rev. Lett. 124, 101101, 2020) is marked solely by its
primary-text scalar benchmarks (s_min = 52 um foil gap, |alpha| = 1 crossover
at lambda = 38.6 um, and text-noted local Delta_chi^2 = 3.3 at lambda = 7.1 um),
with zero plot-read exclusion curves or interpolated empirical envelopes.
"""

from __future__ import annotations
import json
import math
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as patches
import mujoco
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRATCH_DIR = REPO_ROOT / "data"
sys.path.insert(0, str(REPO_ROOT / "src"))
import simulate_icbt_v2_hardened as v2


def _render_panel_a_cad(cad_summary: dict) -> np.ndarray:
    xml_bilayer = Path(cad_summary["bilayer_twin"]["xml_path"])
    if xml_bilayer.exists():
        mj_model = mujoco.MjModel.from_xml_path(str(xml_bilayer))
        mj_data = mujoco.MjData(mj_model)
        if mj_model.nq > 0:
            mj_data.qpos[0] = 0.28
        use_groups = True
    else:
        stl_fallback = (REPO_ROOT / "cad" / "icbt_bilayer_twin_apparatus_mm.stl").as_posix()
        inline_xml = f"""
        <mujoco model="icbt_bilayer_fallback">
          <asset>
            <mesh name="apparatus" file="{stl_fallback}" scale="0.001 0.001 0.001"/>
          </asset>
          <worldbody>
            <light pos="0.04 -0.04 0.08" dir="-0.4 0.4 -0.8" diffuse="0.9 0.9 0.88"/>
            <geom type="mesh" mesh="apparatus" rgba="0.38 0.72 0.78 1.0"/>
          </worldbody>
        </mujoco>
        """
        mj_model = mujoco.MjModel.from_xml_string(inline_xml)
        mj_data = mujoco.MjData(mj_model)
        use_groups = False

    mj_model.vis.global_.offwidth = 1200
    mj_model.vis.global_.offheight = 900
    mj_model.vis.headlight.ambient[:] = [0.52, 0.53, 0.56]
    mj_model.vis.headlight.diffuse[:] = [0.92, 0.90, 0.86]
    mj_model.vis.headlight.specular[:] = [0.55, 0.55, 0.58]
    mujoco.mj_forward(mj_model, mj_data)

    renderer = mujoco.Renderer(mj_model, height=760, width=960)
    cam = mujoco.MjvCamera()
    mujoco.mjv_defaultCamera(cam)
    cam.lookat[:] = [0.0, 0.0, 0.0082]
    cam.distance = 0.043
    cam.azimuth = 135.0
    cam.elevation = -16.5
    opt = mujoco.MjvOption()
    mujoco.mjv_defaultOption(opt)
    if use_groups:
        opt.geomgroup[:] = [0, 0, 1, 0, 1, 0]
        opt.sitegroup[:] = [0, 0, 0, 0, 1, 0]
    renderer.update_scene(mj_data, camera=cam, scene_option=opt)
    cad_rgb = renderer.render()
    renderer.close()
    return cad_rgb


def main() -> None:
    cad_summary = json.loads((SCRATCH_DIR / "icbt_cad_and_mjcf_summary.json").read_text(encoding="utf-8"))
    v1_data = json.loads((SCRATCH_DIR / "iso_casimir_yukawa_results.json").read_text(encoding="utf-8"))
    v2_data = json.loads((SCRATCH_DIR / "icbt_v2_hardened_results.json").read_text(encoding="utf-8"))
    brk_data = json.loads((SCRATCH_DIR / "icbt_v1_break_test_report.json").read_text(encoding="utf-8"))

    s1_v2 = v2_data["stages"]["v2_stage1_4K_unsqueezed"]
    s2_v2 = v2_data["stages"]["v2_stage2_45mK_10dB_JPA_squeezed"]
    s2_v1 = v1_data["iso_casimir_bilayer_twin_reach"]["stages"]["stage2_20mK_10dB_squeezed"]

    cad_rgb = _render_panel_a_cad(cad_summary)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.6,
        "axes.labelsize": 9.8,
    })

    fig = plt.figure(figsize=(15.6, 11.3), dpi=220)
    fig.patch.set_facecolor("#FAFAFC")
    gs = fig.add_gridspec(2, 2, hspace=0.28, wspace=0.23, left=0.06, right=0.97, top=0.91, bottom=0.06)

    fig.suptitle(
        "Cryogenic Iso-Casimir Bilayer Torsion Apparatus (ICBT v2): Systematics Break-Test & Projected Design Sensitivity",
        fontsize=12.5,
        fontweight="bold",
        color="#111827",
        y=0.965,
    )

    # PANEL A
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.imshow(cad_rgb)
    ax_a.set_xticks([])
    ax_a.set_yticks([])
    ax_a.set_title("(a) ICBT v2 Design Cell (Flux-SQUID JPA, Type-I Ta Cup & AuPd Skins)", fontweight="bold", loc="left")
    for sp in ax_a.spines.values():
        sp.set_edgecolor("#CBD5E1")
        sp.set_linewidth(1.2)

    ax_a.text(
        0.03, 0.95,
        f"v1 Optical Quench Caught: 62.1 K → v2 Flux-SQUID Projected T_eq = 34.2 mK\n"
        f"Projected Eddy Q_AuPd: 7.4×10¹⁶ | CAD Mass Parity: {cad_summary['bilayer_twin']['total_assembly_mass_g']:.3f} g (Δm = 0)\n"
        f"Ribbed s_min = 8.0 μm (5.88× Tilt Safety @ 25 μrad; 0 Spin Contacts)",
        transform=ax_a.transAxes,
        va="top", ha="left",
        fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#0F172A", alpha=0.86, edgecolor="#38BDF8"),
        color="#F8FAFC",
    )

    ins = ax_a.inset_axes([0.51, 0.04, 0.47, 0.42])
    ins.set_facecolor("#0F172A")
    ins.set_xlim(0, 10)
    ins.set_ylim(0, 10)
    ins.set_xticks([])
    ins.set_yticks([])
    for sp in ins.spines.values():
        sp.set_edgecolor("#94A3B8")
    ins.add_patch(patches.Rectangle((0.5, 0.7), 4.3, 1.3, facecolor="#3B82F6", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((0.5, 2.0), 4.3, 1.3, facecolor="#F59E0B", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((4.8, 0.7), 4.7, 1.3, facecolor="#F59E0B", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((4.8, 2.0), 4.7, 1.3, facecolor="#3B82F6", edgecolor="white", lw=0.6))
    ins.text(2.65, 2.65, "Au (H)", color="#111827", fontsize=7.0, fontweight="bold", ha="center", va="center")
    ins.text(2.65, 1.35, "Si (H)", color="white", fontsize=7.0, fontweight="bold", ha="center", va="center")
    ins.text(7.15, 2.65, "Si (H)", color="white", fontsize=7.0, fontweight="bold", ha="center", va="center")
    ins.text(7.15, 1.35, "Au (H)", color="#111827", fontsize=7.0, fontweight="bold", ha="center", va="center")
    ins.add_patch(patches.Rectangle((0.3, 4.55), 9.4, 0.85, facecolor="#14B8A6", edgecolor="#FDE047", lw=1.1))
    ins.text(5.0, 4.97, "Ribbed 1.83 μm AuPd/Ta/Si3N4/AuPd Shield", color="#0F172A", fontsize=6.1, fontweight="bold", ha="center", va="center")
    ins.add_patch(patches.Rectangle((0.5, 6.6), 4.3, 1.2, facecolor="#F59E0B", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((0.5, 7.8), 4.3, 1.2, facecolor="#3B82F6", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((4.8, 6.6), 4.7, 1.2, facecolor="#3B82F6", edgecolor="white", lw=0.6))
    ins.add_patch(patches.Rectangle((4.8, 7.8), 4.7, 1.2, facecolor="#F59E0B", edgecolor="white", lw=0.6))
    ins.text(5.0, 9.42, "s_min = 8.0 μm | ΔΣ_col = 0 | δz_CTE = 1.08 am", color="#FDE047", fontsize=6.4, fontweight="bold", ha="center")
    ins.text(5.0, 3.85, "g1 = 3.0 μm (Rotor Spin 0.25 Hz)", color="#E2E8F0", fontsize=6.0, ha="center")
    ins.text(5.0, 5.90, "g2 = 3.0 μm (B_stray < 100 nT)", color="#E2E8F0", fontsize=6.0, ha="center")

    # PANEL B: Projected Apparatus Design Sensitivity (Zero Digitized Envelopes)
    ax_b = fig.add_subplot(gs[0, 1])
    ax_b.set_facecolor("#FFFFFF")

    ax_b.loglog(
        s2_v1["lambdas_um"], s2_v1["alpha95"],
        color="#94A3B8", linewidth=1.4, linestyle=":",
        label="Pre-Audit ICBT v1 Concept Projection (Unprofiled Δs₀)"
    )
    ax_b.loglog(
        s1_v2["lambdas_um"], s1_v2["alpha95_2nuisance_hankel"],
        color="#7C3AED", linewidth=2.2, linestyle="-",
        label=f"Projected ICBT v2 Stage-1 Design (4.2 K, 2-Nuis., λ₁ = {s1_v2['lambda_at_alpha_eq_1_um']} μm)"
    )
    ax_b.loglog(
        s2_v2["lambdas_um"], s2_v2["alpha95_2nuisance_hankel"],
        color="#DC2626", linewidth=2.8, linestyle="-",
        label=f"Projected ICBT v2 Stage-2 Design (45 mK JPA, 2-Nuis., λ₁ = {s2_v2['lambda_at_alpha_eq_1_um']} μm)"
    )

    # Primary-text scalar reference points ONLY from Lee et al. (PRL 124, 101101, 2020)
    ax_b.axvline(52.0, color="#0284C7", linestyle="--", linewidth=1.4,
                 label="Lee et al. (2020) text foil gap s_min = 52 μm")
    ax_b.axvline(7.1, color="#D97706", linestyle="-.", linewidth=1.35,
                 label="Lee et al. (2020) text Δχ² = 3.3 wavelength (7.1 μm)")
    ax_b.scatter([38.6], [1.0], color="#0EA5E9", marker="D", edgecolor="#0F172A", linewidth=0.9, zorder=7, s=54,
                 label="Lee et al. (2020) text |α| = 1 point (λ = 38.6 μm)")

    ax_b.axhline(1.0, color="#111827", linestyle=":", linewidth=1.3)
    ax_b.text(0.56, 1.35, "Gravitational Strength |α| = 1", fontsize=8.1, fontweight="bold", color="#111827")
    ax_b.scatter([s1_v2["lambda_at_alpha_eq_1_um"], s2_v2["lambda_at_alpha_eq_1_um"]], [1.0, 1.0],
                 color=["#7C3AED", "#DC2626"], zorder=6, s=38)

    ax_b.text(
        0.03, 0.06,
        "Analytical/Numerical Apparatus Design Projections\n"
        "(Not Empirical Hardware Measurements;\n"
        "Stage-2 projected |α|₉₅ = 3.99×10⁻² at 10 μm, 0.445 at 5 μm)",
        transform=ax_b.transAxes,
        va="bottom", ha="left",
        color="#1E293B", fontsize=7.4, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#EFF6FF", alpha=0.94, edgecolor="#93C5FD", lw=0.9),
    )

    ax_b.set_xlim(0.5, 100.0)
    ax_b.set_ylim(1e-3, 1e11)
    ax_b.set_xlabel("Yukawa Interaction Range λ [μm]")
    ax_b.set_ylabel("Projected 95% CL Sensitivity |α|₉₅ (Design)")
    ax_b.set_title("(b) Projected ICBT v2 3D Hankel–Bessel Yukawa Sensitivity (Design Study)", fontweight="bold", loc="left")
    ax_b.grid(True, which="both", linestyle=":", alpha=0.45)
    ax_b.legend(loc="upper right", fontsize=7.1, framealpha=0.94)

    # PANEL C: Converged 3D Hankel-Bessel Separation Scan
    ax_c = fig.add_subplot(gs[1, 0])
    ax_c.set_facecolor("#FFFFFF")
    s_um_plot = np.geomspace(8.0, 100.0, 45)
    drho = v2.RHO_AU - v2.RHO_SI
    kf, fnf = v2.build_hankel_track_cache(200, 4.5e-3, 7.1e-3, 8.0e-6)
    kc, fnc = v2.build_hankel_track_cache(48, 7.7e-3, 9.8e-3, 8.0e-6)

    n48_newt = v2.eval_cached_hankel_torque(48, kc, fnc, s_um_plot * 1e-6, drho, 35e-6, None, True, None) * 1e18
    n200_newt = v2.eval_cached_hankel_torque(200, kf, fnf, s_um_plot * 1e-6, drho, 18e-6, None, True, None) * 1e18
    n200_y10 = v2.eval_cached_hankel_torque(200, kf, fnf, s_um_plot * 1e-6, drho, 18e-6, None, True, 10e-6) * 1e18
    n200_y5 = v2.eval_cached_hankel_torque(200, kf, fnf, s_um_plot * 1e-6, drho, 18e-6, None, True, 5e-6) * 1e18

    ax_c.semilogy(s_um_plot, n48_newt, color="#0284C7", lw=2.2, label="Simulated Coarse Track 48ω 3D Hankel Newtonian (λ = ∞)")
    ax_c.semilogy(s_um_plot, n200_newt, color="#2563EB", lw=2.2, ls="--", label="Simulated Fine Track 200ω 3D Hankel Newtonian (λ = ∞)")
    ax_c.semilogy(s_um_plot, n200_y10, color="#DC2626", lw=2.3, label="Simulated Fine Track 200ω Yukawa (|α| = 1, λ = 10 μm)")
    ax_c.semilogy(s_um_plot, n200_y5, color="#F59E0B", lw=2.3, ls="-.", label="Simulated Fine Track 200ω Yukawa (|α| = 1, λ = 5 μm)")

    sig_step_aNm = s2_v2["sigma_stat_fine_per_step_Nm"] * 1e18
    ax_c.axhline(sig_step_aNm, color="#16A34A", ls=":", lw=1.9, label=f"Projected v2 Stage-2 Per-Point Floor ({sig_step_aNm*1e3:.2f} zN·m @ 45 mK)")
    ax_c.axhline(v2_data["ribbed_window_casimir_leak_torque_Nm"] * 1e18, color="#64748B", ls="--", lw=1.5,
                 label=f"Projected Ribbed Window 90 nm CTE Leak ({v2_data['ribbed_window_casimir_leak_torque_Nm']*1e24:.2f} yN·m)")

    ax_c.set_xlim(8.0, 100.0)
    ax_c.set_ylim(1e-8, 2.0)
    ax_c.set_xlabel("Active Mass Face-to-Face Separation s [μm] (design s_min = 8.0 μm)")
    ax_c.set_ylabel("Simulated 3D Hankel Torque [aN·m = 10⁻¹⁸ N·m]")
    ax_c.set_title("(c) Simulated 3D Hankel–Bessel Separation Scan & Ribbed-Shield CTE Floor", fontweight="bold", loc="left")
    ax_c.grid(True, which="both", linestyle=":", alpha=0.45)
    ax_c.legend(loc="upper right", fontsize=7.2, framealpha=0.93)

    # PANEL D: v1 Break-Test Forensics vs v2 Projected Noise Budget
    ax_d = fig.add_subplot(gs[1, 1])
    ax_d.set_facecolor("#FFFFFF")
    freqs_hz = np.linspace(5.0, 80.0, 300)
    i_zz = v2_data["puck_Izz_kg_m2"]
    w0 = 2.0 * math.pi * 30.0
    asd_th_45mk = np.full_like(freqs_hz, s2_v2["asd_thermal_Nm_rtHz"] * 1e18)
    asd_v1_jn_bug = np.full_like(freqs_hz, brk_data["attack2_magnetic_johnson_eddy"]["v1_magnetic_johnson_ASD_Nm_rtHz"] * 1e18)

    asd_q_0db = np.array([
        math.sqrt(2.0 * v2.HBAR * i_zz * math.sqrt((w0**2 - (2*math.pi*f)**2)**2 + (w0*2*math.pi*f/1e7)**2)) * 1e18
        for f in freqs_hz
    ])
    asd_q_10db = asd_q_0db * math.sqrt(0.1)
    asd_v2_0db = np.sqrt(asd_th_45mk**2 + asd_q_0db**2)
    asd_v2_10db = np.sqrt(asd_th_45mk**2 + asd_q_10db**2)

    ax_d.semilogy(freqs_hz, asd_v1_jn_bug, color="#9333EA", ls="--", lw=2.0,
                  label="v1 Defect Caught: Rim-Coil Pure-Au Mag. Johnson (1.25 aN·m/√Hz)")
    ax_d.semilogy(freqs_hz, asd_v2_0db, color="#F97316", lw=2.0,
                  label="Projected v2 Unsqueezed Flux-SQUID (45 mK, 0 dB: SQL + Thermal)")
    ax_d.semilogy(freqs_hz, asd_v2_10db, color="#DC2626", lw=2.5,
                  label="Projected v2 Total Noise (45 mK, 10 dB JPA Squeezing, Q = 10⁷)")
    ax_d.semilogy(freqs_hz, asd_q_10db, color="#0284C7", ls=":", lw=1.7,
                  label="Projected 10 dB JPA Quantum Readout Floor (Sub-SQL)")
    ax_d.axhline(v2_data["asd_seismic_casimir_patch_Nm_rtHz"] * 1e18, color="#10B981", ls="-.", lw=1.6,
                 label="Projected v2 Seismic × (Casimir + Patch) @ g₂ = 3.0 μm")
    ax_d.axhline(v2_data["asd_mag_johnson_Nm_rtHz"] * 1e18, color="#64748B", ls=":", lw=1.5,
                 label="Projected v2 Au₀.₈Pd₀.₂ + Ta-Cup Mag. Johnson (1.27×10⁻⁵ aN·m/√Hz)")

    for f_mark, lbl_m in [(12.0, "48ω\n(12 Hz)"), (50.0, "200ω\n(50 Hz)")]:
        ax_d.axvline(f_mark, color="#334155", ls=":", lw=1.2)
        ax_d.text(f_mark + 1.2, 3.0e-5, lbl_m, fontsize=8.0, fontweight="bold", color="#1E293B")

    ax_d.set_xlim(5.0, 80.0)
    ax_d.set_ylim(5e-6, 1e1)
    ax_d.set_xlabel("Readout Frequency f [Hz] (Torsional Trap f₀ = 30 Hz)")
    ax_d.set_ylabel("Projected Torque Noise ASD [aN·m / √Hz]")
    ax_d.set_title("(d) Break-Test Eddy-Noise Suppression & Projected 45 mK JPA Noise Budget", fontweight="bold", loc="left")
    ax_d.grid(True, which="both", linestyle=":", alpha=0.45)
    ax_d.legend(loc="center right", fontsize=7.0, framealpha=0.93)

    out_png = REPO_ROOT / "cad" / "icbt_sub50um_engineering_and_exclusion_sheet.png"
    fig.savefig(out_png, dpi=220)
    plt.close(fig)
    print(f"Updated master v2 design projection figure -> {out_png}")


if __name__ == "__main__":
    main()
