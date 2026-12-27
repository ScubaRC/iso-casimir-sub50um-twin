# Hardened Iso-Casimir Bilayer Subsurface Twin (`ICBT v2`) — Sub-50 μm Yukawa Gravity Verification Suite

**Author:** Timothy E. Herbin (*Scuba Research Collective / ScubaRC*, ORCID: [0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216))  
**Verification:** 10 Lean 4.34.1 Theorems (`0 sorryAx`), 6-Vector Condensed-Matter & Statistical Break-Test (`v1 -> v2`), Converged 2,400-Node 3D Cylindrical Hankel–Bessel Kernel (calibrated within `4.6%` of Eöt-Wash 2020 with zero free parameters), Watertight `.stl` & Audited MuJoCo MJCF Twins (`27.43347 g` exact parity, `0` audit errors/warnings), and 360° Filament PBR Turntable Videos.

## Key Engineering & Physics Highlights (`ICBT v2`)
1. **Six-Vector Adversarial Break-Test of `v1` (`src/break_test_icbt_v1.py`):** Exposes and eliminates four subtle failure modes of naive sub-Kelvin levitated optomechanical designs:
   - *Wire-Free Optical Cavity Quench:* Replaces `1064 nm` optical Fabry–Pérot readout (`1.03 mW` circulating power -> `62.1 K` `Au` quench / `3.31 K` supermirror heating) with a sub-attowatt (`< 0.05 aW`) superconducting inductive flux pickup + remote `10 dB` Josephson Parametric Amplifier (`T_eq = 34.2 mK` in UHV, conservatively operated at `45 mK`).
   - *Varpula–Poutanen Magnetic Johnson Noise & Foucault Eddy Drag:* Replaces pure cryogenic `Au` skins + rim coils (`1.25 aN·m/√Hz`, `Q_eddy = 2.9 × 10⁶`) with an enclosed top Type-I bulk `Ta` Meissner levitation cup (`440.1 mg` puck, `Q = 1.0 × 10⁷`) and `85 nm` resistive `Au₀.₈Pd₀.₂` surface skins (`Q_eddy = 7.4 × 10¹⁶`, magnetic Johnson floor `1.27 × 10⁻²³ N·m/√Hz`).
   - *Mid-Ribbed Crash-Safe Window:* Clamps a `1.83 μm` `AuPd/Ta/Si₃N₄/AuPd` stationary window with a mid-radius silicon rib at `g₁ = g₂ = 3.0 μm` (`s_min = 8.0 μm`, `5.9×` tilt margin at `25 μrad`, `δz_CTE = 1.08 am`).
   - *2-Nuisance `(η, Δs₀)` Profile-Likelihood Coverage:* Jointly profiles global torque scale (`η`) and correlated zero-point gap offset (`Δs₀ = 30–45 nm`), restoring nominal `4.70%` (`95% CL`) false-positive coverage across 5,000 blind null Monte Carlo trials.
2. **Projected `95% CL` Yukawa Exclusion Reach (`src/simulate_icbt_v2_hardened.py`):**
   - **`4.2 K` Liquid-Helium Baseline (`0 dB` SQUID):** Crosses `|α| = 1` at **`λ = 10.97 μm`**.
   - **`45 mK` Dilution-Refrigerator Stage (`10 dB` JPA):** Crosses `|α| = 1` at **`λ = 4.18 μm`** (`9.2×` deeper in range than Eöt-Wash 2020's `38.6 μm` world record, and `> 10⁵×` tighter in `|α|` at `5–10 μm`).

## Quick Verification
```bash
# 1. Run 6-vector condensed-matter & statistical break-test on v1 -> v2
uv run src/break_test_icbt_v1.py

# 2. Run converged 3D cylindrical Hankel-Bessel + 2-nuisance profile-Fisher solver (ICBT v2)
uv run src/simulate_icbt_v2_hardened.py

# 3. Render 4-panel engineering & exclusion master sheet
MUJOCO_GL=egl uv run src/render_icbt_v2_sheet.py

# 4. Kernel-check all 10 formal theorems in Lean 4.34.1 (0 sorryAx)
lean lean/IsoCasimirTwinTheorems.lean
```
