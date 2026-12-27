# Sub-50 μm Short-Range Gravity Verification with a Cryogenic Iso-Casimir Bilayer Twin (`ICBT v2`)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25672652.svg)](https://doi.org/10.5281/zenodo.25672652)
[![Verify Sub-50um Solvers & Lean 4 Proofs](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![Lean 4.34.1: 12 Theorems (0 sorryAx)](https://img.shields.io/badge/Lean%204.34.1-12%20Theorems%20(0%20sorryAx)-success.svg)](lean/IsoCasimirTwinTheorems.lean)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) (Concept DOI: [`10.5281/zenodo.25672651`](https://doi.org/10.5281/zenodo.25672651))  
**Preprint Manuscript:** [`paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf`](paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf)

Open reproducible 3D cylindrical Hankel–Bessel solvers, 6-vector condensed-matter & cleanroom failure-cliff audits, watertight `.stl` & MuJoCo MJCF physical twins, and **12 kernel-checked Lean 4.34.1 theorems (`0 sorryAx`)** probing short-range Yukawa and ghost-free gravitational softening below `38.6 μm` (**Gate 2** of the **ScubaRC 4-Gate Gravity Program**).

![ICBT v2 Engineering & Sub-50um Exclusion Master Sheet](cad/icbt_sub50um_engineering_and_exclusion_sheet.png)

![ICBT v2 Cleanroom Failure Cliffs & Gravity-Shutoff Canyon](cad/icbt_v2_weakening_and_failure_cliffs.png)

---

## ScubaRC 4-Gate Gravitational Elimination Program

| Program Component | Physical Scale | Primary Result | Lean 4 | Repository & Zenodo DOI |
| :--- | :--- | :--- | :--- | :--- |
| **Gate 1: Tabletop Big-$G$** | `6–15 cm`, $g_\oplus$ | Exotic $G(d,a,t)$ fails `LOOCV`/`LOIO`; $^{88}\mathrm{Sr}$ `MAGIA-4f` (`2.12–6.63 ppm`) | 13 decls | [`ScubaRC/codata-bigg-commutator-audit`](https://github.com/ScubaRC/codata-bigg-commutator-audit) · [`10.5281/zenodo.25665842`](https://doi.org/10.5281/zenodo.25665842) |
| **Gate 2 (This Repo)** | `4.55–38.6 μm`, $g_\oplus$ | Cryogenic Iso-Casimir Bilayer (`ICBT v2`): $\|\alpha\|=1$ to `11.36 μm` (`4.2 K`) & `4.55 μm` (`45 mK`) | 12 thms | [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) |
| **Gate 3: Planetary $G(t)$** | `0.2–10 mHz`, $R_\oplus$ | `1,575` station-days EarthScope: $\|\delta G/G_0\| \le 2.75\times 10^{-17}$ (`20.2×` vs *PRL* **116**, 031102) | 6 thms | [`ScubaRC/planetary-am-carrier-gravimetry`](https://github.com/ScubaRC/planetary-am-carrier-gravimetry) · [`10.5281/zenodo.25672654`](https://doi.org/10.5281/zenodo.25672654) |
| **Gate 4: Saddle & SPARC** | `0.25 m` Saddle → `149` Galaxies | Zero-param $a_0 = cH_0/2\pi$ (`0.1327 dex`; `0.1513` HI gas); `258,809 km` 3D AQUAL/QUMOND PDE (`SNR > 11,500`) | 8 thms | [`ScubaRC/cislunar-saddle-sparc-forensics`](https://github.com/ScubaRC/cislunar-saddle-sparc-forensics) · [`10.5281/zenodo.25677665`](https://doi.org/10.5281/zenodo.25677665) |
| **Two-Boundary Synthesis** | `10⁻⁶ m` → `10²¹ m` | Ghost-Free $e^{-\ell_c^2\Box}$ UV softening ($\ell_c = 18.05\text{--}18.79\,\mu\mathrm{m}$, `8.6σ–133σ` in `ICBT v2`) + `<10⁻²²` UV–IR decoupling | 8 thms | [`ScubaRC/two-boundary-gravity-synthesis`](https://github.com/ScubaRC/two-boundary-gravity-synthesis) · [`10.5281/zenodo.25700331`](https://doi.org/10.5281/zenodo.25700331) |

---

## Key Engineering & Physics Results (`ICBT v2`)

1. **Six-Vector Condensed-Matter & Statistical Break-Test (`src/break_test_icbt_v1.py`):**
   - *Sub-Attowatt Flux-SQUID + JPA Readout:* Eliminates optical cavity laser heating (`62.1 K` `Au` quench) via `< 0.05 aW` superconducting inductive flux pickup (`45 mK` conservative UHV operating point).
   - *Varpula–Poutanen Eddy & Magnetic Johnson Suppression:* Enclosed top Type-I bulk `Ta` Meissner levitation cup (`440.1 mg` puck, $Q = 10^7$) + `85 nm` resistive `Au₀.₈Pd₀.₂` skins ($Q_{\mathrm{eddy}} = 7.4\times 10^{16}$, magnetic Johnson floor $1.27\times 10^{-23}\,\mathrm{N\cdot m/\sqrt{Hz}}$).
   - *Mid-Ribbed Crash-Safe Isolation Window:* Clamps a `1.83 μm` `AuPd/Ta/Si₃N₄/AuPd` membrane at $g_1 = g_2 = 3.0\,\mu\mathrm{m}$ ($s_{\min} = 8.0\,\mu\mathrm{m}$, `5.9×` tilt margin at `25 μrad`, $\delta z_{\mathrm{CTE}} = 1.08\,\mathrm{am}$).
2. **Projected `95% CL` Short-Range Reach & Upfront Cleanroom Failure Cliffs (`src/simulate_icbt_v2_hardened.py` & `src/audit_weakening_and_fab_cliffs.py`):**
   - **`4.2 K` Liquid-Helium Stage (`0 dB` SQUID):** Crosses $|\alpha| = 1$ at **`11.36 μm`** (`4-nuisance` etch-calibrated) and Ghost-Free $\ell_c$ down to **`10.71 μm`** (testing the Two-Boundary `18.05–18.79 μm` prediction at `8.63σ–9.39σ`).
   - **`45 mK` Dilution-Refrigerator Stage (`10 dB` JPA):** Crosses $|\alpha| = 1$ at **`4.55 μm`** (`4-nuisance` etch-calibrated) and Ghost-Free $\ell_c$ down to **`5.55 μm`** (`121.2σ–133.0σ` at `18.05–18.79 μm`), closing the sub-`38.6 μm` $G_{\mathrm{eff}} \to 0$ gravity-shutoff canyon across the `7.5 μm` red-blood-cell scale.
   - **Self-Calibrating Cleanroom Tolerance:** `4-nuisance` large-gap (`40–120 μm`) profiling suppresses `±15 nm` coherent (`±169 nm` random RMS) asymmetric gold etching from `1.57σ` down to `0.024σ` (`66×` cleaner); macroscopic patch potentials require `1,466 mV` (`293×` above `5 mV` Kelvin-nulled `AuPd`) to reach the `45 mK` noise floor.

---

## One-Command Portable Reproduction

```bash
# 1. Run 6-vector condensed-matter & statistical break-test (v1 -> v2):
uv run src/break_test_icbt_v1.py

# 2. Run converged 2,400-node 3D cylindrical Hankel-Bessel solver:
uv run src/simulate_icbt_v2_hardened.py

# 3. Run G_eff -> 0 gravity-shutoff & push-to-failure cleanroom cliff audit + plot:
uv run src/audit_weakening_and_fab_cliffs.py
uv run src/render_icbt_failure_cliffs.py

# 4. Kernel-check all 12 formal theorems in Lean 4.34.1 (0 sorryAx):
lean lean/IsoCasimirTwinTheorems.lean
```

---

## Citation (BibTeX)

```bibtex
@software{herbin_2026_25672652,
  author       = {Herbin, Timothy E.},
  title        = {{Hardened Iso-Casimir Bilayer Subsurface Twin (ICBT v2) — Sub-50 um Yukawa Gravity Verification Suite}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25672652},
  url          = {https://doi.org/10.5281/zenodo.25672652}
}
```
