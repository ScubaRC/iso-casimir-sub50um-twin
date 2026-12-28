# Design and Systematics Analysis of a Cryogenic Iso-Casimir Bilayer Torsion Apparatus for Sub-50 μm Gravity Tests

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25672652.svg)](https://doi.org/10.5281/zenodo.25672652)
[![Verify Sub-50um Apparatus Solvers & Auxiliary Checks](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) (Concept DOI: [`10.5281/zenodo.25672651`](https://doi.org/10.5281/zenodo.25672651))  
**Technical Manuscript:** [`paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf`](paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf)

Conceptual design and systematics simulation study for a cryogenic depth-inverted `Au/Si` iso-Casimir bilayer torsion apparatus (`ICBT v2`) targeting short-range Yukawa and nonlocal infinite-derivative gravity (`erf`/`erfc`) tests below `50 μm`. Includes condensed-matter thermal and Varpula–Poutanen magnetic-Johnson break-tests, cleanroom fabrication failure-cliff sweeps, 3D cylindrical Hankel–Bessel and finite-slab `erfc` solvers, watertight `.stl` / MuJoCo MJCF CAD assemblies, and an auxiliary exact-integer algebraic consistency script (`lean/IsoCasimirTwinTheorems.lean`).

![ICBT v2 Engineering & Sub-50um Exclusion Sheet](cad/icbt_sub50um_engineering_and_exclusion_sheet.png)

![ICBT v2 Cleanroom Failure Cliffs & Short-Range Screening Window](cad/icbt_v2_weakening_and_failure_cliffs.png)

---

## Summary of Design & Systematics Findings (`ICBT v2`)

1. **Six-Vector Condensed-Matter & Statistical Break-Test (`src/break_test_icbt_v1.py`):**
   - *Sub-Attowatt Inductive SQUID + JPA Readout:* Eliminates intracavity optical laser heating (`62.1 K` `Au`-mirror quench in an initial optomechanical concept `ICBT v1`) via `< 0.05 aW` superconducting inductive flux pickup (`34.2 mK` radiative + near-field equilibrium, conservatively evaluated at `45 mK`), building on Meissner-levitated SQUID micromechanical architectures (Vinante et al. 2020; Fuchs et al. 2024).
   - *Varpula–Poutanen Eddy & Magnetic Johnson Suppression:* Confines levitation flux inside an enclosed top Type-I bulk `Ta` Meissner cup (`440.1 mg` puck, $Q = 10^7$) paired with `85 nm` resistive `Au₀.₈Pd₀.₂` skins ($Q_{\mathrm{eddy}} = 7.4\times 10^{16}$, magnetic Johnson torque ASD $1.27\times 10^{-23}\,\mathrm{N\cdot m/\sqrt{Hz}}$).
   - *Mid-Ribbed Isolation Window:* Clamps a `1.83 μm` `AuPd/Ta/Si₃N₄/AuPd` membrane at $g_1 = g_2 = 3.0\,\mu\mathrm{m}$ ($s_{\min} = 8.0\,\mu\mathrm{m}$, `5.9×` tilt clearance at `25 μrad`, $\delta z_{\mathrm{CTE}} = 1.08\,\mathrm{am}$), decoupling buried density steps from Casimir/Lifshitz surface corrugation (Decca et al. 2005; Klimchitskaya, Mohideen & Mostepanenko 2009).
2. **Projected Yukawa & Nonlocal Infinite-Derivative Gravity Sensitivity (`src/simulate_icbt_v2_hardened.py`, `src/audit_weakening_and_fab_cliffs.py`, `src/audit_nonlocal_idg_slab.py`):**
   - **`4.2 K` Liquid-Helium Stage (`0 dB` SQUID, $s_{\min} = 9.5\,\mu\mathrm{m}$):** Projects $95\%$ CL $|\alpha| = 1$ Yukawa crossover at **`10.97 μm`** (`2`-nuisance) / **`11.36 μm`** (`4`-nuisance etch-calibrated), and nonlocal infinite-derivative gravity (`erf(r/2ℓ_c)`; Edholm, Koshelev & Mazumdar 2016; Perivolaropoulos 2017) finite-slab `erfc` sensitivity down to $\ell_c \ge \mathbf{11.76\,\mu\mathrm{m}}$ (`6.8σ` at $\ell_c \approx 18.4\,\mu\mathrm{m}$ for $s_{\min} = 9.5\,\mu\mathrm{m}$, `14 d`; $\ell_c \ge 10.71\,\mu\mathrm{m}$, `8.6–9.4σ` at $s_{\min} = 8.0\,\mu\mathrm{m}$), compared against $\ell_c \ge 46.67\,\mu\mathrm{m}$ (`0.025σ`) for Eöt-Wash 2020 at $s_{\min} = 52\,\mu\mathrm{m}$.
   - **`45 mK` Dilution-Refrigerator Stage (`10 dB` JPA, $s_{\min} = 8.0\,\mu\mathrm{m}$):** Projects $95\%$ CL $|\alpha| = 1$ crossover at **`4.18 μm`** (`2`-nuisance) / **`4.55 μm`** (`4`-nuisance etch-calibrated) and nonlocal IDG reach down to $\ell_c \ge \mathbf{5.54\,\mu\mathrm{m}}$ (`127σ` at $\ell_c \approx 18.4\,\mu\mathrm{m}$). Relative to Eöt-Wash 2020 (`Lee et al. 2020 PRL 124, 101101`, Fig. 5: $|\alpha|_{95} \approx 92$ at $\lambda = 10\,\mu\mathrm{m}$ and $|\alpha|_{95} \approx 1.7\times 10^3$ at $\lambda = 5\,\mu\mathrm{m}$), Stage-2 projects a **`~2,160–2,300×`** improvement at `10 μm` ($|\alpha|_{95} = 0.040\text{--}0.043$) and **`~3,100–3,800×`** at `5 μm` ($|\alpha|_{95} = 0.445\text{--}0.55$).
   - **Self-Calibrating Cleanroom Etch Tolerance:** `4-nuisance` large-gap (`40–120 μm`) profiling suppresses `±15 nm` coherent (`±169 nm` random RMS) asymmetric gold-trench etching bias from `1.57σ` down to `0.024σ` (`66×` reduction); macroscopic patch-potential asymmetry must reach `1,466 mV` (`293×` above `5 mV` Kelvin-nulled `AuPd`) to equal the `45 mK` noise floor.

---

## Portable Reproduction

```bash
# 1. Run condensed-matter & statistical break-test (v1 -> v2) and 3D Hankel-Bessel Yukawa solver:
uv run src/simulate_iso_casimir_yukawa.py
uv run src/break_test_icbt_v1.py
uv run src/simulate_icbt_v2_hardened.py

# 2. Run short-range screening, cleanroom failure-cliff, and 3D nonlocal IDG erfc slab analyses:
uv run src/audit_weakening_and_fab_cliffs.py
uv run src/audit_nonlocal_idg_slab.py
uv run src/render_icbt_failure_cliffs.py

# 3. Run auxiliary exact-integer algebraic consistency checks in Lean 4.34.1:
lean -DwarningAsError=true lean/IsoCasimirTwinTheorems.lean
```

---

## Citation (BibTeX)

```bibtex
@software{herbin_2026_25672652,
  author       = {Herbin, Timothy E.},
  title        = {{Design and Systematics Analysis of a Cryogenic Iso-Casimir Bilayer Torsion Apparatus for Sub-50 um Gravity Tests}},
  month        = dec,
  year         = 2026,
  publisher    = {Zenodo},
  version      = {1.0.0},
  doi          = {10.5281/zenodo.25672652},
  url          = {https://doi.org/10.5281/zenodo.25672652}
}
```
