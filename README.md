# Design and Systematics Analysis of a Cryogenic Iso-Casimir Bilayer Torsion Apparatus for Sub-50 μm Gravity Tests

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25672652.svg)](https://doi.org/10.5281/zenodo.25672652)
[![Verify Sub-50um Apparatus Solvers & Auxiliary Checks](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml/badge.svg)](https://github.com/ScubaRC/iso-casimir-sub50um-twin/actions/workflows/verify.yml)
[![ORCID: 0009-0003-3707-1216](https://img.shields.io/badge/ORCID-0009--0003--3707--1216-A6CE39.svg)](https://orcid.org/0009-0003-3707-1216)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-blue.svg)](LICENSE)

**Author:** Timothy E. Herbin (*Scuba Research Collective — ScubaRC* · [ORCID 0009-0003-3707-1216](https://orcid.org/0009-0003-3707-1216) · `herbin.tim@gmail.com`)  
**Zenodo DOI (`v1.0.0`):** [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652) (Concept DOI: [`10.5281/zenodo.25672651`](https://doi.org/10.5281/zenodo.25672651))  
**Technical Manuscript:** [`paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf`](paper/IsoCasimir_Sub50um_Yukawa_Preprint.pdf) ([`.tex` source](paper/IsoCasimir_Sub50um_Yukawa_Preprint.tex))

**Scope Note (Projected Design Sensitivity vs. Empirical Measurement):** All `ICBT v2` sensitivity curves, crossover wavelengths, and systematic margins in this repository are **analytical and numerical apparatus design projections** (not laboratory hardware measurements). Published experimental context from Lee et al. (*Phys. Rev. Lett.* **124**, 101101, 2020) is referenced solely via primary-text scalar benchmarks ($s_{\min} = 52\,\mu\mathrm{m}$ minimum stretched-foil separation, $|\alpha| = 1$ crossover at $\lambda = 38.6\,\mu\mathrm{m}$, and text-noted $\Delta\chi^2 = 3.3$ at $\lambda = 7.1\,\mu\mathrm{m}$), without plot-read curves or digitized comparator ratios.

![ICBT v2 Apparatus Design & Projected Sub-50um Sensitivity Sheet](cad/icbt_sub50um_engineering_and_exclusion_sheet.png)

![ICBT v2 Projected Short-Range Screening Sensitivity & Cleanroom Failure Cliffs](cad/icbt_v2_weakening_and_failure_cliffs.png)

## Post-v1.0.0 Provenance & Errata Notice

> [!IMPORTANT]
> **Historical Archive vs. Current `main` Corrections:** The tagged `v1.0.0` release ([`3a5c2c50`](https://github.com/ScubaRC/iso-casimir-sub50um-twin/releases/tag/v1.0.0), archived at Zenodo DOI [`10.5281/zenodo.25672652`](https://doi.org/10.5281/zenodo.25672652)) and intermediate `main` commit `ea75d147` are preserved unaltered at their historical bytes. Relative to those archived records, current `main` incorporates the following corrections:
> 1. **Projected apparatus design study only (no measured hardware):** All `ICBT v2` sensitivity curves, crossover wavelengths, and cleanroom/cryogenic systematic margins are analytical and numerical apparatus design projections; no physical `ICBT v2` hardware has been fabricated or experimentally measured.
> 2. **Withdrawn plot-read comparator curves & ratios:** All hand-read or interpolated comparator curves, shaded empirical envelopes, and numerical improvement ratios read from Lee et al. (*Phys. Rev. Lett.* **124**, 101101, 2020) Fig. 5 in `v1.0.0` / `ea75d147` are withdrawn. Lee et al. (2020) is referenced solely via primary-text scalar benchmarks ($s_{\min} = 52\,\mu\mathrm{m}$, $|\alpha| = 1$ at $\lambda = 38.6\,\mu\mathrm{m}$, $120\omega$ torque $1.75\,\mathrm{fN\cdot m}$, and text-noted $\Delta\chi^2 = 3.3$ at $\lambda = 7.1\,\mu\mathrm{m}$).
> 3. **Yukawa $\alpha = -1$ screening limit & signed lower bound (display clipping):** For $G_{\mathrm{eff}}(r)/G_N = 1 + \alpha(1 + r/\lambda)e^{-r/\lambda}$ at $\alpha = -1$, evaluating at $r = \lambda$ yields $1 - 2/e \approx 0.2642$ (nonzero; complete cancellation $G_{\mathrm{eff}}/G_N \to 0$ holds only as $r/\lambda \to 0$, correcting `"upfront G_eff->0"` shorthand in the `v1.0.0` release text). For signed $|\alpha| \le |\alpha|_{95}(\lambda)$, the exact algebraic projected lower bound at $r = \lambda$ is $G_{\mathrm{eff}}(\lambda)/G_N \ge 1 - (2/e)|\alpha|_{95}(\lambda)$ (without `max(0, ...)` floor clamping): once $|\alpha|_{95}(\lambda) > e/2 \approx 1.359$, this bound becomes negative and leaves positive $G_{\mathrm{eff}}(\lambda)$ unconstrained (Fig. 2a is clipped at $y = 0$ strictly for display).
> 4. **Lean declaration count & untested hardware scope:** [`lean/IsoCasimirTwinTheorems.lean`](lean/IsoCasimirTwinTheorems.lean) contains `10` kernel-checked `theorem` declarations (correcting `"12 theorems"` in the `v1.0.0` release summary), verified under pinned `Lean 4.34.1` (`leanchecker --fresh` + [`lean/VerifyModuleAxioms.lean`](lean/VerifyModuleAxioms.lean)). Cleanroom fabrication, `45 mK` Meissner levitation stability, Kelvin patch nulling, and experimental force calibration remain untested laboratory tasks.

---

## Summary of Apparatus Design Projections & Systematics Findings (`ICBT v2`)

1. **Six-Vector Condensed-Matter & Statistical Break-Test (`src/break_test_icbt_v1.py`):**
   - *Sub-Attowatt Inductive SQUID + JPA Readout:* Eliminates intracavity optical laser heating (`62.1 K` `Au`-mirror quench in an initial optomechanical concept `ICBT v1`) via `< 0.05 aW` superconducting inductive flux pickup (`34.2 mK` projected radiative + near-field equilibrium, conservatively evaluated at `45 mK`), building on Meissner-levitated SQUID micromechanical architectures (Vinante et al. 2020; Fuchs et al. 2024).
   - *Varpula–Poutanen Eddy & Magnetic Johnson Suppression:* Confines levitation flux inside an enclosed top Type-I bulk `Ta` Meissner cup (`440.1 mg` puck, design $Q = 10^7$) paired with `85 nm` resistive `Au₀.₈Pd₀.₂` skins (projected $Q_{\mathrm{eddy}} = 7.44\times 10^{16}$, magnetic Johnson torque ASD $1.27\times 10^{-23}\,\mathrm{N\cdot m/\sqrt{Hz}}$).
   - *Mid-Ribbed Isolation Window:* Clamps a `1.83 μm` `AuPd/Ta/Si₃N₄/AuPd` membrane at $g_1 = g_2 = 3.0\,\mu\mathrm{m}$ ($s_{\min} = 8.0\,\mu\mathrm{m}$, `5.88×` tilt clearance at `25 μrad`, projected $\delta z_{\mathrm{CTE}} = 1.08\,\mathrm{am}$), decoupling buried density steps from Casimir/Lifshitz surface corrugation (Decca et al. 2005; Klimchitskaya, Mohideen & Mostepanenko 2009).
2. **Projected Yukawa & Nonlocal Infinite-Derivative Gravity Design Sensitivity (`src/simulate_icbt_v2_hardened.py`, `src/audit_weakening_and_fab_cliffs.py`, `src/audit_nonlocal_idg_slab.py`):**
   - **`4.2 K` Liquid-Helium Stage Projection (`0 dB` SQUID, $s_{\min} = 9.5\,\mu\mathrm{m}$):** Projects $95\%$ CL $|\alpha| = 1$ Yukawa design crossover at **`10.97 μm`** (`2`-nuisance) / **`11.36 μm`** (`4`-nuisance etch-calibrated), with directly computed projected design sensitivities $|\alpha|_{95}(10\,\mu\mathrm{m}) = 1.30$, $|\alpha|_{95}(5\,\mu\mathrm{m}) = 17.5$, and nonlocal infinite-derivative gravity (`erf(r/2ℓ_c)`; Edholm, Koshelev & Mazumdar 2016; Perivolaropoulos 2017) finite-slab `erfc` projected reach down to $\ell_c \ge \mathbf{11.76\,\mu\mathrm{m}}$ (`6.76σ` projected SNR at $\ell_c = 18.42\,\mu\mathrm{m}$, `14 d`), targeting the sub-$52\,\mu\mathrm{m}$ gap regime below the primary-text benchmarks of Lee et al. (*Phys. Rev. Lett.* **124**, 101101, 2020: $s_{\min} = 52\,\mu\mathrm{m}$, $|\alpha| = 1$ at $\lambda = 38.6\,\mu\mathrm{m}$).
   - **`45 mK` Dilution-Refrigerator Stage Projection (`10 dB` JPA, $s_{\min} = 8.0\,\mu\mathrm{m}$):** Projects $95\%$ CL $|\alpha| = 1$ design crossover at **`4.18 μm`** (`2`-nuisance) / **`4.55 μm`** (`4`-nuisance etch-calibrated) and nonlocal IDG projected reach down to $\ell_c \ge \mathbf{5.54\,\mu\mathrm{m}}$ (`127.0σ` projected SNR at $\ell_c = 18.42\,\mu\mathrm{m}$). Directly computed Stage-2 $95\%$ CL projected Yukawa sensitivities reach $|\alpha|_{95}(10\,\mu\mathrm{m}) = \mathbf{3.99\times 10^{-2}}$ (`2`-nuisance), $|\alpha|_{95}(7.1\,\mu\mathrm{m}) = \mathbf{1.14\times 10^{-1}}$ (`2`-nuisance, at the $\lambda = 7.1\,\mu\mathrm{m}$, $\Delta\chi^2 = 3.3$ wavelength noted in the text of Lee et al. 2020), $|\alpha|_{95}(5\,\mu\mathrm{m}) = \mathbf{4.45\times 10^{-1}}$ (`2`-nuisance), and $|\alpha|_{95}(38.6\,\mu\mathrm{m}) = \mathbf{3.80\times 10^{-3}}$ (`2`-nuisance).
   - **Yukawa $\alpha = -1$ Screening Limit vs. Signed $r = \lambda$ Bound:** For $G_{\mathrm{eff}}(r)/G_N = 1 + \alpha(1 + r/\lambda)e^{-r/\lambda}$ with $\alpha = -1$, evaluating at $r = \lambda$ yields $G_{\mathrm{eff}}(\lambda)/G_N = 1 - 2/e \approx 0.2642$ (nonzero), whereas complete short-range cancellation $G_{\mathrm{eff}}(r)/G_N \to 0$ is the limiting behavior as $r/\lambda \to 0$. For signed $|\alpha| \le |\alpha|_{95}(\lambda)$, the exact algebraic projected lower bound at $r = \lambda$ is $G_{\mathrm{eff}}(\lambda)/G_N \ge 1 - (2/e)|\alpha|_{95}(\lambda)$, which constrains positive fractional gravity strictly where $|\alpha|_{95}(\lambda) < e/2 \approx 1.359$ and drops below zero for $|\alpha|_{95}(\lambda) > e/2$ (Fig. 2a display clipped at $y = 0$).
   - **Self-Calibrating Cleanroom Etch Tolerance Projection:** `4-nuisance` large-gap (`40–120 μm`) profiling suppresses `±15 nm` coherent (`±169.3 nm` random RMS) asymmetric gold-trench etching bias from `1.57σ` down to `0.024σ` (`66×` reduction); macroscopic patch-potential asymmetry must reach `1,465.5 mV` (`293.1×` above `5 mV` Kelvin-nulled `AuPd`) to equal the projected `45 mK` noise floor.

---

## Portable Reproduction

```bash
# 1. Pre-run provenance hash, pinned claim-inventory, semantic-unit, and scope check:
uv run python src/verify_provenance_and_claims.py \
  --phase pre \
  --manifest data/provenance_manifest.json \
  --claims data/manuscript_claims.json \
  --claims data/manuscript_nonlocal_claims.json

# 2. (Full solver replay) Run condensed-matter break-test, 3D Hankel-Bessel & nonlocal erfc slab solvers:
uv run src/simulate_iso_casimir_yukawa.py
uv run src/break_test_icbt_v1.py
uv run src/simulate_icbt_v2_hardened.py
uv run src/audit_weakening_and_fab_cliffs.py
uv run src/audit_nonlocal_idg_slab.py

# 3. Re-render both design-projection figures and reconcile post-run input & PNG invariants:
uv run src/render_icbt_v2_sheet.py
uv run src/render_icbt_failure_cliffs.py
uv run python src/verify_provenance_and_claims.py \
  --phase post \
  --manifest data/provenance_manifest.json \
  --claims data/manuscript_claims.json \
  --claims data/manuscript_nonlocal_claims.json

# 4. Run pinned Lean 4.34.1 proof check, fresh kernel replay, and environment axiom auditor:
lean -DwarningAsError=true -o lean/IsoCasimirTwinTheorems.olean lean/IsoCasimirTwinTheorems.lean
LEAN_PATH=lean "$(elan which leanchecker)" --fresh IsoCasimirTwinTheorems
LEAN_PATH=lean lean --run lean/VerifyModuleAxioms.lean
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
