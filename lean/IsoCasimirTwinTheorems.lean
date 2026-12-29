-- SPDX-License-Identifier: MIT
-- Copyright (c) 2026 Timothy E. Herbin, Scuba Research Collective (ScubaRC)
/-!
# Auxiliary Exact-Integer Algebraic Consistency Checks for the Iso-Casimir Bilayer Apparatus
Checked in **Lean 4.34.1** (`-DwarningAsError=true`) with `leanchecker --fresh`,
`VerifyModuleAxioms.lean`, and `#print axioms` verification on all ten user theorems.

This auxiliary script checks ten discrete algebraic declarations (two integer square sign
helpers plus eight bilayer/profile-Fisher identities) accompanying the analytical/numerical
apparatus design study for the depth-inverted `[Au(H)/Si(H)]` vs. `[Si(H)/Au(H)]` bilayer
geometry and regularized profile-Fisher estimator:

1. `thm1_bilayer_depth_involution_and_iso_column`: Depth-inversion involution (`σ_z² = id`),
   exact 1D column-mass invariance (`ΔΣ = 0`), and off-diagonal density contrast `2(ρ_top - ρ_bot)² > 0`.
2. `thm2_bilayer_yukawa_double_difference`: Bilayer vertical kernel factorization
   `I_+ - I_- = (ρ_top - ρ_bot)(den - num)² > 0` and antisymmetry (`π` phase flip) under `σ_z`.
3. `thm3_homogeneous_sandwich_zero_contrast`: Homogeneous density control (`ρ_top = ρ_bot`)
   lies on the `σ_z` fixed locus and yields identically zero differential contrast.
4. `thm4_dual_track_profile_fisher_schur_pos`: `2×2` Schur-complement Cauchy–Schwarz identity
   proving `fYY * fGG - fYG² = w₁ w₂ (y₁ g₂ - y₂ g₁)² + π₀ (w₁ y₁² + w₂ y₂²) > 0`.
5. `thm5_three_parameter_profile_fisher_pos_def`: Strict positive-definiteness of the `3×3`
   prior-regularized Fisher quadratic form across `(α, η_scale, Δs₀)`.
6. `thm6_yukawa_alpha_minus_one_taylor_cancellation`: Second-order polynomial cancellation
   `2 + (-1)(1 + x)(2 - 2x + x²) = x² - x³` illustrating the `r/λ → 0` short-range limiting
   behavior `G_eff(r)/G_N → 0` for `α = -1` (whereas at `r = λ`, `G_eff(λ)/G_N = 1 - 2/e ≈ 0.2642`).
7. `thm7_symmetric_vs_asymmetric_etch_column_leak`: Exact `ΔΣ = 0` column-mass cancellation under
   equal blanket deposition errors vs. `2(ρ_hi - ρ_lo) dh` monopole leakage under asymmetric etching.
8. `thm8_bilayer_piecewise_autocorrelation_zero_monopole`: Knot continuity and exact zero
   trapezoidal sum of the 4-segment piecewise-linear bilayer cross-correlation weight `W(u)` on `[0, 4H]`.
-/

set_option autoImplicit false

namespace IsoCasimirTwinTheorems

/-- Helper: square of any integer is nonnegative. -/
theorem sq_nonneg (x : Int) : x ^ 2 ≥ 0 := by
  cases Int.le_total 0 x with
  | inl hx =>
    have : x * x ≥ 0 := Int.mul_nonneg hx hx
    grind
  | inr hx =>
    have hnx : -x ≥ 0 := by grind
    have : (-x) * (-x) ≥ 0 := Int.mul_nonneg hnx hnx
    grind

/-- Helper: square of any nonzero integer is strictly positive. -/
theorem sq_pos_of_ne_zero (x : Int) (hx : x ≠ 0) : x ^ 2 > 0 := by
  cases Int.lt_or_gt_of_ne hx with
  | inl hneg =>
    have hnx : -x > 0 := by grind
    have : (-x) * (-x) > 0 := Int.mul_pos hnx hnx
    grind
  | inr hpos =>
    have : x * x > 0 := Int.mul_pos hpos hpos
    grind

/-- Bilayer sector density pair `(rhoTop, rhoBot)` across sublayers `[0, H]` and `[H, 2H]`. -/
structure BilayerSector where
  rhoTop : Int
  rhoBot : Int
  deriving DecidableEq, Repr

/-- Vertical depth-inversion involution `σ_z` swapping top and bottom sublayers. -/
def sigmaZ (s : BilayerSector) : BilayerSector :=
  { rhoTop := s.rhoBot, rhoBot := s.rhoTop }

/-- 1D column areal-mass density `Σ = (ρ_top + ρ_bot) * H`. -/
def columnMass (h : Int) (s : BilayerSector) : Int :=
  (s.rhoTop + s.rhoBot) * h

/-- Squared density-inversion contrast `(ρ_top - ρ_bot)² + (ρ_bot - ρ_top)²`. -/
def inversionContrastSq (s : BilayerSector) : Int :=
  (s.rhoTop - (sigmaZ s).rhoTop) ^ 2 + (s.rhoBot - (sigmaZ s).rhoBot) ^ 2

/-- Theorem 1: Depth-Inversion Involution and Column-Mass Invariance. -/
theorem thm1_bilayer_depth_involution_and_iso_column
    (h : Int) (s : BilayerSector) (hne : s.rhoTop ≠ s.rhoBot) :
    sigmaZ (sigmaZ s) = s ∧
    columnMass h (sigmaZ s) = columnMass h s ∧
    inversionContrastSq s = 2 * (s.rhoTop - s.rhoBot) ^ 2 ∧
    inversionContrastSq s > 0 := by
  cases s with
  | mk rt rb =>
    dsimp [sigmaZ, columnMass, inversionContrastSq] at *
    have hdiff : rt - rb ≠ 0 := by grind
    have hsq : (rt - rb) ^ 2 > 0 := sq_pos_of_ne_zero (rt - rb) hdiff
    refine ⟨rfl, by grind, by grind, by grind⟩

/-- Scaled vertical exponential integral numerator for single-layer attenuation `u = num / den`. -/
def yukawaSectorKernel (den num : Int) (s : BilayerSector) : Int :=
  (den - num) * (s.rhoTop * den + s.rhoBot * num)

/-- Differential harmonic contrast between a sector `s` and its depth-inverted partner `sigmaZ s`. -/
def yukawaBilayerContrast (den num : Int) (s : BilayerSector) : Int :=
  yukawaSectorKernel den num s - yukawaSectorKernel den num (sigmaZ s)

/-- Theorem 2: Bilayer Double-Difference Factorization `(ρ_top - ρ_bot)(den - num)²` and Antisymmetry. -/
theorem thm2_bilayer_yukawa_double_difference
    (den num : Int) (s : BilayerSector)
    (hatten : num < den) (hrho : s.rhoTop > s.rhoBot) :
    yukawaBilayerContrast den num s = (s.rhoTop - s.rhoBot) * (den - num) ^ 2 ∧
    yukawaBilayerContrast den num s > 0 ∧
    yukawaBilayerContrast den num (sigmaZ s) = -yukawaBilayerContrast den num s := by
  cases s with
  | mk rt rb =>
    dsimp [yukawaBilayerContrast, yukawaSectorKernel, sigmaZ] at *
    have hdn : den - num > 0 := by grind
    have hdn2 : (den - num) ^ 2 > 0 := by
      have : (den - num) * (den - num) > 0 := Int.mul_pos hdn hdn
      grind
    have hdr : rt - rb > 0 := by grind
    have hpos : (rt - rb) * (den - num) ^ 2 > 0 := Int.mul_pos hdr hdn2
    refine ⟨by grind, by grind, by grind⟩

/-- Theorem 3: Homogeneous Density Control Vanishes Identically. -/
theorem thm3_homogeneous_sandwich_zero_contrast
    (den num rho0 : Int) :
    let sHom : BilayerSector := { rhoTop := rho0, rhoBot := rho0 }
    sigmaZ sHom = sHom ∧
    inversionContrastSq sHom = 0 ∧
    yukawaBilayerContrast den num sHom = 0 := by
  dsimp [sigmaZ, inversionContrastSq, yukawaBilayerContrast, yukawaSectorKernel]
  refine ⟨rfl, by grind, by grind⟩

/-- Theorem 4: `2×2` Schur-Complement Strict Positivity under Calibration Scale Marginalization. -/
theorem thm4_dual_track_profile_fisher_schur_pos
    (w1 w2 pi0 y1 y2 g1 g2 : Int)
    (hw1 : w1 > 0) (hw2 : w2 > 0) (hpi : pi0 > 0) (hy : y1 ≠ 0 ∨ y2 ≠ 0) :
    let fYY := w1 * y1 ^ 2 + w2 * y2 ^ 2
    let fYG := w1 * y1 * g1 + w2 * y2 * g2
    let fGG := w1 * g1 ^ 2 + w2 * g2 ^ 2 + pi0
    fYY * fGG - fYG ^ 2 =
      w1 * w2 * (y1 * g2 - y2 * g1) ^ 2 + pi0 * (w1 * y1 ^ 2 + w2 * y2 ^ 2) ∧
    fYY * fGG - fYG ^ 2 > 0 := by
  dsimp only
  have hcross_nn : w1 * w2 * (y1 * g2 - y2 * g1) ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt (Int.mul_pos hw1 hw2)) (sq_nonneg (y1 * g2 - y2 * g1))
  have hy1_nn : w1 * y1 ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt hw1) (sq_nonneg y1)
  have hy2_nn : w2 * y2 ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt hw2) (sq_nonneg y2)
  have hy_pos : w1 * y1 ^ 2 + w2 * y2 ^ 2 > 0 := by
    cases hy with
    | inl h1 =>
      have : w1 * y1 ^ 2 > 0 := Int.mul_pos hw1 (sq_pos_of_ne_zero y1 h1)
      grind
    | inr h2 =>
      have : w2 * y2 ^ 2 > 0 := Int.mul_pos hw2 (sq_pos_of_ne_zero y2 h2)
      grind
  have hprior_pos : pi0 * (w1 * y1 ^ 2 + w2 * y2 ^ 2) > 0 := Int.mul_pos hpi hy_pos
  have hid :
      (w1 * y1 ^ 2 + w2 * y2 ^ 2) * (w1 * g1 ^ 2 + w2 * g2 ^ 2 + pi0) -
        (w1 * y1 * g1 + w2 * y2 * g2) ^ 2 =
      w1 * w2 * (y1 * g2 - y2 * g1) ^ 2 + pi0 * (w1 * y1 ^ 2 + w2 * y2 ^ 2) := by
    grind
  exact ⟨hid, by grind⟩

/-- Theorem 5: Strict Positive-Definiteness of the 3-Parameter Profile-Fisher Quadratic Form. -/
theorem thm5_three_parameter_profile_fisher_pos_def
    (w piScale piGap y gScale gGap a e d : Int)
    (hw : w > 0) (hpis : piScale > 0) (hpig : piGap > 0) (hy : y ≠ 0)
    (hnz : a ≠ 0 ∨ e ≠ 0 ∨ d ≠ 0) :
    w * (a * y + e * gScale + d * gGap) ^ 2 + piScale * e ^ 2 + piGap * d ^ 2 > 0 := by
  have h_w_nn : w * (a * y + e * gScale + d * gGap) ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt hw) (sq_nonneg (a * y + e * gScale + d * gGap))
  have h_e_nn : piScale * e ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt hpis) (sq_nonneg e)
  have h_d_nn : piGap * d ^ 2 ≥ 0 :=
    Int.mul_nonneg (Int.le_of_lt hpig) (sq_nonneg d)
  cases hnz with
  | inl ha =>
    by_cases he : e = 0
    · by_cases hd : d = 0
      · have hay : a * y ≠ 0 := Int.mul_ne_zero ha hy
        have hlin : a * y + e * gScale + d * gGap ≠ 0 := by grind
        have hpos : w * (a * y + e * gScale + d * gGap) ^ 2 > 0 :=
          Int.mul_pos hw (sq_pos_of_ne_zero _ hlin)
        grind
      · have hpos : piGap * d ^ 2 > 0 := Int.mul_pos hpig (sq_pos_of_ne_zero d hd)
        grind
    · have hpos : piScale * e ^ 2 > 0 := Int.mul_pos hpis (sq_pos_of_ne_zero e he)
      grind
  | inr hed =>
    cases hed with
    | inl he =>
      have hpos : piScale * e ^ 2 > 0 := Int.mul_pos hpis (sq_pos_of_ne_zero e he)
      grind
    | inr hd =>
      have hpos : piGap * d ^ 2 > 0 := Int.mul_pos hpig (sq_pos_of_ne_zero d hd)
      grind

/-- Theorem 6: `α = -1` Short-Range (`r/λ → 0`) Quadratic Taylor Cancellation
    (at `r = λ`, `G_eff(λ)/G_N = 1 - 2/e ≈ 0.2642`; cancellation `→ 0` holds in the `x = r/λ → 0` limit). -/
theorem thm6_yukawa_alpha_minus_one_taylor_cancellation (x : Int) :
    2 + (-1 : Int) * (1 + x) * (2 - 2 * x + x ^ 2) = x ^ 2 - x ^ 3 ∧
    2 + (-1 : Int) * (1 + (0 : Int)) * (2 - 2 * (0 : Int) + (0 : Int) ^ 2) = 0 := by
  refine ⟨by grind, by decide⟩

/-- Theorem 7: Symmetric Blanket-Deposition Cancellation vs. Asymmetric Etch Column-Mass Leak. -/
theorem thm7_symmetric_vs_asymmetric_etch_column_leak
    (rhoHi rhoLo h dh : Int) (hrho : rhoHi > rhoLo) (hdh : dh ≠ 0) :
    let colSymA := rhoHi * (h + dh) + rhoLo * (h - dh)
    let colSymB := rhoLo * (h - dh) + rhoHi * (h + dh)
    let colAsymA := rhoHi * (h + dh) + rhoLo * (h - dh)
    let colAsymB := rhoLo * (h + dh) + rhoHi * (h - dh)
    colSymA - colSymB = 0 ∧
    colAsymA - colAsymB = 2 * (rhoHi - rhoLo) * dh ∧
    colAsymA - colAsymB ≠ 0 := by
  dsimp only
  have hdr : 2 * (rhoHi - rhoLo) ≠ 0 := by grind
  have hprod : (2 * (rhoHi - rhoLo)) * dh ≠ 0 := Int.mul_ne_zero hdr hdh
  refine ⟨by grind, by grind, ?_⟩
  grind

def wSeg1 (u : Int) : Int := u
def wSeg2 (h u : Int) : Int := 4 * h - 3 * u
def wSeg3 (h u : Int) : Int := 3 * u - 8 * h
def wSeg4 (h u : Int) : Int := 4 * h - u

/-- Theorem 8: Piecewise-Linear 4-Segment Bilayer Cross-Correlation Knot Continuity & Zero Monopole Sum. -/
theorem thm8_bilayer_piecewise_autocorrelation_zero_monopole (h : Int) :
    wSeg1 0 = 0 ∧
    wSeg1 h = wSeg2 h h ∧
    wSeg2 h (2 * h) = wSeg3 h (2 * h) ∧
    wSeg3 h (3 * h) = wSeg4 h (3 * h) ∧
    wSeg4 h (4 * h) = 0 ∧
    h * (wSeg1 0 + wSeg1 h) +
    h * (wSeg2 h h + wSeg2 h (2 * h)) +
    h * (wSeg3 h (2 * h) + wSeg3 h (3 * h)) +
    h * (wSeg4 h (3 * h) + wSeg4 h (4 * h)) = 0 := by
  unfold wSeg1 wSeg2 wSeg3 wSeg4
  refine ⟨by decide, by grind, by grind, by grind, by grind, by grind⟩

#print axioms sq_nonneg
#print axioms sq_pos_of_ne_zero
#print axioms thm1_bilayer_depth_involution_and_iso_column
#print axioms thm2_bilayer_yukawa_double_difference
#print axioms thm3_homogeneous_sandwich_zero_contrast
#print axioms thm4_dual_track_profile_fisher_schur_pos
#print axioms thm5_three_parameter_profile_fisher_pos_def
#print axioms thm6_yukawa_alpha_minus_one_taylor_cancellation
#print axioms thm7_symmetric_vs_asymmetric_etch_column_leak
#print axioms thm8_bilayer_piecewise_autocorrelation_zero_monopole

end IsoCasimirTwinTheorems
