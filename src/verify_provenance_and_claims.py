#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Timothy E. Herbin, Scuba Research Collective (ScubaRC)
"""Fail-closed pinned-inventory provenance, producer-ledger, typed-JSON, semantic-unit, and post-output verifier.

Enforces:
  1. Exact authorized SHA-256 and canonical JSON content digests for
     ``data/provenance_manifest.json`` and all authorized ``data/manuscript_*claims.json`` files,
     with strict JSON parsing rejecting duplicate keys, explicit non-finite constants (``NaN``,
     ``+-Infinity``), and numeric exponent overflows (e.g. ``1e309``, ``-1e309``) with structured
     field-and-code diagnostics (zero unhandled Python tracebacks).
  2. Complete hardcoded ``REQUIRED_ARTIFACT_IDS_AND_PATHS`` (16 artifacts) and
     ``REQUIRED_CLAIM_IDS_AND_UNITS`` (64 claims) inventories so deleting any required claim or
     deleting any unreferenced artifact entry (even if also deleted on disk) fails closed (`rc = 1`).
  3. Dual semantic unit verification cross-checking every claim's ``units`` string against both
     its exact pinned canonical unit and ``SOURCE_PATH_SEMANTIC_UNIT_RULES``.
  4. Strict baseline separation, explicit current-run producer provenance, and failure-evidence retention:
       - ``--phase pre`` verifies exact raw byte sizes and SHA-256 digests of all 16/16 tracked
         repository artifacts, validates all 64/64 declared claims against bundled baseline JSONs,
         verifies 100% bijective leaf-rule coverage across the 3 solver-regenerated JSONs, archives
         a cryptographic pre-run baseline snapshot outside ``REPO_ROOT``, and (with
         ``--prepare-producer-workspace --init-producer-ledger <path>``) unlinks all 7 preexisting
         producer output paths (`5` produced `data/*.json` + `2` produced `cad/*.png`) from the
         working tree and initializes a nonce-bound producer provenance ledger.
       - ``--phase run-producers`` executes the 7 tracked producer scripts in topological order,
         verifying each output path is absent prior to execution (`pre_exec_output_absent == True`),
         recording per-producer execution status, exit codes, timestamps, byte counts, and SHA-256s
         into ``producer_status.json``, copying ONLY genuinely current-run produced outputs into
         ``<evidence_dir>/regenerated_outputs/``, and halting immediately with non-zero exit code
         on first producer failure without mislabeling unrun outputs as fresh.
       - ``--phase post`` requires both ``--baseline-dir`` and ``--producer-ledger`` (physically
         outside ``REPO_ROOT`` and bound by matching cryptographic ``run_nonce``), verifies explicit
         current-run producer provenance for all 7 produced outputs (never inferring execution from
         hash difference, so byte-identical fresh outputs pass while stale or unexecuted outputs
         fail closed), re-verifies all 16/16 baseline snapshot pins plus 11/16 immutable non-produced
         working-tree pins and 2/16 exact-pinned generated JSONs (`13/16` exact raw byte+SHA-256 pins),
         executes overflow-safe ``Decimal`` recursive typed JSON structure and 1,812-leaf reconciliation
         on the 3 floating-point solver JSONs, re-verifies all 64/64 scientific claims, validates
         2/2 regenerated PNG figures, and universally writes ``--report-json`` (`allow_nan=False`)
         on both pass and fail.
  5. Explicit qualification of numerical tolerances: all non-zero ``rel_tol`` parameters (and ``0-ULP``
     quantized summary invariants) are proposed conservative, fail-closed engineering acceptance
     thresholds motivated by static source-algorithm inspection — NOT formally proven cross-platform
     forward-error upper bounds.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
from decimal import Context, Decimal
import hashlib
import json
import math
from pathlib import Path
import re
import secrets
import shutil
import struct
import subprocess
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
EXPECTED_REPOSITORY = "iso-casimir-sub50um-twin"
BASELINE_SNAPSHOT_MANIFEST_NAME = "baseline_snapshot_manifest.json"
BASELINE_SNAPSHOT_SCHEMA = "scubarc.baseline_snapshot.v2"
PRODUCER_LEDGER_SCHEMA = "scubarc.producer_ledger.v1"
PROVENANCE_RECEIPT_SCHEMA = "scubarc.typed_json_provenance_receipt.v2"

TOLERANCE_QUALIFICATION_NOTICE = (
    "All per-leaf tolerances in METHOD_TOLERANCE_CLASSES are proposed conservative, fail-closed "
    "engineering acceptance thresholds motivated by static source-code inspection of the numerical "
    "algorithms in src/break_test_icbt_v1.py, src/simulate_icbt_v2_hardened.py, and "
    "src/simulate_iso_casimir_yukawa.py. They are NOT formally proven cross-platform IEEE-754 / libm / "
    "BLAS forward-error upper bounds, and were never fitted to observed runner discrepancies."
)

# High-precision 80-digit Decimal context (not exact rational arithmetic for all binary64 combinations) preventing binary64 subtraction/division overflow
# (e.g. +1.7e308 - (-1.7e308) = 3.4e308 > DBL_MAX, or 1e20 / 5e-324 = 2.024e343 > DBL_MAX).
DEC_CTX = Context(prec=80, Emax=1000000, Emin=-1000000)

ALLOWED_EVIDENCE_TIERS = {"bundled_summary_json", "bundled_fetch_manifest"}
REQUIRED_ARTIFACT_KEYS = {
    "artifact_id",
    "path",
    "bytes",
    "sha256",
    "role",
    "provenance_note",
}
REQUIRED_CLAIM_KEYS = {
    "claim_id",
    "manuscript_location",
    "source_file",
    "json_path",
    "expected_value",
    "abs_tol",
    "units",
    "evidence_tier",
}

AUTHORIZED_MANIFEST_RELPATH = "data/provenance_manifest.json"
AUTHORIZED_MANIFEST_FILE_SHA256 = "bf64aadb4a44882d84f4f788f50961ef4ea50801c97889ffc4b37b22e76b1b7a"
AUTHORIZED_MANIFEST_CANONICAL_SHA256 = "e2e7c64c12e320dc3d6f5b1c4ef7488b6c8dc48e5f7ee2dc836025118dc6b9c2"

# rel_path -> (exact_file_sha256, canonical_json_sha256)
AUTHORIZED_CLAIMS_FILES_SHA256: dict[str, tuple[str, str]] = {
    "data/manuscript_claims.json": (
        "272fd0713a090bf214ca247c69d4c47542d2debf6cb79877fd61d0eb2f6ea2dc",
        "b31ef07e789f921791acb566ff259c7d868c63cf1f9688d55e3c2a8acb3e8ece",
    ),
    "data/manuscript_nonlocal_claims.json": (
        "2ef30aba78a8de527fa35645f65e7b6d09e0b2a8c79f938c705a4e6f5b5fb330",
        "15c772280ab59d12f6a92fb30e1000994f8e659da296ca884a0d2143098c33a2",
    ),
}

# artifact_id -> expected repo-relative path (16 total pinned artifacts)
REQUIRED_ARTIFACT_IDS_AND_PATHS: dict[str, str] = {
    "audit_nonlocal_idg_slab_py": "src/audit_nonlocal_idg_slab.py",
    "audit_weakening_and_fab_cliffs_py": "src/audit_weakening_and_fab_cliffs.py",
    "break_test_icbt_v1_py": "src/break_test_icbt_v1.py",
    "build_icbt_cad_and_plots_py": "src/build_icbt_cad_and_plots.py",
    "icbt_cad_and_mjcf_summary": "data/icbt_cad_and_mjcf_summary.json",
    "icbt_v1_break_test_report": "data/icbt_v1_break_test_report.json",
    "icbt_v2_hardened_results": "data/icbt_v2_hardened_results.json",
    "icbt_v2_integrity_and_weakening_cliffs": "data/icbt_v2_integrity_and_weakening_cliffs.json",
    "icbt_v2_nonlocal_idg_slab_results": "data/icbt_v2_nonlocal_idg_slab_results.json",
    "iso_casimir_yukawa_results": "data/iso_casimir_yukawa_results.json",
    "iso_lean_auditor": "lean/VerifyModuleAxioms.lean",
    "iso_lean_theorems": "lean/IsoCasimirTwinTheorems.lean",
    "render_icbt_failure_cliffs_py": "src/render_icbt_failure_cliffs.py",
    "render_icbt_v2_sheet_py": "src/render_icbt_v2_sheet.py",
    "simulate_icbt_v2_hardened_py": "src/simulate_icbt_v2_hardened.py",
    "simulate_iso_casimir_yukawa_py": "src/simulate_iso_casimir_yukawa.py",
}


@dataclass(frozen=True)
class ProducerSpec:
    producer_id: str
    script_relpath: str
    output_relpath: str
    verification_mode: str


# Static topological producer DAG verified across src/*.py:
#   1. simulate_iso_casimir_yukawa.py      -> data/iso_casimir_yukawa_results.json
#   2. break_test_icbt_v1.py               -> data/icbt_v1_break_test_report.json
#   3. simulate_icbt_v2_hardened.py        -> data/icbt_v2_hardened_results.json
#   4. audit_weakening_and_fab_cliffs.py   (reads #3) -> data/icbt_v2_integrity_and_weakening_cliffs.json
#   5. audit_nonlocal_idg_slab.py          (reads #3) -> data/icbt_v2_nonlocal_idg_slab_results.json
#   6. render_icbt_v2_sheet.py             (reads immutable icbt_cad_and_mjcf_summary.json, cad/*.stl, #1, #2, #3)
#                                          -> cad/icbt_sub50um_engineering_and_exclusion_sheet.png
#   7. render_icbt_failure_cliffs.py       (reads #3, #4) -> cad/icbt_v2_weakening_and_failure_cliffs.png
EXPECTED_PRODUCER_PIPELINE: tuple[ProducerSpec, ...] = (
    ProducerSpec(
        producer_id="simulate_iso_casimir_yukawa",
        script_relpath="src/simulate_iso_casimir_yukawa.py",
        output_relpath="data/iso_casimir_yukawa_results.json",
        verification_mode="typed_json_reconciliation",
    ),
    ProducerSpec(
        producer_id="break_test_icbt_v1",
        script_relpath="src/break_test_icbt_v1.py",
        output_relpath="data/icbt_v1_break_test_report.json",
        verification_mode="typed_json_reconciliation",
    ),
    ProducerSpec(
        producer_id="simulate_icbt_v2_hardened",
        script_relpath="src/simulate_icbt_v2_hardened.py",
        output_relpath="data/icbt_v2_hardened_results.json",
        verification_mode="typed_json_reconciliation",
    ),
    ProducerSpec(
        producer_id="audit_weakening_and_fab_cliffs",
        script_relpath="src/audit_weakening_and_fab_cliffs.py",
        output_relpath="data/icbt_v2_integrity_and_weakening_cliffs.json",
        verification_mode="exact_generated_sha256_pin",
    ),
    ProducerSpec(
        producer_id="audit_nonlocal_idg_slab",
        script_relpath="src/audit_nonlocal_idg_slab.py",
        output_relpath="data/icbt_v2_nonlocal_idg_slab_results.json",
        verification_mode="exact_generated_sha256_pin",
    ),
    ProducerSpec(
        producer_id="render_icbt_v2_sheet",
        script_relpath="src/render_icbt_v2_sheet.py",
        output_relpath="cad/icbt_sub50um_engineering_and_exclusion_sheet.png",
        verification_mode="png_structure_and_dimensions",
    ),
    ProducerSpec(
        producer_id="render_icbt_failure_cliffs",
        script_relpath="src/render_icbt_failure_cliffs.py",
        output_relpath="cad/icbt_v2_weakening_and_failure_cliffs.png",
        verification_mode="png_structure_and_dimensions",
    ),
)

PRODUCER_SPEC_BY_OUTPUT: dict[str, ProducerSpec] = {
    ps.output_relpath: ps for ps in EXPECTED_PRODUCER_PIPELINE
}

# Disjoint post-run partition of the 16 tracked manifest artifacts:
#   - 11 non-produced immutable repository files (8 src/*.py, 2 lean/*.lean, 1 data/icbt_cad_and_mjcf_summary.json)
#   -  2 producer-generated exact-pinned JSONs (icbt_v2_integrity_and_weakening_cliffs.json, icbt_v2_nonlocal_idg_slab_results.json)
#   -  3 producer-generated typed-reconciled JSONs (icbt_v1_break_test_report.json, icbt_v2_hardened_results.json, iso_casimir_yukawa_results.json)
TYPED_RECONCILED_GENERATED_JSON_RELPATHS: tuple[str, ...] = (
    "data/icbt_v1_break_test_report.json",
    "data/icbt_v2_hardened_results.json",
    "data/iso_casimir_yukawa_results.json",
)
EXACT_GENERATED_PINNED_JSON_RELPATHS: frozenset[str] = frozenset(
    {
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
    }
)
IMMUTABLE_NONPRODUCED_RELPATHS: frozenset[str] = frozenset(
    set(REQUIRED_ARTIFACT_IDS_AND_PATHS.values())
    - set(TYPED_RECONCILED_GENERATED_JSON_RELPATHS)
    - set(EXACT_GENERATED_PINNED_JSON_RELPATHS)
)
EXACT_PINNED_POST_RELPATHS: frozenset[str] = IMMUTABLE_NONPRODUCED_RELPATHS | EXACT_GENERATED_PINNED_JSON_RELPATHS
assert len(IMMUTABLE_NONPRODUCED_RELPATHS) == 11
assert len(EXACT_GENERATED_PINNED_JSON_RELPATHS) == 2
assert len(EXACT_PINNED_POST_RELPATHS) == 13
assert len(TYPED_RECONCILED_GENERATED_JSON_RELPATHS) == 3

EXPECTED_GENERATED_JSON_LEAF_COUNTS: dict[str, int] = {
    "data/icbt_v1_break_test_report.json": 93,
    "data/icbt_v2_hardened_results.json": 451,
    "data/iso_casimir_yukawa_results.json": 1268,
}


# ==============================================================================
# PROPOSED CONSERVATIVE / FAIL-CLOSED ENGINEERING ACCEPTANCE THRESHOLD CLASSES
# ==============================================================================
# Let u = 2^-53 ~= 1.1102230246251565e-16 denote IEEE-754 binary64 unit roundoff.
# IMPORTANT QUALIFICATION:
#   Every tolerance class below defines a proposed conservative, fail-closed engineering
#   acceptance threshold motivated by static source-code inspection of src/break_test_icbt_v1.py,
#   src/simulate_icbt_v2_hardened.py, and src/simulate_iso_casimir_yukawa.py.
#   None of these thresholds is claimed as a formally proven cross-platform forward-error upper
#   bound across arbitrary compilers/CPUs/libm/BLAS builds, and none was tuned to observed runner deltas.
@dataclass(frozen=True)
class MethodToleranceClass:
    rule_id: str
    expected_type: str  # "str" | "bool" | "int" | "float" | "null"
    abs_tol: float
    rel_tol: float
    is_exact: bool
    proven_cross_platform_bound: bool
    threshold_qualification: str
    source_evidence_and_rationale: str


METHOD_TOLERANCE_CLASSES: dict[str, MethodToleranceClass] = {
    "EXACT_CATEGORICAL_STRING": MethodToleranceClass(
        rule_id="EXACT_CATEGORICAL_STRING",
        expected_type="str",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="fail_closed_exact_categorical_invariant",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py lines 96, 155, 222, 300, 426 ('VERDICT_V1' and 'comparisons.*.case'). "
            "Discrete verdict or benchmark case identifier string; exact string equality required."
        ),
    ),
    "EXACT_BOOLEAN_VERDICT": MethodToleranceClass(
        rule_id="EXACT_BOOLEAN_VERDICT",
        expected_type="bool",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="fail_closed_exact_boolean_invariant",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py lines 107 ('v1_quenches_niobium_with_Au_mirror') and 225 "
            "('v1_crashes_at_stated_150urad_spec'). Strict Python bool type (not int) and exact equality required."
        ),
    ),
    "EXACT_INTEGER_COUNT": MethodToleranceClass(
        rule_id="EXACT_INTEGER_COUNT",
        expected_type="int",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="fail_closed_exact_integer_invariant",
        source_evidence_and_rationale=(
            "Discrete integer count or index; strict Python int type (neither bool nor float) and exact equality required."
        ),
    ),
    "EXACT_NULL_SENTINEL": MethodToleranceClass(
        rule_id="EXACT_NULL_SENTINEL",
        expected_type="null",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="fail_closed_exact_null_invariant",
        source_evidence_and_rationale="Explicit JSON null sentinel; strict None identity required.",
    ),
    "EXACT_INPUT_DESIGN_OR_GRID_FLOAT": MethodToleranceClass(
        rule_id="EXACT_INPUT_DESIGN_OR_GRID_FLOAT",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="fail_closed_exact_0ulp_input_or_grid_invariant",
        source_evidence_and_rationale=(
            "Source: literal apparatus/material design input echoes (break_test_icbt_v1.py lines 106, 157, 159, 162, "
            "223-224, 429, 355; simulate_icbt_v2_hardened.py lines 176-197, 240-244, 265, 269-270; "
            "simulate_iso_casimir_yukawa.py lines 105, 108, 198-201, 315-349, 444-447, 469-473), published literature "
            "table literals (lines 488-524), and round(float(x), 4) on np.geomspace(0.5, 100.0, 100|120) abscissa "
            "grids (v2 line 171/258; yukawa line 313/465). Enforced as a proposed fail-closed 0-ULP IEEE-754 binary64 "
            "engineering design threshold (not a proven cross-platform invariance bound)."
        ),
    ),
    "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT": MethodToleranceClass(
        rule_id="EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=0.0,
        is_exact=True,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_fail_closed_0ulp_quantized_summary_invariant",
        source_evidence_and_rationale=(
            "Source: 38 summary outputs explicitly formatted with CPython round(expr, d) across d in {2, 3, 4} "
            "(break_test_icbt_v1.py lines 104-105, 109, 156, 302-303, 384, 427-428 including "
            "'attack4_exact_hankel_vs_wkb.comparisons.4.wkb_overestimate_pct' = 23.81 and snapshot false-positive rates "
            "0.0922 / 0.047; simulate_icbt_v2_hardened.py lines 252, 261-262, 264, 271 including root-level "
            "'eotwash_120w_exact_hankel_fNm' = 1.67; simulate_iso_casimir_yukawa.py lines 104, 106-107, 456, 468). "
            "No unexecuted pre-rounding tie-margin bound is claimed; enforced strictly as a proposed fail-closed "
            "0-ULP engineering design threshold (not a proven cross-platform invariance bound)."
        ),
    ),
    "SCALAR_CLOSED_FORM_TRANSCENDENTAL": MethodToleranceClass(
        rule_id="SCALAR_CLOSED_FORM_TRANSCENDENTAL",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=1.0e-13,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold",
        source_evidence_and_rationale=(
            "Source: closed-form scalar algebraic and elementary math.{sqrt,exp} / pow expressions in "
            "break_test_icbt_v1.py:attack1_thermal_quench_audit() lines 52-94 & attack2_magnetic_johnson_and_vortex_q() "
            "lines 118-153, simulate_icbt_v2_hardened.py lines 88-168 & 196-205, and simulate_iso_casimir_yukawa.py "
            "lines 146-214 & 299-368 (<=25 scalar operations, max exp argument t_shield_nb/39e-9 = 200/39 ~= 5.13 in "
            "yukawa line 195; standard scalar rounding scale ~40*u ~= 4.44e-15). Proposed conservative engineering "
            "acceptance threshold: rel_tol = 1.0e-13, abs_tol = 0.0 (not a proven cross-libm upper bound)."
        ),
    ),
    "WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE": MethodToleranceClass(
        rule_id="WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=1.0e-12,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold",
        source_evidence_and_rationale=(
            "Source: simulate_iso_casimir_yukawa.py:fourier_bessel_annulus_torque() lines 48-92 (n_radial_pts = 256 "
            "non-negative integrand with np.sqrt, np.exp(-q*sep_s), (1 - np.exp(-q*h))**2, and np.trapezoid; used in "
            "break_test_icbt_v1.py line 295 'wkb_Nm' and yukawa lines 372, 388, 423-427 'N_newt_*_smin_Nm' & "
            "'alpha95_stat_only.*', where dominant s_min = 6.9-8.5 um at lambda >= 0.5 um has q*s_min <= 17.0 and "
            "qh >= 48/9.8e-3 * 35e-6 = 0.1714; nominal positive-sum rounding scale ~350*u ~= 3.89e-14). Proposed "
            "conservative engineering acceptance threshold: rel_tol = 1.0e-12, abs_tol = 0.0."
        ),
    ),
    "HANKEL_2D_OSCILLATORY_BESSEL_QUADRATURE": MethodToleranceClass(
        rule_id="HANKEL_2D_OSCILLATORY_BESSEL_QUADRATURE",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=1.0e-10,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py:exact_hankel_bessel_annulus_torque() lines 239-282 ('exact_hankel_Nm'): "
            "inner oscillatory integral F_n(k) = int_{r_in}^{r_out} r * J_n(k*r) dr with n_sym in {48, 200}, "
            "len(r_grid) = 140, len(k_grid) = 320 via scipy.special.jv(n_sym, kr_mat) and np.trapezoid, squared and "
            "integrated against exp(-q_k*sep_s). Motivated by AMOS/Cephes jv recurrence/asymptotic rounding and "
            "oscillatory Bessel lobe cancellation across [r_in, r_out], rel_tol = 1.0e-10, abs_tol = 0.0 is set as a "
            "proposed conservative fail-closed engineering acceptance threshold (not a proven cross-SciPy bound)."
        ),
    ),
    "FISHER_1NUISANCE_FD_SCHUR_WKB": MethodToleranceClass(
        rule_id="FISHER_1NUISANCE_FD_SCHUR_WKB",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=2.0e-8,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py lines 346-372 ('alpha95_1nuis_v1') and simulate_iso_casimir_yukawa.py "
            "lines 370-453 ('alpha95.*' & 'alpha95_at_*'): combines forward finite-difference derivative "
            "(N(s + ds_fd) - N(s))/ds_fd at step ds_fd = 1.0e-9 m over s in [6.9e-6, 120e-6] m (where q_min = 48/9.8e-3 "
            "= 4898 m^-1 gives q_min*ds_fd ~= 4.9e-6, i.e. ~5.3-digit subtraction cancellation factor 2/(q_min*ds_fd) "
            "~= 4.08e5 in metrology variance weights) with 1-nuisance scalar Schur complement F_aa - F_ae^2/F_ee and "
            "log-log linear interpolation np.interp(log10(lambda)). Proposed conservative fail-closed engineering "
            "acceptance threshold: rel_tol = 2.0e-8, abs_tol = 0.0 (not a proven cross-platform bound)."
        ),
    ),
    "FISHER_2NUISANCE_FD_INV3X3": MethodToleranceClass(
        rule_id="FISHER_2NUISANCE_FD_INV3X3",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=1.0e-7,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py lines 375-380 ('alpha95_2nuis_with_s0', ds_fd = 1.0e-9 m) and "
            "simulate_icbt_v2_hardened.py lines 33-77 & 206-259 ('alpha95_2nuisance_hankel.*' & 'alpha95_at_*', "
            "ds_fd = 2.0e-9 m, N_r = 160, 1800 <= N_k <= 5000): combines forward finite-difference Newtonian gradient "
            "g_s0 (~5-digit cancellation), 2D Hankel-Bessel quadrature, and unscaled 3x3 normal-equations Fisher Gram "
            "matrix inversion np.linalg.inv((X.T * w_inv) @ X + P) profiling (eta_scale, Delta_s0). Proposed "
            "conservative fail-closed engineering acceptance threshold: rel_tol = 1.0e-7, abs_tol = 0.0 (strictly "
            "tighter than every Table 1 manuscript claim tolerance >= 2.52e-7; not a proven cross-BLAS upper bound)."
        ),
    ),
    "FFT_HIGH_HARMONIC_CANCELLATION": MethodToleranceClass(
        rule_id="FFT_HIGH_HARMONIC_CANCELLATION",
        expected_type="float",
        abs_tol=0.0,
        rel_tol=1.0e-7,
        is_exact=False,
        proven_cross_platform_bound=False,
        threshold_qualification="proposed_conservative_fail_closed_engineering_threshold_stricter_than_coherent_heuristic",
        source_evidence_and_rationale=(
            "Source: break_test_icbt_v1.py:attack3_mechanical_stability_and_runout() lines 193-228 (n_phi = 4096, "
            "g1_v1 = 2.0e-6 m, z_tilt = 1.2e-6 m, z_imp = 6.0e-9 m; g1_v2 = 3.2e-6 m): extracts m in {48, 200} "
            "harmonics (|~P_48| ~= 5.82e-10 Pa, |~P_200| ~= 1.0e-10 Pa) via np.fft.rfft from P_cas(phi) ~ g(phi)^-4 "
            "(peak ||P||_inf ~= 3.17e-3 Pa at g_min = 0.8 um, harmonic ratio ||P||_inf / |~P_200| ~= 3.2e7). Note exact "
            "arithmetic: a coherent worst-case triangle-inequality heuristic 3.2e7 * 50 * 2^-53 = 1.7763568e-7 EXCEEDS "
            "1.0e-7 (whereas uncorrelated N_phi = 4096 RMS scaling gives 1.776e-7 / sqrt(4096) ~= 2.78e-9). Thus "
            "rel_tol = 1.0e-7, abs_tol = 0.0 is explicitly an intentionally conservative, fail-closed engineering "
            "acceptance threshold (NOT a proven worst-case cross-platform upper bound, and purposefully not widened)."
        ),
    ),
}


def _register_rule(registry: dict[str, MethodToleranceClass], path: str, class_id: str) -> None:
    if path in registry:
        raise RuntimeError(f"Duplicate leaf rule registration for path: {path}")
    if class_id not in METHOD_TOLERANCE_CLASSES:
        raise RuntimeError(f"Unknown MethodToleranceClass '{class_id}' for path: {path}")
    registry[path] = METHOD_TOLERANCE_CLASSES[class_id]


def build_exhaustive_generated_json_leaf_rules() -> dict[str, dict[str, MethodToleranceClass]]:
    """Builds the explicit, zero-wildcard 1,812-leaf specification table across all 3 generated JSONs."""
    # --------------------------------------------------------------------------
    # 1. data/icbt_v1_break_test_report.json (93 explicit concrete leaf paths)
    # --------------------------------------------------------------------------
    v1_rules: dict[str, MethodToleranceClass] = {}
    _register_rule(v1_rules, "attack1_thermal_quench.VERDICT_V1", "EXACT_CATEGORICAL_STRING")
    _register_rule(v1_rules, "attack1_thermal_quench.max_radiative_cooling_at_20mK_metal_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.max_radiative_cooling_at_20mK_blackrim_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_optical_input_power_needed_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_intracavity_circulating_power_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_absorbed_power_Au_mirror_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_absorbed_power_1ppm_supermirror_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_T_eq_Au_mirror_K", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_T_eq_1ppm_supermirror_K", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v1_rules, "attack1_thermal_quench.niobium_Tc_K", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack1_thermal_quench.v1_quenches_niobium_with_Au_mirror", "EXACT_BOOLEAN_VERDICT")
    _register_rule(v1_rules, "attack1_thermal_quench.nfrht_power_from_80mK_window_W", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack1_thermal_quench.v2_squid_flux_plus_22mK_window_T_eq_K", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")

    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.VERDICT_V1", "EXACT_CATEGORICAL_STRING")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.required_B_lev_mT", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_rim_coil_B_stray_mT", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_Q_eddy_limit_in_cryo_Au", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_assumed_Q", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_Q_shortfall_factor", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_magnetic_johnson_ASD_Nm_rtHz", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v1_nb_thinfilm_vortex_Q_ceiling", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v2_top_confined_AuPd_Q_eddy", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v1_rules, "attack2_magnetic_johnson_eddy.v2_magnetic_johnson_ASD_Nm_rtHz", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")

    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.VERDICT_V1", "EXACT_CATEGORICAL_STRING")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_stated_150urad_2body_excursion_um", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_g1_gap_um", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_crashes_at_stated_150urad_spec", "EXACT_BOOLEAN_VERDICT")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_spindle_impulse_48w_pressure_Pa", "FFT_HIGH_HARMONIC_CANCELLATION")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_spindle_impulse_48w_leak_torque_Nm", "FFT_HIGH_HARMONIC_CANCELLATION")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v1_spindle_impulse_200w_leak_torque_Nm", "FFT_HIGH_HARMONIC_CANCELLATION")
    _register_rule(v1_rules, "attack3_tilt_crash_and_runout.v2_ribbed_3p2um_gap_48w_leak_torque_Nm", "FFT_HIGH_HARMONIC_CANCELLATION")

    for idx in range(6):
        p = f"attack4_exact_hankel_vs_wkb.comparisons.{idx}"
        _register_rule(v1_rules, f"{p}.case", "EXACT_CATEGORICAL_STRING")
        _register_rule(v1_rules, f"{p}.wkb_Nm", "WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE")
        _register_rule(v1_rules, f"{p}.exact_hankel_Nm", "HANKEL_2D_OSCILLATORY_BESSEL_QUADRATURE")
        _register_rule(v1_rules, f"{p}.exact_over_wkb_ratio", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
        _register_rule(v1_rules, f"{p}.wkb_overestimate_pct", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")

    _register_rule(v1_rules, "attack5_6_correlated_s0_false_positives.VERDICT_V1", "EXACT_CATEGORICAL_STRING")
    _register_rule(v1_rules, "attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v1_unprofiled_s0", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v1_rules, "attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v2_profiled_s0", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v1_rules, "attack5_6_correlated_s0_false_positives.expected_nominal_95CL_fp_rate", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    for idx in range(7):
        p = f"attack5_6_correlated_s0_false_positives.degradation_table.{idx}"
        _register_rule(v1_rules, f"{p}.lambda_um", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
        _register_rule(v1_rules, f"{p}.alpha95_1nuis_v1", "FISHER_1NUISANCE_FD_SCHUR_WKB")
        _register_rule(v1_rules, f"{p}.alpha95_2nuis_with_s0", "FISHER_2NUISANCE_FD_INV3X3")
        _register_rule(v1_rules, f"{p}.degradation_factor", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")

    # --------------------------------------------------------------------------
    # 2. data/icbt_v2_hardened_results.json (451 explicit concrete leaf paths)
    # --------------------------------------------------------------------------
    v2_rules: dict[str, MethodToleranceClass] = {}
    _register_rule(v2_rules, "eotwash_120w_exact_hankel_fNm", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v2_rules, "puck_mass_mg", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v2_rules, "puck_Izz_kg_m2", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v2_rules, "verified_UHV_T_eq_K", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v2_rules, "conservative_design_T_K", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v2_rules, "q_eddy_AuPd_top_cup", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v2_rules, "asd_mag_johnson_Nm_rtHz", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v2_rules, "asd_seismic_casimir_patch_Nm_rtHz", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v2_rules, "s_min_v2_um", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v2_rules, "rim_excursion_at_25urad_um", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(v2_rules, "clearance_safety_factor", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(v2_rules, "ribbed_window_90nm_CTE_deflection_m", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    _register_rule(v2_rules, "ribbed_window_casimir_leak_torque_Nm", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")

    for sname in ("v2_stage1_4K_unsqueezed", "v2_stage2_45mK_10dB_JPA_squeezed"):
        sp = f"stages.{sname}"
        for exact_k in ("T_K", "Q", "squeeze_dB", "s_min_um", "sigma_s0_corr_nm"):
            _register_rule(v2_rules, f"{sp}.{exact_k}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
        for asd_k in (
            "asd_thermal_Nm_rtHz",
            "asd_quantum_fine_Nm_rtHz",
            "asd_quantum_coarse_Nm_rtHz",
            "asd_total_fine_Nm_rtHz",
            "asd_total_coarse_Nm_rtHz",
            "sigma_stat_fine_per_step_Nm",
        ):
            _register_rule(v2_rules, f"{sp}.{asd_k}", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
        _register_rule(v2_rules, f"{sp}.lambda_at_alpha_eq_1_um", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
        for pt_k in (
            "alpha95_at_1um",
            "alpha95_at_2um",
            "alpha95_at_3um",
            "alpha95_at_5um",
            "alpha95_at_10um",
            "alpha95_at_20um",
            "alpha95_at_38p6um",
        ):
            _register_rule(v2_rules, f"{sp}.{pt_k}", "FISHER_2NUISANCE_FD_INV3X3")
        for idx in range(100):
            _register_rule(v2_rules, f"{sp}.lambdas_um.{idx}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
            _register_rule(v2_rules, f"{sp}.alpha95_2nuisance_hankel.{idx}", "FISHER_2NUISANCE_FD_INV3X3")

    # --------------------------------------------------------------------------
    # 3. data/iso_casimir_yukawa_results.json (1,268 explicit concrete leaf paths)
    # --------------------------------------------------------------------------
    yk_rules: dict[str, MethodToleranceClass] = {}
    _register_rule(yk_rules, "eotwash_2020_calibration_benchmark.predicted_N120_s52_fNm", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(yk_rules, "eotwash_2020_calibration_benchmark.measured_Lee2020_N120_s52_fNm", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    _register_rule(yk_rules, "eotwash_2020_calibration_benchmark.rel_err_N120_pct", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(yk_rules, "eotwash_2020_calibration_benchmark.predicted_N18_s52_fNm", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(yk_rules, "eotwash_2020_calibration_benchmark.measured_Lee2020_N18_s52_fNm", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")

    for exact_k in (
        "s_min_mass_to_mass_um",
        "t_shield_total_um",
        "g1_attr_to_shield_um",
        "g2_shield_to_det_um",
    ):
        _register_rule(yk_rules, f"casimir_patch_and_shield_budget.{exact_k}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
    for calc_k in (
        "unshielded_1nm_printthrough_pressure_Pa",
        "unshielded_false_torque_Nm",
        "shield_deflection_from_90nm_CTE_m",
        "shielded_casimir_leak_pressure_Pa",
        "shielded_casimir_leak_torque_Nm",
        "p_casimir_g2_Pa",
        "p_patch_g2_Pa",
        "asd_seismic_casimir_patch_Nm_rtHz",
        "magnetic_leak_torque_Nm",
        "suppression_factor_vs_unshielded",
    ):
        _register_rule(yk_rules, f"casimir_patch_and_shield_budget.{calc_k}", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")

    _register_rule(yk_rules, "iso_casimir_bilayer_twin_reach.puck_mass_mg", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
    _register_rule(yk_rules, "iso_casimir_bilayer_twin_reach.puck_Izz_kg_m2", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
    for exact_k in ("f_torsion_Hz", "f_rot_Hz", "f_coarse_48w_Hz", "f_fine_200w_Hz"):
        _register_rule(yk_rules, f"iso_casimir_bilayer_twin_reach.{exact_k}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")

    for sname in (
        "stage1_4K_unsqueezed",
        "stage2_20mK_0dB_SQL_limited",
        "stage2_20mK_10dB_squeezed",
    ):
        sp = f"iso_casimir_bilayer_twin_reach.stages.{sname}"
        for exact_k in ("T_K", "Q", "squeeze_dB", "s_min_um"):
            _register_rule(yk_rules, f"{sp}.{exact_k}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
        for asd_k in (
            "asd_thermal_Nm_rtHz",
            "asd_quantum_fine_Nm_rtHz",
            "asd_quantum_coarse_Nm_rtHz",
            "asd_seismic_casimir_Nm_rtHz",
            "asd_total_fine_Nm_rtHz",
            "asd_total_coarse_Nm_rtHz",
            "sigma_stat_fine_per_step_Nm",
        ):
            _register_rule(yk_rules, f"{sp}.{asd_k}", "SCALAR_CLOSED_FORM_TRANSCENDENTAL")
        _register_rule(yk_rules, f"{sp}.N_newt_fine_smin_Nm", "WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE")
        _register_rule(yk_rules, f"{sp}.N_newt_coarse_smin_Nm", "WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE")
        _register_rule(yk_rules, f"{sp}.lambda_at_alpha_eq_1_um", "EXACT_QUANTIZED_DECIMAL_SUMMARY_FLOAT")
        for pt_k in (
            "alpha95_at_1um",
            "alpha95_at_2um",
            "alpha95_at_3um",
            "alpha95_at_5um",
            "alpha95_at_10um",
            "alpha95_at_20um",
            "alpha95_at_38p6um",
        ):
            _register_rule(yk_rules, f"{sp}.{pt_k}", "FISHER_1NUISANCE_FD_SCHUR_WKB")
        for idx in range(120):
            _register_rule(yk_rules, f"{sp}.lambdas_um.{idx}", "EXACT_INPUT_DESIGN_OR_GRID_FLOAT")
            _register_rule(yk_rules, f"{sp}.alpha95.{idx}", "FISHER_1NUISANCE_FD_SCHUR_WKB")
            _register_rule(yk_rules, f"{sp}.alpha95_stat_only.{idx}", "WKB_1D_POSITIVE_TRAPEZOIDAL_QUADRATURE")

    pub_curve_lengths: tuple[tuple[str, int], ...] = (
        ("IUPUI_2016_Chen_Decca", 8),
        ("Stanford_2008_Geraci_TableV", 8),
        ("Stanford_2021_Blakemore_MS", 8),
        ("Stanford_2026_Venugopalan_MS", 8),
        ("EotWash_2020_Lee_Adelberger", 12),
        ("HUST_2020_Tan", 6),
    )
    for curve_name, n_rows in pub_curve_lengths:
        for r_idx in range(n_rows):
            for c_idx in range(2):
                _register_rule(
                    yk_rules,
                    f"published_exclusion_curves.{curve_name}.{r_idx}.{c_idx}",
                    "EXACT_INPUT_DESIGN_OR_GRID_FLOAT",
                )

    return {
        "data/icbt_v1_break_test_report.json": v1_rules,
        "data/icbt_v2_hardened_results.json": v2_rules,
        "data/iso_casimir_yukawa_results.json": yk_rules,
    }


GENERATED_JSON_LEAF_RULES: dict[str, dict[str, MethodToleranceClass]] = (
    build_exhaustive_generated_json_leaf_rules()
)


# claim_id -> (expected_claims_file, expected_source_file, expected_json_path, expected_canonical_unit)
REQUIRED_CLAIM_IDS_AND_UNITS: dict[str, tuple[str, str, str, str]] = {
    "iso_cad_bilayer_mass_g": (
        "data/manuscript_claims.json",
        "data/icbt_cad_and_mjcf_summary.json",
        "bilayer_twin.total_assembly_mass_g",
        "g",
    ),
    "iso_cad_max_contacts": (
        "data/manuscript_claims.json",
        "data/icbt_cad_and_mjcf_summary.json",
        "bilayer_twin.max_internal_contacts_360deg",
        "contacts",
    ),
    "iso_cad_null_mass_g": (
        "data/manuscript_claims.json",
        "data/icbt_cad_and_mjcf_summary.json",
        "null_twin.total_assembly_mass_g",
        "g",
    ),
    "iso_cliff_cmp_margin_x": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_A_cmp_topography_nm.safety_margin_x",
        "ratio",
    ),
    "iso_cliff_cmp_touchdown_nm": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_A_cmp_topography_nm.mechanical_touchdown_cliff_nm",
        "nm",
    ),
    "iso_cliff_etch_15nm_2nuis_bias": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.unprofiled_2nuisance_bias_over_sigma",
        "sigma",
    ),
    "iso_cliff_etch_15nm_4nuis_bias": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.self_calibrated_4nuisance_bias_over_sigma",
        "sigma",
    ),
    "iso_cliff_etch_15nm_rms": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.equivalent_400trench_random_etch_rms_nm",
        "nm",
    ),
    "iso_cliff_patch_grain_5mV_ASD": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_B_patch_potentials_mV.sweep.1.grain_200nm_patch_vibration_ASD_Nm_rtHz",
        "N*m/rtHz",
    ),
    "iso_cliff_patch_macro_mV": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_B_patch_potentials_mV.macro_asymmetry_failure_cliff_mV",
        "mV",
    ),
    "iso_cliff_patch_margin_x": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_B_patch_potentials_mV.voltage_safety_margin_x",
        "ratio",
    ),
    "iso_cliff_uhv_margin_x": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_D_residual_uhv_pressure_mbar.pressure_safety_margin_x",
        "ratio",
    ),
    "iso_cliff_uhv_mbar": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_D_residual_uhv_pressure_mbar.Q_halving_cliff_mbar",
        "mbar",
    ),
    "iso_idg_quadrature_rel_err": (
        "data/manuscript_nonlocal_claims.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
        "quadrature_verification.max_relative_quadrature_error",
        "relative_error",
    ),
    "iso_idg_s1_4k_min_lc_um": (
        "data/manuscript_nonlocal_claims.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
        "nonlocal_idg_95CL_min_detectable_lc_um.icbt_v2_stage1_4p2K_4nuisance",
        "um",
    ),
    "iso_idg_s1_snr_18p42um": (
        "data/manuscript_nonlocal_claims.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
        "benchmark_18p42um_SNR_sigma.icbt_v2_stage1_4p2K_4nuisance",
        "sigma",
    ),
    "iso_idg_s2_45mk_min_lc_um": (
        "data/manuscript_nonlocal_claims.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
        "nonlocal_idg_95CL_min_detectable_lc_um.icbt_v2_stage2_45mK_4nuisance",
        "um",
    ),
    "iso_idg_s2_snr_18p42um": (
        "data/manuscript_nonlocal_claims.json",
        "data/icbt_v2_nonlocal_idg_slab_results.json",
        "benchmark_18p42um_SNR_sigma.icbt_v2_stage2_45mK_4nuisance",
        "sigma",
    ),
    "iso_sec5_7p1um_45mk_a95": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "gravity_weakening_and_shutoff_audit.eotwash_2020_7p1um_wiggle_test.icbt_v2_45mK_95CL_limit",
        "dimensionless",
    ),
    "iso_sec5_7p1um_4k_a95": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "gravity_weakening_and_shutoff_audit.eotwash_2020_7p1um_wiggle_test.icbt_v2_4p2K_95CL_limit",
        "dimensionless",
    ),
    "iso_sec5_7p5um_2nuis_a95": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.alpha95_at_7p5um_2nuisance",
        "dimensionless",
    ),
    "iso_sec5_7p5um_4nuis_a95": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.alpha95_at_7p5um_4nuisance_with_etch_selfcal",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_10um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_10um",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_1um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_1um",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_20um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_20um",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_2um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_2um",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_38p6um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_38p6um",
        "dimensionless",
    ),
    "iso_tab1_s1_a95_5um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.alpha95_at_5um",
        "dimensionless",
    ),
    "iso_tab1_s1_cross_2nuis": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage1_4K_unsqueezed.lambda_at_alpha_eq_1_um",
        "um",
    ),
    "iso_tab1_s1_cross_4nuis": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "self_calibrated_4nuisance_crossovers_um.v2_stage1_4K_unsqueezed",
        "um",
    ),
    "iso_tab1_s2_a95_10um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_10um",
        "dimensionless",
    ),
    "iso_tab1_s2_a95_1um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_1um",
        "dimensionless",
    ),
    "iso_tab1_s2_a95_20um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_20um",
        "dimensionless",
    ),
    "iso_tab1_s2_a95_2um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_2um",
        "dimensionless",
    ),
    "iso_tab1_s2_a95_38p6um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_38p6um",
        "dimensionless",
    ),
    "iso_tab1_s2_a95_5um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_5um",
        "dimensionless",
    ),
    "iso_tab1_s2_cross_2nuis": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "stages.v2_stage2_45mK_10dB_JPA_squeezed.lambda_at_alpha_eq_1_um",
        "um",
    ),
    "iso_tab1_s2_cross_4nuis": (
        "data/manuscript_claims.json",
        "data/icbt_v2_integrity_and_weakening_cliffs.json",
        "self_calibrated_4nuisance_crossovers_um.v2_stage2_45mK_10dB_JPA_squeezed",
        "um",
    ),
    "iso_v1_B_lev_mT": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack2_magnetic_johnson_eddy.required_B_lev_mT",
        "mT",
    ),
    "iso_v1_B_stray_mT": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack2_magnetic_johnson_eddy.v1_rim_coil_B_stray_mT",
        "mT",
    ),
    "iso_v1_Q_eddy_Au": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack2_magnetic_johnson_eddy.v1_Q_eddy_limit_in_cryo_Au",
        "dimensionless",
    ),
    "iso_v1_Teq_1ppm_K": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.v1_T_eq_1ppm_supermirror_K",
        "K",
    ),
    "iso_v1_Teq_Au_K": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.v1_T_eq_Au_mirror_K",
        "K",
    ),
    "iso_v1_abs_Au_W": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.v1_absorbed_power_Au_mirror_W",
        "W",
    ),
    "iso_v1_circ_power_W": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.v1_intracavity_circulating_power_W",
        "W",
    ),
    "iso_v1_fp_rate_unprofiled": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v1_unprofiled_s0",
        "probability",
    ),
    "iso_v1_mag_johnson_ASD": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack2_magnetic_johnson_eddy.v1_magnetic_johnson_ASD_Nm_rtHz",
        "N*m/rtHz",
    ),
    "iso_v1_nb_Tc_K": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.niobium_Tc_K",
        "K",
    ),
    "iso_v1_rad_cooling_blackrim_W": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack1_thermal_quench.max_radiative_cooling_at_20mK_blackrim_W",
        "W",
    ),
    "iso_v1_tilt_excursion_um": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack3_tilt_crash_and_runout.v1_stated_150urad_2body_excursion_um",
        "um",
    ),
    "iso_v1_wkb_overestimate_5um_pct": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack4_exact_hankel_vs_wkb.comparisons.4.wkb_overestimate_pct",
        "percent",
    ),
    "iso_v2_Qeddy_AuPd": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "q_eddy_AuPd_top_cup",
        "dimensionless",
    ),
    "iso_v2_Tdesign_K": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "conservative_design_T_K",
        "K",
    ),
    "iso_v2_Teq_K": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "verified_UHV_T_eq_K",
        "K",
    ),
    "iso_v2_casimir_leak_Nm": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "ribbed_window_casimir_leak_torque_Nm",
        "N*m",
    ),
    "iso_v2_clearance_factor": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "clearance_safety_factor",
        "ratio",
    ),
    "iso_v2_cte_deflection_m": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "ribbed_window_90nm_CTE_deflection_m",
        "m",
    ),
    "iso_v2_eotwash_hankel_fNm": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "eotwash_120w_exact_hankel_fNm",
        "fN*m",
    ),
    "iso_v2_fp_rate_profiled": (
        "data/manuscript_claims.json",
        "data/icbt_v1_break_test_report.json",
        "attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v2_profiled_s0",
        "probability",
    ),
    "iso_v2_mag_johnson_ASD": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "asd_mag_johnson_Nm_rtHz",
        "N*m/rtHz",
    ),
    "iso_v2_puck_Izz": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "puck_Izz_kg_m2",
        "kg*m^2",
    ),
    "iso_v2_puck_mass_mg": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "puck_mass_mg",
        "mg",
    ),
    "iso_v2_rim_excursion_um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "rim_excursion_at_25urad_um",
        "um",
    ),
    "iso_v2_s_min_um": (
        "data/manuscript_claims.json",
        "data/icbt_v2_hardened_results.json",
        "s_min_v2_um",
        "um",
    ),
}

# Source json_path regex -> allowed physical/statistical unit family
SOURCE_PATH_SEMANTIC_UNIT_RULES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ("_W$", ("W",)),
    ("_K$", ("K",)),
    ("_mT$", ("mT",)),
    ("_mV$", ("mV",)),
    ("_mbar$", ("mbar",)),
    ("_Nm_rtHz$", ("N*m/rtHz",)),
    ("_Nm$", ("N*m",)),
    ("_fNm$", ("fN*m",)),
    ("(_um$|crossovers_um\\.|min_detectable_lc_um\\.)", ("um",)),
    ("_nm$", ("nm",)),
    ("_deflection_m$", ("m",)),
    ("_mass_g$", ("g",)),
    ("_mass_mg$", ("mg",)),
    ("_kg_m2$", ("kg*m^2",)),
    ("_pct$", ("percent",)),
    ("false_positive_rate_", ("probability",)),
    ("max_internal_contacts_360deg$", ("contacts",)),
    ("max_relative_quadrature_error$", ("relative_error",)),
    ("(bias_over_sigma$|_SNR_sigma\\.)", ("sigma",)),
    ("(safety_factor$|safety_margin_x$)", ("ratio",)),
    ("(Q_eddy|q_eddy|alpha95_at_|_95CL_limit$)", ("dimensionless",)),
)

EXPECTED_POST_RENDER_OUTPUTS: tuple[dict[str, Any], ...] = (
    {
        "expected_height": 2486,
        "expected_width": 3432,
        "output_id": "icbt_sub50um_engineering_and_exclusion_sheet_png",
        "path": "cad/icbt_sub50um_engineering_and_exclusion_sheet.png",
        "reference_bytes": 1160556,
        "reference_sha256": "e00c1fd4bacbe1e84590e4c6a4b98ce5c0d5fdc215cb6fd45fc465584894e5dd",
    },
    {
        "expected_height": 1284,
        "expected_width": 3312,
        "output_id": "icbt_v2_weakening_and_failure_cliffs_png",
        "path": "cad/icbt_v2_weakening_and_failure_cliffs.png",
        "reference_bytes": 684693,
        "reference_sha256": "679059ab714d4f1a7fbe64dd9ad6672fb0a64a7ca27053157fa91b577b50b820",
    },
)


@dataclass(frozen=True)
class NonFiniteJsonToken:
    """Sentinel capturing non-finite constants (NaN/+-Infinity) or exponent-overflowed floats (e.g. 1e309)
    so tree traversal can report exact dot_path field + code and still emit valid allow_nan=False receipts."""
    token: str
    code: str  # "NONFINITE_JSON_CONSTANT" | "NONFINITE_OR_OVERFLOW_JSON_NUMBER"


class StrictJsonParseError(ValueError):
    def __init__(self, code: str, detail: str) -> None:
        super().__init__(detail)
        self.code = code
        self.detail = detail


class GateRecorder:
    def __init__(self) -> None:
        self.failures: list[tuple[str, str]] = []

    def fail(self, code: str, detail: str) -> None:
        self.failures.append((code, detail))

    def exit_if_failed(self) -> None:
        if self.failures:
            for code, detail in self.failures:
                print(f"PROVENANCE_CLAIM_GATE_FAIL [{code}]: {detail}", file=sys.stderr)
            sys.exit(1)


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%S.%fZ")


def is_number(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool)


def strict_json_type_name(val: Any) -> str:
    t = type(val)
    if t is NonFiniteJsonToken:
        return "nonfinite_token"
    if t is dict:
        return "object"
    if t is list:
        return "array"
    if t is bool:
        return "bool"
    if t is int:
        return "int"
    if t is float:
        return "float"
    if t is str:
        return "str"
    if val is None:
        return "null"
    return f"unsupported:{t.__name__}"


def float_to_raw_u64(val: float) -> int:
    return struct.unpack(">Q", struct.pack(">d", val))[0]


def ulp_distance(a: float, b: float) -> int:
    """Exact IEEE-754 binary64 ULP distance between two finite floats (arbitrary-precision Python int)."""
    ua = float_to_raw_u64(a)
    ub = float_to_raw_u64(b)
    ord_a = -(ua & 0x7FFFFFFFFFFFFFFF) if (ua & 0x8000000000000000) else ua
    ord_b = -(ub & 0x7FFFFFFFFFFFFFFF) if (ub & 0x8000000000000000) else ub
    return abs(ord_a - ord_b)


def decimal_to_json_metric(d: Decimal) -> tuple[float | str, bool]:
    """Converts a non-negative Decimal metric into a finite binary64 float, or an exact scientific string
    when exceeding IEEE-754 binary64 DBL_MAX (~1.7976931348623157e308), guaranteeing allow_nan=False safety."""
    try:
        f = float(d)
    except OverflowError:
        f = float("inf")
    if math.isfinite(f):
        return f, False
    return format(DEC_CTX.plus(d), ".17e"), True


def format_decimal_sci(d: Decimal, precision: int = 6) -> str:
    return format(DEC_CTX.plus(d), f".{precision}e")


def format_metric_display(val: Any) -> str:
    if isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(float(val)):
        return f"{float(val):.6e}"
    return str(val)


def _strict_object_pairs_hook(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    obj: dict[str, Any] = {}
    for key, val in pairs:
        if key in obj:
            raise StrictJsonParseError("DUPLICATE_JSON_KEY", f"Duplicate JSON object key {key!r}")
        obj[key] = val
    return obj


def _strict_parse_constant(token: str) -> NonFiniteJsonToken:
    return NonFiniteJsonToken(token=token, code="NONFINITE_JSON_CONSTANT")


def _strict_parse_float(num_str: str) -> float | NonFiniteJsonToken:
    try:
        val = float(num_str)
    except OverflowError:
        return NonFiniteJsonToken(token=num_str, code="NONFINITE_OR_OVERFLOW_JSON_NUMBER")
    if not math.isfinite(val):
        return NonFiniteJsonToken(token=num_str, code="NONFINITE_OR_OVERFLOW_JSON_NUMBER")
    return val


def collect_nonfinite_tokens(node: Any, prefix: str, out: list[tuple[str, NonFiniteJsonToken]]) -> None:
    t = type(node)
    if t is NonFiniteJsonToken:
        out.append((prefix if prefix else "<root>", node))
    elif t is float and not math.isfinite(node):
        out.append((prefix if prefix else "<root>", NonFiniteJsonToken(token=repr(node), code="NONFINITE_FLOAT_LEAF")))
    elif t is dict:
        for k, v in node.items():
            cp = f"{prefix}.{k}" if prefix else k
            collect_nonfinite_tokens(v, cp, out)
    elif t is list:
        for idx, v in enumerate(node):
            cp = f"{prefix}.{idx}" if prefix else str(idx)
            collect_nonfinite_tokens(v, cp, out)


def parse_strict_json_bytes(
    raw_bytes: bytes,
    label: str,
    rec: GateRecorder,
    defer_nonfinite_tokens: bool = False,
) -> Any | None:
    try:
        raw_text = raw_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        rec.fail("UNREADABLE_FILE", f"Invalid UTF-8 in {label}: {exc}")
        return None
    try:
        obj = json.loads(
            raw_text,
            object_pairs_hook=_strict_object_pairs_hook,
            parse_constant=_strict_parse_constant,
            parse_float=_strict_parse_float,
        )
    except StrictJsonParseError as exc:
        rec.fail(exc.code, f"{label}: {exc.detail}")
        return None
    except json.JSONDecodeError as exc:
        rec.fail("INVALID_JSON", f"Malformed JSON in {label}: {exc}")
        return None

    if not defer_nonfinite_tokens:
        nf_found: list[tuple[str, NonFiniteJsonToken]] = []
        collect_nonfinite_tokens(obj, "", nf_found)
        if nf_found:
            for dot_p, tok in nf_found:
                rec.fail(
                    tok.code,
                    f"{label}:{dot_p}: forbidden non-finite or exponent-overflow JSON token {tok.token!r}",
                )
            return None
    return obj


def canonical_json_sha256(obj: Any) -> str:
    payload = json.dumps(
        obj,
        sort_keys=True,
        separators=(",", ":"),
        ensure_ascii=False,
        allow_nan=False,
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def sanitize_json_tree_for_dump(node: Any) -> Any:
    """Defense-in-depth sanitizer guaranteeing json.dumps(..., allow_nan=False) never raises ValueError."""
    t = type(node)
    if t is NonFiniteJsonToken:
        return f"<NONFINITE_JSON_TOKEN:{node.code}:{node.token}>"
    if t is float:
        if not math.isfinite(node):
            return f"<NONFINITE_FLOAT:{node!r}>"
        return node
    if t is Decimal:
        val, _ = decimal_to_json_metric(abs(node))
        if node < 0 and isinstance(val, str):
            return f"-{val}"
        return -val if (node < 0 and isinstance(val, float)) else val
    if t is dict:
        return {str(k): sanitize_json_tree_for_dump(v) for k, v in node.items()}
    if t is list:
        return [sanitize_json_tree_for_dump(v) for v in node]
    if t is tuple:
        return [sanitize_json_tree_for_dump(v) for v in node]
    return node


def resolve_safe_repo_path(rel_path: str, rec: GateRecorder, root: Path = REPO_ROOT) -> Path | None:
    if not isinstance(rel_path, str) or not rel_path.strip():
        rec.fail("INVALID_PATH", f"Empty or non-string path: {rel_path!r}")
        return None
    p = Path(rel_path)
    if p.is_absolute() or ".." in p.parts:
        rec.fail("UNSAFE_PATH", f"Path must be relative without '..': {rel_path!r}")
        return None
    resolved = (root / p).resolve()
    try:
        resolved.relative_to(root.resolve())
    except ValueError:
        rec.fail("PATH_ESCAPE", f"Path escapes root {root}: {rel_path!r}")
        return None
    return resolved


def to_repo_relpath(p: Path) -> str | None:
    try:
        return p.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return None


def assert_external_path(ext_path: Path, flag_name: str, rec: GateRecorder) -> Path | None:
    resolved = ext_path.resolve()
    repo_resolved = REPO_ROOT.resolve()
    if resolved == repo_resolved or repo_resolved in resolved.parents or resolved in repo_resolved.parents:
        rec.fail(
            "UNSAFE_EXTERNAL_PATH",
            f"{flag_name}={str(ext_path)!r} (resolved={str(resolved)!r}) must be physically separate from repository root {str(repo_resolved)!r}",
        )
        return None
    return resolved


def load_strict_json_file_with_digests(
    path: Path,
    label: str,
    rec: GateRecorder,
    defer_nonfinite_tokens: bool = False,
) -> tuple[Any | None, bytes | None, str | None, str | None]:
    if not path.exists() or not path.is_file():
        rec.fail("MISSING_FILE", f"{label} does not exist: {path}")
        return None, None, None, None
    try:
        raw_bytes = path.read_bytes()
    except OSError as exc:
        rec.fail("UNREADABLE_FILE", f"Cannot read {label} ({path}): {exc}")
        return None, None, None, None
    file_sha = hashlib.sha256(raw_bytes).hexdigest()
    obj = parse_strict_json_bytes(
        raw_bytes,
        f"{label} ({path})",
        rec,
        defer_nonfinite_tokens=defer_nonfinite_tokens,
    )
    if obj is None:
        return None, raw_bytes, file_sha, None
    if defer_nonfinite_tokens:
        return obj, raw_bytes, file_sha, None
    try:
        canon_sha = canonical_json_sha256(obj)
    except (ValueError, TypeError) as exc:
        rec.fail("NONFINITE_JSON_CONSTANT", f"{label} ({path}) contains non-serializable/non-finite value: {exc}")
        return None, raw_bytes, file_sha, None
    return obj, raw_bytes, file_sha, canon_sha


def infer_semantic_allowed_units(json_path: str) -> set[str]:
    allowed: set[str] = set()
    for pattern, unit_tuple in SOURCE_PATH_SEMANTIC_UNIT_RULES:
        if re.search(pattern, json_path):
            allowed.update(unit_tuple)
    return allowed


def resolve_json_path(doc: Any, expr: str, source_file: str) -> tuple[Any, str | None]:
    if not isinstance(expr, str) or not expr.strip():
        return None, f"Empty json_path for {source_file}"

    cur = doc
    for part in expr.split("."):
        if isinstance(cur, list):
            if not part.isdigit():
                return None, f"Expected integer list index at '{part}' in '{expr}' ({source_file})"
            idx = int(part)
            if idx < 0 or idx >= len(cur):
                return None, f"Index {idx} out of range in '{expr}' ({source_file})"
            cur = cur[idx]
        elif isinstance(cur, dict):
            if part not in cur:
                return None, f"Key '{part}' missing in '{expr}' ({source_file})"
            cur = cur[part]
        else:
            return None, f"Cannot traverse '{part}' on scalar in '{expr}' ({source_file})"
    return cur, None


def verify_manifest_structure_and_entries(
    manifest_path: Path,
    rec: GateRecorder,
) -> tuple[dict[str, dict[str, Any]], list[str], str]:
    """Verifies provenance_manifest.json authorization digests and schema, returning entry specs keyed by rel_path."""
    manifest, _, actual_file_sha, actual_canon_sha = load_strict_json_file_with_digests(
        manifest_path, "provenance manifest", rec
    )
    rel_m = to_repo_relpath(manifest_path)
    if rel_m != AUTHORIZED_MANIFEST_RELPATH:
        rec.fail(
            "UNAPPROVED_MANIFEST_PATH",
            f"Manifest path {str(manifest_path)!r} (rel={rel_m!r}) != authorized {AUTHORIZED_MANIFEST_RELPATH!r}",
        )

    if manifest is None:
        return {}, [], ""

    if actual_file_sha != AUTHORIZED_MANIFEST_FILE_SHA256 or actual_canon_sha != AUTHORIZED_MANIFEST_CANONICAL_SHA256:
        rec.fail(
            "AUTHORIZED_MANIFEST_DIGEST_MISMATCH",
            f"provenance_manifest.json digest mismatch (file_sha={actual_file_sha} vs {AUTHORIZED_MANIFEST_FILE_SHA256}; "
            f"canonical_sha={actual_canon_sha} vs {AUTHORIZED_MANIFEST_CANONICAL_SHA256})",
        )

    if not isinstance(manifest, dict):
        rec.fail("INVALID_MANIFEST_SCHEMA", "Root of provenance manifest must be a JSON object")
        return {}, [], ""

    if manifest.get("repository") != EXPECTED_REPOSITORY:
        rec.fail(
            "REPOSITORY_ID_MISMATCH",
            f"Manifest repository={manifest.get('repository')!r} != expected {EXPECTED_REPOSITORY!r}",
        )

    scope_statement = manifest.get("scope_statement")
    if not isinstance(scope_statement, str) or not scope_statement.strip():
        rec.fail("MISSING_SCOPE_STATEMENT", "provenance_manifest.json must declare a non-empty 'scope_statement'")
        scope_statement = ""

    limitations = manifest.get("unbundled_inputs_and_limitations")
    if not isinstance(limitations, list) or not limitations or not all(
        isinstance(item, str) and item.strip() for item in limitations
    ):
        rec.fail(
            "MISSING_LIMITATIONS_SECTION",
            "provenance_manifest.json must declare a non-empty 'unbundled_inputs_and_limitations' string list",
        )
        limitations = []

    artifacts = manifest.get("tracked_artifacts")
    if not isinstance(artifacts, list) or not artifacts:
        rec.fail("EMPTY_MANIFEST_ARTIFACTS", "provenance_manifest.json must contain non-empty 'tracked_artifacts'")
        artifacts = []

    entries_by_path: dict[str, dict[str, Any]] = {}
    seen_ids: dict[str, str] = {}

    for idx, entry in enumerate(artifacts):
        if not isinstance(entry, dict):
            rec.fail("INVALID_ARTIFACT_ENTRY", f"Artifact index {idx} is not an object")
            continue
        missing_keys = REQUIRED_ARTIFACT_KEYS - set(entry.keys())
        if missing_keys:
            rec.fail("MISSING_ARTIFACT_KEYS", f"Artifact index {idx} missing keys: {sorted(missing_keys)}")
            continue

        aid = entry["artifact_id"]
        rel_path = entry["path"]
        exp_bytes = entry["bytes"]
        exp_sha = entry["sha256"]

        if not isinstance(aid, str) or not aid.strip() or aid in seen_ids:
            rec.fail("DUPLICATE_OR_INVALID_ARTIFACT_ID", f"Invalid or duplicate artifact_id: {aid!r}")
            continue
        seen_ids[aid] = rel_path

        if aid not in REQUIRED_ARTIFACT_IDS_AND_PATHS:
            rec.fail("UNAPPROVED_EXTRA_ARTIFACT_ID", f"Artifact ID '{aid}' is not in REQUIRED_ARTIFACT_IDS_AND_PATHS")
        elif REQUIRED_ARTIFACT_IDS_AND_PATHS[aid] != rel_path:
            rec.fail(
                "ARTIFACT_PATH_PIN_MISMATCH",
                f"Artifact '{aid}' path '{rel_path}' != required '{REQUIRED_ARTIFACT_IDS_AND_PATHS[aid]}'",
            )

        if rel_path in entries_by_path:
            rec.fail("DUPLICATE_ARTIFACT_PATH", f"Duplicate path in provenance manifest: {rel_path!r}")
            continue

        if not isinstance(exp_bytes, int) or isinstance(exp_bytes, bool) or exp_bytes < 0:
            rec.fail("INVALID_EXPECTED_BYTES", f"Invalid byte size for {rel_path}: {exp_bytes!r}")
            continue

        if (
            not isinstance(exp_sha, str)
            or len(exp_sha) != 64
            or any(ch not in "0123456789abcdef" for ch in exp_sha)
        ):
            rec.fail("INVALID_EXPECTED_SHA256", f"Invalid lowercase hex SHA-256 for {rel_path}: {exp_sha!r}")
            continue

        entries_by_path[rel_path] = entry

    for req_aid, req_rel_path in REQUIRED_ARTIFACT_IDS_AND_PATHS.items():
        if req_aid not in seen_ids:
            rec.fail(
                "MISSING_REQUIRED_ARTIFACT_ID",
                f"Required artifact '{req_aid}' ({req_rel_path}) missing from provenance_manifest.json",
            )
            req_target = REPO_ROOT / req_rel_path
            if not req_target.exists() or not req_target.is_file():
                rec.fail(
                    "MISSING_REQUIRED_ARTIFACT_FILE",
                    f"Required artifact '{req_aid}' ({req_rel_path}) was also deleted from disk",
                )

    return entries_by_path, limitations, scope_statement


def verify_exact_raw_artifact_pins(
    entries_by_path: dict[str, dict[str, Any]],
    required_relpaths: frozenset[str] | set[str],
    root_dir: Path,
    code_prefix: str,
    rec: GateRecorder,
) -> dict[str, dict[str, Any]]:
    """Verifies exact raw byte sizes and SHA-256 digests on disk under root_dir for required_relpaths."""
    verified: dict[str, dict[str, Any]] = {}
    for rel_path in sorted(required_relpaths):
        entry = entries_by_path.get(rel_path)
        if entry is None:
            rec.fail(f"{code_prefix}MISSING_MANIFEST_ENTRY", f"No manifest entry for required path {rel_path}")
            continue
        target = resolve_safe_repo_path(rel_path, rec, root=root_dir)
        if target is None:
            continue
        if not target.exists() or not target.is_file():
            rec.fail(f"{code_prefix}MISSING_FILE", f"Tracked artifact missing on disk ({root_dir}): {rel_path}")
            continue
        try:
            data = target.read_bytes()
        except OSError as exc:
            rec.fail(f"{code_prefix}UNREADABLE_FILE", f"Tracked artifact unreadable ({target}): {exc}")
            continue

        actual_bytes = len(data)
        exp_bytes = entry["bytes"]
        if actual_bytes != exp_bytes:
            rec.fail(
                f"{code_prefix}BYTE_SIZE_MISMATCH",
                f"{rel_path} ({root_dir}): expected {exp_bytes} bytes, found {actual_bytes} bytes",
            )
            continue

        actual_sha = hashlib.sha256(data).hexdigest()
        exp_sha = entry["sha256"]
        if actual_sha != exp_sha:
            rec.fail(
                f"{code_prefix}SHA256_MISMATCH",
                f"{rel_path} ({root_dir}): expected sha256={exp_sha}, found sha256={actual_sha}",
            )
            continue

        verified[rel_path] = entry
    return verified


def write_baseline_snapshot(
    snap_dir: Path,
    entries_by_path: dict[str, dict[str, Any]],
    run_nonce: str,
    rec: GateRecorder,
) -> Path | None:
    """Writes a verified cryptographic baseline archive of all 16 tracked artifacts + 3 governance JSONs."""
    resolved = assert_external_path(snap_dir, "--snapshot-baseline-dir", rec)
    if resolved is None or rec.failures:
        return None

    resolved.mkdir(parents=True, exist_ok=True)
    snap_records: dict[str, dict[str, Any]] = {}

    all_to_copy: list[tuple[str, int | None, str]] = []
    for rel_path, entry in sorted(entries_by_path.items()):
        all_to_copy.append((rel_path, int(entry["bytes"]), str(entry["sha256"])))
    all_to_copy.append((AUTHORIZED_MANIFEST_RELPATH, None, AUTHORIZED_MANIFEST_FILE_SHA256))
    for crel, (csha, _) in sorted(AUTHORIZED_CLAIMS_FILES_SHA256.items()):
        all_to_copy.append((crel, None, csha))

    for rel_path, exp_b, exp_sha in all_to_copy:
        src = (REPO_ROOT / rel_path).resolve()
        raw = src.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        if actual_sha != exp_sha or (exp_b is not None and len(raw) != exp_b):
            rec.fail(
                "SNAPSHOT_SOURCE_DIGEST_MISMATCH",
                f"Refusing to snapshot {rel_path}: sha256={actual_sha} (expected {exp_sha})",
            )
            return None
        dst = resolved / rel_path
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
        snap_records[rel_path] = {
            "bytes": len(raw),
            "sha256": actual_sha,
        }

    snap_manifest = {
        "schema": BASELINE_SNAPSHOT_SCHEMA,
        "repository": EXPECTED_REPOSITORY,
        "run_nonce": run_nonce,
        "created_utc": utc_now_iso(),
        "pinned_files": snap_records,
    }
    (resolved / BASELINE_SNAPSHOT_MANIFEST_NAME).write_text(
        json.dumps(snap_manifest, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return resolved


def prepare_clean_producer_workspace_and_init_ledger(
    ledger_path: Path,
    run_nonce: str,
    prepare_workspace: bool,
    rec: GateRecorder,
) -> Path | None:
    """Unlinks preexisting checkout outputs at all 7 producer paths and initializes a nonce-bound producer ledger."""
    resolved_ledger = assert_external_path(ledger_path, "--init-producer-ledger", rec)
    if resolved_ledger is None or rec.failures:
        return None

    unlinked_paths: list[str] = []
    if prepare_workspace:
        for ps in EXPECTED_PRODUCER_PIPELINE:
            out_p = resolve_safe_repo_path(ps.output_relpath, rec)
            if out_p is None:
                return None
            if out_p.exists():
                try:
                    out_p.unlink()
                except OSError as exc:
                    rec.fail("WORKSPACE_UNLINK_FAILED", f"Failed to unlink preexisting {ps.output_relpath}: {exc}")
                    return None
            if out_p.exists():
                rec.fail("WORKSPACE_UNLINK_FAILED", f"Preexisting {ps.output_relpath} still present after unlink")
                return None
            unlinked_paths.append(ps.output_relpath)

    ledger_doc = {
        "schema": PRODUCER_LEDGER_SCHEMA,
        "repository": EXPECTED_REPOSITORY,
        "run_nonce": run_nonce,
        "initialized_utc": utc_now_iso(),
        "workspace_prepared_outputs_unlinked": bool(prepare_workspace),
        "unlinked_preexisting_outputs": unlinked_paths,
        "pipeline_completed": False,
        "aborted_at_producer_id": None,
        "producers": [
            {
                "producer_id": ps.producer_id,
                "script_relpath": ps.script_relpath,
                "output_relpath": ps.output_relpath,
                "verification_mode": ps.verification_mode,
                "executed": False,
                "pre_exec_output_absent": None,
                "start_utc": None,
                "end_utc": None,
                "exit_code": None,
                "produced_exists": False,
                "produced_bytes": None,
                "produced_sha256": None,
                "retained_evidence_relpath": None,
                "status": "PENDING",
            }
            for ps in EXPECTED_PRODUCER_PIPELINE
        ],
    }
    resolved_ledger.parent.mkdir(parents=True, exist_ok=True)
    resolved_ledger.write_text(
        json.dumps(ledger_doc, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    return resolved_ledger


def _atomic_write_json(target: Path, payload: dict[str, Any]) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(target.suffix + ".tmp")
    tmp.write_text(json.dumps(sanitize_json_tree_for_dump(payload), indent=2, allow_nan=False) + "\n", encoding="utf-8")
    tmp.replace(target)


def execute_producer_pipeline_with_ledger(
    ledger_path: Path,
    evidence_dir: Path,
    rec: GateRecorder,
) -> None:
    """Executes the 7 tracked producers sequentially, recording provenance and retaining ONLY actual current-run bytes."""
    resolved_ledger = assert_external_path(ledger_path, "--producer-ledger", rec)
    resolved_evidence = assert_external_path(evidence_dir, "--evidence-dir", rec)
    if resolved_ledger is None or resolved_evidence is None:
        rec.exit_if_failed()
        return

    ledger_doc, _, _, _ = load_strict_json_file_with_digests(resolved_ledger, "producer ledger", rec)
    if not isinstance(ledger_doc, dict) or ledger_doc.get("schema") != PRODUCER_LEDGER_SCHEMA:
        rec.fail("INVALID_PRODUCER_LEDGER", f"Invalid or missing producer ledger at {resolved_ledger}")
        rec.exit_if_failed()
        return

    if ledger_doc.get("workspace_prepared_outputs_unlinked") is not True:
        rec.fail(
            "WORKSPACE_NOT_CLEANED_PRE_RUN",
            "Producer ledger indicates --prepare-producer-workspace was not executed before running producers",
        )
        rec.exit_if_failed()
        return

    producers_list = ledger_doc.get("producers")
    if not isinstance(producers_list, list) or len(producers_list) != len(EXPECTED_PRODUCER_PIPELINE):
        rec.fail("INVALID_PRODUCER_LEDGER", "Producer ledger 'producers' list does not match expected 7-stage pipeline")
        rec.exit_if_failed()
        return

    regen_root = resolved_evidence / "regenerated_outputs"
    if regen_root.exists():
        shutil.rmtree(regen_root)
    regen_root.mkdir(parents=True, exist_ok=True)

    for idx, ps in enumerate(EXPECTED_PRODUCER_PIPELINE):
        p_entry = producers_list[idx]
        if (
            not isinstance(p_entry, dict)
            or p_entry.get("producer_id") != ps.producer_id
            or p_entry.get("script_relpath") != ps.script_relpath
            or p_entry.get("output_relpath") != ps.output_relpath
        ):
            rec.fail("INVALID_PRODUCER_LEDGER", f"Producer index {idx} mismatch against {ps.producer_id}")
            rec.exit_if_failed()
            return

        out_path = REPO_ROOT / ps.output_relpath
        pre_absent = not out_path.exists()
        p_entry["pre_exec_output_absent"] = pre_absent
        if not pre_absent:
            p_entry["executed"] = False
            p_entry["status"] = "FAIL_STALE_PREEXISTING_OUTPUT"
            for rem in producers_list[idx + 1 :]:
                if isinstance(rem, dict):
                    rem["executed"] = False
                    rem["status"] = "NOT_EXECUTED_UPSTREAM_ABORT"
            ledger_doc["pipeline_completed"] = False
            ledger_doc["aborted_at_producer_id"] = ps.producer_id
            _atomic_write_json(resolved_ledger, ledger_doc)
            rec.fail(
                "STALE_PREEXISTING_OUTPUT_DETECTED",
                f"Refusing to run {ps.producer_id}: preexisting file found at {ps.output_relpath} prior to execution",
            )
            rec.exit_if_failed()
            return

        cmd = ["uv", "run", ps.script_relpath]

        p_entry["start_utc"] = utc_now_iso()
        proc = subprocess.run(cmd, cwd=str(REPO_ROOT), check=False)
        p_entry["end_utc"] = utc_now_iso()
        p_entry["executed"] = True
        p_entry["exit_code"] = int(proc.returncode)

        if out_path.exists() and out_path.is_file():
            raw = out_path.read_bytes()
            p_entry["produced_exists"] = True
            p_entry["produced_bytes"] = len(raw)
            p_entry["produced_sha256"] = hashlib.sha256(raw).hexdigest()
            retained_rel = f"regenerated_outputs/{ps.output_relpath}"
            retained_dst = resolved_evidence / retained_rel
            retained_dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(out_path, retained_dst)
            p_entry["retained_evidence_relpath"] = retained_rel
        else:
            p_entry["produced_exists"] = False
            p_entry["produced_bytes"] = None
            p_entry["produced_sha256"] = None
            p_entry["retained_evidence_relpath"] = None

        if proc.returncode != 0 or not p_entry["produced_exists"]:
            p_entry["status"] = (
                "FAIL_NONZERO_EXIT_WITH_PARTIAL_OUTPUT"
                if (proc.returncode != 0 and p_entry["produced_exists"])
                else ("FAIL_NONZERO_EXIT_NO_OUTPUT" if proc.returncode != 0 else "FAIL_ZERO_EXIT_MISSING_OUTPUT")
            )
            for rem in producers_list[idx + 1 :]:
                if isinstance(rem, dict):
                    rem["executed"] = False
                    rem["exit_code"] = None
                    rem["produced_exists"] = False
                    rem["produced_bytes"] = None
                    rem["produced_sha256"] = None
                    rem["retained_evidence_relpath"] = None
                    rem["status"] = "NOT_EXECUTED_UPSTREAM_ABORT"
            ledger_doc["pipeline_completed"] = False
            ledger_doc["aborted_at_producer_id"] = ps.producer_id
            _atomic_write_json(resolved_ledger, ledger_doc)
            rec.fail(
                "PRODUCER_EXECUTION_FAILED",
                f"Producer '{ps.producer_id}' ({ps.script_relpath} -> {ps.output_relpath}) failed "
                f"(exit_code={proc.returncode}, produced_exists={p_entry['produced_exists']})",
            )
            rec.exit_if_failed()
            return

        p_entry["status"] = "PRODUCED_OK"
        _atomic_write_json(resolved_ledger, ledger_doc)

    ledger_doc["pipeline_completed"] = True
    ledger_doc["aborted_at_producer_id"] = None
    _atomic_write_json(resolved_ledger, ledger_doc)
    print(f"PRODUCER_PIPELINE_PASS: 7 / 7 tracked producers executed cleanly; outputs retained in {regen_root}")


def verify_baseline_snapshot_dir(
    baseline_dir: Path,
    entries_by_path: dict[str, dict[str, Any]],
    rec: GateRecorder,
) -> tuple[Path | None, str | None]:
    """Verifies that --baseline-dir is external and holds untampered exact baseline copies of all 16+3 pinned files."""
    resolved = assert_external_path(baseline_dir, "--baseline-dir", rec)
    if resolved is None:
        return None, None
    if not resolved.exists() or not resolved.is_dir():
        rec.fail("MISSING_BASELINE_SNAPSHOT_DIR", f"Baseline snapshot directory does not exist: {resolved}")
        return None, None

    snap_manifest_path = resolved / BASELINE_SNAPSHOT_MANIFEST_NAME
    snap_doc, _, _, _ = load_strict_json_file_with_digests(
        snap_manifest_path, "baseline snapshot manifest", rec
    )
    if not isinstance(snap_doc, dict) or snap_doc.get("schema") != BASELINE_SNAPSHOT_SCHEMA:
        rec.fail(
            "BASELINE_SNAPSHOT_INVALID_MANIFEST",
            f"Invalid or missing {BASELINE_SNAPSHOT_MANIFEST_NAME} in {resolved}",
        )
        return None, None

    run_nonce = snap_doc.get("run_nonce")
    if not isinstance(run_nonce, str) or len(run_nonce) < 16:
        rec.fail("BASELINE_SNAPSHOT_INVALID_NONCE", "baseline_snapshot_manifest.json missing valid 'run_nonce'")
        run_nonce = None

    pinned_files = snap_doc.get("pinned_files")
    if not isinstance(pinned_files, dict):
        rec.fail("BASELINE_SNAPSHOT_INVALID_MANIFEST", "baseline_snapshot_manifest.json missing 'pinned_files' object")
        return None, run_nonce

    expected_gov: dict[str, str] = {AUTHORIZED_MANIFEST_RELPATH: AUTHORIZED_MANIFEST_FILE_SHA256}
    for crel, (csha, _) in AUTHORIZED_CLAIMS_FILES_SHA256.items():
        expected_gov[crel] = csha

    expected_all_keys = set(entries_by_path.keys()) | set(expected_gov.keys())
    if set(pinned_files.keys()) != expected_all_keys:
        rec.fail(
            "BASELINE_SNAPSHOT_INVENTORY_MISMATCH",
            f"Snapshot inventory keys mismatch: missing={sorted(expected_all_keys - set(pinned_files.keys()))}, "
            f"extra={sorted(set(pinned_files.keys()) - expected_all_keys)}",
        )

    verify_exact_raw_artifact_pins(
        entries_by_path,
        set(entries_by_path.keys()),
        resolved,
        "BASELINE_SNAPSHOT_",
        rec,
    )

    for rel_path, entry in sorted(entries_by_path.items()):
        rec_meta = pinned_files.get(rel_path)
        if not isinstance(rec_meta, dict) or rec_meta.get("sha256") != entry["sha256"] or rec_meta.get("bytes") != entry["bytes"]:
            rec.fail(
                "BASELINE_SNAPSHOT_TAMPERED_METADATA",
                f"Snapshot manifest metadata tampered for {rel_path}",
            )

    for gov_rel, exp_sha in sorted(expected_gov.items()):
        gov_target = resolve_safe_repo_path(gov_rel, rec, root=resolved)
        if gov_target is None or not gov_target.exists() or not gov_target.is_file():
            rec.fail("BASELINE_SNAPSHOT_MISSING_FILE", f"Snapshot governance file missing: {gov_rel}")
            continue
        raw = gov_target.read_bytes()
        actual_sha = hashlib.sha256(raw).hexdigest()
        if actual_sha != exp_sha:
            rec.fail(
                "BASELINE_SNAPSHOT_SHA256_MISMATCH",
                f"Snapshot governance file {gov_rel} sha256={actual_sha} != expected {exp_sha}",
            )
        rec_meta = pinned_files.get(gov_rel)
        if not isinstance(rec_meta, dict) or rec_meta.get("sha256") != exp_sha or rec_meta.get("bytes") != len(raw):
            rec.fail(
                "BASELINE_SNAPSHOT_TAMPERED_METADATA",
                f"Snapshot manifest metadata tampered for {gov_rel}",
            )

    return resolved, run_nonce


def verify_producer_provenance_and_retain_evidence(
    ledger_path: Path,
    expected_run_nonce: str | None,
    entries_by_path: dict[str, dict[str, Any]],
    evidence_dir: Path | None,
    rec: GateRecorder,
) -> tuple[set[str], dict[str, Any]]:
    """Verifies explicit current-run producer provenance for all 7 produced outputs without inferring execution
    from hash difference, and ensures evidence_dir/regenerated_outputs holds ONLY genuine current-run outputs."""
    fresh_verified_outputs: set[str] = set()
    summary: dict[str, Any] = {
        "ledger_path": str(ledger_path),
        "nonce_matched": False,
        "workspace_prepared_outputs_unlinked": False,
        "verified_fresh_producer_count": 0,
        "expected_producer_count": len(EXPECTED_PRODUCER_PIPELINE),
        "producers": {},
    }

    resolved_ledger = assert_external_path(ledger_path, "--producer-ledger", rec)
    if resolved_ledger is None:
        return fresh_verified_outputs, summary

    resolved_evidence: Path | None = None
    if evidence_dir is not None:
        resolved_evidence = assert_external_path(evidence_dir, "--evidence-dir", rec)

    ledger_doc, _, _, _ = load_strict_json_file_with_digests(resolved_ledger, "producer ledger", rec)
    if not isinstance(ledger_doc, dict) or ledger_doc.get("schema") != PRODUCER_LEDGER_SCHEMA:
        rec.fail("INVALID_PRODUCER_LEDGER", f"Invalid or missing producer ledger: {resolved_ledger}")
        return fresh_verified_outputs, summary

    ledger_nonce = ledger_doc.get("run_nonce")
    nonce_ok = (
        isinstance(ledger_nonce, str)
        and expected_run_nonce is not None
        and secrets.compare_digest(ledger_nonce, expected_run_nonce)
    )
    summary["nonce_matched"] = nonce_ok
    if not nonce_ok:
        rec.fail(
            "PRODUCER_LEDGER_NONCE_MISMATCH",
            "Producer ledger run_nonce does not match pre-run baseline_snapshot_manifest.json run_nonce",
        )

    ws_unlinked = ledger_doc.get("workspace_prepared_outputs_unlinked") is True
    summary["workspace_prepared_outputs_unlinked"] = ws_unlinked
    if not ws_unlinked:
        rec.fail(
            "WORKSPACE_NOT_CLEANED_PRE_RUN",
            "Producer ledger does not certify pre-run workspace output unlinking (stale checkout files forbidden)",
        )

    raw_producers = ledger_doc.get("producers")
    if not isinstance(raw_producers, list) or len(raw_producers) != len(EXPECTED_PRODUCER_PIPELINE):
        rec.fail(
            "PRODUCER_PIPELINE_INVENTORY_MISMATCH",
            f"Expected {len(EXPECTED_PRODUCER_PIPELINE)} producer entries in ledger, found "
            f"{len(raw_producers) if isinstance(raw_producers, list) else 'non-list'}",
        )
        return fresh_verified_outputs, summary

    png_ref_sha_by_path = {s["path"]: s["reference_sha256"] for s in EXPECTED_POST_RENDER_OUTPUTS}

    for idx, ps in enumerate(EXPECTED_PRODUCER_PIPELINE):
        p_entry = raw_producers[idx]
        if not isinstance(p_entry, dict):
            rec.fail("INVALID_PRODUCER_ENTRY", f"Ledger producer entry {idx} is not an object")
            continue

        pid = p_entry.get("producer_id")
        s_rel = p_entry.get("script_relpath")
        o_rel = p_entry.get("output_relpath")
        if (pid, s_rel, o_rel) != (ps.producer_id, ps.script_relpath, ps.output_relpath):
            rec.fail(
                "PRODUCER_PIPELINE_ORDER_MISMATCH",
                f"Producer slot {idx}: found {(pid, s_rel, o_rel)!r}, expected {(ps.producer_id, ps.script_relpath, ps.output_relpath)!r}",
            )
            continue

        executed = p_entry.get("executed") is True
        pre_absent = p_entry.get("pre_exec_output_absent") is True
        exit_code = p_entry.get("exit_code")
        prod_exists_flag = p_entry.get("produced_exists") is True
        ledger_bytes = p_entry.get("produced_bytes")
        ledger_sha = p_entry.get("produced_sha256")

        disk_target = resolve_safe_repo_path(ps.output_relpath, rec)
        disk_exists = bool(disk_target is not None and disk_target.exists() and disk_target.is_file())
        disk_bytes: int | None = None
        disk_sha: str | None = None
        if disk_exists and disk_target is not None:
            try:
                raw_disk = disk_target.read_bytes()
                disk_bytes = len(raw_disk)
                disk_sha = hashlib.sha256(raw_disk).hexdigest()
            except OSError as exc:
                rec.fail("UNREADABLE_FILE", f"Cannot read producer output {ps.output_relpath}: {exc}")

        base_sha = (
            entries_by_path[ps.output_relpath]["sha256"]
            if ps.output_relpath in entries_by_path
            else png_ref_sha_by_path.get(ps.output_relpath)
        )

        # Evaluate strict current-run provenance criteria:
        prov_ok = True
        if not executed:
            prov_ok = False
            rec.fail(
                "PRODUCER_NOT_EXECUTED",
                f"Producer '{ps.producer_id}' ({ps.script_relpath} -> {ps.output_relpath}) was NOT executed in current run "
                f"(status={p_entry.get('status')!r})",
            )
            if disk_exists:
                rec.fail(
                    "UNPRODUCED_STALE_FILE_ON_DISK",
                    f"{ps.output_relpath} exists on disk despite producer '{ps.producer_id}' having executed=False (stale/forged file rejected)",
                )
        else:
            if not pre_absent:
                prov_ok = False
                rec.fail(
                    "STALE_PREEXISTING_OUTPUT_DETECTED",
                    f"Producer '{ps.producer_id}' ({ps.output_relpath}) lacks pre_exec_output_absent=True certification",
                )
            if type(exit_code) is not int or exit_code != 0:
                prov_ok = False
                rec.fail(
                    "PRODUCER_EXECUTION_FAILED",
                    f"Producer '{ps.producer_id}' ({ps.output_relpath}) failed with exit_code={exit_code!r}",
                )
            if not prod_exists_flag or not disk_exists:
                prov_ok = False
                rec.fail(
                    "PRODUCER_OUTPUT_MISSING",
                    f"Producer '{ps.producer_id}' did not materialize output {ps.output_relpath} "
                    f"(ledger_exists={prod_exists_flag}, disk_exists={disk_exists})",
                )
            elif disk_bytes != ledger_bytes or disk_sha != ledger_sha:
                prov_ok = False
                rec.fail(
                    "PRODUCER_LEDGER_DIGEST_MISMATCH",
                    f"{ps.output_relpath} disk bytes/sha256 ({disk_bytes}, {disk_sha}) != producer ledger ({ledger_bytes}, {ledger_sha})",
                )

        if not nonce_ok or not ws_unlinked:
            prov_ok = False

        # Manage retained evidence directory: retain ONLY outputs genuinely written during current run
        # (executed == True and pre_absent == True and disk_exists and disk_sha == ledger_sha), even if exit_code != 0
        # or downstream post-gate tolerance fails; NEVER retain unexecuted or stale checkout files!
        retained_rel: str | None = None
        if resolved_evidence is not None:
            cand_dst = resolved_evidence / "regenerated_outputs" / ps.output_relpath
            genuinely_written_this_run = (
                nonce_ok
                and ws_unlinked
                and executed
                and pre_absent
                and prod_exists_flag
                and disk_exists
                and disk_target is not None
                and disk_sha == ledger_sha
            )
            if genuinely_written_this_run and disk_target is not None:
                cand_dst.parent.mkdir(parents=True, exist_ok=True)
                if not cand_dst.exists() or hashlib.sha256(cand_dst.read_bytes()).hexdigest() != disk_sha:
                    shutil.copyfile(disk_target, cand_dst)
                retained_rel = f"regenerated_outputs/{ps.output_relpath}"
            else:
                if cand_dst.exists():
                    cand_dst.unlink()
                    rec.fail(
                        "UNPRODUCED_EVIDENCE_PURGED",
                        f"Purged unverified file from retained evidence directory: {cand_dst}",
                    )
        else:
            retained_rel = p_entry.get("retained_evidence_relpath") if (executed and pre_absent and prod_exists_flag) else None

        if prov_ok:
            fresh_verified_outputs.add(ps.output_relpath)

        summary["producers"][ps.output_relpath] = {
            "producer_id": ps.producer_id,
            "script_relpath": ps.script_relpath,
            "output_relpath": ps.output_relpath,
            "verification_mode": ps.verification_mode,
            "executed": executed,
            "pre_exec_output_absent": pre_absent,
            "exit_code": exit_code,
            "ledger_status": p_entry.get("status"),
            "produced_exists_on_disk": disk_exists,
            "produced_bytes": disk_bytes if (executed and pre_absent) else None,
            "produced_sha256": disk_sha if (executed and pre_absent) else None,
            "reference_baseline_sha256": base_sha,
            "byte_identical_to_baseline": (disk_sha == base_sha) if (prov_ok and disk_sha is not None) else None,
            "fresh_current_run_provenance_verified": prov_ok,
            "retained_evidence_relpath": retained_rel,
        }

    summary["verified_fresh_producer_count"] = len(fresh_verified_outputs)
    return fresh_verified_outputs, summary


def flatten_typed_leaves(node: Any, prefix: str, out: list[tuple[str, str, Any]], rel_path: str, rec: GateRecorder) -> None:
    kind = strict_json_type_name(node)
    if kind == "object":
        if not node:
            rec.fail("JSON_EMPTY_CONTAINER", f"{rel_path}:{prefix or '<root>'}: unexpected empty JSON object")
            return
        for k, v in node.items():
            child_p = f"{prefix}.{k}" if prefix else k
            flatten_typed_leaves(v, child_p, out, rel_path, rec)
    elif kind == "array":
        if not node:
            rec.fail("JSON_EMPTY_CONTAINER", f"{rel_path}:{prefix or '<root>'}: unexpected empty JSON array")
            return
        for idx, v in enumerate(node):
            child_p = f"{prefix}.{idx}" if prefix else str(idx)
            flatten_typed_leaves(v, child_p, out, rel_path, rec)
    elif kind == "nonfinite_token":
        rec.fail(node.code, f"{rel_path}:{prefix or '<root>'}: forbidden non-finite/overflow JSON token {node.token!r}")
        out.append((prefix, kind, node))
    elif kind in {"str", "bool", "int", "float", "null"}:
        if kind == "float" and not math.isfinite(node):
            rec.fail("NONFINITE_FLOAT_LEAF", f"{rel_path}:{prefix}: non-finite float {node!r}")
        out.append((prefix, kind, node))
    else:
        rec.fail("UNSUPPORTED_JSON_TYPE", f"{rel_path}:{prefix}: unsupported node type {kind}")


def serialize_method_classes_metadata() -> dict[str, dict[str, Any]]:
    return {
        cid: {
            "expected_type": mc.expected_type,
            "abs_tol": mc.abs_tol,
            "rel_tol": mc.rel_tol,
            "is_exact": mc.is_exact,
            "proven_cross_platform_forward_error_bound": mc.proven_cross_platform_bound,
            "threshold_qualification": mc.threshold_qualification,
            "source_evidence_and_rationale": mc.source_evidence_and_rationale,
        }
        for cid, mc in METHOD_TOLERANCE_CLASSES.items()
    }


def verify_pre_leaf_registry_coverage(rec: GateRecorder) -> dict[str, Any]:
    """Verifies during --phase pre that the 1,812-leaf specification table covers 100% of bundled baseline leaves."""
    files_report: dict[str, Any] = {}
    tot_reg = 0
    tot_vis = 0
    tot_uncov = 0
    tot_orphan = 0
    tot_exact = 0
    tot_tol = 0

    for rel_path in TYPED_RECONCILED_GENERATED_JSON_RELPATHS:
        file_rules = GENERATED_JSON_LEAF_RULES.get(rel_path)
        if file_rules is None:
            rec.fail("MISSING_FILE_RULE_TABLE", f"Missing leaf rule table for {rel_path}")
            continue

        exp_count = EXPECTED_GENERATED_JSON_LEAF_COUNTS[rel_path]
        if len(file_rules) != exp_count:
            rec.fail(
                "LEAF_COUNT_REGISTRY_MISMATCH",
                f"{rel_path}: rule table has {len(file_rules)} entries, expected pinned {exp_count}",
            )

        target = REPO_ROOT / rel_path
        doc, raw_b, file_sha, _ = load_strict_json_file_with_digests(target, f"baseline {rel_path}", rec)
        if doc is None or raw_b is None or file_sha is None:
            continue

        leaves: list[tuple[str, str, Any]] = []
        flatten_typed_leaves(doc, "", leaves, rel_path, rec)
        base_paths = {p for p, _, _ in leaves}
        rule_paths = set(file_rules.keys())

        uncovered = sorted(base_paths - rule_paths)
        orphan = sorted(rule_paths - base_paths)
        if uncovered:
            rec.fail(
                "UNCOVERED_BASELINE_LEAF_PATH",
                f"{rel_path}: {len(uncovered)} baseline leaf paths lack explicit rules (first: {uncovered[:5]})",
            )
        if orphan:
            rec.fail(
                "ORPHAN_UNUSED_REGISTRY_RULE",
                f"{rel_path}: {len(orphan)} registered leaf rules match no baseline leaf (first: {orphan[:5]})",
            )

        exact_cnt = 0
        tol_cnt = 0
        rule_breakdown: dict[str, int] = {}
        for p, kind, _ in leaves:
            rule = file_rules.get(p)
            if rule is None:
                continue
            if kind != rule.expected_type:
                rec.fail(
                    "BASELINE_RULE_TYPE_MISMATCH",
                    f"{rel_path}:{p}: baseline leaf type '{kind}' != rule '{rule.rule_id}' expected_type '{rule.expected_type}'",
                )
            if rule.is_exact:
                exact_cnt += 1
            else:
                tol_cnt += 1
            rule_breakdown[rule.rule_id] = rule_breakdown.get(rule.rule_id, 0) + 1

        tot_reg += len(file_rules)
        tot_vis += len(leaves)
        tot_uncov += len(uncovered)
        tot_orphan += len(orphan)
        tot_exact += exact_cnt
        tot_tol += tol_cnt

        files_report[rel_path] = {
            "baseline_bytes": len(raw_b),
            "baseline_sha256": file_sha,
            "total_leaves": len(leaves),
            "registered_leaves": len(file_rules),
            "uncovered_leaves": len(uncovered),
            "orphan_rules": len(orphan),
            "exact_invariant_leaves": exact_cnt,
            "method_toleranced_float_leaves": tol_cnt,
            "rule_breakdown": rule_breakdown,
        }

    return {
        "schema": PROVENANCE_RECEIPT_SCHEMA,
        "phase": "pre",
        "tolerance_qualification_notice": TOLERANCE_QUALIFICATION_NOTICE,
        "method_tolerance_classes": serialize_method_classes_metadata(),
        "totals": {
            "reconciled_file_count": len(TYPED_RECONCILED_GENERATED_JSON_RELPATHS),
            "total_registered_leaves": tot_reg,
            "total_visited_leaves": tot_vis,
            "total_uncovered_leaves": tot_uncov,
            "total_orphan_rules": tot_orphan,
            "exact_invariant_leaf_count": tot_exact,
            "method_toleranced_float_leaf_count": tot_tol,
        },
        "files": files_report,
    }


def _reconcile_nodes_lockstep(
    base_node: Any,
    regen_node: Any,
    prefix: str,
    rel_path: str,
    file_rules: dict[str, MethodToleranceClass],
    visited_paths: set[str],
    leaf_records: list[dict[str, Any]],
    rec: GateRecorder,
) -> None:
    path_label = prefix if prefix else "<root>"
    base_kind = strict_json_type_name(base_node)
    regen_kind = strict_json_type_name(regen_node)

    # First handle any NonFiniteJsonToken (NaN, +-Infinity, or numeric exponent overflow like 1e309 / -1e309)
    # or raw non-finite Python float on either side, reporting exact file + dot_path + rule_id + code!
    if base_kind == "nonfinite_token" or regen_kind == "nonfinite_token":
        if base_kind in {"str", "bool", "int", "float", "null", "nonfinite_token"}:
            visited_paths.add(prefix)
        rule = file_rules.get(prefix)
        rid = rule.rule_id if rule else "UNREGISTERED"
        if regen_kind == "nonfinite_token":
            rec.fail(
                regen_node.code,
                f"{rel_path}:{path_label} [{rid}]: regenerated JSON contains forbidden non-finite/overflow token {regen_node.token!r}",
            )
            fail_code = regen_node.code
        else:
            fail_code = base_node.code
        if base_kind == "nonfinite_token":
            rec.fail(
                base_node.code,
                f"{rel_path}:{path_label} [{rid}]: baseline JSON contains forbidden non-finite/overflow token {base_node.token!r}",
            )
        leaf_records.append(
            {
                "path": prefix,
                "leaf_type": f"{base_kind}->{regen_kind}",
                "rule_id": rid,
                "abs_tol": rule.abs_tol if rule else None,
                "rel_tol": rule.rel_tol if rule else None,
                "baseline_val": base_node.token if base_kind == "nonfinite_token" else base_node,
                "regen_val": regen_node.token if regen_kind == "nonfinite_token" else regen_node,
                "abs_diff": None,
                "rel_diff": None,
                "ulp_diff": None,
                "status": f"FAIL_{fail_code}",
            }
        )
        return

    if regen_kind == "float" and not math.isfinite(regen_node):
        rec.fail("NONFINITE_FLOAT_LEAF", f"{rel_path}:{path_label}: regenerated float is non-finite ({regen_node!r})")
    if base_kind == "float" and not math.isfinite(base_node):
        rec.fail("NONFINITE_FLOAT_LEAF", f"{rel_path}:{path_label}: baseline float is non-finite ({base_node!r})")

    if base_kind != regen_kind:
        rec.fail(
            "JSON_TYPE_MISMATCH",
            f"{rel_path}:{path_label}: strict type mismatch (baseline={base_kind} {base_node!r} vs regenerated={regen_kind} {regen_node!r})",
        )
        # Also inspect regenerated subtree in case a container replaced a scalar and hides non-finite tokens:
        extra_nf: list[tuple[str, NonFiniteJsonToken]] = []
        collect_nonfinite_tokens(regen_node, path_label, extra_nf)
        for nf_p, tok in extra_nf:
            rec.fail(tok.code, f"{rel_path}:{nf_p}: forbidden non-finite/overflow token {tok.token!r}")

        if base_kind in {"str", "bool", "int", "float", "null"}:
            visited_paths.add(prefix)
            rule = file_rules.get(prefix)
            leaf_records.append(
                {
                    "path": prefix,
                    "leaf_type": f"{base_kind}->{regen_kind}",
                    "rule_id": rule.rule_id if rule else "UNREGISTERED",
                    "abs_tol": rule.abs_tol if rule else None,
                    "rel_tol": rule.rel_tol if rule else None,
                    "baseline_val": base_node if (base_kind != "float" or math.isfinite(base_node)) else str(base_node),
                    "regen_val": (
                        regen_node
                        if (regen_kind in {"str", "bool", "int", "null"} or (regen_kind == "float" and math.isfinite(regen_node)))
                        else f"<{regen_kind}>"
                    ),
                    "abs_diff": None,
                    "rel_diff": None,
                    "ulp_diff": None,
                    "status": "FAIL_TYPE_MISMATCH",
                }
            )
        return

    if base_kind == "object":
        if not base_node and not regen_node:
            rec.fail("JSON_EMPTY_CONTAINER", f"{rel_path}:{path_label}: unexpected empty JSON object")
            return
        base_keys = set(base_node.keys())
        regen_keys = set(regen_node.keys())
        missing_keys = sorted(base_keys - regen_keys)
        extra_keys = sorted(regen_keys - base_keys)
        if missing_keys:
            rec.fail("JSON_MISSING_KEYS", f"{rel_path}:{path_label}: missing object keys {missing_keys}")
        if extra_keys:
            rec.fail("JSON_EXTRA_KEYS", f"{rel_path}:{path_label}: unexpected extra object keys {extra_keys}")
            for ek in extra_keys:
                ep = f"{prefix}.{ek}" if prefix else ek
                extra_nf = []
                collect_nonfinite_tokens(regen_node[ek], ep, extra_nf)
                for nf_p, tok in extra_nf:
                    rec.fail(tok.code, f"{rel_path}:{nf_p}: forbidden non-finite/overflow token {tok.token!r}")
        for k, b_child in base_node.items():
            if k in regen_node:
                child_p = f"{prefix}.{k}" if prefix else k
                _reconcile_nodes_lockstep(
                    b_child,
                    regen_node[k],
                    child_p,
                    rel_path,
                    file_rules,
                    visited_paths,
                    leaf_records,
                    rec,
                )
        return

    if base_kind == "array":
        if not base_node and not regen_node:
            rec.fail("JSON_EMPTY_CONTAINER", f"{rel_path}:{path_label}: unexpected empty JSON array")
            return
        if len(base_node) != len(regen_node):
            rec.fail(
                "JSON_ARRAY_LENGTH_MISMATCH",
                f"{rel_path}:{path_label}: expected array length {len(base_node)}, found {len(regen_node)}",
            )
            if len(regen_node) > len(base_node):
                for extra_idx in range(len(base_node), len(regen_node)):
                    ep = f"{prefix}.{extra_idx}" if prefix else str(extra_idx)
                    extra_nf = []
                    collect_nonfinite_tokens(regen_node[extra_idx], ep, extra_nf)
                    for nf_p, tok in extra_nf:
                        rec.fail(tok.code, f"{rel_path}:{nf_p}: forbidden non-finite/overflow token {tok.token!r}")
        common_len = min(len(base_node), len(regen_node))
        for idx in range(common_len):
            child_p = f"{prefix}.{idx}" if prefix else str(idx)
            _reconcile_nodes_lockstep(
                base_node[idx],
                regen_node[idx],
                child_p,
                rel_path,
                file_rules,
                visited_paths,
                leaf_records,
                rec,
            )
        return

    # Scalar leaf node ("str", "bool", "int", "float", "null"):
    visited_paths.add(prefix)
    rule = file_rules.get(prefix)
    if rule is None:
        rec.fail(
            "UNREGISTERED_LEAF_PATH",
            f"{rel_path}:{prefix}: leaf path is not covered by GENERATED_JSON_LEAF_RULES (fail-closed)",
        )
        leaf_records.append(
            {
                "path": prefix,
                "leaf_type": base_kind,
                "rule_id": "UNREGISTERED",
                "abs_tol": None,
                "rel_tol": None,
                "baseline_val": base_node if (base_kind != "float" or math.isfinite(base_node)) else str(base_node),
                "regen_val": regen_node if (regen_kind != "float" or math.isfinite(regen_node)) else str(regen_node),
                "abs_diff": None,
                "rel_diff": None,
                "ulp_diff": None,
                "status": "FAIL_UNREGISTERED_PATH",
            }
        )
        return

    if base_kind != rule.expected_type:
        rec.fail(
            "RULE_EXPECTED_TYPE_MISMATCH",
            f"{rel_path}:{prefix}: leaf type '{base_kind}' != rule '{rule.rule_id}' expected '{rule.expected_type}'",
        )
        leaf_records.append(
            {
                "path": prefix,
                "leaf_type": base_kind,
                "rule_id": rule.rule_id,
                "abs_tol": rule.abs_tol,
                "rel_tol": rule.rel_tol,
                "baseline_val": base_node if (base_kind != "float" or math.isfinite(base_node)) else str(base_node),
                "regen_val": regen_node if (regen_kind != "float" or math.isfinite(regen_node)) else str(regen_node),
                "abs_diff": None,
                "rel_diff": None,
                "ulp_diff": None,
                "status": "FAIL_RULE_TYPE_MISMATCH",
            }
        )
        return

    if base_kind in {"str", "bool", "int", "null"}:
        if regen_node != base_node:
            rec.fail(
                "EXACT_CATEGORICAL_OR_INT_MISMATCH",
                f"{rel_path}:{prefix} [{rule.rule_id}]: baseline={base_node!r} != regenerated={regen_node!r}",
            )
            status = "FAIL_EXACT_MISMATCH"
        else:
            status = "PASS_EXACT"
        leaf_records.append(
            {
                "path": prefix,
                "leaf_type": base_kind,
                "rule_id": rule.rule_id,
                "abs_tol": 0.0,
                "rel_tol": 0.0,
                "baseline_val": base_node,
                "regen_val": regen_node,
                "abs_diff": 0 if status == "PASS_EXACT" else None,
                "rel_diff": 0.0 if status == "PASS_EXACT" else None,
                "ulp_diff": 0 if status == "PASS_EXACT" else None,
                "status": status,
            }
        )
        return

    # Finite float leaf (overflow-safe high-precision Decimal evaluation):
    if not math.isfinite(base_node) or not math.isfinite(regen_node):
        leaf_records.append(
            {
                "path": prefix,
                "leaf_type": "float",
                "rule_id": rule.rule_id,
                "abs_tol": rule.abs_tol,
                "rel_tol": rule.rel_tol,
                "baseline_val": str(base_node),
                "regen_val": str(regen_node),
                "abs_diff": None,
                "rel_diff": None,
                "ulp_diff": None,
                "status": "FAIL_NONFINITE",
            }
        )
        return

    raw_equal = float_to_raw_u64(base_node) == float_to_raw_u64(regen_node)
    u_diff = ulp_distance(base_node, regen_node)
    if not raw_equal and u_diff == 0:
        # Signed zero mismatch (+0.0 vs -0.0)
        u_diff = 1

    if raw_equal:
        d_abs = Decimal(0)
        d_rel: Decimal | None = Decimal(0)
        abs_json: float | str = 0.0
        rel_json: float | str = 0.0
        diff_overflowed = False
    else:
        d_base = Decimal.from_float(base_node)
        d_regen = Decimal.from_float(regen_node)
        d_abs = abs(DEC_CTX.subtract(d_regen, d_base))
        abs_json, abs_ovf = decimal_to_json_metric(d_abs)
        if d_base != 0:
            d_rel = DEC_CTX.divide(d_abs, abs(d_base))
            rel_json, rel_ovf = decimal_to_json_metric(d_rel)
        else:
            d_rel = None
            rel_json = "inf_zero_baseline"
            rel_ovf = True
        diff_overflowed = abs_ovf or rel_ovf

    if rule.is_exact:
        if not raw_equal:
            rel_str = format_decimal_sci(d_rel) if d_rel is not None else "inf_zero_baseline"
            rec.fail(
                "EXACT_FLOAT_LEAF_DRIFT",
                f"{rel_path}:{prefix} [{rule.rule_id}]: exact binary64 equality required; "
                f"baseline={base_node!r}, regenerated={regen_node!r} "
                f"(|diff|={format_decimal_sci(d_abs)}, rel={rel_str}, ulp={u_diff})",
            )
            status = "FAIL_EXACT_FLOAT_DRIFT"
        else:
            status = "PASS_EXACT"
    else:
        d_base_abs = abs(Decimal.from_float(base_node))
        d_allowed = max(
            Decimal.from_float(rule.abs_tol),
            DEC_CTX.multiply(Decimal.from_float(rule.rel_tol), d_base_abs),
        )
        if d_abs > d_allowed:
            rel_str = format_decimal_sci(d_rel) if d_rel is not None else "inf_zero_baseline"
            rec.fail(
                "FLOAT_METHOD_TOLERANCE_EXCEEDED",
                f"{rel_path}:{prefix} [{rule.rule_id}]: baseline={base_node!r}, regenerated={regen_node!r} "
                f"(|diff|={format_decimal_sci(d_abs)} > allowed={format_decimal_sci(d_allowed)}; "
                f"rel={rel_str} vs rel_tol={rule.rel_tol:.3e}; ulp={u_diff})",
            )
            status = "FAIL_OUT_OF_TOLERANCE"
        elif raw_equal:
            status = "PASS_EXACT"
        else:
            status = "PASS_WITHIN_METHOD_TOL"

    rec_item: dict[str, Any] = {
        "path": prefix,
        "leaf_type": "float",
        "rule_id": rule.rule_id,
        "abs_tol": rule.abs_tol,
        "rel_tol": rule.rel_tol,
        "baseline_val": base_node,
        "regen_val": regen_node,
        "abs_diff": abs_json,
        "rel_diff": rel_json,
        "ulp_diff": u_diff,
        "status": status,
    }
    if diff_overflowed:
        rec_item["binary64_diff_range_exceeded"] = True
    leaf_records.append(rec_item)


def reconcile_all_typed_generated_jsons(
    baseline_dir: Path,
    entries_by_path: dict[str, dict[str, Any]],
    fresh_verified_outputs: set[str],
    rec: GateRecorder,
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    """Reconciles all 3 solver-regenerated JSONs against verified pre-run baseline copies in baseline_dir."""
    reconciled_entries: dict[str, dict[str, Any]] = {}
    files_receipt: dict[str, Any] = {}

    tot_reg = 0
    tot_vis = 0
    tot_uncov = 0
    tot_orphan = 0
    tot_exact = 0
    tot_tol = 0
    tot_changed = 0
    tot_gt1_ulp = 0
    global_max_rel_dec = Decimal(0)
    global_max_rel_path: str | None = None
    global_max_ulp = 0
    global_max_ulp_path: str | None = None

    for rel_path in TYPED_RECONCILED_GENERATED_JSON_RELPATHS:
        entry = entries_by_path.get(rel_path)
        file_rules = GENERATED_JSON_LEAF_RULES.get(rel_path)
        if entry is None or file_rules is None:
            rec.fail("MISSING_FILE_RULE_TABLE", f"Missing manifest entry or leaf rule table for {rel_path}")
            continue

        exp_leaf_count = EXPECTED_GENERATED_JSON_LEAF_COUNTS[rel_path]
        tot_reg += len(file_rules)
        if len(file_rules) != exp_leaf_count:
            rec.fail(
                "LEAF_COUNT_REGISTRY_MISMATCH",
                f"{rel_path}: rule table has {len(file_rules)} entries, expected pinned {exp_leaf_count}",
            )

        base_path = baseline_dir / rel_path
        regen_path = REPO_ROOT / rel_path

        # Do NOT evaluate stale or unproduced files if current-run producer provenance failed:
        if rel_path not in fresh_verified_outputs:
            files_receipt[rel_path] = {
                "provenance_status": "FAIL_NOT_FRESHLY_PRODUCED_IN_CURRENT_RUN",
                "baseline_bytes": entry["bytes"],
                "baseline_sha256": entry["sha256"],
                "regenerated_bytes": None,
                "regenerated_sha256": None,
                "raw_byte_exact_match": False,
                "total_leaves": exp_leaf_count,
                "visited_leaves": 0,
                "registered_leaves": len(file_rules),
                "uncovered_leaves": 0,
                "orphan_rules": 0,
                "exact_invariant_leaves": 0,
                "method_toleranced_float_leaves": 0,
                "changed_leaves": 0,
                "changed_gt_1ulp_leaves": 0,
                "failed_leaves": exp_leaf_count,
                "max_abs_diff": 0.0,
                "max_rel_diff": 0.0,
                "max_ulp_diff": 0,
                "rule_breakdown": {},
                "leaves": [],
            }
            continue

        failures_before_file = len(rec.failures)
        base_doc, base_raw, base_sha, _ = load_strict_json_file_with_digests(
            base_path, f"baseline snapshot {rel_path}", rec, defer_nonfinite_tokens=True
        )
        regen_doc, regen_raw, regen_sha, _ = load_strict_json_file_with_digests(
            regen_path, f"regenerated {rel_path}", rec, defer_nonfinite_tokens=True
        )
        if base_doc is None or regen_doc is None or base_raw is None or regen_raw is None:
            files_receipt[rel_path] = {
                "provenance_status": "FAIL_STRICT_JSON_PARSE",
                "baseline_bytes": len(base_raw) if base_raw is not None else None,
                "baseline_sha256": base_sha,
                "regenerated_bytes": len(regen_raw) if regen_raw is not None else None,
                "regenerated_sha256": regen_sha,
                "raw_byte_exact_match": False,
                "total_leaves": exp_leaf_count,
                "visited_leaves": 0,
                "registered_leaves": len(file_rules),
                "uncovered_leaves": 0,
                "orphan_rules": 0,
                "exact_invariant_leaves": 0,
                "method_toleranced_float_leaves": 0,
                "changed_leaves": 0,
                "changed_gt_1ulp_leaves": 0,
                "failed_leaves": exp_leaf_count,
                "max_abs_diff": 0.0,
                "max_rel_diff": 0.0,
                "max_ulp_diff": 0,
                "rule_breakdown": {},
                "leaves": [],
            }
            continue

        base_leaves: list[tuple[str, str, Any]] = []
        flatten_typed_leaves(base_doc, "", base_leaves, f"baseline:{rel_path}", rec)
        base_leaf_paths = {p for p, _, _ in base_leaves}
        rule_paths = set(file_rules.keys())

        uncovered = sorted(base_leaf_paths - rule_paths)
        orphan = sorted(rule_paths - base_leaf_paths)
        if uncovered:
            rec.fail(
                "UNCOVERED_BASELINE_LEAF_PATH",
                f"{rel_path}: {len(uncovered)} baseline leaf paths lack explicit rules (first: {uncovered[:5]})",
            )
        if orphan:
            rec.fail(
                "ORPHAN_UNUSED_REGISTRY_RULE",
                f"{rel_path}: {len(orphan)} registered leaf rules match no baseline leaf (first: {orphan[:5]})",
            )
        if len(base_leaves) != exp_leaf_count:
            rec.fail(
                "BASELINE_LEAF_COUNT_MISMATCH",
                f"{rel_path}: baseline has {len(base_leaves)} leaves, expected {exp_leaf_count}",
            )

        visited_paths: set[str] = set()
        leaf_records: list[dict[str, Any]] = []
        _reconcile_nodes_lockstep(
            base_doc,
            regen_doc,
            "",
            rel_path,
            file_rules,
            visited_paths,
            leaf_records,
            rec,
        )

        unvisited = sorted(base_leaf_paths - visited_paths)
        if unvisited and len(rec.failures) == failures_before_file:
            rec.fail(
                "UNVISITED_BASELINE_LEAVES",
                f"{rel_path}: {len(unvisited)} baseline leaves were not visited during reconciliation",
            )

        exact_cnt = 0
        tol_cnt = 0
        changed_cnt = 0
        gt1_ulp_cnt = 0
        failed_cnt = 0
        file_max_abs_dec = Decimal(0)
        file_max_rel_dec = Decimal(0)
        file_max_ulp = 0
        rule_breakdown: dict[str, int] = {}

        for lr in leaf_records:
            rid = lr["rule_id"]
            rule_breakdown[rid] = rule_breakdown.get(rid, 0) + 1
            rule_obj = METHOD_TOLERANCE_CLASSES.get(rid)
            if rule_obj is not None:
                if rule_obj.is_exact:
                    exact_cnt += 1
                else:
                    tol_cnt += 1
            if not str(lr["status"]).startswith("PASS"):
                failed_cnt += 1
            u = lr["ulp_diff"]
            if isinstance(u, int) and u > 0:
                changed_cnt += 1
                if u > 1:
                    gt1_ulp_cnt += 1
                if u > file_max_ulp:
                    file_max_ulp = u
                if u > global_max_ulp:
                    global_max_ulp = u
                    global_max_ulp_path = f"{rel_path}:{lr['path']}"

            ad = lr["abs_diff"]
            if isinstance(ad, float) and math.isfinite(ad):
                d_ad = Decimal.from_float(ad)
                if d_ad > file_max_abs_dec:
                    file_max_abs_dec = d_ad
            elif isinstance(ad, str) and ad not in {"inf_zero_baseline"}:
                try:
                    d_ad = Decimal(ad)
                    if d_ad > file_max_abs_dec:
                        file_max_abs_dec = d_ad
                except Exception:
                    pass

            rd = lr["rel_diff"]
            if isinstance(rd, float) and math.isfinite(rd):
                d_rd = Decimal.from_float(rd)
                if d_rd > file_max_rel_dec:
                    file_max_rel_dec = d_rd
                if d_rd > global_max_rel_dec:
                    global_max_rel_dec = d_rd
                    global_max_rel_path = f"{rel_path}:{lr['path']}"
            elif isinstance(rd, str) and rd not in {"inf_zero_baseline"}:
                try:
                    d_rd = Decimal(rd)
                    if d_rd > file_max_rel_dec:
                        file_max_rel_dec = d_rd
                    if d_rd > global_max_rel_dec:
                        global_max_rel_dec = d_rd
                        global_max_rel_path = f"{rel_path}:{lr['path']}"
                except Exception:
                    pass

        tot_vis += len(visited_paths)
        tot_uncov += len(uncovered)
        tot_orphan += len(orphan)
        tot_exact += exact_cnt
        tot_tol += tol_cnt
        tot_changed += changed_cnt
        tot_gt1_ulp += gt1_ulp_cnt

        file_max_abs_json, _ = decimal_to_json_metric(file_max_abs_dec)
        file_max_rel_json, _ = decimal_to_json_metric(file_max_rel_dec)

        files_receipt[rel_path] = {
            "provenance_status": "FRESH_CURRENT_RUN_VERIFIED",
            "baseline_bytes": len(base_raw),
            "baseline_sha256": base_sha,
            "regenerated_bytes": len(regen_raw),
            "regenerated_sha256": regen_sha,
            "raw_byte_exact_match": (base_sha == regen_sha and len(base_raw) == len(regen_raw)),
            "total_leaves": len(base_leaves),
            "visited_leaves": len(visited_paths),
            "registered_leaves": len(file_rules),
            "uncovered_leaves": len(uncovered),
            "orphan_rules": len(orphan),
            "exact_invariant_leaves": exact_cnt,
            "method_toleranced_float_leaves": tol_cnt,
            "changed_leaves": changed_cnt,
            "changed_gt_1ulp_leaves": gt1_ulp_cnt,
            "failed_leaves": failed_cnt,
            "max_abs_diff": file_max_abs_json,
            "max_rel_diff": file_max_rel_json,
            "max_ulp_diff": file_max_ulp,
            "rule_breakdown": rule_breakdown,
            "leaves": leaf_records,
        }

        if len(rec.failures) == failures_before_file:
            reconciled_entries[rel_path] = entry

    global_max_rel_json, _ = decimal_to_json_metric(global_max_rel_dec)
    receipt = {
        "schema": PROVENANCE_RECEIPT_SCHEMA,
        "phase": "post",
        "tolerance_qualification_notice": TOLERANCE_QUALIFICATION_NOTICE,
        "method_tolerance_classes": serialize_method_classes_metadata(),
        "totals": {
            "reconciled_file_count": len(files_receipt),
            "total_registered_leaves": tot_reg,
            "total_visited_leaves": tot_vis,
            "total_uncovered_leaves": tot_uncov,
            "total_orphan_rules": tot_orphan,
            "exact_invariant_leaf_count": tot_exact,
            "method_toleranced_float_leaf_count": tot_tol,
            "changed_leaf_count": tot_changed,
            "changed_gt_1ulp_leaf_count": tot_gt1_ulp,
            "max_rel_diff": global_max_rel_json,
            "max_rel_diff_path": global_max_rel_path,
            "max_ulp_diff": global_max_ulp,
            "max_ulp_diff_path": global_max_ulp_path,
        },
        "files": files_receipt,
    }
    return reconciled_entries, receipt


def verify_claims_files(
    claims_paths: list[Path],
    entries_by_path: dict[str, dict[str, Any]],
    verified_by_path: dict[str, dict[str, Any]],
    allowed_claim_sources_on_disk: set[str],
    rec: GateRecorder,
) -> int:
    if not claims_paths:
        rec.fail("NO_CLAIMS_FILES", "At least one --claims JSON file must be supplied")
        return 0

    supplied_by_rel: dict[str, Path] = {}
    for cp in claims_paths:
        rel_c = to_repo_relpath(cp)
        if rel_c is None or rel_c not in AUTHORIZED_CLAIMS_FILES_SHA256:
            rec.fail(
                "UNAPPROVED_CLAIMS_FILE",
                f"Claims file {str(cp)!r} (rel={rel_c!r}) not in authorized set {sorted(AUTHORIZED_CLAIMS_FILES_SHA256)}",
            )
        else:
            supplied_by_rel[rel_c] = cp

    for req_crel in AUTHORIZED_CLAIMS_FILES_SHA256:
        if req_crel not in supplied_by_rel:
            rec.fail("MISSING_AUTHORIZED_CLAIMS_FILE", f"Required claims file '{req_crel}' was not supplied")

    json_cache: dict[str, Any] = {}
    seen_claim_ids: set[str] = set()
    total_claims = 0

    for cp in claims_paths:
        rel_c = to_repo_relpath(cp)
        doc, _, actual_f_sha, actual_c_sha = load_strict_json_file_with_digests(
            cp, f"claims file {cp.name}", rec
        )
        if doc is None:
            continue
        if rel_c in AUTHORIZED_CLAIMS_FILES_SHA256:
            exp_f_sha, exp_c_sha = AUTHORIZED_CLAIMS_FILES_SHA256[rel_c]
            if actual_f_sha != exp_f_sha or actual_c_sha != exp_c_sha:
                rec.fail(
                    "AUTHORIZED_CLAIMS_DIGEST_MISMATCH",
                    f"{rel_c} digest mismatch (file_sha={actual_f_sha} vs {exp_f_sha}; "
                    f"canonical_sha={actual_c_sha} vs {exp_c_sha})",
                )

        if not isinstance(doc, dict):
            rec.fail("INVALID_CLAIMS_SCHEMA", f"Claims root must be an object in {cp}")
            continue
        scope_note = doc.get("scope_note")
        if not isinstance(scope_note, str) or not scope_note.strip():
            rec.fail("MISSING_CLAIMS_SCOPE_NOTE", f"Claims file {cp.name} must declare a non-empty 'scope_note'")
        claims = doc.get("claims")
        if not isinstance(claims, list) or not claims:
            rec.fail("EMPTY_CLAIMS_LIST", f"Claims file {cp} must declare a non-empty 'claims' list")
            continue

        for idx, claim in enumerate(claims):
            if not isinstance(claim, dict):
                rec.fail("INVALID_CLAIM_ENTRY", f"Claim index {idx} in {cp.name} is not an object")
                continue
            missing = REQUIRED_CLAIM_KEYS - set(claim.keys())
            if missing:
                rec.fail(
                    "MISSING_CLAIM_KEYS",
                    f"Claim index {idx} in {cp.name} missing required keys: {sorted(missing)}",
                )
                continue

            cid = claim["claim_id"]
            if not isinstance(cid, str) or not cid.strip() or cid in seen_claim_ids:
                rec.fail("DUPLICATE_OR_INVALID_CLAIM_ID", f"Invalid or duplicate claim_id: {cid!r}")
                continue
            seen_claim_ids.add(cid)

            bad_field = False
            for str_field in ("manuscript_location", "source_file", "json_path", "units", "evidence_tier"):
                if not isinstance(claim[str_field], str) or not claim[str_field].strip():
                    rec.fail("INVALID_CLAIM_FIELD", f"Claim '{cid}' has empty/non-string '{str_field}'")
                    bad_field = True
            if bad_field:
                continue

            if cid not in REQUIRED_CLAIM_IDS_AND_UNITS:
                rec.fail("UNAPPROVED_EXTRA_CLAIM_ID", f"Claim '{cid}' is not in REQUIRED_CLAIM_IDS_AND_UNITS")
            else:
                exp_crel, exp_src, exp_jpath, exp_unit = REQUIRED_CLAIM_IDS_AND_UNITS[cid]
                if rel_c is not None and rel_c != exp_crel:
                    rec.fail("CLAIM_FILE_MISMATCH", f"Claim '{cid}' found in '{rel_c}', expected '{exp_crel}'")
                if claim["source_file"] != exp_src or claim["json_path"] != exp_jpath:
                    rec.fail(
                        "CLAIM_SOURCE_BINDING_MISMATCH",
                        f"Claim '{cid}' bound to {claim['source_file']}:{claim['json_path']}, "
                        f"expected {exp_src}:{exp_jpath}",
                    )
                if claim["units"] != exp_unit:
                    rec.fail(
                        "SEMANTIC_UNIT_MISMATCH",
                        f"Claim '{cid}' has units={claim['units']!r}, expected canonical unit {exp_unit!r}",
                    )

            allowed_sem_units = infer_semantic_allowed_units(claim["json_path"])
            if not allowed_sem_units:
                rec.fail(
                    "UNMAPPED_SEMANTIC_UNIT_PATH",
                    f"Claim '{cid}' json_path={claim['json_path']!r} matched no semantic unit rule",
                )
            elif claim["units"] not in allowed_sem_units:
                rec.fail(
                    "SEMANTIC_UNIT_MISMATCH",
                    f"Claim '{cid}' units={claim['units']!r} violates semantic unit family "
                    f"{sorted(allowed_sem_units)} for json_path={claim['json_path']!r}",
                )

            tier = claim["evidence_tier"]
            if tier not in ALLOWED_EVIDENCE_TIERS:
                rec.fail(
                    "INVALID_EVIDENCE_TIER",
                    f"Claim '{cid}' has unsupported evidence_tier={tier!r}; allowed={sorted(ALLOWED_EVIDENCE_TIERS)}",
                )

            src_rel = claim["source_file"]
            if src_rel not in entries_by_path:
                rec.fail(
                    "UNPINNED_CLAIM_SOURCE",
                    f"Claim '{cid}' references '{src_rel}', which is not declared in provenance_manifest.json",
                )
                continue
            if src_rel not in verified_by_path:
                rec.fail(
                    "UNPINNED_CLAIM_SOURCE",
                    f"Claim '{cid}' references '{src_rel}', which did not pass provenance verification",
                )

            # Never read stale/unproduced claim source files from disk:
            if src_rel not in allowed_claim_sources_on_disk:
                continue

            abs_tol = claim["abs_tol"]
            if not is_number(abs_tol) or not math.isfinite(float(abs_tol)) or float(abs_tol) < 0.0:
                rec.fail("INVALID_ABS_TOL", f"Claim '{cid}' has invalid abs_tol={abs_tol!r}")
                continue

            if src_rel not in json_cache:
                src_path = resolve_safe_repo_path(src_rel, rec)
                if src_path is None or not src_path.exists() or not src_path.is_file():
                    json_cache[src_rel] = None
                else:
                    loaded_src, _, _, _ = load_strict_json_file_with_digests(
                        src_path, f"claim source {src_rel}", rec
                    )
                    json_cache[src_rel] = loaded_src
            if json_cache.get(src_rel) is None:
                continue

            actual, path_err = resolve_json_path(json_cache[src_rel], claim["json_path"], src_rel)
            if path_err is not None:
                rec.fail("JSON_PATH_NOT_FOUND", f"Claim '{cid}': {path_err}")
                continue

            expected = claim["expected_value"]
            if is_number(expected):
                if not math.isfinite(float(expected)):
                    rec.fail("NONFINITE_EXPECTED_VALUE", f"Claim '{cid}' expected_value is non-finite")
                    continue
                if not is_number(actual) or not math.isfinite(float(actual)):
                    rec.fail(
                        "CLAIM_TYPE_MISMATCH",
                        f"Claim '{cid}' expected numeric value {expected!r}, found {actual!r}",
                    )
                    continue
                if type(expected) is int and type(actual) is not int:
                    rec.fail(
                        "CLAIM_TYPE_MISMATCH",
                        f"Claim '{cid}' expected exact integer {expected!r}, found {type(actual).__name__} {actual!r}",
                    )
                    continue
                d_diff = abs(
                    DEC_CTX.subtract(
                        Decimal.from_float(float(actual)),
                        Decimal.from_float(float(expected)),
                    )
                )
                d_tol = Decimal.from_float(float(abs_tol))
                if d_diff > d_tol:
                    rec.fail(
                        "CLAIM_VALUE_MISMATCH",
                        f"Claim '{cid}' ({claim['manuscript_location']}): "
                        f"source={src_rel}:{claim['json_path']} actual={actual!r} vs expected={expected!r} "
                        f"(|diff|={format_decimal_sci(d_diff)} > abs_tol={float(abs_tol):.6e} [{claim['units']}])",
                    )
            else:
                if float(abs_tol) != 0.0:
                    rec.fail("NONZERO_TOL_FOR_EXACT_CLAIM", f"Non-numeric claim '{cid}' must set abs_tol=0.0")
                if type(actual) is not type(expected) or actual != expected:
                    rec.fail(
                        "CLAIM_VALUE_MISMATCH",
                        f"Claim '{cid}' ({claim['manuscript_location']}): actual={actual!r} != expected={expected!r}",
                    )

            total_claims += 1

    for req_cid, (req_crel, req_src, req_jpath, _) in REQUIRED_CLAIM_IDS_AND_UNITS.items():
        if req_cid not in seen_claim_ids:
            rec.fail(
                "MISSING_REQUIRED_CLAIM_ID",
                f"Required claim '{req_cid}' ({req_crel} -> {req_src}:{req_jpath}) missing from claims input",
            )

    return total_claims


def verify_post_render_outputs(
    strict_post_sha256: bool,
    fresh_verified_outputs: set[str],
    rec: GateRecorder,
) -> list[str]:
    post_summaries: list[str] = []
    for spec in EXPECTED_POST_RENDER_OUTPUTS:
        rel_p = spec["path"]
        if rel_p not in fresh_verified_outputs:
            rec.fail(
                "POST_OUTPUT_NOT_FRESHLY_PRODUCED",
                f"{rel_p} lacks verified current-run producer provenance (refusing to validate stale/missing PNG)",
            )
            continue
        target = resolve_safe_repo_path(rel_p, rec)
        if target is None:
            continue
        if not target.exists() or not target.is_file():
            rec.fail("POST_OUTPUT_MISSING", f"Expected regenerated output missing on disk: {rel_p}")
            continue
        try:
            raw = target.read_bytes()
        except OSError as exc:
            rec.fail("POST_OUTPUT_UNREADABLE", f"Cannot read regenerated output {rel_p}: {exc}")
            continue

        if len(raw) < 36 or raw[:8] != b"\x89PNG\r\n\x1a\n":
            rec.fail("POST_OUTPUT_INVALID_PNG", f"{rel_p} lacks valid 8-byte PNG signature")
            continue
        ihdr_len, ihdr_type = struct.unpack(">I4s", raw[8:16])
        if ihdr_type != b"IHDR" or ihdr_len != 13:
            rec.fail("POST_OUTPUT_INVALID_PNG", f"{rel_p} lacks valid 13-byte IHDR chunk")
            continue
        width, height = struct.unpack(">II", raw[16:24])
        if raw[-12:] != b"\x00\x00\x00\x00IEND\xaeB`\x82":
            rec.fail("POST_OUTPUT_INVALID_PNG", f"{rel_p} lacks valid PNG IEND trailer (truncated render)")
            continue

        exp_w = spec["expected_width"]
        exp_h = spec["expected_height"]
        if (width, height) != (exp_w, exp_h):
            rec.fail(
                "POST_OUTPUT_DIMENSION_MISMATCH",
                f"{rel_p} pixel dimensions {width}x{height} != expected {exp_w}x{exp_h}",
            )
            continue

        actual_sha = hashlib.sha256(raw).hexdigest()
        ref_sha = spec["reference_sha256"]
        exact_match = actual_sha == ref_sha
        if strict_post_sha256 and not exact_match:
            rec.fail(
                "POST_OUTPUT_SHA256_MISMATCH",
                f"{rel_p} sha256={actual_sha} != reference_sha256={ref_sha}",
            )
        note = (
            "EXACT_REFERENCE_SHA256_MATCH"
            if exact_match
            else f"POST_RENDER_NONDETERMINISM_NOTICE (reference_sha256={ref_sha})"
        )
        post_summaries.append(
            f"{rel_p}: valid fresh PNG {width}x{height}, bytes={len(raw)}, sha256={actual_sha} [{note}]"
        )
    return post_summaries


def write_receipt_json(report_path: Path, receipt: dict[str, Any], rec: GateRecorder) -> None:
    receipt_out = dict(receipt)
    receipt_out["overall_status"] = "PASS" if not rec.failures else "FAIL"
    receipt_out["failure_count"] = len(rec.failures)
    receipt_out["failures"] = [{"code": c, "detail": d} for c, d in rec.failures]
    sanitized = sanitize_json_tree_for_dump(receipt_out)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(
        json.dumps(sanitized, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fail-closed pinned-inventory SHA-256 provenance, producer-ledger, overflow-safe typed JSON comparator, and claim verifier."
    )
    parser.add_argument(
        "--manifest",
        default=AUTHORIZED_MANIFEST_RELPATH,
        help=f"Relative or absolute path to {AUTHORIZED_MANIFEST_RELPATH}",
    )
    parser.add_argument(
        "--claims",
        action="append",
        help="Relative or absolute path to an authorized manuscript claims JSON file (repeatable)",
    )
    parser.add_argument(
        "--phase",
        choices=("pre", "run-producers", "post"),
        default="pre",
        help="Verification phase: 'pre' (16/16 baseline pins + snapshot + workspace unlink), 'run-producers' (7-stage provenance ledger runner), or 'post' (provenance + 13/16 exact pins + 3/3 typed JSON reconciliation + 64 claims + 2 PNGs)",
    )
    parser.add_argument(
        "--snapshot-baseline-dir",
        default=None,
        help="(--phase pre only) External directory into which verified pre-run baseline artifacts are archived before solver execution",
    )
    parser.add_argument(
        "--prepare-producer-workspace",
        action="store_true",
        help="(--phase pre only) Unlink preexisting checkout files at all 7 producer output paths after archiving baseline snapshot",
    )
    parser.add_argument(
        "--init-producer-ledger",
        default=None,
        help="(--phase pre only) External JSON path where initial nonce-bound producer provenance ledger is written",
    )
    parser.add_argument(
        "--baseline-dir",
        default=None,
        help="(--phase post required) External pre-run baseline snapshot directory written during --phase pre",
    )
    parser.add_argument(
        "--producer-ledger",
        default=None,
        help="(--phase run-producers and --phase post required) External producer provenance ledger JSON path",
    )
    parser.add_argument(
        "--evidence-dir",
        default=None,
        help="(--phase run-producers required; --phase post optional) External CI failure-evidence retention directory",
    )
    parser.add_argument(
        "--report-json",
        default=None,
        help="Optional path to emit the machine-readable All-Path Coverage, Producer Provenance & Per-Field Deviation Receipt JSON",
    )
    parser.add_argument(
        "--strict-post-sha256",
        action="store_true",
        help="Require exact byte-level SHA-256 match on regenerated PNGs in --phase post (local same-font pin)",
    )
    args = parser.parse_args()

    rec = GateRecorder()

    if args.phase == "run-producers":
        if args.producer_ledger is None or args.evidence_dir is None:
            rec.fail("INVALID_CLI_PHASE_ARGS", "--phase run-producers requires both --producer-ledger and --evidence-dir")
            rec.exit_if_failed()
        execute_producer_pipeline_with_ledger(
            Path(args.producer_ledger),
            Path(args.evidence_dir),
            rec,
        )
        return

    manifest_path = Path(args.manifest)
    if not manifest_path.is_absolute():
        manifest_path = (REPO_ROOT / manifest_path).resolve()

    raw_claims = args.claims if args.claims else list(AUTHORIZED_CLAIMS_FILES_SHA256.keys())
    claims_paths: list[Path] = []
    for raw_cp in raw_claims:
        cp = Path(raw_cp)
        if not cp.is_absolute():
            cp = (REPO_ROOT / cp).resolve()
        claims_paths.append(cp)

    receipt: dict[str, Any] = {
        "schema": PROVENANCE_RECEIPT_SCHEMA,
        "phase": args.phase,
        "tolerance_qualification_notice": TOLERANCE_QUALIFICATION_NOTICE,
    }

    if args.phase == "pre":
        if args.baseline_dir is not None or args.producer_ledger is not None:
            rec.fail("INVALID_CLI_PHASE_ARGS", "--baseline-dir and --producer-ledger are not valid with --phase pre")
        if args.prepare_producer_workspace and (args.snapshot_baseline_dir is None or args.init_producer_ledger is None):
            rec.fail(
                "INVALID_CLI_PHASE_ARGS",
                "--prepare-producer-workspace requires both --snapshot-baseline-dir and --init-producer-ledger",
            )
        if args.init_producer_ledger is not None and args.snapshot_baseline_dir is None:
            rec.fail("INVALID_CLI_PHASE_ARGS", "--init-producer-ledger requires --snapshot-baseline-dir")
    else:
        if args.snapshot_baseline_dir is not None or args.prepare_producer_workspace or args.init_producer_ledger is not None:
            rec.fail(
                "INVALID_CLI_PHASE_ARGS",
                "--snapshot-baseline-dir, --prepare-producer-workspace, and --init-producer-ledger are only valid with --phase pre",
            )
        if args.baseline_dir is None:
            rec.fail("MISSING_BASELINE_SNAPSHOT_DIR", "--phase post requires --baseline-dir <pre_run_snapshot_dir>")
        if args.producer_ledger is None:
            rec.fail("MISSING_PRODUCER_LEDGER", "--phase post requires --producer-ledger <producer_status.json>")

    entries_by_path, limitations, scope_statement = verify_manifest_structure_and_entries(manifest_path, rec)
    verified_by_path: dict[str, dict[str, Any]] = {}
    immutable_post_verified: dict[str, dict[str, Any]] = {}
    exact_generated_post_verified: dict[str, dict[str, Any]] = {}
    reconciled_generated_verified: dict[str, dict[str, Any]] = {}
    post_summaries: list[str] = []
    producer_prov_summary: dict[str, Any] = {}

    if args.phase == "pre":
        verified_by_path = verify_exact_raw_artifact_pins(
            entries_by_path,
            set(entries_by_path.keys()),
            REPO_ROOT,
            "",
            rec,
        )
        receipt = verify_pre_leaf_registry_coverage(rec)
        total_claims = verify_claims_files(
            claims_paths,
            entries_by_path,
            verified_by_path,
            set(entries_by_path.keys()),
            rec,
        )
        run_nonce = secrets.token_hex(16)
        if args.snapshot_baseline_dir is not None and not rec.failures:
            write_baseline_snapshot(Path(args.snapshot_baseline_dir), entries_by_path, run_nonce, rec)
        if args.init_producer_ledger is not None and not rec.failures:
            prepare_clean_producer_workspace_and_init_ledger(
                Path(args.init_producer_ledger),
                run_nonce,
                args.prepare_producer_workspace,
                rec,
            )
    else:
        verified_bdir: Path | None = None
        snap_nonce: str | None = None
        if args.baseline_dir is not None and entries_by_path:
            verified_bdir, snap_nonce = verify_baseline_snapshot_dir(Path(args.baseline_dir), entries_by_path, rec)

        fresh_verified_outputs: set[str] = set()
        if args.producer_ledger is not None and entries_by_path:
            fresh_verified_outputs, producer_prov_summary = verify_producer_provenance_and_retain_evidence(
                Path(args.producer_ledger),
                snap_nonce,
                entries_by_path,
                Path(args.evidence_dir) if args.evidence_dir is not None else None,
                rec,
            )

        # 1. Always verify all 11 non-produced immutable pins (8 src/*.py, 2 lean/*.lean, 1 CAD summary JSON):
        immutable_post_verified = verify_exact_raw_artifact_pins(
            entries_by_path,
            IMMUTABLE_NONPRODUCED_RELPATHS,
            REPO_ROOT,
            "IMMUTABLE_PIN_",
            rec,
        )

        # 2. Verify the 2 exact-pinned producer-generated JSONs ONLY if freshly produced in this run:
        fresh_exact_gen_targets = EXACT_GENERATED_PINNED_JSON_RELPATHS & fresh_verified_outputs
        for unprod_rel in sorted(EXACT_GENERATED_PINNED_JSON_RELPATHS - fresh_verified_outputs):
            rec.fail(
                "EXACT_GENERATED_PIN_NOT_FRESHLY_PRODUCED",
                f"{unprod_rel} lacks verified current-run producer provenance",
            )
        if fresh_exact_gen_targets:
            exact_generated_post_verified = verify_exact_raw_artifact_pins(
                entries_by_path,
                fresh_exact_gen_targets,
                REPO_ROOT,
                "EXACT_GENERATED_PIN_",
                rec,
            )

        # 3. Reconcile the 3 typed floating-point solver JSONs against baseline snapshot:
        if verified_bdir is not None:
            reconciled_generated_verified, receipt = reconcile_all_typed_generated_jsons(
                verified_bdir,
                entries_by_path,
                fresh_verified_outputs,
                rec,
            )
        receipt["producer_provenance"] = producer_prov_summary

        exact_pinned_post_verified = {**immutable_post_verified, **exact_generated_post_verified}
        verified_by_path = {**exact_pinned_post_verified, **reconciled_generated_verified}

        allowed_claim_sources = set(immutable_post_verified.keys()) | fresh_verified_outputs
        total_claims = verify_claims_files(
            claims_paths,
            entries_by_path,
            verified_by_path,
            allowed_claim_sources,
            rec,
        )
        post_summaries = verify_post_render_outputs(args.strict_post_sha256, fresh_verified_outputs, rec)

    if args.report_json is not None:
        write_receipt_json(Path(args.report_json), receipt, rec)

    rec.exit_if_failed()

    print("========================================================================")
    print(f"PROVENANCE, PINNED INVENTORY & SEMANTIC CLAIM-LOCK ({args.phase.upper()}): PASS")
    if args.phase == "pre":
        print(
            f"  Verified pinned baseline artifacts (SHA-256 + bytes): {len(verified_by_path)} / {len(REQUIRED_ARTIFACT_IDS_AND_PATHS)}"
        )
        tots = receipt["totals"]
        print(
            f"  Verified leaf-registry coverage across 3 JSONs:       {tots['total_visited_leaves']} / {tots['total_registered_leaves']} "
            f"(exact={tots['exact_invariant_leaf_count']}, method_tol={tots['method_toleranced_float_leaf_count']}, "
            f"uncovered={tots['total_uncovered_leaves']})"
        )
        if args.snapshot_baseline_dir is not None:
            print(f"  Archived cryptographic baseline snapshot:             {Path(args.snapshot_baseline_dir).resolve()}")
        if args.prepare_producer_workspace:
            print("  Unlinked preexisting producer output paths:           7 / 7")
        if args.init_producer_ledger is not None:
            print(f"  Initialized nonce-bound producer provenance ledger:   {Path(args.init_producer_ledger).resolve()}")
    else:
        print(
            f"  Verified baseline snapshot archive (SHA-256 + bytes): {len(REQUIRED_ARTIFACT_IDS_AND_PATHS)} / {len(REQUIRED_ARTIFACT_IDS_AND_PATHS)}"
        )
        print(
            f"  Verified current-run producer provenance ledger:      {producer_prov_summary.get('verified_fresh_producer_count', 0)} / {len(EXPECTED_PRODUCER_PIPELINE)}"
        )
        print(
            f"  Verified exact-pinned post-run artifacts (SHA-256):   {len(immutable_post_verified) + len(exact_generated_post_verified)} / {len(EXACT_PINNED_POST_RELPATHS)} "
            f"(11 immutable + 2 exact-pinned generated)"
        )
        tots = receipt["totals"]
        print(
            f"  Reconciled typed generated JSONs (recursive leaves):  {len(reconciled_generated_verified)} / {len(TYPED_RECONCILED_GENERATED_JSON_RELPATHS)} "
            f"({tots['total_visited_leaves']} / {tots['total_registered_leaves']} leaves, uncovered={tots['total_uncovered_leaves']})"
        )
        for rel_p in TYPED_RECONCILED_GENERATED_JSON_RELPATHS:
            fr = receipt["files"][rel_p]
            print(
                f"    * {rel_p}: leaves={fr['total_leaves']} (exact={fr['exact_invariant_leaves']}, "
                f"method_tol={fr['method_toleranced_float_leaves']}, uncovered={fr['uncovered_leaves']}), "
                f"changed={fr['changed_leaves']} (>1_ULP={fr['changed_gt_1ulp_leaves']}), "
                f"max_rel={format_metric_display(fr['max_rel_diff'])}, max_ulp={fr['max_ulp_diff']}"
            )
    print(f"  Verified pinned claims (value + semantic units):      {total_claims} / {len(REQUIRED_CLAIM_IDS_AND_UNITS)}")
    if args.phase == "post":
        print(f"  Reconciled post-regeneration PNG outputs:             {len(post_summaries)} / {len(EXPECTED_POST_RENDER_OUTPUTS)}")
        for ps in post_summaries:
            print(f"    * {ps}")
    print(f"  Tolerance qualification: {TOLERANCE_QUALIFICATION_NOTICE}")
    print("  Bounded claim scope: all declared, source-mapped numerical statistics in the pinned inventory")
    print("                       (not an assertion of exhaustive prose coverage or physical raw-waveform/hardware validation).")
    print(f"  Scope statement: {scope_statement}")
    print("  UNBUNDLED INPUTS & SCOPE LIMITATIONS (NOT VERIFIED IN CI):")
    for idx, item in enumerate(limitations, start=1):
        print(f"    [{idx}] {item}")
    print("========================================================================")


if __name__ == "__main__":
    main()
