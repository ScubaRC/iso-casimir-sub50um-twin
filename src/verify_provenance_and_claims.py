#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Timothy E. Herbin, Scuba Research Collective (ScubaRC)
"""Fail-closed pinned-inventory provenance, semantic-unit, and post-output verifier.

Enforces:
  1. Exact authorized SHA-256 and canonical JSON content digests for
     ``data/provenance_manifest.json`` and all authorized ``data/manuscript_*claims.json`` files.
  2. Complete hardcoded ``REQUIRED_ARTIFACT_IDS_AND_PATHS`` and ``REQUIRED_CLAIM_IDS_AND_UNITS``
     inventories so deleting any required claim or deleting any unreferenced artifact entry
     (even if also deleted on disk) fails closed (`rc = 1`).
  3. Dual semantic unit verification cross-checking every claim's ``units`` string against both
     its exact pinned canonical unit and ``SOURCE_PATH_SEMANTIC_UNIT_RULES``.
  4. Bounded claim-verification scope: validates all declared, source-mapped numerical statistics
     in the pinned inventory (not an assertion of exhaustive manuscript prose coverage or physical
     raw-waveform/hardware validation).
  5. Pre-run (``--phase pre``) and post-regeneration (``--phase post``) reconciliation verifying
     input/summary immutability plus valid regenerated PNG outputs and exact pixel dimensions.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import struct
import sys
from typing import Any

REPO_ROOT = Path(__file__).resolve().parent.parent
EXPECTED_REPOSITORY = 'iso-casimir-sub50um-twin'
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
AUTHORIZED_MANIFEST_FILE_SHA256 = 'bf64aadb4a44882d84f4f788f50961ef4ea50801c97889ffc4b37b22e76b1b7a'
AUTHORIZED_MANIFEST_CANONICAL_SHA256 = 'e2e7c64c12e320dc3d6f5b1c4ef7488b6c8dc48e5f7ee2dc836025118dc6b9c2'

# rel_path -> (exact_file_sha256, canonical_json_sha256)
AUTHORIZED_CLAIMS_FILES_SHA256: dict[str, tuple[str, str]] = {'data/manuscript_claims.json': ('272fd0713a090bf214ca247c69d4c47542d2debf6cb79877fd61d0eb2f6ea2dc',
                                 'b31ef07e789f921791acb566ff259c7d868c63cf1f9688d55e3c2a8acb3e8ece'),
 'data/manuscript_nonlocal_claims.json': ('2ef30aba78a8de527fa35645f65e7b6d09e0b2a8c79f938c705a4e6f5b5fb330',
                                          '15c772280ab59d12f6a92fb30e1000994f8e659da296ca884a0d2143098c33a2')}

# artifact_id -> expected repo-relative path
REQUIRED_ARTIFACT_IDS_AND_PATHS: dict[str, str] = {'audit_nonlocal_idg_slab_py': 'src/audit_nonlocal_idg_slab.py',
 'audit_weakening_and_fab_cliffs_py': 'src/audit_weakening_and_fab_cliffs.py',
 'break_test_icbt_v1_py': 'src/break_test_icbt_v1.py',
 'build_icbt_cad_and_plots_py': 'src/build_icbt_cad_and_plots.py',
 'icbt_cad_and_mjcf_summary': 'data/icbt_cad_and_mjcf_summary.json',
 'icbt_v1_break_test_report': 'data/icbt_v1_break_test_report.json',
 'icbt_v2_hardened_results': 'data/icbt_v2_hardened_results.json',
 'icbt_v2_integrity_and_weakening_cliffs': 'data/icbt_v2_integrity_and_weakening_cliffs.json',
 'icbt_v2_nonlocal_idg_slab_results': 'data/icbt_v2_nonlocal_idg_slab_results.json',
 'iso_casimir_yukawa_results': 'data/iso_casimir_yukawa_results.json',
 'iso_lean_auditor': 'lean/VerifyModuleAxioms.lean',
 'iso_lean_theorems': 'lean/IsoCasimirTwinTheorems.lean',
 'render_icbt_failure_cliffs_py': 'src/render_icbt_failure_cliffs.py',
 'render_icbt_v2_sheet_py': 'src/render_icbt_v2_sheet.py',
 'simulate_icbt_v2_hardened_py': 'src/simulate_icbt_v2_hardened.py',
 'simulate_iso_casimir_yukawa_py': 'src/simulate_iso_casimir_yukawa.py'}

# claim_id -> (expected_claims_file, expected_source_file, expected_json_path, expected_canonical_unit)
REQUIRED_CLAIM_IDS_AND_UNITS: dict[str, tuple[str, str, str, str]] = {'iso_cad_bilayer_mass_g': ('data/manuscript_claims.json',
                            'data/icbt_cad_and_mjcf_summary.json',
                            'bilayer_twin.total_assembly_mass_g',
                            'g'),
 'iso_cad_max_contacts': ('data/manuscript_claims.json',
                          'data/icbt_cad_and_mjcf_summary.json',
                          'bilayer_twin.max_internal_contacts_360deg',
                          'contacts'),
 'iso_cad_null_mass_g': ('data/manuscript_claims.json',
                         'data/icbt_cad_and_mjcf_summary.json',
                         'null_twin.total_assembly_mass_g',
                         'g'),
 'iso_cliff_cmp_margin_x': ('data/manuscript_claims.json',
                            'data/icbt_v2_integrity_and_weakening_cliffs.json',
                            'push_to_failure_cliffs.cliff_A_cmp_topography_nm.safety_margin_x',
                            'ratio'),
 'iso_cliff_cmp_touchdown_nm': ('data/manuscript_claims.json',
                                'data/icbt_v2_integrity_and_weakening_cliffs.json',
                                'push_to_failure_cliffs.cliff_A_cmp_topography_nm.mechanical_touchdown_cliff_nm',
                                'nm'),
 'iso_cliff_etch_15nm_2nuis_bias': ('data/manuscript_claims.json',
                                    'data/icbt_v2_integrity_and_weakening_cliffs.json',
                                    'push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.unprofiled_2nuisance_bias_over_sigma',
                                    'sigma'),
 'iso_cliff_etch_15nm_4nuis_bias': ('data/manuscript_claims.json',
                                    'data/icbt_v2_integrity_and_weakening_cliffs.json',
                                    'push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.self_calibrated_4nuisance_bias_over_sigma',
                                    'sigma'),
 'iso_cliff_etch_15nm_rms': ('data/manuscript_claims.json',
                             'data/icbt_v2_integrity_and_weakening_cliffs.json',
                             'push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.sweep.3.equivalent_400trench_random_etch_rms_nm',
                             'nm'),
 'iso_cliff_patch_grain_5mV_ASD': ('data/manuscript_claims.json',
                                   'data/icbt_v2_integrity_and_weakening_cliffs.json',
                                   'push_to_failure_cliffs.cliff_B_patch_potentials_mV.sweep.1.grain_200nm_patch_vibration_ASD_Nm_rtHz',
                                   'N*m/rtHz'),
 'iso_cliff_patch_macro_mV': ('data/manuscript_claims.json',
                              'data/icbt_v2_integrity_and_weakening_cliffs.json',
                              'push_to_failure_cliffs.cliff_B_patch_potentials_mV.macro_asymmetry_failure_cliff_mV',
                              'mV'),
 'iso_cliff_patch_margin_x': ('data/manuscript_claims.json',
                              'data/icbt_v2_integrity_and_weakening_cliffs.json',
                              'push_to_failure_cliffs.cliff_B_patch_potentials_mV.voltage_safety_margin_x',
                              'ratio'),
 'iso_cliff_uhv_margin_x': ('data/manuscript_claims.json',
                            'data/icbt_v2_integrity_and_weakening_cliffs.json',
                            'push_to_failure_cliffs.cliff_D_residual_uhv_pressure_mbar.pressure_safety_margin_x',
                            'ratio'),
 'iso_cliff_uhv_mbar': ('data/manuscript_claims.json',
                        'data/icbt_v2_integrity_and_weakening_cliffs.json',
                        'push_to_failure_cliffs.cliff_D_residual_uhv_pressure_mbar.Q_halving_cliff_mbar',
                        'mbar'),
 'iso_idg_quadrature_rel_err': ('data/manuscript_nonlocal_claims.json',
                                'data/icbt_v2_nonlocal_idg_slab_results.json',
                                'quadrature_verification.max_relative_quadrature_error',
                                'relative_error'),
 'iso_idg_s1_4k_min_lc_um': ('data/manuscript_nonlocal_claims.json',
                             'data/icbt_v2_nonlocal_idg_slab_results.json',
                             'nonlocal_idg_95CL_min_detectable_lc_um.icbt_v2_stage1_4p2K_4nuisance',
                             'um'),
 'iso_idg_s1_snr_18p42um': ('data/manuscript_nonlocal_claims.json',
                            'data/icbt_v2_nonlocal_idg_slab_results.json',
                            'benchmark_18p42um_SNR_sigma.icbt_v2_stage1_4p2K_4nuisance',
                            'sigma'),
 'iso_idg_s2_45mk_min_lc_um': ('data/manuscript_nonlocal_claims.json',
                               'data/icbt_v2_nonlocal_idg_slab_results.json',
                               'nonlocal_idg_95CL_min_detectable_lc_um.icbt_v2_stage2_45mK_4nuisance',
                               'um'),
 'iso_idg_s2_snr_18p42um': ('data/manuscript_nonlocal_claims.json',
                            'data/icbt_v2_nonlocal_idg_slab_results.json',
                            'benchmark_18p42um_SNR_sigma.icbt_v2_stage2_45mK_4nuisance',
                            'sigma'),
 'iso_sec5_7p1um_45mk_a95': ('data/manuscript_claims.json',
                             'data/icbt_v2_integrity_and_weakening_cliffs.json',
                             'gravity_weakening_and_shutoff_audit.eotwash_2020_7p1um_wiggle_test.icbt_v2_45mK_95CL_limit',
                             'dimensionless'),
 'iso_sec5_7p1um_4k_a95': ('data/manuscript_claims.json',
                           'data/icbt_v2_integrity_and_weakening_cliffs.json',
                           'gravity_weakening_and_shutoff_audit.eotwash_2020_7p1um_wiggle_test.icbt_v2_4p2K_95CL_limit',
                           'dimensionless'),
 'iso_sec5_7p5um_2nuis_a95': ('data/manuscript_claims.json',
                              'data/icbt_v2_integrity_and_weakening_cliffs.json',
                              'push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.alpha95_at_7p5um_2nuisance',
                              'dimensionless'),
 'iso_sec5_7p5um_4nuis_a95': ('data/manuscript_claims.json',
                              'data/icbt_v2_integrity_and_weakening_cliffs.json',
                              'push_to_failure_cliffs.cliff_C_bilayer_etch_mismatch_nm.alpha95_at_7p5um_4nuisance_with_etch_selfcal',
                              'dimensionless'),
 'iso_tab1_s1_a95_10um': ('data/manuscript_claims.json',
                          'data/icbt_v2_hardened_results.json',
                          'stages.v2_stage1_4K_unsqueezed.alpha95_at_10um',
                          'dimensionless'),
 'iso_tab1_s1_a95_1um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage1_4K_unsqueezed.alpha95_at_1um',
                         'dimensionless'),
 'iso_tab1_s1_a95_20um': ('data/manuscript_claims.json',
                          'data/icbt_v2_hardened_results.json',
                          'stages.v2_stage1_4K_unsqueezed.alpha95_at_20um',
                          'dimensionless'),
 'iso_tab1_s1_a95_2um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage1_4K_unsqueezed.alpha95_at_2um',
                         'dimensionless'),
 'iso_tab1_s1_a95_38p6um': ('data/manuscript_claims.json',
                            'data/icbt_v2_hardened_results.json',
                            'stages.v2_stage1_4K_unsqueezed.alpha95_at_38p6um',
                            'dimensionless'),
 'iso_tab1_s1_a95_5um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage1_4K_unsqueezed.alpha95_at_5um',
                         'dimensionless'),
 'iso_tab1_s1_cross_2nuis': ('data/manuscript_claims.json',
                             'data/icbt_v2_hardened_results.json',
                             'stages.v2_stage1_4K_unsqueezed.lambda_at_alpha_eq_1_um',
                             'um'),
 'iso_tab1_s1_cross_4nuis': ('data/manuscript_claims.json',
                             'data/icbt_v2_integrity_and_weakening_cliffs.json',
                             'self_calibrated_4nuisance_crossovers_um.v2_stage1_4K_unsqueezed',
                             'um'),
 'iso_tab1_s2_a95_10um': ('data/manuscript_claims.json',
                          'data/icbt_v2_hardened_results.json',
                          'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_10um',
                          'dimensionless'),
 'iso_tab1_s2_a95_1um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_1um',
                         'dimensionless'),
 'iso_tab1_s2_a95_20um': ('data/manuscript_claims.json',
                          'data/icbt_v2_hardened_results.json',
                          'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_20um',
                          'dimensionless'),
 'iso_tab1_s2_a95_2um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_2um',
                         'dimensionless'),
 'iso_tab1_s2_a95_38p6um': ('data/manuscript_claims.json',
                            'data/icbt_v2_hardened_results.json',
                            'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_38p6um',
                            'dimensionless'),
 'iso_tab1_s2_a95_5um': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'stages.v2_stage2_45mK_10dB_JPA_squeezed.alpha95_at_5um',
                         'dimensionless'),
 'iso_tab1_s2_cross_2nuis': ('data/manuscript_claims.json',
                             'data/icbt_v2_hardened_results.json',
                             'stages.v2_stage2_45mK_10dB_JPA_squeezed.lambda_at_alpha_eq_1_um',
                             'um'),
 'iso_tab1_s2_cross_4nuis': ('data/manuscript_claims.json',
                             'data/icbt_v2_integrity_and_weakening_cliffs.json',
                             'self_calibrated_4nuisance_crossovers_um.v2_stage2_45mK_10dB_JPA_squeezed',
                             'um'),
 'iso_v1_B_lev_mT': ('data/manuscript_claims.json',
                     'data/icbt_v1_break_test_report.json',
                     'attack2_magnetic_johnson_eddy.required_B_lev_mT',
                     'mT'),
 'iso_v1_B_stray_mT': ('data/manuscript_claims.json',
                       'data/icbt_v1_break_test_report.json',
                       'attack2_magnetic_johnson_eddy.v1_rim_coil_B_stray_mT',
                       'mT'),
 'iso_v1_Q_eddy_Au': ('data/manuscript_claims.json',
                      'data/icbt_v1_break_test_report.json',
                      'attack2_magnetic_johnson_eddy.v1_Q_eddy_limit_in_cryo_Au',
                      'dimensionless'),
 'iso_v1_Teq_1ppm_K': ('data/manuscript_claims.json',
                       'data/icbt_v1_break_test_report.json',
                       'attack1_thermal_quench.v1_T_eq_1ppm_supermirror_K',
                       'K'),
 'iso_v1_Teq_Au_K': ('data/manuscript_claims.json',
                     'data/icbt_v1_break_test_report.json',
                     'attack1_thermal_quench.v1_T_eq_Au_mirror_K',
                     'K'),
 'iso_v1_abs_Au_W': ('data/manuscript_claims.json',
                     'data/icbt_v1_break_test_report.json',
                     'attack1_thermal_quench.v1_absorbed_power_Au_mirror_W',
                     'W'),
 'iso_v1_circ_power_W': ('data/manuscript_claims.json',
                         'data/icbt_v1_break_test_report.json',
                         'attack1_thermal_quench.v1_intracavity_circulating_power_W',
                         'W'),
 'iso_v1_fp_rate_unprofiled': ('data/manuscript_claims.json',
                               'data/icbt_v1_break_test_report.json',
                               'attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v1_unprofiled_s0',
                               'probability'),
 'iso_v1_mag_johnson_ASD': ('data/manuscript_claims.json',
                            'data/icbt_v1_break_test_report.json',
                            'attack2_magnetic_johnson_eddy.v1_magnetic_johnson_ASD_Nm_rtHz',
                            'N*m/rtHz'),
 'iso_v1_nb_Tc_K': ('data/manuscript_claims.json',
                    'data/icbt_v1_break_test_report.json',
                    'attack1_thermal_quench.niobium_Tc_K',
                    'K'),
 'iso_v1_rad_cooling_blackrim_W': ('data/manuscript_claims.json',
                                   'data/icbt_v1_break_test_report.json',
                                   'attack1_thermal_quench.max_radiative_cooling_at_20mK_blackrim_W',
                                   'W'),
 'iso_v1_tilt_excursion_um': ('data/manuscript_claims.json',
                              'data/icbt_v1_break_test_report.json',
                              'attack3_tilt_crash_and_runout.v1_stated_150urad_2body_excursion_um',
                              'um'),
 'iso_v1_wkb_overestimate_5um_pct': ('data/manuscript_claims.json',
                                     'data/icbt_v1_break_test_report.json',
                                     'attack4_exact_hankel_vs_wkb.comparisons.4.wkb_overestimate_pct',
                                     'percent'),
 'iso_v2_Qeddy_AuPd': ('data/manuscript_claims.json',
                       'data/icbt_v2_hardened_results.json',
                       'q_eddy_AuPd_top_cup',
                       'dimensionless'),
 'iso_v2_Tdesign_K': ('data/manuscript_claims.json',
                      'data/icbt_v2_hardened_results.json',
                      'conservative_design_T_K',
                      'K'),
 'iso_v2_Teq_K': ('data/manuscript_claims.json',
                  'data/icbt_v2_hardened_results.json',
                  'verified_UHV_T_eq_K',
                  'K'),
 'iso_v2_casimir_leak_Nm': ('data/manuscript_claims.json',
                            'data/icbt_v2_hardened_results.json',
                            'ribbed_window_casimir_leak_torque_Nm',
                            'N*m'),
 'iso_v2_clearance_factor': ('data/manuscript_claims.json',
                             'data/icbt_v2_hardened_results.json',
                             'clearance_safety_factor',
                             'ratio'),
 'iso_v2_cte_deflection_m': ('data/manuscript_claims.json',
                             'data/icbt_v2_hardened_results.json',
                             'ribbed_window_90nm_CTE_deflection_m',
                             'm'),
 'iso_v2_eotwash_hankel_fNm': ('data/manuscript_claims.json',
                               'data/icbt_v2_hardened_results.json',
                               'eotwash_120w_exact_hankel_fNm',
                               'fN*m'),
 'iso_v2_fp_rate_profiled': ('data/manuscript_claims.json',
                             'data/icbt_v1_break_test_report.json',
                             'attack5_6_correlated_s0_false_positives.false_positive_rate_95CL_v2_profiled_s0',
                             'probability'),
 'iso_v2_mag_johnson_ASD': ('data/manuscript_claims.json',
                            'data/icbt_v2_hardened_results.json',
                            'asd_mag_johnson_Nm_rtHz',
                            'N*m/rtHz'),
 'iso_v2_puck_Izz': ('data/manuscript_claims.json',
                     'data/icbt_v2_hardened_results.json',
                     'puck_Izz_kg_m2',
                     'kg*m^2'),
 'iso_v2_puck_mass_mg': ('data/manuscript_claims.json',
                         'data/icbt_v2_hardened_results.json',
                         'puck_mass_mg',
                         'mg'),
 'iso_v2_rim_excursion_um': ('data/manuscript_claims.json',
                             'data/icbt_v2_hardened_results.json',
                             'rim_excursion_at_25urad_um',
                             'um'),
 'iso_v2_s_min_um': ('data/manuscript_claims.json',
                     'data/icbt_v2_hardened_results.json',
                     's_min_v2_um',
                     'um')}

# Source json_path regex -> allowed physical/statistical unit family
SOURCE_PATH_SEMANTIC_UNIT_RULES: tuple[tuple[str, tuple[str, ...]], ...] = (
    ('_W$', ('W',)),
    ('_K$', ('K',)),
    ('_mT$', ('mT',)),
    ('_mV$', ('mV',)),
    ('_mbar$', ('mbar',)),
    ('_Nm_rtHz$', ('N*m/rtHz',)),
    ('_Nm$', ('N*m',)),
    ('_fNm$', ('fN*m',)),
    ('(_um$|crossovers_um\\.|min_detectable_lc_um\\.)', ('um',)),
    ('_nm$', ('nm',)),
    ('_deflection_m$', ('m',)),
    ('_mass_g$', ('g',)),
    ('_mass_mg$', ('mg',)),
    ('_kg_m2$', ('kg*m^2',)),
    ('_pct$', ('percent',)),
    ('false_positive_rate_', ('probability',)),
    ('max_internal_contacts_360deg$', ('contacts',)),
    ('max_relative_quadrature_error$', ('relative_error',)),
    ('(bias_over_sigma$|_SNR_sigma\\.)', ('sigma',)),
    ('(safety_factor$|safety_margin_x$)', ('ratio',)),
    ('(Q_eddy|q_eddy|alpha95_at_|_95CL_limit$)', ('dimensionless',)),
)

EXPECTED_POST_RENDER_OUTPUTS: tuple[dict[str, Any], ...] = (
    {'expected_height': 2486,
 'expected_width': 3432,
 'output_id': 'icbt_sub50um_engineering_and_exclusion_sheet_png',
 'path': 'cad/icbt_sub50um_engineering_and_exclusion_sheet.png',
 'reference_bytes': 1160556,
 'reference_sha256': 'e00c1fd4bacbe1e84590e4c6a4b98ce5c0d5fdc215cb6fd45fc465584894e5dd'},
    {'expected_height': 1284,
 'expected_width': 3312,
 'output_id': 'icbt_v2_weakening_and_failure_cliffs_png',
 'path': 'cad/icbt_v2_weakening_and_failure_cliffs.png',
 'reference_bytes': 684693,
 'reference_sha256': '679059ab714d4f1a7fbe64dd9ad6672fb0a64a7ca27053157fa91b577b50b820'},
)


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


def fatal_now(code: str, detail: str) -> None:
    print(f"PROVENANCE_CLAIM_GATE_FAIL [{code}]: {detail}", file=sys.stderr)
    sys.exit(1)


def is_number(val: Any) -> bool:
    return isinstance(val, (int, float)) and not isinstance(val, bool)


def canonical_json_sha256(obj: Any) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def resolve_safe_repo_path(rel_path: str, rec: GateRecorder) -> Path | None:
    if not isinstance(rel_path, str) or not rel_path.strip():
        rec.fail("INVALID_PATH", f"Empty or non-string path: {rel_path!r}")
        return None
    p = Path(rel_path)
    if p.is_absolute() or ".." in p.parts:
        rec.fail("UNSAFE_PATH", f"Path must be relative to repository root without '..': {rel_path!r}")
        return None
    resolved = (REPO_ROOT / p).resolve()
    try:
        resolved.relative_to(REPO_ROOT)
    except ValueError:
        rec.fail("PATH_ESCAPE", f"Path escapes repository root: {rel_path!r}")
        return None
    return resolved


def to_repo_relpath(p: Path) -> str | None:
    try:
        return p.resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return None


def load_json_file_with_digests(path: Path, label: str) -> tuple[Any, str, str]:
    if not path.exists() or not path.is_file():
        fatal_now("MISSING_FILE", f"{label} does not exist: {path}")
    try:
        raw_bytes = path.read_bytes()
        raw_text = raw_bytes.decode("utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        fatal_now("UNREADABLE_FILE", f"Cannot read UTF-8 {label} ({path}): {exc}")
    try:
        obj = json.loads(raw_text)
    except json.JSONDecodeError as exc:
        fatal_now("INVALID_JSON", f"Malformed JSON in {label} ({path}): {exc}")
    return obj, hashlib.sha256(raw_bytes).hexdigest(), canonical_json_sha256(obj)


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


def verify_manifest(manifest_path: Path, rec: GateRecorder) -> tuple[dict[str, dict[str, Any]], list[str], str]:
    manifest, actual_file_sha, actual_canon_sha = load_json_file_with_digests(manifest_path, "provenance manifest")
    rel_m = to_repo_relpath(manifest_path)
    if rel_m != AUTHORIZED_MANIFEST_RELPATH:
        rec.fail(
            "UNAPPROVED_MANIFEST_PATH",
            f"Manifest path {str(manifest_path)!r} (rel={rel_m!r}) != authorized {AUTHORIZED_MANIFEST_RELPATH!r}",
        )

    if actual_file_sha != AUTHORIZED_MANIFEST_FILE_SHA256 or actual_canon_sha != AUTHORIZED_MANIFEST_CANONICAL_SHA256:
        rec.fail(
            "AUTHORIZED_MANIFEST_DIGEST_MISMATCH",
            f"provenance_manifest.json digest mismatch (file_sha={actual_file_sha} vs {AUTHORIZED_MANIFEST_FILE_SHA256}; "
            f"canonical_sha={actual_canon_sha} vs {AUTHORIZED_MANIFEST_CANONICAL_SHA256})",
        )

    if not isinstance(manifest, dict):
        fatal_now("INVALID_MANIFEST_SCHEMA", "Root of provenance manifest must be a JSON object")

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

    verified_by_path: dict[str, dict[str, Any]] = {}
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

        if rel_path in verified_by_path:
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

        target = resolve_safe_repo_path(rel_path, rec)
        if target is None:
            continue
        if not target.exists() or not target.is_file():
            rec.fail("MISSING_FILE", f"Tracked artifact missing on disk: {rel_path}")
            continue
        try:
            data = target.read_bytes()
        except OSError as exc:
            rec.fail("UNREADABLE_FILE", f"Tracked artifact unreadable ({rel_path}): {exc}")
            continue

        actual_bytes = len(data)
        if actual_bytes != exp_bytes:
            rec.fail(
                "BYTE_SIZE_MISMATCH",
                f"{rel_path}: expected {exp_bytes} bytes, found {actual_bytes} bytes",
            )

        actual_sha = hashlib.sha256(data).hexdigest()
        if actual_sha != exp_sha:
            rec.fail(
                "SHA256_MISMATCH",
                f"{rel_path}: expected sha256={exp_sha}, found sha256={actual_sha}",
            )

        verified_by_path[rel_path] = entry

    # Enforce complete required artifact inventory (catches deletion from manifest + disk simultaneously!):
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

    return verified_by_path, limitations, scope_statement


def verify_claims_files(
    claims_paths: list[Path],
    verified_by_path: dict[str, dict[str, Any]],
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
        doc, actual_f_sha, actual_c_sha = load_json_file_with_digests(cp, f"claims file {cp.name}")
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

            # 1. Pinned inventory + canonical unit & source-binding check:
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

            # 2. Independent source-key / physical-unit-family semantic rule check:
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
            if src_rel not in verified_by_path:
                rec.fail(
                    "UNPINNED_CLAIM_SOURCE",
                    f"Claim '{cid}' references '{src_rel}', which is not hash-verified in provenance_manifest.json",
                )
                continue

            abs_tol = claim["abs_tol"]
            if not is_number(abs_tol) or not math.isfinite(float(abs_tol)) or float(abs_tol) < 0.0:
                rec.fail("INVALID_ABS_TOL", f"Claim '{cid}' has invalid abs_tol={abs_tol!r}")
                continue

            if src_rel not in json_cache:
                src_path = resolve_safe_repo_path(src_rel, rec)
                if src_path is None:
                    continue
                json_cache[src_rel], _, _ = load_json_file_with_digests(src_path, f"claim source {src_rel}")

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
                diff = abs(float(actual) - float(expected))
                if diff > float(abs_tol):
                    rec.fail(
                        "CLAIM_VALUE_MISMATCH",
                        f"Claim '{cid}' ({claim['manuscript_location']}): "
                        f"source={src_rel}:{claim['json_path']} actual={actual!r} vs expected={expected!r} "
                        f"(|diff|={diff:.6e} > abs_tol={float(abs_tol):.6e} [{claim['units']}])",
                    )
            else:
                if float(abs_tol) != 0.0:
                    rec.fail("NONZERO_TOL_FOR_EXACT_CLAIM", f"Non-numeric claim '{cid}' must set abs_tol=0.0")
                if actual != expected:
                    rec.fail(
                        "CLAIM_VALUE_MISMATCH",
                        f"Claim '{cid}' ({claim['manuscript_location']}): actual={actual!r} != expected={expected!r}",
                    )

            total_claims += 1

    # Enforce complete required claim inventory (catches deletion of any required claim!):
    for req_cid, (req_crel, req_src, req_jpath, _) in REQUIRED_CLAIM_IDS_AND_UNITS.items():
        if req_cid not in seen_claim_ids:
            rec.fail(
                "MISSING_REQUIRED_CLAIM_ID",
                f"Required claim '{req_cid}' ({req_crel} -> {req_src}:{req_jpath}) missing from claims input",
            )

    return total_claims


def verify_post_render_outputs(strict_post_sha256: bool, rec: GateRecorder) -> list[str]:
    post_summaries: list[str] = []
    for spec in EXPECTED_POST_RENDER_OUTPUTS:
        rel_p = spec["path"]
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
            f"{rel_p}: valid PNG {width}x{height}, bytes={len(raw)}, sha256={actual_sha} [{note}]"
        )
    return post_summaries


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fail-closed pinned-inventory SHA-256 provenance, semantic-unit, and post-output verifier."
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
        choices=("pre", "post"),
        default="pre",
        help="Verification phase: 'pre' (inputs, scripts & pinned claims) or 'post' (re-verify inputs + rendered PNGs)",
    )
    parser.add_argument(
        "--strict-post-sha256",
        action="store_true",
        help="Require exact byte-level SHA-256 match on regenerated PNGs in --phase post (local same-font pin)",
    )
    args = parser.parse_args()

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

    rec = GateRecorder()
    verified_by_path, limitations, scope_statement = verify_manifest(manifest_path, rec)
    total_claims = verify_claims_files(claims_paths, verified_by_path, rec)
    post_summaries: list[str] = []
    if args.phase == "post":
        post_summaries = verify_post_render_outputs(args.strict_post_sha256, rec)

    rec.exit_if_failed()

    print("========================================================================")
    print(f"PROVENANCE, PINNED INVENTORY & SEMANTIC CLAIM-LOCK ({args.phase.upper()}): PASS")
    print(f"  Verified pinned artifacts (SHA-256 + byte size):  {len(verified_by_path)} / {len(REQUIRED_ARTIFACT_IDS_AND_PATHS)}")
    print(f"  Verified pinned claims (value + semantic units):  {total_claims} / {len(REQUIRED_CLAIM_IDS_AND_UNITS)}")
    if args.phase == "post":
        print(f"  Reconciled post-regeneration PNG outputs:         {len(post_summaries)} / {len(EXPECTED_POST_RENDER_OUTPUTS)}")
        for ps in post_summaries:
            print(f"    * {ps}")
    print(f"  Bounded claim scope: all declared, source-mapped numerical statistics in the pinned inventory")
    print("                       (not an assertion of exhaustive prose coverage or physical raw-waveform/hardware validation).")
    print(f"  Scope statement: {scope_statement}")
    print("  UNBUNDLED INPUTS & SCOPE LIMITATIONS (NOT VERIFIED IN CI):")
    for idx, item in enumerate(limitations, start=1):
        print(f"    [{idx}] {item}")
    print("========================================================================")


if __name__ == "__main__":
    main()
