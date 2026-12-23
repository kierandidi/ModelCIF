"""Regression tests for ModelCIF design annotation validation.

Runnable either directly (``python test_validate.py <path/to/mmcif_ma.dic>``)
or via pytest (``MODELCIF_DICT=<path/to/mmcif_ma.dic> pytest test_validate.py``).
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import ihm.dictionary

try:
    import pytest
except ImportError:  # pragma: no cover - allow running without pytest installed
    pytest = None

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from validate import (  # noqa: E402
    ValidationError,
    companion_dictionary,
    validate_entry,
    validate_fixture_expectations,
)

EXAMPLES = sorted(HERE.glob("profile*.cif"))


def _load_dictionaries(
    dict_path: str | Path,
) -> tuple[ihm.dictionary.Dictionary, ihm.dictionary.Dictionary, Path]:
    resolved = Path(dict_path).resolve()
    with resolved.open() as fh:
        full = ihm.dictionary.read(fh)
    return full, companion_dictionary(full), resolved


def _read_example(filename: str) -> str:
    return (HERE / filename).read_text()


def _write_cif(tmp_path: Path, name: str, text: str) -> Path:
    target = tmp_path / name
    target.write_text(text)
    return target


def _expect_raises(
    exc_types: type[BaseException] | tuple[type[BaseException], ...],
    fn,
    *args,
    match: str | None = None,
    **kwargs,
) -> BaseException:
    try:
        fn(*args, **kwargs)
    except exc_types as exc:
        if match is not None and match.lower() not in str(exc).lower():
            raise AssertionError(
                f"Expected error matching {match!r}, got: {exc}"
            ) from exc
        return exc
    raise AssertionError(f"Expected {exc_types} to be raised, but call succeeded")


def _oper_rows(matrices: list[tuple[str, list[list[float]]]]) -> str:
    lines = [
        "loop_",
        "_pdbx_struct_oper_list.id",
        "_pdbx_struct_oper_list.type",
        "_pdbx_struct_oper_list.matrix[1][1]",
        "_pdbx_struct_oper_list.matrix[1][2]",
        "_pdbx_struct_oper_list.matrix[1][3]",
        "_pdbx_struct_oper_list.matrix[2][1]",
        "_pdbx_struct_oper_list.matrix[2][2]",
        "_pdbx_struct_oper_list.matrix[2][3]",
        "_pdbx_struct_oper_list.matrix[3][1]",
        "_pdbx_struct_oper_list.matrix[3][2]",
        "_pdbx_struct_oper_list.matrix[3][3]",
        "_pdbx_struct_oper_list.vector[1]",
        "_pdbx_struct_oper_list.vector[2]",
        "_pdbx_struct_oper_list.vector[3]",
    ]
    for idx, (op_type, mat) in enumerate(matrices, start=1):
        flat = " ".join(str(v) for row in mat for v in row)
        lines.append(f"{idx} '{op_type}' {flat} 0 0 0")
    return "\n".join(lines)


def _point_group_cif(
    entry_id: str,
    symbol: str,
    circular_symmetry: int | None,
    matrices: list[tuple[str, list[list[float]]]],
    *,
    oper_expression: str,
    extra_oper_line: str = "",
) -> str:
    sym_cols = [
        "_ma_design_symmetry.ordinal_id",
        "_ma_design_symmetry.condition_id",
        "_ma_design_symmetry.feature_id",
        "_ma_design_symmetry.symbol",
    ]
    sym_vals = ["1", "1", "1", symbol]
    if circular_symmetry is not None:
        sym_cols.append("_ma_design_symmetry.circular_symmetry")
        sym_vals.append(str(circular_symmetry))

    oper_block = _oper_rows(matrices)
    if extra_oper_line:
        oper_block = oper_block + "\n" + extra_oper_line

    return f"""data_{entry_id}
_entry.id {entry_id}
_struct.entry_id {entry_id}
_struct.title 'Point group test {symbol}'
_struct.pdbx_structure_determination_methodology computational
#
loop_
_chem_comp.id
_chem_comp.type
ALA 'L-peptide linking'
#
loop_
_atom_type.symbol
C
#
loop_
_entity.id
_entity.type
_entity.src_method
1 polymer syn
#
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' A
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
#
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
#
loop_
_ma_target_entity.entity_id
_ma_target_entity.data_id
_ma_target_entity.origin
1 1 designed
#
loop_
_ma_target_entity_instance.asym_id
_ma_target_entity_instance.entity_id
A 1
#
loop_
_ma_data.id
_ma_data.name
_ma_data.content_type
1 'Repeating unit' target
2 'Modeled subset' 'model coordinates'
#
loop_
_ma_data_group.ordinal_id
_ma_data_group.group_id
_ma_data_group.data_id
1 1 1
2 2 2
#
loop_
_ma_protocol_step.ordinal_id
_ma_protocol_step.protocol_id
_ma_protocol_step.step_id
_ma_protocol_step.method_type
_ma_protocol_step.step_name
_ma_protocol_step.input_data_group_id
_ma_protocol_step.output_data_group_id
1 1 1 modeling 'Illustrative computational model' 1 2
#
loop_
_ma_model_list.ordinal_id
_ma_model_list.model_name
_ma_model_list.model_type
_ma_model_list.data_id
1 subset 'Ab initio model' 2
#
loop_
_atom_site.id
_atom_site.group_PDB
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.auth_asym_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_PDB_model_num
1 ATOM C CA . ALA A 1 1 A 1 2 3 1 ? 1
#
loop_
_ma_feature_list.feature_id
_ma_feature_list.feature_type
_ma_feature_list.entity_type
_ma_feature_list.details
1 'entity instance' polymer 'A'
#
loop_
_ma_entity_instance_feature.ordinal_id
_ma_entity_instance_feature.feature_id
_ma_entity_instance_feature.label_asym_id
1 1 A
#
loop_
_ma_design_condition.id
_ma_design_condition.type
_ma_design_condition.data_id
_ma_design_condition.restraint_id
_ma_design_condition.enforcement
1 symmetry 1 . hard
#
loop_
{chr(10).join(sym_cols)}
{' '.join(sym_vals)}
#
loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
_pdbx_struct_assembly.oligomeric_count
_pdbx_struct_assembly.method_details
_pdbx_struct_assembly.oligomeric_details
1 'point assembly' {len(matrices)} . symmetric
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 '{oper_expression}' A
#
{oper_block}
#
"""


_D2_MATRICES: list[tuple[str, list[list[float]]]] = [
    ("identity operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ("point symmetry operation", [[1, 0, 0], [0, -1, 0], [0, 0, -1]]),
    ("point symmetry operation", [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]),
    ("point symmetry operation", [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]),
]

_T_MATRICES: list[tuple[str, list[list[float]]]] = _D2_MATRICES + [
    ("point symmetry operation", [[0, 1, 0], [0, 0, 1], [1, 0, 0]]),
    ("point symmetry operation", [[0, 1, 0], [0, 0, -1], [-1, 0, 0]]),
    ("point symmetry operation", [[0, -1, 0], [0, 0, 1], [-1, 0, 0]]),
    ("point symmetry operation", [[0, -1, 0], [0, 0, -1], [1, 0, 0]]),
    ("point symmetry operation", [[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
    ("point symmetry operation", [[0, 0, 1], [-1, 0, 0], [0, -1, 0]]),
    ("point symmetry operation", [[0, 0, -1], [1, 0, 0], [0, -1, 0]]),
    ("point symmetry operation", [[0, 0, -1], [-1, 0, 0], [0, 1, 0]]),
]


# ---------------------------------------------------------------------------
# Worked examples and -O invariance
# ---------------------------------------------------------------------------


def test_worked_examples_pass(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    if len(EXAMPLES) != 6:
        raise AssertionError(f"Expected 6 examples, found {len(EXAMPLES)}")
    for path in EXAMPLES:
        block = validate_entry(path, full, companion)
        validate_fixture_expectations(path, block)


def test_validate_has_no_asserts_and_works_under_python_O(
    dictionaries, tmp_path: Path
) -> None:
    _, _, dict_path = dictionaries
    tree = ast.parse((HERE / "validate.py").read_text())
    assert_nodes = [n for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    if assert_nodes:
        raise AssertionError(
            f"validate.py must not contain assert statements (found {len(assert_nodes)})"
        )

    proc = subprocess.run(
        [sys.executable, "-O", str(HERE / "validate.py"), str(dict_path)],
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"python -O validate.py failed (rc={proc.returncode}):\n"
            f"{proc.stdout}\n{proc.stderr}"
        )
    pass_lines = [line for line in proc.stdout.splitlines() if line.startswith("PASS ")]
    if len(pass_lines) != 6:
        raise AssertionError(f"Expected 6 PASS lines under -O, got: {pass_lines}")

    # Confirm a semantic violation still fails under python -O.
    bad = _write_cif(
        tmp_path,
        "bad_atom_opt.cif",
        _read_example("profile1_design_spec.cif").replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER BAD"),
    )
    check_code = (
        f"import sys, ihm.dictionary\n"
        f"sys.path.insert(0, {str(HERE)!r})\n"
        f"from validate import validate_entry, ValidationError\n"
        f"with open({str(dict_path)!r}) as fh:\n"
        f"    full = ihm.dictionary.read(fh)\n"
        f"try:\n"
        f"    validate_entry({str(bad)!r}, full)\n"
        f"except ValidationError:\n"
        f"    sys.exit(0)\n"
        f"sys.exit(1)\n"
    )
    neg_proc = subprocess.run(
        [sys.executable, "-O", "-c", check_code],
        capture_output=True,
        text=True,
        check=False,
    )
    if neg_proc.returncode != 0:
        raise AssertionError(
            f"ValidationError was not raised under python -O:\n"
            f"{neg_proc.stdout}\n{neg_proc.stderr}"
        )


# ---------------------------------------------------------------------------
# Positive variants
# ---------------------------------------------------------------------------


def test_profile_detection_independent_of_filename(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    companion_copy = _write_cif(
        tmp_path, "arbitrary_input.cif", _read_example("profile1_design_spec.cif")
    )
    validate_entry(companion_copy, full, companion, profile="auto")
    validate_entry(companion_copy, full, companion, profile="companion")
    _expect_raises(
        ihm.dictionary.ValidatorError,
        validate_entry,
        companion_copy,
        full,
        companion,
        profile="full",
    )

    full_copy = _write_cif(
        tmp_path, "arbitrary_model.cif", _read_example("profile4_design_refold.cif")
    )
    validate_entry(full_copy, full, companion, profile="auto")
    validate_entry(full_copy, full, companion, profile="full")
    _expect_raises(
        ValidationError,
        validate_entry,
        full_copy,
        full,
        companion,
        profile="companion",
    )


def test_positive_d2_symmetry_with_unrelated_operator(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    # Extra unrelated operator 99 in pdbx_struct_oper_list must not break D2 (4 ops).
    text = _point_group_cif(
        "d2_test",
        "D",
        2,
        _D2_MATRICES,
        oper_expression="(1-4)",
        extra_oper_line="99 'transform to point frame' 1 0 0 0 1 0 0 0 1 10 0 0",
    )
    path = _write_cif(tmp_path, "d2_valid.cif", text)
    validate_entry(path, full, companion)


def test_positive_t_symmetry_without_circular_symmetry(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    text = _point_group_cif(
        "t_test",
        "T",
        None,
        _T_MATRICES,
        oper_expression="(1-12)",
    )
    path = _write_cif(tmp_path, "t_valid.cif", text)
    validate_entry(path, full, companion)


def test_positive_and_negative_other_condition_type(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile2_vhh_cdr_adherence.cif")
    # Append an 'other' condition with type_other_details='atomize' referencing atom feature 5.
    old_cond = """loop_
_ma_design_condition.id
_ma_design_condition.type
_ma_design_condition.data_id
_ma_design_condition.restraint_id
_ma_design_condition.enforcement
1 coordinate_source 3 . hard
2 secondary_structure 2 . soft
3 expandable_segment 2 . hard
4 internal_coordinate . 1 soft
5 hotspot 1 . guidance"""
    new_cond = """loop_
_ma_design_condition.id
_ma_design_condition.type
_ma_design_condition.type_other_details
_ma_design_condition.data_id
_ma_design_condition.restraint_id
_ma_design_condition.enforcement
1 coordinate_source . 3 . hard
2 secondary_structure . 2 . soft
3 expandable_segment . 2 . hard
4 internal_coordinate . . 1 soft
5 hotspot . 1 . guidance
6 other atomize 1 . hard"""
    if old_cond not in base:
        raise AssertionError("Expected condition block not found in profile2")
    with_other = base.replace(old_cond, new_cond).replace(
        "4 5 6 . YES . .\n",
        "4 5 6 . YES . .\n5 6 5 . YES . .\n",
    )
    path = _write_cif(tmp_path, "other_atomize.cif", with_other)
    validate_entry(path, full, companion)

    # Missing type_other_details on type='other' must fail.
    missing_details = with_other.replace(
        "6 other atomize 1 . hard", "6 other . 1 . hard"
    )
    path_missing = _write_cif(tmp_path, "other_missing_details.cif", missing_details)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_missing,
        full,
        companion,
        match="type_other_details is required",
    )

    # Non-null type_other_details on non-'other' type must fail.
    extra_details = with_other.replace(
        "5 hotspot . 1 . guidance", "5 hotspot unexpected_detail 1 . guidance"
    )
    path_extra = _write_cif(tmp_path, "non_other_with_details.cif", extra_details)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_extra,
        full,
        companion,
        match="type_other_details is only allowed",
    )


def test_positive_covalent_bond_pair_restraint(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile4_design_refold.cif")
    # Convert condition 1 from distance to covalent_bond (no distance limits needed).
    cov = base.replace("1 distance . 1 hard", "1 covalent_bond . 1 hard").replace(
        "_ma_design_pair_restraint.distance_lower_limit\n"
        "_ma_design_pair_restraint.distance_upper_limit\n"
        "1 1 1 2 4 6",
        "_ma_design_pair_restraint.value\n1 1 1 2 SINGLE",
    )
    path = _write_cif(tmp_path, "covalent_bond_pair.cif", cov)
    validate_entry(path, full, companion)


def test_positive_ma_poly_residue_feature(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile2_vhh_cdr_adherence.cif")
    # Replace feature 3 selection from ma_poly_residue_range_feature to ma_poly_residue_feature.
    replaced = base.replace(
        "3 3 2 H 3 3\n",
        "",
    ).replace(
        "#\nloop_\n_ma_atom_feature.ordinal_id",
        """#
loop_
_ma_poly_residue_feature.ordinal_id
_ma_poly_residue_feature.feature_id
_ma_poly_residue_feature.label_asym_id
_ma_poly_residue_feature.label_seq_id
_ma_poly_residue_feature.label_comp_id
1 3 H 3 UNK
#
loop_
_ma_atom_feature.ordinal_id""",
    )
    path = _write_cif(tmp_path, "poly_residue_feature.cif", replaced)
    validate_entry(path, full, companion)


def test_positive_multiblock_entry(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    block1 = _read_example("profile4_design_refold.cif")
    block2 = block1.replace("data_design_refold", "data_design_refold_frame_1").replace(
        "_entry.id design_refold", "_entry.id design_refold_frame_1"
    )
    path = _write_cif(tmp_path, "multiblock.cif", block1 + "\n" + block2)
    validate_entry(path, full, companion)


# ---------------------------------------------------------------------------
# Negative controls
# ---------------------------------------------------------------------------


def test_negative_duplicate_metric_link_tuple(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile4_design_refold.cif")
    dup = base.replace(
        "1 1 1 violation\n",
        "1 1 1 violation\n2 1 1 violation\n",
    )
    path = _write_cif(tmp_path, "dup_metric_link.cif", dup)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="duplicate (metric_id, condition_id, relation_type)",
    )


def test_negative_helical_zero_divisor(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile6_helical.cif")
    bad = base.replace("1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 90 2 0 no 4")
    path = _write_cif(tmp_path, "helical_zero_divisor.cif", bad)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="n_subunits_divisor",
    )


def test_negative_coordinate_restraint_on_residue_feature(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile1_design_spec.cif")
    # Feature 1 is a 'residue' feature; attach single-atom coordinate restraint to it.
    bad = base.replace("1 2 2 0 0 0 .", "1 2 1 0 0 0 .")
    path = _write_cif(tmp_path, "coord_on_residue.cif", bad)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="feature_type 'residue' is not allowed",
    )


def test_negative_invalid_chemical_atom_in_poly_atom_feature(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile1_design_spec.cif")
    bad = base.replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER BAD")
    path = _write_cif(tmp_path, "bad_ser_atom.cif", bad)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="not a valid atom for comp_id 'SER'",
    )


def test_negative_coordinate_source_outside_template_mapping(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile2_vhh_cdr_adherence.cif")
    # Template mapping 1 covers A:1..2, whereas feature 2 selects H:1..2.
    bad = base.replace("1 1 1 1 . . .", "1 1 2 1 . . .")
    path = _write_cif(tmp_path, "bad_coord_source_mapping.cif", bad)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="lie outside template_mapping_id=1",
    )


def test_negative_partial_cyclic_assembly_missing_copy(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile5_cyclic.cif")
    # Drop the third-copy generation row (`1 '3' A,B`) so only 2 copies exist for C3.
    target = "1 '3' A,B\n"
    if target not in base:
        raise AssertionError(f"Expected {target!r} in profile5_cyclic.cif")
    missing_copy = base.replace(target, "")
    path = _write_cif(tmp_path, "c3_missing_copy.cif", missing_copy)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="expected 3 symmetry operations",
    )


def test_negative_split_probability_sum_exceeds_one(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile3_sequence_only.cif")
    split = base.replace(
        "1 sequence_probability 1 . soft\n",
        "1 sequence_probability 1 . soft\n2 sequence_probability 1 . soft\n",
    ).replace(
        "1 1 1 MET 0.8\n2 1 1 LEU 0\n",
        "1 1 1 MET 0.9\n2 2 1 ALA 0.8\n",
    )
    path = _write_cif(tmp_path, "split_prob_exceeds_one.cif", split)
    _expect_raises(
        ValidationError,
        validate_entry,
        path,
        full,
        companion,
        match="exceeds 1.0",
    )


def test_positive_unplaced_c3_entity_instance_companion(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    unplaced_c3 = """data_unplaced_c3
_entry.id unplaced_c3
_struct.entry_id unplaced_c3
_struct.title 'Unplaced C3 symmetry request without atom_site'
_struct.pdbx_structure_determination_methodology computational
#
loop_
_chem_comp.id
_chem_comp.type
ALA 'L-peptide linking'
#
loop_
_entity.id
_entity.type
_entity.src_method
1 polymer syn
#
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' A
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 ALA
#
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
#
loop_
_ma_data.id
_ma_data.name
_ma_data.content_type
1 'Repeating unit' target
#
loop_
_ma_target_entity.entity_id
_ma_target_entity.data_id
_ma_target_entity.origin
1 1 designed
#
loop_
_ma_target_entity_instance.asym_id
_ma_target_entity_instance.entity_id
A 1
#
loop_
_ma_feature_list.feature_id
_ma_feature_list.feature_type
_ma_feature_list.entity_type
_ma_feature_list.details
1 'entity instance' polymer 'A'
#
loop_
_ma_entity_instance_feature.ordinal_id
_ma_entity_instance_feature.feature_id
_ma_entity_instance_feature.label_asym_id
1 1 A
#
loop_
_ma_design_condition.id
_ma_design_condition.type
_ma_design_condition.data_id
_ma_design_condition.restraint_id
_ma_design_condition.enforcement
1 symmetry 1 . hard
#
loop_
_ma_design_symmetry.ordinal_id
_ma_design_symmetry.condition_id
_ma_design_symmetry.feature_id
_ma_design_symmetry.symbol
_ma_design_symmetry.circular_symmetry
1 1 1 C 3
#
"""
    path = _write_cif(tmp_path, "unplaced_c3.cif", unplaced_c3)
    validate_entry(path, full, companion, profile="companion")


def test_positive_and_negative_non_poly_atom_feature(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    unplaced_ligand = """data_unplaced_ligand
_entry.id unplaced_ligand
_struct.entry_id unplaced_ligand
_struct.title 'Unplaced polymer and non-polymer ligand restraint'
_struct.pdbx_structure_determination_methodology computational
#
loop_
_chem_comp.id
_chem_comp.type
SER 'L-peptide linking'
ATP non-polymer
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
ATP PG P
ATP O1G O
#
loop_
_entity.id
_entity.type
_entity.src_method
1 polymer syn
2 non-polymer syn
#
loop_
_entity_poly.entity_id
_entity_poly.type
_entity_poly.pdbx_seq_one_letter_code_can
1 'polypeptide(L)' S
#
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 SER
#
loop_
_pdbx_entity_nonpoly.entity_id
_pdbx_entity_nonpoly.name
_pdbx_entity_nonpoly.comp_id
_pdbx_entity_nonpoly.ma_model_mode
2 'ADENOSINE-5-TRIPHOSPHATE' ATP explicit
#
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
#
loop_
_ma_data.id
_ma_data.name
_ma_data.content_type
1 'Target complex' target
2 'Protein-ligand distance' 'spatial restraints'
#
loop_
_ma_target_entity.entity_id
_ma_target_entity.data_id
_ma_target_entity.origin
1 1 designed
2 1 'reference database'
#
loop_
_ma_target_entity_instance.asym_id
_ma_target_entity_instance.entity_id
A 1
B 2
#
loop_
_ma_restraints.restraint_id
_ma_restraints.data_id
_ma_restraints.name
_ma_restraints.restraint_type
_ma_restraints.details
1 2 'SER OG to ATP PG' 'distance restraint' 'Catalytic distance'
#
loop_
_ma_feature_list.feature_id
_ma_feature_list.feature_type
_ma_feature_list.entity_type
_ma_feature_list.details
1 atom polymer 'SER OG'
2 atom non-polymer 'ATP PG'
#
loop_
_ma_poly_atom_feature.ordinal_id
_ma_poly_atom_feature.feature_id
_ma_poly_atom_feature.entity_id
_ma_poly_atom_feature.asym_id
_ma_poly_atom_feature.seq_id
_ma_poly_atom_feature.comp_id
_ma_poly_atom_feature.atom_id
1 1 1 A 1 SER OG
#
loop_
_ma_non_poly_atom_feature.ordinal_id
_ma_non_poly_atom_feature.feature_id
_ma_non_poly_atom_feature.entity_id
_ma_non_poly_atom_feature.asym_id
_ma_non_poly_atom_feature.comp_id
_ma_non_poly_atom_feature.atom_id
1 2 2 B ATP PG
#
loop_
_ma_design_condition.id
_ma_design_condition.type
_ma_design_condition.data_id
_ma_design_condition.restraint_id
_ma_design_condition.enforcement
1 distance . 1 hard
#
loop_
_ma_design_pair_restraint.ordinal_id
_ma_design_pair_restraint.condition_id
_ma_design_pair_restraint.feature_id_1
_ma_design_pair_restraint.feature_id_2
_ma_design_pair_restraint.distance_lower_limit
_ma_design_pair_restraint.distance_upper_limit
1 1 1 2 2.5 3.5
#
"""
    valid_path = _write_cif(tmp_path, "unplaced_ligand.cif", unplaced_ligand)
    validate_entry(valid_path, full, companion, profile="companion")

    # Bad atom name not in _chem_comp_atom for ATP.
    bad_atom = unplaced_ligand.replace("1 2 2 B ATP PG", "1 2 2 B ATP NOPE")
    bad_atom_path = _write_cif(tmp_path, "bad_ligand_atom.cif", bad_atom)
    _expect_raises(
        (ihm.dictionary.ValidatorError, ValidationError),
        validate_entry,
        bad_atom_path,
        full,
        companion,
        profile="companion",
    )

    # Polymer entity passed to ma_non_poly_atom_feature must fail.
    bad_entity = unplaced_ligand.replace("1 2 2 B ATP PG", "1 2 1 A ATP PG")
    bad_entity_path = _write_cif(tmp_path, "bad_ligand_entity.cif", bad_entity)
    _expect_raises(
        (ihm.dictionary.ValidatorError, ValidationError),
        validate_entry,
        bad_entity_path,
        full,
        companion,
        profile="companion",
    )

    # Wrong entity_id for asym B must fail.
    bad_asym = unplaced_ligand.replace(
        "2 'ADENOSINE-5-TRIPHOSPHATE' ATP explicit\n",
        "2 'ADENOSINE-5-TRIPHOSPHATE' ATP explicit\n3 'MAGNESIUM ION' MG explicit\n",
    ).replace(
        "2 non-polymer syn\n",
        "2 non-polymer syn\n3 non-polymer syn\n",
    ).replace(
        "ATP non-polymer\n",
        "ATP non-polymer\nMG non-polymer\n",
    ).replace(
        "1 2 2 B ATP PG",
        "1 2 3 B MG PG",
    )
    bad_asym_path = _write_cif(tmp_path, "bad_ligand_asym.cif", bad_asym)
    _expect_raises(
        ValidationError,
        validate_entry,
        bad_asym_path,
        full,
        companion,
        profile="companion",
        match="belongs to entity '2'",
    )


def test_negative_fixture_expectations_missing_refold_and_helical_sign(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries

    # 1. Missing refold score (model 2) still passes validate_entry, fails fixture check.
    base4 = _read_example("profile4_design_refold.cif")
    missing_refold = base4.replace("2 2 1 2 1 1\n", "")
    path4 = _write_cif(tmp_path, "profile4_missing_refold.cif", missing_refold)
    block4 = validate_entry(path4, full, companion)
    _expect_raises(
        ValidationError,
        validate_fixture_expectations,
        path4,
        block4,
        match="design and refold",
    )

    # 2. Wrong helical sign (-90 instead of +90) fails fixture check.
    base6 = _read_example("profile6_helical.cif")
    wrong_sign = base6.replace(
        "1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 -90 2 1 no 4"
    ).replace(
        "helix 1 90 2 1 no 4", "helix 1 -90 2 1 no 4"
    )
    path6 = _write_cif(tmp_path, "profile6_wrong_sign.cif", wrong_sign)
    block6 = validate_entry(path6, full, companion)
    _expect_raises(
        ValidationError,
        validate_fixture_expectations,
        path6,
        block6,
        match="+90 deg",
    )

    # 3. Wrong helical operator handedness (matrix signs flipped while metadata stays +90).
    wrong_matrix = base6.replace(
        "2 'helical symmetry operation' 0.0 -1.0 0 1.0 0.0 0 0 0 1 0 0 2",
        "2 'helical symmetry operation' 0.0 1.0 0 -1.0 0.0 0 0 0 1 0 0 2",
    ).replace(
        "4 'helical symmetry operation' -0.0 1.0 0 -1.0 -0.0 0 0 0 1 0 0 6",
        "4 'helical symmetry operation' 0.0 -1.0 0 1.0 0.0 0 0 0 1 0 0 6",
    )
    path6_mat = _write_cif(tmp_path, "profile6_wrong_matrix.cif", wrong_matrix)
    block6_mat = validate_entry(path6_mat, full, companion)
    _expect_raises(
        ValidationError,
        validate_fixture_expectations,
        path6_mat,
        block6_mat,
        match="expected 4 chains at",
    )


def test_negative_d2_with_only_two_ops_and_negative_seq_num(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries

    bad_d2 = _point_group_cif(
        "d2_bad",
        "D",
        2,
        _D2_MATRICES[:2],
        oper_expression="(1-2)",
    )
    path_d2 = _write_cif(tmp_path, "d2_two_ops.cif", bad_d2)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_d2,
        full,
        companion,
        match="expected 4 symmetry operations",
    )

    neg_seq = _read_example("profile3_sequence_only.cif").replace(
        "1 7 LEU", "1 -1 LEU"
    )
    path_seq = _write_cif(tmp_path, "neg_seq_num.cif", neg_seq)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_seq,
        full,
        companion,
        match="num must be >= 1",
    )


def test_positive_hydrogen_atom_and_other_enforcement(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries
    # Valid CCD hydrogen atom names (e.g. SER HG) must pass without _chem_comp_atom,
    # and enforcement='other' must validate against the dictionary.
    base = _read_example("profile1_design_spec.cif")
    with_h = base.replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER HG").replace(
        "2 coordinate . 1 soft", "2 coordinate . 1 other"
    )
    path = _write_cif(tmp_path, "ser_hg_and_other_enforcement.cif", with_h)
    validate_entry(path, full, companion)


def test_negative_symmetry_group_and_helical_hardening(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries

    # 1. Improper reflection matrix (det = -1) must be rejected.
    improper_d2 = _D2_MATRICES[:3] + [
        ("point symmetry operation", [[-1, 0, 0], [0, -1, 0], [0, 0, -1]])
    ]
    path_ref = _write_cif(
        tmp_path,
        "d2_reflection.cif",
        _point_group_cif("d2_ref", "D", 2, improper_d2, oper_expression="(1-4)"),
    )
    _expect_raises(
        ValidationError,
        validate_entry,
        path_ref,
        full,
        companion,
        match="must be proper",
    )

    # 2. Duplicate identical operators masquerading as 4 distinct ops must fail.
    dup_d2 = [
        ("identity operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        ("point symmetry operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
        ("point symmetry operation", [[1, 0, 0], [0, -1, 0], [0, 0, -1]]),
        ("point symmetry operation", [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]),
    ]
    path_dup = _write_cif(
        tmp_path,
        "d2_dup_ops.cif",
        _point_group_cif("d2_dup", "D", 2, dup_d2, oper_expression="(1-4)"),
    )
    _expect_raises(
        ValidationError,
        validate_entry,
        path_dup,
        full,
        companion,
        match="3 distinct ops",
    )

    # 3. Four distinct proper rotations that are NOT closed under composition must fail.
    non_closed_d2 = _D2_MATRICES[:3] + [
        ("point symmetry operation", [[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    ]
    path_nc = _write_cif(
        tmp_path,
        "d2_non_closed.cif",
        _point_group_cif("d2_nc", "D", 2, non_closed_d2, oper_expression="(1-4)"),
    )
    _expect_raises(
        ValidationError,
        validate_entry,
        path_nc,
        full,
        companion,
        match="closed proper point group",
    )

    # 4. Deposited assembly_gen omitting the symmetry reference chain must fail.
    disjoint = _read_example("profile5_cyclic.cif").replace(
        "1 '1' A,B,C,D,L\n1 '3' A,B\n",
        "1 '1' L\n",
    )
    path_disjoint = _write_cif(tmp_path, "c3_disjoint_asm.cif", disjoint)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_disjoint,
        full,
        companion,
        match="no assembly references repeating unit chains",
    )

    # 5. Helical symmetry missing rotation_per_n_subunits must fail.
    helical_no_rot = _read_example("profile6_helical.cif").replace(
        "1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 . 2 1 no 4"
    )
    path_h = _write_cif(tmp_path, "helix_missing_rot.cif", helical_no_rot)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_h,
        full,
        companion,
        match="rotation_per_n_subunits is required for H",
    )


def test_negative_sequence_missing_comp_id_and_unknown_condition_id(
    dictionaries, tmp_path: Path
) -> None:
    full, companion, _ = dictionaries

    # Missing comp_id on a 'sequence' condition must fail.
    missing_comp = _read_example("profile1_design_spec.cif").replace(
        "1 1 1 SER", "1 1 1 ."
    )
    path_comp = _write_cif(tmp_path, "seq_missing_comp.cif", missing_comp)
    _expect_raises(
        ValidationError,
        validate_entry,
        path_comp,
        full,
        companion,
        match="sequence requires comp_id",
    )

    # Direct semantic validation with an unknown condition_id must raise
    # ValidationError rather than raw KeyError.
    import gemmi
    from validate import _tables_from_block, _validate_block_semantics

    bad_cid = _read_example("profile1_design_spec.cif").replace(
        "1 1 1 SER", "1 999 1 SER"
    )
    block = gemmi.cif.read_string(bad_cid)[0]
    _expect_raises(
        ValidationError,
        _validate_block_semantics,
        block,
        _tables_from_block(block),
        match="unknown condition_id '999'",
    )


# ---------------------------------------------------------------------------
# Pytest fixture and standalone CLI entrypoint
# ---------------------------------------------------------------------------

if pytest is not None:

    @pytest.fixture(scope="module")
    def dictionaries():
        dict_env = os.environ.get("MODELCIF_DICT") or os.environ.get(
            "MODELCIF_MA_DIC"
        )
        if not dict_env:
            pytest.skip(
                "Set MODELCIF_DICT=/path/to/mmcif_ma.dic to run dictionary validation tests"
            )
        return _load_dictionaries(dict_env)


_ALL_TESTS = [
    test_worked_examples_pass,
    test_validate_has_no_asserts_and_works_under_python_O,
    test_profile_detection_independent_of_filename,
    test_positive_d2_symmetry_with_unrelated_operator,
    test_positive_t_symmetry_without_circular_symmetry,
    test_positive_and_negative_other_condition_type,
    test_positive_covalent_bond_pair_restraint,
    test_positive_ma_poly_residue_feature,
    test_positive_multiblock_entry,
    test_positive_unplaced_c3_entity_instance_companion,
    test_positive_and_negative_non_poly_atom_feature,
    test_positive_hydrogen_atom_and_other_enforcement,
    test_negative_duplicate_metric_link_tuple,
    test_negative_helical_zero_divisor,
    test_negative_coordinate_restraint_on_residue_feature,
    test_negative_invalid_chemical_atom_in_poly_atom_feature,
    test_negative_coordinate_source_outside_template_mapping,
    test_negative_partial_cyclic_assembly_missing_copy,
    test_negative_split_probability_sum_exceeds_one,
    test_negative_fixture_expectations_missing_refold_and_helical_sign,
    test_negative_d2_with_only_two_ops_and_negative_seq_num,
    test_negative_symmetry_group_and_helical_hardening,
    test_negative_sequence_missing_comp_id_and_unknown_condition_id,
]


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: python test_validate.py <path/to/mmcif_ma.dic>")
    dicts = _load_dictionaries(args[0])
    with tempfile.TemporaryDirectory() as tmpdir:
        base_tmp = Path(tmpdir)
        for test_fn in _ALL_TESTS:
            case_dir = base_tmp / test_fn.__name__
            case_dir.mkdir()
            test_fn(dicts, case_dir)
            print("PASS", test_fn.__name__)
    print(f"ALL {len(_ALL_TESTS)} TESTS PASSED")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
