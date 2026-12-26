"""Regression tests for ModelCIF design annotation validation.

Runnable directly (``python test_validate.py <path/to/mmcif_ma.dic>``)
or via pytest (``MODELCIF_DICT=<path/to/mmcif_ma.dic> pytest test_validate.py``).
"""

from __future__ import annotations

import ast
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import gemmi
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
    _tables_from_block,
    _validate_block_semantics,
    companion_dictionary,
    validate_entry,
    validate_fixture_expectations,
)

EXAMPLES = sorted(HERE.glob("profile*.cif"))

_D2_MATRICES = [
    ("identity operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    ("point symmetry operation", [[1, 0, 0], [0, -1, 0], [0, 0, -1]]),
    ("point symmetry operation", [[-1, 0, 0], [0, 1, 0], [0, 0, -1]]),
    ("point symmetry operation", [[-1, 0, 0], [0, -1, 0], [0, 0, 1]]),
]

_T_MATRICES = _D2_MATRICES + [
    ("point symmetry operation", [[0, 1, 0], [0, 0, 1], [1, 0, 0]]),
    ("point symmetry operation", [[0, 1, 0], [0, 0, -1], [-1, 0, 0]]),
    ("point symmetry operation", [[0, -1, 0], [0, 0, 1], [-1, 0, 0]]),
    ("point symmetry operation", [[0, -1, 0], [0, 0, -1], [1, 0, 0]]),
    ("point symmetry operation", [[0, 0, 1], [1, 0, 0], [0, 1, 0]]),
    ("point symmetry operation", [[0, 0, 1], [-1, 0, 0], [0, -1, 0]]),
    ("point symmetry operation", [[0, 0, -1], [1, 0, 0], [0, -1, 0]]),
    ("point symmetry operation", [[0, 0, -1], [-1, 0, 0], [0, 1, 0]]),
]


def _load_dictionaries(dict_path: str | Path) -> tuple[ihm.dictionary.Dictionary, ihm.dictionary.Dictionary, Path]:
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


def _expect_raises(exc_types, fn, *args, match: str | None = None, **kwargs) -> BaseException:
    try:
        fn(*args, **kwargs)
    except exc_types as exc:
        if match is not None and match.lower() not in str(exc).lower():
            raise AssertionError(f"Expected error matching {match!r}, got: {exc}") from exc
        return exc
    raise AssertionError(f"Expected {exc_types} to be raised, but call succeeded")


def _oper_rows(matrices: list[tuple[str, list[list[float]]]]) -> str:
    cols = (
        ["id", "type"]
        + [f"matrix[{i}][{j}]" for i in (1, 2, 3) for j in (1, 2, 3)]
        + ["vector[1]", "vector[2]", "vector[3]"]
    )
    lines = ["loop_"] + [f"_pdbx_struct_oper_list.{c}" for c in cols]
    for idx, (op_type, mat) in enumerate(matrices, start=1):
        flat = " ".join(str(v) for row in mat for v in row)
        lines.append(f"{idx} '{op_type}' {flat} 0 0 0")
    return "\n".join(lines)


def _minimal_cif(entry_id: str, title: str, body: str) -> str:
    return (
        f"data_{entry_id}\n"
        f"_entry.id {entry_id}\n"
        f"_struct.entry_id {entry_id}\n"
        f"_struct.title '{title}'\n"
        f"_struct.pdbx_structure_determination_methodology computational\n"
        f"#\n{body.strip()}\n#\n"
    )


def _point_group_cif(
    entry_id: str,
    symbol: str,
    circular_symmetry: int | None,
    matrices: list[tuple[str, list[list[float]]]],
    *,
    oper_expression: str,
    extra_oper_line: str = "",
) -> str:
    sym_cols = ["ordinal_id", "condition_id", "feature_id", "symbol"]
    sym_vals = ["1", "1", "1", symbol]
    if circular_symmetry is not None:
        sym_cols.append("circular_symmetry")
        sym_vals.append(str(circular_symmetry))
    oper_block = _oper_rows(matrices) + (f"\n{extra_oper_line}" if extra_oper_line else "")
    sym_hdr = "\n".join(f"_ma_design_symmetry.{c}" for c in sym_cols)
    return _minimal_cif(
        entry_id,
        f"Point group test {symbol}",
        f"""loop_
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
{sym_hdr}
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
{oper_block}""",
    )


def test_worked_examples_pass(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    if len(EXAMPLES) != 7:
        raise AssertionError(f"Expected 7 examples, found {len(EXAMPLES)}")
    for path in EXAMPLES:
        validate_fixture_expectations(path, validate_entry(path, full, companion))


def test_validate_has_no_asserts_and_works_under_python_O(dictionaries, tmp_path: Path) -> None:
    _, _, dict_path = dictionaries
    tree = ast.parse((HERE / "validate.py").read_text())
    if any(isinstance(n, ast.Assert) for n in ast.walk(tree)):
        raise AssertionError("validate.py must not contain assert statements")

    proc = subprocess.run([sys.executable, "-O", str(HERE / "validate.py"), str(dict_path)], capture_output=True, text=True)
    if proc.returncode != 0 or len([l for l in proc.stdout.splitlines() if l.startswith("PASS ")]) != 7:
        raise AssertionError(f"python -O validate.py failed (rc={proc.returncode}):\n{proc.stdout}\n{proc.stderr}")

    bad = _write_cif(tmp_path, "bad_atom_opt.cif", _read_example("profile1_design_spec.cif").replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER BAD"))
    code = (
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
    neg = subprocess.run([sys.executable, "-O", "-c", code], capture_output=True, text=True)
    if neg.returncode != 0:
        raise AssertionError(f"ValidationError not raised under python -O:\n{neg.stdout}\n{neg.stderr}")


def test_profile_detection_independent_of_filename(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    comp_copy = _write_cif(tmp_path, "arbitrary_input.cif", _read_example("profile1_design_spec.cif"))
    validate_entry(comp_copy, full, companion, profile="auto")
    validate_entry(comp_copy, full, companion, profile="companion")
    _expect_raises(ihm.dictionary.ValidatorError, validate_entry, comp_copy, full, companion, profile="full")

    full_copy = _write_cif(tmp_path, "arbitrary_model.cif", _read_example("profile4_design_refold.cif"))
    validate_entry(full_copy, full, companion, profile="auto")
    validate_entry(full_copy, full, companion, profile="full")
    _expect_raises(ValidationError, validate_entry, full_copy, full, companion, profile="companion")


def test_positive_d2_symmetry_with_unrelated_operator(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    text = _point_group_cif(
        "d2_test", "D", 2, _D2_MATRICES, oper_expression="(1-4)",
        extra_oper_line="99 'transform to point frame' 1 0 0 0 1 0 0 0 1 10 0 0",
    )
    validate_entry(_write_cif(tmp_path, "d2_valid.cif", text), full, companion)


def test_positive_t_symmetry_without_circular_symmetry(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    validate_entry(_write_cif(tmp_path, "t_valid.cif", _point_group_cif("t_test", "T", None, _T_MATRICES, oper_expression="(1-12)")), full, companion)


def test_positive_and_negative_other_condition_type(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    base = _read_example("profile2_vhh_cdr_adherence.cif")
    old_cond = (
        "loop_\n_ma_design_condition.id\n_ma_design_condition.type\n_ma_design_condition.data_id\n"
        "_ma_design_condition.restraint_id\n_ma_design_condition.enforcement\n"
        "1 coordinate_source 3 . hard\n2 secondary_structure 2 . soft\n3 expandable_segment 2 . hard\n"
        "4 internal_coordinate . 1 soft\n5 hotspot 1 . guidance"
    )
    new_cond = (
        "loop_\n_ma_design_condition.id\n_ma_design_condition.type\n_ma_design_condition.type_other_details\n"
        "_ma_design_condition.data_id\n_ma_design_condition.restraint_id\n_ma_design_condition.enforcement\n"
        "1 coordinate_source . 3 . hard\n2 secondary_structure . 2 . soft\n3 expandable_segment . 2 . hard\n"
        "4 internal_coordinate . . 1 soft\n5 hotspot . 1 . guidance\n6 other atomize 1 . hard"
    )
    with_other = base.replace(old_cond, new_cond).replace("4 5 6 . YES . .\n", "4 5 6 . YES . .\n5 6 5 . YES . .\n")
    validate_entry(_write_cif(tmp_path, "other_atomize.cif", with_other), full, companion)
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "other_missing.cif", with_other.replace("6 other atomize 1 . hard", "6 other . 1 . hard")), full, companion, match="type_other_details is required")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "other_extra.cif", with_other.replace("5 hotspot . 1 . guidance", "5 hotspot unexpected_detail 1 . guidance")), full, companion, match="type_other_details is only allowed")


def test_positive_covalent_bond_pair_restraint(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    cov = _read_example("profile4_design_refold.cif").replace("1 distance . 1 hard", "1 covalent_bond . 1 hard").replace(
        "_ma_design_pair_restraint.distance_lower_limit\n_ma_design_pair_restraint.distance_upper_limit\n1 1 1 2 4 6",
        "_ma_design_pair_restraint.value\n1 1 1 2 SINGLE",
    )
    validate_entry(_write_cif(tmp_path, "covalent_bond_pair.cif", cov), full, companion)


def test_positive_ma_poly_residue_feature(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    replaced = _read_example("profile2_vhh_cdr_adherence.cif").replace("3 3 2 H 3 3\n", "").replace(
        "#\nloop_\n_ma_atom_feature.ordinal_id",
        "#\nloop_\n_ma_poly_residue_feature.ordinal_id\n_ma_poly_residue_feature.feature_id\n"
        "_ma_poly_residue_feature.label_asym_id\n_ma_poly_residue_feature.label_seq_id\n"
        "_ma_poly_residue_feature.label_comp_id\n1 3 H 3 UNK\n#\nloop_\n_ma_atom_feature.ordinal_id",
    )
    validate_entry(_write_cif(tmp_path, "poly_residue_feature.cif", replaced), full, companion)


def test_positive_multiblock_entry(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    b1 = _read_example("profile4_design_refold.cif")
    b2 = b1.replace("data_design_refold", "data_design_refold_frame_1").replace("_entry.id design_refold", "_entry.id design_refold_frame_1")
    validate_entry(_write_cif(tmp_path, "multiblock.cif", b1 + "\n" + b2), full, companion)


def test_positive_unplaced_c3_entity_instance_companion(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    text = _minimal_cif(
        "unplaced_c3",
        "Unplaced C3 symmetry request without atom_site",
        """loop_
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
1 1 1 C 3""",
    )
    validate_entry(_write_cif(tmp_path, "unplaced_c3.cif", text), full, companion, profile="companion")


def test_positive_and_negative_non_poly_atom_feature(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    unplaced_ligand = _minimal_cif(
        "unplaced_ligand",
        "Unplaced polymer and non-polymer ligand restraint",
        """loop_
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
1 1 1 2 2.5 3.5""",
    )
    validate_entry(_write_cif(tmp_path, "unplaced_ligand.cif", unplaced_ligand), full, companion, profile="companion")
    _expect_raises((ihm.dictionary.ValidatorError, ValidationError), validate_entry, _write_cif(tmp_path, "bad_ligand_atom.cif", unplaced_ligand.replace("1 2 2 B ATP PG", "1 2 2 B ATP NOPE")), full, companion, profile="companion")
    _expect_raises((ihm.dictionary.ValidatorError, ValidationError), validate_entry, _write_cif(tmp_path, "bad_ligand_entity.cif", unplaced_ligand.replace("1 2 2 B ATP PG", "1 2 1 A ATP PG")), full, companion, profile="companion")
    bad_asym = (
        unplaced_ligand
        .replace("2 'ADENOSINE-5-TRIPHOSPHATE' ATP explicit\n", "2 'ADENOSINE-5-TRIPHOSPHATE' ATP explicit\n3 'MAGNESIUM ION' MG explicit\n")
        .replace("2 non-polymer syn\n", "2 non-polymer syn\n3 non-polymer syn\n")
        .replace("ATP non-polymer\n", "ATP non-polymer\nMG non-polymer\n")
        .replace("1 2 2 B ATP PG", "1 2 3 B MG PG")
    )
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "bad_ligand_asym.cif", bad_asym), full, companion, profile="companion", match="belongs to entity '2'")


def test_positive_hydrogen_atom_and_other_enforcement(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    with_h = _read_example("profile1_design_spec.cif").replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER HG").replace("2 coordinate . 1 soft", "2 coordinate . 1 other")
    validate_entry(_write_cif(tmp_path, "ser_hg_and_other_enforcement.cif", with_h), full, companion)


def test_negative_duplicate_metric_link_tuple(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    dup = _read_example("profile4_design_refold.cif").replace("1 1 1 violation\n", "1 1 1 violation\n2 1 1 violation\n")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "dup_metric_link.cif", dup), full, companion, match="duplicate (metric_id, condition_id, relation_type)")


def test_negative_helical_zero_divisor(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    bad = _read_example("profile6_helical.cif").replace("1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 90 2 0 no 4")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "helical_zero_divisor.cif", bad), full, companion, match="n_subunits_divisor")


def test_negative_coordinate_restraint_on_residue_feature(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    bad = _read_example("profile1_design_spec.cif").replace("1 2 2 0 0 0 .", "1 2 1 0 0 0 .")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "coord_on_residue.cif", bad), full, companion, match="feature_type 'residue' is not allowed")


def test_negative_invalid_chemical_atom_in_poly_atom_feature(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    bad = _read_example("profile1_design_spec.cif").replace("2 3 1 A 1 SER OG", "2 3 1 A 1 SER BAD")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "bad_ser_atom.cif", bad), full, companion, match="not a valid atom for comp_id 'SER'")


def test_negative_coordinate_source_outside_template_mapping(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    bad = _read_example("profile2_vhh_cdr_adherence.cif").replace("1 1 1 1 . . .", "1 1 2 1 . . .")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "bad_coord_source.cif", bad), full, companion, match="lie outside template_mapping_id=1")


def test_negative_partial_cyclic_assembly_missing_copy(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    bad = _read_example("profile5_cyclic.cif").replace("1 '3' A,B\n", "")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "c3_missing_copy.cif", bad), full, companion, match="expected 3 symmetry operations")


def test_negative_split_probability_sum_exceeds_one(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    split = (
        _read_example("profile3_sequence_only.cif")
        .replace("1 sequence_probability 1 . soft\n", "1 sequence_probability 1 . soft\n2 sequence_probability 1 . soft\n")
        .replace("1 1 1 MET 0.8\n2 1 1 LEU 0\n", "1 1 1 MET 0.9\n2 2 1 ALA 0.8\n")
    )
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "split_prob.cif", split), full, companion, match="exceeds 1.0")


def test_negative_fixture_expectations_missing_refold_and_helical_sign(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    p4 = _write_cif(tmp_path, "profile4_missing_refold.cif", _read_example("profile4_design_refold.cif").replace("2 2 1 2 1 1\n", ""))
    _expect_raises(ValidationError, validate_fixture_expectations, p4, validate_entry(p4, full, companion), match="design and refold")

    base6 = _read_example("profile6_helical.cif")
    p6 = _write_cif(tmp_path, "profile6_wrong_sign.cif", base6.replace("1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 -90 2 1 no 4").replace("helix 1 90 2 1 no 4", "helix 1 -90 2 1 no 4"))
    _expect_raises(ValidationError, validate_fixture_expectations, p6, validate_entry(p6, full, companion), match="+90 deg")

    wrong_mat = base6.replace("2 'helical symmetry operation' 0.0 -1.0 0 1.0 0.0 0 0 0 1 0 0 2", "2 'helical symmetry operation' 0.0 1.0 0 -1.0 0.0 0 0 0 1 0 0 2").replace(
        "4 'helical symmetry operation' -0.0 1.0 0 -1.0 -0.0 0 0 0 1 0 0 6", "4 'helical symmetry operation' 0.0 -1.0 0 1.0 0.0 0 0 0 1 0 0 6"
    )
    p6m = _write_cif(tmp_path, "profile6_wrong_matrix.cif", wrong_mat)
    _expect_raises(ValidationError, validate_fixture_expectations, p6m, validate_entry(p6m, full, companion), match="expected 4 chains at")


def test_negative_d2_with_only_two_ops_and_negative_seq_num(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "d2_two_ops.cif", _point_group_cif("d2_bad", "D", 2, _D2_MATRICES[:2], oper_expression="(1-2)")), full, companion, match="expected 4 symmetry operations")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "neg_seq_num.cif", _read_example("profile3_sequence_only.cif").replace("1 7 LEU", "1 -1 LEU")), full, companion, match="num must be >= 1")


def test_negative_symmetry_group_and_helical_hardening(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    improper_d2 = _D2_MATRICES[:3] + [("point symmetry operation", [[-1, 0, 0], [0, -1, 0], [0, 0, -1]])]
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "d2_ref.cif", _point_group_cif("d2_ref", "D", 2, improper_d2, oper_expression="(1-4)")), full, companion, match="must be proper")

    dup_d2 = [("identity operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), ("point symmetry operation", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), _D2_MATRICES[1], _D2_MATRICES[2]]
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "d2_dup.cif", _point_group_cif("d2_dup", "D", 2, dup_d2, oper_expression="(1-4)")), full, companion, match="3 distinct ops")

    non_closed_d2 = _D2_MATRICES[:3] + [("point symmetry operation", [[0, -1, 0], [1, 0, 0], [0, 0, 1]])]
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "d2_nc.cif", _point_group_cif("d2_nc", "D", 2, non_closed_d2, oper_expression="(1-4)")), full, companion, match="closed proper point group")

    disjoint = _read_example("profile5_cyclic.cif").replace("1 '1' A,B,C,D,L\n1 '3' A,B\n", "1 '1' L\n")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "c3_disjoint.cif", disjoint), full, companion, match="no assembly references repeating unit chains")

    no_rot = _read_example("profile6_helical.cif").replace("1 1 1 H 1 90 2 1 no 4", "1 1 1 H 1 . 2 1 no 4")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "helix_no_rot.cif", no_rot), full, companion, match="rotation_per_n_subunits is required for H")


def test_negative_sequence_missing_comp_id_and_unknown_condition_id(dictionaries, tmp_path: Path) -> None:
    full, companion, _ = dictionaries
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "seq_missing_comp.cif", _read_example("profile1_design_spec.cif").replace("1 1 1 SER", "1 1 1 .")), full, companion, match="sequence requires comp_id")

    block = gemmi.cif.read_string(_read_example("profile1_design_spec.cif").replace("1 1 1 SER", "1 999 1 SER"))[0]
    _expect_raises(ValidationError, _validate_block_semantics, block, _tables_from_block(block), match="unknown condition_id '999'")


def test_future_proofing_additions(dictionaries, tmp_path: Path) -> None:
    full, companion, dict_path = dictionaries
    base = _read_example("profile7_future_proofing.cif")
    validate_entry(_write_cif(tmp_path, "fp_ok.cif", base), full, companion, profile="companion")

    # Composite item-linked groups present in built dictionary for all 4 selector categories.
    dict_text = Path(dict_path).read_text()
    for prefix in (
        "ma_poly_residue_range_feature:struct_asym:1",
        "ma_poly_atom_feature:entity_poly_seq:2",
        "ma_non_poly_atom_feature:pdbx_entity_nonpoly:2",
        "ma_branched_atom_feature:pdbx_entity_branch_list:2",
        "ma_branched_atom_feature:chem_comp_atom:3",
    ):
        if prefix not in dict_text:
            raise AssertionError(f"Missing composite item-linked group {prefix!r} in {dict_path}")

    # Branched atom selector negatives: bad atom, bad monomer num (caught by dict), composite mismatch (caught by semantics), non-branched entity_type.
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_bad_atom.cif", base.replace("1 3 3 C 1 NAG C1", "1 3 3 C 1 NAG BAD")), full, companion, profile="companion", match="not a valid atom for comp_id 'NAG'")
    _expect_raises((ihm.dictionary.ValidatorError, ValidationError), validate_entry, _write_cif(tmp_path, "fp_bad_num.cif", base.replace("1 3 3 C 1 NAG C1", "1 3 3 C 9 NAG C1")), full, companion, profile="companion")
    comp_mismatch = (
        base.replace("NAG 'D-saccharide, beta linking'\n", "NAG 'D-saccharide, beta linking'\nMAN 'D-saccharide, alpha linking'\n")
        .replace("3 2 NAG n\n", "3 2 MAN n\n")
        .replace("1 3 3 C 1 NAG C1", "1 3 3 C 2 NAG C1")
    )
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_bad_monomer_tuple.cif", comp_mismatch), full, companion, profile="companion", match="not found in pdbx_entity_branch_list")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_bad_et.cif", base.replace("3 atom branched 'Glycan NAG 1 C1 and O4'", "3 atom polymer 'Glycan NAG 1 C1 and O4'")), full, companion, profile="companion", match="entity_type 'branched'")

    # segment_anchor_mode negatives: multi-residue anchor and non-expandable_segment condition.
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_multi_anchor.cif", base.replace("1 1 1 A 1 1", "1 1 1 A 1 2")), full, companion, profile="companion", match="single-residue anchor")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_bad_mode_type.cif", base.replace("2 4 4 YES . . .", "2 4 4 YES . . replace")), full, companion, profile="companion", match="only allowed for expandable_segment")

    # Negative weight and negative tolerance rejected.
    _expect_raises((ihm.dictionary.ValidatorError, ValidationError), validate_entry, _write_cif(tmp_path, "fp_neg_weight.cif", base.replace("2 distance . 1 soft 2.5", "2 distance . 1 soft -1.0")), full, companion, profile="companion")
    _expect_raises((ihm.dictionary.ValidatorError, ValidationError), validate_entry, _write_cif(tmp_path, "fp_neg_tol.cif", base.replace("1 3 2 1.0 2.0 3.0 0.5", "1 3 2 1.0 2.0 3.0 -0.2")), full, companion, profile="companion")

    # distance_reduction rejected on covalent_bond.
    cov_bad = base.replace("2 distance . 1 soft 2.5", "2 covalent_bond . 1 hard .").replace("1 2 2 3 1.3 3.5 ANY minimum", "1 2 2 3 . . ANY minimum")
    _expect_raises(ValidationError, validate_entry, _write_cif(tmp_path, "fp_bad_red.cif", cov_bad), full, companion, profile="companion", match="distance_reduction is only valid for distance")


if pytest is not None:

    @pytest.fixture(scope="module")
    def dictionaries():
        dict_env = os.environ.get("MODELCIF_DICT") or os.environ.get("MODELCIF_MA_DIC")
        if not dict_env:
            pytest.skip("Set MODELCIF_DICT=/path/to/mmcif_ma.dic to run dictionary validation tests")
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
    test_future_proofing_additions,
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
