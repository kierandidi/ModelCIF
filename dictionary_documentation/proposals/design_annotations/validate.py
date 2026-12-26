"""Validate ModelCIF design annotation entries and worked examples."""

from __future__ import annotations

import copy
import itertools
import math
import re
import sys
from collections.abc import Mapping, Set as AbstractSet
from pathlib import Path

import gemmi
import ihm.dictionary

__all__ = [
    "ValidationError",
    "companion_dictionary",
    "validate_entry",
    "validate_fixture_expectations",
]


class ValidationError(ValueError):
    """Raised when a ModelCIF design entry violates profile or semantic rules."""


_POSITION_CONDITION_TYPES = frozenset({"coordinate", "internal_coordinate", "centroid"})
_PAIR_CONDITION_TYPES = frozenset({"distance", "covalent_bond", "base_pair", "hbond_pair"})
_RESTRAINT_CONDITION_TYPES = _POSITION_CONDITION_TYPES | _PAIR_CONDITION_TYPES

_RES = frozenset({"residue"})
_ATOM = frozenset({"atom"})
_ATOM_RES = frozenset({"atom", "residue"})
_INST = frozenset({"entity instance"})
_ANY = frozenset({"atom", "residue", "entity instance"})

_ALLOWED_FEATURE_TYPES: dict[str, frozenset[str]] = {
    **dict.fromkeys(
        (
            "sequence", "sequence_allow", "sequence_disallow", "sequence_probability",
            "n_terminus", "c_terminus", "five_prime_end", "three_prime_end",
            "secondary_structure", "na_secondary_structure",
            "expandable_segment", "coordinate_source", "base_pair",
        ),
        _RES,
    ),
    **dict.fromkeys(
        (
            "hotspot", "hbond_role", "pi_stacking", "pi_cation", "salt_bridge",
            "hydrophobic", "metal_coordination", "covalent_bond", "hbond_pair",
        ),
        _ATOM_RES,
    ),
    "coordinate": _ATOM,
    "internal_coordinate": _ATOM,
    "centroid": _ANY,
    "distance": _ANY,
    "symmetry": _INST,
    "other": _ANY,
}

# Standard wwPDB CCD atom sets (heavy atoms and hydrogens) used when
# _chem_comp_atom and ccd_atoms are absent.
_AA_BB = frozenset("N CA C O OXT H H2 HXT".split())
_RNA_BB = frozenset(
    "P OP1 OP2 OP3 O5' C5' C4' O4' C3' O3' C2' O2' C1' "
    "H1' H2' H3' H4' H5' H5'' HO2' HO3' HOP2 HOP3".split()
)
_DNA_BB = (_RNA_BB - {"O2'", "HO2'"}) | {"H2''"}
_BASES = {
    "A": frozenset("N9 C8 N7 C5 C6 N6 N1 C2 N3 C4 H2 H61 H62 H8".split()),
    "G": frozenset("N9 C8 N7 C5 C6 O6 N1 C2 N2 N3 C4 H1 H21 H22 H8".split()),
    "I": frozenset("N9 C8 N7 C5 C6 O6 N1 C2 N3 C4 H1 H2 H8".split()),
    "C": frozenset("N1 C2 O2 N3 C4 N4 C5 C6 H41 H42 H5 H6".split()),
    "U": frozenset("N1 C2 O2 N3 C4 O4 C5 C6 H3 H5 H6".split()),
    "T": frozenset("N1 C2 O2 N3 C4 O4 C5 C6 C7 H3 H6 H71 H72 H73".split()),
}
_AA_SIDECHAINS = {
    "GLY": "HA2 HA3",
    "ALA": "CB HA HB1 HB2 HB3",
    "VAL": "CB CG1 CG2 HA HB HG11 HG12 HG13 HG21 HG22 HG23",
    "LEU": "CB CG CD1 CD2 HA HB2 HB3 HG HD11 HD12 HD13 HD21 HD22 HD23",
    "ILE": "CB CG1 CG2 CD1 HA HB HG12 HG13 HG21 HG22 HG23 HD11 HD12 HD13",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ HA HB2 HB3 HD1 HD2 HE1 HE2 HZ",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH HA HB2 HB3 HD1 HD2 HE1 HE2 HH",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2 HA HB2 HB3 HD1 HE1 HE3 HZ2 HZ3 HH2",
    "SER": "CB OG HA HB2 HB3 HG",
    "THR": "CB OG1 CG2 HA HB HG1 HG21 HG22 HG23",
    "CYS": "CB SG HA HB2 HB3 HG",
    "SEC": "CB SE HA HB2 HB3 HE",
    "MET": "CB CG SD CE HA HB2 HB3 HG2 HG3 HE1 HE2 HE3",
    "MSE": "CB CG SE CE HA HB2 HB3 HG2 HG3 HE1 HE2 HE3",
    "ASN": "CB CG OD1 ND2 HA HB2 HB3 HD21 HD22",
    "GLN": "CB CG CD OE1 NE2 HA HB2 HB3 HG2 HG3 HE21 HE22",
    "ASP": "CB CG OD1 OD2 HA HB2 HB3 HD2",
    "GLU": "CB CG CD OE1 OE2 HA HB2 HB3 HG2 HG3 HE2",
    "LYS": "CB CG CD CE NZ HA HB2 HB3 HG2 HG3 HD2 HD3 HE2 HE3 HZ1 HZ2 HZ3",
    "ARG": "CB CG CD NE CZ NH1 NH2 HA HB2 HB3 HG2 HG3 HD2 HD3 HE HH11 HH12 HH21 HH22",
    "HIS": "CB CG ND1 CD2 CE1 NE2 HA HB2 HB3 HD1 HD2 HE1 HE2",
    "PYL": (
        "CB CG CD CE NZ C2 O2 CA2 N2 CD2 CE2 CG2 CB2 HA HA2 HB12 HB2 HB22 HB3 HB32 "
        "HD2 HD22 HD3 HD32 HE2 HE22 HE3 HG2 HG22 HG3 HZ"
    ),
    "UNK": "CB CG HA HB1 HB2 HG1 HG2 HG3",
}
_STANDARD_CCD_ATOMS: dict[str, frozenset[str]] = {
    **{k: _AA_BB | frozenset(v.split()) for k, v in _AA_SIDECHAINS.items()},
    "PRO": (_AA_BB - {"H2"}) | frozenset("CB CG CD HA HB2 HB3 HG2 HG3 HD2 HD3".split()),
    **{b: _RNA_BB | _BASES[b] for b in ("A", "G", "I", "C", "U")},
    **{f"D{b}": _DNA_BB | _BASES[b] for b in ("A", "G", "I", "C", "U", "T")},
    "ACE": frozenset("C O CH3 H H1 H2 H3".split()),
    "NME": frozenset("N C H1 H2 H3 HN1 HN2".split()),
    "NH2": frozenset("N HN1 HN2".split()),
}

_INT_RANGE_RE = re.compile(r"^(\d+)-(\d+)$")
_Transform = tuple[tuple[tuple[float, ...], ...], tuple[float, ...]]
_IDENTITY_TRANSFORM: _Transform = (
    ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    (0.0, 0.0, 0.0),
)
_OPER_MATRIX_KEYS = tuple(
    tuple(f"matrix[{i}][{j}]" for j in (1, 2, 3)) for i in (1, 2, 3)
)
_OPER_VECTOR_KEYS = ("vector[1]", "vector[2]", "vector[3]")


def _present(value: object) -> bool:
    return value is not None and not isinstance(value, bool) and value not in ("", ".", "?")


def _parse_int(value: object, context: str, *, min_val: int | None = None) -> int:
    if not _present(value):
        raise ValidationError(f"{context}: missing required integer value")
    try:
        parsed = int(str(value))
    except ValueError as exc:
        raise ValidationError(f"{context}: expected integer, got {value!r}") from exc
    if min_val is not None and parsed < min_val:
        raise ValidationError(f"{context}: must be >= {min_val}, got {parsed}")
    return parsed


def _parse_float(value: object, context: str, *, min_val: float | None = None) -> float:
    if not _present(value):
        raise ValidationError(f"{context}: missing required float value")
    try:
        parsed = float(str(value))
    except ValueError as exc:
        raise ValidationError(f"{context}: expected float, got {value!r}") from exc
    if not math.isfinite(parsed):
        raise ValidationError(f"{context}: expected finite float, got {value!r}")
    if min_val is not None and parsed < min_val:
        raise ValidationError(f"{context}: must be >= {min_val:g}, got {parsed}")
    return parsed


def _tables_from_block(block: gemmi.cif.Block) -> dict[str, dict[str, list]]:
    return {name[1:-1]: block.get_mmcif_category(name) for name in block.get_mmcif_category_names()}


def _rows(tables: Mapping[str, dict[str, list]], category: str) -> list[dict]:
    cols = tables.get(category)
    return [dict(zip(cols, row)) for row in zip(*cols.values())] if cols else []


def _parse_oper_expression(expr: str, context: str) -> tuple[set[str], set[tuple[str, ...]]]:
    text = str(expr).strip()
    if not text:
        raise ValidationError(f"{context}: empty oper_expression")
    if "(" in text or ")" in text:
        groups_raw = re.findall(r"\(([^()]+)\)", text)
        if not groups_raw or "".join(f"({g})" for g in groups_raw) != re.sub(r"\s+", "", text):
            raise ValidationError(f"{context}: malformed oper_expression {expr!r}")
    else:
        groups_raw = [text]

    groups: list[list[str]] = []
    referenced: set[str] = set()
    for grp in groups_raw:
        expanded: list[str] = []
        for token in (t.strip() for t in grp.split(",")):
            if not token:
                raise ValidationError(f"{context}: empty token in oper_expression {expr!r}")
            match = _INT_RANGE_RE.match(token)
            if match:
                start, stop = int(match.group(1)), int(match.group(2))
                if start > stop:
                    raise ValidationError(f"{context}: inverted range {token!r} in oper_expression {expr!r}")
                expanded.extend(str(i) for i in range(start, stop + 1))
            else:
                expanded.append(token)
        referenced.update(expanded)
        groups.append(expanded)
    return referenced, {tuple(c) for c in itertools.product(*groups)}


def _expected_symmetry_ops(request: Mapping[str, object]) -> int:
    cid, symbol = request["condition_id"], request["symbol"]
    ctx = f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r})"
    circ = _parse_int(request.get("circular_symmetry"), f"{ctx}.circular_symmetry", min_val=1) if _present(request.get("circular_symmetry")) else None
    if _present(request.get("n_subunits_divisor")):
        _parse_int(request.get("n_subunits_divisor"), f"{ctx}.n_subunits_divisor", min_val=1)
    n_ops = _parse_int(request.get("number_of_operations"), f"{ctx}.number_of_operations", min_val=1) if _present(request.get("number_of_operations")) else None
    for field in ("rotation_per_n_subunits", "rise_per_n_subunits"):
        if _present(request.get(field)):
            _parse_float(request.get(field), f"{ctx}.{field}")

    if symbol == "C":
        if circ is None:
            raise ValidationError(f"{ctx}: circular_symmetry is required for C")
        return circ
    if symbol == "D":
        if circ is None or circ < 2:
            raise ValidationError(f"{ctx}: circular_symmetry must be >= 2 for D, got {circ!r}")
        return 2 * circ
    if symbol in ("T", "O", "I"):
        return {"T": 12, "O": 24, "I": 60}[str(symbol)]
    if symbol == "H":
        if n_ops is None:
            raise ValidationError(f"{ctx}: number_of_operations is required for H")
        for field in ("rotation_per_n_subunits", "rise_per_n_subunits"):
            if not _present(request.get(field)):
                raise ValidationError(f"{ctx}: {field} is required for H")
        return n_ops
    raise ValidationError(f"{ctx}: unsupported symmetry symbol {symbol!r}")


def _parse_oper_transform(
    row: Mapping[str, object], context: str, *, tol: float = 1e-3
) -> _Transform | None:
    all_keys = [k for r in _OPER_MATRIX_KEYS for k in r] + list(_OPER_VECTOR_KEYS)
    present = [k for k in all_keys if _present(row.get(k))]
    if not present:
        return None
    if len(present) != len(all_keys):
        missing = [k for k in all_keys if not _present(row.get(k))]
        raise ValidationError(f"{context}: incomplete rigid operator missing {', '.join(missing)}")
    rot = tuple(tuple(_parse_float(row[k], f"{context}.{k}") for k in r) for r in _OPER_MATRIX_KEYS)
    vec = tuple(_parse_float(row[k], f"{context}.{k}") for k in _OPER_VECTOR_KEYS)
    for i in range(3):
        for j in range(3):
            dot = sum(rot[k][i] * rot[k][j] for k in range(3))
            if abs(dot - (1.0 if i == j else 0.0)) > tol:
                raise ValidationError(
                    f"{context}: rotation matrix is not orthonormal ((R^T R)[{i + 1}][{j + 1}]={dot:.6f})"
                )
    det = (
        rot[0][0] * (rot[1][1] * rot[2][2] - rot[1][2] * rot[2][1])
        - rot[0][1] * (rot[1][0] * rot[2][2] - rot[1][2] * rot[2][0])
        + rot[0][2] * (rot[1][0] * rot[2][1] - rot[1][1] * rot[2][0])
    )
    if abs(det - 1.0) > tol:
        raise ValidationError(f"{context}: rotation matrix must be proper (det=+1), got det={det:.6f}")
    return rot, vec


def _compose_transforms(a: _Transform, b: _Transform) -> _Transform:
    ra, ta = a
    rb, tb = b
    r = tuple(
        tuple(sum(ra[i][k] * rb[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )
    t = tuple(sum(ra[i][k] * tb[k] for k in range(3)) + ta[i] for i in range(3))
    return r, t


def _transforms_close(a: _Transform, b: _Transform, tol: float = 1e-3) -> bool:
    return all(abs(a[0][i][j] - b[0][i][j]) <= tol for i in range(3) for j in range(3)) and all(
        abs(a[1][i] - b[1][i]) <= tol for i in range(3)
    )


def _dedup_transforms(transforms: list[_Transform], tol: float = 1e-3) -> list[_Transform]:
    unique: list[_Transform] = []
    for tr in transforms:
        if not any(_transforms_close(tr, existing, tol) for existing in unique):
            unique.append(tr)
    return unique


def _is_closed_group(transforms: list[_Transform], tol: float = 1e-3) -> bool:
    return any(_transforms_close(tr, _IDENTITY_TRANSFORM, tol) for tr in transforms) and all(
        any(_transforms_close(_compose_transforms(a, b), c, tol) for c in transforms)
        for a in transforms
        for b in transforms
    )


def _validate_atom_identity(
    comp_id: str,
    atom_id: str,
    block_chem_comp_atoms: Mapping[str, set[str]],
    ccd_atoms: Mapping[str, AbstractSet[str]] | None,
    context: str,
) -> None:
    if ccd_atoms is not None and comp_id in ccd_atoms:
        valid_atoms: AbstractSet[str] | None = ccd_atoms[comp_id]
        source = "supplied ccd_atoms"
    elif comp_id in block_chem_comp_atoms:
        valid_atoms = block_chem_comp_atoms[comp_id]
        source = "_chem_comp_atom"
    elif comp_id in _STANDARD_CCD_ATOMS:
        valid_atoms = _STANDARD_CCD_ATOMS[comp_id]
        source = "standard CCD atom table"
    else:
        return
    if atom_id not in valid_atoms:
        raise ValidationError(
            f"{context}: atom_id {atom_id!r} is not a valid atom for comp_id {comp_id!r} according to {source}"
        )


def companion_dictionary(full: ihm.dictionary.Dictionary) -> ihm.dictionary.Dictionary:
    """Return a copy of the dictionary relaxing deposition-only categories for companions."""
    draft = copy.copy(full)
    draft.categories = full.categories.copy()
    for name in ("ma_model_list", "ma_protocol_step"):
        draft.categories[name] = copy.copy(full.categories[name])
        draft.categories[name].mandatory = False
    return draft


def validate_entry(
    path: str | Path,
    full_dict: ihm.dictionary.Dictionary,
    companion_dict: ihm.dictionary.Dictionary | None = None,
    *,
    profile: str = "auto",
    ccd_atoms: Mapping[str, AbstractSet[str]] | None = None,
) -> gemmi.cif.Block:
    """Validate a ModelCIF design entry against dictionary, profile, and semantic rules."""
    if profile not in ("auto", "full", "companion"):
        raise ValueError(f"profile must be 'auto', 'full', or 'companion', got {profile!r}")

    cif_path = Path(path)
    doc = gemmi.cif.read_file(str(cif_path))
    if len(doc) == 0:
        raise ValidationError(f"{cif_path.name}: mmCIF file contains no data blocks")
    blocks = list(doc)
    block_tables = [_tables_from_block(b) for b in blocks]

    def _is_companion(tbls: Mapping[str, object]) -> bool:
        return ("atom_site" not in tbls and "ma_model_list" not in tbls) if profile == "auto" else profile == "companion"

    flags = [_is_companion(t) for t in block_tables]
    if any(flags) and not all(flags):
        raise ValidationError(f"{cif_path.name}: mixed companion and full data blocks in one file")

    if all(flags):
        for b, tbls in zip(blocks, block_tables):
            if "atom_site" in tbls or "ma_model_list" in tbls:
                raise ValidationError(f"{cif_path.name} ({b.name}): companion profile forbids atom_site and ma_model_list")
            forbidden = sorted(k for k in tbls if k.startswith(("ma_qa_metric", "ma_energy_estimates")))
            if forbidden:
                raise ValidationError(
                    f"{cif_path.name} ({b.name}): companion profile forbids model-linked tables: {', '.join(forbidden)}"
                )
        active_dict = companion_dict if companion_dict is not None else companion_dictionary(full_dict)
    else:
        active_dict = full_dict

    with cif_path.open() as fh:
        active_dict.validate(fh)

    for block, tables in zip(blocks, block_tables):
        _validate_block_semantics(block, tables, ccd_atoms=ccd_atoms)
    return blocks[0]


def _validate_block_semantics(
    block: gemmi.cif.Block,
    tables: dict[str, dict[str, list[object]]],
    *,
    ccd_atoms: Mapping[str, AbstractSet[str]] | None = None,
) -> None:
    """Validate semantic rules for a single parsed mmCIF block."""
    for name, cols in tables.items():
        if "ordinal_id" in cols:
            seen_ord: set[object] = set()
            for oid in cols["ordinal_id"]:
                if oid in seen_ord:
                    raise ValidationError(f"{name}: duplicate ordinal_id {oid!r}")
                seen_ord.add(oid)

    chains = {r["id"]: r["entity_id"] for r in _rows(tables, "struct_asym")}
    entity_types = {
        str(r["id"]): str(r["type"])
        for r in _rows(tables, "entity")
        if _present(r.get("id")) and _present(r.get("type"))
    }
    nonpoly_comps = {
        str(r["entity_id"]): str(r["comp_id"])
        for r in _rows(tables, "pdbx_entity_nonpoly")
        if _present(r.get("entity_id")) and _present(r.get("comp_id"))
    }
    branched_monomers: set[tuple[str, int, str]] = set()
    for row in _rows(tables, "pdbx_entity_branch_list"):
        eid = str(row["entity_id"])
        num = _parse_int(row["num"], f"pdbx_entity_branch_list (entity_id={eid}, comp_id={row['comp_id']})", min_val=1)
        branched_monomers.add((eid, num, str(row["comp_id"])))
    residues: set[tuple[str, int, str]] = set()
    entity_seq_nums: dict[str, set[int]] = {}
    for row in _rows(tables, "entity_poly_seq"):
        eid = row["entity_id"]
        num = _parse_int(row["num"], f"entity_poly_seq (entity_id={eid}, mon_id={row['mon_id']})")
        if num < 1:
            raise ValidationError(f"entity_poly_seq (entity_id={eid}): num must be >= 1, got {num}")
        residues.add((eid, num, row["mon_id"]))
        entity_seq_nums.setdefault(eid, set()).add(num)

    block_chem_comp_atoms: dict[str, set[str]] = {}
    for row in _rows(tables, "chem_comp_atom"):
        block_chem_comp_atoms.setdefault(row["comp_id"], set()).add(row["atom_id"])
    model_ids = {str(r["ordinal_id"]) for r in _rows(tables, "ma_model_list")}

    # Feature list and selection resolution across all 7 selection categories.
    features: dict[str, str] = {}
    feature_entity_types: dict[str, str] = {}
    for row in _rows(tables, "ma_feature_list"):
        fid = str(row["feature_id"])
        if fid in features:
            raise ValidationError(f"ma_feature_list: duplicate feature_id {fid!r}")
        features[fid] = row["feature_type"]
        feature_entity_types[fid] = str(row.get("entity_type", ""))

    residue_positions: dict[str, set[tuple[str, int]]] = {}
    entity_instance_asyms: dict[str, set[str]] = {}
    seen_features: set[str] = set()

    def _require_feature_kind(fid: str, expected: str, cat: str) -> None:
        if fid not in features:
            raise ValidationError(f"{cat}: unknown feature_id {fid!r} not in ma_feature_list")
        if features[fid] != expected:
            raise ValidationError(f"{cat} (feature_id={fid}): expected feature_type {expected!r}, got {features[fid]!r}")

    def _require_chain(asym_id: object, entity_id: object | None, fid: str, cat: str, col: str = "asym_id") -> str:
        if asym_id not in chains:
            raise ValidationError(f"{cat} (feature_id={fid}): unknown {col} {asym_id!r}")
        eid = chains[asym_id]
        if entity_id is not None and _present(entity_id) and eid != entity_id:
            raise ValidationError(f"{cat} (feature_id={fid}): {col} {asym_id!r} belongs to entity {eid!r}, got {entity_id!r}")
        return eid

    for row in _rows(tables, "ma_poly_residue_range_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "residue", "ma_poly_residue_range_feature")
        asym_id = row["asym_id"]
        eid = _require_chain(asym_id, row["entity_id"], fid, "ma_poly_residue_range_feature")
        first = _parse_int(row["seq_id_begin"], f"ma_poly_residue_range_feature (feature_id={fid}).seq_id_begin")
        last = _parse_int(row["seq_id_end"], f"ma_poly_residue_range_feature (feature_id={fid}).seq_id_end")
        if first < 1 or first > last:
            raise ValidationError(f"ma_poly_residue_range_feature (feature_id={fid}): require 1 <= seq_id_begin <= seq_id_end, got {first}..{last}")
        missing = sorted(set(range(first, last + 1)) - entity_seq_nums.get(eid, set()))
        if missing:
            raise ValidationError(f"ma_poly_residue_range_feature (feature_id={fid}): positions {missing} not found in entity_poly_seq for entity {eid!r}")
        residue_positions.setdefault(fid, set()).update((asym_id, n) for n in range(first, last + 1))

    for row in _rows(tables, "ma_poly_residue_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "residue", "ma_poly_residue_feature")
        asym_id = row["label_asym_id"]
        eid = _require_chain(asym_id, row.get("label_entity_id"), fid, "ma_poly_residue_feature", "label_asym_id")
        seq_id = _parse_int(row["label_seq_id"], f"ma_poly_residue_feature (feature_id={fid}).label_seq_id", min_val=1)
        comp_id = row["label_comp_id"]
        if (eid, seq_id, comp_id) not in residues:
            raise ValidationError(f"ma_poly_residue_feature (feature_id={fid}): residue (entity={eid!r}, seq_id={seq_id}, comp_id={comp_id!r}) not found in entity_poly_seq")
        residue_positions.setdefault(fid, set()).add((asym_id, seq_id))

    for row in _rows(tables, "ma_poly_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_poly_atom_feature")
        asym_id = row["asym_id"]
        eid = _require_chain(asym_id, row["entity_id"], fid, "ma_poly_atom_feature")
        seq_id = _parse_int(row["seq_id"], f"ma_poly_atom_feature (feature_id={fid}).seq_id", min_val=1)
        comp_id = row["comp_id"]
        if (eid, seq_id, comp_id) not in residues:
            raise ValidationError(f"ma_poly_atom_feature (feature_id={fid}): residue (entity={eid!r}, seq_id={seq_id}, comp_id={comp_id!r}) not found in entity_poly_seq")
        _validate_atom_identity(
            comp_id, row["atom_id"], block_chem_comp_atoms, ccd_atoms,
            f"ma_poly_atom_feature (feature_id={fid}, asym_id={asym_id}, seq_id={seq_id})",
        )

    for row in _rows(tables, "ma_non_poly_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_non_poly_atom_feature")
        asym_id = row["asym_id"]
        eid = _require_chain(asym_id, row["entity_id"], fid, "ma_non_poly_atom_feature")
        if entity_types.get(str(eid)) == "polymer":
            raise ValidationError(f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} is a polymer (use ma_poly_atom_feature instead)")
        comp_id = row["comp_id"]
        expected_comp = nonpoly_comps.get(str(eid))
        if expected_comp is None:
            raise ValidationError(f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} not found in pdbx_entity_nonpoly")
        if expected_comp != comp_id:
            raise ValidationError(f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} maps to comp_id {expected_comp!r} in pdbx_entity_nonpoly, got {comp_id!r}")
        _validate_atom_identity(
            comp_id, row["atom_id"], block_chem_comp_atoms, ccd_atoms,
            f"ma_non_poly_atom_feature (feature_id={fid}, asym_id={asym_id}, comp_id={comp_id})",
        )

    for row in _rows(tables, "ma_branched_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_branched_atom_feature")
        if feature_entity_types.get(fid) != "branched":
            raise ValidationError(
                f"ma_branched_atom_feature (feature_id={fid}): expected ma_feature_list.entity_type 'branched', "
                f"got {feature_entity_types.get(fid)!r}"
            )
        asym_id = row["asym_id"]
        eid = str(_require_chain(asym_id, row["entity_id"], fid, "ma_branched_atom_feature"))
        if entity_types.get(eid) != "branched":
            raise ValidationError(
                f"ma_branched_atom_feature (feature_id={fid}): entity {eid!r} has type {entity_types.get(eid)!r}, expected 'branched'"
            )
        num = _parse_int(row["num"], f"ma_branched_atom_feature (feature_id={fid}).num", min_val=1)
        comp_id = str(row["comp_id"])
        if (eid, num, comp_id) not in branched_monomers:
            raise ValidationError(
                f"ma_branched_atom_feature (feature_id={fid}): monomer (entity={eid!r}, num={num}, comp_id={comp_id!r}) "
                f"not found in pdbx_entity_branch_list"
            )
        _validate_atom_identity(
            comp_id, row["atom_id"], block_chem_comp_atoms, ccd_atoms,
            f"ma_branched_atom_feature (feature_id={fid}, asym_id={asym_id}, num={num}, comp_id={comp_id})",
        )

    for row in _rows(tables, "ma_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_atom_feature")

    for row in _rows(tables, "ma_entity_instance_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "entity instance", "ma_entity_instance_feature")
        asym_id = row["label_asym_id"]
        _require_chain(asym_id, None, fid, "ma_entity_instance_feature", "label_asym_id")
        entity_instance_asyms.setdefault(fid, set()).add(asym_id)

    unpopulated = sorted(set(features) - seen_features)
    if unpopulated:
        raise ValidationError(f"ma_feature_list: feature_id(s) have no selection rows: {', '.join(unpopulated)}")

    # Conditions (_ma_design_condition).
    conditions: dict[str, str] = {}
    condition_model: dict[str, str | None] = {}
    condition_is_restraint: dict[str, bool] = {}
    for row in _rows(tables, "ma_design_condition"):
        cid = str(row["id"])
        if cid in conditions:
            raise ValidationError(f"ma_design_condition: duplicate condition id {cid!r}")
        ctype = row["type"]
        conditions[cid] = ctype
        has_other = _present(row.get("type_other_details"))
        if ctype == "other" and not has_other:
            raise ValidationError(f"ma_design_condition (condition_id={cid}, type='other'): type_other_details is required when type is 'other'")
        if ctype != "other" and has_other:
            raise ValidationError(f"ma_design_condition (condition_id={cid}, type={ctype!r}): type_other_details is only allowed when type is 'other'")
        has_data, has_restraint = _present(row.get("data_id")), _present(row.get("restraint_id"))
        if has_data == has_restraint:
            raise ValidationError(f"ma_design_condition (condition_id={cid}, type={ctype!r}): must set exactly one of data_id or restraint_id")
        if ctype != "other" and has_restraint != (ctype in _RESTRAINT_CONDITION_TYPES):
            expected_col = "restraint_id" if ctype in _RESTRAINT_CONDITION_TYPES else "data_id"
            raise ValidationError(f"ma_design_condition (condition_id={cid}, type={ctype!r}): expected {expected_col} for condition type {ctype!r}")
        condition_is_restraint[cid] = has_restraint
        condition_model[cid] = str(row["model_id"]) if _present(row.get("model_id")) else None
        if _present(row.get("weight")):
            _parse_float(row.get("weight"), f"ma_design_condition (condition_id={cid}).weight", min_val=0.0)

    def _require_condition(cid: str, cat: str) -> str:
        if cid not in conditions:
            raise ValidationError(f"{cat}: unknown condition_id {cid!r} not in ma_design_condition")
        return conditions[cid]

    def _require_allowed_feature(cid: str, ctype: str, fid: str, cat: str) -> None:
        if fid not in features:
            raise ValidationError(f"{cat} (condition_id={cid}): unknown feature_id {fid!r}")
        allowed = _ALLOWED_FEATURE_TYPES.get(ctype)
        if allowed is not None and features[fid] not in allowed:
            raise ValidationError(
                f"{cat} (condition_id={cid}, type={ctype!r}, feature_id={fid}): "
                f"feature_type {features[fid]!r} is not allowed (expected one of: {', '.join(sorted(allowed))})"
            )

    # Position restraints (_ma_design_position_restraint).
    for row in _rows(tables, "ma_design_position_restraint"):
        cid, fid = str(row["condition_id"]), str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_position_restraint")
        ctx = f"ma_design_position_restraint (condition_id={cid}, feature_id={fid})"
        if ctype not in _POSITION_CONDITION_TYPES and not (ctype == "other" and condition_is_restraint[cid]):
            raise ValidationError(f"{ctx}: condition type {ctype!r} is not a position restraint")
        _require_allowed_feature(cid, ctype, fid, "ma_design_position_restraint")
        for axis in ("x", "y", "z"):
            _parse_float(row.get(axis), f"{ctx}.{axis}")
        has_frame = _present(row.get("frame_group_id"))
        if ctype == "internal_coordinate":
            if not has_frame:
                raise ValidationError(f"{ctx}: internal_coordinate requires frame_group_id >= 1")
            _parse_int(row.get("frame_group_id"), f"{ctx}.frame_group_id", min_val=1)
        elif has_frame:
            if ctype == "other":
                _parse_int(row.get("frame_group_id"), f"{ctx}.frame_group_id", min_val=1)
            else:
                raise ValidationError(f"{ctx}: frame_group_id is only allowed for internal_coordinate, got {row.get('frame_group_id')!r}")
        if _present(row.get("tolerance")):
            _parse_float(row.get("tolerance"), f"{ctx}.tolerance", min_val=0.0)

    # Template mappings for coordinate_source.
    template_mappings: dict[str, tuple[str, int, int]] = {}
    for row in _rows(tables, "ma_target_template_poly_mapping"):
        mid = str(row["id"])
        t_begin = _parse_int(row["target_seq_id_begin"], f"ma_target_template_poly_mapping (id={mid}).target_seq_id_begin")
        t_end = _parse_int(row["target_seq_id_end"], f"ma_target_template_poly_mapping (id={mid}).target_seq_id_end")
        if t_begin < 1 or t_begin > t_end:
            raise ValidationError(f"ma_target_template_poly_mapping (id={mid}): require 1 <= target_seq_id_begin <= target_seq_id_end, got {t_begin}..{t_end}")
        template_mappings[mid] = (row["target_asym_id"], t_begin, t_end)

    # Feature conditions (_ma_design_feature_condition).
    per_condition_probs: dict[tuple[str, tuple[str, int]], dict[str, float]] = {}
    shared_prob_sums: dict[tuple[str, int], float] = {}
    model_prob_sums: dict[tuple[str, tuple[str, int]], float] = {}
    prob_positions: set[tuple[str, int]] = set()
    prob_models = set(model_ids)

    for row in _rows(tables, "ma_design_feature_condition"):
        cid, fid = str(row["condition_id"]), str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_feature_condition")
        ctx = f"ma_design_feature_condition (condition_id={cid}, type={ctype!r}, feature_id={fid})"
        if ctype in _RESTRAINT_CONDITION_TYPES or ctype == "symmetry" or (ctype == "other" and condition_is_restraint[cid]):
            raise ValidationError(f"{ctx}: condition type {ctype!r} does not belong in ma_design_feature_condition")
        _require_allowed_feature(cid, ctype, fid, "ma_design_feature_condition")

        if ctype in ("sequence", "sequence_allow", "sequence_disallow") and not _present(row.get("comp_id")):
            raise ValidationError(f"{ctx}: {ctype} requires comp_id")

        has_prob = _present(row.get("probability"))
        if has_prob and ctype != "sequence_probability":
            raise ValidationError(f"{ctx}: probability is only valid for condition type 'sequence_probability', got {ctype!r}")
        if ctype == "sequence_probability":
            if not has_prob:
                raise ValidationError(f"{ctx}: sequence_probability requires probability")
            if not _present(row.get("comp_id")):
                raise ValidationError(f"{ctx}: sequence_probability requires comp_id")
            comp_id = str(row["comp_id"])
            val = _parse_float(row.get("probability"), f"{ctx}.probability")
            if not (0.0 <= val <= 1.0):
                raise ValidationError(f"{ctx}: probability must be in [0, 1], got {val}")
            c_model = condition_model[cid]
            for pos in residue_positions.get(fid, ()):
                prob_positions.add(pos)
                cvals = per_condition_probs.setdefault((cid, pos), {})
                if comp_id in cvals:
                    raise ValidationError(f"{ctx}: duplicate probability for comp_id={comp_id!r} at residue {pos}")
                cvals[comp_id] = val
                if c_model is None:
                    shared_prob_sums[pos] = shared_prob_sums.get(pos, 0.0) + val
                else:
                    prob_models.add(c_model)
                    model_prob_sums[(c_model, pos)] = model_prob_sums.get((c_model, pos), 0.0) + val

        has_lmin, has_lmax = _present(row.get("length_min")), _present(row.get("length_max"))
        if ctype == "expandable_segment" and (not has_lmin or not has_lmax):
            raise ValidationError(f"{ctx}: expandable_segment requires both length_min and length_max")
        lmin = _parse_int(row.get("length_min"), f"{ctx}.length_min", min_val=0) if has_lmin else None
        lmax = _parse_int(row.get("length_max"), f"{ctx}.length_max", min_val=0) if has_lmax else None
        if lmin is not None and lmax is not None and lmin > lmax:
            raise ValidationError(f"{ctx}: require length_min <= length_max, got {lmin}..{lmax}")
        if _present(row.get("segment_anchor_mode")):
            mode = str(row["segment_anchor_mode"])
            if ctype != "expandable_segment":
                raise ValidationError(f"{ctx}: segment_anchor_mode is only allowed for expandable_segment, got {ctype!r}")
            if mode in ("insert_before", "insert_after"):
                selected = residue_positions.get(fid, set())
                if len(selected) != 1:
                    raise ValidationError(
                        f"{ctx}: segment_anchor_mode={mode!r} requires a single-residue anchor feature, got {len(selected)} positions"
                    )

        has_mapping = _present(row.get("template_mapping_id"))
        if ctype == "coordinate_source" or has_mapping:
            if not has_mapping:
                raise ValidationError(f"{ctx}: coordinate_source requires template_mapping_id")
            mid = str(row["template_mapping_id"])
            if mid not in template_mappings:
                raise ValidationError(f"{ctx}: unknown template_mapping_id {mid!r}")
            t_asym, t_begin, t_end = template_mappings[mid]
            selected = residue_positions.get(fid, set())
            if not selected:
                raise ValidationError(f"{ctx}: selected feature has no residue positions to match template_mapping_id={mid}")
            outside = sorted((a, s) for a, s in selected if a != t_asym or not (t_begin <= s <= t_end))
            if outside:
                raise ValidationError(f"{ctx}: selected position(s) {outside} lie outside template_mapping_id={mid} target range {t_asym}:{t_begin}..{t_end}")

    for pos in sorted(prob_positions):
        shared_total = shared_prob_sums.get(pos, 0.0)
        if shared_total > 1.0 + 1e-6:
            raise ValidationError(f"sequence_probability at residue {pos} (shared scope): total probability {shared_total:.6f} exceeds 1.0")
        for mid in sorted(prob_models):
            total = shared_total + model_prob_sums.get((mid, pos), 0.0)
            if total > 1.0 + 1e-6:
                raise ValidationError(f"sequence_probability at residue {pos} (model_id={mid}): total probability {total:.6f} exceeds 1.0")

    # Pair restraints (_ma_design_pair_restraint).
    for row in _rows(tables, "ma_design_pair_restraint"):
        cid, f1, f2 = str(row["condition_id"]), str(row["feature_id_1"]), str(row["feature_id_2"])
        ctype = _require_condition(cid, "ma_design_pair_restraint")
        ctx = f"ma_design_pair_restraint (condition_id={cid}, type={ctype!r}, features=({f1}, {f2}))"
        if ctype not in _PAIR_CONDITION_TYPES and not (ctype == "other" and condition_is_restraint[cid]):
            raise ValidationError(f"{ctx}: condition type {ctype!r} is not a pair restraint")
        if f1 == f2:
            raise ValidationError(f"{ctx}: feature_id_1 and feature_id_2 must be distinct")
        _require_allowed_feature(cid, ctype, f1, "ma_design_pair_restraint")
        _require_allowed_feature(cid, ctype, f2, "ma_design_pair_restraint")

        has_target = _present(row.get("target_distance"))
        has_lower = _present(row.get("distance_lower_limit"))
        has_upper = _present(row.get("distance_upper_limit"))
        if has_target:
            _parse_float(row.get("target_distance"), f"{ctx}.target_distance", min_val=0.0)
        lower = _parse_float(row.get("distance_lower_limit"), f"{ctx}.distance_lower_limit", min_val=0.0) if has_lower else None
        upper = _parse_float(row.get("distance_upper_limit"), f"{ctx}.distance_upper_limit", min_val=0.0) if has_upper else None
        if lower is not None and upper is not None and lower > upper:
            raise ValidationError(f"{ctx}: require distance_lower_limit <= distance_upper_limit, got {lower}..{upper}")
        if ctype == "distance" and has_target == (has_lower or has_upper):
            raise ValidationError(f"{ctx}: distance restraint requires either target_distance or distance_lower_limit/distance_upper_limit (not both and not neither)")
        if _present(row.get("distance_reduction")) and ctype not in ("distance", "other"):
            raise ValidationError(f"{ctx}: distance_reduction is only valid for distance or other pair restraints, got {ctype!r}")

    # Metric links (_ma_design_metric_link).
    seen_links: set[tuple[str, str, str]] = set()
    for row in _rows(tables, "ma_design_metric_link"):
        link_key = (str(row["metric_id"]), str(row["condition_id"]), str(row["relation_type"]))
        if link_key in seen_links:
            raise ValidationError(f"ma_design_metric_link: duplicate (metric_id, condition_id, relation_type) tuple {link_key}")
        seen_links.add(link_key)

    # Symmetry validation (_ma_design_symmetry & PDBx assembly tables).
    sym_requests: dict[str, tuple[dict, int, set[str]]] = {}
    for row in _rows(tables, "ma_design_symmetry"):
        cid, fid = str(row["condition_id"]), str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_symmetry")
        if ctype != "symmetry":
            raise ValidationError(f"ma_design_symmetry (condition_id={cid}): expected condition type 'symmetry', got {ctype!r}")
        _require_allowed_feature(cid, "symmetry", fid, "ma_design_symmetry")
        if cid in sym_requests:
            raise ValidationError(f"ma_design_symmetry: duplicate symmetry request for condition_id={cid}")
        ref_asyms = entity_instance_asyms.get(fid, set())
        if not ref_asyms:
            raise ValidationError(f"ma_design_symmetry (condition_id={cid}, feature_id={fid}): reference unit feature has no entity instance chains")
        sym_requests[cid] = (row, _expected_symmetry_ops(row), ref_asyms)

    oper_rows = {str(r["id"]): r for r in _rows(tables, "pdbx_struct_oper_list")}
    assembly_gens: dict[str, list[tuple[set[str], set[tuple[str, ...]]]]] = {}
    for row in _rows(tables, "pdbx_struct_assembly_gen"):
        asm_id = str(row["assembly_id"])
        asyms = {a.strip() for a in str(row["asym_id_list"]).split(",") if a.strip()}
        ref_op_ids, op_tuples = _parse_oper_expression(row["oper_expression"], f"pdbx_struct_assembly_gen (assembly_id={asm_id})")
        missing_ops = sorted(ref_op_ids - oper_rows.keys())
        if missing_ops:
            raise ValidationError(f"pdbx_struct_assembly_gen (assembly_id={asm_id}): unknown oper_id(s) {missing_ops} not in pdbx_struct_oper_list")
        assembly_gens.setdefault(asm_id, []).append((asyms, op_tuples))

    parsed_ops: dict[str, _Transform | None] = {}

    def _effective_transforms(op_tuples: set[tuple[str, ...]]) -> list[_Transform] | None:
        transforms: list[_Transform] = []
        for combo in sorted(op_tuples):
            tr_acc = _IDENTITY_TRANSFORM
            for oid in combo:
                if oid not in parsed_ops:
                    parsed_ops[oid] = _parse_oper_transform(oper_rows[oid], f"pdbx_struct_oper_list (id={oid})")
                if parsed_ops[oid] is None:
                    return None
                tr_acc = _compose_transforms(tr_acc, parsed_ops[oid])
            transforms.append(tr_acc)
        return _dedup_transforms(transforms)

    for cid, (request, expected_ops, ref_asyms) in sym_requests.items():
        if not assembly_gens:
            continue
        symbol = str(request["symbol"])
        ref_counts: dict[str, int] = {}
        for asym_id in ref_asyms:
            eid = str(chains[asym_id])
            ref_counts[eid] = ref_counts.get(eid, 0) + 1

        matched_any = consistent = False
        observed: list[str] = []
        for asm_id, gens in assembly_gens.items():
            asm_ops: set[tuple[str, ...]] = set()
            asm_asyms: set[str] = set()
            exp_counts: dict[str, int] = {}
            for asyms, op_tuples in gens:
                asm_asyms.update(asyms)
                if asyms & ref_asyms:
                    asm_ops.update(op_tuples)
                for asym_id in asyms:
                    eid = str(chains.get(asym_id, ""))
                    exp_counts[eid] = exp_counts.get(eid, 0) + len(op_tuples)
            if not asm_ops:
                continue
            matched_any = True
            eff = _effective_transforms(asm_ops)
            n_ops = len(eff) if eff is not None else len(asm_ops)
            if asm_asyms <= ref_asyms:
                if n_ops != expected_ops:
                    observed.append(f"assembly_id={asm_id}: {n_ops} distinct ops on reference unit")
                elif eff is not None and symbol in ("C", "D", "T", "O", "I") and not _is_closed_group(eff):
                    observed.append(f"assembly_id={asm_id}: {n_ops} ops do not form a closed proper point group containing identity")
                elif eff is not None and symbol == "H" and not any(_transforms_close(tr, _IDENTITY_TRANSFORM) for tr in eff):
                    observed.append(f"assembly_id={asm_id}: helical operations missing identity operator")
                else:
                    consistent = True
            elif 1 <= n_ops <= expected_ops and all(exp_counts.get(eid, 0) >= expected_ops * rc for eid, rc in ref_counts.items()):
                consistent = True
            else:
                observed.append(f"assembly_id={asm_id}: {n_ops} distinct ops on reference unit, expanded entity counts={exp_counts}")
        if not matched_any:
            raise ValidationError(f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r}): pdbx_struct_assembly_gen is present but no assembly references repeating unit chains {sorted(ref_asyms)}")
        if not consistent:
            raise ValidationError(f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r}): expected {expected_ops} symmetry operations, found {'; '.join(observed)}")


def _xyz(row: Mapping[str, object], prefix: str = "Cartn_") -> list[float]:
    return [float(str(row[prefix + axis])) for axis in ("x", "y", "z")]


def _expand_single_assembly(block: gemmi.cif.Block, name: str) -> tuple[int, set[tuple[float, float, float]]]:
    structure = gemmi.make_structure_from_block(block)
    if len(structure.assemblies) != 1:
        raise ValidationError(f"{name}: expected 1 assembly, got {len(structure.assemblies)}")
    assembly = gemmi.make_assembly(structure.assemblies[0], structure[0], gemmi.HowToNameCopiedChain.AddNumber)
    positions = {
        (round(atom.pos.x, 5), round(atom.pos.y, 5), round(atom.pos.z, 5))
        for chain in assembly for res in chain for atom in res
    }
    return len(assembly), positions


def validate_fixture_expectations(path: str | Path, block: gemmi.cif.Block) -> None:
    """Verify worked-example numeric and structural fixture expectations."""
    name = Path(path).name
    tables = _tables_from_block(block)

    if name.startswith("profile1_") or block.name == "design_input":
        coords = {tuple(_xyz(r, "")) for r in _rows(tables, "ma_design_position_restraint")}
        expected = {(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)}
        if coords != expected:
            raise ValidationError(f"{name}: expected coordinate targets {expected}, got {coords}")
    elif name.startswith("profile2_") or block.name == "segment_mapping":
        tpl, mp = _rows(tables, "ma_template_poly_segment")[0], _rows(tables, "ma_target_template_poly_mapping")[0]
        for end in ("begin", "end"):
            offset = int(tpl["residue_number_" + end]) - int(mp["target_seq_id_" + end])
            if offset != 16:
                raise ValidationError(f"{name}: expected template/target offset +16 at {end}, got {offset}")
        coords = {r["id"]: _xyz(r) for r in _rows(tables, "atom_site")}
        atoms = {r["feature_id"]: r["atom_id"] for r in _rows(tables, "ma_atom_feature")}
        targets = _rows(tables, "ma_design_position_restraint")
        if len(targets) != 2:
            raise ValidationError(f"{name}: expected 2 position restraint targets, got {len(targets)}")
        computed = abs(math.dist(*(coords[atoms[r["feature_id"]]] for r in targets)) - math.dist(*(_xyz(r, "") for r in targets))) / 2.0
        reported = float(_rows(tables, "ma_qa_metric_global")[0]["metric_value"])
        if not math.isclose(computed, reported, abs_tol=1e-6):
            raise ValidationError(f"{name}: expected two-point rigid-fit RMSD {computed:.6f}, got reported metric_value {reported:.6f}")
    elif name.startswith("profile3_") or block.name == "sequence_only":
        probs = {r["comp_id"]: float(r["probability"]) for r in _rows(tables, "ma_design_feature_condition")}
        if not (math.isclose(probs.get("MET", -1.0), 0.8, abs_tol=1e-9) and math.isclose(probs.get("LEU", -1.0), 0.0, abs_tol=1e-9)):
            raise ValidationError(f"{name}: expected MET=0.8 and LEU=0.0, got {probs}")
    elif name.startswith("profile4_") or block.name == "design_refold":
        pair = _rows(tables, "ma_design_pair_restraint")[0]
        limits = (float(pair["distance_lower_limit"]), float(pair["distance_upper_limit"]))
        sites = {r["feature_id"]: r for r in _rows(tables, "ma_poly_atom_feature")}
        atom_sites = _rows(tables, "atom_site")
        scores = _rows(tables, "ma_qa_metric_feature_pairwise")
        expected_models = {str(r["ordinal_id"]) for r in _rows(tables, "ma_model_list")}
        scored_models = {str(r["model_id"]) for r in scores}
        if expected_models != {"1", "2"} or scored_models != expected_models:
            raise ValidationError(f"{name}: expected pairwise QA scores for models {sorted(expected_models)} (design and refold), got {sorted(scored_models)}")
        for score in scores:
            mid = str(score["model_id"])
            points = []
            for key in ("feature_id_1", "feature_id_2"):
                if score[key] != pair[key]:
                    raise ValidationError(f"{name} (model_id={mid}): QA score {key}={score[key]!r} does not match restraint {pair[key]!r}")
                site = sites[score[key]]
                matches = [
                    _xyz(r) for r in atom_sites
                    if str(r["pdbx_PDB_model_num"]) == mid
                    and all(r["label_" + k] == site[k] for k in ("asym_id", "seq_id", "comp_id", "atom_id"))
                ]
                if len(matches) != 1:
                    raise ValidationError(f"{name} (model_id={mid}, feature_id={score[key]}): expected 1 matching atom_site, found {len(matches)}")
                points.extend(matches)
            dist = math.dist(*points)
            violation = max(0.0, limits[0] - dist, dist - limits[1])
            reported = float(score["metric_value"])
            if not math.isclose(violation, reported, abs_tol=1e-6):
                raise ValidationError(f"{name} (model_id={mid}): computed violation {violation:.6f} does not match reported metric_value {reported:.6f}")
            exp_v = {"1": 0.0, "2": 1.0}[mid]
            if not math.isclose(reported, exp_v, abs_tol=1e-6):
                raise ValidationError(f"{name} (model_id={mid}): expected violation {exp_v}, got {reported}")
    elif name.startswith("profile5_") or block.name == "cyclic":
        chain_count, positions = _expand_single_assembly(block, name)
        expected = {(1, 0, 0), (2, 0, 0), (-0.5, 0.86603, 0), (-0.5, -0.86603, 0), (-1, 1.73205, 0), (-1, -1.73205, 0), (0, 0, 3)}
        if positions != expected or chain_count != len(expected):
            raise ValidationError(f"{name}: expected {len(expected)} chains at {sorted(expected)}, got {chain_count} chains at {sorted(positions)}")
    elif name.startswith("profile6_") or block.name == "helix":
        sym = _rows(tables, "ma_design_symmetry")[0]
        rot = _parse_float(sym.get("rotation_per_n_subunits"), f"{name}: ma_design_symmetry.rotation_per_n_subunits")
        rise = _parse_float(sym.get("rise_per_n_subunits"), f"{name}: ma_design_symmetry.rise_per_n_subunits")
        n_ops = _parse_int(sym.get("number_of_operations"), f"{name}: ma_design_symmetry.number_of_operations")
        if not (sym["symbol"] == "H" and n_ops == 4 and math.isclose(rot, 90.0, abs_tol=1e-6) and math.isclose(rise, 2.0, abs_tol=1e-6)):
            raise ValidationError(f"{name}: expected H symmetry with +90 deg rotation, +2 A rise, 4 ops; got symbol={sym['symbol']!r}, rot={rot}, rise={rise}, n_ops={n_ops}")
        if "pdbx_helical_symmetry" in tables:
            hrow = _rows(tables, "pdbx_helical_symmetry")[0]
            h_rot = _parse_float(hrow.get("rotation_per_n_subunits"), f"{name}: pdbx_helical_symmetry.rotation_per_n_subunits")
            h_rise = _parse_float(hrow.get("rise_per_n_subunits"), f"{name}: pdbx_helical_symmetry.rise_per_n_subunits")
            if not (math.isclose(h_rot, 90.0, abs_tol=1e-6) and math.isclose(h_rise, 2.0, abs_tol=1e-6)):
                raise ValidationError(f"{name}: expected pdbx_helical_symmetry +90 deg / +2 A, got rot={h_rot}, rise={h_rise}")
        chain_count, positions = _expand_single_assembly(block, name)
        expected = {(1, 0, 0), (0, 1, 2), (-1, 0, 4), (0, -1, 6)}
        if positions != expected or chain_count != len(expected):
            raise ValidationError(f"{name}: expected {len(expected)} chains at {sorted(expected)}, got {chain_count} chains at {sorted(positions)}")


def main(argv: list[str] | None = None) -> int:
    """Validate all six worked examples against the supplied dictionary path."""
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: python validate.py <path/to/mmcif_ma.dic>")
    with open(args[0]) as dictionary:
        full = ihm.dictionary.read(dictionary)
    companion = companion_dictionary(full)
    examples = sorted(Path(__file__).parent.glob("profile*.cif"))
    if len(examples) != 7:
        raise ValidationError(f"Expected 7 worked examples, found {len(examples)}")
    for example in examples:
        block = validate_entry(example, full, companion)
        validate_fixture_expectations(example, block)
        print("PASS", example.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
