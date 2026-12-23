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


_RESTRAINT_CONDITION_TYPES: frozenset[str] = frozenset(
    {
        "distance",
        "covalent_bond",
        "base_pair",
        "hbond_pair",
        "coordinate",
        "internal_coordinate",
        "centroid",
    }
)

_POSITION_CONDITION_TYPES: frozenset[str] = frozenset(
    {"coordinate", "internal_coordinate", "centroid"}
)

_PAIR_CONDITION_TYPES: frozenset[str] = frozenset(
    {"distance", "covalent_bond", "base_pair", "hbond_pair"}
)

_ALLOWED_FEATURE_TYPES: dict[str, frozenset[str]] = {
    # Polymer sequence and residue-level properties
    "sequence": frozenset({"residue"}),
    "sequence_allow": frozenset({"residue"}),
    "sequence_disallow": frozenset({"residue"}),
    "sequence_probability": frozenset({"residue"}),
    "n_terminus": frozenset({"residue"}),
    "c_terminus": frozenset({"residue"}),
    "secondary_structure": frozenset({"residue"}),
    "na_secondary_structure": frozenset({"residue"}),
    "expandable_segment": frozenset({"residue"}),
    "coordinate_source": frozenset({"residue"}),
    # Atom- or residue-level interaction conditions
    "hotspot": frozenset({"atom", "residue"}),
    "hbond_role": frozenset({"atom", "residue"}),
    "pi_stacking": frozenset({"atom", "residue"}),
    "pi_cation": frozenset({"atom", "residue"}),
    "salt_bridge": frozenset({"atom", "residue"}),
    "hydrophobic": frozenset({"atom", "residue"}),
    "metal_coordination": frozenset({"atom", "residue"}),
    # Position restraints
    "coordinate": frozenset({"atom"}),
    "internal_coordinate": frozenset({"atom"}),
    "centroid": frozenset({"atom", "residue", "entity instance"}),
    # Pair restraints
    "distance": frozenset({"atom", "residue", "entity instance"}),
    "covalent_bond": frozenset({"atom", "residue"}),
    "hbond_pair": frozenset({"atom", "residue"}),
    "base_pair": frozenset({"residue"}),
    # Symmetry
    "symmetry": frozenset({"entity instance"}),
    # Extensible custom conditions
    "other": frozenset({"atom", "residue", "entity instance"}),
}

_AA_BACKBONE: frozenset[str] = frozenset(
    {"N", "CA", "C", "O", "OXT", "H", "H2", "HXT"}
)
_RNA_BACKBONE: frozenset[str] = frozenset(
    {
        "P",
        "OP1",
        "OP2",
        "OP3",
        "O5'",
        "C5'",
        "C4'",
        "O4'",
        "C3'",
        "O3'",
        "C2'",
        "O2'",
        "C1'",
        "H1'",
        "H2'",
        "H3'",
        "H4'",
        "H5'",
        "H5''",
        "HO2'",
        "HO3'",
        "HOP2",
        "HOP3",
    }
)
_DNA_BACKBONE: frozenset[str] = (_RNA_BACKBONE - {"O2'", "HO2'"}) | {"H2''"}
_PURINE_A: frozenset[str] = frozenset(
    {
        "N9",
        "C8",
        "N7",
        "C5",
        "C6",
        "N6",
        "N1",
        "C2",
        "N3",
        "C4",
        "H2",
        "H61",
        "H62",
        "H8",
    }
)
_PURINE_G: frozenset[str] = frozenset(
    {
        "N9",
        "C8",
        "N7",
        "C5",
        "C6",
        "O6",
        "N1",
        "C2",
        "N2",
        "N3",
        "C4",
        "H1",
        "H21",
        "H22",
        "H8",
    }
)
_PURINE_I: frozenset[str] = frozenset(
    {
        "N9",
        "C8",
        "N7",
        "C5",
        "C6",
        "O6",
        "N1",
        "C2",
        "N3",
        "C4",
        "H1",
        "H2",
        "H8",
    }
)
_PYRIMIDINE_C: frozenset[str] = frozenset(
    {
        "N1",
        "C2",
        "O2",
        "N3",
        "C4",
        "N4",
        "C5",
        "C6",
        "H41",
        "H42",
        "H5",
        "H6",
    }
)
_PYRIMIDINE_U: frozenset[str] = frozenset(
    {"N1", "C2", "O2", "N3", "C4", "O4", "C5", "C6", "H3", "H5", "H6"}
)
_PYRIMIDINE_T: frozenset[str] = (_PYRIMIDINE_U - {"H5"}) | {
    "C7",
    "H71",
    "H72",
    "H73",
}

# Standard wwPDB CCD atom sets (heavy atoms and hydrogens) used when
# _chem_comp_atom and ccd_atoms are absent.
_STANDARD_CCD_ATOMS: dict[str, frozenset[str]] = {
    "GLY": _AA_BACKBONE | {"HA2", "HA3"},
    "ALA": _AA_BACKBONE | {"CB", "HA", "HB1", "HB2", "HB3"},
    "VAL": _AA_BACKBONE
    | {
        "CB",
        "CG1",
        "CG2",
        "HA",
        "HB",
        "HG11",
        "HG12",
        "HG13",
        "HG21",
        "HG22",
        "HG23",
    },
    "LEU": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD1",
        "CD2",
        "HA",
        "HB2",
        "HB3",
        "HG",
        "HD11",
        "HD12",
        "HD13",
        "HD21",
        "HD22",
        "HD23",
    },
    "ILE": _AA_BACKBONE
    | {
        "CB",
        "CG1",
        "CG2",
        "CD1",
        "HA",
        "HB",
        "HG12",
        "HG13",
        "HG21",
        "HG22",
        "HG23",
        "HD11",
        "HD12",
        "HD13",
    },
    "PRO": (_AA_BACKBONE - {"H2"})
    | {"CB", "CG", "CD", "HA", "HB2", "HB3", "HG2", "HG3", "HD2", "HD3"},
    "PHE": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD1",
        "CD2",
        "CE1",
        "CE2",
        "CZ",
        "HA",
        "HB2",
        "HB3",
        "HD1",
        "HD2",
        "HE1",
        "HE2",
        "HZ",
    },
    "TYR": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD1",
        "CD2",
        "CE1",
        "CE2",
        "CZ",
        "OH",
        "HA",
        "HB2",
        "HB3",
        "HD1",
        "HD2",
        "HE1",
        "HE2",
        "HH",
    },
    "TRP": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD1",
        "CD2",
        "NE1",
        "CE2",
        "CE3",
        "CZ2",
        "CZ3",
        "CH2",
        "HA",
        "HB2",
        "HB3",
        "HD1",
        "HE1",
        "HE3",
        "HZ2",
        "HZ3",
        "HH2",
    },
    "SER": _AA_BACKBONE | {"CB", "OG", "HA", "HB2", "HB3", "HG"},
    "THR": _AA_BACKBONE
    | {"CB", "OG1", "CG2", "HA", "HB", "HG1", "HG21", "HG22", "HG23"},
    "CYS": _AA_BACKBONE | {"CB", "SG", "HA", "HB2", "HB3", "HG"},
    "SEC": _AA_BACKBONE | {"CB", "SE", "HA", "HB2", "HB3", "HE"},
    "MET": _AA_BACKBONE
    | {"CB", "CG", "SD", "CE", "HA", "HB2", "HB3", "HG2", "HG3", "HE1", "HE2", "HE3"},
    "MSE": _AA_BACKBONE
    | {"CB", "CG", "SE", "CE", "HA", "HB2", "HB3", "HG2", "HG3", "HE1", "HE2", "HE3"},
    "ASN": _AA_BACKBONE
    | {"CB", "CG", "OD1", "ND2", "HA", "HB2", "HB3", "HD21", "HD22"},
    "GLN": _AA_BACKBONE
    | {"CB", "CG", "CD", "OE1", "NE2", "HA", "HB2", "HB3", "HG2", "HG3", "HE21", "HE22"},
    "ASP": _AA_BACKBONE | {"CB", "CG", "OD1", "OD2", "HA", "HB2", "HB3", "HD2"},
    "GLU": _AA_BACKBONE
    | {"CB", "CG", "CD", "OE1", "OE2", "HA", "HB2", "HB3", "HG2", "HG3", "HE2"},
    "LYS": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "HA",
        "HB2",
        "HB3",
        "HG2",
        "HG3",
        "HD2",
        "HD3",
        "HE2",
        "HE3",
        "HZ1",
        "HZ2",
        "HZ3",
    },
    "ARG": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD",
        "NE",
        "CZ",
        "NH1",
        "NH2",
        "HA",
        "HB2",
        "HB3",
        "HG2",
        "HG3",
        "HD2",
        "HD3",
        "HE",
        "HH11",
        "HH12",
        "HH21",
        "HH22",
    },
    "HIS": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "ND1",
        "CD2",
        "CE1",
        "NE2",
        "HA",
        "HB2",
        "HB3",
        "HD1",
        "HD2",
        "HE1",
        "HE2",
    },
    "PYL": _AA_BACKBONE
    | {
        "CB",
        "CG",
        "CD",
        "CE",
        "NZ",
        "C2",
        "O2",
        "CA2",
        "N2",
        "CD2",
        "CE2",
        "CG2",
        "CB2",
        "HA",
        "HA2",
        "HB12",
        "HB2",
        "HB22",
        "HB3",
        "HB32",
        "HD2",
        "HD22",
        "HD3",
        "HD32",
        "HE2",
        "HE22",
        "HE3",
        "HG2",
        "HG22",
        "HG3",
        "HZ",
    },
    "UNK": _AA_BACKBONE | {"CB", "CG", "HA", "HB1", "HB2", "HG1", "HG2", "HG3"},
    "A": _RNA_BACKBONE | _PURINE_A,
    "G": _RNA_BACKBONE | _PURINE_G,
    "I": _RNA_BACKBONE | _PURINE_I,
    "C": _RNA_BACKBONE | _PYRIMIDINE_C,
    "U": _RNA_BACKBONE | _PYRIMIDINE_U,
    "DA": _DNA_BACKBONE | _PURINE_A,
    "DG": _DNA_BACKBONE | _PURINE_G,
    "DI": _DNA_BACKBONE | _PURINE_I,
    "DC": _DNA_BACKBONE | _PYRIMIDINE_C,
    "DU": _DNA_BACKBONE | _PYRIMIDINE_U,
    "DT": _DNA_BACKBONE | _PYRIMIDINE_T,
    "ACE": frozenset({"C", "O", "CH3", "H", "H1", "H2", "H3"}),
    "NME": frozenset({"N", "C", "H1", "H2", "H3", "HN1", "HN2"}),
    "NH2": frozenset({"N", "HN1", "HN2"}),
}

_INT_RANGE_RE = re.compile(r"^(\d+)-(\d+)$")


def _present(value: object) -> bool:
    """Return True when a CIF cell holds a non-null value."""
    return (
        value is not None
        and not isinstance(value, bool)
        and value not in ("", ".", "?")
    )


def _parse_int(value: object, context: str) -> int:
    if not _present(value):
        raise ValidationError(f"{context}: missing required integer value")
    try:
        return int(str(value))
    except ValueError as exc:
        raise ValidationError(
            f"{context}: expected integer, got {value!r}"
        ) from exc


def _parse_float(value: object, context: str) -> float:
    if not _present(value):
        raise ValidationError(f"{context}: missing required float value")
    try:
        parsed = float(str(value))
    except ValueError as exc:
        raise ValidationError(
            f"{context}: expected float, got {value!r}"
        ) from exc
    if not math.isfinite(parsed):
        raise ValidationError(
            f"{context}: expected finite float, got {value!r}"
        )
    return parsed


def _tables_from_block(block: gemmi.cif.Block) -> dict[str, dict[str, list]]:
    return {
        name[1:-1]: block.get_mmcif_category(name)
        for name in block.get_mmcif_category_names()
    }


def _rows(tables: Mapping[str, dict[str, list]], category: str) -> list[dict]:
    cols = tables.get(category)
    if not cols:
        return []
    return [dict(zip(cols, row)) for row in zip(*cols.values())]


def _parse_oper_expression(
    expr: str, context: str
) -> tuple[set[str], set[tuple[str, ...]]]:
    """Parse an mmCIF oper_expression into referenced op IDs and op tuples."""
    text = str(expr).strip()
    if not text:
        raise ValidationError(f"{context}: empty oper_expression")

    if "(" in text or ")" in text:
        groups_raw = re.findall(r"\(([^()]+)\)", text)
        reconstructed = "".join(f"({g})" for g in groups_raw)
        if not groups_raw or reconstructed != re.sub(r"\s+", "", text):
            raise ValidationError(
                f"{context}: malformed oper_expression {expr!r}"
            )
    else:
        groups_raw = [text]

    groups: list[list[str]] = []
    referenced: set[str] = set()
    for grp in groups_raw:
        expanded: list[str] = []
        for token in (t.strip() for t in grp.split(",")):
            if not token:
                raise ValidationError(
                    f"{context}: empty token in oper_expression {expr!r}"
                )
            match = _INT_RANGE_RE.match(token)
            if match:
                start, stop = int(match.group(1)), int(match.group(2))
                if start > stop:
                    raise ValidationError(
                        f"{context}: inverted range {token!r} in oper_expression {expr!r}"
                    )
                expanded.extend(str(i) for i in range(start, stop + 1))
            else:
                expanded.append(token)
        referenced.update(expanded)
        groups.append(expanded)

    combinations = {tuple(combo) for combo in itertools.product(*groups)}
    return referenced, combinations


def _expected_symmetry_ops(request: Mapping[str, object]) -> int:
    cid = request["condition_id"]
    symbol = request["symbol"]
    context = f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r})"

    circ = (
        _parse_int(request.get("circular_symmetry"), f"{context}.circular_symmetry")
        if _present(request.get("circular_symmetry"))
        else None
    )
    divisor = (
        _parse_int(request.get("n_subunits_divisor"), f"{context}.n_subunits_divisor")
        if _present(request.get("n_subunits_divisor"))
        else None
    )
    n_ops = (
        _parse_int(
            request.get("number_of_operations"), f"{context}.number_of_operations"
        )
        if _present(request.get("number_of_operations"))
        else None
    )

    if circ is not None and circ < 1:
        raise ValidationError(
            f"{context}: circular_symmetry must be >= 1, got {circ}"
        )
    if divisor is not None and divisor < 1:
        raise ValidationError(
            f"{context}: n_subunits_divisor must be >= 1, got {divisor}"
        )
    if n_ops is not None and n_ops < 1:
        raise ValidationError(
            f"{context}: number_of_operations must be >= 1, got {n_ops}"
        )
    for field in ("rotation_per_n_subunits", "rise_per_n_subunits"):
        if _present(request.get(field)):
            _parse_float(request.get(field), f"{context}.{field}")

    if symbol == "C":
        if circ is None:
            raise ValidationError(f"{context}: circular_symmetry is required for C")
        return circ
    if symbol == "D":
        if circ is None or circ < 2:
            raise ValidationError(
                f"{context}: circular_symmetry must be >= 2 for D, got {circ!r}"
            )
        return 2 * circ
    if symbol == "T":
        return 12
    if symbol == "O":
        return 24
    if symbol == "I":
        return 60
    if symbol == "H":
        if n_ops is None:
            raise ValidationError(
                f"{context}: number_of_operations is required for H"
            )
        for field in ("rotation_per_n_subunits", "rise_per_n_subunits"):
            if not _present(request.get(field)):
                raise ValidationError(f"{context}: {field} is required for H")
        return n_ops
    raise ValidationError(f"{context}: unsupported symmetry symbol {symbol!r}")


_Transform = tuple[
    tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]],
    tuple[float, float, float],
]

_IDENTITY_TRANSFORM: _Transform = (
    ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0)),
    (0.0, 0.0, 0.0),
)

_OPER_MATRIX_KEYS: tuple[tuple[str, str, str], ...] = (
    ("matrix[1][1]", "matrix[1][2]", "matrix[1][3]"),
    ("matrix[2][1]", "matrix[2][2]", "matrix[2][3]"),
    ("matrix[3][1]", "matrix[3][2]", "matrix[3][3]"),
)
_OPER_VECTOR_KEYS: tuple[str, str, str] = ("vector[1]", "vector[2]", "vector[3]")


def _parse_oper_transform(
    row: Mapping[str, object], context: str, *, tol: float = 1e-3
) -> _Transform | None:
    """Parse and validate a proper rigid 3x4 operator from pdbx_struct_oper_list."""
    all_keys = [k for r in _OPER_MATRIX_KEYS for k in r] + list(_OPER_VECTOR_KEYS)
    present_keys = [k for k in all_keys if _present(row.get(k))]
    if not present_keys:
        return None
    if len(present_keys) != len(all_keys):
        missing = [k for k in all_keys if not _present(row.get(k))]
        raise ValidationError(
            f"{context}: incomplete rigid operator missing {', '.join(missing)}"
        )
    rot = (
        (
            _parse_float(row["matrix[1][1]"], f"{context}.matrix[1][1]"),
            _parse_float(row["matrix[1][2]"], f"{context}.matrix[1][2]"),
            _parse_float(row["matrix[1][3]"], f"{context}.matrix[1][3]"),
        ),
        (
            _parse_float(row["matrix[2][1]"], f"{context}.matrix[2][1]"),
            _parse_float(row["matrix[2][2]"], f"{context}.matrix[2][2]"),
            _parse_float(row["matrix[2][3]"], f"{context}.matrix[2][3]"),
        ),
        (
            _parse_float(row["matrix[3][1]"], f"{context}.matrix[3][1]"),
            _parse_float(row["matrix[3][2]"], f"{context}.matrix[3][2]"),
            _parse_float(row["matrix[3][3]"], f"{context}.matrix[3][3]"),
        ),
    )
    vec = (
        _parse_float(row["vector[1]"], f"{context}.vector[1]"),
        _parse_float(row["vector[2]"], f"{context}.vector[2]"),
        _parse_float(row["vector[3]"], f"{context}.vector[3]"),
    )
    # Check R^T R == I and det(R) == +1 (proper rotation, no reflection/scaling).
    for i in range(3):
        for j in range(3):
            dot = sum(rot[k][i] * rot[k][j] for k in range(3))
            expected = 1.0 if i == j else 0.0
            if abs(dot - expected) > tol:
                raise ValidationError(
                    f"{context}: rotation matrix is not orthonormal "
                    f"((R^T R)[{i + 1}][{j + 1}]={dot:.6f})"
                )
    det = (
        rot[0][0] * (rot[1][1] * rot[2][2] - rot[1][2] * rot[2][1])
        - rot[0][1] * (rot[1][0] * rot[2][2] - rot[1][2] * rot[2][0])
        + rot[0][2] * (rot[1][0] * rot[2][1] - rot[1][1] * rot[2][0])
    )
    if abs(det - 1.0) > tol:
        raise ValidationError(
            f"{context}: rotation matrix must be proper (det=+1), got det={det:.6f}"
        )
    return rot, vec


def _compose_transforms(a: _Transform, b: _Transform) -> _Transform:
    """Return composition a @ b (apply b then a)."""
    ra, ta = a
    rb, tb = b
    r = (
        (
            ra[0][0] * rb[0][0] + ra[0][1] * rb[1][0] + ra[0][2] * rb[2][0],
            ra[0][0] * rb[0][1] + ra[0][1] * rb[1][1] + ra[0][2] * rb[2][1],
            ra[0][0] * rb[0][2] + ra[0][1] * rb[1][2] + ra[0][2] * rb[2][2],
        ),
        (
            ra[1][0] * rb[0][0] + ra[1][1] * rb[1][0] + ra[1][2] * rb[2][0],
            ra[1][0] * rb[0][1] + ra[1][1] * rb[1][1] + ra[1][2] * rb[2][1],
            ra[1][0] * rb[0][2] + ra[1][1] * rb[1][2] + ra[1][2] * rb[2][2],
        ),
        (
            ra[2][0] * rb[0][0] + ra[2][1] * rb[1][0] + ra[2][2] * rb[2][0],
            ra[2][0] * rb[0][1] + ra[2][1] * rb[1][1] + ra[2][2] * rb[2][1],
            ra[2][0] * rb[0][2] + ra[2][1] * rb[1][2] + ra[2][2] * rb[2][2],
        ),
    )
    t = (
        ra[0][0] * tb[0] + ra[0][1] * tb[1] + ra[0][2] * tb[2] + ta[0],
        ra[1][0] * tb[0] + ra[1][1] * tb[1] + ra[1][2] * tb[2] + ta[1],
        ra[2][0] * tb[0] + ra[2][1] * tb[1] + ra[2][2] * tb[2] + ta[2],
    )
    return r, t


def _transforms_close(a: _Transform, b: _Transform, tol: float = 1e-3) -> bool:
    ra, ta = a
    rb, tb = b
    return all(
        abs(ra[i][j] - rb[i][j]) <= tol for i in range(3) for j in range(3)
    ) and all(abs(ta[i] - tb[i]) <= tol for i in range(3))


def _dedup_transforms(
    transforms: list[_Transform], tol: float = 1e-3
) -> list[_Transform]:
    unique: list[_Transform] = []
    for tr in transforms:
        if not any(_transforms_close(tr, existing, tol) for existing in unique):
            unique.append(tr)
    return unique


def _is_closed_group(transforms: list[_Transform], tol: float = 1e-3) -> bool:
    if not any(_transforms_close(tr, _IDENTITY_TRANSFORM, tol) for tr in transforms):
        return False
    for a in transforms:
        for b in transforms:
            prod = _compose_transforms(a, b)
            if not any(_transforms_close(prod, c, tol) for c in transforms):
                return False
    return True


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
        valid_atoms = None
        source = ""

    if valid_atoms is not None and atom_id not in valid_atoms:
        raise ValidationError(
            f"{context}: atom_id {atom_id!r} is not a valid atom for comp_id "
            f"{comp_id!r} according to {source}"
        )


def companion_dictionary(
    full: ihm.dictionary.Dictionary,
) -> ihm.dictionary.Dictionary:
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
    """Validate a ModelCIF design entry against dictionary, profile, and semantic rules.

    Args:
        path: Path to the mmCIF file to validate.
        full_dict: Assembled full ModelCIF dictionary (``mmcif_ma.dic``).
        companion_dict: Optional pre-built companion dictionary relaxing
            ``ma_model_list`` and ``ma_protocol_step``. Built on demand if omitted.
        profile: Validation profile: ``"auto"``, ``"full"``, or ``"companion"``.
            In ``"auto"`` mode, an entry is treated as a companion input iff both
            ``atom_site`` and ``ma_model_list`` are absent.
        ccd_atoms: Optional mapping from chemical component ID to valid atom IDs
            used to verify ``_ma_poly_atom_feature.(comp_id, atom_id)`` and
            ``_ma_non_poly_atom_feature.(comp_id, atom_id)``.

    Returns:
        The parsed ``gemmi.cif.Block`` for downstream inspection.

    Raises:
        ValueError: If ``profile`` is not one of ``"auto"``, ``"full"``, ``"companion"``.
        ihm.dictionary.ValidatorError: If dictionary validation fails.
        ValidationError: If profile or semantic validation fails.
    """
    if profile not in ("auto", "full", "companion"):
        raise ValueError(
            f"profile must be 'auto', 'full', or 'companion', got {profile!r}"
        )

    cif_path = Path(path)
    doc = gemmi.cif.read_file(str(cif_path))
    if len(doc) == 0:
        raise ValidationError(f"{cif_path.name}: mmCIF file contains no data blocks")
    blocks = list(doc)

    def _block_is_companion(tbls: dict[str, dict[str, list[object]]]) -> bool:
        return (
            ("atom_site" not in tbls and "ma_model_list" not in tbls)
            if profile == "auto"
            else profile == "companion"
        )

    block_tables = [_tables_from_block(b) for b in blocks]
    any_companion = any(_block_is_companion(t) for t in block_tables)
    all_companion = all(_block_is_companion(t) for t in block_tables)
    if any_companion and not all_companion:
        raise ValidationError(
            f"{cif_path.name}: mixed companion and full data blocks in one file"
        )
    if all_companion:
        for b, tbls in zip(blocks, block_tables):
            if "atom_site" in tbls or "ma_model_list" in tbls:
                raise ValidationError(
                    f"{cif_path.name} ({b.name}): companion profile forbids "
                    "atom_site and ma_model_list"
                )
            forbidden = sorted(
                k
                for k in tbls
                if k.startswith(("ma_qa_metric", "ma_energy_estimates"))
            )
            if forbidden:
                raise ValidationError(
                    f"{cif_path.name} ({b.name}): companion profile forbids "
                    f"model-linked tables: {', '.join(forbidden)}"
                )
        active_dict = (
            companion_dict
            if companion_dict is not None
            else companion_dictionary(full_dict)
        )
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

    # Check unique ordinal_id across all tables that carry one.
    for name, cols in tables.items():
        if "ordinal_id" in cols:
            seen_ord: set[object] = set()
            for oid in cols["ordinal_id"]:
                if oid in seen_ord:
                    raise ValidationError(
                        f"{name}: duplicate ordinal_id {oid!r}"
                    )
                seen_ord.add(oid)

    # Chains, entity types, non-polymer components, and polymer sequence (_entity_poly_seq.num >= 1).
    chains = {r["id"]: r["entity_id"] for r in _rows(tables, "struct_asym")}
    entity_types = {
        str(r["id"]): str(r["type"])
        for r in _rows(tables, "entity")
        if _present(r.get("id")) and _present(r.get("type"))
    }
    nonpoly_comps: dict[str, str] = {}
    for row in _rows(tables, "pdbx_entity_nonpoly"):
        if _present(row.get("entity_id")) and _present(row.get("comp_id")):
            nonpoly_comps[str(row["entity_id"])] = str(row["comp_id"])
    residues: set[tuple[str, int, str]] = set()
    entity_seq_nums: dict[str, set[int]] = {}
    for row in _rows(tables, "entity_poly_seq"):
        eid = row["entity_id"]
        num = _parse_int(
            row["num"], f"entity_poly_seq (entity_id={eid}, mon_id={row['mon_id']})"
        )
        if num < 1:
            raise ValidationError(
                f"entity_poly_seq (entity_id={eid}): num must be >= 1, got {num}"
            )
        residues.add((eid, num, row["mon_id"]))
        entity_seq_nums.setdefault(eid, set()).add(num)

    # Build _chem_comp_atom map if present in block.
    block_chem_comp_atoms: dict[str, set[str]] = {}
    for row in _rows(tables, "chem_comp_atom"):
        block_chem_comp_atoms.setdefault(row["comp_id"], set()).add(row["atom_id"])

    # Model list.
    model_ids: set[str] = {
        str(r["ordinal_id"]) for r in _rows(tables, "ma_model_list")
    }

    # Feature list and selection resolution.
    features: dict[str, str] = {}
    for row in _rows(tables, "ma_feature_list"):
        fid = str(row["feature_id"])
        if fid in features:
            raise ValidationError(f"ma_feature_list: duplicate feature_id {fid!r}")
        features[fid] = row["feature_type"]

    residue_positions: dict[str, set[tuple[str, int]]] = {}
    entity_instance_asyms: dict[str, set[str]] = {}
    seen_features: set[str] = set()

    def _require_feature_kind(fid: str, expected_kind: str, category: str) -> None:
        if fid not in features:
            raise ValidationError(
                f"{category}: unknown feature_id {fid!r} not in ma_feature_list"
            )
        actual_kind = features[fid]
        if actual_kind != expected_kind:
            raise ValidationError(
                f"{category} (feature_id={fid}): expected feature_type "
                f"{expected_kind!r}, got {actual_kind!r}"
            )

    # 1. _ma_poly_residue_range_feature
    for row in _rows(tables, "ma_poly_residue_range_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "residue", "ma_poly_residue_range_feature")
        asym_id = row["asym_id"]
        if asym_id not in chains:
            raise ValidationError(
                f"ma_poly_residue_range_feature (feature_id={fid}): unknown asym_id {asym_id!r}"
            )
        eid = chains[asym_id]
        if eid != row["entity_id"]:
            raise ValidationError(
                f"ma_poly_residue_range_feature (feature_id={fid}): asym_id {asym_id!r} "
                f"belongs to entity {eid!r}, got entity_id {row['entity_id']!r}"
            )
        first = _parse_int(
            row["seq_id_begin"],
            f"ma_poly_residue_range_feature (feature_id={fid}).seq_id_begin",
        )
        last = _parse_int(
            row["seq_id_end"],
            f"ma_poly_residue_range_feature (feature_id={fid}).seq_id_end",
        )
        if first < 1 or first > last:
            raise ValidationError(
                f"ma_poly_residue_range_feature (feature_id={fid}): require "
                f"1 <= seq_id_begin <= seq_id_end, got {first}..{last}"
            )
        valid_nums = entity_seq_nums.get(eid, set())
        missing_nums = sorted(set(range(first, last + 1)) - valid_nums)
        if missing_nums:
            raise ValidationError(
                f"ma_poly_residue_range_feature (feature_id={fid}): positions "
                f"{missing_nums} not found in entity_poly_seq for entity {eid!r}"
            )
        residue_positions.setdefault(fid, set()).update(
            (asym_id, n) for n in range(first, last + 1)
        )

    # 2. _ma_poly_residue_feature
    for row in _rows(tables, "ma_poly_residue_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "residue", "ma_poly_residue_feature")
        asym_id = row["label_asym_id"]
        if asym_id not in chains:
            raise ValidationError(
                f"ma_poly_residue_feature (feature_id={fid}): unknown label_asym_id {asym_id!r}"
            )
        eid = chains[asym_id]
        if _present(row.get("label_entity_id")) and row["label_entity_id"] != eid:
            raise ValidationError(
                f"ma_poly_residue_feature (feature_id={fid}): label_asym_id {asym_id!r} "
                f"belongs to entity {eid!r}, got label_entity_id {row['label_entity_id']!r}"
            )
        seq_id = _parse_int(
            row["label_seq_id"],
            f"ma_poly_residue_feature (feature_id={fid}).label_seq_id",
        )
        if seq_id < 1:
            raise ValidationError(
                f"ma_poly_residue_feature (feature_id={fid}): label_seq_id must be >= 1, "
                f"got {seq_id}"
            )
        comp_id = row["label_comp_id"]
        if (eid, seq_id, comp_id) not in residues:
            raise ValidationError(
                f"ma_poly_residue_feature (feature_id={fid}): residue "
                f"(entity={eid!r}, seq_id={seq_id}, comp_id={comp_id!r}) not found in entity_poly_seq"
            )
        residue_positions.setdefault(fid, set()).add((asym_id, seq_id))

    # 3. _ma_poly_atom_feature
    for row in _rows(tables, "ma_poly_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_poly_atom_feature")
        asym_id = row["asym_id"]
        if asym_id not in chains:
            raise ValidationError(
                f"ma_poly_atom_feature (feature_id={fid}): unknown asym_id {asym_id!r}"
            )
        eid = chains[asym_id]
        if eid != row["entity_id"]:
            raise ValidationError(
                f"ma_poly_atom_feature (feature_id={fid}): asym_id {asym_id!r} "
                f"belongs to entity {eid!r}, got entity_id {row['entity_id']!r}"
            )
        seq_id = _parse_int(
            row["seq_id"], f"ma_poly_atom_feature (feature_id={fid}).seq_id"
        )
        if seq_id < 1:
            raise ValidationError(
                f"ma_poly_atom_feature (feature_id={fid}): seq_id must be >= 1, got {seq_id}"
            )
        comp_id = row["comp_id"]
        atom_id = row["atom_id"]
        if (eid, seq_id, comp_id) not in residues:
            raise ValidationError(
                f"ma_poly_atom_feature (feature_id={fid}): residue "
                f"(entity={eid!r}, seq_id={seq_id}, comp_id={comp_id!r}) not found in entity_poly_seq"
            )
        _validate_atom_identity(
            comp_id,
            atom_id,
            block_chem_comp_atoms,
            ccd_atoms,
            f"ma_poly_atom_feature (feature_id={fid}, asym_id={asym_id}, seq_id={seq_id})",
        )

    # 4. _ma_non_poly_atom_feature
    for row in _rows(tables, "ma_non_poly_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_non_poly_atom_feature")
        asym_id = row["asym_id"]
        if asym_id not in chains:
            raise ValidationError(
                f"ma_non_poly_atom_feature (feature_id={fid}): unknown asym_id {asym_id!r}"
            )
        eid = chains[asym_id]
        if eid != row["entity_id"]:
            raise ValidationError(
                f"ma_non_poly_atom_feature (feature_id={fid}): asym_id {asym_id!r} "
                f"belongs to entity {eid!r}, got entity_id {row['entity_id']!r}"
            )
        etype = entity_types.get(str(eid))
        if etype == "polymer":
            raise ValidationError(
                f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} is a polymer "
                "(use ma_poly_atom_feature instead)"
            )
        comp_id = row["comp_id"]
        expected_comp = nonpoly_comps.get(str(eid))
        if expected_comp is None:
            raise ValidationError(
                f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} not found "
                "in pdbx_entity_nonpoly"
            )
        if expected_comp != comp_id:
            raise ValidationError(
                f"ma_non_poly_atom_feature (feature_id={fid}): entity {eid!r} maps to "
                f"comp_id {expected_comp!r} in pdbx_entity_nonpoly, got {comp_id!r}"
            )
        atom_id = row["atom_id"]
        _validate_atom_identity(
            comp_id,
            atom_id,
            block_chem_comp_atoms,
            ccd_atoms,
            f"ma_non_poly_atom_feature (feature_id={fid}, asym_id={asym_id}, comp_id={comp_id})",
        )

    # 5. _ma_atom_feature
    for row in _rows(tables, "ma_atom_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "atom", "ma_atom_feature")

    # 6. _ma_entity_instance_feature
    for row in _rows(tables, "ma_entity_instance_feature"):
        fid = str(row["feature_id"])
        seen_features.add(fid)
        _require_feature_kind(fid, "entity instance", "ma_entity_instance_feature")
        asym_id = row["label_asym_id"]
        if asym_id not in chains:
            raise ValidationError(
                f"ma_entity_instance_feature (feature_id={fid}): unknown label_asym_id {asym_id!r}"
            )
        entity_instance_asyms.setdefault(fid, set()).add(asym_id)

    unpopulated = sorted(set(features) - seen_features)
    if unpopulated:
        raise ValidationError(
            f"ma_feature_list: feature_id(s) have no selection rows: {', '.join(unpopulated)}"
        )

    # Design conditions (_ma_design_condition).
    conditions: dict[str, str] = {}
    condition_model: dict[str, str | None] = {}
    condition_is_restraint: dict[str, bool] = {}
    for row in _rows(tables, "ma_design_condition"):
        cid = str(row["id"])
        if cid in conditions:
            raise ValidationError(f"ma_design_condition: duplicate condition id {cid!r}")
        ctype = row["type"]
        conditions[cid] = ctype
        has_other_details = _present(row.get("type_other_details"))
        if ctype == "other":
            if not has_other_details:
                raise ValidationError(
                    f"ma_design_condition (condition_id={cid}, type='other'): "
                    "type_other_details is required when type is 'other'"
                )
        elif has_other_details:
            raise ValidationError(
                f"ma_design_condition (condition_id={cid}, type={ctype!r}): "
                "type_other_details is only allowed when type is 'other'"
            )
        has_data = _present(row.get("data_id"))
        has_restraint = _present(row.get("restraint_id"))
        if has_data == has_restraint:
            raise ValidationError(
                f"ma_design_condition (condition_id={cid}, type={ctype!r}): "
                "must set exactly one of data_id or restraint_id"
            )
        if ctype != "other":
            expects_restraint = ctype in _RESTRAINT_CONDITION_TYPES
            if has_restraint != expects_restraint:
                expected_col = "restraint_id" if expects_restraint else "data_id"
                raise ValidationError(
                    f"ma_design_condition (condition_id={cid}, type={ctype!r}): "
                    f"expected {expected_col} for condition type {ctype!r}"
                )
        condition_is_restraint[cid] = has_restraint
        raw_model = row.get("model_id")
        condition_model[cid] = str(raw_model) if _present(raw_model) else None

    def _require_condition(cid: str, category: str) -> str:
        if cid not in conditions:
            raise ValidationError(
                f"{category}: unknown condition_id {cid!r} not in ma_design_condition"
            )
        return conditions[cid]

    def _require_allowed_feature(
        cid: str, ctype: str, fid: str, category: str
    ) -> None:
        if fid not in features:
            raise ValidationError(
                f"{category} (condition_id={cid}): unknown feature_id {fid!r}"
            )
        ftype = features[fid]
        allowed = _ALLOWED_FEATURE_TYPES.get(ctype)
        if allowed is not None and ftype not in allowed:
            allowed_str = ", ".join(sorted(allowed))
            raise ValidationError(
                f"{category} (condition_id={cid}, type={ctype!r}, feature_id={fid}): "
                f"feature_type {ftype!r} is not allowed (expected one of: {allowed_str})"
            )

    # Position restraints (_ma_design_position_restraint).
    for row in _rows(tables, "ma_design_position_restraint"):
        cid = str(row["condition_id"])
        fid = str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_position_restraint")
        context = (
            f"ma_design_position_restraint (condition_id={cid}, feature_id={fid})"
        )
        if ctype not in _POSITION_CONDITION_TYPES and not (
            ctype == "other" and condition_is_restraint[cid]
        ):
            raise ValidationError(
                f"{context}: condition type {ctype!r} is not a position restraint"
            )
        _require_allowed_feature(cid, ctype, fid, "ma_design_position_restraint")
        for axis in ("x", "y", "z"):
            _parse_float(row.get(axis), f"{context}.{axis}")
        internal = ctype == "internal_coordinate"
        has_frame = _present(row.get("frame_group_id"))
        if internal:
            if not has_frame:
                raise ValidationError(
                    f"{context}: internal_coordinate requires frame_group_id >= 1"
                )
            frame_gid = _parse_int(row.get("frame_group_id"), f"{context}.frame_group_id")
            if frame_gid < 1:
                raise ValidationError(
                    f"{context}: frame_group_id must be >= 1, got {frame_gid}"
                )
        elif has_frame:
            if ctype == "other":
                frame_gid = _parse_int(
                    row.get("frame_group_id"), f"{context}.frame_group_id"
                )
                if frame_gid < 1:
                    raise ValidationError(
                        f"{context}: frame_group_id must be >= 1, got {frame_gid}"
                    )
            else:
                raise ValidationError(
                    f"{context}: frame_group_id is only allowed for internal_coordinate, "
                    f"got {row.get('frame_group_id')!r}"
                )

    # Template mappings for coordinate_source checks.
    template_mappings: dict[str, tuple[str, int, int]] = {}
    for row in _rows(tables, "ma_target_template_poly_mapping"):
        mid = str(row["id"])
        t_asym = row["target_asym_id"]
        t_begin = _parse_int(
            row["target_seq_id_begin"],
            f"ma_target_template_poly_mapping (id={mid}).target_seq_id_begin",
        )
        t_end = _parse_int(
            row["target_seq_id_end"],
            f"ma_target_template_poly_mapping (id={mid}).target_seq_id_end",
        )
        if t_begin < 1 or t_begin > t_end:
            raise ValidationError(
                f"ma_target_template_poly_mapping (id={mid}): require "
                f"1 <= target_seq_id_begin <= target_seq_id_end, got {t_begin}..{t_end}"
            )
        template_mappings[mid] = (t_asym, t_begin, t_end)

    # Feature conditions (_ma_design_feature_condition).
    per_condition_probs: dict[tuple[str, tuple[str, int]], dict[str, float]] = {}
    shared_prob_sums: dict[tuple[str, int], float] = {}
    model_prob_sums: dict[tuple[str, tuple[str, int]], float] = {}
    prob_positions: set[tuple[str, int]] = set()
    prob_models: set[str] = set(model_ids)

    for row in _rows(tables, "ma_design_feature_condition"):
        cid = str(row["condition_id"])
        fid = str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_feature_condition")
        context = (
            f"ma_design_feature_condition (condition_id={cid}, type={ctype!r}, feature_id={fid})"
        )
        if (
            ctype in _POSITION_CONDITION_TYPES
            or ctype in _PAIR_CONDITION_TYPES
            or ctype == "symmetry"
            or (ctype == "other" and condition_is_restraint[cid])
        ):
            raise ValidationError(
                f"{context}: condition type {ctype!r} does not belong in ma_design_feature_condition"
            )
        _require_allowed_feature(cid, ctype, fid, "ma_design_feature_condition")

        if ctype in ("sequence", "sequence_allow", "sequence_disallow"):
            if not _present(row.get("comp_id")):
                raise ValidationError(f"{context}: {ctype} requires comp_id")

        has_prob = _present(row.get("probability"))
        if has_prob and ctype != "sequence_probability":
            raise ValidationError(
                f"{context}: probability is only valid for condition type "
                f"'sequence_probability', got {ctype!r}"
            )
        if ctype == "sequence_probability":
            if not has_prob:
                raise ValidationError(
                    f"{context}: sequence_probability requires probability"
                )
            if not _present(row.get("comp_id")):
                raise ValidationError(
                    f"{context}: sequence_probability requires comp_id"
                )
            comp_id = str(row["comp_id"])
            value = _parse_float(row.get("probability"), f"{context}.probability")
            if not (0.0 <= value <= 1.0):
                raise ValidationError(
                    f"{context}: probability must be in [0, 1], got {value}"
                )
            c_model = condition_model[cid]
            for pos in residue_positions.get(fid, ()):
                prob_positions.add(pos)
                cond_values = per_condition_probs.setdefault((cid, pos), {})
                if comp_id in cond_values:
                    raise ValidationError(
                        f"{context}: duplicate probability for comp_id={comp_id!r} "
                        f"at residue {pos}"
                    )
                cond_values[comp_id] = value
                if c_model is None:
                    shared_prob_sums[pos] = shared_prob_sums.get(pos, 0.0) + value
                else:
                    prob_models.add(c_model)
                    key = (c_model, pos)
                    model_prob_sums[key] = model_prob_sums.get(key, 0.0) + value

        has_lmin = _present(row.get("length_min"))
        has_lmax = _present(row.get("length_max"))
        if ctype == "expandable_segment" and (not has_lmin or not has_lmax):
            raise ValidationError(
                f"{context}: expandable_segment requires both length_min and length_max"
            )
        if has_lmin or has_lmax:
            lmin = (
                _parse_int(row.get("length_min"), f"{context}.length_min")
                if has_lmin
                else None
            )
            lmax = (
                _parse_int(row.get("length_max"), f"{context}.length_max")
                if has_lmax
                else None
            )
            if lmin is not None and lmin < 0:
                raise ValidationError(
                    f"{context}: length_min must be >= 0, got {lmin}"
                )
            if lmax is not None and lmax < 0:
                raise ValidationError(
                    f"{context}: length_max must be >= 0, got {lmax}"
                )
            if lmin is not None and lmax is not None and lmin > lmax:
                raise ValidationError(
                    f"{context}: require length_min <= length_max, got {lmin}..{lmax}"
                )

        has_mapping = _present(row.get("template_mapping_id"))
        if ctype == "coordinate_source" or has_mapping:
            if not has_mapping:
                raise ValidationError(
                    f"{context}: coordinate_source requires template_mapping_id"
                )
            mapping_id = str(row["template_mapping_id"])
            if mapping_id not in template_mappings:
                raise ValidationError(
                    f"{context}: unknown template_mapping_id {mapping_id!r}"
                )
            target_asym, target_begin, target_end = template_mappings[mapping_id]
            selected = residue_positions.get(fid, set())
            if not selected:
                raise ValidationError(
                    f"{context}: selected feature has no residue positions to match "
                    f"template_mapping_id={mapping_id}"
                )
            outside = sorted(
                (asym_id, seq_id)
                for asym_id, seq_id in selected
                if asym_id != target_asym or not (target_begin <= seq_id <= target_end)
            )
            if outside:
                raise ValidationError(
                    f"{context}: selected position(s) {outside} lie outside "
                    f"template_mapping_id={mapping_id} target range "
                    f"{target_asym}:{target_begin}..{target_end}"
                )

    # Cross-condition probability sum check per (model_scope, asym_id, seq_id).
    for pos in sorted(prob_positions):
        shared_total = shared_prob_sums.get(pos, 0.0)
        if shared_total > 1.0 + 1e-6:
            raise ValidationError(
                f"sequence_probability at residue {pos} (shared scope): "
                f"total probability {shared_total:.6f} exceeds 1.0"
            )
        for mid in sorted(prob_models):
            total = shared_total + model_prob_sums.get((mid, pos), 0.0)
            if total > 1.0 + 1e-6:
                raise ValidationError(
                    f"sequence_probability at residue {pos} (model_id={mid}): "
                    f"total probability {total:.6f} exceeds 1.0"
                )

    # Pair restraints (_ma_design_pair_restraint).
    for row in _rows(tables, "ma_design_pair_restraint"):
        cid = str(row["condition_id"])
        f1 = str(row["feature_id_1"])
        f2 = str(row["feature_id_2"])
        ctype = _require_condition(cid, "ma_design_pair_restraint")
        context = (
            f"ma_design_pair_restraint (condition_id={cid}, type={ctype!r}, "
            f"features=({f1}, {f2}))"
        )
        if ctype not in _PAIR_CONDITION_TYPES and not (
            ctype == "other" and condition_is_restraint[cid]
        ):
            raise ValidationError(
                f"{context}: condition type {ctype!r} is not a pair restraint"
            )
        if f1 == f2:
            raise ValidationError(
                f"{context}: feature_id_1 and feature_id_2 must be distinct"
            )
        _require_allowed_feature(cid, ctype, f1, "ma_design_pair_restraint")
        _require_allowed_feature(cid, ctype, f2, "ma_design_pair_restraint")

        has_target = _present(row.get("target_distance"))
        has_lower = _present(row.get("distance_lower_limit"))
        has_upper = _present(row.get("distance_upper_limit"))
        target = (
            _parse_float(row.get("target_distance"), f"{context}.target_distance")
            if has_target
            else None
        )
        lower = (
            _parse_float(
                row.get("distance_lower_limit"), f"{context}.distance_lower_limit"
            )
            if has_lower
            else None
        )
        upper = (
            _parse_float(
                row.get("distance_upper_limit"), f"{context}.distance_upper_limit"
            )
            if has_upper
            else None
        )
        if target is not None and target < 0.0:
            raise ValidationError(
                f"{context}: target_distance must be >= 0, got {target}"
            )
        if lower is not None and lower < 0.0:
            raise ValidationError(
                f"{context}: distance_lower_limit must be >= 0, got {lower}"
            )
        if upper is not None and upper < 0.0:
            raise ValidationError(
                f"{context}: distance_upper_limit must be >= 0, got {upper}"
            )
        if lower is not None and upper is not None and lower > upper:
            raise ValidationError(
                f"{context}: require distance_lower_limit <= distance_upper_limit, got {lower}..{upper}"
            )
        if ctype == "distance" and has_target == (has_lower or has_upper):
            raise ValidationError(
                f"{context}: distance restraint requires either target_distance "
                "or distance_lower_limit/distance_upper_limit (not both and not neither)"
            )

    # Metric links (_ma_design_metric_link): unique (metric_id, condition_id, relation_type).
    seen_metric_links: set[tuple[str, str, str]] = set()
    for row in _rows(tables, "ma_design_metric_link"):
        link_key = (
            str(row["metric_id"]),
            str(row["condition_id"]),
            str(row["relation_type"]),
        )
        if link_key in seen_metric_links:
            raise ValidationError(
                f"ma_design_metric_link: duplicate (metric_id, condition_id, relation_type) "
                f"tuple {link_key}"
            )
        seen_metric_links.add(link_key)

    # Symmetry validation (_ma_design_symmetry & PDBx assembly tables).
    sym_requests: dict[str, tuple[dict, int, set[str]]] = {}
    for row in _rows(tables, "ma_design_symmetry"):
        cid = str(row["condition_id"])
        fid = str(row["feature_id"])
        ctype = _require_condition(cid, "ma_design_symmetry")
        if ctype != "symmetry":
            raise ValidationError(
                f"ma_design_symmetry (condition_id={cid}): expected condition type "
                f"'symmetry', got {ctype!r}"
            )
        _require_allowed_feature(cid, "symmetry", fid, "ma_design_symmetry")
        if cid in sym_requests:
            raise ValidationError(
                f"ma_design_symmetry: duplicate symmetry request for condition_id={cid}"
            )
        expected_ops = _expected_symmetry_ops(row)
        ref_asyms = entity_instance_asyms.get(fid, set())
        if not ref_asyms:
            raise ValidationError(
                f"ma_design_symmetry (condition_id={cid}, feature_id={fid}): "
                "reference unit feature has no entity instance chains"
            )
        sym_requests[cid] = (row, expected_ops, ref_asyms)

    operators: set[str] = set()
    oper_rows: dict[str, dict[str, object]] = {}
    for r in _rows(tables, "pdbx_struct_oper_list"):
        oid = str(r["id"])
        operators.add(oid)
        oper_rows[oid] = r

    # Pre-parse _pdbx_struct_assembly_gen grouped by assembly_id.
    assembly_gens: dict[str, list[tuple[set[str], set[str], set[tuple[str, ...]]]]] = {}
    for row in _rows(tables, "pdbx_struct_assembly_gen"):
        asm_id = str(row["assembly_id"])
        asyms = {
            a.strip() for a in str(row["asym_id_list"]).split(",") if a.strip()
        }
        ref_op_ids, op_tuples = _parse_oper_expression(
            row["oper_expression"],
            f"pdbx_struct_assembly_gen (assembly_id={asm_id})",
        )
        missing_ops = sorted(ref_op_ids - operators)
        if missing_ops:
            raise ValidationError(
                f"pdbx_struct_assembly_gen (assembly_id={asm_id}): unknown oper_id(s) "
                f"{missing_ops} not in pdbx_struct_oper_list"
            )
        assembly_gens.setdefault(asm_id, []).append((asyms, ref_op_ids, op_tuples))

    # Check requested symmetry against realized PDBx assembly generation.
    parsed_oper_transforms: dict[str, _Transform | None] = {}

    def _effective_transforms(
        op_tuples: set[tuple[str, ...]], context: str
    ) -> list[_Transform] | None:
        transforms: list[_Transform] = []
        for combo in sorted(op_tuples):
            combo_tr = _IDENTITY_TRANSFORM
            for oid in combo:
                if oid not in parsed_oper_transforms:
                    parsed_oper_transforms[oid] = _parse_oper_transform(
                        oper_rows[oid],
                        f"pdbx_struct_oper_list (id={oid})",
                    )
                tr = parsed_oper_transforms[oid]
                if tr is None:
                    return None
                combo_tr = _compose_transforms(combo_tr, tr)
            transforms.append(combo_tr)
        return _dedup_transforms(transforms)

    for cid, (request, expected_ops, ref_asyms) in sym_requests.items():
        if not assembly_gens:
            continue
        symbol = str(request["symbol"])
        ref_entity_counts: dict[str, int] = {}
        for asym_id in ref_asyms:
            eid = str(chains[asym_id])
            ref_entity_counts[eid] = ref_entity_counts.get(eid, 0) + 1

        matched_any = False
        consistent = False
        observed_summary: list[str] = []
        for asm_id, gens in assembly_gens.items():
            asm_ops: set[tuple[str, ...]] = set()
            asm_asyms: set[str] = set()
            expanded_entity_counts: dict[str, int] = {}
            for asyms, _, op_tuples in gens:
                asm_asyms.update(asyms)
                if asyms & ref_asyms:
                    asm_ops.update(op_tuples)
                n_gen_ops = len(op_tuples)
                for asym_id in asyms:
                    eid = str(chains.get(asym_id, ""))
                    expanded_entity_counts[eid] = (
                        expanded_entity_counts.get(eid, 0) + n_gen_ops
                    )
            if not asm_ops:
                continue
            matched_any = True
            eff_transforms = _effective_transforms(
                asm_ops, f"assembly_id={asm_id}"
            )
            n_distinct_ops = (
                len(eff_transforms) if eff_transforms is not None else len(asm_ops)
            )
            if asm_asyms <= ref_asyms:
                if n_distinct_ops != expected_ops:
                    observed_summary.append(
                        f"assembly_id={asm_id}: {n_distinct_ops} distinct ops on reference unit"
                    )
                elif (
                    eff_transforms is not None
                    and symbol in ("C", "D", "T", "O", "I")
                    and not _is_closed_group(eff_transforms)
                ):
                    observed_summary.append(
                        f"assembly_id={asm_id}: {n_distinct_ops} ops do not form a closed "
                        f"proper point group containing identity"
                    )
                elif (
                    eff_transforms is not None
                    and symbol == "H"
                    and not any(
                        _transforms_close(tr, _IDENTITY_TRANSFORM)
                        for tr in eff_transforms
                    )
                ):
                    observed_summary.append(
                        f"assembly_id={asm_id}: helical operations missing identity operator"
                    )
                else:
                    consistent = True
            else:
                has_valid_op_count = 1 <= n_distinct_ops <= expected_ops
                has_enough_copies = all(
                    expanded_entity_counts.get(eid, 0) >= expected_ops * rcount
                    for eid, rcount in ref_entity_counts.items()
                )
                if has_valid_op_count and has_enough_copies:
                    consistent = True
                else:
                    observed_summary.append(
                        f"assembly_id={asm_id}: {n_distinct_ops} distinct ops on reference unit, "
                        f"expanded entity counts={expanded_entity_counts}"
                    )
        if not matched_any:
            raise ValidationError(
                f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r}): "
                f"pdbx_struct_assembly_gen is present but no assembly references "
                f"repeating unit chains {sorted(ref_asyms)}"
            )
        if not consistent:
            raise ValidationError(
                f"ma_design_symmetry (condition_id={cid}, symbol={symbol!r}): "
                f"expected {expected_ops} symmetry operations, found {'; '.join(observed_summary)}"
            )


def _xyz(row: Mapping[str, object], prefix: str = "Cartn_") -> list[float]:
    return [float(str(row[prefix + axis])) for axis in ("x", "y", "z")]


def _expand_single_assembly(
    block: gemmi.cif.Block, fixture_name: str
) -> tuple[int, set[tuple[float, float, float]]]:
    structure = gemmi.make_structure_from_block(block)
    if len(structure.assemblies) != 1:
        raise ValidationError(
            f"{fixture_name}: expected 1 assembly, got {len(structure.assemblies)}"
        )
    assembly = gemmi.make_assembly(
        structure.assemblies[0], structure[0], gemmi.HowToNameCopiedChain.AddNumber
    )
    positions = {
        (round(atom.pos.x, 5), round(atom.pos.y, 5), round(atom.pos.z, 5))
        for chain in assembly
        for res in chain
        for atom in res
    }
    return len(assembly), positions


def validate_fixture_expectations(
    path: str | Path, block: gemmi.cif.Block
) -> None:
    """Verify worked-example numeric and structural fixture expectations.

    Args:
        path: Path to the worked-example CIF file.
        block: Parsed ``gemmi.cif.Block`` for the file.

    Raises:
        ValidationError: If any fixture-specific expectation is violated.
    """
    name = Path(path).name
    tables = _tables_from_block(block)

    if name.startswith("profile1_") or block.name == "design_input":
        pos_rows = _rows(tables, "ma_design_position_restraint")
        coords = {tuple(_xyz(r, "")) for r in pos_rows}
        expected_coords = {(0.0, 0.0, 0.0), (2.0, 0.0, 0.0)}
        if coords != expected_coords:
            raise ValidationError(
                f"{name}: expected coordinate targets {expected_coords}, got {coords}"
            )
        return

    if name.startswith("profile2_") or block.name == "segment_mapping":
        template = _rows(tables, "ma_template_poly_segment")[0]
        mapping = _rows(tables, "ma_target_template_poly_mapping")[0]
        for end in ("begin", "end"):
            offset = int(template["residue_number_" + end]) - int(
                mapping["target_seq_id_" + end]
            )
            if offset != 16:
                raise ValidationError(
                    f"{name}: expected template/target offset +16 at {end}, got {offset}"
                )
        coords = {r["id"]: _xyz(r) for r in _rows(tables, "atom_site")}
        atoms = {r["feature_id"]: r["atom_id"] for r in _rows(tables, "ma_atom_feature")}
        targets = _rows(tables, "ma_design_position_restraint")
        if len(targets) != 2:
            raise ValidationError(
                f"{name}: expected 2 position restraint targets, got {len(targets)}"
            )
        # For two points, optimal rigid alignment splits the length difference equally.
        actual = math.dist(*(coords[atoms[r["feature_id"]]] for r in targets))
        expected = math.dist(*(_xyz(r, "") for r in targets))
        reported = float(_rows(tables, "ma_qa_metric_global")[0]["metric_value"])
        computed = abs(actual - expected) / 2.0
        if not math.isclose(computed, reported, abs_tol=1e-6):
            raise ValidationError(
                f"{name}: expected two-point rigid-fit RMSD {computed:.6f}, "
                f"got reported metric_value {reported:.6f}"
            )
        return

    if name.startswith("profile3_") or block.name == "sequence_only":
        probs = {
            r["comp_id"]: float(r["probability"])
            for r in _rows(tables, "ma_design_feature_condition")
        }
        if not (
            math.isclose(probs.get("MET", -1.0), 0.8, abs_tol=1e-9)
            and math.isclose(probs.get("LEU", -1.0), 0.0, abs_tol=1e-9)
        ):
            raise ValidationError(
                f"{name}: expected MET=0.8 and LEU=0.0, got {probs}"
            )
        return

    if name.startswith("profile4_") or block.name == "design_refold":
        pair = _rows(tables, "ma_design_pair_restraint")[0]
        limits = (
            float(pair["distance_lower_limit"]),
            float(pair["distance_upper_limit"]),
        )
        sites = {r["feature_id"]: r for r in _rows(tables, "ma_poly_atom_feature")}
        atom_sites = _rows(tables, "atom_site")
        scores = _rows(tables, "ma_qa_metric_feature_pairwise")
        expected_models = {
            str(r["ordinal_id"]) for r in _rows(tables, "ma_model_list")
        }
        scored_models = {str(r["model_id"]) for r in scores}
        if expected_models != {"1", "2"} or scored_models != expected_models:
            raise ValidationError(
                f"{name}: expected pairwise QA scores for models {sorted(expected_models)} "
                f"(design and refold), got {sorted(scored_models)}"
            )
        expected_violations = {"1": 0.0, "2": 1.0}
        for score in scores:
            mid = str(score["model_id"])
            points = []
            for key in ("feature_id_1", "feature_id_2"):
                if score[key] != pair[key]:
                    raise ValidationError(
                        f"{name} (model_id={mid}): QA score {key}={score[key]!r} "
                        f"does not match restraint {pair[key]!r}"
                    )
                site = sites[score[key]]
                matches = [
                    _xyz(r)
                    for r in atom_sites
                    if str(r["pdbx_PDB_model_num"]) == mid
                    and all(
                        r["label_" + k] == site[k]
                        for k in ("asym_id", "seq_id", "comp_id", "atom_id")
                    )
                ]
                if len(matches) != 1:
                    raise ValidationError(
                        f"{name} (model_id={mid}, feature_id={score[key]}): "
                        f"expected 1 matching atom_site, found {len(matches)}"
                    )
                points.extend(matches)
            distance = math.dist(*points)
            violation = max(0.0, limits[0] - distance, distance - limits[1])
            reported = float(score["metric_value"])
            if not math.isclose(violation, reported, abs_tol=1e-6):
                raise ValidationError(
                    f"{name} (model_id={mid}): computed violation {violation:.6f} "
                    f"does not match reported metric_value {reported:.6f}"
                )
            if not math.isclose(reported, expected_violations[mid], abs_tol=1e-6):
                raise ValidationError(
                    f"{name} (model_id={mid}): expected violation "
                    f"{expected_violations[mid]}, got {reported}"
                )
        return

    if name.startswith("profile5_") or block.name == "cyclic":
        chain_count, positions = _expand_single_assembly(block, name)
        expected = {
            (1, 0, 0),
            (2, 0, 0),
            (-0.5, 0.86603, 0),
            (-0.5, -0.86603, 0),
            (-1, 1.73205, 0),
            (-1, -1.73205, 0),
            (0, 0, 3),
        }
        if positions != expected or chain_count != len(expected):
            raise ValidationError(
                f"{name}: expected {len(expected)} chains at {sorted(expected)}, "
                f"got {chain_count} chains at {sorted(positions)}"
            )
        return

    if name.startswith("profile6_") or block.name == "helix":
        sym = _rows(tables, "ma_design_symmetry")[0]
        rot = _parse_float(
            sym.get("rotation_per_n_subunits"),
            f"{name}: ma_design_symmetry.rotation_per_n_subunits",
        )
        rise = _parse_float(
            sym.get("rise_per_n_subunits"),
            f"{name}: ma_design_symmetry.rise_per_n_subunits",
        )
        n_ops = _parse_int(
            sym.get("number_of_operations"),
            f"{name}: ma_design_symmetry.number_of_operations",
        )
        if not (
            sym["symbol"] == "H"
            and n_ops == 4
            and math.isclose(rot, 90.0, abs_tol=1e-6)
            and math.isclose(rise, 2.0, abs_tol=1e-6)
        ):
            raise ValidationError(
                f"{name}: expected H symmetry with +90 deg rotation, +2 A rise, 4 ops; "
                f"got symbol={sym['symbol']!r}, rot={rot}, rise={rise}, n_ops={n_ops}"
            )
        if "pdbx_helical_symmetry" in tables:
            hrow = _rows(tables, "pdbx_helical_symmetry")[0]
            h_rot = _parse_float(
                hrow.get("rotation_per_n_subunits"),
                f"{name}: pdbx_helical_symmetry.rotation_per_n_subunits",
            )
            h_rise = _parse_float(
                hrow.get("rise_per_n_subunits"),
                f"{name}: pdbx_helical_symmetry.rise_per_n_subunits",
            )
            if not (
                math.isclose(h_rot, 90.0, abs_tol=1e-6)
                and math.isclose(h_rise, 2.0, abs_tol=1e-6)
            ):
                raise ValidationError(
                    f"{name}: expected pdbx_helical_symmetry +90 deg / +2 A, "
                    f"got rot={h_rot}, rise={h_rise}"
                )
        chain_count, positions = _expand_single_assembly(block, name)
        expected = {(1, 0, 0), (0, 1, 2), (-1, 0, 4), (0, -1, 6)}
        if positions != expected or chain_count != len(expected):
            raise ValidationError(
                f"{name}: expected {len(expected)} chains at {sorted(expected)}, "
                f"got {chain_count} chains at {sorted(positions)}"
            )
        return


def main(argv: list[str] | None = None) -> int:
    """Validate all six worked examples against the supplied dictionary path."""
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 1:
        raise SystemExit("Usage: python validate.py <path/to/mmcif_ma.dic>")
    with open(args[0]) as dictionary:
        full = ihm.dictionary.read(dictionary)
    companion = companion_dictionary(full)
    examples = sorted(Path(__file__).parent.glob("profile*.cif"))
    if len(examples) != 6:
        raise ValidationError(f"Expected 6 worked examples, found {len(examples)}")
    for example in examples:
        block = validate_entry(example, full, companion)
        validate_fixture_expectations(example, block)
        print("PASS", example.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
