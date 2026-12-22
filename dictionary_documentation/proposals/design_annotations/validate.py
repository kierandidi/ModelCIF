"""Validate the six examples against a locally assembled draft dictionary."""

import copy
import math
import sys
from pathlib import Path

import gemmi
import ihm.dictionary


def companion_dictionary(full):
    """Only companion inputs may omit the two deposition-specific categories."""
    draft = copy.copy(full)
    draft.categories = full.categories.copy()
    for name in ("ma_model_list", "ma_protocol_step"):
        draft.categories[name] = copy.copy(full.categories[name])
        draft.categories[name].mandatory = False
    return draft


def validate(path, full, companion):
    block = gemmi.cif.read_file(str(path)).sole_block()
    tables = {
        name[1:-1]: block.get_mmcif_category(name)
        for name in block.get_mmcif_category_names()
    }

    def rows(name):
        cols = tables.get(name, {})
        return [dict(zip(cols, row)) for row in zip(*cols.values())]

    is_input = path.name.startswith(("profile1_", "profile3_"))
    if is_input:
        assert "atom_site" not in tables and "ma_model_list" not in tables
        assert not any(
            k.startswith(("ma_qa_metric", "ma_energy_estimates")) for k in tables
        )
    with path.open() as fh:
        (companion if is_input else full).validate(fh)

    for name, cols in tables.items():
        if "ordinal_id" in cols:
            assert len(set(cols["ordinal_id"])) == len(cols["ordinal_id"]), name
    chains = {r["id"]: r["entity_id"] for r in rows("struct_asym")}
    residues = {
        (r["entity_id"], int(r["num"]), r["mon_id"]) for r in rows("entity_poly_seq")
    }
    features = {r["feature_id"]: r["feature_type"] for r in rows("ma_feature_list")}
    positions = {}
    seen = set()
    for category, kind in [
        ("ma_poly_residue_range_feature", "residue"),
        ("ma_poly_atom_feature", "atom"),
        ("ma_atom_feature", "atom"),
        ("ma_entity_instance_feature", "entity instance"),
    ]:
        for row in rows(category):
            seen.add(row["feature_id"])
            assert features[row["feature_id"]] == kind
            if "entity_id" in row:
                eid = chains[row["asym_id"]]
                assert eid == row["entity_id"]
                if kind == "residue":
                    first, last = int(row["seq_id_begin"]), int(row["seq_id_end"])
                    assert first <= last
                    positions.setdefault(row["feature_id"], set()).update(
                        (row["asym_id"], n) for n in range(first, last + 1)
                    )
                    assert set(range(first, last + 1)) <= {
                        n for e, n, _ in residues if e == eid
                    }
                else:
                    assert (eid, int(row["seq_id"]), row["comp_id"]) in residues
    assert seen == set(features)
    conditions = {r["id"]: r["type"] for r in rows("ma_design_condition")}
    assert len(conditions) == len(rows("ma_design_condition"))
    for row in rows("ma_design_condition"):
        assert bool(row.get("data_id")) != bool(row.get("restraint_id"))
        assert bool(row.get("restraint_id")) == (
            row["type"]
            in {
                "distance",
                "base_pair",
                "hbond_pair",
                "coordinate",
                "internal_coordinate",
                "centroid",
            }
        )
    probabilities = {}
    for row in rows("ma_design_position_restraint"):
        assert all(math.isfinite(float(row[k])) for k in "xyz")
        internal = conditions[row["condition_id"]] == "internal_coordinate"
        assert internal == bool(row.get("frame_group_id"))
        if internal:
            assert int(row["frame_group_id"]) > 0
    for row in rows("ma_design_feature_condition"):
        if row.get("probability"):
            value = float(row["probability"])
            assert 0 <= value <= 1
            for pos in positions[row["feature_id"]]:
                values = probabilities.setdefault((row["condition_id"], pos), {})
                assert row["comp_id"] not in values
                values[row["comp_id"]] = value
                assert sum(values.values()) <= 1 + 1e-6
        if row.get("length_min"):
            assert 0 <= int(row["length_min"]) <= int(row["length_max"])
    for row in rows("ma_design_pair_restraint"):
        assert row["feature_id_1"] != row["feature_id_2"]
        if conditions[row["condition_id"]] == "distance":
            assert bool(row.get("target_distance")) != bool(
                row.get("lower_limit") or row.get("upper_limit")
            )
            if row.get("target_distance"):
                assert float(row["target_distance"]) >= 0
            else:
                assert (
                    0
                    <= float(row.get("lower_limit") or 0)
                    <= float(row.get("upper_limit") or math.inf)
                )

    def xyz(r, prefix="Cartn_"):
        return [float(r[prefix + a]) for a in "xyz"]

    if path.name.startswith("profile2_"):
        template = rows("ma_template_poly_segment")[0]
        mapping = rows("ma_target_template_poly_mapping")[0]
        for end in ("begin", "end"):
            assert (
                int(template["residue_number_" + end])
                - int(mapping["target_seq_id_" + end])
                == 16
            )
        coords = {r["id"]: xyz(r) for r in rows("atom_site")}
        atoms = {r["feature_id"]: r["atom_id"] for r in rows("ma_atom_feature")}
        # For two points the best rigid fit leaves half the length difference at each end.
        targets = rows("ma_design_position_restraint")
        actual = math.dist(*(coords[atoms[r["feature_id"]]] for r in targets))
        expected = math.dist(*(xyz(r, "") for r in targets))
        assert math.isclose(
            abs(actual - expected) / 2,
            float(rows("ma_qa_metric_global")[0]["metric_value"]),
            abs_tol=1e-6,
        )
    if path.name.startswith("profile4_"):
        pair = rows("ma_design_pair_restraint")[0]
        limits = float(pair["lower_limit"]), float(pair["upper_limit"])
        sites = {r["feature_id"]: r for r in rows("ma_poly_atom_feature")}
        for score in rows("ma_qa_metric_feature_pairwise"):
            points = []
            for key in ("feature_id_1", "feature_id_2"):
                assert score[key] == pair[key]
                site = sites[score[key]]
                matches = [
                    xyz(r)
                    for r in rows("atom_site")
                    if r["pdbx_PDB_model_num"] == score["model_id"]
                    and all(
                        r["label_" + k] == site[k]
                        for k in ("asym_id", "seq_id", "comp_id", "atom_id")
                    )
                ]
                assert len(matches) == 1
                points.extend(matches)
            distance = math.dist(*points)
            assert max(0, limits[0] - distance, distance - limits[1]) == float(
                score["metric_value"]
            )
    if "ma_design_symmetry" in tables:
        request = rows("ma_design_symmetry")[0]
        assert features[request["feature_id"]] == "entity instance"
        operators = {r["id"] for r in rows("pdbx_struct_oper_list")}
        members = set()
        for row in rows("ma_design_symmetry_member"):
            assert row["condition_id"] == request["condition_id"]
            if row["role"] == "single":
                assert not any(
                    row.get(k) for k in ("oper_id", "copy_id", "source_feature_id")
                )
                continue
            key = row["model_id"], row["copy_id"], row["source_feature_id"]
            assert key not in members and row["oper_id"] in operators
            members.add(key)
        assert len(operators) == int(
            request.get("number_of_operations") or request["circular_symmetry"]
        )
        structure = gemmi.make_structure_from_block(block)
        assert len(structure.assemblies) == 1
        assembly = gemmi.make_assembly(
            structure.assemblies[0], structure[0], gemmi.HowToNameCopiedChain.AddNumber
        )
        positions = {
            (round(a.pos.x, 5), round(a.pos.y, 5), round(a.pos.z, 5))
            for chain in assembly
            for res in chain
            for a in res
        }
        expected = (
            {(1, 0, 0), (0, 1, 2), (-1, 0, 4), (0, -1, 6)}
            if "pdbx_helical_symmetry" in tables
            else {
                (1, 0, 0),
                (2, 0, 0),
                (-0.5, 0.86603, 0),
                (-0.5, -0.86603, 0),
                (-1, 1.73205, 0),
                (-1, -1.73205, 0),
                (0, 0, 3),
            }
        )
        assert positions == expected and len(assembly) == len(expected), positions


if __name__ == "__main__":
    with open(sys.argv[1]) as dictionary:
        full = ihm.dictionary.read(dictionary)
    companion = companion_dictionary(full)
    examples = sorted(Path(__file__).parent.glob("profile*.cif"))
    assert len(examples) == 6
    for path in examples:
        validate(path, full, companion)
        print("PASS", path.name)
