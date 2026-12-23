# Design conditions and adherence in ModelCIF

Working Group draft against ModelCIF 1.4.9. The component adds nine optional categories. The two local generators include it for review. The release dictionaries, model types and `_atom_site` definitions are unchanged.

A condition records what was requested. A [ModelCIF feature](https://mmcif.wwpdb.org/dictionaries/mmcif_ma.dic/Categories/ma_feature_list.html) identifies the selection. A QA value records what a particular model achieved. For example, the same two atom features can define a 4–6 Å restraint and two model-specific measurements of its violation.

## Represent a request

| Question | Category and rule |
| --- | --- |
| Which components? | Define a feature once in `_ma_feature_list`. Use `_ma_atom_feature` for existing sites, `_ma_poly_residue_feature` for individual residues and `_ma_entity_instance_feature` for chains. Multiple rows for a feature form a union. |
| What if the selection spans a segment or has no coordinates? | The proposed `_ma_poly_residue_range_feature` uses inclusive label sequence positions in one entity instance. The proposed `_ma_poly_atom_feature` identifies a polymer atom by entity, asym, sequence, component and atom name, including across models. |
| What was requested? | `_ma_design_condition` identifies the property, optional enforcement and model scope. Link exactly one of `data_id` for a non-restraint or `restraint_id` for a spatial or pair request. The latter resolves through `_ma_restraints` to `_ma_data`. Omit model scope for a shared request. |
| Which value applies? | `_ma_design_feature_condition` links a feature to an identity, probability, class, group, segment length interval or existing target–template mapping. `_ma_design_position_restraint` holds an absolute point, a point in a movable frame or a centroid. |
| Which two features? | `_ma_design_pair_restraint` names two endpoints. Supply a target distance or inclusive bounds in Å, or a state for an interaction. For sets specify ANY or ALL over candidate pairs. Store symmetric pairs once and preserve donor-to-acceptor order for directed requests. |
| Which assembly? | `_ma_design_symmetry` selects the repeating unit and requested geometry. Optional `_ma_design_symmetry_member` rows map each explicit chain feature to its source, copy, operator and model, or identify a component retained once. |
| Was it satisfied? | `_ma_design_metric_link` associates a `_ma_qa_metric` definition with a condition as adherence, violation or coverage. Values remain in the applicable ModelCIF QA tables. |

The two selection proposals follow the IHM [polymer range](https://mmcif.wwpdb.org/dictionaries/mmcif_ihm_ext.dic/Categories/ihm_poly_residue_feature.html) and [polymer atom](https://mmcif.wwpdb.org/dictionaries/mmcif_ihm_ext.dic/Categories/ihm_poly_atom_feature.html) patterns. They share the existing ModelCIF feature IDs and types. See the [range discussion](https://github.com/ihmwg/ModelCIF/issues/21#issuecomment-2505019560) and [IHM feature-pair distance restraints](https://mmcif.wwpdb.org/dictionaries/mmcif_ihm_ext.dic/Categories/ihm_derived_distance_restraint.html).

## Interpretation

- Resolve each asym ID through `_struct_asym`. Check every sequence position against the same entity in `_entity_poly_seq`. Split disjoint segments, gaps and chain changes into separate rows. Site IDs are opaque. Preserve source numbering with `_ma_template_poly_segment` and `_ma_target_template_poly_mapping`. A coordinate-source request references that mapping.
- Omitted conditions impose no request. A probability of zero explicitly excludes an identity. Values lie in [0, 1] and specified probabilities at a position sum to at most one. Use CIF `?` for unknown and `.` for inapplicable. Coordinates require complete finite triples in Å. A positive frame ID groups internal targets that move together. A frame without materialized targets uses a coordinate-group request.
- Keep observed helices, sheets and connections in `_struct_conf`, `_struct_sheet_range` and `_struct_conn`. Use existing QA tables for confidence and `_ma_entry_associated_files` for external scores or structures. A sequence-only or unplaced input is a companion CIF with targets and optional requests. It has no structural model, model-linked scores or dummy coordinates. A full ModelCIF entry still requires the model and protocol.
- Point requests use C or D with the order, or T, O or I. Helices use signed rotation in degrees and rise in Å per stated divisor, circular symmetry, dyad flag and finite operation count. Only describe realized symmetry in [PDBx point](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_point_symmetry.html) or [helical](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_helical_symmetry.html) categories when justified by the model.
- Retain explicit chains with the identity operation. Apply [assembly generation](https://mmcif.wwpdb.org/dictionaries/mmcif_pdbx_v50.dic/Categories/pdbx_struct_assembly_gen.html) to the reference unit only for missing copies. Given absolute frames F, deposit the relative action `F_i @ inverse(F_reference)`. Operator IDs need not equal copy IDs. Distinguish modeled and generated members of an expanded file. Keep run-specific settings in software parameters.

## Executable examples

| File | What to check |
| --- | --- |
| [Unplaced input](profile1_design_spec.cif) | Sequence and atom targets resolve without sites. |
| [Segment and adherence](profile2_vhh_cdr_adherence.cif) | Source 17–18 maps to 1–2. A range requests a sheet. The two-point rigid fit gives 0 Å RMSD. |
| [Sequence companion](profile3_sequence_only.cif) | MET has probability 0.8 and LEU is explicitly excluded. Other identities remain unspecified. |
| [Design and refold](profile4_design_refold.cif) | Distances of 5 and 7 Å yield violations of 0 and 1 Å. |
| [C3 assembly](profile5_cyclic.cif) | A/B and C/D are explicit. Apply operator 3 to A/B. Keep L once for seven chains. |
| [Helical assembly](profile6_helical.cif) | Four operations with +90° rotation and +2 Å rise yield z = 0, 2, 4, 6 Å. |

From the repository root, initialize the pinned submodule and install the dictionary utilities, python-ihm and Gemmi. Build into a temporary directory.

```sh
git submodule update --init --recursive
out=$(mktemp -d)
for name in mmcif_ma mmcif_ma_ext; do
    build_dict_cli --op build --input_dict_path "$PWD/base/$name-generator-local.dic" \
        --output_dict_path "$out/$name.dic" --cleanup
done
python dictionary_documentation/proposals/design_annotations/validate.py "$out/mmcif_ma.dic"
python dictionary_documentation/proposals/design_annotations/test_validate.py "$out/mmcif_ma.dic"
```

Validation is split into two layers in [`validate.py`](validate.py), with positive and negative regression checks in [`test_validate.py`](test_validate.py) (also runnable via `MODELCIF_DICT="$out/mmcif_ma.dic" pytest dictionary_documentation/proposals/design_annotations/test_validate.py` and invariant under `python -O`):

- **Normative dictionary, profile, and semantic checks (`validate_entry`)**: reusable across any design entry. Profile detection checks for the absence of `_atom_site` and `_ma_model_list` (or uses an explicit `profile="full"` or `profile="companion"`). Full entries validate strictly against the assembled `mmcif_ma.dic`, while companion entries relax `ma_model_list` and `ma_protocol_step` in memory and forbid coordinate or model-linked QA/energy tables. Semantic checks enforce DDL2 numeric ranges (`_item_range`), feature resolution across all five selection tables (including `_ma_poly_residue_feature`), chemical atom identity for `_ma_poly_atom_feature`, condition-to-feature type compatibility, template-mapping coverage for `coordinate_source`, cross-condition `sequence_probability` sums per model scope, unique `(metric_id, condition_id, relation_type)` metric links, and point/helical symmetry operator and member consistency.
- **Worked-example fixture checks (`validate_fixture_expectations`)**: synthetic assertions specific to the six bundled fixtures, including the +16 template offset and 0 Å rigid-fit RMSD in `profile2`, presence and values of both design (0 Å) and refold (1 Å) violations in `profile4`, the 7-chain C3 assembly coordinates in `profile5`, and the +90° / +2 Å 4-operation helical coordinates in `profile6`.

## Open questions for the Working Group

1. **Shared feature additions and naming**: Should `_ma_poly_residue_range_feature` and `_ma_poly_atom_feature` live in the shared ModelCIF feature component? If adopted, should their column names follow ModelCIF's `label_*` convention (as in `_ma_poly_residue_feature`) or IHM's unprefixed names, should composite `_pdbx_item_linked_group` definitions bind `(entity_id, seq_id, comp_id)` and `(comp_id, atom_id)` tuples, and should a non-polymer atom selector be added alongside `_ma_poly_atom_feature`?
2. **Formal companion input profile**: Should coordinate-free design specifications be formalized as an official ModelCIF companion validation profile that omits `ma_model_list` and `ma_protocol_step` while prohibiting model coordinates and model-linked QA/energy categories?
3. **Coordinate-free chain selection**: `_ma_entity_instance_feature.label_asym_id` currently references `_atom_site.label_asym_id`, which prevents coordinate-free companion entries from expressing chain-level or symmetry requests without coordinates. Should `_ma_entity_instance_feature.label_asym_id` be re-parented to `_struct_asym.id` or complemented by a `_struct_asym`-backed selector?
4. **Overlapping `sequence_probability` distributions**: How should multiple overlapping `sequence_probability` conditions targeting the same residue be scoped and combined, especially when shared (`model_id` omitted) and model-specific conditions coexist?

Custom transforms, quasi-symmetry, dataset-wide annotation vocabularies and sequence-only scoring remain future work.
