# Output schema (JSON)

| key | content |
|---|---|
| version | code version |
| config | every parameter value used (input/output reduced to file names) |
| effective_structure_comparison | backend and tolerances actually used. xtalcomp: cart_tol_angstrom, angle_tol_degree, reduce_to_primitive; pymatgen: ltol, stol, angle_tol, primitive_cell, scale |
| input_records / eligible_records | number of input lines / records that passed eligibility |
| ineligible_records | `[{sample_id, reason}]` |
| soap_clusters | Layer-1 clusters: `[{soap_fusion_id, members}]` |
| entities | fused groups: `[{fusion_id, soap_fusion_id, member_count, members, info, evidence, members_without_structure}]` |
| unfused_records | eligible records that are in no fused group |
| structure_status | per record compared in Layer 2: `ok`, `missing`, or `unparsable: <error type>` |
| structure_compare_calls | number of distinct structure pairs compared |
| structure_comparisons | log of every comparison: `{a, b, match, error}` |
| note | reminder that outputs are algorithm outputs, not ground truth |

`fusion_id` and `info` are defined exactly as in the production writer, so they can be compared with `v7_fusion_id` in the dataset.
