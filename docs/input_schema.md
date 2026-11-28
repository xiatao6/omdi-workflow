# Input schema (JSONL, one record per line, UTF-8)

| field | type | required | notes |
|---|---|---|---|
| sample_id | string | yes | unique record id (= `unique_identification` in the platform); also sets the processing order |
| category_label | string | yes | selects the tolerance path, the energy exemption, and is part of the fusion id |
| formula | string | yes | used for the single-metal test |
| reduce_formula | string | yes | bucket key |
| natoms | integer | exact path; non-exempt categories | bucket key on the exact path; divisor for the energy per atom |
| dimension | integer | tolerance path | 3 = bulk |
| energy | float (eV) | non-exempt categories | total energy, used for the energy gate |
| soap_fingerprint | array of float | yes | 105 values in the dataset |
| soap_norm | float | no | stored norm; used if positive, otherwise recomputed |
| crystal_structure | string or object | no | platform structure JSON (`lattice_matrix` or `lattice_parameters`, `atomic_positions`); preferred if present |
| structure | object | no | converted structure `{"lattice_matrix": 3×3 Å, "species": [...], "frac_coords": [[x,y,z]]}`, used if `crystal_structure` is absent |

Structure conventions:

- Lattice vectors are the rows of the matrix, in Å.
- `frac_coords` are fractional. Sites given by `x, y, z` or `coords` are Cartesian only if marked with `cartesian: true`.
- A structure without a lattice is treated as a molecule and placed in an orthorhombic box with 10 Å padding, as in production.

Any other fields in the dataset JSONL are ignored by the code, for example provenance or `v7_fusion_id`.
