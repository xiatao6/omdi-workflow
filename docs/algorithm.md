# Algorithm

This document specifies `src/soap_xtal_fusion.py`. Every rule below is taken from the production script `fusion_mat_soap_xtalcomp7.py` (structure layer `XtalComp3.py`). The function names in brackets are the production names.

## Fingerprint (`src/soap_fingerprint.py`)

DScribe SOAP with one fixed configuration for every record:

- species baseline Z = 1–103;
- r_cut = 6.0 Å, n_max = 6, l_max = 4, sigma = 0.5 Å;
- rbf = `gto`, periodic, average = `inner`;
- compression = `mu2`, so d = 21 × 5 = 105.

Structures without a valid lattice are centred in 10 Å of vacuum. Fingerprints recomputed from the released structures agree with the stored ones to within about 1e-9.

## Notation

- Record r has fingerprint **v**ᵣ ∈ ℝ¹⁰⁵ and norm nᵣ. The stored norm is used if positive, otherwise ‖**v**ᵣ‖₂.
- cos(a,b) = **v**ₐ·**v**_b / (nₐ n_b).
- gap(a,b) = max(nₐ,n_b) / min(nₐ,n_b) − 1.
- eₐ = energyₐ / natomsₐ is the energy per atom.
- M(a,b) ∈ {true, false} is the result of the structure comparison: `XtalComp::compare` (default) or pymatgen `StructureMatcher.fit`. A comparison error counts as false.

## 1. Eligibility (`row_is_eligible`)

A record is used if:

- its `soap_fingerprint` parses, and
- `reduce_formula` is not empty, and
- when its category is **not** energy-exempt, both `energy` and `natoms` are present.

With `--strict-fingerprint` (an addition for this release), the fingerprint must also be a finite 1-D vector with non-zero norm, and all fingerprints must have the same length. Ineligible records are listed with a reason.

## 2. Path and bucket (`uses_fuzzy_soap`, `record_bucket_key`)

A record takes the **tolerance path** if either:

- its formula is a single metal (`^[A-Z][a-z]?[0-9]*$` with no substring from N, S, O, Cl, As, Ga, C, H, P, F, Br, I, B, Se, Te), or
- dimension = 3 and its category is in the allow list.

Otherwise it takes the **exact path**.

Bucket keys:

- tolerance path: `("fuzzy", reduce_formula)`;
- exact path: `("exact", reduce_formula, natoms, fingerprint)`.

Records in different buckets are never compared.

## 3. Layer 1: SOAP screening (`records_should_fuse`, `cluster_records`)

Records a and b are SOAP-compatible if all three conditions hold:

1. **Metadata.** `reduce_formula` is equal. If the two records are not both on the tolerance path, `natoms` must also be equal.
2. **Energy gate.** The gate passes if either record's category is energy-exempt. Otherwise both energies per atom must exist and |eₐ − e_b| < δE.
3. **Fingerprint.** If both records are on the tolerance path, gap(a,b) ≤ τg and cos(a,b) ≥ τc. Otherwise the fingerprints must be identical. Identity is tested on the canonical JSON of the float64 vector.

Inside each bucket, clusters are built by greedy complete-link:

1. The record with the smallest unused id is the seed.
2. The remaining records are scanned in id order. A record joins only if it is compatible with **every** current member.
3. Clusters of one record are dropped.

## 4. Layer 2: structure confirmation (`refine_soap_clusters_with_xtal`, `refine_single_soap_cluster_xtal`)

For each SOAP cluster C:

1. If every fingerprint in C is identical and `xtal_skip_exact_fp` is set, C is accepted as `exact_fingerprint_shortcut`.
2. Structures are parsed from `crystal_structure`, or from the converted `structure` field. Records with a missing or unparsable structure are excluded from comparisons.
3. If fewer than two structures are usable, C is kept only if all its fingerprints are identical.
4. If |C| ≤ `xtal_star_threshold` (30), greedy complete-link on M is applied to the members that have a structure. The procedure is the same as in step 3 of Layer 1, with M as the edge.
   - Members without a structure are attached to a group if their fingerprint equals the group seed's fingerprint.
   - If no group forms and all fingerprints are identical, C is kept.
5. If |C| > 30, the star path is used:
   - The member with the smallest id is the reference r. The star set is S = {r} ∪ {i : M(r,i)}.
   - If `pairwise_refine` is set and 2 ≤ |S| ≤ `pairwise_refine_max_n` (48), S is tightened greedily: members of S are scanned in id order and kept only if they match every kept member.
   - If |S| > 48, the star set is kept as it is.
   - Members whose fingerprint equals r's are attached.
6. Only groups with at least two members are output.

Structure comparison (`XtalComp3.structures_match`):

**XtalComp** (default, `configs/article_xtalcomp.json`). Each pair is sent as JSON (lattice rows, atomic numbers, fractional coordinates) to `native/xtalcomp/build/xtalcomp_cli`, which calls `XtalComp::compare(cell1, types1, frac1, cell2, types2, frac2, transform, cart_tol, angle_tol, reduce_to_primitive)`. XtalComp optionally reduces both cells to the primitive cell with spglib, Niggli-reduces them, compares lattice lengths and angles, enumerates cell transformations and origin shifts, and reports a match when every atom pairs with an atom of the same element within `cart_tol` Å. Settings: cart_tol = 0.05 Å, angle_tol = 5°, reduce_to_primitive = true.

**pymatgen** (`configs/production_run.json`, the production backend):

- `ltol = stol = cart_tol` and `angle_tol = max(angle_tol, 1°)`;
- `primitive_cell = not (no_reduce_primitive or cluster_mode)`;
- `scale = not (no_scale or cluster_mode)`;
- `cluster_mode` sets cart_tol to 0.01.

## 5. Fusion id

info = `",".join(sorted(f"{category_label}-{uid}" for each member))`

fusion_id = SHA-256(info)

These are the same formulas as in the production writer.

## Design notes

- SOAP screening only proposes candidates. Except for clusters whose fingerprints are all identical, a fusion is decided by structure comparison.
- Greedy complete-link depends on the processing order (sorted ids) and on which records share a bucket. It prevents merges that rest only on chains of links, but it does not give a globally optimal partition.
