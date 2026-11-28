# OMDI SOAP + structure fusion workflow

A minimal, runnable workflow for **structure-based entity linkage of materials records**, the entity-resolution component of OMDI (Object-Centred Materials Data Integration). It has two layers:

1. **SOAP fingerprint screening** proposes candidate groups.
2. **Crystal-structure verification** decides which candidates are fused.

This repository is the Code/Workflow Availability component of the Method Article *Object-Centred Materials Data Integration in the Precision Chemistry Data Platform* (Data Express in Materials). The representative dataset is archived on Zenodo: [10.5281/zenodo.24627854](https://doi.org/10.5281/zenodo.24627854). Repository: <https://github.com/xiatao6/omdi-workflow>.

> **Relation to the production pipeline.** `src/soap_xtal_fusion.py` is a line-by-line port of the decision functions of the production script `fusion_mat_soap_xtalcomp7.py` and its structure layer `XtalComp3.py`. Only infrastructure was removed: database access, the per-formula scan and checkpoints, batched writing, thread pools, connection keep-alive and throttling. None of these affect a fusion decision. The fusion id is computed exactly as in production, so outputs can be compared record by record with the production ids stored in the dataset (`v7_fusion_id`).

## 1. Install

Tested with Python 3.13.7, numpy 2.3.2, scipy 1.16.2, pymatgen 2025.10.7, spglib 2.6.0, ase 3.26.0 and dscribe 2.1.2; XtalComp compiled with the C++ compiler of ziglang 0.17.1 (any C++11 compiler works).

```bash
python -m venv .venv && . .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

`ase` and `dscribe` are needed only to recompute SOAP fingerprints (`src/soap_fingerprint.py`).

Build the XtalComp structure comparator once (about 1 min; uses the C++ compiler shipped in the `ziglang` wheel, or g++/clang++ if present, and the spglib library from the `spglib` wheel):

```bash
python native/xtalcomp/build.py        # -> native/xtalcomp/build/xtalcomp_cli(.exe)
```

`native/xtalcomp/vendor/` contains the unmodified XtalComp sources (D. C. Lonie, BSD-3-Clause, see `vendor/COPYING`; Lonie & Zurek, *Comput. Phys. Commun.* 183, 690 (2012)). `native/xtalcomp/xtalcomp_cli.cpp` is a small JSON wrapper around `XtalComp::compare`.

## 2. Quick start (about 30 s)

```bash
python src/soap_xtal_fusion.py --config configs/article_xtalcomp.json \
       --input examples/synthetic_example.jsonl --output my_output.json
python tests/test_demo.py              # XtalComp; compares with expected_outputs/
python tests/test_demo.py --pymatgen   # same check with the pymatgen backend (no compilation needed)
```

Both backends give the identical result on the synthetic example.

The synthetic example has 42 records and exercises every decision path:

| records | path | result |
|---|---|---|
| `al_fcc_a`, `al_fcc_b` | tolerance path, SOAP pass, same structure (b given in the platform `crystal_structure` format) | `complete_link_verified` |
| `al_bcc` | SOAP pass, different structure | not fused |
| `al_fcc_hiE` | same structure, energy differs by 0.5 eV/atom | not fused (energy gate) |
| `mgo_a`, `mgo_b` | exact path, identical fingerprints | `exact_fingerprint_shortcut` |
| `mgo_16` | identical fingerprint, different atom count | not fused (different exact bucket) |
| `cs_nostruct_a/b` | SOAP pass, no structures, fingerprints not identical | not fused |
| `bad_fp`, `no_energy` | zero-norm fingerprint; missing energy in a non-exempt category | ineligible |
| `au_00`…`au_30` | 31-member SOAP cluster (> 30) with two bcc outliers | `star_then_pairwise_refined` (29 members) |

## 3. Reproduce the production decisions on the Zenodo dataset

```bash
python tests/check_against_dataset.py path/to/dataset/scenarios
```

For each scenario the script runs the workflow and counts the records whose computed `fusion_id` equals `v7_fusion_id`. The results for dataset v1.0.0 are in the dataset's `MANIFEST.json → v7_consistency`.

| config | structure backend | rows equal to `v7_fusion_id` |
|---|---|---|
| `production_run.json` (default of this check; exact production configuration) | pymatgen | **470 / 482**; the 12 that differ are Ru records in S2 (section 7) |
| `article_xtalcomp.json` (`--config configs/article_xtalcomp.json`) | XtalComp | 463 / 482; in addition, XtalComp rejects 7 S3 records (Ag4, Au4, Ru38) whose lattices differ by up to ~2 % / 2.4° and that pymatgen accepted (docs/limitations.md, item 2) |

Both configurations use the same SOAP thresholds (τc = 0.99999, τg = 0.015) and therefore the same SOAP candidate clusters; only the structure decision differs.

## 4. Workflow

```
crystal structure ─► src/soap_fingerprint.py (DScribe SOAP, 105-d) ─► fingerprint + norm
                                         │
JSONL records ─► eligibility: fingerprint + reduce_formula; non-exempt categories also energy + natoms
                                         │
path:   tolerance = single-metal formula OR (dimension = 3 AND category in allow list)
        exact     = everything else
bucket: tolerance → reduce_formula      exact → reduce_formula + natoms + fingerprint
                                         │
Layer 1, SOAP screening: greedy complete-link inside each bucket (seed = smallest unused id)
   pair condition = same reduce_formula (+ natoms unless both tolerance)
                  AND energy gate (skipped if either record is energy-exempt; else |ΔE/atom| < 0.1 eV)
                  AND fingerprint test (tolerance: gap ≤ τg AND cos ≥ τc ; exact: identical)
                                         │
Layer 2, structure confirmation (XtalComp; pymatgen StructureMatcher optional) per SOAP cluster:
   all fingerprints identical        → exact_fingerprint_shortcut (no structure comparison)
   < 2 parsable structures           → kept only if all fingerprints identical (fallback), else dropped
   size ≤ 30                         → greedy complete-link on structure matches
   size > 30                         → star check vs smallest id; greedy pairwise tightening if ≤ 48 pass
   members without structure         → attached only if their fingerprint equals the group seed's
                                         │
fused groups: fusion_id = sha256(sorted "category-uid" list), member_count, evidence label
```

See `docs/algorithm.md` for the exact definitions, and `docs/input_schema.md` / `docs/output_schema.md` for the formats.

## 5. Parameters

### SOAP descriptor (`src/soap_fingerprint.py`)

| parameter | value |
|---|---|
| species | fixed baseline Z = 1–103 (H–Lr) |
| r_cut | 6.0 Å |
| n_max / l_max | 6 / 4 |
| sigma | 0.5 Å |
| rbf | `gto` |
| periodic | true |
| average | `inner` (one vector per structure) |
| compression | `mu2` → dimension 21 × 5 = 105, independent of the number of species |
| weighting | none |
| precision | float64 |

The stored norm is the L2 norm of the raw vector. Structures without a valid lattice are centred in 10 Å of vacuum.

### Screening and verification

| key (command-line option) | `article_xtalcomp.json` (**default; as in the article**) | `production_run.json` (exact production run) | `script_defaults.json` (built-in defaults; S4/S5 selection only) | meaning |
|---|---|---|---|---|
| threshold (`--threshold`) | **0.99999** | **0.99999** | 0.9999 | SOAP cosine threshold τc |
| norm_gap_tol (`--norm-gap-tol`) | **0.015** | **0.015** | 0.15 | relative norm-gap threshold τg |
| energy_per_atom_tol | 0.1 eV/atom | 0.1 eV/atom | 0.1 eV/atom | energy gate δE |
| energy_exempt_category_labels | crystal, MOF, condensed state | same | same | categories without an energy comparison |
| fuzzy_soap_allow_category_labels | surface, crystal, condensed state, MP material | same | same | categories eligible for the tolerance path (dimension = 3) |
| xtal_backend | **xtalcomp** | pymatgen | pymatgen | structure comparison backend |
| cluster_mode | false | true | false | pymatgen only: cart_tol = 0.01, no primitive-cell reduction, no volume scaling |
| cart_tol / angle_tol | 0.05 Å / 5° (Cartesian) | (0.01 via cluster_mode) / 5° | 0.05 / 5° | XtalComp: Cartesian tolerance; pymatgen: `ltol = stol = cart_tol`, `angle_tol = max(angle_tol, 1°)` |
| reduce to primitive | on (Niggli) | off | on | |
| xtal_skip_exact_fp | true | true | true | accept identical-fingerprint clusters without structure comparison |
| xtal_star_threshold | 30 | 30 | 30 | above this cluster size, use the star path |
| pairwise_refine / pairwise_refine_max_n | true / 48 | true / 48 | true / 48 | greedy pairwise tightening after the star step |

Options on the command line override values from the config file. The production command line was:

```
fusion_mat_soap_xtalcomp7.py ... --energy-per-atom-tol 0.1 --threshold 0.99999 --norm-gap-tol 0.015 --cluster-mode ...
```

All other decision parameters were left at the script defaults, so the production structure backend was pymatgen `StructureMatcher`. `article_xtalcomp.json` keeps the production SOAP thresholds and replaces the structure backend with XtalComp, as described in the article.

### Option added for this release

`--strict-fingerprint` (default on) rejects non-finite, zero-norm or mixed-length fingerprints, as described in the article. The production script did not check these conditions, but none of the released records is affected.

## 6. Evidence labels

| label | meaning |
|---|---|
| `exact_fingerprint_shortcut` | all fingerprints identical; accepted without structure comparison |
| `complete_link_verified` | every pair of members with a structure matched |
| `star_then_pairwise_refined` | star check, then greedy tightening so that every pair matched |
| `star_only` | star check only (star set larger than `pairwise_refine_max_n`); non-reference pairs not verified |
| `fingerprint_fallback_no_structure` | fewer than two parsable structures, but all fingerprints identical |
| `fingerprint_fallback_no_structure_match` | no structural group formed, but all fingerprints identical |

`members_without_structure` lists members that were attached because their fingerprint equals the group seed's, not by structure comparison.

## 7. Limitations

See `docs/limitations.md`. In particular, greedy complete-link results depend on the whole bucket. A subset of a bucket can therefore give different groups from the full run. This is the most likely cause of the only disagreement in the dataset: 12 Ru records in S2.

## 8. Licence, citation and acknowledgement

- Code is released under the MIT licence (see `LICENSE`). Copyright: State Key Laboratory of Precision and Intelligent Chemistry, USTC.
- Dependencies keep their own licences.
- Please cite the article and this software (`CITATION.cff`).
- The AI-driven experiments, simulations and model training were performed on the robotic AI-Scientist platform of the Chinese Academy of Sciences.
