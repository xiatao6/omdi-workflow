# Limitations

1. **Parameter values.** The reported results were produced with τc = 0.99999, τg = 0.015, δE = 0.1 eV/atom and `cluster_mode` (StructureMatcher ltol = stol = 0.01, no primitive-cell reduction, no volume scaling). These settings are in `configs/production_run.json`.
   - The built-in defaults of the script (τc = 0.9999, τg = 0.15, ltol = stol = 0.05, with primitive-cell reduction and scaling) are provided in `configs/script_defaults.json`.
   - These defaults are **not** the settings of the reported run.
2. **Structure backend.** Structure comparison uses pymatgen `StructureMatcher`. The script also has an option for the XtalComp program, but that backend was not used for the reported results and is not included here.
   - pymatgen tolerances are fractional: `ltol` is relative to the lattice lengths and `stol` is normalised by (V/n)^(1/3).
   - XtalComp tolerances are Cartesian. The two sets of numbers are therefore not interchangeable.
3. **Bucket dependence.** Greedy complete-link clustering depends on which records share a bucket and on their order (sorted ids).
   - Running the code on a subset of a bucket can therefore give different groups from the full run.
   - In the dataset this is the most likely cause of the only disagreement: 12 Ru records in S2.
     - Production processed Ru as one bucket of more than 12,000 records, using a separate run (`--only-reduce-formula Ru`) with the same decision parameters. In that run, many Ru SOAP clusters were large (up to more than 200 members), went through the star path, and were rejected.
     - In the sample, the same records form small clusters that pass structure verification.
     - The full Ru bucket is not part of the release, so this explanation cannot be checked record by record from the released data.
   - All other released records reproduce the production `fusion_id` exactly (`MANIFEST.json → v7_consistency`).
4. **Energy gate.** The gate compares total energy per atom. It assumes that energies of the same category were computed with comparable settings, and this is not checked. Records in non-exempt categories with no energy are ineligible.
5. **Comparison errors and missing structures.**
   - A comparison error is treated as "not matched".
   - A member without a structure is attached to a verified group when its fingerprint equals the group seed's. Such members are listed in `members_without_structure`.
   - A cluster whose fingerprints are all identical is kept even if no structure is available.
6. **Single-metal rule.** The single-metal test checks the formula for non-metal symbols as substrings. As a result, Co, Cu, Ni, Pt, Pd, Fe, Ir, Os, Sn, Ba and similar elements are not treated as single metals. The rule is kept unchanged so that production decisions are reproduced.
7. **Descriptor limits.** The descriptor uses finite truncation, mu2 compression and structure-level averaging, so distinct structures can have identical or nearly identical fingerprints. For this reason SOAP screening only proposes candidates (S4 and S5 in the dataset show this).
   - The exact-fingerprint shortcut accepts identical fingerprints without a structure comparison.
8. **Not evaluated.** Threshold sensitivity, transferability of the SOAP settings across material domains, and accuracy against an independent reference have not been evaluated. Agreement with the production run measures consistency, not accuracy.
9. **Scale.** The code runs in one process and holds all input records in memory. It is intended for samples, not for full-database runs.
