# Limitations

1. **Parameter values.** The SOAP screening uses τc = 0.99999, τg = 0.015 and δE = 0.1 eV/atom, the values of the production run, in both `configs/article_xtalcomp.json` (default) and `configs/production_run.json`.
   - The built-in defaults of the production script (τc = 0.9999, τg = 0.15) are kept in `configs/script_defaults.json` only because scenarios S4 and S5 were selected with them (item 10). They were **not** used for any reported result.
2. **Structure backend.** The default backend is XtalComp, as described in the article. The production run that produced the released `v7_fusion_id` values used pymatgen `StructureMatcher` (`cluster_mode`: ltol = stol = 0.01, no primitive-cell reduction, no scaling); `configs/production_run.json` reproduces it.
   - pymatgen tolerances are fractional: `ltol` is relative to the lattice lengths and `stol` is normalised by (V/n)^(1/3). XtalComp tolerances are Cartesian (Å) and it compares Niggli-reduced cells within an angle tolerance. The two sets of numbers are therefore not interchangeable.
   - The two backends can disagree on strained or relaxed cells. In the dataset, XtalComp (0.05 Å, 5°) rejects 7 of the 11 S3 records that production accepted: Ag4 and Au4 pairs whose cubic cells differ by 0.1–0.6 % in volume, and Ru38 pairs whose cells differ by about 1–2 % in length and 2.4° in angle. Ag4 and Au4 match at XtalComp tolerances of 0.2 Å and 0.1 Å; Ru38 does not match at any tested tolerance up to 1 Å, while pymatgen gives an RMS displacement below 0.005. All other scenarios and the synthetic example give identical decisions with both backends (`MANIFEST.json → v7_consistency`).
   - `native/xtalcomp/xtalcomp_cli.cpp` fixes a parsing bug of the internal wrapper (`parse_string_key` consumed input on a non-matching key, so every request was rejected as invalid JSON). The XtalComp sources themselves are unmodified.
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
9. **Evidence labels.** The evidence labels and `members_without_structure` are produced by this code. They implement the decision-path labelling described in the article. The production fusion table stores only `fusion_id`, `info` and `member_count`, so these labels cannot be compared with stored production values.
10. **Threshold-dependent scenarios.** Dataset scenarios S4 and S5 were selected with τc = 0.9999, τg = 0.15 (`configs/script_defaults.json`). With the production thresholds (both other configs), 9 of the 10 S4 pairs already fail SOAP screening (1 pair reaches the structure check and is rejected), and S5 splits into 12 SOAP clusters of at most 15 members, so the star path is not reached (275 pairwise comparisons, all rejected). The final result is the same: nothing is fused. The star path itself is demonstrated by the synthetic example.
11. **Scale.** The code runs in one process and holds all input records in memory. It is intended for samples, not for full-database runs.
