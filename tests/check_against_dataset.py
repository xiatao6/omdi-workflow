"""Compare the workflow output with the production fusion ids stored in the Zenodo dataset.

Usage (from the repository root, after downloading and unzipping the dataset):
    python tests/check_against_dataset.py path/to/data/scenarios [--config configs/production_run.json]

For every scenario file S*.jsonl the script runs src/soap_xtal_fusion.py and reports, per record,
whether the computed fusion_id equals the column v7_fusion_id (empty = not fused in production).

configs/production_run.json (default) is the exact production configuration (pymatgen backend)
and reproduces 470 of 482 rows. configs/article_xtalcomp.json uses the same SOAP thresholds with
XtalComp; it is stricter on strained lattices and accepts fewer S3 pairs (see docs/limitations.md).
Agreement shows that the code reproduces the production decisions; it is not a measure of accuracy.
"""
import argparse
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import soap_xtal_fusion as f  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("scenarios", type=Path)
    ap.add_argument("--config", type=Path, default=ROOT / "configs" / "production_run.json")
    a = ap.parse_args()
    tmp = Path(tempfile.mkdtemp())
    total = [0, 0]
    for p in sorted(a.scenarios.glob("S*.jsonl")):
        rows = [json.loads(line) for line in p.open(encoding="utf-8") if line.strip()]
        res = f.run(f.parse_args(["--config", str(a.config), "--input", str(p), "--output", str(tmp / "o.json")]))
        got = {u: e["fusion_id"] for e in res["entities"] for u in e["members"]}
        diff = sorted({r["group_key"] for r in rows if got.get(r["sample_id"]) != r.get("v7_fusion_id")})
        same = sum(got.get(r["sample_id"]) == r.get("v7_fusion_id") for r in rows)
        total[0] += same
        total[1] += len(rows)
        print(f"{p.stem:32s} records={len(rows):4d} fusion_id equal to v7: {same}/{len(rows)}"
              f"  structure calls={res['structure_compare_calls']}")
        for g in diff:
            print(f"    differs: group {g}")
    print(f"total: {total[0]}/{total[1]} ({a.config.name})")


if __name__ == "__main__":
    main()
