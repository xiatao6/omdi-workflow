"""Reproducibility check: run the workflow on the synthetic example and compare with expected_outputs.

Usage:  python tests/test_demo.py              (from the repository root; XtalComp backend, default)
        python tests/test_demo.py --pymatgen   (production backend, needs no compiled program)
Exit 0 = identical entities, fusion ids, evidence labels and ineligible records.
Both backends give the same result on the synthetic example.
"""
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXPECTED = ROOT / "expected_outputs" / "synthetic_example.json"
OUT = ROOT / "my_output.json"


def key(res):
    ents = sorted((e["fusion_id"], tuple(e["members"]), e["evidence"]) for e in res["entities"])
    return ents, sorted(r["sample_id"] for r in res["ineligible_records"]), res["unfused_records"]


def main():
    config = "production_run.json" if "--pymatgen" in sys.argv else "article_xtalcomp.json"
    subprocess.run([sys.executable, str(ROOT / "src" / "soap_xtal_fusion.py"),
                    "--config", str(ROOT / "configs" / config),
                    "--input", str(ROOT / "examples" / "synthetic_example.jsonl"),
                    "--output", str(OUT)], check=True)
    got = json.loads(OUT.read_text(encoding="utf-8"))
    exp = json.loads(EXPECTED.read_text(encoding="utf-8"))
    if key(got) != key(exp):
        print(f"FAIL ({config}): output differs from expected_outputs/synthetic_example.json")
        sys.exit(1)
    ev = sorted({e["evidence"] for e in got["entities"]})
    print(f"PASS ({config}, backend={got['effective_structure_comparison']['backend']}): "
          f"{len(got['entities'])} entities ({', '.join(ev)}), "
          f"{len(got['ineligible_records'])} ineligible, {got['structure_compare_calls']} structure calls "
          f"- identical to expected output")


if __name__ == "__main__":
    main()
