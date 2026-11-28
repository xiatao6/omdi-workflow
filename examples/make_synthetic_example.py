"""Generate a small synthetic example that exercises every decision path (deterministic).

Fingerprints are synthetic 105-d vectors; structures are textbook cells. Expected results with
configs/production_run.json:

  al_fcc_a, al_fcc_b   tolerance path, SOAP pass, same fcc structure        -> complete_link_verified
                       (al_fcc_b uses the platform crystal_structure format)
  al_bcc               SOAP pass with the fcc pair, bcc structure            -> not fused (structure reject)
  al_fcc_hiE           same structure, |dE/atom| = 0.5 eV > 0.1              -> not fused (energy gate)
  mgo_a, mgo_b         exact path, identical fingerprints                    -> exact_fingerprint_shortcut
  mgo_16               identical fingerprint but natoms = 16                 -> not fused (other exact bucket)
  cs_nostruct_a/b      tolerance path, SOAP pass, no structures              -> not fused (structure unavailable)
  bad_fp               zero-norm fingerprint                                 -> ineligible
  no_energy            non-exempt category without energy                   -> ineligible
  au_00 .. au_30       31 crystal records (29 fcc + 2 bcc), one SOAP cluster
                       larger than the star threshold (30)                   -> star_then_pairwise_refined (29)
Usage: python make_synthetic_example.py   (writes synthetic_example.jsonl next to this file)
"""
import json
from pathlib import Path

import numpy as np

rng = np.random.default_rng(20260101)
D = 105


def fp(base, eps=1e-5):
    return (base + eps * rng.standard_normal(D)).round(12).tolist()


def cubic(a, species, frac):
    return {"lattice_matrix": [[a, 0, 0], [0, a, 0], [0, 0, a]], "species": species, "frac_coords": frac}


def platform(a, species, frac):
    """Same cell in the platform crystal_structure JSON format."""
    return json.dumps({"lattice_parameters": {"a": a, "b": a, "c": a, "alpha": 90, "beta": 90, "gamma": 90},
                       "atomic_positions": [{"element": s, "frac_coords": c} for s, c in zip(species, frac)]})


FCC = [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]
BCC = [[0, 0, 0], [0.5, 0.5, 0.5]]
ROCK = FCC + [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5], [0.5, 0.5, 0.5]]
al, mgo, cs, au = (rng.random(D) + 0.5 for _ in range(4))
mgo_fp = mgo.round(12).tolist()


def rec(sid, cat, formula, red, natoms, dim, energy, f, structure=None, crystal_structure=None):
    r = dict(sample_id=sid, category_label=cat, formula=formula, reduce_formula=red, natoms=natoms,
             dimension=dim, energy=energy, soap_fingerprint=f)
    if structure is not None:
        r["structure"] = structure
    if crystal_structure is not None:
        r["crystal_structure"] = crystal_structure
    return r


shift = [[x + 0.001 for x in p] for p in FCC]
records = [
    rec("al_fcc_a", "dwd_physical_surface", "Al4", "Al", 4, 3, -14.96, fp(al), cubic(4.05, ["Al"] * 4, FCC)),
    rec("al_fcc_b", "dwd_physical_surface", "Al4", "Al", 4, 3, -14.95, fp(al),
        crystal_structure=platform(4.05, ["Al"] * 4, shift)),
    rec("al_bcc", "dwd_physical_surface", "Al2", "Al", 2, 3, -7.40, fp(al), cubic(3.24, ["Al"] * 2, BCC)),
    rec("al_fcc_hiE", "dwd_physical_surface", "Al4", "Al", 4, 3, -12.96, fp(al), cubic(4.05, ["Al"] * 4, FCC)),
    rec("mgo_a", "dwd_catalytic", "Mg4O4", "MgO", 8, 3, -47.80, mgo_fp, cubic(4.21, ["Mg"] * 4 + ["O"] * 4, ROCK)),
    rec("mgo_b", "dwd_catalytic", "Mg4O4", "MgO", 8, 3, -47.81, mgo_fp, cubic(4.21, ["Mg"] * 4 + ["O"] * 4, ROCK)),
    rec("mgo_16", "dwd_catalytic", "Mg8O8", "MgO", 16, 3, -95.60, mgo_fp, None),
    rec("cs_nostruct_a", "dwd_condensed_state", "Ga2Se2", "GaSe", 4, 3, None, fp(cs)),
    rec("cs_nostruct_b", "dwd_condensed_state", "Ga2Se2", "GaSe", 4, 3, None, fp(cs)),
    rec("bad_fp", "dwd_catalytic", "Mg4O4", "MgO", 8, 3, -47.80, [0.0] * D),
    rec("no_energy", "dwd_catalytic", "Mg4O4", "MgO", 8, 3, None, mgo_fp),
]
for k in range(31):
    bcc = k in (7, 19)
    struct = cubic(3.30, ["Au"] * 2, BCC) if bcc else cubic(4.08, ["Au"] * 4, [[x + 0.0005 * k for x in p] for p in FCC])
    records.append(rec(f"au_{k:02d}", "dwd_crystal", "Au2" if bcc else "Au4", "Au", 2 if bcc else 4, 3, None,
                       fp(au), struct))

out = Path(__file__).resolve().parent / "synthetic_example.jsonl"
out.write_text("\n".join(json.dumps(r) for r in records) + "\n", encoding="utf-8")
print(f"wrote {len(records)} records -> {out.name}")
