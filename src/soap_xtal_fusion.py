#!/usr/bin/env python3
"""Minimal offline SOAP + structure two-layer fusion, ported from the production script
``fusion_mat_soap_xtalcomp7.py`` (with its structure layer ``XtalComp3.py``).

The production decision functions are reproduced one-to-one. Database access, the per-formula
scan/checkpoint, batched writing, thread pools, connection keep-alive and throttling are
removed; none of them change a fusion decision. Input is JSONL, output is JSON.

Layer 1 - SOAP screening (per record pair, greedy complete-link inside each bucket)
  eligibility : soap_fingerprint + reduce_formula; non-exempt categories also need energy + natoms
  path        : tolerance ("fuzzy") if single-metal formula OR (dimension = 3 AND category in allow list)
                exact otherwise
  bucket      : tolerance -> reduce_formula ; exact -> reduce_formula + natoms + fingerprint key
  energy gate : skipped if either record is in an exempt category, otherwise both need
                energy/natoms and |dE/atom| < energy_per_atom_tol
  fingerprint : tolerance -> max(n)/min(n) - 1 <= tau_g AND cos >= tau_c ; exact -> identical vectors
Layer 2 - structure confirmation (XtalComp by default; pymatgen StructureMatcher optional)
  identical fingerprints in a cluster -> accepted without structure comparison
  < 2 parsable structures             -> kept only if all fingerprints are identical
  size <= star_threshold              -> greedy complete-link on structure matches
  size >  star_threshold              -> star check vs smallest uid, then greedy pairwise
                                         tightening if the star set has <= pairwise_refine_max_n members
  members without a structure are attached only if their fingerprint equals the group seed's

fusion_id = sha256(",".join(sorted(f"{category_label}-{uid}"))) exactly as in production, so
results can be compared with the ``v7_fusion_id`` column of the dataset.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

__version__ = "1.0.0"

# Production defaults (fusion_mat_soap_xtalcomp7.py build_parser); configs/ override them.
DEFAULT_ENERGY_EXEMPT = "dwd_crystal,dwd_mof_lm,dwd_condensed_state"
DEFAULT_FUZZY_ALLOW = "dwd_physical_surface,dwd_crystal,dwd_condensed_state,dwd_mp_material"
_SINGLE_METAL_FORMULA_RE = re.compile(r"^[A-Z][a-z]?[0-9]*$")
_NON_METAL_IN_FORMULA_RE = re.compile(r"(N|S|O|Cl|As|Ga|C|H|P|F|Br|I|B|Se|Te)")


# --------------------------------------------------------------------------- normalisation
def normalize_key(value: Any) -> str | None:
    if value is None:
        return None
    text = str(value).strip()
    return text or None


def is_single_metal_formula(formula: str | None) -> bool:
    """Production rule, kept verbatim: one element symbol + optional count, and no substring
    from the non-metal list (this also excludes e.g. Co, Cu, Ni, Pt, Sn because they contain
    C, N, P or S)."""
    text = normalize_key(formula)
    if not text or not _SINGLE_METAL_FORMULA_RE.fullmatch(text):
        return False
    return _NON_METAL_IN_FORMULA_RE.search(text) is None


def normalize_dimension(value: Any) -> int | None:
    if value is None or isinstance(value, bool):
        return None
    if isinstance(value, (int, float)):
        try:
            n = int(value)
        except (ValueError, OverflowError):
            return None
        return n if n in (1, 2, 3) else None
    text = str(value).strip().lower()
    mapping = {"1": 1, "1d": 1, "1.0": 1, "一维": 1, "2": 2, "2d": 2, "2.0": 2, "二维": 2,
               "3": 3, "3d": 3, "3.0": 3, "三维": 3}
    if text in mapping:
        return mapping[text]
    try:
        n = int(float(text))
    except (ValueError, TypeError):
        return None
    return n if n in (1, 2, 3) else None


def normalize_natoms(value: Any) -> int | None:
    try:
        n = int(float(str(value).strip()))
    except (ValueError, TypeError):
        return None
    return n if n > 0 else None


def normalize_energy(value: Any) -> float | None:
    try:
        e = float(str(value).strip())
    except (ValueError, TypeError):
        return None
    return e if math.isfinite(e) else None


def parse_fingerprint_vector(raw: Any) -> np.ndarray:
    if raw is None:
        raise ValueError("soap_fingerprint is NULL")
    if isinstance(raw, str):
        text = raw.strip()
        if not text:
            raise ValueError("soap_fingerprint is empty")
        try:
            raw = json.loads(text)
        except json.JSONDecodeError:
            raw = json.loads(text.replace("'", '"'))
        if not isinstance(raw, (list, tuple)):
            raise ValueError("soap_fingerprint is not an array")
    return np.array(raw, dtype=np.float64)


def fingerprint_canonical_key(vec: np.ndarray) -> str:
    return json.dumps(vec.tolist(), separators=(",", ":"), ensure_ascii=False)


# --------------------------------------------------------------------------- records
@dataclass
class Record:
    uid: str
    category_label: str | None
    formula: str | None
    reduce_formula: str
    natoms: int | None
    dimension: int | None
    vector: np.ndarray
    norm: float
    fingerprint_key: str
    energy_per_atom: float | None
    is_single_metal: bool
    raw_structure: Any


def ineligible_reason(row: dict, exempt: frozenset[str], strict_fp: bool) -> str | None:
    """Production eligibility (row_is_eligible) plus optional strict fingerprint checks."""
    try:
        vec = parse_fingerprint_vector(row.get("soap_fingerprint"))
    except (ValueError, TypeError) as exc:
        return f"soap_fingerprint: {exc}"
    if not normalize_key(row.get("reduce_formula")):
        return "missing reduce_formula"
    if normalize_key(row.get("category_label")) not in exempt:
        if normalize_energy(row.get("energy")) is None:
            return "missing energy (category not energy-exempt)"
        if normalize_natoms(row.get("natoms")) is None:
            return "missing natoms (category not energy-exempt)"
    if strict_fp:  # article 3.2.2; production does not check these
        if vec.ndim != 1 or vec.size == 0 or not np.all(np.isfinite(vec)):
            return "fingerprint is not a finite 1-D vector"
        if float(np.linalg.norm(vec)) <= 0:
            return "zero-norm fingerprint"
    return None


def record_from_row(row: dict) -> Record:
    formula = normalize_key(row.get("formula"))
    natoms = normalize_natoms(row.get("natoms"))
    energy = normalize_energy(row.get("energy"))
    vec = parse_fingerprint_vector(row["soap_fingerprint"])
    stored = normalize_energy(row.get("soap_norm"))  # stored norm column, if given
    norm = stored if stored and stored > 0 else float(np.linalg.norm(vec))
    return Record(
        uid=str(row["sample_id"]),
        category_label=normalize_key(row.get("category_label")),
        formula=formula,
        reduce_formula=normalize_key(row["reduce_formula"]),
        natoms=natoms,
        dimension=normalize_dimension(row.get("dimension")),
        vector=vec, norm=norm, fingerprint_key=fingerprint_canonical_key(vec),
        energy_per_atom=(energy / natoms) if energy is not None and natoms is not None else None,
        is_single_metal=is_single_metal_formula(formula),
        raw_structure=row.get("crystal_structure") or row.get("structure"),
    )


# --------------------------------------------------------------------------- layer 1
@dataclass(frozen=True)
class MatchConfig:
    cos_threshold: float
    norm_gap_tol: float
    energy_per_atom_tol: float
    energy_exempt: frozenset[str]
    fuzzy_allow: frozenset[str]


def uses_fuzzy_soap(r: Record, cfg: MatchConfig) -> bool:
    if r.is_single_metal:
        return True
    if r.dimension != 3 or r.category_label is None:
        return False
    return r.category_label in cfg.fuzzy_allow


def metadata_key(r: Record, with_natoms: bool) -> tuple:
    return (r.reduce_formula, r.natoms) if with_natoms else (r.reduce_formula,)


def bucket_key(r: Record, cfg: MatchConfig) -> tuple:
    if uses_fuzzy_soap(r, cfg):
        return ("fuzzy",) + metadata_key(r, False)
    return ("exact",) + metadata_key(r, True) + (r.fingerprint_key,)


def relative_norm_gap(na: float, nb: float) -> float:
    if na <= 0.0 or nb <= 0.0:
        return float("inf")
    lo, hi = (na, nb) if na <= nb else (nb, na)
    return hi / lo - 1.0


def cosine(a: Record, b: Record) -> float:
    if a.norm <= 0.0 or b.norm <= 0.0:
        return 0.0
    return float(np.dot(a.vector, b.vector) / (a.norm * b.norm))


def energy_allows_fusion(a: Record, b: Record, cfg: MatchConfig) -> bool:
    if a.category_label in cfg.energy_exempt or b.category_label in cfg.energy_exempt:
        return True
    if a.energy_per_atom is None or b.energy_per_atom is None:
        return False
    return abs(a.energy_per_atom - b.energy_per_atom) < cfg.energy_per_atom_tol


def fingerprints_match(a: Record, b: Record, cfg: MatchConfig) -> bool:
    if uses_fuzzy_soap(a, cfg) and uses_fuzzy_soap(b, cfg):
        if relative_norm_gap(a.norm, b.norm) > cfg.norm_gap_tol:
            return False
        return cosine(a, b) >= cfg.cos_threshold
    return a.fingerprint_key == b.fingerprint_key


def records_should_fuse(a: Record, b: Record, cfg: MatchConfig) -> bool:
    fuzzy_both = uses_fuzzy_soap(a, cfg) and uses_fuzzy_soap(b, cfg)
    if metadata_key(a, not fuzzy_both) != metadata_key(b, not fuzzy_both):
        return False
    if not energy_allows_fusion(a, b, cfg):
        return False
    return fingerprints_match(a, b, cfg)


def greedy_complete_link(indices: list[int], recs: list[Record], edge) -> list[list[int]]:
    """Seed = smallest unused uid; candidates scanned in uid order; join only if edge() holds
    with every current member. Groups of one are dropped."""
    unused = set(indices)
    out = []
    while unused:
        seed = min(unused, key=lambda i: recs[i].uid)
        clique = [seed]
        for j in sorted(unused - {seed}, key=lambda i: recs[i].uid):
            if all(edge(i, j) for i in clique):
                clique.append(j)
        unused -= set(clique)
        if len(clique) >= 2:
            out.append(clique)
    return out


def soap_clusters(recs: list[Record], cfg: MatchConfig) -> list[list[int]]:
    buckets: dict[tuple, list[int]] = defaultdict(list)
    for i, r in enumerate(recs):
        buckets[bucket_key(r, cfg)].append(i)
    out = []
    for idx in buckets.values():
        if len(idx) >= 2:
            out += greedy_complete_link(idx, recs, lambda i, j: records_should_fuse(recs[i], recs[j], cfg))
    return out


# --------------------------------------------------------------------------- structures
def _lattice(d: dict):
    from pymatgen.core import Lattice
    if d.get("lattice_matrix"):
        return Lattice(d["lattice_matrix"])
    lp = d.get("lattice_parameters")
    if isinstance(lp, dict):
        return Lattice.from_parameters(lp["a"], lp["b"], lp["c"], lp["alpha"], lp["beta"], lp["gamma"])
    if isinstance(lp, (list, tuple)) and len(lp) == 6:
        return Lattice.from_parameters(*lp)
    raise ValueError("invalid lattice")


def _sites(d: dict) -> tuple[list[str], list[list[float]], bool]:
    aps = d.get("atomic_positions")
    if not aps:
        raise ValueError("missing atomic_positions")
    species, coords, cart = [], [], False
    for s in aps:
        sp = s.get("element") or s.get("species") or s.get("symbol") or s.get("label")
        if not sp:
            raise ValueError("missing specie")
        if "frac_coords" in s:
            c = s["frac_coords"]
        elif all(k in s for k in ("x", "y", "z")):
            c, cart = [s["x"], s["y"], s["z"]], bool(s.get("cartesian", False))
        elif "coords" in s:
            c, cart = s["coords"], bool(s.get("cartesian", False))
        else:
            raise ValueError("missing coords")
        species.append(str(sp).strip().rstrip(".").strip())
        coords.append([float(v) for v in c])
    return species, coords, cart


def structure_from_raw(raw: Any):
    """Platform crystal_structure JSON (as in crystal_structure2xyz.py) or the converted
    {lattice_matrix, species, frac_coords} object -> pymatgen Structure. Raises on failure."""
    from pymatgen.core import Lattice, Structure
    d = json.loads(raw) if isinstance(raw, str) else raw
    if isinstance(d, str):
        d = json.loads(d)
    if not isinstance(d, dict):
        raise ValueError("crystal_structure is not a JSON object")
    if "species" in d and "frac_coords" in d and "atomic_positions" not in d:
        return Structure(Lattice(d["lattice_matrix"]), d["species"], d["frac_coords"])
    try:
        lattice = _lattice(d)
    except ValueError:  # molecule without lattice: orthorhombic box with padding (production rule)
        species, coords, cart = _sites(d)
        if d.get("coords_are_cartesian") is True or d.get("cartesian") is True:
            cart = True
        elif d.get("coords_are_cartesian") is None and d.get("cartesian") is None:
            cart = max(abs(v) for row in coords for v in row) > 1.01
        if not cart:
            raise ValueError("molecule without lattice needs Cartesian coordinates")
        pad = float(d.get("molecule_box_padding", 10.0))
        arr = np.asarray(coords, dtype=float)
        lo = arr.min(axis=0)
        ext = np.maximum(arr.max(axis=0) - lo + 2.0 * pad, 8.0)
        return Structure(Lattice.orthorhombic(*map(float, ext)), species,
                         (arr - lo + pad).tolist(), coords_are_cartesian=True)
    species, coords, cart = _sites(d)
    return Structure(lattice, species, coords, coords_are_cartesian=cart)


def default_xtalcomp_cli() -> Path | None:
    """XTALCOMP_CLI, then native/xtalcomp/build/ next to src/ (built by native/xtalcomp/build.py)."""
    env = os.environ.get("XTALCOMP_CLI")
    if env:
        return Path(env)
    here = Path(__file__).resolve().parent
    for base in (here.parent, here):
        for name in ("xtalcomp_cli.exe", "xtalcomp_cli"):
            p = base / "native" / "xtalcomp" / "build" / name
            if p.is_file():
                return p
    return None


def xtalcomp_payload(s) -> dict:
    """XtalComp3.structure_to_xtalcomp_payload: lattice rows, atomic numbers, fractional coords."""
    return {"cell": np.asarray(s.lattice.matrix, dtype=float).tolist(),
            "types": [int(site.specie.Z) for site in s],
            "frac_coords": np.asarray(s.frac_coords, dtype=float).tolist()}


class StructureBackend:
    """Pairwise structure comparison, as in XtalComp3.structures_match.

    xtalcomp : XtalComp::compare (Lonie & Zurek 2012) through the JSON command-line wrapper;
               cart_tol is a Cartesian tolerance in Angstrom, angle_tol in degrees,
               reduce_to_primitive as configured (scaling does not apply).
    pymatgen : StructureMatcher with ltol = stol = cart_tol, angle_tol >= 1 degree.
    A comparison error counts as "not matched" in both backends (production rule).
    """

    def __init__(self, backend: str, cart_tol: float, angle_tol: float, primitive: bool, scale: bool,
                 cli: Path | None = None, timeout: float = 120.0):
        self.backend, self.cart_tol, self.angle_tol, self.primitive = backend, cart_tol, angle_tol, primitive
        self.scale = scale
        self.timeout = timeout
        if backend == "xtalcomp":
            self.cli = Path(cli) if cli else default_xtalcomp_cli()
            if not self.cli or not self.cli.is_file():
                raise SystemExit("xtalcomp_cli not found: run `python native/xtalcomp/build.py`, set XTALCOMP_CLI, "
                                 "or pass --xtalcomp-cli")
        elif backend == "pymatgen":
            from pymatgen.analysis.structure_matcher import StructureMatcher
            self.matcher = StructureMatcher(ltol=cart_tol, stol=cart_tol, angle_tol=max(angle_tol, 1.0),
                                            primitive_cell=primitive, scale=scale)
        else:
            raise SystemExit(f"unknown structure backend {backend!r}")
        self.cache: dict[tuple[str, str], bool] = {}
        self.calls = 0
        self.log: list[dict] = []

    def effective(self) -> dict:
        if self.backend == "xtalcomp":
            return {"backend": "xtalcomp", "cart_tol_angstrom": self.cart_tol, "angle_tol_degree": self.angle_tol,
                    "reduce_to_primitive": self.primitive}
        return {"backend": "pymatgen", "ltol": self.cart_tol, "stol": self.cart_tol,
                "angle_tol": max(self.angle_tol, 1.0), "primitive_cell": self.primitive,
                "scale": self.scale}

    def _xtalcomp(self, s1, s2) -> bool:
        req = {"cart_tol": self.cart_tol, "angle_tol": self.angle_tol, "reduce_to_primitive": self.primitive,
               "structure1": xtalcomp_payload(s1), "structure2": xtalcomp_payload(s2)}
        proc = subprocess.run([str(self.cli)], input=json.dumps(req), capture_output=True, text=True,
                              timeout=self.timeout, check=False)
        if proc.returncode != 0:
            raise RuntimeError((proc.stderr or proc.stdout).strip() or f"exit code {proc.returncode}")
        return bool(json.loads(proc.stdout)["match"])

    def match(self, ua: str, ub: str, structs: dict) -> bool:
        if ua == ub:
            return True
        key = (ua, ub) if ua <= ub else (ub, ua)
        if key not in self.cache:
            self.calls += 1
            err = None
            try:
                s1, s2 = structs[key[0]], structs[key[1]]
                ok = self._xtalcomp(s1, s2) if self.backend == "xtalcomp" else bool(self.matcher.fit(s1, s2))
            except Exception as exc:  # production: a comparison error counts as "not matched"
                ok, err = False, f"{type(exc).__name__}: {exc}"
            self.cache[key] = ok
            self.log.append({"a": key[0], "b": key[1], "match": ok, "error": err})
        return self.cache[key]


# --------------------------------------------------------------------------- layer 2
def same_fingerprint(recs: list[Record], idx: list[int]) -> bool:
    return len(idx) >= 2 and all(recs[i].fingerprint_key == recs[idx[0]].fingerprint_key for i in idx[1:])


def refine_cluster(idx: list[int], recs: list[Record], structs: dict, be: StructureBackend,
                   a: argparse.Namespace) -> list[tuple[list[int], str]]:
    """refine_single_soap_cluster_xtal of the production script; returns (members, evidence)."""
    with_struct = [i for i in idx if recs[i].uid in structs]
    if len(with_struct) < 2:
        return [(idx, "fingerprint_fallback_no_structure")] if same_fingerprint(recs, idx) else []

    def m(i, j):
        return be.match(recs[i].uid, recs[j].uid, structs)

    if len(idx) <= a.xtal_star_threshold:
        groups = greedy_complete_link(with_struct, recs, m)
        if not groups and same_fingerprint(recs, idx):
            return [(idx, "fingerprint_fallback_no_structure_match")]
        missing = [i for i in idx if i not in set(with_struct)]
        out = []
        for g in groups:
            extra = [i for i in missing if recs[i].fingerprint_key == recs[g[0]].fingerprint_key]
            merged = sorted(set(g) | set(extra))
            if len(merged) >= 2:
                out.append((merged, "complete_link_verified"))
        if not out and same_fingerprint(recs, idx):
            return [(idx, "fingerprint_fallback_no_structure_match")]
        return out

    order = sorted(with_struct, key=lambda i: recs[i].uid)
    ref = order[0]
    star = [ref] + [j for j in order[1:] if m(ref, j)]
    verified, evidence = star, "star_only"
    if a.pairwise_refine and 2 <= len(star) <= max(2, a.pairwise_refine_max_n):
        clique = [ref]
        for j in star[1:]:
            if all(m(j, i) for i in clique):
                clique.append(j)
        verified, evidence = clique, "star_then_pairwise_refined"
    if len(verified) < 2:
        return [(idx, "fingerprint_fallback_no_structure_match")] if same_fingerprint(recs, idx) else []
    seed_key = recs[ref].fingerprint_key
    members = sorted(set(verified) | {i for i in idx if recs[i].fingerprint_key == seed_key})
    return [(members, evidence)] if len(members) >= 2 else []


def fusion_id(recs: list[Record], idx: list[int]) -> tuple[str, str]:
    info = ",".join(sorted(f"{recs[i].category_label or ''}-{recs[i].uid}" for i in idx))
    return hashlib.sha256(info.encode("utf-8")).hexdigest(), info


# --------------------------------------------------------------------------- run
def run(a: argparse.Namespace) -> dict[str, Any]:
    exempt = frozenset(x for x in (normalize_key(s) for s in a.energy_exempt_category_labels.split(",")) if x)
    cfg = MatchConfig(a.threshold, a.norm_gap_tol, a.energy_per_atom_tol, exempt,
                      frozenset(x for x in (normalize_key(s) for s in a.fuzzy_soap_allow_category_labels.split(",")) if x))
    rows = [json.loads(line) for line in Path(a.input).read_text(encoding="utf-8").splitlines() if line.strip()]
    recs, ineligible = [], []
    for n, row in enumerate(rows, 1):
        row.setdefault("sample_id", f"line-{n}")
        why = ineligible_reason(row, exempt, a.strict_fingerprint)
        if why:
            ineligible.append({"sample_id": str(row["sample_id"]), "reason": why})
        else:
            recs.append(record_from_row(row))
    if a.strict_fingerprint and len({r.vector.size for r in recs}) > 1:
        raise SystemExit(f"inconsistent fingerprint dimensions: {sorted({r.vector.size for r in recs})}")

    clusters = soap_clusters(recs, cfg)
    cart_tol = 0.01 if a.cluster_mode else a.cart_tol
    primitive = not a.no_reduce_primitive and not a.cluster_mode
    scale = not a.no_scale and not a.cluster_mode
    be = None if a.no_xtalcomp else StructureBackend(a.xtal_backend, cart_tol, a.angle_tol, primitive, scale,
                                                     a.xtalcomp_cli)

    structs, struct_status = {}, {}
    need = [c for c in clusters if not (a.xtal_skip_exact_fp and same_fingerprint(recs, c))]
    for uid in sorted({recs[i].uid for c in need for i in c}):
        raw = next(r.raw_structure for r in recs if r.uid == uid)
        if raw in (None, ""):
            struct_status[uid] = "missing"
            continue
        try:
            structs[uid] = structure_from_raw(raw)
            struct_status[uid] = "ok"
        except Exception as exc:
            struct_status[uid] = f"unparsable: {type(exc).__name__}"

    entities, soap_out = [], []
    for c in clusters:
        fid, _ = fusion_id(recs, c)
        soap_out.append({"soap_fusion_id": fid, "members": sorted(recs[i].uid for i in c)})
        if a.no_xtalcomp:
            result = [(c, "soap_only")]
        elif a.xtal_skip_exact_fp and same_fingerprint(recs, c):
            result = [(c, "exact_fingerprint_shortcut")]
        else:
            result = refine_cluster(c, recs, structs, be, a)
        for members, evidence in result:
            fid2, info = fusion_id(recs, members)
            entities.append({
                "fusion_id": fid2, "soap_fusion_id": fid, "member_count": len(members),
                "members": sorted(recs[i].uid for i in members), "info": info, "evidence": evidence,
                "members_without_structure": sorted(recs[i].uid for i in members
                                                    if evidence not in ("exact_fingerprint_shortcut", "soap_only")
                                                    and recs[i].uid not in structs),
            })

    fused = {u for e in entities for u in e["members"]}
    return {
        "version": __version__,
        "config": {k: (Path(v).name if isinstance(v, Path) else v) for k, v in vars(a).items()},
        "effective_structure_comparison": be.effective() if be else None,
        "input_records": len(rows), "eligible_records": len(recs), "ineligible_records": ineligible,
        "soap_clusters": soap_out, "entities": entities,
        "unfused_records": sorted(r.uid for r in recs if r.uid not in fused),
        "structure_status": struct_status,
        "structure_compare_calls": be.calls if be else 0, "structure_comparisons": be.log if be else [],
        "note": "Algorithm outputs, not independent ground truth.",
    }


def parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--version", action="version", version=__version__)
    p.add_argument("--config", type=Path, help="JSON file of parameter values (see configs/)")
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    # names follow fusion_mat_soap_xtalcomp7.py; tau_c / tau_g default to the values of the production run
    # (the production script's built-in defaults 0.9999 / 0.15 are in configs/script_defaults.json)
    p.add_argument("--threshold", type=float, default=0.99999, help="SOAP cosine threshold tau_c")
    p.add_argument("--norm-gap-tol", type=float, default=0.015, help="relative norm-gap threshold tau_g")
    p.add_argument("--energy-per-atom-tol", type=float, default=0.1, help="eV/atom")
    p.add_argument("--energy-exempt-category-labels", default=DEFAULT_ENERGY_EXEMPT)
    p.add_argument("--fuzzy-soap-allow-category-labels", default=DEFAULT_FUZZY_ALLOW)
    p.add_argument("--no-xtalcomp", action="store_true", help="SOAP layer only")
    p.add_argument("--xtal-skip-exact-fp", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--xtal-backend", choices=("xtalcomp", "pymatgen"), default="xtalcomp",
                   help="xtalcomp = XtalComp (as described in the article); pymatgen = StructureMatcher")
    p.add_argument("--xtalcomp-cli", type=Path, default=None,
                   help="path to xtalcomp_cli (default: $XTALCOMP_CLI or native/xtalcomp/build/)")
    p.add_argument("--cart-tol", type=float, default=0.05)
    p.add_argument("--angle-tol", type=float, default=5.0)
    p.add_argument("--cluster-mode", action="store_true", help="cart_tol=0.01, no scaling, no primitive reduction")
    p.add_argument("--no-reduce-primitive", action="store_true")
    p.add_argument("--no-scale", action="store_true")
    p.add_argument("--xtal-star-threshold", type=int, default=30)
    p.add_argument("--pairwise-refine", action=argparse.BooleanOptionalAction, default=True)
    p.add_argument("--pairwise-refine-max-n", type=int, default=48)
    p.add_argument("--strict-fingerprint", action=argparse.BooleanOptionalAction, default=True,
                   help="reject non-finite / zero-norm / mixed-length fingerprints (not checked in production)")
    return p


def parse_args(argv=None) -> argparse.Namespace:
    """Command-line options override --config values, which override the defaults above."""
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--config", type=Path)
    known, _ = pre.parse_known_args(argv)
    p = parser()
    if known.config:
        cfg = {k: v for k, v in json.loads(known.config.read_text(encoding="utf-8")).items()
               if not k.startswith("_")}
        unknown = sorted(set(cfg) - {x.dest for x in p._actions})
        if unknown:
            raise SystemExit(f"unknown config keys: {unknown}")
        p.set_defaults(**cfg)
    return p.parse_args(argv)


if __name__ == "__main__":
    args = parse_args()
    res = run(args)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(res, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"records={res['input_records']} eligible={res['eligible_records']} soap_clusters={len(res['soap_clusters'])} "
          f"entities={len(res['entities'])} structure_calls={res['structure_compare_calls']} -> {args.output}")
