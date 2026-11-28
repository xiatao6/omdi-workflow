#!/usr/bin/env python3
"""Compute the 105-dimensional structure-level SOAP fingerprint used by the workflow.

Descriptor configuration (DScribe SOAP, fixed for every record so vectors are comparable):
  species      Z = 1..103 (H..Lr), a fixed baseline independent of the record
  r_cut        6.0 Å
  n_max, l_max 6, 4
  sigma        0.5 Å (Gaussian atomic-density smoothing)
  rbf          "gto" (DScribe default)
  periodic     True
  average      "inner" (average of the local power spectra over all atoms -> one vector per structure)
  compression  {"mode": "mu2"} -> dimension n_max(n_max+1)/2 * (l_max+1) = 21 * 5 = 105,
               independent of the number of species
  weighting    none; dtype float64

Cells without a valid periodic lattice are centred in 10 Å of vacuum and then treated as
periodic. The stored norm is the L2 norm of the raw (unnormalised) vector.

Usage:
  python soap_fingerprint.py --input records.jsonl --output records_with_soap.jsonl
  (each input line needs "structure": {lattice_matrix, species, frac_coords}; the script adds
   "soap_fingerprint" and "soap_norm")
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

SOAP_PARAMS = dict(r_cut=6.0, n_max=6, l_max=4, sigma=0.5, periodic=True,
                   average="inner", compression={"mode": "mu2"})
VACUUM = 10.0


def build_soap():
    import ase.data
    from dscribe.descriptors import SOAP
    return SOAP(species=list(ase.data.chemical_symbols[1:104]), **SOAP_PARAMS)


def to_atoms(structure: dict):
    import ase
    cell = np.asarray(structure["lattice_matrix"], dtype=float)
    atoms = ase.Atoms(symbols=structure["species"],
                      scaled_positions=np.asarray(structure["frac_coords"], dtype=float),
                      cell=cell, pbc=True)
    if abs(np.linalg.det(cell)) <= 1e-8:
        atoms.pbc = False
        atoms.center(vacuum=VACUUM)
        atoms.pbc = True
    return atoms


def fingerprint(structure: dict, soap=None) -> np.ndarray:
    soap = soap or build_soap()
    return np.asarray(soap.create(to_atoms(structure)), dtype=np.float64)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args(argv)
    soap = build_soap()
    assert soap.get_number_of_features() == 105, soap.get_number_of_features()
    n_ok = n_fail = 0
    with a.input.open(encoding="utf-8") as fi, a.output.open("w", encoding="utf-8") as fo:
        for line in fi:
            if not line.strip():
                continue
            r = json.loads(line)
            try:
                v = fingerprint(r["structure"], soap)
                r["soap_fingerprint"], r["soap_norm"] = v.tolist(), float(np.linalg.norm(v))
                n_ok += 1
            except Exception as exc:  # keep the record, report the failure
                r["soap_fingerprint"], r["soap_error"] = None, f"{type(exc).__name__}: {exc}"
                n_fail += 1
            fo.write(json.dumps(r, ensure_ascii=False) + "\n")
    print(f"fingerprints: ok={n_ok} failed={n_fail} -> {a.output}")


if __name__ == "__main__":
    main()
