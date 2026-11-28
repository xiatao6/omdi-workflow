#!/usr/bin/env python3
"""Build xtalcomp_cli (XtalComp + JSON wrapper) into native/xtalcomp/build/.

Needs a C++11 compiler and spglib. Both are found automatically:
  compiler : `python -m ziglang c++` (pip install ziglang), else c++ / g++ / clang++ on PATH
  spglib   : headers and library shipped in the spglib Python wheel (installed with pymatgen)

Usage:  python native/xtalcomp/build.py
"""
from __future__ import annotations

import importlib.util
import platform
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUILD = HERE / "build"
SOURCES = [HERE / "xtalcomp_cli.cpp", HERE / "vendor" / "xtalcomp.cpp", HERE / "vendor" / "xctransform.cpp"]


def spglib_paths() -> tuple[Path, Path, Path]:
    """(include dir, file to link, runtime library) from the spglib wheel."""
    spec = importlib.util.find_spec("spglib")
    if spec is None or not spec.submodule_search_locations:
        raise SystemExit("spglib is not installed (pip install spglib)")
    root = Path(next(iter(spec.submodule_search_locations)))
    inc = next((p.parent for p in root.rglob("spglib.h")), None)
    if platform.system() == "Windows":
        runtime = next(iter(root.rglob("symspg.dll")), None)
        link = runtime
    else:
        runtime = next((p for p in root.rglob("libsymspg.*") if p.suffix in (".so", ".dylib") or ".so." in p.name), None)
        link = runtime
    if inc is None or runtime is None:
        raise SystemExit(f"spglib headers or library not found under {root}; install spglib >= 2.1 from a wheel")
    return inc, link, runtime


def compiler() -> list[str]:
    if importlib.util.find_spec("ziglang") is not None:
        cmd = [sys.executable, "-m", "ziglang", "c++"]
        if platform.system() == "Windows":
            cmd += ["-target", "x86_64-windows-gnu"]
        return cmd
    for name in ("c++", "g++", "clang++"):
        if shutil.which(name):
            return [name]
    raise SystemExit("no C++ compiler found: pip install ziglang, or install g++/clang++")


def main() -> int:
    inc, link, runtime = spglib_paths()
    BUILD.mkdir(exist_ok=True)
    exe = BUILD / ("xtalcomp_cli.exe" if platform.system() == "Windows" else "xtalcomp_cli")
    cmd = compiler() + ["-O2", "-std=c++11", "-w", f"-I{HERE / 'vendor'}", f"-I{inc}",
                        *map(str, SOURCES), str(link), "-o", str(exe)]
    if platform.system() != "Windows":
        cmd.append(f"-Wl,-rpath,{runtime.parent}")
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    if platform.system() == "Windows":
        shutil.copy2(runtime, BUILD / runtime.name)  # the DLL must sit next to the executable
    print(f"built {exe}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
