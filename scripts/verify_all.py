#!/usr/bin/env python3
"""One-command clean-clone verification for CompacTile.
1. Builds all core zero-dependency C++20 targets via CMake & runs CTest.
2. Runs the 5-stage independent Python brute-force exactness & TLV4 oracle audit.
3. Regenerates all publication figures (Figs 1-4) from results/*.json.
4. Checks receipts, source text, citations and PDF layout.
"""
from pathlib import Path
import subprocess as sp, sys, tempfile

REPO = Path(__file__).resolve().parent.parent


def run(cmd, cwd=REPO):
    print("+", " ".join(map(str, cmd)), flush=True)
    sp.run(list(map(str, cmd)), cwd=cwd, check=True)


def main():
    if not __debug__:
        raise RuntimeError("Disable Python optimization for verification")
    import matplotlib, pymupdf  # fail before compiling if required packages are absent
    py = sys.executable
    with tempfile.TemporaryDirectory(prefix="compactile_verify_") as td:
        bdir = Path(td) / "build"
        run(["cmake", "-S", str(REPO), "-B", str(bdir), "-DCMAKE_BUILD_TYPE=Release"])
        run(["cmake", "--build", str(bdir), "--parallel", "1"])
        run(["ctest", "--test-dir", str(bdir), "--no-tests=error", "--output-on-failure"])
    run([py, str(REPO / "scripts/run_oracle_audit.py")])
    run([py, str(REPO / "scripts/make_all_figures.py")])
    run([py, str(REPO / "scripts" / "verify_tables.py")])
    print("\nALL_COMPACTILE_REPRODUCIBILITY_CHECKS_PASSED")


if __name__ == "__main__":
    main()
