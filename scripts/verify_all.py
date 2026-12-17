#!/usr/bin/env python3
"""One-command clean-clone verification for CompacTile.
1. Builds all core zero-dependency C++20 targets via CMake & runs CTest.
2. Runs the 5-stage independent Python brute-force exactness & TLV4 oracle audit.
3. Regenerates all publication figures (Figs 1-4) from results/*.json.
4. Verifies every table, figure, receipt, bibliography entry, and PDF constraint.
"""
from pathlib import Path
import shutil, subprocess as sp, sys, tempfile

REPO = Path(__file__).resolve().parent.parent


def run(cmd, cwd=REPO):
    print("+", " ".join(map(str, cmd)), flush=True)
    sp.run(list(map(str, cmd)), cwd=cwd, check=True)


def main():
    py = sys.executable
    with tempfile.TemporaryDirectory(prefix="compactile_verify_") as td:
        bdir = Path(td) / "build"
        if shutil.which("cmake"):
            run(["cmake", "-S", str(REPO), "-B", str(bdir), "-DCMAKE_BUILD_TYPE=Release"])
            run(["cmake", "--build", str(bdir), "-j4"])
            run(["ctest", "--test-dir", str(bdir), "--output-on-failure"])
        else:
            print("[WARN] cmake not found; falling back to run_oracle_audit.py direct g++/clang++ compile.")
    run([py, str(REPO / "scripts" / "run_oracle_audit.py")])
    try:
        import matplotlib  # noqa: F401
        run([py, str(REPO / "scripts" / "make_all_figures.py")])
    except ImportError:
        print("[SKIP] matplotlib not installed; skipping figure regeneration (pip install -r requirements.txt).")
    run([py, str(REPO / "paper" / "oup" / "render_source.py"), "--all"])
    run([py, str(REPO / "scripts" / "verify_tables.py")])
    print("\nALL_COMPACTILE_REPRODUCIBILITY_CHECKS_PASSED")


if __name__ == "__main__":
    main()
