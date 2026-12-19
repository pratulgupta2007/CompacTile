#!/usr/bin/env bash
# Serial release checks. All replay outputs live outside the checkout.
set -euo pipefail
dest=$(realpath -m "${1:?Pass a new directory outside this checkout}")
cd "$(dirname "$0")/.."
case "$dest/" in "$PWD/"*) echo 'Choose an external directory' >&2; exit 2;; esac
if [[ -n $(git status --porcelain) ]]; then echo 'Start from a clean checkout' >&2; exit 2; fi
mkdir "$dest"
exec > >(tee "$dest/verification.log") 2>&1
export OMP_NUM_THREADS=1 PYTHONUNBUFFERED=1
unset PYTHONOPTIMIZE
git rev-parse HEAD | tee "$dest/commit.txt"
python3 --version
g++ --version | head -1
python3 scripts/verify_all.py
bash scripts/build_paper.sh
sha256sum paper/oup/*.pdf paper/figures/*.png > "$dest/build.sha256"
# Differences with another TeX distribution do not imply changed numerical results.
git diff --stat -- paper
slice=()
if [[ -n ${CT_CHR21_SLICE:-} ]]; then slice=(--slice "$CT_CHR21_SLICE"); fi
python3 scripts/audit_chr21.py --workdir "$dest/chr21" "${slice[@]}"
bins=()
if [[ -n ${CT_HLA_BIN_DIR:-} ]]; then bins=(--bin-dir "$CT_HLA_BIN_DIR"); fi
python3 scripts/replay_hla.py --workdir "$dest/hla" "${bins[@]}"
python3 scripts/reproduce_hla_public.py --workdir "$dest/core-hla"
echo 'RELEASE CHECKS PASSED'
