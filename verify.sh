#!/usr/bin/env bash
set -euo pipefail

# Refuse optimized Python (-O / PYTHONOPTIMIZE) with exit code 2
if [[ "${PYTHONOPTIMIZE:-}" != "" && "${PYTHONOPTIMIZE:-}" != "0" ]]; then
  echo "ERROR: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is refused (exit 2)." >&2
  exit 2
fi

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONDONTWRITEBYTECODE=1
cd "${REPO_DIR}"

echo "[1/7] Running Python theorem proofs & 80-dps Arb certifications (T1-T5)..."
python3 scripts/prove_theorem_1.py
python3 scripts/prove_theorem_2.py
python3 scripts/prove_theorem_3.py
python3 scripts/prove_theorem_4.py
python3 scripts/prove_theorem_5.py

echo "[2/7] Running dynamic primary-source literature audit..."
python3 scripts/audit_literature.py

echo "[3/7] Compiling & running zero-dependency ISO C++17 (-Werror) cross-check..."
CPP_BIN="/tmp/pc2166_crosscheck_$$"
trap 'rm -f "${CPP_BIN}"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o "${CPP_BIN}"
"${CPP_BIN}" data/cpp_crosscheck.json

echo "[4/7] Verifying Python vs ISO C++17 numerical agreement (< 1e-9 vs .10f print)..."
python3 - <<'PY'
import json, math, sys
from pathlib import Path
t3 = json.loads(Path("data/results_t3.json").read_text(encoding="utf-8"))
cc = json.loads(Path("data/cpp_crosscheck.json").read_text(encoding="utf-8"))
c_b1 = [r for r in t3["arb_convergence"]["convergence_rows"] if r["beta"] == "1.0" and r["h"] == "0.0" and r["L"] == 2000][0]
py_lk1 = float([s for s in c_b1["samples"] if s["m"] == 1000][0]["LK"])
c_b2 = [r for r in t3["arb_convergence"]["convergence_rows"] if r["beta"] == "2.0" and r["h"] == "0.5" and r["L"] == 2000][0]
py_lk2 = float([s for s in c_b2["samples"] if s["m"] == 500][0]["LK"])
d1 = abs(py_lk1 - cc["tm_L2000_b1_h0_m1000"])
d2 = abs(py_lk2 - cc["tm_L2000_b2_h0p5_m500"])
print(f"  L=2000 TM diff (b=1,h=0,m=1000): {d1:.3e}")
print(f"  L=2000 TM diff (b=2,h=0.5,m=500): {d2:.3e}")
assert d1 < 1e-9 and d2 < 1e-9, (d1, d2)
assert max(r["S_GS_err"] for r in cc["t2_gs_checks"]) < 1e-11
assert max(r["max_abs_err"] for r in cc["c1_ed_vs_tm"]) < 1e-11
assert max(r["max_abs_err"] for r in cc["t3_obeta_checks"]) < 1e-9
assert cc["I_ab_quarter_max_err"] < 1e-13
assert cc["f_k_closed_form_max_rel_err"] < 1e-13
print("  PYTHON-VS-CPP CROSSCHECK OK")
PY

echo "[5/7] Checking PYC_COUNT=0 and LEAK_HITS=0..."
PYC_COUNT="$(find "${REPO_DIR}" -path "${REPO_DIR}/.git" -prune -o -name '*.pyc' -print | wc -l | tr -d ' ')"
echo "  PYC_COUNT=${PYC_COUNT}"
if [[ "${PYC_COUNT}" != "0" ]]; then
  echo "ERROR: Found ${PYC_COUNT} .pyc files" >&2
  exit 1
fi
LEAK_HITS="$(python3 - <<'PY'
import re, sys
from pathlib import Path
root = Path(".")
pats = [
    re.compile("/pscr" + "atch/"),
    re.compile("/global/" + "homes/"),
    re.compile("xhua" + "ng6"),
    re.compile("gh" + "p_[A-Za-z0-9]{20,}"),
    re.compile("github_" + "pat_[A-Za-z0-9_]{20,}"),
    re.compile("answer_" + "keys/"),
]
hits = 0
for p in sorted(root.rglob("*")):
    if ".git" in p.parts or not p.is_file():
        continue
    if p.suffix.lower() in {".pdf", ".tex", ".png", ".jpg", ".pyc"}:
        print(f"FORBIDDEN_FILE: {p}", file=sys.stderr)
        hits += 1
        continue
    txt = p.read_text(encoding="utf-8", errors="ignore")
    for pat in pats:
        if pat.search(txt):
            print(f"LEAK {pat.pattern} in {p}", file=sys.stderr)
            hits += 1
print(hits)
PY
)"
echo "  LEAK_HITS=${LEAK_HITS}"
if [[ "${LEAK_HITS}" != "0" ]]; then
  echo "ERROR: LEAK_HITS=${LEAK_HITS}" >&2
  exit 1
fi

echo "[6/7] Generating & verifying manifest.json..."
if [[ "${PC2166_CHECK_MANIFEST:-0}" == "1" ]]; then
  python3 scripts/generate_manifest.py --check
else
  python3 scripts/generate_manifest.py
  python3 scripts/generate_manifest.py --check
fi

echo "[7/7] Running adversarial tamper suite (36 tests)..."
python3 scripts/tamper_tests.py

echo "=== VERIFY.SH COMPLETE: ALL GATES PASSED ==="
