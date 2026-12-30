#!/usr/bin/env python3
"""36 adversarial tamper tests for PC-2166.
All mutations run inside isolated temporary directories; the repository is never modified.
Tests verify:
  - -O / PYTHONOPTIMIZE refusal (exit 2) across scripts and verify.sh
  - Single-line mathematical/sign/factor mutations across Theorems 1-5 & C1 fail
  - manifest.json catches byte flips, extra files, and missing files
  - audit_literature.py dynamically recomputes values (zero hardcoded booleans)
"""
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent


def clean_env(**extra):
    env = os.environ.copy()
    env.pop("PYTHONOPTIMIZE", None)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env.update(extra)
    return env


def run_cmd(args, env=None, cwd=None):
    return subprocess.run(
        args, env=env or clean_env(), cwd=cwd or str(ROOT),
        stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=60
    )


def mutate_and_call(script_rel, old, new, func_name, expect_fail_check=None, call_args=()):
    """Copy script to temp dir, apply single exact substitution, import & call func_name(*call_args)."""
    src = (ROOT / script_rel).read_text(encoding="utf-8")
    assert src.count(old) == 1, f"Target not unique in {script_rel}: {old!r} (count={src.count(old)})"
    mutated = src.replace(old, new, 1)
    with tempfile.TemporaryDirectory(prefix="pc2166_t_") as td:
        p = Path(td) / Path(script_rel).name
        p.write_text(mutated, encoding="utf-8")
        spec = importlib.util.spec_from_file_location("mut_mod", p)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        try:
            res = getattr(mod, func_name)(*call_args)
        except AssertionError:
            return True, "AssertionError"
        except Exception as exc:
            return True, f"{type(exc).__name__}: {exc}"
        if expect_fail_check is not None:
            if not expect_fail_check(res):
                return True, "check_returned_false"
            return False, f"unexpectedly passed: {res}"
        return False, f"unexpectedly returned without error"


def copy_repo_minimal(dest: Path):
    shutil.copytree(
        ROOT, dest, dirs_exist_ok=True,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc"),
    )


def main():
    results = []

    def record(tid, desc, passed, detail):
        results.append({"id": tid, "description": desc, "caught": bool(passed), "detail": detail})
        status = "CAUGHT" if passed else "MISSED"
        print(f"  [{status}] {tid}: {desc} ({detail})")

    # --- Group A: -O and PYTHONOPTIMIZE refusal (5 tests) ---
    r = run_cmd([sys.executable, "-O", str(ROOT / "scripts" / "prove_theorem_1.py")])
    record("T01", "python3 -O prove_theorem_1.py refused with exit 2", r.returncode == 2, f"rc={r.returncode}")

    r = run_cmd([sys.executable, str(ROOT / "scripts" / "prove_theorem_3.py")], env=clean_env(PYTHONOPTIMIZE="1"))
    record("T02", "PYTHONOPTIMIZE=1 prove_theorem_3.py refused with exit 2", r.returncode == 2, f"rc={r.returncode}")

    r = run_cmd([sys.executable, str(ROOT / "scripts" / "audit_literature.py")], env=clean_env(PYTHONOPTIMIZE="1"))
    record("T03", "PYTHONOPTIMIZE=1 audit_literature.py refused with exit 2", r.returncode == 2, f"rc={r.returncode}")

    r = run_cmd([sys.executable, str(ROOT / "scripts" / "generate_manifest.py")], env=clean_env(PYTHONOPTIMIZE="2"))
    record("T04", "PYTHONOPTIMIZE=2 generate_manifest.py refused with exit 2", r.returncode == 2, f"rc={r.returncode}")

    r = run_cmd(["bash", str(ROOT / "verify.sh")], env=clean_env(PYTHONOPTIMIZE="1"))
    record("T05", "PYTHONOPTIMIZE=1 verify.sh refused with exit 2", r.returncode == 2, f"rc={r.returncode}")

    # --- Group B: Theorem 1 mutations (4 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_1.py",
        "ratio_sym = sp.simplify((1 - j - 1) / (1 - j + 1))",
        "ratio_sym = sp.simplify((1 - j + 1) / (1 - j - 1))",
        "symbolic_jack_stability_checks",
        lambda d: all(d.values()),
    )
    record("T06", "T1 JLM Eq. (1) norm ratio inverted", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_1.py",
        "diff = sp.simplify(w1_coeff - z1**(d + 3))",
        "diff = sp.simplify(w1_coeff - z1**(d + 2))",
        "symbolic_jack_stability_checks",
        lambda d: all(d.values()),
    )
    record("T07", "T1 [w^1] Jack stability exponent shifted", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_1.py",
        "lhs = sp.Rational(1, L - 1) * sum(",
        "lhs = sp.Rational(1, L) * sum(",
        "symbolic_jack_stability_checks",
        lambda d: all(d.values()),
    )
    record("T08", "T1 polarized trace prefactor 1/(L-1) -> 1/L", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_1.py",
        "a, b = b, sp.expand(b - v_sub * sp.Rational(r * (r + 3), (r + 1) * (r + 2)) * a)",
        "a, b = b, sp.expand(b + v_sub * sp.Rational(r * (r + 3), (r + 1) * (r + 2)) * a)",
        "symbolic_jack_stability_checks",
        lambda d: all(d.values()),
    )
    record("T09", "T1 polarized trace f_{L-3}(-v) sign flipped", ok, det)

    # --- Group C: Theorem 2 mutations (4 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_2.py",
        "expected = flint.arb(1) / flint.arb(2 * (L - 1))",
        "expected = flint.arb(1) / flint.arb(2 * L)",
        "arb_telescoping_and_bh_audit",
        lambda d: float(d["max_telescoping_err_upper"]) < 1e-70,
    )
    record("T10", "T2 S_GS(2pi/L) denominator 2(L-1) -> 2L", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_2.py",
        "for k in range(1, L // 2):\n            prod *= flint.arb(2 * k - 1) / flint.arb(2 * k + 1)",
        "for k in range(1, L // 2):\n            prod *= flint.arb(2 * k + 1) / flint.arb(2 * k - 1)",
        "arb_telescoping_and_bh_audit",
        lambda d: float(d["max_telescoping_err_upper"]) < 1e-70,
    )
    record("T11", "T2 telescoping product factor inverted", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_2.py",
        "assert sp.simplify(weight_pos - q_s / 2) == 0",
        "assert sp.simplify(weight_pos - q_s / 4) == 0",
        "arb_telescoping_and_bh_audit",
    )
    record("T12", "T2 BH Eq. (70)->(72) weight q/2 -> q/4", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_2.py",
        "2 * (mpmath.pi / 4) / mpmath.sqrt(E1m - E1p + s * s)",
        "2 * (mpmath.pi / 2) / mpmath.sqrt(E1m - E1p + s * s)",
        "arb_telescoping_and_bh_audit",
        lambda d: abs(float(d["hz_ratio_exact_over_printed_bh73"]) - 2.0) < 0.01,
    )
    record("T13", "T2 BH Eq. (73) printed prefactor pi/4 -> pi/2", ok, det)

    # --- Group D: Theorem 3 & C1 mutations (9 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "return Fraction(r * (r + 3), 4 * (r + 1) * (r + 2))",
        "return Fraction(r * (r + 2), 4 * (r + 1) * (r + 2))",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T14", "T3/C1 p(r) numerator r(r+3) -> r(r+2)", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "sp.Rational(k + 2 - 2 * j, k + 2) * sp.binomial(k + 2 - j, j) * y**j",
        "sp.Rational(k + 2 + 2 * j, k + 2) * sp.binomial(k + 2 - j, j) * y**j",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T15", "T3 f_k(y) closed form sign flipped", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "if sp.expand((k + 2) * f[k] - conv) != 0:",
        "if sp.expand((k + 1) * f[k] - conv) != 0:",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T16", "T3 f_k convolution factor (k+2) -> (k+1)", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "return (sp.binomial(bb + 4, 3) - sp.binomial(aa + 1, 3)) / (2**(bb - aa + 1) * (aa + 1) * (bb + 2))",
        "return (sp.binomial(bb + 3, 3) - sp.binomial(aa + 1, 3)) / (2**(bb - aa + 1) * (aa + 1) * (bb + 2))",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T17", "T3 I(a,b;1/4) binomial b+4 -> b+3", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "W_exp = -sp.Rational(k + 3, 3 * (k + 1)) * v**k",
        "W_exp = sp.Rational(k + 3, 3 * (k + 1)) * v**k",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T18", "T3 Casoratian W_r sign flipped", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "v_cl = Fraction(-(Lv - 1) * (Lv - 7), 4) + sv * sv + 2 * sv * (Hs[mv] - Hs[Lv - 1 - mv])",
        "v_cl = Fraction(-(Lv - 1) * (Lv - 5), 4) + sv * sv + 2 * sv * (Hs[mv] - Hs[Lv - 1 - mv])",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T19", "T3 O(beta) constant C_L (L-7) -> (L-5)", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "2 * sv * (Hs[mv] - Hs[Lv - 1 - mv])",
        "2 * sv * (Hs[Lv - 1 - mv] - Hs[mv])",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T20", "T3 O(beta) harmonic difference sign flipped", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "if tot / Lv != Fraction(-(Lv - 1) * (Lv - 5), 6):",
        "if tot / Lv != Fraction(-(Lv - 1) * (Lv - 7), 6):",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T21", "T3 O(beta) sum rule (L-5) -> (L-7)", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "bh_67 = sp.Rational(1, 4) * sp.tanh(bh * mu_s) / (sp.tanh(bh) * sp.cosh(bh * mu_s)**2)",
        "bh_67 = sp.Rational(1, 2) * sp.tanh(bh * mu_s) / (sp.tanh(bh) * sp.cosh(bh * mu_s)**2)",
        "symbolic_recurrence_proofs",
        lambda d: all(d.values()),
    )
    record("T22", "T3 TD limit BH Eq. (67) factor 1/4 -> 1/2", ok, det)

    # --- Group E: Theorem 4 mutations (3 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_4.py",
        "rhs1 = sp.simplify((J * q / 2) * (1 / zi) * L_ij)",
        "rhs1 = sp.simplify(-(J * q / 2) * (1 / zi) * L_ij)",
        "symbolic_z_m_commutator",
    )
    record("T23", "T4 [Z^{-1}, M] sign flipped", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_4.py",
        "expected_rem = sp.simplify((J * q * q / 2) / (zi * zj))",
        "expected_rem = sp.simplify((J * q * q / 4) / (zi * zj))",
        "symbolic_z_m_commutator",
    )
    record("T24", "T4 r=2 n=0 KN remainder 1/2 -> 1/4", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_4.py",
        "expected_weyl_rem = -(J * q * q / 6) * (2 * zi + zj) / (zi * zj**2)",
        "expected_weyl_rem = -(J * q * q / 6) * (zi + 2 * zj) / (zi * zj**2)",
        "symbolic_z_m_commutator",
    )
    record("T25", "T4 r=2 n=0 factor-Weyl remainder indices swapped", ok, det)

    # --- Group F: Theorem 5 mutations (3 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_5.py",
        "y_res = sp.simplify(eta(n_s)**2 - (1 + eta(n_s - 1)) * (1 + eta(n_s + 1)))",
        "y_res = sp.simplify(eta(n_s)**2 + 1 - (1 + eta(n_s - 1)) * (1 + eta(n_s + 1)))",
        "symbolic_tba_and_motif_tm",
    )
    record("T26", "T5 Bethe-string Y-system perturbed", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_5.py",
        "rad_bh = sp.simplify(sp.exp(-bt * e0) * (1 + sp.exp(bt * e0) * sp.sinh(bh)**2))",
        "rad_bh = sp.simplify(sp.exp(-bt * e0) * (1 + sp.exp(bt * e0) * sp.cosh(bh)**2))",
        "symbolic_tba_and_motif_tm",
    )
    record("T27", "T5 T_motif vs BH Eq. (41) radicand sinh->cosh", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_5.py",
        "- mu_val / ((Nmax + mu_val) * (Nmax + mu_val + 1))",
        "+ mu_val / ((Nmax + mu_val) * (Nmax + mu_val + 1))",
        "symbolic_tba_and_motif_tm",
    )
    record("T28", "T5 h=0 string telescoping tail sign flipped", ok, det)

    # --- Group G: Manifest & dynamic audit tamper tests (4 tests) ---
    with tempfile.TemporaryDirectory(prefix="pc2166_m1_") as td:
        d = Path(td)
        copy_repo_minimal(d)
        target = d / "data" / "results_t1.json"
        raw = target.read_bytes()
        target.write_bytes(raw[:-2] + (b"X" if raw[-2:-1] != b"X" else b"Y") + raw[-1:])
        r = run_cmd([sys.executable, str(d / "scripts" / "generate_manifest.py"), "--check"], cwd=d)
        record("T29", "manifest.json catches 1-byte tamper in data/results_t1.json", r.returncode != 0, f"rc={r.returncode}")

    with tempfile.TemporaryDirectory(prefix="pc2166_m2_") as td:
        d = Path(td)
        copy_repo_minimal(d)
        (d / "extra_untracked.tmp").write_text("tamper\n", encoding="utf-8")
        r = run_cmd([sys.executable, str(d / "scripts" / "generate_manifest.py"), "--check"], cwd=d)
        record("T30", "manifest.json catches extra stray file", r.returncode != 0, f"rc={r.returncode}")

    with tempfile.TemporaryDirectory(prefix="pc2166_m3_") as td:
        d = Path(td)
        copy_repo_minimal(d)
        (d / "LICENSE").unlink()
        r = run_cmd([sys.executable, str(d / "scripts" / "generate_manifest.py"), "--check"], cwd=d)
        record("T31", "manifest.json catches missing LICENSE", r.returncode != 0, f"rc={r.returncode}")

    with tempfile.TemporaryDirectory(prefix="pc2166_aud_") as td:
        d = Path(td)
        copy_repo_minimal(d)
        t2_p = d / "data" / "results_t2.json"
        t2_obj = json.loads(t2_p.read_text(encoding="utf-8"))
        # Perturb bh73 printed integral so ratio exact/printed becomes 1.0 (not 2.0) -> AUD-02 flagged flips!
        exact_s = float(t2_obj["arb_audit"]["hz_exact_static_S_Q0p01"])
        t2_obj["arb_audit"]["hz_ratio_exact_over_printed_bh73"] = "1.0"
        t2_obj["arb_audit"]["bh73_printed_Q0p01_integral_domega_over_2pi"] = str(exact_s)
        t2_p.write_text(json.dumps(t2_obj, indent=2) + "\n", encoding="utf-8")
        r = run_cmd([sys.executable, str(d / "scripts" / "audit_literature.py")], cwd=d)
        aud = json.loads((d / "data" / "audit_report.json").read_text(encoding="utf-8"))
        aud02 = [c for c in aud["checked_by_calculation"] if c["id"] == "AUD-02"][0]
        caught = (r.returncode == 0) and (aud02["flagged"] is False)
        record("T32", "audit_literature.py dynamically flips AUD-02 when T2 data changes", caught,
               f"rc={r.returncode}, flagged={aud02['flagged']}")

    # --- Group H: Round-1 revision regression tamper tests (4 tests) ---
    ok, det = mutate_and_call(
        "scripts/prove_theorem_1.py",
        "    target_idx = L - 1",
        "    target_idx = 0",
        "exact_ed_verify_lax_mode",
        call_args=(3,),
    )
    record("T33", "T1 Lax-mode index L-1 -> 0 rejected", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_3.py",
        "    tm_right = (1.0 / (4.0 * L)) * ((math.exp(x0) - 1.0) / x0) * fr1 / g1",
        "    tm_right = (1.0 / (4.0 * L)) * ((1.0 - math.exp(-x0)) / x0) * fr1 / g1",
        "certify_c1_mobius_and_kubo_sign",
    )
    record("T34", "T3 Kubo prefactor (e^x-1)/x -> (1-e^{-x})/x rejected", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_5.py",
        "        assert (K[(i, i + 1)] * d[i] - d[i + 1] * K[(i, i + 1)] - sp.eye(6)).applyfunc(sp.simplify) == Z6",
        "        assert (K[(i, i + 1)] * d[i] - d[i + 1] * K[(i, i + 1)] + sp.eye(6)).applyfunc(sp.simplify) == Z6",
        "symbolic_bghp_proof_checks",
    )
    record("T35", "T5 dAHA relation sign flipped rejected", ok, det)

    ok, det = mutate_and_call(
        "scripts/prove_theorem_5.py",
        "    assert (Pm * R02 * R12 - (u - w) * (u + 2 - w) * Pm).applyfunc(sp.simplify) == Z8",
        "    assert (Pm * R02 * R12 - (u - w) * (u + 1 - w) * Pm).applyfunc(sp.simplify) == Z8",
        "symbolic_bghp_proof_checks",
    )
    record("T36", "T5 qdet centrality YBE scalar perturbed rejected", ok, det)

    n_caught = sum(1 for x in results if x["caught"])
    n_total = len(results)
    print(f"TAMPER SUMMARY: {n_caught}/{n_total} caught")
    if n_caught != n_total:
        sys.exit(1)


if __name__ == "__main__":
    main()
