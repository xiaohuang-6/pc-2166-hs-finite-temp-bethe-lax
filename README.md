# PC-2166: Finite-Temperature Microscopic Bethe–Lax Correspondence for the Haldane–Shastry Chain

This repository contains rigorous analytical proofs, certified computer-algebra checks (`SymPy 1.14.0`, 80–100 dps `python-flint 0.9.0` Arb intervals, 80-dps `mpmath 1.4.1`), exact diagonalization checks, an independent zero-warning ISO C++17 (`g++ -std=c++17 -O2 -Wall -Wextra -Werror`) cross-check, a dynamic primary-source literature audit, and a 36-test adversarial tamper suite addressing **Physics Commons problem `PC-2166`** (*A microscopic Bethe–Lax correspondence for the Haldane–Shastry chain*).

## Honest Scope & Novelty

This is a **partial result** on `PC-2166` building cleanly on (and strictly disjoint from) the two prior accepted submissions:
- **#7790 (Y. Chen, 2026-12-25):** Frozen $L 2^L$ Lax pair $(\mathcal{L}, \mathcal{M})$, state-independent spectrum $k_m = q((L-1)/2 - m)$, Viennot heap-of-pieces obstruction, exact $q = 2\pi/L$ streaming of $\hat{\varsigma}_q^\alpha, \hat{T}_q^{ab}, H_{-q}, \hat{J}_{-q}^E$ (including $Q_{3,-q} = -8i(L/\pi)^3 \hat{J}_{-q}^E$), Eq. (81), and $\beta = 0, h = 0$ higher-harmonic bound.
- **#12197 (F.-Y. Kuang, 2026-12-29):** Sharp $O_T(\sqrt{(r-1)/L})$ streaming error at $\beta = 0$ for all $1 \le r = o(L)$ and all $0 < p < 1$, plus matching lower bounds for $r \ge 3, p = 1/2$ and exact $r = 2$ weights.

**What this repository adds (absent from both `#7790` and `#12197`):**

| Result | Status | Summary | Verification |
| --- | --- | --- | --- |
| **Theorem 1** | **Proved** | Exact YHW action $\hat{S}_{-q}^+|0\rangle_\nu = \delta_{1\in\nu} L|0\rangle_{\nu\setminus\{1\}} = \hat{A}_{L-1}^+|0\rangle_\nu$, normalized matrix element matching JLM (2026) Eq. (1), and exact polarized $\emptyset\to(1)$ trace identity | `scripts/prove_theorem_1.py`, `data/results_t1.json` (SymPy, 100-dps Arb, ED $L=3\text{–}7$, Lax-mode check $L=3\text{–}5$) |
| **Theorem 2** | **Proved** | Exact $T=0$ single-mode Lax theorem ($\hat{S}_{-q}^z|\mathrm{GS}\rangle = \hat{A}_{L-1}^z|\mathrm{GS}\rangle$, $S_{\mathrm{GS}}(2\pi/L) = \frac{1}{2(L-1)}$) and factor-of-2 audit of Bulchandani & Ha (2024, v2) Eqs. (72)–(73), (76)–(77) | `scripts/prove_theorem_2.py`, `data/results_t2.json`, C++17 $L=4\text{–}12$ |
| **Conjecture C1** | **Certified** (not proved in general) | Exact subset-sum / inclusion-exclusion formula for $\mathrm{Tr}_{\mathcal{H}_\mu}(e^{2\tilde{h}S^z}\hat{S}_{-q}^z\Pi_{\nu_m}\hat{S}_q^z)$ with $p(r)=\frac{r(r+3)}{4(r+1)(r+2)}$ (special cases $\mu=\emptyset$, $T=0$ even $L$, YHW $M=|\nu_0|$, and sum rules proved unconditionally) | `scripts/prove_theorem_3.py`, `data/results_t3.json` (all transitions $L=4\text{–}7$, $K_m$ ED $L=4\text{–}8$, C++17 $L=4\text{–}9$) |
| **Theorem 3** | **Proved** (recurrences, TD limit, $v_m^{\mathrm{TM}}$; physical identification conditional on C1) | Exact $O(L)$ $2\times 2$ motif transfer matrix for $K_m(\beta, h)$ with prefactor $(e^{x_m}-1)/x_m$ ($x_m=\beta Jqk_m/2$), closed forms $f_k(y) = \frac{1}{k+2}g'_{k+2}(y)$ and $I(a,b;\frac{1}{4})$, Casoratian, exact TD limit = BH Eq. (67), exact $O(\beta)$ harmonic-number formula, and $-\frac{J\pi^2}{2L}\ln L$ boundary layer | `scripts/prove_theorem_3.py`, `data/results_t3.json`, C++17 $L=3\text{–}11$ & $L=2000$ |
| **Theorem 4** | **Proved** | Exact $[Z^{-1},\mathcal{M}]$ / $[Z,\mathcal{M}]$ identities and explicit $r=2,n=0$ Kohn–Nirenberg and factor-Weyl remainders vs. Bulchandani & Essler (`arXiv:2609.03018v1`, Sep 2026; `KN/Weyl_factor = 3.402x` at $L=4, n=1$), plus $Q_{3,-q}$ and $Q_{4,-q}$ Lax-grid checks | `scripts/prove_theorem_4.py`, `data/results_t4.json` |
| **Theorem 5** | **Proved** | BGHP monodromy matrix $T_0(u)$ satisfies $[H,T_0(u)]=0$ and $RLL=LLR$ (all-$L$ dAHA proof); central scalar $\mathrm{qdet}\,T(u)$ (YBE centrality + BGHP 1993 / Talstra–Haldane 1995); unique YHW eigenvalues $A_\mu, D_\mu$ from Drinfeld polynomial $P_\mu(u)$ (JLM 2026 `arXiv:2606.20168` Eqs. (57)–(58)) separating all motifs for all $L \ge 2$; $T_{\mathrm{motif}}(k)$ reproduces BH Eq. (41) free energy verbatim; Y-system and Bethe-string collapse theorem | `scripts/prove_theorem_5.py`, `data/results_t5.json` |

See [proof.md](proof.md) for complete self-contained proofs and the exact list of open problems (including the general analytic proof of C1).

## Reproducing All Checks

Requirements: Python 3.10+ (`sympy`, `python-flint`, `mpmath`, `numpy`), `g++` with C++17 support, Bash.

```bash
./verify.sh
```

`verify.sh` refuses `-O` / `PYTHONOPTIMIZE!=0` (exit 2), sets `PYTHONDONTWRITEBYTECODE=1`, runs all 5 theorem/certification scripts, executes the dynamic primary-source literature audit, compiles and runs `cpp/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, verifies Python-vs-C++17 agreement, checks `PYC_COUNT=0` and `LEAK_HITS=0`, validates `manifest.json` (SHA-256), and runs all 36 adversarial tamper tests in isolated temporary directories.

## Repository Layout

- `proof.md` — Complete proofs of Theorems 1–5, exact statement/status of Conjecture C1, and open problems.
- `scripts/prove_theorem_{1..5}.py` — Symbolic, 80–100 dps Arb, and ED verification scripts.
- `scripts/audit_literature.py` — Dynamic calculation-based audit of primary sources (`AUD-01`–`AUD-10` + `MAN-01`–`MAN-11`; zero hardcoded verified/confirmed booleans).
- `scripts/generate_manifest.py` — Deterministic SHA-256 manifest builder and verifier.
- `scripts/tamper_tests.py` — 36 adversarial math/sign/formula, `-O`/`PYTHONOPTIMIZE`, manifest, and dynamic-audit tamper tests.
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 independent cross-check (Hermitian Jacobi ED + transfer matrix + harmonic Vandermonde solve).
- `data/*.json` — Machine-readable certified outputs generated by `./verify.sh`.
- `verify.sh` — Single-command end-to-end verification script.
- `manifest.json` — Deterministic SHA-256 checksums of all tracked files (excluding `.git/` and `manifest.json`).
- `log.md` — Chronological derivation notes and bugs caught and fixed during development.
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log.
- `LICENSE` — Apache-2.0 for code, CC BY 4.0 for text/data (see file for details).

No third-party PDFs, `.tex` sources, or copyrighted official files are redistributed in this repository.
