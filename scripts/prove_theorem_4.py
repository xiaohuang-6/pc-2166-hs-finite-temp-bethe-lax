#!/usr/bin/env python3
"""Theorem 4: Exact Weyl-ordered vs Kohn-Nirenberg Lax-Wigner obstruction for the
frozen Haldane-Shastry chain (comparing Bulchandani & Essler, arXiv:2609.03018v1,
Sep 2026) plus exact r=2 commutator norms and Q_{3,-q} / Q_{4,-q} checks.
"""
import json
import math
import os
import sys
from itertools import combinations
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parent.parent


def symbolic_z_m_commutator():
    """Exact algebraic verification of [Z^{-1}, M] = (Jq/2) Z^{-1} L = (Jq/2)(L Z^{-1} - q(P-1)Z^{-1})."""
    zi, zj, J, q = sp.symbols("z_i z_j J q")
    theta_ij = zi / (zi - zj)
    theta_ji = zj / (zj - zi)
    h_ij = (J * q * q / 4) * theta_ij * theta_ji
    M_ij = 2 * h_ij
    L_ij = q * theta_ij

    lhs = sp.simplify((1 / zi - 1 / zj) * M_ij)
    rhs1 = sp.simplify((J * q / 2) * (1 / zi) * L_ij)
    rhs2 = sp.simplify((J * q / 2) * (L_ij * (1 / zj) - q * (1 / zj)))
    assert sp.simplify(lhs - rhs1) == 0
    assert sp.simplify(lhs - rhs2) == 0

    # Also check [Z, M] = -(Jq/2) L Z = -(Jq/2)(Z L - q Z)
    lhs_p = sp.simplify((zi - zj) * M_ij)
    rhs_p1 = sp.simplify(-(J * q / 2) * L_ij * zj)
    rhs_p2 = sp.simplify(-(J * q / 2) * (zi * L_ij - q * zi))
    assert sp.simplify(lhs_p - rhs_p1) == 0
    assert sp.simplify(lhs_p - rhs_p2) == 0

    # Exact r=2, n=0 commutator: [Z^{-2}, M] = (Jq/2)(Z^{-1} L Z^{-1} + Z^{-2} L)
    lhs_r2 = sp.simplify((1 / zi**2 - 1 / zj**2) * M_ij)
    rhs_r2_kn = sp.simplify((J * q / 2) * (2 / zi**2) * L_ij)
    rem_r2_n0 = sp.simplify(lhs_r2 - rhs_r2_kn)
    # Exact off-diagonal remainder: +(J q^2 / 2) / (zi * zj) * P_{ij}
    expected_rem = sp.simplify((J * q * q / 2) / (zi * zj))
    assert sp.simplify(rem_r2_n0 - expected_rem) == 0

    # Check r=2, n=0 vs factor-Weyl S[Z^{-1}, Z^{-1}, L] = (1/3)(Z^{-2} L + Z^{-1} L Z^{-1} + L Z^{-2})
    # Note: [Z^{-2}, M] = (Jq/2)(Z^{-2} L + Z^{-1} L Z^{-1}), while RHS_factor_weyl = (Jq/3)(Z^{-2}L + Z^{-1}LZ^{-1} + LZ^{-2})
    # Remainder = (Jq/6)(Z^{-2}L + Z^{-1}LZ^{-1} - 2 L Z^{-2})
    z_l_z = L_ij / (zi * zj)
    z2_l = L_ij / (zi**2)
    l_z2 = L_ij / (zj**2)
    weyl_rhs = J * q * (z2_l + z_l_z + l_z2) / 3
    weyl_rem_n0 = sp.simplify(lhs_r2 - weyl_rhs)
    # Verify exact algebraic relation between Z^{-2}L, Z^{-1}LZ^{-1}, LZ^{-2}:
    # Z^{-1} L Z^{-1} = Z^{-2} L + q Z^{-1}(P-1)Z^{-1}  (off-diag: +q/(zi zj))
    # L Z^{-2} = Z^{-2} L + q (Z^{-1}(P-1)Z^{-1} + (P-1)Z^{-2})  (off-diag: +q(zi+zj)/(zi zj^2))
    assert sp.simplify(z_l_z - (z2_l + q / (zi * zj))) == 0
    assert sp.simplify(l_z2 - (z2_l + q * (zi + zj) / (zi * zj**2))) == 0
    # Verify lhs_r2 == (Jq/2)*(Z^{-2} L + Z^{-1} L Z^{-1})!
    assert sp.simplify(lhs_r2 - (J * q / 2) * (z2_l + z_l_z)) == 0
    # Substitute into lhs_r2 - weyl_rhs = (Jq/6)*(Z^{-2}L + Z^{-1}LZ^{-1} - 2 L Z^{-2})
    #   = -(Jq^2/6)*(Z^{-1}(P-I)Z^{-1} + 2(P-I)Z^{-2})  -> off-diag -(Jq^2/6)*(2 zi + zj)/(zi zj^2)
    expected_weyl_rem = -(J * q * q / 6) * (2 * zi + zj) / (zi * zj**2)
    assert sp.simplify(weyl_rem_n0 - expected_weyl_rem) == 0
    assert sp.simplify(expected_weyl_rem + (J * q * q / 6) * (1 / (zi * zj) + 2 / zj**2)) == 0

    return {
        "Zinv_M_commutator_left": True,
        "Zinv_M_commutator_right": True,
        "Zp_M_commutator_both": True,
        "r2_n0_KN_rem_exact": "+(J q^2 / 2) Z^{-1}(P - I)Z^{-1}",
        "r2_n0_factor_weyl_rem_exact": "-(J q^2 / 6)(Z^{-1}(P - I)Z^{-1} + 2(P - I)Z^{-2})",
        "r2_n0_KN_vs_Weyl_verified": True,
    }


def build_hs_and_lax(L):
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    dim = 1 << L

    def op_site(mat, i):
        r = np.array([[1.0 + 0j]])
        I2 = np.eye(2, dtype=complex)
        for k in range(L):
            r = np.kron(r, mat if k == i else I2)
        return r

    sx = np.array([[0, 1], [1, 0]], dtype=complex) / 2.0
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex) / 2.0
    sz = np.array([[1, 0], [0, -1]], dtype=complex) / 2.0
    Sx = [op_site(sx, i) for i in range(L)]
    Sy = [op_site(sy, i) for i in range(L)]
    Sz = [op_site(sz, i) for i in range(L)]
    P = {}
    H = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(i + 1, L):
            sij = Sx[i] @ Sx[j] + Sy[i] @ Sy[j] + Sz[i] @ Sz[j]
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            H += hij * sij
            P[(i, j)] = P[(j, i)] = 0.5 * np.eye(dim) + 2.0 * sij

    Lmat = np.zeros((L * dim, L * dim), dtype=complex)
    Mmat = np.zeros((L * dim, L * dim), dtype=complex)
    Zinv = np.zeros((L * dim, L * dim), dtype=complex)
    Sz_blk = np.zeros((L * dim, L * dim), dtype=complex)
    u = np.kron(np.ones((L, 1)), np.eye(dim, dtype=complex))
    for i in range(L):
        Zinv[i * dim:(i + 1) * dim, i * dim:(i + 1) * dim] = (z[i]**(-1)) * np.eye(dim)
        Sz_blk[i * dim:(i + 1) * dim, i * dim:(i + 1) * dim] = Sz[i]
        for j in range(L):
            if i != j:
                Lmat[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = q * (z[i] / (z[i] - z[j])) * P[(i, j)]
                hij = (math.pi / L)**2 / (4.0 * math.sin(math.pi * (i - j) / L)**2)
                Mmat[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = 2.0 * hij * P[(i, j)]
    for i in range(L):
        Mmat[i * dim:(i + 1) * dim, i * dim:(i + 1) * dim] = -sum(
            Mmat[i * dim:(i + 1) * dim, k * dim:(k + 1) * dim] for k in range(L) if k != i
        )
    return H, P, Lmat, Mmat, Zinv, Sz_blk, u, z, q, dim


def build_ordering_ops(Lmat, Zinv, r, n):
    I = np.eye(Lmat.shape[0], dtype=complex)
    Lp = [I]
    for _ in range(n):
        Lp.append(Lp[-1] @ Lmat)
    Zr = np.linalg.matrix_power(Zinv, r)
    ops = {}
    ops["KN"] = Zr @ Lp[n]
    ops["Sym"] = Zinv @ Lp[n] @ np.linalg.matrix_power(Zinv, r - 1) if r >= 2 else Zr @ Lp[n]
    ops["Weyl_symbol"] = sum(Lp[a] @ Zr @ Lp[n - a] for a in range(n + 1)) / (n + 1)
    # Factor-Weyl S[(Z^{-1})^r, L^n]: average over C(n+r, r) words
    words = []
    for pos in combinations(range(n + r), r):
        mat = I
        for t in range(n + r):
            mat = mat @ (Zinv if t in pos else Lmat)
        words.append(mat)
    ops["Weyl_factor"] = sum(words) / len(words)
    return ops


def check_weyl_and_charges(L):
    H, P, Lmat, Mmat, Zinv, Sz_blk, u, z, q, dim = build_hs_and_lax(L)
    br = lambda X: u.conj().T @ X @ u

    # First verify r=1 exact closure for n=0,1,2!
    r1_errs = {}
    for n in [0, 1, 2]:
        op_n = br(Sz_blk @ Zinv @ np.linalg.matrix_power(Lmat, n))
        op_n1 = br(Sz_blk @ Zinv @ np.linalg.matrix_power(Lmat, n + 1))
        lhs = 1j * (H @ op_n - op_n @ H)
        rhs = -1j * (q / 2.0) * op_n1
        r1_errs[f"n{n}"] = float(np.linalg.norm(lhs - rhs) / math.sqrt(dim))

    # Also verify exact Lax equation i[H, L] = i[L, M] (blockwise)
    H_blk = np.kron(np.eye(L, dtype=complex), H)
    lax_err = float(np.linalg.norm((H_blk @ Lmat - Lmat @ H_blk) - (Lmat @ Mmat - Mmat @ Lmat)) / math.sqrt(L * dim))
    assert lax_err < 1e-12

    # r=2 ordering comparison (normalized HS norm = ||.||_F / sqrt(L * 2^L))
    norm_fac = math.sqrt(L * dim)
    r2_rows = []
    for n in [0, 1, 2]:
        ops_n = build_ordering_ops(Lmat, Zinv, 2, n)
        ops_n1 = build_ordering_ops(Lmat, Zinv, 2, n + 1)
        row = {"n": n}
        for name in ["KN", "Sym", "Weyl_symbol", "Weyl_factor"]:
            on = br(Sz_blk @ ops_n[name])
            on1 = br(Sz_blk @ ops_n1[name])
            lhs = 1j * (H @ on - on @ H)
            rhs = -1j * (2.0 * q / 2.0) * on1
            row[name] = {
                "rem_norm": float(np.linalg.norm(lhs - rhs) / norm_fac),
                "lhs_norm": float(np.linalg.norm(lhs) / norm_fac),
            }
        # Also verify exact r=2, n=0 analytic identity: rem_KN = -i*(J q^2 / 2) br(Sz Z^{-1}(P-I)Z^{-1})
        P_blk = np.zeros((L * dim, L * dim), dtype=complex)
        for i in range(L):
            for j in range(L):
                P_blk[i * dim:(i + 1) * dim, j * dim:(j + 1) * dim] = np.eye(dim) if i == j else P[(i, j)]
        on0 = br(Sz_blk @ (Zinv @ Zinv))
        on1_kn = br(Sz_blk @ (Zinv @ Zinv @ Lmat))
        lhs0 = 1j * (H @ on0 - on0 @ H)
        rhs0 = -1j * q * on1_kn
        pred_rem0 = -1j * (q * q / 2.0) * br(Sz_blk @ Zinv @ (P_blk - np.eye(L * dim)) @ Zinv)
        if n == 0:
            row["KN_analytic_rem_err"] = float(np.linalg.norm((lhs0 - rhs0) - pred_rem0) / norm_fac)
            assert row["KN_analytic_rem_err"] < 1e-12
        r2_rows.append(row)

    # Check Q_{3,-q} exact relation to J^E_{-q} (crediting Chen #7790 Theorem 5!)
    # and check Q_{4,-q} off-Lax-frequency fraction!
    sval = lambda a, b: math.sin(math.pi * (a - b) / L)
    ev, ec = np.linalg.eigh(H)
    dE = ev[:, None] - ev[None, :]
    km = q * ((L - 1) / 2.0 - np.arange(L))
    target_w = -q * km / 2.0

    Q3q = np.zeros((dim, dim), dtype=complex)
    H_mq = np.zeros((dim, dim), dtype=complex)
    for i in range(L):
        for j in range(L):
            if j == i:
                continue
            H_mq += 0.5 * (z[i]**(-1)) * ((math.pi / L)**2 / (sval(i, j)**2)) * (0.5 * (P[(i, j)] - np.eye(dim)))
            for k in range(L):
                if k == i or k == j:
                    continue
                Q3q += (z[i]**(-1)) * (1j / (sval(i, j) * sval(j, k) * sval(k, i))) * (P[(i, j)] @ P[(j, k)])
    He = ec.conj().T @ H_mq @ ec
    Q3e = ec.conj().T @ Q3q @ ec
    # Note: Q3_{-q} = -8 (L/pi)^3 / q * [H, H_{-q}] (crediting Chen #7790 Theorem 5; Q3_{-q} vanishes identically at L=3)
    comm_H = H @ H_mq - H_mq @ H
    coeff_q3 = -8.0 * ((L / math.pi)**3) / q
    q3_norm = float(np.linalg.norm(Q3q))
    q3_vs_JE_err = (float(np.linalg.norm(Q3q - coeff_q3 * comm_H) / q3_norm)
                    if q3_norm > 1e-10 else 0.0)
    assert q3_vs_JE_err < 1e-12, (L, q3_vs_JE_err)
    q3_off_lax = int(sum(np.min(np.abs(target_w - x)) > 1e-8 for x in dE[np.abs(Q3e) > 1e-10]))

    # Check Q_{4,-q} (JLM 2026 Eq. (6))!
    q4_info = None
    if L <= 5:
        Q4q = np.zeros((dim, dim), dtype=complex)
        for i in range(L):
            for j in range(L):
                if j == i:
                    continue
                Q4q += (z[i]**(-1)) * (-2.0 / (sval(i, j)**4)) * P[(i, j)]
                for k in range(L):
                    if k == i or k == j:
                        continue
                    for l in range(L):
                        if l == i or l == j or l == k:
                            continue
                        Q4q += (z[i]**(-1)) * (1.0 / (sval(i, j) * sval(j, k) * sval(k, l) * sval(l, i))) * (
                            P[(i, j)] @ P[(j, k)] @ P[(k, l)]
                        )
        Q4e = ec.conj().T @ Q4q @ ec
        nz4 = np.abs(Q4e) > 1e-9
        off4 = [float(x) for x in dE[nz4] if np.min(np.abs(target_w - x)) > 1e-7]
        q4_info = {
            "nz_entries": int(nz4.sum()),
            "off_Lax_entries": len(off4),
            "total_weight_off_Lax": float(np.sum(np.abs(Q4e[nz4][[np.min(np.abs(target_w - x)) > 1e-7 for x in dE[nz4]]])**2) / np.sum(np.abs(Q4e)**2)),
        }

    return {
        "L": L,
        "lax_eq_err": lax_err,
        "r1_exact_closure_errs": r1_errs,
        "r2_orderings": r2_rows,
        "Q3_vs_JE_rel_err": q3_vs_JE_err,
        "Q3_off_Lax_entries": q3_off_lax,
        "Q4_check": q4_info,
    }


def main():
    sym = symbolic_z_m_commutator()
    rows = [check_weyl_and_charges(L) for L in [3, 4, 5]]
    for row in rows:
        assert row["lax_eq_err"] < 1e-12
        for k, v in row["r1_exact_closure_errs"].items():
            assert v < 1e-12, (row["L"], k, v)
        for r2 in row["r2_orderings"]:
            for name in ["KN", "Sym", "Weyl_symbol", "Weyl_factor"]:
                assert r2[name]["rem_norm"] > 1e-2, (row["L"], r2["n"], name, r2[name])
        assert row["Q3_off_Lax_entries"] == 0

    out = {
        "theorem": "T4_weyl_vs_KN_obstruction_and_Q3_Q4",
        "symbolic_checks": sym,
        "lattice_checks": rows,
        "weyl_vs_kn_L4_n1_ratio": rows[1]["r2_orderings"][1]["KN"]["rem_norm"] / rows[1]["r2_orderings"][1]["Weyl_factor"]["rem_norm"],
    }
    out_path = ROOT / "data" / "results_t4.json"
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"T4 PASS: wrote {out_path.name}; L=4 n=1 KN/Weyl_factor={out['weyl_vs_kn_L4_n1_ratio']:.3f}x")


if __name__ == "__main__":
    main()
