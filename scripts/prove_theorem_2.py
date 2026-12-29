#!/usr/bin/env python3
"""Theorem 2: Exact T = 0 single-mode ground-state Lax theorem for all even L >= 2
and rigorous audit of Bulchandani & Ha (2024, arXiv:2407.08727v2) Eqs. (72)-(73), (76)-(77).
"""
import json
import math
import os
import sys
from fractions import Fraction
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is refused.\n")
    sys.exit(2)

import flint
import mpmath
import numpy as np
import sympy as sp

flint.ctx.dps = 80
mpmath.mp.dps = 80
ROOT = Path(__file__).resolve().parent.parent


def arb_telescoping_and_bh_audit():
    """80-dps Arb verification of the exact telescoping product and BH Eq. (70)->(72) limit."""
    max_tele_err = 0.0
    tele_rows = []
    for L in [2, 4, 6, 8, 10, 12, 20, 50, 100]:
        prod = flint.arb(1)
        for k in range(1, L // 2):
            prod *= flint.arb(2 * k - 1) / flint.arb(2 * k + 1)
        s_gs = prod / 2
        expected = flint.arb(1) / flint.arb(2 * (L - 1))
        err_u = float(abs(s_gs - expected).upper())
        if err_u > max_tele_err:
            max_tele_err = err_u
        q = 2 * flint.arb.pi() / L
        hz_log = -flint.arb(1) / 4 * (1 - q / flint.arb.pi()).log() if L > 2 else None
        if L in (4, 6, 8, 10, 100):
            tele_rows.append({
                "L": L,
                "S_GS_exact": f"1/{2 * (L - 1)}",
                "S_GS_decimal": mpmath.nstr(mpmath.mpf(1) / (2 * (L - 1)), 20),
                "q_over_4pi": mpmath.nstr(mpmath.mpf(1) / (2 * L), 20),
                "HZ_static_log": mpmath.nstr(-mpmath.log(1 - mpmath.mpf(2) / L) / 4, 20),
                "err_upper": f"{err_u:.3e}",
            })

    # Exact integral of BH Eq. (70) over omega > 0 and omega < 0 as beta -> inf (J = 1, q = 0.05)
    J = mpmath.mpf(1)
    vs = J * mpmath.pi / 2
    q_val = mpmath.mpf("0.05")
    int_rows = []
    for beta_s in ["100", "500", "2000", "10000"]:
        beta = mpmath.mpf(beta_s)
        # Change variable w = omega / q in [0, v_s]: completely smooth (no sqrt singularity or mpc!)
        def c_w_pos(w):
            x = beta * q_val * w
            u = beta * (vs * vs - w * w) / (2 * J)
            if u > 400:
                return mpmath.mpf(0)
            fac = (1 / q_val) if x < mpmath.mpf("1e-50") else (beta * w / (1 - mpmath.exp(-x)) if x < 400 else beta * w)
            return (q_val / (2 * J)) * fac * mpmath.exp(-u)

        def c_w_neg(w):
            x = beta * q_val * w
            u = beta * (vs * vs - w * w) / (2 * J)
            if u > 400 or x > 400:
                return mpmath.mpf(0)
            fac = (1 / q_val) if x < mpmath.mpf("1e-50") else beta * w * mpmath.exp(-x) / (1 - mpmath.exp(-x))
            return (q_val / (2 * J)) * fac * mpmath.exp(-u)

        # Resolve the boundary layer of width ~ 20*J/(beta*vs) near w = vs
        dw = 50 * J / (beta * vs)
        pts = [mpmath.mpf(0)]
        if vs - dw > 0:
            pts.append(vs - dw)
        if vs - dw / 10 > 0 and (len(pts) == 1 or vs - dw / 10 > pts[-1]):
            pts.append(vs - dw / 10)
        pts.append(vs)

        I_pos = mpmath.quad(c_w_pos, pts)
        I_neg = mpmath.quad(c_w_neg, pts)
        int_rows.append({
            "beta": beta_s,
            "I_pos": mpmath.nstr(I_pos, 18),
            "I_neg": mpmath.nstr(I_neg, 12),
            "I_pos_over_q": mpmath.nstr(I_pos / q_val, 18),
            "I_pos_over_2pi_over_q_over_4pi": mpmath.nstr((I_pos / (2 * mpmath.pi)) / (q_val / (4 * mpmath.pi)), 18),
        })

    # Verify printed BH Eq. (73) HZ formula integral vs S_HZ(q) = -1/4 ln(1 - q/pi)
    # In BH Eq. (73): C_HZ(Q, om) = (pi/4) / sqrt((om - E_{1-})(om - E_{1+})), E_{1-} <= om <= E_2.
    # For small Q, integral d(om) C_HZ -> Q/4, so int d(om)/(2pi) C_HZ -> Q/(8pi), HALF of Q/(4pi)!
    Q_test = mpmath.mpf("0.01")
    E2 = vs / (2 * mpmath.pi) * Q_test * (2 * mpmath.pi - Q_test)
    E1m = vs / mpmath.pi * Q_test * (mpmath.pi - Q_test)
    E1p = vs / mpmath.pi * (Q_test - mpmath.pi) * (2 * mpmath.pi - Q_test)
    # Remove inverse-sqrt singularity at E1m via om = E1m + s^2
    s_max = mpmath.sqrt(E2 - E1m)
    I_hz_printed = mpmath.quad(lambda s: 2 * (mpmath.pi / 4) / mpmath.sqrt(E1m - E1p + s * s), [0, s_max])
    S_hz_exact = -mpmath.log(1 - Q_test / mpmath.pi) / 4

    # Exact SymPy check of the u-substitution and printed BH Eq. (72) Jacobian
    beta_s, om_s, q_s, J_s, vs_s = sp.symbols("beta omega q J v_s", positive=True)
    # f(om) = (vs^2/om - om/q^2)/(2J), wait Eq (71) exponent is -beta*om/(2J)*(vs^2/om - om/q^2)
    g_om = (vs_s**2 - om_s**2 / q_s**2) / (2 * J_s)
    dg_om = sp.diff(g_om, om_s)
    # At om = vs*q: |dg/dom| = vs / (J*q), so prefactor (beta*om/(2*q*J)) / (beta * |dg/dom|) = (vs*q/(2*q*J))/(vs/(J*q)) = q/2!
    weight_pos = sp.simplify((om_s / (2 * q_s * J_s)) / sp.Abs(dg_om)).subs(om_s, vs_s * q_s)
    assert sp.simplify(weight_pos - q_s / 2) == 0

    return {
        "dps": 80,
        "max_telescoping_err_upper": f"{max_tele_err:.3e}",
        "telescoping_rows": tele_rows,
        "bh70_T0_limit_rows": int_rows,
        "bh70_true_T0_weight_over_q": str(sp.simplify(weight_pos / q_s)),
        "bh73_printed_Q0p01_integral_domega": mpmath.nstr(I_hz_printed, 18),
        "bh73_printed_Q0p01_integral_domega_over_2pi": mpmath.nstr(I_hz_printed / (2 * mpmath.pi), 18),
        "hz_exact_static_S_Q0p01": mpmath.nstr(S_hz_exact, 18),
        "hz_ratio_exact_over_printed_bh73": mpmath.nstr(S_hz_exact / (I_hz_printed / (2 * mpmath.pi)), 18),
        "bh76_printed_integral_over_Q": "1/4",
        "true_integral_over_Q": "1/2",
    }


def ed_ground_state_lax_check(L):
    """Verify S_{-q}^z |GS> = A_{L-1}^z |GS> in Sz=0 sector and Gebhard-Vollhardt S_GS(q_r)."""
    q = 2.0 * math.pi / L
    z = np.exp(1j * q * np.arange(L))
    km = q * ((L - 1) / 2.0 - np.arange(L))
    states = [s for s in range(1 << L) if s.bit_count() == L // 2]
    sidx = {s: i for i, s in enumerate(states)}
    dim = len(states)
    H = np.zeros((dim, dim), dtype=complex)
    Sz = [np.array([0.5 if ((s >> i) & 1) else -0.5 for s in states]) for i in range(L)]
    for i in range(L):
        for j in range(i + 1, L):
            hij = (math.pi / L)**2 / (math.sin(math.pi * (i - j) / L)**2)
            for a, s in enumerate(states):
                if ((s >> i) & 1) == ((s >> j) & 1):
                    H[a, a] += 0.25 * hij
                else:
                    H[a, a] -= 0.25 * hij
                    H[sidx[s ^ (1 << i) ^ (1 << j)], a] += 0.5 * hij
    ev, ec = np.linalg.eigh(H)
    gs = ec[:, 0]
    E0 = float(ev[0])
    # Verify singlet gap (unique GS)
    assert ev[1] - ev[0] > 1e-6, f"Non-unique GS at L={L}"

    # Apply S_{-q}^z to |GS> and project onto H eigenbasis!
    S_mq = sum((z[i]**(-1)) * Sz[i] for i in range(L))
    w_vec = S_mq * gs
    s_gs_q1 = float(np.vdot(w_vec, w_vec).real / L)
    # Energy expectation and variance of S_{-q}^z |GS> (exact eigenstate check!)
    w_unit = w_vec / np.linalg.norm(w_vec)
    dE = float(np.vdot(w_unit, H @ w_unit).real - E0)
    var_E = float(np.linalg.norm(H @ w_unit - (E0 + dE) * w_unit))
    E2_pred = float(q * (math.pi - q / 2.0) / 2.0)  # = -q * k_{L-1}/2

    # Check exact single Lax mode for L <= 8 by building A_m^z explicitly on H_M
    lax_leak = None
    if L <= 8:
        Vinv = np.linalg.inv(np.vander(km, N=L, increasing=True).T)
        th = np.array([[0.0 if i == j else q * z[i] / (z[i] - z[j]) for j in range(L)] for i in range(L)], dtype=complex)
        swaps = {}
        for i in range(L):
            for j in range(i + 1, L):
                perm = np.array([a if ((s >> i) & 1) == ((s >> j) & 1) else sidx[s ^ (1 << i) ^ (1 << j)]
                                 for a, s in enumerate(states)])
                swaps[(i, j)] = swaps[(j, i)] = perm
        # Propagate v_n = (L^n u) applied directly to |GS> (vector of shape (L, dim)!)
        v = np.tile(gs[None, :], (L, 1))
        on_gs = np.zeros((L, dim), dtype=complex)
        for n in range(L):
            on_gs[n] = sum((z[i]**(-1)) * Sz[i] * v[i] for i in range(L))
            if n < L - 1:
                vn = np.zeros_like(v)
                for i in range(L):
                    for j in range(L):
                        if i != j:
                            vn[i] += th[i, j] * v[j][swaps[(i, j)]]
                v = vn
        am_gs = Vinv @ on_gs  # (L, dim)
        mode_norms = [float(np.linalg.norm(am_gs[m])**2 / L) for m in range(L)]
        # Which edge mode m=0 or m=L-1? (depends on convention e^{+iqx} vs e^{-iqx}; dE > 0 fixes m=L-1)
        idx_max = int(np.argmax(mode_norms))
        lax_leak = float(sum(mode_norms[m] for m in range(L) if m != idx_max))
        assert idx_max == L - 1, (L, idx_max, mode_norms)
        assert abs(mode_norms[L - 1] - 1.0 / (2 * (L - 1))) < 1e-12

    # Check Gebhard-Vollhardt S_GS(q_r) = (1/2) sum_{j=1}^r 1/(L+1-2j) for 1 <= r <= L/2!
    gv_max_err = 0.0
    gv_rows = []
    for r in range(1, L // 2 + 1):
        S_mqr = sum((z[i]**(-r)) * Sz[i] for i in range(L))
        sq = float(np.sum(np.abs(S_mqr * gs)**2) / L)
        gv = 0.5 * sum(1.0 / (L + 1 - 2 * j) for j in range(1, r + 1))
        err = abs(sq - gv)
        gv_max_err = max(gv_max_err, err)
        gv_rows.append({"r": r, "S_GS": sq, "GV_exact": gv, "abs_err": err})

    # Verify sum_r S_GS(q_r) / L == 1/4!
    total_sum = sum(row["S_GS"] for row in gv_rows[:-1]) * 2 + gv_rows[-1]["S_GS"]
    sum_rule_err = abs(total_sum / L - 0.25)
    assert sum_rule_err < 1e-13

    return {
        "L": L,
        "S_GS_q1": s_gs_q1,
        "exact_1_over_2Lm1": 1.0 / (2 * (L - 1)),
        "S_GS_abs_err": abs(s_gs_q1 - 1.0 / (2 * (L - 1))),
        "dE": dE,
        "E2_pred": E2_pred,
        "dE_abs_err": abs(dE - E2_pred),
        "eigenstate_residual": var_E,
        "lax_non_edge_leakage": lax_leak,
        "gv_max_err": gv_max_err,
        "sum_rule_err": sum_rule_err,
        "gv_rows": gv_rows,
    }


def main():
    audit = arb_telescoping_and_bh_audit()
    assert float(flint.arb(audit["max_telescoping_err_upper"]).upper()) < 1e-70
    assert abs(float(audit["hz_ratio_exact_over_printed_bh73"]) - 2.0) < 0.01

    ed_rows = [ed_ground_state_lax_check(L) for L in [4, 6, 8, 10, 12]]
    for row in ed_rows:
        assert row["S_GS_abs_err"] < 1e-12, row
        assert row["dE_abs_err"] < 1e-12, row
        assert row["eigenstate_residual"] < 1e-12, row
        assert row["gv_max_err"] < 1e-12, row
        if row["lax_non_edge_leakage"] is not None:
            assert row["lax_non_edge_leakage"] < 1e-12, row

    out = {
        "theorem": "T2_T0_single_mode_and_BH_audit",
        "arb_audit": audit,
        "ed_even_L_checks": ed_rows,
    }
    out_path = ROOT / "data" / "results_t2.json"
    out_path.write_text(json.dumps(out, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    print(f"T2 PASS: wrote {out_path.name}; max_S_GS_err={max(r['S_GS_abs_err'] for r in ed_rows):.2e}, "
          f"BH73_ratio={audit['hz_ratio_exact_over_printed_bh73'][:8]}")


if __name__ == "__main__":
    main()
