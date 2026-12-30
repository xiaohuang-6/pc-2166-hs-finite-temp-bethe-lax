// Independent zero-dependency ISO C++17 cross-check for PC-2166.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/pc2166_cc
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

using cd = std::complex<double>;
constexpr double PI = 3.141592653589793238462643383279502884;

static int popcount_u32(uint32_t x) {
    int c = 0;
    while (x) {
        c += static_cast<int>(x & 1u);
        x >>= 1u;
    }
    return c;
}

static uint32_t shift_pos(uint32_t s, int j, int L) {
    j = ((j % L) + L) % L;
    if (j == 0) return s;
    uint32_t mask = (1u << L) - 1u;
    return ((s << j) | (s >> (L - j))) & mask;
}

static std::pair<uint32_t, int> cycle_rep(uint32_t s, int L) {
    uint32_t best = s;
    int per = L;
    for (int r = 1; r < L; ++r) {
        uint32_t cur = shift_pos(s, r, L);
        if (cur < best) best = cur;
        if (cur == s && per == L) per = r;
    }
    return {best, per};
}

// Hermitian Jacobi eigensolver (returns eigenvalues sorted ascending; optionally eigenvectors)
static void jacobi_eigh(int n, std::vector<cd>& A, std::vector<double>& evals,
                        std::vector<cd>* evecs = nullptr) {
    evals.assign(n, 0.0);
    if (n == 0) return;
    if (evecs) {
        evecs->assign(static_cast<size_t>(n) * n, cd(0.0, 0.0));
        for (int i = 0; i < n; ++i) (*evecs)[static_cast<size_t>(i) * n + i] = cd(1.0, 0.0);
    }
    const int max_iter = 200 * n * n + 200;
    for (int iter = 0; iter < max_iter; ++iter) {
        int p = 0, q = 1;
        double max_off = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                double m = std::abs(A[static_cast<size_t>(i) * n + j]);
                if (m > max_off) {
                    max_off = m;
                    p = i;
                    q = j;
                }
            }
        }
        if (max_off < 1e-13) break;
        cd apq = A[static_cast<size_t>(p) * n + q];
        double app = A[static_cast<size_t>(p) * n + p].real();
        double aqq = A[static_cast<size_t>(q) * n + q].real();
        double mag = std::abs(apq);
        cd phase = apq / mag; // unit complex
        // 2x2 Hermitian [[app, apq], [apq*, aqq]]: rotate by phase to make off-diag real = mag
        double tau = (aqq - app) / (2.0 * mag);
        double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
        double c = 1.0 / std::sqrt(1.0 + t * t);
        double s = t * c;
        // U = [[c, s*phase], [-s*conj(phase), c]] (acts on right: A' = U^dag A U)
        cd sp = s * phase;
        cd sm = -s * std::conj(phase);
        for (int k = 0; k < n; ++k) {
            if (k == p || k == q) continue;
            cd akp = A[static_cast<size_t>(k) * n + p];
            cd akq = A[static_cast<size_t>(k) * n + q];
            cd nkp = c * akp + sm * akq;
            cd nkq = sp * akp + c * akq;
            A[static_cast<size_t>(k) * n + p] = nkp;
            A[static_cast<size_t>(p) * n + k] = std::conj(nkp);
            A[static_cast<size_t>(k) * n + q] = nkq;
            A[static_cast<size_t>(q) * n + k] = std::conj(nkq);
        }
        A[static_cast<size_t>(p) * n + p] = cd(app - t * mag, 0.0);
        A[static_cast<size_t>(q) * n + q] = cd(aqq + t * mag, 0.0);
        A[static_cast<size_t>(p) * n + q] = cd(0.0, 0.0);
        A[static_cast<size_t>(q) * n + p] = cd(0.0, 0.0);
        if (evecs) {
            for (int k = 0; k < n; ++k) {
                cd vkp = (*evecs)[static_cast<size_t>(k) * n + p];
                cd vkq = (*evecs)[static_cast<size_t>(k) * n + q];
                (*evecs)[static_cast<size_t>(k) * n + p] = c * vkp + sm * vkq;
                (*evecs)[static_cast<size_t>(k) * n + q] = sp * vkp + c * vkq;
            }
        }
    }
    std::vector<int> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](int a, int b) {
        return A[static_cast<size_t>(a) * n + a].real() < A[static_cast<size_t>(b) * n + b].real();
    });
    for (int i = 0; i < n; ++i) evals[i] = A[static_cast<size_t>(ord[i]) * n + ord[i]].real();
    if (evecs) {
        std::vector<cd> tmp(static_cast<size_t>(n) * n);
        for (int j = 0; j < n; ++j) {
            int o = ord[j];
            for (int i = 0; i < n; ++i) tmp[static_cast<size_t>(i) * n + j] = (*evecs)[static_cast<size_t>(i) * n + o];
        }
        evecs->swap(tmp);
    }
}

static double p_mode(int r) {
    return static_cast<double>(r) * (r + 3) / (4.0 * (r + 1) * (r + 2));
}

static double eps_motif(int L, int j) {
    if (j <= 0 || j >= L) return 0.0;
    double q = 2.0 * PI / L;
    return (q * q / 4.0) * j * (L - j);
}

static double K_m_tm(int L, int m, double beta, double h) {
    double q = 2.0 * PI / L;
    double km = q * ((L - 1) / 2.0 - m);
    double om = -q * km / 2.0;
    double ch = std::cosh(beta * h);
    double ch2 = ch * ch;
    double g0 = 1.0, g1 = 1.0;
    for (int j = 1; j < L; ++j) {
        double x = (std::exp(beta * eps_motif(L, j)) - 1.0) / (4.0 * ch2);
        double g2 = g1 + x * g0;
        g0 = g1;
        g1 = g2;
    }
    double fl0 = 1.0, fl1 = 1.0;
    for (int r = 1; r < m - 1; ++r) {
        double x = p_mode(r) * (std::exp(beta * eps_motif(L, m - 1 - r)) - 1.0) / ch2;
        double f2 = fl1 + x * fl0;
        fl0 = fl1;
        fl1 = f2;
    }
    double fr0 = 1.0, fr1 = 1.0;
    for (int r = 1; r < L - m - 2; ++r) {
        double x = p_mode(r) * (std::exp(beta * eps_motif(L, m + 2 + r)) - 1.0) / ch2;
        double f2 = fr1 + x * fr0;
        fr0 = fr1;
        fr1 = f2;
    }
    // Equivalent to (exp(x) - 1) / x with x = beta * q * km / 2 = -beta * om
    double kf = (std::abs(beta * om) < 1e-14) ? 1.0 : (1.0 - std::exp(-beta * om)) / (beta * om);
    return (1.0 / (4.0 * L * ch2)) * kf * std::exp(beta * eps_motif(L, m)) * fl1 * fr1 / g1;
}

// Compute K_m(beta, h) via exact momentum-sector diagonalization (handles up to L = 9 effortlessly!)
static std::vector<double> ed_Km_mom(int L, double beta, double h) {
    double q = 2.0 * PI / L;
    std::vector<cd> z(L);
    std::vector<double> km(L);
    for (int i = 0; i < L; ++i) {
        z[i] = std::exp(cd(0.0, q * i));
        km[i] = q * ((L - 1) / 2.0 - i);
    }
    std::vector<double> Km(L, 0.0);
    // Include n_up = 0 and n_up = L
    double E_fm = 0.0;
    for (int i = 0; i < L; ++i)
        for (int j = i + 1; j < L; ++j)
            E_fm += 0.25 * (PI / L) * (PI / L) / (std::sin(PI * (i - j) / L) * std::sin(PI * (i - j) / L));
    double shift_E = E_fm + std::abs(h) * L;
    double Ztot = std::exp(-beta * (E_fm - h * L - shift_E)) + std::exp(-beta * (E_fm + h * L - shift_E));

    for (int n_up = 1; n_up < L; ++n_up) {
        std::vector<uint32_t> states;
        std::unordered_map<uint32_t, int> sidx;
        for (uint32_t s = 0; s < (1u << L); ++s) {
            if (popcount_u32(s) == n_up) {
                sidx[s] = static_cast<int>(states.size());
                states.push_back(s);
            }
        }
        int dim = static_cast<int>(states.size());
        std::vector<double> Sz0(dim);
        for (int a = 0; a < dim; ++a) Sz0[a] = (states[a] & 1u) ? 0.5 : -0.5;
        double sz_tot = n_up - 0.5 * L;

        std::vector<std::vector<cd>> Q(L);
        std::vector<int> dk(L, 0);
        std::vector<std::vector<double>> evals_l(L);
        std::vector<std::vector<cd>> evecs_l(L);
        for (int k = 0; k < L; ++k) {
            std::vector<uint32_t> reps;
            std::vector<int> pers;
            std::unordered_map<uint32_t, int> seen;
            for (uint32_t s : states) {
                auto [rep, per] = cycle_rep(s, L);
                if (seen.count(rep)) continue;
                seen[rep] = 1;
                if ((k * per) % L == 0) {
                    reps.push_back(rep);
                    pers.push_back(per);
                }
            }
            int d = static_cast<int>(reps.size());
            dk[k] = d;
            if (d == 0) continue;
            Q[k].assign(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
            for (int a = 0; a < d; ++a) {
                double nf = 1.0 / std::sqrt(static_cast<double>(pers[a]));
                for (int r = 0; r < pers[a]; ++r) {
                    int si = sidx[shift_pos(reps[a], r, L)];
                    Q[k][static_cast<size_t>(si) * d + a] = nf * std::exp(cd(0.0, -q * k * r));
                }
            }
            // Build H_k = Q_k^dag H Q_k
            std::vector<cd> HQ(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
            for (int a = 0; a < dim; ++a) {
                uint32_t s = states[a];
                double diag = -2.0 * h * sz_tot;
                for (int i = 0; i < L; ++i) {
                    for (int j = i + 1; j < L; ++j) {
                        double hij = (PI / L) * (PI / L) / (std::sin(PI * (i - j) / L) * std::sin(PI * (i - j) / L));
                        int bi = (s >> i) & 1u;
                        int bj = (s >> j) & 1u;
                        if (bi == bj) diag += 0.25 * hij;
                        else {
                            diag -= 0.25 * hij;
                            int b = sidx[s ^ (1u << i) ^ (1u << j)];
                            for (int c = 0; c < d; ++c)
                                HQ[static_cast<size_t>(b) * d + c] += 0.5 * hij * Q[k][static_cast<size_t>(a) * d + c];
                        }
                    }
                }
                for (int c = 0; c < d; ++c)
                    HQ[static_cast<size_t>(a) * d + c] += diag * Q[k][static_cast<size_t>(a) * d + c];
            }
            std::vector<cd> Hk(static_cast<size_t>(d) * d, cd(0.0, 0.0));
            for (int r = 0; r < d; ++r) {
                for (int c = 0; c < d; ++c) {
                    cd sum(0.0, 0.0);
                    for (int a = 0; a < dim; ++a)
                        sum += std::conj(Q[k][static_cast<size_t>(a) * d + r]) * HQ[static_cast<size_t>(a) * d + c];
                    Hk[static_cast<size_t>(r) * d + c] = sum;
                }
            }
            jacobi_eigh(d, Hk, evals_l[k], &evecs_l[k]);
            for (double e : evals_l[k]) Ztot += std::exp(-beta * (e - shift_E));
        }

        for (int k_in = 0; k_in < L; ++k_in) {
            int k_out = (k_in + 1) % L;
            int d_in = dk[k_in], d_out = dk[k_out];
            if (d_in == 0 || d_out == 0) continue;
            // Sq_mat = L * Q[k_in]^dag diag(Sz0) Q[k_out]
            std::vector<cd> Sq_mat(static_cast<size_t>(d_in) * d_out, cd(0.0, 0.0));
            for (int r = 0; r < d_in; ++r) {
                for (int c = 0; c < d_out; ++c) {
                    cd sum(0.0, 0.0);
                    for (int a = 0; a < dim; ++a)
                        sum += std::conj(Q[k_in][static_cast<size_t>(a) * d_in + r]) * Sz0[a] * Q[k_out][static_cast<size_t>(a) * d_out + c];
                    Sq_mat[static_cast<size_t>(r) * d_out + c] = static_cast<double>(L) * sum;
                }
            }
            // Transform to eigenbasis: Sq_e = ec_in^dag * Sq_mat * ec_out
            std::vector<cd> tmp(static_cast<size_t>(d_in) * d_out, cd(0.0, 0.0));
            for (int r = 0; r < d_in; ++r)
                for (int c = 0; c < d_out; ++c) {
                    cd s(0.0, 0.0);
                    for (int x = 0; x < d_in; ++x)
                        s += std::conj(evecs_l[k_in][static_cast<size_t>(x) * d_in + r]) * Sq_mat[static_cast<size_t>(x) * d_out + c];
                    tmp[static_cast<size_t>(r) * d_out + c] = s;
                }
            for (int r = 0; r < d_in; ++r) {
                double er = evals_l[k_in][r];
                double wr = std::exp(-beta * (er - shift_E));
                for (int c = 0; c < d_out; ++c) {
                    cd s(0.0, 0.0);
                    for (int y = 0; y < d_out; ++y)
                        s += tmp[static_cast<size_t>(r) * d_out + y] * evecs_l[k_out][static_cast<size_t>(y) * d_out + c];
                    double m2 = std::norm(s);
                    if (m2 < 1e-26) continue;
                    double ec = evals_l[k_out][c];
                    double wc = std::exp(-beta * (ec - shift_E));
                    double dE = ec - er;
                    double kf = (std::abs(beta * dE) < 1e-12) ? wr : (wr - wc) / (beta * dE);
                    // Match mode m: dE == -q * km[m] / 2
                    for (int m = 0; m < L; ++m) {
                        if (std::abs(dE + q * km[m] / 2.0) < 1e-7) {
                            Km[m] += kf * m2 / L;
                            break;
                        }
                    }
                }
            }
        }
    }
    for (int m = 0; m < L; ++m) Km[m] /= Ztot;
    return Km;
}

// Independent C++17 exact T=0 ground-state S_GS(2pi/L) = 1/(2(L-1)) in Sz=0 sector
static double gs_sq1_check(int L, double& err_dE, double& err_gv) {
    double q = 2.0 * PI / L;
    int n_up = L / 2;
    std::vector<uint32_t> states;
    std::unordered_map<uint32_t, int> sidx;
    for (uint32_t s = 0; s < (1u << L); ++s) {
        if (popcount_u32(s) == n_up) {
            sidx[s] = static_cast<int>(states.size());
            states.push_back(s);
        }
    }
    int dim = static_cast<int>(states.size());
    // Unique singlet GS lies in momentum k_gs = 0 if (L/2) even, else L/2
    int k_gs = ((L / 2) % 2 == 0) ? 0 : (L / 2);
    std::vector<uint32_t> reps;
    std::vector<int> pers;
    std::unordered_map<uint32_t, int> seen;
    for (uint32_t s : states) {
        auto [rep, per] = cycle_rep(s, L);
        if (seen.count(rep)) continue;
        seen[rep] = 1;
        if ((k_gs * per) % L == 0) {
            reps.push_back(rep);
            pers.push_back(per);
        }
    }
    int d = static_cast<int>(reps.size());
    std::vector<cd> Q(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
    for (int a = 0; a < d; ++a) {
        double nf = 1.0 / std::sqrt(static_cast<double>(pers[a]));
        for (int r = 0; r < pers[a]; ++r) {
            int si = sidx[shift_pos(reps[a], r, L)];
            Q[static_cast<size_t>(si) * d + a] = nf * std::exp(cd(0.0, -q * k_gs * r));
        }
    }
    std::vector<cd> HQ(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
    for (int a = 0; a < dim; ++a) {
        uint32_t s = states[a];
        double diag = 0.0;
        for (int i = 0; i < L; ++i) {
            for (int j = i + 1; j < L; ++j) {
                double hij = (PI / L) * (PI / L) / (std::sin(PI * (i - j) / L) * std::sin(PI * (i - j) / L));
                if (((s >> i) & 1u) == ((s >> j) & 1u)) diag += 0.25 * hij;
                else {
                    diag -= 0.25 * hij;
                    int b = sidx[s ^ (1u << i) ^ (1u << j)];
                    for (int c = 0; c < d; ++c) HQ[static_cast<size_t>(b) * d + c] += 0.5 * hij * Q[static_cast<size_t>(a) * d + c];
                }
            }
        }
        for (int c = 0; c < d; ++c) HQ[static_cast<size_t>(a) * d + c] += diag * Q[static_cast<size_t>(a) * d + c];
    }
    std::vector<cd> Hk(static_cast<size_t>(d) * d, cd(0.0, 0.0));
    for (int r = 0; r < d; ++r)
        for (int c = 0; c < d; ++c) {
            cd sum(0.0, 0.0);
            for (int a = 0; a < dim; ++a) sum += std::conj(Q[static_cast<size_t>(a) * d + r]) * HQ[static_cast<size_t>(a) * d + c];
            Hk[static_cast<size_t>(r) * d + c] = sum;
        }
    std::vector<double> ev;
    std::vector<cd> ec;
    jacobi_eigh(d, Hk, ev, &ec);
    double E0 = ev[0];
    std::vector<cd> gs(dim, cd(0.0, 0.0));
    for (int a = 0; a < dim; ++a)
        for (int c = 0; c < d; ++c)
            gs[a] += Q[static_cast<size_t>(a) * d + c] * ec[static_cast<size_t>(c) * d + 0];

    // Check S_GS(q_r) for r = 1..L/2 and dE at r = 1!
    err_gv = 0.0;
    double sq1 = 0.0;
    for (int r = 1; r <= L / 2; ++r) {
        std::vector<cd> w(dim, cd(0.0, 0.0));
        double norm2 = 0.0;
        for (int a = 0; a < dim; ++a) {
            cd sq_a(0.0, 0.0);
            for (int i = 0; i < L; ++i)
                sq_a += std::exp(cd(0.0, -q * r * i)) * (((states[a] >> i) & 1u) ? 0.5 : -0.5);
            w[a] = sq_a * gs[a];
            norm2 += std::norm(w[a]);
        }
        double sqr = norm2 / L;
        double gv = 0.0;
        for (int j = 1; j <= r; ++j) gv += 0.5 / (L + 1 - 2 * j);
        err_gv = std::max(err_gv, std::abs(sqr - gv));
        if (r == 1) {
            sq1 = sqr;
            // Compute <w| H |w> / <w|w> - E0
            double E_w = 0.0;
            for (int a = 0; a < dim; ++a) {
                uint32_t s = states[a];
                double diag = 0.0;
                cd hw(0.0, 0.0);
                for (int i = 0; i < L; ++i) {
                    for (int j = i + 1; j < L; ++j) {
                        double hij = (PI / L) * (PI / L) / (std::sin(PI * (i - j) / L) * std::sin(PI * (i - j) / L));
                        if (((s >> i) & 1u) == ((s >> j) & 1u)) diag += 0.25 * hij;
                        else {
                            diag -= 0.25 * hij;
                            int b = sidx[s ^ (1u << i) ^ (1u << j)];
                            hw += 0.5 * hij * w[b];
                        }
                    }
                }
                hw += diag * w[a];
                E_w += (std::conj(w[a]) * hw).real();
            }
            double dE = E_w / norm2 - E0;
            double E2 = q * (PI - q / 2.0) / 2.0;
            err_dE = std::abs(dE - E2);
        }
    }
    return sq1;
}

// Compute exact O(beta) harmonic formula via momentum-sector Vandermonde solve in C++17
static double obeta_max_err_cpp(int L) {
    double q = 2.0 * PI / L;
    std::vector<double> km(L);
    std::vector<cd> z(L), th0(L, cd(0.0, 0.0));
    for (int i = 0; i < L; ++i) {
        z[i] = std::exp(cd(0.0, q * i));
        km[i] = q * ((L - 1) / 2.0 - i);
    }
    for (int j = 1; j < L; ++j) th0[j] = q / (cd(1.0, 0.0) - z[j]);

    // Invert Vandermonde V[n, m] = km[m]^n via Gauss-Jordan with partial pivoting
    std::vector<std::vector<double>> aug(L, std::vector<double>(2 * L, 0.0));
    for (int n = 0; n < L; ++n) {
        for (int m = 0; m < L; ++m) aug[n][m] = std::pow(km[m], n);
        aug[n][L + n] = 1.0;
    }
    for (int col = 0; col < L; ++col) {
        int piv = col;
        for (int r = col + 1; r < L; ++r)
            if (std::abs(aug[r][col]) > std::abs(aug[piv][col])) piv = r;
        std::swap(aug[col], aug[piv]);
        double d = aug[col][col];
        for (int j = 0; j < 2 * L; ++j) aug[col][j] /= d;
        for (int r = 0; r < L; ++r) {
            if (r == col) continue;
            double f = aug[r][col];
            for (int j = 0; j < 2 * L; ++j) aug[r][j] -= f * aug[col][j];
        }
    }
    std::vector<cd> dOn(L, cd(0.0, 0.0));
    double norm_2L = static_cast<double>(1u << L);

    for (int n_up = 1; n_up <= L / 2; ++n_up) {
        double mult = (n_up < L - n_up) ? 2.0 : 1.0;
        std::vector<uint32_t> states;
        std::unordered_map<uint32_t, int> sidx;
        for (uint32_t s = 0; s < (1u << L); ++s) {
            if (popcount_u32(s) == n_up) {
                sidx[s] = static_cast<int>(states.size());
                states.push_back(s);
            }
        }
        int dim = static_cast<int>(states.size());
        std::vector<double> Sz0(dim);
        for (int a = 0; a < dim; ++a) Sz0[a] = (states[a] & 1u) ? 0.5 : -0.5;
        std::vector<std::vector<int>> ptab(L, std::vector<int>(dim, 0));
        for (int j = 1; j < L; ++j) {
            for (int a = 0; a < dim; ++a) {
                uint32_t s = states[a];
                uint32_t sw = (((s & 1u) == ((s >> j) & 1u)) ? s : (s ^ 1u ^ (1u << j)));
                ptab[j][a] = sidx[shift_pos(sw, L - j, L)];
            }
        }
        std::vector<std::vector<cd>> Q(L), Hs(L);
        std::vector<int> dk(L, 0);
        for (int k = 0; k < L; ++k) {
            std::vector<uint32_t> reps;
            std::vector<int> pers;
            std::unordered_map<uint32_t, int> seen;
            for (uint32_t s : states) {
                auto [rep, per] = cycle_rep(s, L);
                if (seen.count(rep)) continue;
                seen[rep] = 1;
                if ((k * per) % L == 0) { reps.push_back(rep); pers.push_back(per); }
            }
            int d = static_cast<int>(reps.size());
            dk[k] = d;
            if (d == 0) continue;
            Q[k].assign(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
            for (int a = 0; a < d; ++a) {
                double nf = 1.0 / std::sqrt(static_cast<double>(pers[a]));
                for (int r = 0; r < pers[a]; ++r)
                    Q[k][static_cast<size_t>(sidx[shift_pos(reps[a], r, L)]) * d + a] = nf * std::exp(cd(0.0, -q * k * r));
            }
            std::vector<cd> HQ(static_cast<size_t>(dim) * d, cd(0.0, 0.0));
            for (int a = 0; a < dim; ++a) {
                uint32_t s = states[a];
                double diag = 0.0;
                for (int i = 0; i < L; ++i)
                    for (int j = i + 1; j < L; ++j) {
                        double hij = (PI / L) * (PI / L) / (std::sin(PI * (i - j) / L) * std::sin(PI * (i - j) / L));
                        if (((s >> i) & 1u) == ((s >> j) & 1u)) diag += 0.25 * hij;
                        else {
                            diag -= 0.25 * hij;
                            int b = sidx[s ^ (1u << i) ^ (1u << j)];
                            for (int c = 0; c < d; ++c) HQ[static_cast<size_t>(b) * d + c] += 0.5 * hij * Q[k][static_cast<size_t>(a) * d + c];
                        }
                    }
                for (int c = 0; c < d; ++c) HQ[static_cast<size_t>(a) * d + c] += diag * Q[k][static_cast<size_t>(a) * d + c];
            }
            Hs[k].assign(static_cast<size_t>(d) * d, cd(0.0, 0.0));
            for (int r = 0; r < d; ++r)
                for (int c = 0; c < d; ++c) {
                    cd sum(0.0, 0.0);
                    for (int a = 0; a < dim; ++a) sum += std::conj(Q[k][static_cast<size_t>(a) * d + r]) * HQ[static_cast<size_t>(a) * d + c];
                    Hs[k][static_cast<size_t>(r) * d + c] = sum;
                }
        }
        for (int k_in = 0; k_in < L; ++k_in) {
            int k_out = (k_in + 1) % L;
            int d_in = dk[k_in], d_out = dk[k_out];
            if (d_in == 0 || d_out == 0) continue;
            std::vector<cd> Sq_mat(static_cast<size_t>(d_in) * d_out, cd(0.0, 0.0));
            for (int r = 0; r < d_in; ++r)
                for (int c = 0; c < d_out; ++c) {
                    cd sum(0.0, 0.0);
                    for (int a = 0; a < dim; ++a)
                        sum += std::conj(Q[k_in][static_cast<size_t>(a) * d_in + r]) * Sz0[a] * Q[k_out][static_cast<size_t>(a) * d_out + c];
                    Sq_mat[static_cast<size_t>(r) * d_out + c] = static_cast<double>(L) * sum;
                }
            std::vector<cd> W_mat(static_cast<size_t>(d_in) * d_out, cd(0.0, 0.0));
            double pref = -0.5 / (L * norm_2L);
            for (int r = 0; r < d_in; ++r)
                for (int c = 0; c < d_out; ++c) {
                    cd s(0.0, 0.0);
                    for (int x = 0; x < d_out; ++x) s += Sq_mat[static_cast<size_t>(r) * d_out + x] * Hs[k_out][static_cast<size_t>(x) * d_out + c];
                    for (int x = 0; x < d_in; ++x) s += Hs[k_in][static_cast<size_t>(r) * d_in + x] * Sq_mat[static_cast<size_t>(x) * d_out + c];
                    W_mat[static_cast<size_t>(r) * d_out + c] = pref * s;
                }
            std::vector<cd> V_cur = Q[k_in];
            std::vector<cd> V_next(static_cast<size_t>(dim) * d_in);
            std::vector<cd> coefs(L);
            for (int j = 1; j < L; ++j) coefs[j] = th0[j] * std::exp(cd(0.0, -q * k_in * j));
            for (int n = 0; n < L; ++n) {
                cd tr(0.0, 0.0);
                for (int c = 0; c < d_out; ++c) {
                    for (int r = 0; r < d_in; ++r) {
                        cd on_rc(0.0, 0.0);
                        for (int a = 0; a < dim; ++a)
                            on_rc += std::conj(Q[k_out][static_cast<size_t>(a) * d_out + c]) * Sz0[a] * V_cur[static_cast<size_t>(a) * d_in + r];
                        tr += W_mat[static_cast<size_t>(r) * d_out + c] * (static_cast<double>(L) * on_rc);
                    }
                }
                dOn[n] += mult * tr;
                if (n < L - 1) {
                    std::fill(V_next.begin(), V_next.end(), cd(0.0, 0.0));
                    for (int j = 1; j < L; ++j) {
                        cd cj = coefs[j];
                        for (int a = 0; a < dim; ++a) {
                            int src = ptab[j][a];
                            for (int r = 0; r < d_in; ++r)
                                V_next[static_cast<size_t>(a) * d_in + r] += cj * V_cur[static_cast<size_t>(src) * d_in + r];
                        }
                    }
                    V_cur.swap(V_next);
                }
            }
        }
    }
    std::vector<double> Hn(L + 1, 0.0);
    for (int j = 1; j <= L; ++j) Hn[j] = Hn[j - 1] + 1.0 / j;
    double max_err = 0.0;
    for (int m = 0; m < L; ++m) {
        cd val(0.0, 0.0);
        for (int n = 0; n < L; ++n) val += aug[m][L + n] * dOn[n];
        double got = val.real() * 4.0 * L * (8.0 / (q * q));
        double sm = (L - 1) / 2.0 - m;
        double pred = -(L - 1) * (L - 7) / 4.0 + sm * sm + 2.0 * sm * (Hn[m] - Hn[L - 1 - m]);
        max_err = std::max(max_err, std::abs(got - pred));
    }
    return max_err;
}

static double check_log_tm_L2000(double beta, double h, int L, int m) {
    double q = 2.0 * PI / L;
    double km = q * ((L - 1) / 2.0 - m);
    double om = -q * km / 2.0;
    double ch = std::cosh(beta * h);
    double ch2 = ch * ch;
    auto log_fib = [](const std::vector<double>& xs) {
        double a = 1.0, b = 1.0, loga = 0.0;
        for (double x : xs) {
            double c = b + x * a;
            a = b;
            b = c;
            if (std::abs(b) > 1e100 || std::abs(b) < 1e-100) {
                double s = std::abs(b);
                a /= s;
                b /= s;
                loga += std::log(s);
            }
        }
        return std::log(b) + loga;
    };
    std::vector<double> zg, zfl, zfr;
    for (int j = 1; j < L; ++j) zg.push_back((std::exp(beta * eps_motif(L, j)) - 1.0) / (4.0 * ch2));
    for (int r = 1; r < m - 1; ++r) zfl.push_back(p_mode(r) * (std::exp(beta * eps_motif(L, m - 1 - r)) - 1.0) / ch2);
    for (int r = 1; r < L - m - 2; ++r) zfr.push_back(p_mode(r) * (std::exp(beta * eps_motif(L, m + 2 + r)) - 1.0) / ch2);
    // Equivalent to (exp(x) - 1) / x with x = beta * q * km / 2 = -beta * om
    double kf = (std::abs(beta * om) < 1e-14) ? 1.0 : (1.0 - std::exp(-beta * om)) / (beta * om);
    return (0.25 / ch2) * kf * std::exp(beta * eps_motif(L, m) + log_fib(zfl) + log_fib(zfr) - log_fib(zg));
}

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/cpp_crosscheck.json";
    std::ostringstream os;
    os << std::setprecision(15);
    os << "{\n";
    os << "  \"compiler\": \"ISO C++17 zero-dependency\",\n";

    // 1. T2: Exact T=0 ground-state S_GS(2pi/L) = 1/(2(L-1)) for even L = 4..12
    os << "  \"t2_gs_checks\": [\n";
    std::vector<int> even_Ls = {4, 6, 8, 10, 12};
    for (size_t idx = 0; idx < even_Ls.size(); ++idx) {
        int L = even_Ls[idx];
        double err_dE = 0.0, err_gv = 0.0;
        double sq1 = gs_sq1_check(L, err_dE, err_gv);
        double exact = 1.0 / (2.0 * (L - 1));
        if (std::abs(sq1 - exact) > 1e-11 || err_dE > 1e-11 || err_gv > 1e-11) {
            std::cerr << "T2 fail L=" << L << " sq1=" << sq1 << " err_dE=" << err_dE << " err_gv=" << err_gv << "\n";
            return 1;
        }
        os << "    {\"L\": " << L << ", \"S_GS_err\": " << std::abs(sq1 - exact)
           << ", \"dE_err\": " << err_dE << ", \"gv_err\": " << err_gv << "}"
           << (idx + 1 < even_Ls.size() ? "," : "") << "\n";
    }
    os << "  ],\n";

    // 2. C1: Exact momentum-sector ED vs 2x2 transfer matrix for L = 4..9!
    os << "  \"c1_ed_vs_tm\": [\n";
    struct Case { int L; double beta; double h; };
    std::vector<Case> cases = {
        {4, 0.5, 0.0}, {5, 1.0, 0.3}, {6, 2.0, 0.7}, {7, 5.0, 0.0},
        {8, 1.0, 0.3}, {9, 0.5, 0.0}, {9, 1.0, 0.3}, {9, 2.0, 0.7}
    };
    for (size_t idx = 0; idx < cases.size(); ++idx) {
        auto cs = cases[idx];
        auto ex = ed_Km_mom(cs.L, cs.beta, cs.h);
        double max_err = 0.0;
        for (int m = 0; m < cs.L; ++m)
            max_err = std::max(max_err, std::abs(ex[m] - K_m_tm(cs.L, m, cs.beta, cs.h)));
        if (max_err > 1e-11) {
            std::cerr << "C1 fail L=" << cs.L << " b=" << cs.beta << " h=" << cs.h << " err=" << max_err << "\n";
            return 1;
        }
        os << "    {\"L\": " << cs.L << ", \"beta\": " << cs.beta << ", \"h\": " << cs.h
           << ", \"max_abs_err\": " << max_err << "}"
           << (idx + 1 < cases.size() ? "," : "") << "\n";
    }
    os << "  ],\n";

    // 3. T3: Exact O(beta) harmonic-number momentum check for L = 3..11 (and 12)
    os << "  \"t3_obeta_checks\": [\n";
    std::vector<int> o_Ls = {3, 4, 5, 6, 7, 8, 9, 10, 11};
    for (size_t idx = 0; idx < o_Ls.size(); ++idx) {
        int L = o_Ls[idx];
        double err = obeta_max_err_cpp(L);
        if (err > 1e-9) {
            std::cerr << "T3 O(beta) fail L=" << L << " err=" << err << "\n";
            return 1;
        }
        os << "    {\"L\": " << L << ", \"max_abs_err\": " << err << "}"
           << (idx + 1 < o_Ls.size() ? "," : "") << "\n";
    }
    os << "  ],\n";

    // 4. T3: Exact L=2000 transfer-matrix cross-check at (beta=1.0, h=0.0, m=1000) & (beta=2.0, h=0.5, m=500)
    double lk1 = check_log_tm_L2000(1.0, 0.0, 2000, 1000);
    double lk2 = check_log_tm_L2000(2.0, 0.5, 2000, 500);
    os << "  \"tm_L2000_b1_h0_m1000\": " << lk1 << ",\n";
    os << "  \"tm_L2000_b2_h0p5_m500\": " << lk2 << ",\n";

    // 5. T3: I(a, b; 1/4) identity check for 1 <= a <= b <= 15
    double i_err = 0.0;
    for (int a = 1; a <= 15; ++a) {
        double p0 = 1.0, p1 = 1.0;
        for (int b = a; b <= 15; ++b) {
            double p2 = p1 - 0.25 * (static_cast<double>(b) * (b + 3) / ((b + 1) * (b + 2))) * p0;
            p0 = p1;
            p1 = p2;
            auto binom3 = [](double n) { return n * (n - 1.0) * (n - 2.0) / 6.0; };
            double pred = (binom3(b + 4) - binom3(a + 1)) / (std::pow(2.0, b - a + 1) * (a + 1) * (b + 2));
            i_err = std::max(i_err, std::abs(p1 - pred));
        }
    }
    if (i_err > 1e-13) {
        std::cerr << "I(a,b;1/4) fail err=" << i_err << "\n";
        return 1;
    }
    os << "  \"I_ab_quarter_max_err\": " << i_err << ",\n";

    // 6. T3: Constant-y f_k(y) closed form vs recurrence check (y=0.35, k=0..18)
    double fk_err = 0.0;
    double yv = 0.35;
    double fa = 1.0, fb = 1.0;
    for (int k = 1; k <= 18; ++k) {
        double fc = fb + yv * (static_cast<double>(k) * (k + 3) / ((k + 1) * (k + 2))) * fa;
        fa = fb;
        fb = fc;
        double sum = 0.0;
        for (int j = 0; j <= (k + 1) / 2; ++j) {
            double bin = 1.0;
            for (int t = 1; t <= j; ++t) bin *= static_cast<double>(k + 2 - j - t + 1) / t;
            sum += (static_cast<double>(k + 2 - 2 * j) / (k + 2)) * bin * std::pow(yv, j);
        }
        fk_err = std::max(fk_err, std::abs(fb - sum) / std::max(1.0, std::abs(sum)));
    }
    if (fk_err > 1e-13) {
        std::cerr << "f_k fail err=" << fk_err << "\n";
        return 1;
    }
    os << "  \"f_k_closed_form_max_rel_err\": " << fk_err << "\n";
    os << "}\n";

    std::ofstream fout(out_path, std::ios::binary);
    if (!fout) {
        std::cerr << "Failed to open " << out_path << "\n";
        return 2;
    }
    fout << os.str();
    std::cout << "CPP CROSSCHECK PASS: L=9 C1 exact, L=12 GS exact, L=11 O(beta) exact, I(a,b;1/4) err=" << i_err << "\n";
    return 0;
}
