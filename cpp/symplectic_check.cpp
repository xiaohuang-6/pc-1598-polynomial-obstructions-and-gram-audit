// Independent zero-dependency ISO C++17 symplectic integrator, variational
// tangent-map solver, Jacobi conjugate-point finder, and Gram cross-check
// for PC-1598. Reads exact coefficients exported by prove_theorem_2.py.
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror -ffp-contract=off

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.141592653589793238462643383279502884;
constexpr double kTwoPi = 2.0 * kPi;

struct VTerm {
    int order;
    int k;
    int l;
    double vhat;  // cosine amplitude is 2 * vhat
};

struct PolyTerm {
    int deg;
    double coeff;
};

struct LinFac {
    int a;
    int b;
    int m;
};

struct RatFunc {
    std::vector<PolyTerm> num;
    std::vector<LinFac> den;

    void eval_jet2(double r, double& f0, double& f1, double& f2) const {
        double n0 = 0.0, n1 = 0.0, n2 = 0.0;
        for (const auto& pt : num) {
            double p0 = std::pow(r, pt.deg);
            n0 += pt.coeff * p0;
            if (pt.deg >= 1) n1 += pt.coeff * pt.deg * std::pow(r, pt.deg - 1);
            if (pt.deg >= 2) n2 += pt.coeff * pt.deg * (pt.deg - 1) * std::pow(r, pt.deg - 2);
        }
        double dinv = 1.0;
        double ld1 = 0.0;
        double ld2 = 0.0;
        for (const auto& lf : den) {
            double lin = static_cast<double>(lf.a) + static_cast<double>(lf.b) * r;
            dinv /= std::pow(lin, lf.m);
            double ratio = static_cast<double>(lf.b) / lin;
            ld1 += lf.m * ratio;
            ld2 -= lf.m * ratio * ratio;
        }
        f0 = dinv * n0;
        f1 = dinv * (n1 - n0 * ld1);
        f2 = dinv * (n2 - 2.0 * n1 * ld1 + n0 * (ld1 * ld1 - ld2));
    }
};

struct LTerm {
    int order;
    RatFunc rf;
};

struct STerm {
    int order;
    int k;
    int l;
    RatFunc rf;
};

struct GramRef {
    int nu_k, nu_l, mu_k, mu_l;
    double re, im;
};

struct Model {
    std::vector<VTerm> v_terms;
    std::vector<LTerm> l_terms;
    std::vector<STerm> s_terms;
    std::vector<GramRef> gram_refs;

    void pot_eval(double x, double t, double eps, int max_ord,
                  double& V, double& Vx, double& Vxx) const {
        V = 0.0;
        Vx = 0.0;
        Vxx = 0.0;
        double epow[16];
        epow[0] = 1.0;
        for (int i = 1; i <= max_ord && i < 16; ++i) epow[i] = epow[i - 1] * eps;
        for (const auto& vt : v_terms) {
            if (vt.order > max_ord) continue;
            double amp = 2.0 * vt.vhat * epow[vt.order];
            double ph = kTwoPi * (vt.k * x + vt.l * t);
            double c = std::cos(ph);
            double s = std::sin(ph);
            double wk = kTwoPi * vt.k;
            V += amp * c;
            Vx -= amp * wk * s;
            Vxx -= amp * wk * wk * c;
        }
    }

    double graph_p(double x, double t, double r, double eps, int max_ord) const {
        double p = 1.0 / r;
        double epow[16];
        epow[0] = 1.0;
        for (int i = 1; i <= max_ord && i < 16; ++i) epow[i] = epow[i - 1] * eps;
        for (const auto& lt : l_terms) {
            if (lt.order > max_ord) continue;
            double f0, f1, f2;
            lt.rf.eval_jet2(r, f0, f1, f2);
            p += epow[lt.order] * (r * r * f1);
        }
        for (const auto& st : s_terms) {
            if (st.order > max_ord || st.k == 0) continue;
            double f0, f1, f2;
            st.rf.eval_jet2(r, f0, f1, f2);
            double ph = kTwoPi * (st.k * x + st.l * t);
            p += epow[st.order] * (r * 2.0 * st.k * f0 * std::cos(ph));
        }
        return p;
    }

    void beta_grid(double r, double eps, int max_ord, int Qgrid,
                   std::vector<double>& beta, std::vector<double>& bx) const {
        double epow[16];
        epow[0] = 1.0;
        for (int i = 1; i <= max_ord && i < 16; ++i) epow[i] = epow[i - 1] * eps;
        double Lr = 0.0, Lrr = 0.0;
        for (const auto& lt : l_terms) {
            if (lt.order > max_ord) continue;
            double f0, f1, f2;
            lt.rf.eval_jet2(r, f0, f1, f2);
            Lr += epow[lt.order] * f1;
            Lrr += epow[lt.order] * f2;
        }
        double b = 1.0 - 2.0 * r * r * r * Lr - r * r * r * r * Lrr;
        double pref = -(r * r) / b;
        beta.assign(Qgrid * Qgrid, 0.0);
        bx.assign(Qgrid * Qgrid, 0.0);
        struct PreS { int k, l; double comb; };
        std::vector<PreS> ps;
        ps.reserve(s_terms.size());
        for (const auto& st : s_terms) {
            if (st.order > max_ord) continue;
            double f0, f1, f2;
            st.rf.eval_jet2(r, f0, f1, f2);
            ps.push_back({st.k, st.l, epow[st.order] * (f0 + r * f1)});
        }
        for (int i = 0; i < Qgrid; ++i) {
            double x = static_cast<double>(i) / Qgrid;
            for (int j = 0; j < Qgrid; ++j) {
                double t = static_cast<double>(j) / Qgrid;
                double s1 = 0.0, s2 = 0.0;
                for (const auto& e : ps) {
                    double ph = kTwoPi * (e.k * x + e.l * t);
                    s1 += (e.comb / kPi) * std::sin(ph);
                    s2 += (2.0 * e.k * e.comb) * std::cos(ph);
                }
                beta[i * Qgrid + j] = pref * s1;
                bx[i * Qgrid + j] = pref * s2;
            }
        }
    }
};

Model load_model(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    Model m;
    std::string tag;
    while (in >> tag) {
        if (tag == "V") {
            VTerm vt{};
            in >> vt.order >> vt.k >> vt.l >> vt.vhat;
            m.v_terms.push_back(vt);
        } else if (tag == "L" || tag == "S") {
            int ord = 0, k = 0, l = 0, nnum = 0, nden = 0;
            if (tag == "L") in >> ord >> nnum >> nden;
            else in >> ord >> k >> l >> nnum >> nden;
            RatFunc rf;
            rf.num.resize(nnum);
            for (int i = 0; i < nnum; ++i) in >> rf.num[i].deg >> rf.num[i].coeff;
            rf.den.resize(nden);
            for (int i = 0; i < nden; ++i) in >> rf.den[i].a >> rf.den[i].b >> rf.den[i].m;
            if (tag == "L") m.l_terms.push_back({ord, std::move(rf)});
            else m.s_terms.push_back({ord, k, l, std::move(rf)});
        } else if (tag == "G") {
            GramRef g{};
            in >> g.nu_k >> g.nu_l >> g.mu_k >> g.mu_l >> g.re >> g.im;
            m.gram_refs.push_back(g);
        } else {
            throw std::runtime_error("unknown tag: " + tag);
        }
    }
    return m;
}

struct State {
    double x, p;
    double j11, j12, j21, j22;  // variational Jacobian d(x,p)/d(x0,p0)
    double action;
};

// 6th-order Yoshida symplectic step (Solution A, 7 stages)
State yoshida6_step(const Model& mod, State s, double t, double dt, double eps, int max_ord) {
    static const double w1 = -1.17767998417887;
    static const double w2 = 0.235573213359357;
    static const double w3 = 0.784513610477560;
    static const double w0 = 1.0 - 2.0 * (w1 + w2 + w3);
    static const std::array<double, 7> d = {w3, w2, w1, w0, w1, w2, w3};
    static const std::array<double, 8> c = {
        0.5 * w3, 0.5 * (w3 + w2), 0.5 * (w2 + w1), 0.5 * (w1 + w0),
        0.5 * (w0 + w1), 0.5 * (w1 + w2), 0.5 * (w2 + w3), 0.5 * w3
    };
    double tc = t;
    for (int i = 0; i < 7; ++i) {
        double dtc = c[i] * dt;
        s.x += dtc * s.p;
        s.j11 += dtc * s.j21;
        s.j12 += dtc * s.j22;
        s.action += 0.5 * dtc * s.p * s.p;
        tc += dtc;

        double V, Vx, Vxx;
        mod.pot_eval(s.x, tc, eps, max_ord, V, Vx, Vxx);
        double dtd = d[i] * dt;
        s.p -= dtd * Vx;
        s.j21 -= dtd * Vxx * s.j11;
        s.j22 -= dtd * Vxx * s.j12;
        s.action -= dtd * V;
    }
    double dtc = c[7] * dt;
    s.x += dtc * s.p;
    s.j11 += dtc * s.j21;
    s.j12 += dtc * s.j22;
    s.action += 0.5 * dtc * s.p * s.p;
    return s;
}

State flow_time1(const Model& mod, double x0, double p0, double eps, int max_ord,
                 int nsteps, double t0 = 0.0) {
    State s{x0, p0, 1.0, 0.0, 0.0, 1.0, 0.0};
    double dt = 1.0 / static_cast<double>(nsteps);
    for (int i = 0; i < nsteps; ++i) {
        s = yoshida6_step(mod, s, t0 + i * dt, dt, eps, max_ord);
    }
    return s;
}

// Independent 4th-order implicit 2-stage Gauss-Legendre symplectic RK step
State gl4_step(const Model& mod, State s, double t, double dt, double eps, int max_ord) {
    const double sq3 = std::sqrt(3.0);
    const double c1 = 0.5 - sq3 / 6.0;
    const double c2 = 0.5 + sq3 / 6.0;
    const double a11 = 0.25;
    const double a12 = 0.25 - sq3 / 6.0;
    const double a21 = 0.25 + sq3 / 6.0;
    const double a22 = 0.25;
    double t1 = t + c1 * dt, t2 = t + c2 * dt;
    double kx1 = s.p, kx2 = s.p, kp1 = 0.0, kp2 = 0.0;
    for (int it = 0; it < 20; ++it) {
        double x1 = s.x + dt * (a11 * kx1 + a12 * kx2);
        double x2 = s.x + dt * (a21 * kx1 + a22 * kx2);
        double p1 = s.p + dt * (a11 * kp1 + a12 * kp2);
        double p2 = s.p + dt * (a21 * kp1 + a22 * kp2);
        double V1, Vx1, Vxx1, V2, Vx2, Vxx2;
        mod.pot_eval(x1, t1, eps, max_ord, V1, Vx1, Vxx1);
        mod.pot_eval(x2, t2, eps, max_ord, V2, Vx2, Vxx2);
        double nkx1 = p1, nkx2 = p2, nkp1 = -Vx1, nkp2 = -Vx2;
        double diff = std::max({std::abs(nkx1 - kx1), std::abs(nkx2 - kx2),
                                std::abs(nkp1 - kp1), std::abs(nkp2 - kp2)});
        kx1 = nkx1; kx2 = nkx2; kp1 = nkp1; kp2 = nkp2;
        if (diff < 1e-15) break;
    }
    double x1 = s.x + dt * (a11 * kx1 + a12 * kx2);
    double x2 = s.x + dt * (a21 * kx1 + a22 * kx2);
    double p1 = s.p + dt * (a11 * kp1 + a12 * kp2);
    double p2 = s.p + dt * (a21 * kp1 + a22 * kp2);
    double V1, Vx1, Vxx1, V2, Vx2, Vxx2;
    mod.pot_eval(x1, t1, eps, max_ord, V1, Vx1, Vxx1);
    mod.pot_eval(x2, t2, eps, max_ord, V2, Vx2, Vxx2);
    s.x += 0.5 * dt * (kx1 + kx2);
    s.p += 0.5 * dt * (kp1 + kp2);
    s.action += 0.5 * dt * ((0.5 * p1 * p1 - V1) + (0.5 * p2 * p2 - V2));
    return s;
}

// Find fixed point (x0, p0) of time-1 map with x(1) = x0 + target_dx, p(1) = p0
// using symmetry line x0 fixed for even potentials (x0 = 0 or x0 = 0.5)!
// Actually use 1D shooting in p0 with fixed x0 (guaranteed for reversible V(-x,-t)=V(x,t)!).
struct PeriodicOrbit {
    double x0, p0;
    double err;
    double residue;  // Greene's residue (2 - Tr(Dphi)) / 4
    double action;
    double det_err;
};

PeriodicOrbit shoot_reversible_orbit(const Model& mod, double x0, int dx_int,
                                     double eps, int max_ord, int nsteps) {
    double p = static_cast<double>(dx_int);
    double err = 1e9;
    State fin{};
    for (int it = 0; it < 25; ++it) {
        fin = flow_time1(mod, x0, p, eps, max_ord, nsteps);
        double f = fin.x - (x0 + static_cast<double>(dx_int));
        err = std::max(std::abs(f), std::abs(fin.p - p));
        if (std::abs(f) < 1e-14) break;
        p -= f / fin.j12;
    }
    double tr = fin.j11 + fin.j22;
    double res = (2.0 - tr) / 4.0;
    double det_err = std::abs(fin.j11 * fin.j22 - fin.j12 * fin.j21 - 1.0);
    return {x0, p, err, res, fin.action, det_err};
}

// Find first positive conjugate time T_* where J(T_*) = 0 with J(0)=0, J'(0)=1
double find_conjugate_time(const Model& mod, double x0, double p0,
                           double eps, int max_ord, int nsteps_per_unit,
                           double t_max) {
    State s{x0, p0, 1.0, 0.0, 0.0, 1.0, 0.0};
    double dt = 1.0 / static_cast<double>(nsteps_per_unit);
    int total = static_cast<int>(t_max * nsteps_per_unit);
    double prev_j = 0.0;
    for (int i = 0; i < total; ++i) {
        double t = i * dt;
        State ns = yoshida6_step(mod, s, t, dt, eps, max_ord);
        if (i >= 1 && prev_j > 0.0 && ns.j12 <= 0.0) {
            // Refine zero with bisection inside [t, t+dt]
            double a = 0.0, b = dt;
            for (int bi = 0; bi < 45; ++bi) {
                double m = 0.5 * (a + b);
                State ms = yoshida6_step(mod, s, t, m, eps, max_ord);
                if (ms.j12 > 0.0) a = m;
                else b = m;
            }
            return t + 0.5 * (a + b);
        }
        prev_j = ns.j12;
        s = ns;
    }
    return -1.0;  // no conjugate point found in (0, t_max]
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: symplectic_check <coeffs.txt>\n";
        return 1;
    }
    Model mod = load_model(argv[1]);
    std::cout << std::setprecision(15) << std::scientific;
    std::cout << "{\n";

    // 1. Integrator cross-check: Yoshida-6 vs Gauss-Legendre-4 and dt convergence
    double eps_cc = 0.10;
    State sy6_128 = flow_time1(mod, 0.17, -2.13, eps_cc, 7, 128);
    State sy6_256 = flow_time1(mod, 0.17, -2.13, eps_cc, 7, 256);
    State sgl4_512{0.17, -2.13, 1.0, 0.0, 0.0, 1.0, 0.0};
    for (int i = 0; i < 512; ++i) {
        sgl4_512 = gl4_step(mod, sgl4_512, i / 512.0, 1.0 / 512.0, eps_cc, 7);
    }
    double y6_vs_gl4 = std::max(std::abs(sy6_256.x - sgl4_512.x),
                                std::abs(sy6_256.p - sgl4_512.p));
    double y6_dt_err = std::max(std::abs(sy6_256.x - sy6_128.x),
                                std::abs(sy6_256.p - sy6_128.p));
    double det_err = std::abs(sy6_256.j11 * sy6_256.j22 - sy6_256.j12 * sy6_256.j21 - 1.0);
    std::cout << "  \"integrator_crosscheck\": {\n"
              << "    \"yoshida6_vs_gl4_pos_mom_err\": " << y6_vs_gl4 << ",\n"
              << "    \"yoshida6_dt128_vs_256_err\": " << y6_dt_err << ",\n"
              << "    \"symplectic_det_err\": " << det_err << "\n"
              << "  },\n";

    // 2. Invariant-graph residuals for M = 1, 3, 5, 7 at resonant and non-resonant r
    const std::vector<double> r_list = {-0.5, -1.0 / 3.0, 0.5, -0.4};
    const std::vector<double> eps_res = {0.02, 0.04, 0.06, 0.08, 0.10, 0.15};
    const std::vector<int> M_list = {1, 3, 5, 7};
    std::cout << "  \"graph_residuals\": [\n";
    bool first = true;
    for (double r : r_list) {
        for (int M : M_list) {
            for (double eps : eps_res) {
                double max_err = 0.0;
                int nx = 40;
                for (int i = 0; i < nx; ++i) {
                    double x0 = static_cast<double>(i) / nx;
                    double p0 = mod.graph_p(x0, 0.0, r, eps, M);
                    State sf = flow_time1(mod, x0, p0, eps, M, 128);
                    double p_graph = mod.graph_p(sf.x, 1.0, r, eps, M);
                    max_err = std::max(max_err, std::abs(sf.p - p_graph));
                }
                if (!first) std::cout << ",\n";
                first = false;
                std::cout << "    {\"r\": " << r << ", \"M\": " << M
                          << ", \"eps\": " << eps << ", \"max_residual\": " << max_err << "}";
            }
        }
    }
    std::cout << "\n  ],\n";

    // 3. Greene's residue & action splitting at p = -2 (dx = -2) and p = -3 (dx = -3)
    const std::vector<double> eps_isl = {0.04, 0.06, 0.08, 0.10, 0.14, 0.18};
    std::cout << "  \"island_p_minus_2\": [\n";
    first = true;
    for (int M : M_list) {
        for (double eps : eps_isl) {
            PeriodicOrbit o0 = shoot_reversible_orbit(mod, 0.0, -2, eps, M, 128);
            PeriodicOrbit o1 = shoot_reversible_orbit(mod, 0.5, -2, eps, M, 128);
            double dS = o1.action - o0.action;
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "    {\"M\": " << M << ", \"eps\": " << eps
                      << ", \"R_x0\": " << o0.residue << ", \"R_x0p5\": " << o1.residue
                      << ", \"dS\": " << dS
                      << ", \"shoot_err\": " << std::max(o0.err, o1.err)
                      << ", \"det_err\": " << std::max(o0.det_err, o1.det_err) << "}";
        }
    }
    std::cout << "\n  ],\n";

    std::cout << "  \"island_p_minus_3\": [\n";
    first = true;
    for (int M : M_list) {
        for (double eps : {0.08, 0.12, 0.16, 0.20}) {
            PeriodicOrbit o0 = shoot_reversible_orbit(mod, 0.0, -3, eps, M, 128);
            PeriodicOrbit o1 = shoot_reversible_orbit(mod, 0.5, -3, eps, M, 128);
            double dS = o1.action - o0.action;
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "    {\"M\": " << M << ", \"eps\": " << eps
                      << ", \"R_x0\": " << o0.residue << ", \"R_x0p5\": " << o1.residue
                      << ", \"dS\": " << dS
                      << ", \"shoot_err\": " << std::max(o0.err, o1.err) << "}";
        }
    }
    std::cout << "\n  ],\n";

    // 4. Jacobi conjugate time T_* along elliptic orbit at p = -2
    std::cout << "  \"jacobi_conjugate_p_minus_2\": [\n";
    first = true;
    for (double eps : {0.10, 0.14, 0.18, 0.22}) {
        // Test bare (M=1) and compensated (M=3, 5, 7) on both reversible orbits (pick elliptic one)
        for (int M : {1, 3, 5, 7}) {
            PeriodicOrbit o0 = shoot_reversible_orbit(mod, 0.0, -2, eps, M, 128);
            PeriodicOrbit o1 = shoot_reversible_orbit(mod, 0.5, -2, eps, M, 128);
            PeriodicOrbit ell = (o0.residue > o1.residue) ? o0 : o1;
            double tmax = (M == 1) ? 120.0 : 120.0;
            double tstar = find_conjugate_time(mod, ell.x0, ell.p0, eps, M, 64, tmax);
            if (!first) std::cout << ",\n";
            first = false;
            std::cout << "    {\"M\": " << M << ", \"eps\": " << eps
                      << ", \"ell_x0\": " << ell.x0 << ", \"ell_residue\": " << ell.residue
                      << ", \"T_star\": " << tstar << ", \"t_max\": " << tmax << "}";
        }
    }
    std::cout << "\n  ],\n";

    // 5. Independent C++17 Gram-matrix cross-check on J_6 at eps = 0.05
    int Qg = 32;
    double eps_g = 0.05;
    std::vector<double> beta_0, bx_0;
    auto is_res = [](int k, int l) { return k != 0 && std::abs(l) >= 2 * std::abs(k); };
    double max_gram_diff = 0.0;
    std::cout << "  \"gram_crosscheck\": [\n";
    first = true;
    for (const auto& gr : mod.gram_refs) {
        std::vector<double> b1, bx1, b2, bx2;
        bool r1 = is_res(gr.nu_k, gr.nu_l);
        bool r2 = is_res(gr.mu_k, gr.mu_l);
        if (r1) mod.beta_grid(-static_cast<double>(gr.nu_k) / gr.nu_l, eps_g, 7, Qg, b1, bx1);
        if (r2) mod.beta_grid(-static_cast<double>(gr.mu_k) / gr.mu_l, eps_g, 7, Qg, b2, bx2);
        std::complex<double> acc(0.0, 0.0);
        for (int i = 0; i < Qg; ++i) {
            double x = static_cast<double>(i) / Qg;
            for (int j = 0; j < Qg; ++j) {
                double t = static_cast<double>(j) / Qg;
                int idx = i * Qg + j;
                double ph1 = kTwoPi * (gr.nu_k * x + gr.nu_l * t + (r1 ? gr.nu_k * b1[idx] : 0.0));
                double a1 = r1 ? (1.0 + bx1[idx]) : 1.0;
                double ph2 = kTwoPi * (gr.mu_k * x + gr.mu_l * t + (r2 ? gr.mu_k * b2[idx] : 0.0));
                double a2 = r2 ? (1.0 + bx2[idx]) : 1.0;
                acc += std::polar(a1 * a2, ph2 - ph1);
            }
        }
        acc /= static_cast<double>(Qg * Qg);
        double diff = std::abs(acc - std::complex<double>(gr.re, gr.im));
        max_gram_diff = std::max(max_gram_diff, diff);
        if (!first) std::cout << ",\n";
        first = false;
        std::cout << "    {\"nu\": [" << gr.nu_k << ", " << gr.nu_l
                  << "], \"mu\": [" << gr.mu_k << ", " << gr.mu_l
                  << "], \"diff\": " << diff << "}";
    }
    std::cout << "\n  ],\n";
    std::cout << "  \"max_gram_crosscheck_diff\": " << max_gram_diff << "\n";
    std::cout << "}\n";
    return 0;
}
