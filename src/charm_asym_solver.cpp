#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double HBARC_GEV_FM = 0.1973269804;
constexpr double DABC_OVER_NC = 40.0 / 9.0;  // Tr(T^a T^b) = 1/2 delta^{ab}, d^{abc}=2 Tr({T^a,T^b}T^c)
constexpr double M_JPSI_GEV = 3.097;
constexpr double M_PROTON_GEV = 0.93827208816;
constexpr double SIN2_THETA_W = 0.23122;

// Fixed deterministic 64-point Gauss-Legendre rule on [-1, 1] generated via Newton's method.
struct GLRule {
    std::vector<double> x;
    std::vector<double> w;
};

GLRule make_gl(int n) {
    GLRule r;
    r.x.resize(n);
    r.w.resize(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        double z = std::cos(PI * (i + 0.75) / (n + 0.5));
        double pp = 0.0;
        for (int iter = 0; iter < 100; ++iter) {
            double p1 = 1.0, p2 = 0.0;
            for (int j = 1; j <= n; ++j) {
                double p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j - 1.0) * z * p2 - (j - 1.0) * p3) / j;
            }
            pp = n * (z * p1 - p2) / (z * z - 1.0);
            double z1 = z;
            z = z1 - p1 / pp;
            if (std::abs(z - z1) < 1e-15) break;
        }
        r.x[i] = -z;
        r.x[n - 1 - i] = z;
        double wt = 2.0 / ((1.0 - z * z) * pp * pp);
        r.w[i] = wt;
        r.w[n - 1 - i] = wt;
    }
    return r;
}

template <typename F>
double gl_integrate(const GLRule& gl, double a, double b, F&& f) {
    double c = 0.5 * (b + a);
    double h = 0.5 * (b - a);
    double s = 0.0;
    for (size_t i = 0; i < gl.x.size(); ++i) {
        s += gl.w[i] * f(c + h * gl.x[i]);
    }
    return h * s;
}

double beta_fn(double a, double b) {
    return std::exp(std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b));
}

// 1-loop beta0(nf) = 11 - 2/3 nf; d(alpha_s)/d(ln Q^2) = -beta0/(4 pi) alpha_s^2
double beta0_nf(int nf) {
    return 11.0 - (2.0 / 3.0) * static_cast<double>(nf);
}

// 1-loop running alpha_s with continuous threshold matching at mc and mb
double run_alphas_1loop_down_up(double Q, double mz, double alphas_mz, double mc, double mb) {
    auto step = [](double as0, double Q0, double Q1, int nf) {
        double b0 = beta0_nf(nf) / (4.0 * PI);
        return as0 / (1.0 + b0 * as0 * std::log((Q1 * Q1) / (Q0 * Q0)));
    };
    double as_mb = step(alphas_mz, mz, mb, 5);
    if (Q >= mb) return step(as_mb, mb, Q, 5);
    double as_mc = step(as_mb, mb, mc, 4);
    if (Q >= mc) return step(as_mc, mc, Q, 4);
    return step(as_mc, mc, Q, 3);
}

// MVV 2004 Eq. (4.24) / Catani-de Florian-Rodrigo-Vogelsang 2004 Eq. (18), divided by nf
double Pns2S_tilde(double x) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    double L0 = std::log(x);
    double L1 = std::log1p(-x);
    // Avoid cancellation in L1/x as x -> 0
    double L1_over_x = (x < 1e-6) ? (-1.0 - x * (0.5 + x * (1.0 / 3.0 + x * 0.25))) : (L1 / x);
    double term1 = (-163.9 * L1_over_x - 7.208 * x * L1
                    + 151.49 + 44.51 * x - 43.12 * x * x + 4.82 * x * x * x) * (1.0 - x);
    double term2 = L0 * L1 * (-173.1 + 46.18 * L0);
    double L02 = L0 * L0;
    double L03 = L02 * L0;
    double L04 = L03 * L0;
    double term3 = 178.04 * L0 + 6.892 * L02 + (40.0 / 27.0) * (L04 - 2.0 * L03);
    return term1 + term2 + term3;
}

// Mellin moment int_0^1 x^(N-1) Pns2S_tilde(x) dx using composite GL in u = x^(1/4) and 1-x
double mellin_Pns2S_tilde(int N, const GLRule& gl) {
    // Split at x=0.5: [0,0.5] via x=u^4, [0.5,1] via 1-x=v^4
    double u_max = std::pow(0.5, 0.25);
    double v_max = std::pow(0.5, 0.25);
    double s1 = 0.0, s2 = 0.0;
    const int nsub = 16;
    for (int k = 0; k < nsub; ++k) {
        double a = u_max * k / nsub;
        double b = u_max * (k + 1) / nsub;
        s1 += gl_integrate(gl, a, b, [&](double u) {
            double x = u * u * u * u;
            return 4.0 * u * u * u * std::pow(x, N - 1) * Pns2S_tilde(x);
        });
        double va = v_max * k / nsub;
        double vb = v_max * (k + 1) / nsub;
        s2 += gl_integrate(gl, va, vb, [&](double v) {
            double omx = v * v * v * v;
            double x = 1.0 - omx;
            return 4.0 * v * v * v * std::pow(x, N - 1) * Pns2S_tilde(x);
        });
    }
    return s1 + s2;
}

// Analytic valence PDF parameterization u_v + d_v (normalized to exactly 3.0)
// Two complementary benchmarks:
//   "GRV98_proxy": x*(u_v+d_v) = A * x^0.5 * (1-x)^3.5 * (1 + 2.5*sqrt(x))  (at Q ~ 1.5-4.5 GeV)
//   "CT18_proxy":  x*(u_v+d_v) = A * x^0.65 * (1-x)^3.3 * (1 + 1.8*x)
struct ValenceModel {
    std::string name;
    double a, b, c_sqrt, c_lin;
    double norm;
    ValenceModel(std::string nm, double aa, double bb, double cs, double cl)
        : name(std::move(nm)), a(aa), b(bb), c_sqrt(cs), c_lin(cl), norm(1.0) {
        double i0 = beta_fn(a, b + 1.0) + c_sqrt * beta_fn(a + 0.5, b + 1.0) + c_lin * beta_fn(a + 1.0, b + 1.0);
        norm = 3.0 / i0;
    }
    double val(double x) const {
        if (x <= 0.0 || x >= 1.0) return 0.0;
        return norm * std::pow(x, a - 1.0) * std::pow(1.0 - x, b) * (1.0 + c_sqrt * std::sqrt(x) + c_lin * x);
    }
    double mellin(int N) const {
        double idx = a + static_cast<double>(N - 1);
        return norm * (beta_fn(idx, b + 1.0) + c_sqrt * beta_fn(idx + 0.5, b + 1.0) + c_lin * beta_fn(idx + 1.0, b + 1.0));
    }
};

// Convolution (Pns2S_tilde otimes f)(x) = int_x^1 (dz/z) Pns2S_tilde(x/z) f(z)
template <typename F>
double conv_Pns2S_tilde(double x, F&& f, const GLRule& gl) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    // Substitute z = x + (1-x)*t with splitting near t=0 and t=1 via u^4
    double s = 0.0;
    const int nsub = 12;
    double u_mid = std::pow(0.5, 0.25);
    for (int k = 0; k < nsub; ++k) {
        double a = u_mid * k / nsub;
        double b = u_mid * (k + 1) / nsub;
        s += gl_integrate(gl, a, b, [&](double u) {
            double t = u * u * u * u;
            double z = x + (1.0 - x) * t;
            return 4.0 * u * u * u * (1.0 - x) / z * Pns2S_tilde(x / z) * f(z);
        });
        s += gl_integrate(gl, a, b, [&](double v) {
            double t = 1.0 - v * v * v * v;
            double z = x + (1.0 - x) * t;
            return 4.0 * v * v * v * (1.0 - x) / z * Pns2S_tilde(x / z) * f(z);
        });
    }
    return s;
}

// Compute K(Q, Q0; mc, mb) = int_{Q0^2}^{Q^2} (dq^2/q^2) (alpha_s/(4pi))^3
// (multiplied downstream by Pns2S_tilde = P_ns^(2)S / nf, where 1/nf comes from hep-ph/0404240 Eq. (15))
// using exact 1-loop running in each nf regime (3, 4, 5)
double evolution_kernel_K(double Q0, double Q, double mz, double alphas_mz, double mc, double mb) {
    if (Q <= Q0) return 0.0;
    auto seg = [&](double qlo, double qhi, int nf) {
        if (qhi <= qlo) return 0.0;
        double a_lo = run_alphas_1loop_down_up(qlo, mz, alphas_mz, mc, mb) / (4.0 * PI);
        double a_hi = run_alphas_1loop_down_up(qhi, mz, alphas_mz, mc, mb) / (4.0 * PI);
        return (a_lo * a_lo - a_hi * a_hi) / (2.0 * beta0_nf(nf));
    };
    double K = 0.0;
    double q1 = std::min(Q, mc);
    if (Q0 < mc) K += seg(Q0, q1, 3);
    double q2lo = std::max(Q0, mc);
    double q2hi = std::min(Q, mb);
    if (q2hi > q2lo) K += seg(q2lo, q2hi, 4);
    double q3lo = std::max(Q0, mb);
    if (Q > q3lo) K += seg(q3lo, Q, 5);
    return K;
}

// BHPS 1980 symmetric intrinsic charm normalized to 1
double bhps_pdf(double x) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    return 600.0 * x * x * ((1.0 - x) * (x * x + 10.0 * x + 1.0) + 6.0 * x * (x + 1.0) * std::log(x));
}

// LFHQCD Sufian et al. (2020) arXiv:2003.01078 Eqs. (11)-(14)
double lfhqcd_w(double x, double a_param) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    double omx = 1.0 - x;
    return std::exp(omx * std::log(x) - a_param * omx * omx);
}

double lfhqcd_wp(double x, double a_param) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    double omx = 1.0 - x;
    double wx = lfhqcd_w(x, a_param);
    double dlogw = omx / x - std::log(x) + 2.0 * a_param * omx;
    return wx * dlogw;
}

double lfhqcd_q_tau(double x, int tau, double alpha0, double a_param) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    double wx = lfhqcd_w(x, a_param);
    double wp = lfhqcd_wp(x, a_param);
    double Ntau = beta_fn(static_cast<double>(tau - 1), 1.0 - alpha0);
    return std::pow(wx, -alpha0) * std::pow(1.0 - wx, static_cast<double>(tau - 2)) * wp / Ntau;
}

double lfhqcd_F_tau(double Q2, int tau, double alpha0, double kc) {
    double at = -Q2 / (4.0 * kc * kc) + alpha0;
    return beta_fn(static_cast<double>(tau - 1), 1.0 - at) / beta_fn(static_cast<double>(tau - 1), 1.0 - alpha0);
}

template <typename F>
double bisect_root(F&& f, double lo, double hi) {
    double fl = f(lo);
    double fh = f(hi);
    if (fl == 0.0) return lo;
    if (fh == 0.0) return hi;
    if (fl * fh > 0.0) throw std::runtime_error("bisect_root: no sign change");
    for (int i = 0; i < 120; ++i) {
        double mid = 0.5 * (lo + hi);
        double fm = f(mid);
        if (fm == 0.0 || std::abs(hi - lo) < 1e-15) return mid;
        if (fl * fm < 0.0) {
            hi = mid;
            fh = fm;
        } else {
            lo = mid;
            fl = fm;
        }
    }
    return 0.5 * (lo + hi);
}

std::string fmt(double v, int prec = 12) {
    if (!std::isfinite(v)) return "null";
    if (std::abs(v) == 0.0) v = 0.0;  // avoid -0.0
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(prec) << v;
    return oss.str();
}

}  // namespace

int main(int argc, char** argv) {
    std::string out_path = (argc > 1) ? argv[1] : "data/charm_model_results.json";
    GLRule gl32 = make_gl(32);
    GLRule gl64 = make_gl(64);

    // 1. Verify 3-loop Pns2S_tilde Mellin moments & GL convergence
    double pns_n1_32 = mellin_Pns2S_tilde(1, gl32);
    double pns_n1_64 = mellin_Pns2S_tilde(1, gl64);
    double pns_n2 = mellin_Pns2S_tilde(2, gl64);
    double pns_n3 = mellin_Pns2S_tilde(3, gl64);
    double pns_n4 = mellin_Pns2S_tilde(4, gl64);
    double pns_n5 = mellin_Pns2S_tilde(5, gl64);

    // 2. Strange-quark benchmark (Catani et al. 2004 Eq. 24: Q0=0.51 -> Q^2=20 GeV^2)
    const double mz = 91.187;
    const double as_mz = 0.118;
    ValenceModel val_grv("GRV98_proxy", 0.5, 3.5, 2.5, 0.0);
    ValenceModel val_ct("CT18_proxy", 0.65, 3.3, 0.0, 1.8);
    double K_strange_20 = evolution_kernel_K(0.51, std::sqrt(20.0), mz, as_mz, 1.4, 4.5);
    double s_m1_20 = K_strange_20 * pns_n2 * val_grv.mellin(2);
    double s_m2_20 = K_strange_20 * pns_n3 * val_grv.mellin(3);

    // 3. Perturbative charm asymmetry baseline across scales (Q0=mc=1.27, 1.51, 1.65 GeV)
    std::vector<double> Q_list = {1.51, 1.65, 2.0, std::sqrt(20.0), 10.0, 91.187, 100.0};
    std::vector<double> x_grid = {0.001, 0.005, 0.01, 0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.25,
                                  0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80};

    // LO-evolved valence moments (from Q=1.51) for GRV98_proxy and CT18_proxy
    auto pert_x0 = [&](const ValenceModel& vm) {
        return bisect_root([&](double x) { return conv_Pns2S_tilde(x, [&](double z) { return vm.val(z); }, gl32); },
                           1e-3, 0.5);
    };
    double x0_pert_grv = pert_x0(val_grv);
    double x0_pert_ct = pert_x0(val_ct);

    // 4. BHPS (1980) symmetric IC exact moments
    auto bhps_mom = [&](int n) {
        double s = 0.0;
        const int nsub = 16;
        for (int k = 0; k < nsub; ++k) {
            double a = static_cast<double>(k) / nsub;
            double b = static_cast<double>(k + 1) / nsub;
            s += gl_integrate(gl64, a, b, [&](double x) { return std::pow(x, n) * bhps_pdf(x); });
        }
        return s;
    };
    double bhps_m0 = bhps_mom(0);
    double bhps_m1 = bhps_mom(1);
    double bhps_m2 = bhps_mom(2);
    double bhps_xpeak = bisect_root([&](double x) {
        double h = 1e-6;
        return (x + h) * bhps_pdf(x + h) - (x - h) * bhps_pdf(x - h);
    }, 0.05, 0.5);

    // 5. HLM (2014) arXiv:1311.1578 Table 3 models (exact A = 1/B(a+1,b+1)!)
    struct HLMModel {
        std::string name;
        double a, b, xB, ab, bb, xM;
        double A_printed, Ab_printed;
        double C0;
    };
    std::vector<HLMModel> hlm_models = {
        {"HLM_MBMC_confining", 1.590, 6.586, 1.0, 1.479, 4.624, 1.0, 172.0, 74.04, 0.024},
        {"HLM_MBME_effmass", 3.673, 10.16, 1.0, 4.153, 6.800, 1.0, 105.2, 4.160, 0.024},
        {"HLM_delta_fn", 4.266, 4.485, 0.57, 5.003, 4.857, 0.81, 2.638e5, 2.463e4, 0.024},
    };

    // 6. LFHQCD Sufian et al. (2020) arXiv:2003.01078
    const double alpha0 = -2.066;
    const double a_lf = 0.480;
    const double c5 = 0.018;
    const double c5_err = 0.003;
    const double kc = 0.874;
    auto lfhqcd_mom = [&](int n, int tau, double ap) {
        double s = 0.0;
        const int nsub = 16;
        for (int k = 0; k < nsub; ++k) {
            double a = static_cast<double>(k) / nsub;
            double b = static_cast<double>(k + 1) / nsub;
            s += gl_integrate(gl64, a, b, [&](double x) {
                return std::pow(x, n) * (lfhqcd_q_tau(x, tau, alpha0, ap) - lfhqcd_q_tau(x, tau + 1, alpha0, ap));
            });
        }
        return s;
    };
    double lf_i0 = c5 * lfhqcd_mom(0, 5, a_lf);
    double lf_i1 = c5 * lfhqcd_mom(1, 5, a_lf);
    double lf_i2 = c5 * lfhqcd_mom(2, 5, a_lf);
    double lf_i1_err = c5_err * lfhqcd_mom(1, 5, a_lf);
    double lf_i2_err = c5_err * lfhqcd_mom(2, 5, a_lf);
    double lf_i1_a531 = c5 * lfhqcd_mom(1, 5, 0.531);
    double lf_i1_t4 = c5 * lfhqcd_mom(1, 4, a_lf);
    double lf_i1_t6 = c5 * lfhqcd_mom(1, 6, a_lf);
    double lf_i1_t7 = c5 * lfhqcd_mom(1, 7, a_lf);
    double lf_x0 = bisect_root([&](double x) {
        return lfhqcd_q_tau(x, 5, alpha0, a_lf) - lfhqcd_q_tau(x, 6, alpha0, a_lf);
    }, 0.05, 0.8);
    // Trough & peak of x*(c-cbar)
    double lf_trough_x = 0.0, lf_trough_y = 1.0, lf_peak_x = 0.0, lf_peak_y = -1.0;
    for (int i = 1; i < 2000; ++i) {
        double x = i / 2000.0;
        double y = x * c5 * (lfhqcd_q_tau(x, 5, alpha0, a_lf) - lfhqcd_q_tau(x, 6, alpha0, a_lf));
        if (y < lf_trough_y) { lf_trough_y = y; lf_trough_x = x; }
        if (y > lf_peak_y) { lf_peak_y = y; lf_peak_x = x; }
    }
    // Check form factor slope at Q^2 = 0 vs printed lambda1 = 0.084(15)
    double t_cut = M_JPSI_GEV * M_JPSI_GEV;
    double dQ2 = 1e-6;
    double dF1_dQ2 = c5 * ((lfhqcd_F_tau(dQ2, 5, alpha0, kc) - lfhqcd_F_tau(dQ2, 6, alpha0, kc)) - 0.0) / dQ2;
    double dGE_dQ2 = dF1_dQ2 - (-0.00127) / (4.0 * M_PROTON_GEV * M_PROTON_GEV);
    double lambda1_F1 = 4.0 * t_cut * dF1_dQ2;
    double lambda1_GE = 4.0 * t_cut * dGE_dQ2;
    double r2_E_fm2 = -6.0 * (0.084 / (4.0 * t_cut)) * HBARC_GEV_FM * HBARC_GEV_FM;
    double r2_M_fm2 = -6.0 * (0.054 / (4.0 * t_cut)) * HBARC_GEV_FM * HBARC_GEV_FM;

    // 7. Legacy solve.cpp Beta-family benchmark (6 pairs)
    std::vector<std::pair<double, double>> leg_pairs = {
        {-0.83, 5.82}, {-0.79, 4.01}, {-0.40, 3.35}, {0.01, 4.04}, {0.45, 6.89}, {0.79, 5.33}
    };

    // 8. LO Z+c EW coupling factor (g_V^c, g_A^c)
    double gV_c = 0.5 - (4.0 / 3.0) * SIN2_THETA_W;
    double gA_c = 0.5;
    double gL_c = gV_c + gA_c;
    double gR_c = gV_c - gA_c;
    double A_c_ew_asym = (gL_c * gL_c - gR_c * gR_c) / (gL_c * gL_c + gR_c * gR_c);

    // Emit JSON
    std::ofstream out(out_path);
    if (!out) throw std::runtime_error("Cannot open output: " + out_path);
    out << "{\n";
    out << "  \"schema\": \"pc3010-model-results/1\",\n";
    out << "  \"constants\": {\n";
    out << "    \"dabc_dabc_over_nc\": " << fmt(DABC_OVER_NC) << ",\n";
    out << "    \"hbarc_gev_fm\": " << fmt(HBARC_GEV_FM) << ",\n";
    out << "    \"m_jpsi_gev\": " << fmt(M_JPSI_GEV) << ",\n";
    out << "    \"m_proton_gev\": " << fmt(M_PROTON_GEV) << ",\n";
    out << "    \"mz_gev\": " << fmt(mz) << ",\n";
    out << "    \"alphas_mz\": " << fmt(as_mz) << ",\n";
    out << "    \"sin2_theta_w\": " << fmt(SIN2_THETA_W) << ",\n";
    out << "    \"z_c_gV\": " << fmt(gV_c) << ",\n";
    out << "    \"z_c_gA\": " << fmt(gA_c) << ",\n";
    out << "    \"z_c_chiral_asym\": " << fmt(A_c_ew_asym) << "\n";
    out << "  },\n";

    out << "  \"pns2s_tilde_mellin\": {\n";
    out << "    \"N1_gl32\": " << fmt(pns_n1_32) << ",\n";
    out << "    \"N1_gl64\": " << fmt(pns_n1_64) << ",\n";
    out << "    \"N2\": " << fmt(pns_n2) << ",\n";
    out << "    \"N3\": " << fmt(pns_n3) << ",\n";
    out << "    \"N4\": " << fmt(pns_n4) << ",\n";
    out << "    \"N5\": " << fmt(pns_n5) << "\n";
    out << "  },\n";

    out << "  \"strange_benchmark_cdfrv2004\": {\n";
    out << "    \"Q0_gev\": 5.100000000000e-01,\n";
    out << "    \"Q_gev\": " << fmt(std::sqrt(20.0)) << ",\n";
    out << "    \"K_eff\": " << fmt(K_strange_20) << ",\n";
    out << "    \"x1_moment\": " << fmt(s_m1_20) << ",\n";
    out << "    \"x2_moment\": " << fmt(s_m2_20) << ",\n";
    out << "    \"printed_x1_approx\": -5.000000000000e-04\n";
    out << "  },\n";

    out << "  \"perturbative_charm_baseline\": {\n";
    out << "    \"valence_models\": {\n";
    auto emit_val_block = [&](const ValenceModel& vm, double x0, double mc, double mb, bool comma) {
        out << "      \"" << vm.name << "\": {\n";
        out << "        \"m_c_gev\": " << fmt(mc) << ",\n";
        out << "        \"m_b_gev\": " << fmt(mb) << ",\n";
        out << "        \"uv_plus_dv_N1\": " << fmt(vm.mellin(1)) << ",\n";
        out << "        \"uv_plus_dv_N2\": " << fmt(vm.mellin(2)) << ",\n";
        out << "        \"uv_plus_dv_N3\": " << fmt(vm.mellin(3)) << ",\n";
        out << "        \"zero_crossing_x0\": " << fmt(x0) << ",\n";
        out << "        \"scales\": [\n";
        for (size_t i = 0; i < Q_list.size(); ++i) {
            double Q = Q_list[i];
            double K = evolution_kernel_K(mc, Q, mz, as_mz, mc, mb);
            double m0 = K * pns_n1_64 * vm.mellin(1);
            double m1 = K * pns_n2 * vm.mellin(2);
            double m2 = K * pns_n3 * vm.mellin(3);
            double asQ = run_alphas_1loop_down_up(Q, mz, as_mz, mc, mb);
            out << "          {\"Q_gev\": " << fmt(Q) << ", \"alphas\": " << fmt(asQ)
                << ", \"K\": " << fmt(K) << ", \"m0\": " << fmt(m0)
                << ", \"m1\": " << fmt(m1) << ", \"m2\": " << fmt(m2) << "}";
            out << (i + 1 < Q_list.size() ? ",\n" : "\n");
        }
        out << "        ],\n";
        double K100 = evolution_kernel_K(mc, 100.0, mz, as_mz, mc, mb);
        double K165 = evolution_kernel_K(mc, 1.65, mz, as_mz, mc, mb);
        out << "        \"profile_Q1p65_xcminus\": [";
        for (size_t i = 0; i < x_grid.size(); ++i) {
            double x = x_grid[i];
            double v = x * K165 * conv_Pns2S_tilde(x, [&](double z) { return vm.val(z); }, gl32);
            out << fmt(v) << (i + 1 < x_grid.size() ? ", " : "");
        }
        out << "],\n";
        out << "        \"profile_Q100_xcminus\": [";
        for (size_t i = 0; i < x_grid.size(); ++i) {
            double x = x_grid[i];
            double v = x * K100 * conv_Pns2S_tilde(x, [&](double z) { return vm.val(z); }, gl32);
            out << fmt(v) << (i + 1 < x_grid.size() ? ", " : "");
        }
        out << "]\n";
        out << "      }" << (comma ? ",\n" : "\n");
    };
    emit_val_block(val_ct, x0_pert_ct, 1.27, 4.75, true);
    emit_val_block(val_grv, x0_pert_grv, 1.51, 4.92, false);
    out << "    },\n";
    out << "    \"x_grid\": [";
    for (size_t i = 0; i < x_grid.size(); ++i) {
        out << fmt(x_grid[i]) << (i + 1 < x_grid.size() ? ", " : "");
    }
    out << "]\n";
    out << "  },\n";

    out << "  \"bhps_1980\": {\n";
    out << "    \"m0_unit_norm\": " << fmt(bhps_m0) << ",\n";
    out << "    \"m1_unit_norm\": " << fmt(bhps_m1) << ",\n";
    out << "    \"m2_unit_norm\": " << fmt(bhps_m2) << ",\n";
    out << "    \"x_peak_xf\": " << fmt(bhps_xpeak) << ",\n";
    out << "    \"m1_at_Pic_1pct\": " << fmt(0.01 * bhps_m1) << "\n";
    out << "  },\n";

    out << "  \"hlm_2014_models\": [\n";
    for (size_t idx = 0; idx < hlm_models.size(); ++idx) {
        const auto& m = hlm_models[idx];
        double A_ex = 1.0 / (std::pow(m.xB, m.a + m.b + 1.0) * beta_fn(m.a + 1.0, m.b + 1.0));
        double Ab_ex = 1.0 / (std::pow(m.xM, m.ab + m.bb + 1.0) * beta_fn(m.ab + 1.0, m.bb + 1.0));
        auto c_fn = [&](double x) {
            return (x > 0.0 && x < m.xB) ? m.C0 * A_ex * std::pow(x, m.a) * std::pow(m.xB - x, m.b) : 0.0;
        };
        auto cb_fn = [&](double x) {
            return (x > 0.0 && x < m.xM) ? m.C0 * Ab_ex * std::pow(x, m.ab) * std::pow(m.xM - x, m.bb) : 0.0;
        };
        double c_m1 = m.C0 * m.xB * (m.a + 1.0) / (m.a + m.b + 2.0);
        double cb_m1 = m.C0 * m.xM * (m.ab + 1.0) / (m.ab + m.bb + 2.0);
        double c_m2 = c_m1 * m.xB * (m.a + 2.0) / (m.a + m.b + 3.0);
        double cb_m2 = cb_m1 * m.xM * (m.ab + 2.0) / (m.ab + m.bb + 3.0);
        double x0 = bisect_root([&](double x) { return c_fn(x) - cb_fn(x); }, 0.01, std::min(m.xB, m.xM) - 1e-4);
        double peak_x = 0.0, peak_y = -1.0, trough_x = 0.0, trough_y = 1.0;
        for (int i = 1; i < 2000; ++i) {
            double x = i / 2000.0;
            double y = x * (c_fn(x) - cb_fn(x));
            if (y > peak_y) { peak_y = y; peak_x = x; }
            if (y < trough_y) { trough_y = y; trough_x = x; }
        }
        out << "    {\n";
        out << "      \"name\": \"" << m.name << "\",\n";
        out << "      \"C0\": " << fmt(m.C0) << ",\n";
        out << "      \"A_exact\": " << fmt(A_ex) << ",\n";
        out << "      \"A_printed\": " << fmt(m.A_printed) << ",\n";
        out << "      \"A_printed_over_exact\": " << fmt(m.A_printed / A_ex) << ",\n";
        out << "      \"Ab_exact\": " << fmt(Ab_ex) << ",\n";
        out << "      \"Ab_printed\": " << fmt(m.Ab_printed) << ",\n";
        out << "      \"Ab_printed_over_exact\": " << fmt(m.Ab_printed / Ab_ex) << ",\n";
        out << "      \"xB\": " << fmt(m.xB) << ",\n";
        out << "      \"xM\": " << fmt(m.xM) << ",\n";
        out << "      \"Pc_cplus_m1\": " << fmt(c_m1 + cb_m1) << ",\n";
        out << "      \"cminus_m0\": 0.000000000000e+00,\n";
        out << "      \"cminus_m1\": " << fmt(c_m1 - cb_m1) << ",\n";
        out << "      \"cminus_m2\": " << fmt(c_m2 - cb_m2) << ",\n";
        out << "      \"delta_Pc_over_Pc\": " << fmt((c_m1 - cb_m1) / (c_m1 + cb_m1)) << ",\n";
        out << "      \"zero_crossing_x0\": " << fmt(x0) << ",\n";
        out << "      \"pos_peak_x\": " << fmt(peak_x) << ",\n";
        out << "      \"pos_peak_xcminus\": " << fmt(peak_y) << ",\n";
        out << "      \"neg_trough_x\": " << fmt(trough_x) << ",\n";
        out << "      \"neg_trough_xcminus\": " << fmt(trough_y) << ",\n";
        out << "      \"xcminus_grid\": [";
        for (size_t i = 0; i < x_grid.size(); ++i) {
            double x = x_grid[i];
            out << fmt(x * (c_fn(x) - cb_fn(x))) << (i + 1 < x_grid.size() ? ", " : "");
        }
        out << "],\n";
        out << "      \"ratio_grid\": [";
        for (size_t i = 0; i < x_grid.size(); ++i) {
            double x = x_grid[i];
            double cp = c_fn(x) + cb_fn(x);
            double cm = c_fn(x) - cb_fn(x);
            out << (cp > 1e-30 ? fmt(cm / cp) : "null") << (i + 1 < x_grid.size() ? ", " : "");
        }
        out << "]\n";
        out << "    }" << (idx + 1 < hlm_models.size() ? ",\n" : "\n");
    }
    out << "  ],\n";

    out << "  \"lfhqcd_sufian_2020\": {\n";
    out << "    \"alpha0\": " << fmt(alpha0) << ",\n";
    out << "    \"a_param\": " << fmt(a_lf) << ",\n";
    out << "    \"c5\": " << fmt(c5) << ",\n";
    out << "    \"c5_err\": " << fmt(c5_err) << ",\n";
    out << "    \"kappa_c_gev\": " << fmt(kc) << ",\n";
    out << "    \"t_cut_gev2\": " << fmt(t_cut) << ",\n";
    out << "    \"r2_E_fm2_from_lambda1\": " << fmt(r2_E_fm2) << ",\n";
    out << "    \"r2_M_fm2_from_lambda1\": " << fmt(r2_M_fm2) << ",\n";
    out << "    \"lambda1_F1_from_c5\": " << fmt(lambda1_F1) << ",\n";
    out << "    \"lambda1_GE_from_c5\": " << fmt(lambda1_GE) << ",\n";
    out << "    \"printed_lambda1\": 8.400000000000e-02,\n";
    out << "    \"m0\": " << fmt(lf_i0) << ",\n";
    out << "    \"m1\": " << fmt(lf_i1) << ",\n";
    out << "    \"m1_err_c5\": " << fmt(lf_i1_err) << ",\n";
    out << "    \"m2\": " << fmt(lf_i2) << ",\n";
    out << "    \"m2_err_c5\": " << fmt(lf_i2_err) << ",\n";
    out << "    \"printed_m1\": 4.700000000000e-04,\n";
    out << "    \"printed_m1_err\": 1.500000000000e-04,\n";
    out << "    \"m1_a_0p531\": " << fmt(lf_i1_a531) << ",\n";
    out << "    \"m1_tau4\": " << fmt(lf_i1_t4) << ",\n";
    out << "    \"m1_tau6\": " << fmt(lf_i1_t6) << ",\n";
    out << "    \"m1_tau7\": " << fmt(lf_i1_t7) << ",\n";
    out << "    \"zero_crossing_x0\": " << fmt(lf_x0) << ",\n";
    out << "    \"neg_trough_x\": " << fmt(lf_trough_x) << ",\n";
    out << "    \"neg_trough_xcminus\": " << fmt(lf_trough_y) << ",\n";
    out << "    \"pos_peak_x\": " << fmt(lf_peak_x) << ",\n";
    out << "    \"pos_peak_xcminus\": " << fmt(lf_peak_y) << ",\n";
    out << "    \"xcminus_grid\": [";
    for (size_t i = 0; i < x_grid.size(); ++i) {
        double x = x_grid[i];
        double v = x * c5 * (lfhqcd_q_tau(x, 5, alpha0, a_lf) - lfhqcd_q_tau(x, 6, alpha0, a_lf));
        out << fmt(v) << (i + 1 < x_grid.size() ? ", " : "");
    }
    out << "]\n";
    out << "  },\n";

    out << "  \"legacy_beta_benchmarks\": [\n";
    for (size_t i = 0; i < leg_pairs.size(); ++i) {
        double a = leg_pairs[i].first, b = leg_pairs[i].second;
        double z = beta_fn(a + 1.0, b + 1.0);
        double q = beta_fn(a + 2.0, b + 1.0);
        double r = beta_fn(a + 1.5, b + 1.0);
        double r2 = beta_fn(a + 2.5, b + 1.0);
        double q2 = beta_fn(a + 3.0, b + 1.0);
        double r3 = beta_fn(a + 3.5, b + 1.0);
        double x0 = (r / z) * (r / z);
        double m1 = q / z - r2 / r;
        double m2 = q2 / z - r3 / r;
        // Replicate solve.cpp midpoint rule with l=65536 and x=u^6
        const int l = 65536;
        double N_mid = 0.0, M_mid = 0.0;
        for (int j = 0; j < l; ++j) {
            double u = (j + 0.5) / l;
            double x = std::pow(u, 6.0);
            double pdf = std::pow(x, a) * std::pow(1.0 - x, b) * (1.0 / z - std::sqrt(x) / r);
            double w = pdf * 6.0 * std::pow(u, 5.0) / l;
            N_mid += w;
            M_mid += w * x;
        }
        out << "    {\"a\": " << fmt(a) << ", \"b\": " << fmt(b)
            << ", \"x0_exact\": " << fmt(x0) << ", \"m1_exact\": " << fmt(m1)
            << ", \"m2_exact\": " << fmt(m2) << ", \"N_legacy_mid\": " << fmt(N_mid)
            << ", \"M1_legacy_mid_err\": " << fmt(M_mid - m1) << "}";
        out << (i + 1 < leg_pairs.size() ? ",\n" : "\n");
    }
    out << "  ]\n";
    out << "}\n";
    return 0;
}
