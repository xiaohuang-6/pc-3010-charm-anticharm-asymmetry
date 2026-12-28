#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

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
    for (size_t i = 0; i < gl.x.size(); ++i) s += gl.w[i] * f(c + h * gl.x[i]);
    return h * s;
}

double hermite_1d(const std::vector<double>& u, const std::vector<double>& y, size_t i, double xq) {
    size_t n = u.size();
    if (n < 2) return y[0];
    double h = u[i + 1] - u[i];
    if (h <= 0.0) return y[i];
    double t = (xq - u[i]) / h;
    double d_sec = (y[i + 1] - y[i]) / h;
    double m0, m1;
    if (i == 0) {
        m0 = d_sec;
    } else {
        m0 = 0.5 * ((y[i] - y[i - 1]) / (u[i] - u[i - 1]) + d_sec);
    }
    if (i + 2 >= n) {
        m1 = d_sec;
    } else {
        m1 = 0.5 * (d_sec + (y[i + 2] - y[i + 1]) / (u[i + 2] - u[i + 1]));
    }
    double t2 = t * t, t3 = t2 * t;
    double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
    double h10 = t3 - 2.0 * t2 + t;
    double h01 = -2.0 * t3 + 3.0 * t2;
    double h11 = t3 - t2;
    return h00 * y[i] + h10 * h * m0 + h01 * y[i + 1] + h11 * h * m1;
}

struct Subgrid {
    std::vector<double> xs;
    std::vector<double> lxs;
    std::vector<double> qs;
    std::vector<double> lq2s;
    std::vector<int> pids;
    std::map<int, size_t> pid_idx;
    // vals[pid_col * nx * nq + ix * nq + iq]
    std::vector<double> vals;

    double eval(int pid, double x, double Q, bool bicubic = true) const {
        auto it = pid_idx.find(pid);
        if (it == pid_idx.end()) return 0.0;
        size_t col = it->second;
        size_t nx = xs.size(), nq = qs.size();
        const double* data = vals.data() + col * nx * nq;

        double xc = std::min(std::max(x, xs.front()), xs.back());
        double Qc = std::min(std::max(Q, qs.front()), qs.back());
        if (x >= 1.0) return 0.0;

        auto ix_it = std::upper_bound(xs.begin(), xs.end(), xc);
        size_t ix = (ix_it == xs.begin()) ? 0 : static_cast<size_t>((ix_it - xs.begin()) - 1);
        if (ix + 1 >= nx) ix = nx - 2;

        size_t iq = 0;
        if (nq > 1) {
            auto iq_it = std::upper_bound(qs.begin(), qs.end(), Qc);
            iq = (iq_it == qs.begin()) ? 0 : static_cast<size_t>((iq_it - qs.begin()) - 1);
            if (iq + 1 >= nq) iq = nq - 2;
        }

        double lxq = std::log(xc);
        double lq2q = 2.0 * std::log(Qc);

        if (!bicubic || nq < 2) {
            double tx = (lxq - lxs[ix]) / (lxs[ix + 1] - lxs[ix]);
            double v0 = data[ix * nq + iq] * (1.0 - tx) + data[(ix + 1) * nq + iq] * tx;
            if (nq < 2) return v0;
            double v1 = data[ix * nq + iq + 1] * (1.0 - tx) + data[(ix + 1) * nq + iq + 1] * tx;
            double tq = (lq2q - lq2s[iq]) / (lq2s[iq + 1] - lq2s[iq]);
            return v0 * (1.0 - tq) + v1 * tq;
        }

        // Exact 4x4 stencil in (ix, iq) for LHAPDF6-style log-bicubic interpolation
        size_t j0 = (iq > 0) ? (iq - 1) : 0;
        size_t j1 = std::min(nq, iq + 3);
        std::vector<double> qsub, fsub;
        qsub.reserve(j1 - j0);
        fsub.reserve(j1 - j0);
        for (size_t j = j0; j < j1; ++j) {
            qsub.push_back(lq2s[j]);
            // Interpolate in lnx at fixed q_j
            double v;
            double h = lxs[ix + 1] - lxs[ix];
            double t = (lxq - lxs[ix]) / h;
            double d_sec = (data[(ix + 1) * nq + j] - data[ix * nq + j]) / h;
            double m0 = (ix == 0) ? d_sec
                                  : 0.5 * ((data[ix * nq + j] - data[(ix - 1) * nq + j]) / (lxs[ix] - lxs[ix - 1]) + d_sec);
            double m1 = (ix + 2 >= nx) ? d_sec
                                       : 0.5 * (d_sec + (data[(ix + 2) * nq + j] - data[(ix + 1) * nq + j]) / (lxs[ix + 2] - lxs[ix + 1]));
            double t2 = t * t, t3 = t2 * t;
            v = (2 * t3 - 3 * t2 + 1) * data[ix * nq + j] + (t3 - 2 * t2 + t) * h * m0 +
                (-2 * t3 + 3 * t2) * data[(ix + 1) * nq + j] + (t3 - t2) * h * m1;
            fsub.push_back(v);
        }
        size_t qi = iq - j0;
        return hermite_1d(qsub, fsub, qi, lq2q);
    }
};

struct LHAGrid {
    std::vector<Subgrid> blocks;

    const Subgrid& pick(double Q, int side) const {
        // side < 0: prefer left subgrid at exact threshold boundary; side >= 0: prefer right subgrid
        const double eps = 1e-9;
        if (side < 0) {
            for (const auto& b : blocks) {
                if (Q >= b.qs.front() - eps && Q <= b.qs.back() + eps) return b;
            }
        } else {
            for (auto it = blocks.rbegin(); it != blocks.rend(); ++it) {
                if (Q >= it->qs.front() - eps && Q <= it->qs.back() + eps) return *it;
            }
        }
        // Nearest fallback
        size_t best = 0;
        double best_d = 1e99;
        for (size_t i = 0; i < blocks.size(); ++i) {
            double d = 0.0;
            if (Q < blocks[i].qs.front()) d = blocks[i].qs.front() - Q;
            else if (Q > blocks[i].qs.back()) d = Q - blocks[i].qs.back();
            if (d < best_d) { best_d = d; best = i; }
        }
        return blocks[best];
    }

    double xfx(int pid, double x, double Q, int side = 1, bool bicubic = true) const {
        return pick(Q, side).eval(pid, x, Q, bicubic);
    }
};

std::vector<double> parse_doubles(const std::string& line) {
    std::vector<double> v;
    std::istringstream iss(line);
    double x;
    while (iss >> x) v.push_back(x);
    return v;
}

std::vector<int> parse_ints(const std::string& line) {
    std::vector<int> v;
    std::istringstream iss(line);
    int x;
    while (iss >> x) v.push_back(x);
    return v;
}

LHAGrid load_lhagrid1(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open grid: " + path);
    LHAGrid g;
    std::string line;
    // Skip YAML header until first "---"
    while (std::getline(in, line)) {
        if (line.size() >= 3 && line.substr(0, 3) == "---") break;
    }
    while (in) {
        std::string lx, lq, lp;
        while (std::getline(in, lx) && lx.find_first_not_of(" \t\r\n") == std::string::npos) {}
        if (!in || (lx.size() >= 3 && lx.substr(0, 3) == "---")) continue;
        if (!std::getline(in, lq)) break;
        if (!std::getline(in, lp)) break;
        Subgrid sg;
        sg.xs = parse_doubles(lx);
        sg.qs = parse_doubles(lq);
        sg.pids = parse_ints(lp);
        if (sg.xs.empty() || sg.qs.empty() || sg.pids.empty()) break;
        for (double x : sg.xs) sg.lxs.push_back(std::log(x));
        for (double q : sg.qs) sg.lq2s.push_back(2.0 * std::log(q));
        for (size_t c = 0; c < sg.pids.size(); ++c) sg.pid_idx[sg.pids[c]] = c;
        size_t nx = sg.xs.size(), nq = sg.qs.size(), np = sg.pids.size();
        sg.vals.assign(np * nx * nq, 0.0);
        for (size_t ix = 0; ix < nx; ++ix) {
            for (size_t iq = 0; iq < nq; ++iq) {
                for (size_t c = 0; c < np; ++c) {
                    double v = 0.0;
                    if (!(in >> v)) throw std::runtime_error("Truncated grid data in " + path);
                    sg.vals[c * nx * nq + ix * nq + iq] = v;
                }
            }
        }
        g.blocks.push_back(std::move(sg));
        // Advance past rest of line and optional "---"
        std::getline(in, line);
        while (std::getline(in, line)) {
            if (line.find_first_not_of(" \t\r\n") == std::string::npos) continue;
            if (line.size() >= 3 && line.substr(0, 3) == "---") break;
            throw std::runtime_error("Unexpected line after subgrid in " + path + ": " + line);
        }
    }
    return g;
}

struct AlphaSTable {
    std::vector<double> qs;
    std::vector<double> vals;
    double eval(double Q) const {
        if (Q <= qs.front()) return vals.front();
        if (Q >= qs.back()) return vals.back();
        auto it = std::upper_bound(qs.begin(), qs.end(), Q);
        size_t i = static_cast<size_t>((it - qs.begin()) - 1);
        while (i + 1 < qs.size() && qs[i + 1] == qs[i]) ++i;
        if (i + 1 >= qs.size()) return vals.back();
        double t = (std::log(Q) - std::log(qs[i])) / (std::log(qs[i + 1]) - std::log(qs[i]));
        return vals[i] * (1.0 - t) + vals[i + 1] * t;
    }
};

AlphaSTable parse_info_alphas(const std::string& info_path) {
    std::ifstream in(info_path);
    if (!in) throw std::runtime_error("Cannot open info: " + info_path);
    std::ostringstream oss;
    oss << in.rdbuf();
    std::string txt = oss.str();
    auto grab = [&](const std::string& key) {
        size_t p = txt.find(key);
        if (p == std::string::npos) throw std::runtime_error("Missing key " + key + " in " + info_path);
        size_t l = txt.find('[', p);
        size_t r = txt.find(']', l);
        std::string sub = txt.substr(l + 1, r - l - 1);
        for (char& ch : sub) {
            if (ch == ',' || ch == '\n' || ch == '\r') ch = ' ';
        }
        return parse_doubles(sub);
    };
    AlphaSTable t;
    t.qs = grab("AlphaS_Qs:");
    t.vals = grab("AlphaS_Vals:");
    if (t.qs.size() != t.vals.size()) throw std::runtime_error("AlphaS array size mismatch in " + info_path);
    return t;
}

double Pns2S_tilde(double x) {
    if (x <= 0.0 || x >= 1.0) return 0.0;
    double L0 = std::log(x);
    double L1 = std::log1p(-x);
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

double beta0_nf(int nf) { return 11.0 - (2.0 / 3.0) * static_cast<double>(nf); }

struct MomentSet {
    double cp_m1 = 0.0, cp_m2 = 0.0;
    double cm_m0 = 0.0, cm_m1 = 0.0, cm_m2 = 0.0;
    double uv_dv_m0 = 0.0, uv_dv_m1 = 0.0, uv_dv_m2 = 0.0;
    double s_m0 = 0.0, s_m1 = 0.0;
};

MomentSet compute_moments(const LHAGrid& g, double Q, int side, const GLRule& gl, bool bicubic = true) {
    const Subgrid& sg = g.pick(Q, side);
    MomentSet m;
    // Integrate piecewise across exact subgrid x-knots using GL(8) in ln(x)
    const size_t nx = sg.xs.size();
    for (size_t i = 0; i + 1 < nx; ++i) {
        double a = sg.xs[i], b = sg.xs[i + 1];
        if (b <= a) continue;
        double la = std::log(a), lb = std::log(b);
        double d_cp1 = 0.0, d_cp2 = 0.0;
        double d_cm0 = 0.0, d_cm1 = 0.0, d_cm2 = 0.0;
        double d_v0 = 0.0, d_v1 = 0.0, d_v2 = 0.0;
        double d_s0 = 0.0, d_s1 = 0.0;
        for (size_t k = 0; k < gl.x.size(); ++k) {
            double lx = 0.5 * (lb + la) + 0.5 * (lb - la) * gl.x[k];
            double w = 0.5 * (lb - la) * gl.w[k];
            double x = std::exp(lx);
            double xc = sg.eval(4, x, Q, bicubic);
            double xcb = sg.eval(-4, x, Q, bicubic);
            double xcp = xc + xcb;
            double xcm = xc - xcb;
            // dx = x * d(ln x)
            d_cp1 += w * x * xcp;
            d_cp2 += w * x * x * xcp;
            d_cm0 += w * xcm;
            d_cm1 += w * x * xcm;
            d_cm2 += w * x * x * xcm;
            double xv = (sg.eval(2, x, Q, bicubic) - sg.eval(-2, x, Q, bicubic)) +
                        (sg.eval(1, x, Q, bicubic) - sg.eval(-1, x, Q, bicubic));
            d_v0 += w * xv;
            d_v1 += w * x * xv;
            d_v2 += w * x * x * xv;
            double xs_asym = sg.eval(3, x, Q, bicubic) - sg.eval(-3, x, Q, bicubic);
            d_s0 += w * xs_asym;
            d_s1 += w * x * xs_asym;
        }
        m.cp_m1 += d_cp1;
        m.cp_m2 += d_cp2;
        m.cm_m0 += d_cm0;
        m.cm_m1 += d_cm1;
        m.cm_m2 += d_cm2;
        m.uv_dv_m0 += d_v0;
        m.uv_dv_m1 += d_v1;
        m.uv_dv_m2 += d_v2;
        m.s_m0 += d_s0;
        m.s_m1 += d_s1;
    }
    return m;
}

std::vector<double> find_crossings(const LHAGrid& g, double Q, int side, bool bicubic = true) {
    std::vector<double> xs;
    for (int i = 0; i < 400; ++i) xs.push_back(std::exp(std::log(1e-3) + (std::log(0.05) - std::log(1e-3)) * i / 400.0));
    for (int i = 0; i <= 1600; ++i) xs.push_back(0.05 + (0.95 - 0.05) * i / 1600.0);
    std::vector<double> roots;
    auto f = [&](double x) { return g.xfx(4, x, Q, side, bicubic) - g.xfx(-4, x, Q, side, bicubic); };
    double fp = f(xs[0]);
    for (size_t i = 1; i < xs.size(); ++i) {
        double fc = f(xs[i]);
        if (fp * fc < 0.0 && (std::abs(fp) > 1e-12 || std::abs(fc) > 1e-12)) {
            double lo = xs[i - 1], hi = xs[i], fl = fp;
            for (int it = 0; it < 60; ++it) {
                double mid = 0.5 * (lo + hi);
                double fm = f(mid);
                if (fl * fm <= 0.0) hi = mid;
                else { lo = mid; fl = fm; }
            }
            roots.push_back(0.5 * (lo + hi));
        }
        fp = fc;
    }
    return roots;
}

struct Stats {
    double mean = 0.0, std_dev = 0.0, med = 0.0, lo68 = 0.0, hi68 = 0.0;
    double p_pos = 0.0, pull_med_sym = 0.0, pull_mean_std = 0.0;
};

Stats summarize(std::vector<double> v) {
    Stats s;
    if (v.empty()) return s;
    double sum = std::accumulate(v.begin(), v.end(), 0.0);
    s.mean = sum / v.size();
    double sq = 0.0;
    int npos = 0;
    for (double x : v) {
        sq += (x - s.mean) * (x - s.mean);
        if (x > 0.0) ++npos;
    }
    s.std_dev = (v.size() > 1) ? std::sqrt(sq / (v.size() - 1.0)) : 0.0;
    s.p_pos = static_cast<double>(npos) / static_cast<double>(v.size());
    std::sort(v.begin(), v.end());
    auto quantile = [&](double p) {
        double idx = p * (v.size() - 1.0);
        size_t i0 = static_cast<size_t>(std::floor(idx));
        size_t i1 = std::min(v.size() - 1, i0 + 1);
        double f = idx - i0;
        return v[i0] * (1.0 - f) + v[i1] * f;
    };
    s.lo68 = quantile(0.158655254);
    s.med = quantile(0.5);
    s.hi68 = quantile(0.841344746);
    double half68 = 0.5 * (s.hi68 - s.lo68);
    s.pull_med_sym = (half68 > 0.0) ? (s.med / half68) : 0.0;
    s.pull_mean_std = (s.std_dev > 0.0) ? (s.mean / s.std_dev) : 0.0;
    return s;
}

std::string member_path(const std::string& base, const std::string& set_name, int mem) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%04d", mem);
    return base + "/" + set_name + "/" + set_name + "_" + buf + ".dat";
}

std::string fmt(double v, int prec = 10) {
    if (!std::isfinite(v)) return "null";
    if (std::abs(v) == 0.0) v = 0.0;
    std::ostringstream oss;
    oss << std::scientific << std::setprecision(prec) << v;
    return oss.str();
}

void emit_vec(std::ostream& out, const std::vector<double>& v, int prec = 10) {
    out << "[";
    for (size_t i = 0; i < v.size(); ++i) {
        if (i) out << ", ";
        out << fmt(v[i], prec);
    }
    out << "]";
}

void emit_stats(std::ostream& out, const Stats& s) {
    out << "{\"mean\": " << fmt(s.mean) << ", \"std\": " << fmt(s.std_dev)
        << ", \"median\": " << fmt(s.med) << ", \"lo68\": " << fmt(s.lo68)
        << ", \"hi68\": " << fmt(s.hi68) << ", \"p_pos\": " << fmt(s.p_pos, 6)
        << ", \"pull_med_68\": " << fmt(s.pull_med_sym, 6)
        << ", \"pull_mean_std\": " << fmt(s.pull_mean_std, 6) << "}";
}

double conv_grid_Pns2S(const LHAGrid& g, double x, double Q, int side, const GLRule& gl) {
    auto f = [&](double z) {
        return ((g.xfx(2, z, Q, side) - g.xfx(-2, z, Q, side)) +
                (g.xfx(1, z, Q, side) - g.xfx(-1, z, Q, side))) / z;
    };
    double s = 0.0;
    const int nsub = 8;
    double um = std::pow(0.5, 0.25);
    for (int k = 0; k < nsub; ++k) {
        double a = um * k / nsub, b = um * (k + 1) / nsub;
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

double K_from_alphas_table(const AlphaSTable& ast, double Q0, double Q, double mb) {
    if (Q <= Q0) return 0.0;
    auto seg = [&](double qlo, double qhi, int nf) {
        if (qhi <= qlo) return 0.0;
        double alo = ast.eval(qlo) / (4.0 * PI);
        double ahi = ast.eval(qhi) / (4.0 * PI);
        return (alo * alo - ahi * ahi) / (2.0 * beta0_nf(nf));
    };
    double K = 0.0;
    if (Q0 < mb) K += seg(Q0, std::min(Q, mb), 4);
    if (Q > mb) K += seg(std::max(Q0, mb), Q, 5);
    return K;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 3) {
        std::cerr << "Usage: lhapdf_extract <lhapdf_dir> <out_json>\n";
        return 2;
    }
    std::string ldir = argv[1];
    std::string out_path = argv[2];
    GLRule gl8 = make_gl(8);
    GLRule gl32 = make_gl(32);

    std::vector<double> x_grid = {0.001, 0.005, 0.01, 0.02, 0.05, 0.08, 0.10, 0.15, 0.20, 0.25,
                                  0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.80};

    std::ofstream out(out_path);
    if (!out) throw std::runtime_error("Cannot open output: " + out_path);

    out << "{\n";
    out << "  \"schema\": \"pc3010-lhapdf-summary/1\",\n";
    out << "  \"x_grid\": "; emit_vec(out, x_grid, 6); out << ",\n";

    // ---- 1. CT18FC (12 members) ----
    const std::string ct_info = ldir + "/CT18FC/CT18FC.info";
    AlphaSTable ct_as = parse_info_alphas(ct_info);
    std::vector<std::string> ct_labels = {
        "BHPS3_dchi0", "BHPS3_dchi10", "BHPS3_dchi30",
        "MBMC_dchi0", "MBMC_dchi10", "MBMC_dchi30",
        "MBME_dchi0", "MBME_dchi10", "MBME_dchi30",
        "CT18X_BHPS3_dchi0", "CT18X_BHPS3_dchi10", "CT18X_BHPS3_dchi30"
    };
    struct QSpec { std::string label; double Q; int side; };
    std::vector<QSpec> ct_qs = {
        {"Q1p265_3FNS", 1.265, -1},
        {"Q1p270_3FNS", 1.270, -1},
        {"Q1p270_4FNS", 1.270, 1},
        {"Q1p51", 1.51, 1},
        {"Q1p65", 1.65, 1},
        {"Q4p472_Q2_20", std::sqrt(20.0), 1},
        {"Q10", 10.0, 1},
        {"Q100", 100.0, 1}
    };

    out << "  \"CT18FC\": {\n";
    out << "    \"reference\": \"Phys. Lett. B 843 (2023) 137975, arXiv:2211.01387\",\n";
    out << "    \"mc_gev\": 1.27, \"mb_gev\": 4.75,\n";

    double ct_mbmc_m1_bic = 0.0, ct_mbmc_m1_lin = 0.0;
    double ct_mbmc_m2_1265 = 0.0, ct_mbmc_m2_d10 = 0.0, ct_mbmc_m2_d30 = 0.0;
    double ct_mbme_m2_1265 = 0.0, ct_mbme_m2_d10 = 0.0, ct_mbme_m2_d30 = 0.0;
    double ct_mbmc_m1_1265 = 0.0, ct_mbme_m1_1265 = 0.0;
    double ct_mbmc_m1_d10 = 0.0, ct_mbmc_m1_d30 = 0.0;
    double ct_mbme_m1_d10 = 0.0, ct_mbme_m1_d30 = 0.0;

    out << "    \"members\": {\n";
    for (int mem = 0; mem < 12; ++mem) {
        LHAGrid g = load_lhagrid1(member_path(ldir, "CT18FC", mem));
        if (mem == 3) {
            ct_mbmc_m1_bic = compute_moments(g, 1.265, -1, gl8, true).cm_m1;
            ct_mbmc_m1_lin = compute_moments(g, 1.265, -1, gl8, false).cm_m1;
        }
        out << "      \"" << ct_labels[mem] << "\": {\n";
        out << "        \"mem\": " << mem << ",\n";
        out << "        \"scales\": {\n";
        for (size_t qi = 0; qi < ct_qs.size(); ++qi) {
            const auto& qs = ct_qs[qi];
            MomentSet m = compute_moments(g, qs.Q, qs.side, gl8, true);
            if (qi == 0) {
                if (mem == 3) { ct_mbmc_m1_1265 = m.cm_m1; ct_mbmc_m2_1265 = m.cm_m2; }
                if (mem == 4) { ct_mbmc_m1_d10 = m.cm_m1; ct_mbmc_m2_d10 = m.cm_m2; }
                if (mem == 5) { ct_mbmc_m1_d30 = m.cm_m1; ct_mbmc_m2_d30 = m.cm_m2; }
                if (mem == 6) { ct_mbme_m1_1265 = m.cm_m1; ct_mbme_m2_1265 = m.cm_m2; }
                if (mem == 7) { ct_mbme_m1_d10 = m.cm_m1; ct_mbme_m2_d10 = m.cm_m2; }
                if (mem == 8) { ct_mbme_m1_d30 = m.cm_m1; ct_mbme_m2_d30 = m.cm_m2; }
            }
            auto roots = find_crossings(g, qs.Q, qs.side, true);
            std::vector<double> xcm, xcp, rat;
            double peak_x = 0.0, peak_y = -1e99, trough_x = 0.0, trough_y = 1e99;
            for (int k = 1; k < 400; ++k) {
                double x = k / 400.0;
                double y = g.xfx(4, x, qs.Q, qs.side) - g.xfx(-4, x, qs.Q, qs.side);
                if (y > peak_y) { peak_y = y; peak_x = x; }
                if (y < trough_y) { trough_y = y; trough_x = x; }
            }
            for (double x : x_grid) {
                double cp = g.xfx(4, x, qs.Q, qs.side) + g.xfx(-4, x, qs.Q, qs.side);
                double cm = g.xfx(4, x, qs.Q, qs.side) - g.xfx(-4, x, qs.Q, qs.side);
                xcp.push_back(cp);
                xcm.push_back(cm);
                rat.push_back(std::abs(cp) > 1e-18 ? (cm / cp) : 0.0);
            }
            out << "          \"" << qs.label << "\": {\n";
            out << "            \"Q_gev\": " << fmt(qs.Q, 8)
                << ", \"cp_m1\": " << fmt(m.cp_m1) << ", \"cp_m2\": " << fmt(m.cp_m2)
                << ", \"cm_m0\": " << fmt(m.cm_m0) << ", \"cm_m1\": " << fmt(m.cm_m1)
                << ", \"cm_m2\": " << fmt(m.cm_m2)
                << ", \"uv_dv_m0\": " << fmt(m.uv_dv_m0)
                << ", \"uv_dv_m1\": " << fmt(m.uv_dv_m1)
                << ", \"uv_dv_m2\": " << fmt(m.uv_dv_m2)
                << ", \"s_m1\": " << fmt(m.s_m1) << ",\n";
            out << "            \"zero_crossings\": "; emit_vec(out, roots, 6);
            out << ", \"pos_peak_x\": " << fmt(peak_x, 5) << ", \"pos_peak_xcm\": " << fmt(peak_y)
                << ", \"neg_trough_x\": " << fmt(trough_x, 5) << ", \"neg_trough_xcm\": " << fmt(trough_y) << ",\n";
            out << "            \"xcp\": "; emit_vec(out, xcp, 8); out << ",\n";
            out << "            \"xcm\": "; emit_vec(out, xcm, 8); out << ",\n";
            out << "            \"ratio_cm_cp\": "; emit_vec(out, rat, 8); out << "\n";
            out << "          }" << (qi + 1 < ct_qs.size() ? ",\n" : "\n");
        }
        out << "        }\n";
        out << "      }" << (mem + 1 < 12 ? ",\n" : "\n");
    }
    out << "    },\n";

    // Real-valence 3-loop perturbative baseline using CT18FC member 0000
    {
        LHAGrid g0 = load_lhagrid1(member_path(ldir, "CT18FC", 0));
        MomentSet m100 = compute_moments(g0, 100.0, 1, gl8);
        MomentSet m165 = compute_moments(g0, 1.65, 1, gl8);
        double K165 = K_from_alphas_table(ct_as, 1.27, 1.65, 4.75);
        double K100 = K_from_alphas_table(ct_as, 1.27, 100.0, 4.75);
        double K20 = K_from_alphas_table(ct_as, 1.27, std::sqrt(20.0), 4.75);
        MomentSet m20 = compute_moments(g0, std::sqrt(20.0), 1, gl8);
        // MVV 2004 Mellin moments of Pns2S_tilde (from GL32)
        auto pm = [&](int N) {
            double s = 0.0;
            const int ns = 16;
            double um = std::pow(0.5, 0.25);
            for (int k = 0; k < ns; ++k) {
                double a = um * k / ns, b = um * (k + 1) / ns;
                s += gl_integrate(gl32, a, b, [&](double u) {
                    double x = u * u * u * u;
                    return 4.0 * u * u * u * std::pow(x, N - 1) * Pns2S_tilde(x);
                });
                s += gl_integrate(gl32, a, b, [&](double v) {
                    double x = 1.0 - v * v * v * v;
                    return 4.0 * v * v * v * std::pow(x, N - 1) * Pns2S_tilde(x);
                });
            }
            return s;
        };
        double p2 = pm(2), p3 = pm(3);
        std::vector<double> prof100, prof165;
        for (double x : x_grid) {
            prof165.push_back(x * K165 * conv_grid_Pns2S(g0, x, 1.65, 1, gl32));
            prof100.push_back(x * K100 * conv_grid_Pns2S(g0, x, 100.0, 1, gl32));
        }
        out << "    \"pert_baseline_real_valence\": {\n";
        out << "      \"K_1p65\": " << fmt(K165) << ", \"m1_1p65\": " << fmt(K165 * p2 * m165.uv_dv_m1)
            << ", \"m2_1p65\": " << fmt(K165 * p3 * m165.uv_dv_m2) << ",\n";
        out << "      \"K_Q2_20\": " << fmt(K20) << ", \"m1_Q2_20\": " << fmt(K20 * p2 * m20.uv_dv_m1)
            << ", \"m2_Q2_20\": " << fmt(K20 * p3 * m20.uv_dv_m2) << ",\n";
        out << "      \"K_100\": " << fmt(K100) << ", \"m1_100\": " << fmt(K100 * p2 * m100.uv_dv_m1)
            << ", \"m2_100\": " << fmt(K100 * p3 * m100.uv_dv_m2) << ",\n";
        out << "      \"profile_1p65_xcm\": "; emit_vec(out, prof165, 8); out << ",\n";
        out << "      \"profile_100_xcm\": "; emit_vec(out, prof100, 8); out << "\n";
        out << "    },\n";
    }
    out << "    \"interpolation_check_MBMC_Q1p265\": {\"cm_m1_bicubic\": " << fmt(ct_mbmc_m1_bic)
        << ", \"cm_m1_bilinear\": " << fmt(ct_mbmc_m1_lin)
        << ", \"rel_diff\": " << fmt(std::abs(ct_mbmc_m1_bic - ct_mbmc_m1_lin) / std::max(1e-30, std::abs(ct_mbmc_m1_bic)))
        << "}\n";
    out << "  },\n";

    // ---- 2. NNPDF4.0 asymmetric & baseline replica ensembles ----
    struct NNPDFSetSpec {
        std::string name;
        int n_rep;
        std::vector<QSpec> qs;
        double mc;
    };
    std::vector<NNPDFSetSpec> nn_sets = {
        {"NNPDF40_nnlo_as_01180_charmasy", 100,
         {{"Q1p51_3FNS", 1.51, -1}, {"Q1p51_4FNS", 1.51, 1}, {"Q1p65", 1.65, 1},
          {"Q4p472_Q2_20", std::sqrt(20.0), 1}, {"Q10", 10.0, 1}, {"Q100", 100.0, 1}}, 1.51},
        {"NNPDF40_nnlo_as_01180_charmasy_EMC", 100,
         {{"Q1p51_3FNS", 1.51, -1}, {"Q1p65", 1.65, 1}, {"Q4p472_Q2_20", std::sqrt(20.0), 1}, {"Q100", 100.0, 1}}, 1.51},
        {"NNPDF40_nnlo_as_01180_charmasy_LHCbZD", 84,
         {{"Q1p65", 1.65, 1}, {"Q4p472_Q2_20", std::sqrt(20.0), 1}, {"Q100", 100.0, 1}}, 1.51},
        {"NNPDF40_nnlo_as_01180_charmasy_mc_1p38", 100,
         {{"Q1p38_3FNS", 1.38, -1}, {"Q1p65", 1.65, 1}, {"Q100", 100.0, 1}}, 1.38},
        {"NNPDF40_nnlo_as_01180_charmasy_mc_1p64", 100,
         {{"Q1p64_3FNS", 1.64, -1}, {"Q1p65", 1.65, 1}, {"Q100", 100.0, 1}}, 1.64},
        {"NNPDF40_nnlo_as_01180", 100,
         {{"Q1p65", 1.65, 1}, {"Q4p472_Q2_20", std::sqrt(20.0), 1}, {"Q100", 100.0, 1}}, 1.51},
    };

    double nn_def_m1_med = 0.0, nn_def_m1_sig = 0.0, nn_def_m2_med = 0.0, nn_def_m2_sig = 0.0;
    double nn_def_m1_151_med = 0.0, nn_def_m1_151_sig = 0.0, nn_def_m2_151_med = 0.0, nn_def_m2_151_sig = 0.0;
    double nn_emc_m1_151_med = 0.0, nn_emc_m2_151_med = 0.0;
    double nn_lhcb_m1_165_med = 0.0, nn_lhcb_m2_165_med = 0.0;

    out << "  \"NNPDF40\": {\n";
    out << "    \"reference\": \"Phys. Rev. D 109, L091501 (2024), arXiv:2311.00743\",\n";
    out << "    \"sets\": {\n";
    for (size_t si = 0; si < nn_sets.size(); ++si) {
        const auto& sp = nn_sets[si];
        size_t nq = sp.qs.size(), nx = x_grid.size();
        // Per-scale replica arrays
        std::vector<std::vector<double>> cp1(nq), cp2(nq), cm0(nq), cm1(nq), cm2(nq);
        std::vector<std::vector<std::vector<double>>> xcm_rep(nq, std::vector<std::vector<double>>(nx));
        std::vector<std::vector<std::vector<double>>> xcp_rep(nq, std::vector<std::vector<double>>(nx));
        std::vector<std::vector<std::vector<double>>> rat_rep(nq, std::vector<std::vector<double>>(nx));
        for (size_t qi = 0; qi < nq; ++qi) {
            cp1[qi].reserve(sp.n_rep); cp2[qi].reserve(sp.n_rep);
            cm0[qi].reserve(sp.n_rep); cm1[qi].reserve(sp.n_rep); cm2[qi].reserve(sp.n_rep);
        }

        // Load member 0000 for central zero crossings
        LHAGrid g0 = load_lhagrid1(member_path(ldir, sp.name, 0));
        std::vector<MomentSet> m0_list(nq);
        std::vector<std::vector<double>> roots0(nq);
        for (size_t qi = 0; qi < nq; ++qi) {
            m0_list[qi] = compute_moments(g0, sp.qs[qi].Q, sp.qs[qi].side, gl8, true);
            roots0[qi] = find_crossings(g0, sp.qs[qi].Q, sp.qs[qi].side, true);
        }

        for (int r = 1; r <= sp.n_rep; ++r) {
            LHAGrid gr = load_lhagrid1(member_path(ldir, sp.name, r));
            for (size_t qi = 0; qi < nq; ++qi) {
                const auto& qs = sp.qs[qi];
                MomentSet m = compute_moments(gr, qs.Q, qs.side, gl8, true);
                cp1[qi].push_back(m.cp_m1);
                cp2[qi].push_back(m.cp_m2);
                cm0[qi].push_back(m.cm_m0);
                cm1[qi].push_back(m.cm_m1);
                cm2[qi].push_back(m.cm_m2);
                for (size_t xi = 0; xi < nx; ++xi) {
                    double x = x_grid[xi];
                    double xc = gr.xfx(4, x, qs.Q, qs.side);
                    double xcb = gr.xfx(-4, x, qs.Q, qs.side);
                    double cp = xc + xcb, cm = xc - xcb;
                    xcp_rep[qi][xi].push_back(cp);
                    xcm_rep[qi][xi].push_back(cm);
                    rat_rep[qi][xi].push_back(std::abs(cp) > 1e-18 ? (cm / cp) : 0.0);
                }
            }
        }

        out << "      \"" << sp.name << "\": {\n";
        out << "        \"n_replicas\": " << sp.n_rep << ", \"mc_gev\": " << fmt(sp.mc, 4) << ",\n";
        out << "        \"scales\": {\n";
        for (size_t qi = 0; qi < nq; ++qi) {
            const auto& qs = sp.qs[qi];
            Stats s_cp1 = summarize(cp1[qi]);
            Stats s_cp2 = summarize(cp2[qi]);
            Stats s_cm0 = summarize(cm0[qi]);
            Stats s_cm1 = summarize(cm1[qi]);
            Stats s_cm2 = summarize(cm2[qi]);
            if (sp.name == "NNPDF40_nnlo_as_01180_charmasy" && qs.label == "Q1p65") {
                nn_def_m1_med = s_cm1.med;
                nn_def_m1_sig = 0.5 * (s_cm1.hi68 - s_cm1.lo68);
                nn_def_m2_med = s_cm2.med;
                nn_def_m2_sig = 0.5 * (s_cm2.hi68 - s_cm2.lo68);
            }
            if (sp.name == "NNPDF40_nnlo_as_01180_charmasy" && qs.label == "Q1p51_3FNS") {
                nn_def_m1_151_med = s_cm1.med;
                nn_def_m1_151_sig = 0.5 * (s_cm1.hi68 - s_cm1.lo68);
                nn_def_m2_151_med = s_cm2.med;
                nn_def_m2_151_sig = 0.5 * (s_cm2.hi68 - s_cm2.lo68);
            }
            if (sp.name == "NNPDF40_nnlo_as_01180_charmasy_EMC" && qs.label == "Q1p51_3FNS") {
                nn_emc_m1_151_med = s_cm1.med;
                nn_emc_m2_151_med = s_cm2.med;
            }
            if (sp.name == "NNPDF40_nnlo_as_01180_charmasy_LHCbZD" && qs.label == "Q1p65") {
                nn_lhcb_m1_165_med = s_cm1.med;
                nn_lhcb_m2_165_med = s_cm2.med;
            }
            std::vector<double> xcm_med(nx), xcm_lo(nx), xcm_hi(nx), xcm_pull(nx), xcp_med(nx), rat_med(nx);
            double max_pull = -1e9, max_pull_x = 0.0;
            for (size_t xi = 0; xi < nx; ++xi) {
                Stats sc = summarize(xcm_rep[qi][xi]);
                Stats sp_c = summarize(xcp_rep[qi][xi]);
                Stats sr = summarize(rat_rep[qi][xi]);
                xcm_med[xi] = sc.med; xcm_lo[xi] = sc.lo68; xcm_hi[xi] = sc.hi68;
                xcm_pull[xi] = sc.pull_med_sym;
                xcp_med[xi] = sp_c.med; rat_med[xi] = sr.med;
                if (std::abs(sc.pull_med_sym) > max_pull) { max_pull = std::abs(sc.pull_med_sym); max_pull_x = x_grid[xi]; }
            }
            out << "          \"" << qs.label << "\": {\n";
            out << "            \"Q_gev\": " << fmt(qs.Q, 8)
                << ", \"mem0_cm_m0\": " << fmt(m0_list[qi].cm_m0)
                << ", \"mem0_cm_m1\": " << fmt(m0_list[qi].cm_m1)
                << ", \"mem0_cm_m2\": " << fmt(m0_list[qi].cm_m2)
                << ", \"mem0_cp_m1\": " << fmt(m0_list[qi].cp_m1) << ",\n";
            out << "            \"cp_m1\": "; emit_stats(out, s_cp1); out << ",\n";
            out << "            \"cp_m2\": "; emit_stats(out, s_cp2); out << ",\n";
            out << "            \"cm_m0\": "; emit_stats(out, s_cm0); out << ",\n";
            out << "            \"cm_m1\": "; emit_stats(out, s_cm1); out << ",\n";
            out << "            \"cm_m2\": "; emit_stats(out, s_cm2); out << ",\n";
            out << "            \"mem0_zero_crossings\": "; emit_vec(out, roots0[qi], 6);
            out << ", \"max_abs_grid_pull\": " << fmt(max_pull, 6)
                << ", \"max_pull_x\": " << fmt(max_pull_x, 4) << ",\n";
            out << "            \"xcp_med\": "; emit_vec(out, xcp_med, 8); out << ",\n";
            out << "            \"xcm_med\": "; emit_vec(out, xcm_med, 8); out << ",\n";
            out << "            \"xcm_lo68\": "; emit_vec(out, xcm_lo, 8); out << ",\n";
            out << "            \"xcm_hi68\": "; emit_vec(out, xcm_hi, 8); out << ",\n";
            out << "            \"xcm_pull_med68\": "; emit_vec(out, xcm_pull, 5); out << ",\n";
            out << "            \"ratio_cm_cp_med\": "; emit_vec(out, rat_med, 8); out << "\n";
            out << "          }" << (qi + 1 < nq ? ",\n" : "\n");
        }
        out << "        }\n";
        out << "      }" << (si + 1 < nn_sets.size() ? ",\n" : "\n");
    }
    out << "    }\n";
    out << "  },\n";

    // ---- 3. Cross-determination tension summary ----
    double mbmc_sig_d10_m1 = std::abs(ct_mbmc_m1_d10 - ct_mbmc_m1_1265);
    double mbmc_sig_d30_m1 = std::abs(ct_mbmc_m1_d30 - ct_mbmc_m1_1265);
    double mbmc_sig_d10_m2 = std::abs(ct_mbmc_m2_d10 - ct_mbmc_m2_1265);
    double mbmc_sig_d30_m2 = std::abs(ct_mbmc_m2_d30 - ct_mbmc_m2_1265);
    double mbme_sig_d30_m1 = std::abs(ct_mbme_m1_d30 - ct_mbme_m1_1265);
    double mbme_sig_d30_m2 = std::abs(ct_mbme_m2_d30 - ct_mbme_m2_1265);

    auto z_score = [](double a, double sa, double b, double sb) {
        return (a - b) / std::sqrt(sa * sa + sb * sb);
    };
    out << "  \"cross_determination_tension\": {\n";
    out << "    \"nn_charmasy_Q1p65_m1_med\": " << fmt(nn_def_m1_med) << ", \"nn_charmasy_Q1p65_m1_sig68\": " << fmt(nn_def_m1_sig) << ",\n";
    out << "    \"nn_charmasy_Q1p65_m2_med\": " << fmt(nn_def_m2_med) << ", \"nn_charmasy_Q1p65_m2_sig68\": " << fmt(nn_def_m2_sig) << ",\n";
    out << "    \"nn_charmasy_Q1p51_3FNS_m1_med\": " << fmt(nn_def_m1_151_med) << ", \"nn_charmasy_Q1p51_3FNS_m1_sig68\": " << fmt(nn_def_m1_151_sig) << ",\n";
    out << "    \"nn_charmasy_Q1p51_3FNS_m2_med\": " << fmt(nn_def_m2_151_med) << ", \"nn_charmasy_Q1p51_3FNS_m2_sig68\": " << fmt(nn_def_m2_151_sig) << ",\n";
    out << "    \"nn_emc_Q1p51_3FNS_m1_med\": " << fmt(nn_emc_m1_151_med) << ", \"nn_emc_Q1p51_3FNS_m2_med\": " << fmt(nn_emc_m2_151_med) << ",\n";
    out << "    \"nn_lhcbzd_Q1p65_m1_med\": " << fmt(nn_lhcb_m1_165_med) << ", \"nn_lhcbzd_Q1p65_m2_med\": " << fmt(nn_lhcb_m2_165_med) << ",\n";
    out << "    \"ct_mbmc_Q1p265_m1_best\": " << fmt(ct_mbmc_m1_1265) << ", \"ct_mbmc_m1_d10_span\": " << fmt(mbmc_sig_d10_m1) << ", \"ct_mbmc_m1_d30_span\": " << fmt(mbmc_sig_d30_m1) << ",\n";
    out << "    \"ct_mbmc_Q1p265_m2_best\": " << fmt(ct_mbmc_m2_1265) << ", \"ct_mbmc_m2_d10_span\": " << fmt(mbmc_sig_d10_m2) << ", \"ct_mbmc_m2_d30_span\": " << fmt(mbmc_sig_d30_m2) << ",\n";
    out << "    \"ct_mbme_Q1p265_m1_best\": " << fmt(ct_mbme_m1_1265) << ", \"ct_mbme_m1_d10_span\": " << fmt(std::abs(ct_mbme_m1_d10 - ct_mbme_m1_1265)) << ", \"ct_mbme_m1_d30_span\": " << fmt(mbme_sig_d30_m1) << ",\n";
    out << "    \"ct_mbme_Q1p265_m2_best\": " << fmt(ct_mbme_m2_1265) << ", \"ct_mbme_m2_d10_span\": " << fmt(std::abs(ct_mbme_m2_d10 - ct_mbme_m2_1265)) << ", \"ct_mbme_m2_d30_span\": " << fmt(mbme_sig_d30_m2) << ",\n";
    out << "    \"z_NNPDF1p65_vs_MBMC_d10_m1\": " << fmt(z_score(nn_def_m1_med, nn_def_m1_sig, ct_mbmc_m1_1265, mbmc_sig_d10_m1), 6) << ",\n";
    out << "    \"z_NNPDF1p65_vs_MBMC_d30_m1\": " << fmt(z_score(nn_def_m1_med, nn_def_m1_sig, ct_mbmc_m1_1265, mbmc_sig_d30_m1), 6) << ",\n";
    out << "    \"z_NNPDF1p65_vs_MBMC_d10_m2\": " << fmt(z_score(nn_def_m2_med, nn_def_m2_sig, ct_mbmc_m2_1265, mbmc_sig_d10_m2), 6) << ",\n";
    out << "    \"z_NNPDF1p65_vs_MBMC_d30_m2\": " << fmt(z_score(nn_def_m2_med, nn_def_m2_sig, ct_mbmc_m2_1265, mbmc_sig_d30_m2), 6) << ",\n";
    out << "    \"z_NNPDF1p51_vs_MBME_d30_m1\": " << fmt(z_score(nn_def_m1_151_med, nn_def_m1_151_sig, ct_mbme_m1_1265, mbme_sig_d30_m1), 6) << ",\n";
    out << "    \"z_NNPDF1p51_vs_MBME_d30_m2\": " << fmt(z_score(nn_def_m2_151_med, nn_def_m2_151_sig, ct_mbme_m2_1265, mbme_sig_d30_m2), 6) << "\n";
    out << "  }\n";
    out << "}\n";
    std::cout << "LHAPDF_EXTRACTED_OK out=" << out_path << "\n";
    return 0;
}
