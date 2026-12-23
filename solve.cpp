// PC-000126: Global topology of comoving space
// Matched-circle search and look-elsewhere-calibrated null/signal Monte Carlo
// for a flat cubic 3-torus (T^3) vs. simply connected FLRW universe.
//
// Physics:
//   - Synthesizes simply connected Gaussian CMB skies (H0) from a realistic
//     Lambda-CDM-like angular power spectrum C_l + white half-ring noise N_l.
//   - Synthesizes multiply connected flat cubic 3-torus (T^3) skies (H1) of
//     side length L = 2 * R_* * cos(alpha) directly from discrete 3D Fourier
//     modes k = (2*pi/L) * n, producing exact phase-aligned back-to-back
//     matched circles of opening angle alpha, plus optional non-matched
//     Doppler/ISW contamination and white half-ring noise, randomly rotated
//     in SO(3).
//   - Applies a UT78-like Galactic plane + point-source sky mask (f_sky ~ 0.78).
//   - Evaluates the Cornish-Spergel-Starkman (1998) joint 3-pair matched-circle
//     statistic S_joint(g) across a dense hemisphere Fibonacci x roll SO(3) grid.
//   - Outputs calibrated null/signal distributions, false-alarm probabilities,
//     detection power, and orientation-recovery accuracy to JSON.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

static constexpr double PI = 3.14159265358979323846;

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
    double dot(const Vec3& o) const { return x * o.x + y * o.y + z * o.z; }
    Vec3 cross(const Vec3& o) const {
        return {y * o.z - z * o.y, z * o.x - x * o.z, x * o.y - y * o.x};
    }
    double norm() const { return std::sqrt(x * x + y * y + z * z); }
    Vec3 normalized() const {
        double n = norm();
        return n > 0 ? Vec3{x / n, y / n, z / n} : Vec3{0, 0, 1};
    }
};

struct Config {
    int task_id = 0;
    int num_tasks = 1;
    int n_lat = 180;
    int n_lon = 360;
    int lmax = 96;
    int n_kmax = 8;           // max integer |n| for T^3 3D Fourier lattice
    int n_axis = 512;         // Fibonacci directions on upper hemisphere
    int n_roll = 16;          // roll angles in [0, pi/2)
    int n_phi = 192;          // sample points per circle
    int n_sim_h0 = 64;        // null realizations per task
    int n_sim_h1 = 64;        // T^3 signal realizations per task
    double alpha_deg = 25.0;  // circle opening angle (deg)
    double gal_cut_deg = 15.0;// Galactic plane cut |b| < gal_cut_deg
    double noise_frac = 0.25; // white noise std relative to CMB RMS
    double non_sw_frac = 0.35;// fraction of variance from non-matched Doppler/ISW
    double min_unmask = 0.25; // minimum unmasked pair fraction per circle
    uint64_t seed = 126000;
    std::string out_path = "results.json";
};

// Realistic flat Lambda-CDM-like D_l = l(l+1) C_l / (2 pi) in muK^2
static double cmb_cl(int l) {
    if (l < 2) return 0.0;
    double dl = 1000.0;
    double peak1 = 4800.0 * std::exp(-std::pow((l - 220.0) / 75.0, 2));
    double peak2 = 1600.0 * std::exp(-std::pow((l - 540.0) / 90.0, 2));
    double damp = std::exp(-std::pow(l / 700.0, 1.8));
    double total_dl = (dl + peak1 + peak2) * damp;
    return 2.0 * PI * total_dl / (double(l) * double(l + 1));
}

// Compute orthonormal triad from axis direction e1 and roll angle psi
static void build_triad(const Vec3& e1, double psi, Vec3& e2, Vec3& e3) {
    Vec3 ref = (std::abs(e1.z) < 0.9) ? Vec3{0, 0, 1} : Vec3{1, 0, 0};
    Vec3 u0 = ref.cross(e1).normalized();
    Vec3 v0 = e1.cross(u0).normalized();
    double c = std::cos(psi), s = std::sin(psi);
    e2 = (u0 * c + v0 * s).normalized();
    e3 = e1.cross(e2).normalized();
}

// Fibonacci hemisphere points (z >= 0)
static std::vector<Vec3> fibonacci_hemisphere(int n) {
    std::vector<Vec3> pts;
    pts.reserve(n);
    const double golden = PI * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < n; ++i) {
        double z = (i + 0.5) / double(n); // in (0, 1)
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        double theta = golden * i;
        pts.push_back({r * std::cos(theta), r * std::sin(theta), z});
    }
    return pts;
}

// Build UT78-like mask: Galactic plane cut + deterministic synthetic point sources
static std::vector<uint8_t> build_mask(int n_lat, int n_lon, double gal_cut_deg, double& f_sky) {
    std::vector<uint8_t> mask(n_lat * n_lon, 1);
    double sin_cut = std::sin(gal_cut_deg * PI / 180.0);

    // Deterministic point-source mask holes (~250 small discs covering a few percent)
    std::mt19937_64 rng(78126000ULL);
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    std::uniform_real_distribution<double> urad(0.02, 0.06); // ~1.1 to 3.4 deg
    struct Hole { Vec3 c; double cos_r; };
    std::vector<Hole> holes;
    for (int i = 0; i < 180; ++i) {
        double z = 2.0 * u01(rng) - 1.0;
        double phi = 2.0 * PI * u01(rng);
        double r = std::sqrt(std::max(0.0, 1.0 - z * z));
        holes.push_back({{r * std::cos(phi), r * std::sin(phi), z}, std::cos(urad(rng))});
    }

    double w_sum = 0.0, w_keep = 0.0;
    for (int il = 0; il < n_lat; ++il) {
        double theta = (il + 0.5) * PI / double(n_lat); // 0=north pole, pi=south pole
        double st = std::sin(theta), ct = std::cos(theta);
        for (int ip = 0; ip < n_lon; ++ip) {
            double phi = (ip + 0.5) * 2.0 * PI / double(n_lon);
            Vec3 v{st * std::cos(phi), st * std::sin(phi), ct};
            uint8_t keep = 1;
            if (std::abs(ct) < sin_cut) {
                keep = 0;
            } else {
                for (const auto& h : holes) {
                    if (v.dot(h.c) > h.cos_r) {
                        keep = 0;
                        break;
                    }
                }
            }
            mask[il * n_lon + ip] = keep;
            w_sum += st;
            if (keep) w_keep += st;
        }
    }
    f_sky = w_keep / std::max(1e-12, w_sum);
    return mask;
}

// Fast lookup of equirectangular grid index for unit direction v
static inline int dir_to_pix(const Vec3& v, int n_lat, int n_lon) {
    double cz = std::clamp(v.z, -1.0, 1.0);
    double theta = std::acos(cz);
    double phi = std::atan2(v.y, v.x);
    if (phi < 0.0) phi += 2.0 * PI;
    int il = std::clamp(int(theta * (n_lat / PI)), 0, n_lat - 1);
    int ip = std::clamp(int(phi * (n_lon / (2.0 * PI))), 0, n_lon - 1);
    return il * n_lon + ip;
}

// Precompute normalized associated Legendre polynomials P_lm(cos theta) for all latitudes
// Layout: plm[m] is a table for a given theta (computed on the fly per thread to save RAM)
// Synthesize isotropic Gaussian CMB map from C_l using exact upward P_lm recurrence
static void synthesize_gaussian_sky(
    const Config& cfg,
    const std::vector<double>& cl,
    const std::vector<double>& cos_t,
    const std::vector<double>& sin_t,
    const std::vector<double>& cos_mp,
    const std::vector<double>& sin_mp,
    std::mt19937_64& rng,
    std::vector<float>& map
) {
    const int n_lat = cfg.n_lat;
    const int n_lon = cfg.n_lon;
    const int lmax = cfg.lmax;
    std::normal_distribution<double> gauss(0.0, 1.0);

    // Draw a_lm
    std::vector<double> alm_re((lmax + 1) * (lmax + 1), 0.0);
    std::vector<double> alm_im((lmax + 1) * (lmax + 1), 0.0);
    auto idx = [lmax](int l, int m) { return l * (lmax + 1) + m; };
    for (int l = 2; l <= lmax; ++l) {
        double s = std::sqrt(cl[l]);
        alm_re[idx(l, 0)] = gauss(rng) * s;
        double s2 = std::sqrt(0.5 * cl[l]);
        for (int m = 1; m <= l; ++m) {
            alm_re[idx(l, m)] = gauss(rng) * s2;
            alm_im[idx(l, m)] = gauss(rng) * s2;
        }
    }

    // F_m(theta) = sum_{l=m}^{lmax} a_lm Y_lm(theta, 0)
    // Using orthonormal spherical harmonics Y_lm(theta, 0) = sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!) P_l^m(cos theta)
    map.assign(n_lat * n_lon, 0.0f);
    std::vector<double> fm_re(lmax + 1), fm_im(lmax + 1);
    const double inv_sqrt_4pi = 1.0 / std::sqrt(4.0 * PI);

    for (int il = 0; il < n_lat; ++il) {
        double x = cos_t[il];
        double s = sin_t[il];
        std::fill(fm_re.begin(), fm_re.end(), 0.0);
        std::fill(fm_im.begin(), fm_im.end(), 0.0);

        // Sectoral recurrence: Y_mm(x)
        double pmm = inv_sqrt_4pi;
        for (int m = 0; m <= lmax; ++m) {
            if (m > 0) {
                pmm *= -s * std::sqrt(double(2 * m + 1) / double(2 * m));
            }
            double p_prev2 = 0.0;
            double p_prev1 = pmm;
            // l = m
            fm_re[m] += alm_re[idx(m, m)] * pmm;
            fm_im[m] += alm_im[idx(m, m)] * pmm;
            if (m + 1 <= lmax) {
                double p_l = x * std::sqrt(double(2 * m + 3)) * pmm;
                fm_re[m] += alm_re[idx(m + 1, m)] * p_l;
                fm_im[m] += alm_im[idx(m + 1, m)] * p_l;
                p_prev2 = pmm;
                p_prev1 = p_l;
                for (int l = m + 2; l <= lmax; ++l) {
                    double a = std::sqrt(double((2 * l + 1) * (2 * l - 1)) / double((l - m) * (l + m)));
                    double b = std::sqrt(double((2 * l + 1) * (l - 1 - m) * (l - 1 + m)) / double((2 * l - 3) * (l - m) * (l + m)));
                    double pl = a * x * p_prev1 - b * p_prev2;
                    fm_re[m] += alm_re[idx(l, m)] * pl;
                    fm_im[m] += alm_im[idx(l, m)] * pl;
                    p_prev2 = p_prev1;
                    p_prev1 = pl;
                }
            }
        }

        // Sum over m for all longitudes
        for (int ip = 0; ip < n_lon; ++ip) {
            double val = fm_re[0];
            for (int m = 1; m <= lmax; ++m) {
                double cm = cos_mp[m * n_lon + ip];
                double sm = sin_mp[m * n_lon + ip];
                val += 2.0 * (fm_re[m] * cm - fm_im[m] * sm);
            }
            map[il * n_lon + ip] = static_cast<float>(val);
        }
    }
}

// Compute random rotation matrix R in SO(3) via Shoemake's uniform quaternion method
static void random_rotation(std::mt19937_64& rng, double R[3][3]) {
    std::uniform_real_distribution<double> u01(0.0, 1.0);
    double u1 = u01(rng), u2 = 2.0 * PI * u01(rng), u3 = 2.0 * PI * u01(rng);
    double q0 = std::sqrt(1.0 - u1) * std::sin(u2);
    double q1 = std::sqrt(1.0 - u1) * std::cos(u2);
    double q2 = std::sqrt(u1) * std::sin(u3);
    double q3 = std::sqrt(u1) * std::cos(u3);

    R[0][0] = 1 - 2 * (q2 * q2 + q3 * q3);
    R[0][1] = 2 * (q1 * q2 - q0 * q3);
    R[0][2] = 2 * (q1 * q3 + q0 * q2);
    R[1][0] = 2 * (q1 * q2 + q0 * q3);
    R[1][1] = 1 - 2 * (q1 * q1 + q3 * q3);
    R[1][2] = 2 * (q2 * q3 - q0 * q1);
    R[2][0] = 2 * (q1 * q3 - q0 * q2);
    R[2][1] = 2 * (q2 * q3 + q0 * q1);
    R[2][2] = 1 - 2 * (q1 * q1 + q2 * q2);
}

struct Mode3D {
    int nx, ny, nz;
    double kx, ky, kz;
    double amp_re, amp_im;
};

// Synthesize exact flat cubic 3-torus (T^3) sky of side L = 2 * R_* * cos(alpha)
// using discrete 3D Fourier modes k = (2*pi/L) * n, rotated by R_true.
// Returns unit vectors of the rotated principal axes e_true[3].
static void synthesize_torus_sky(
    const Config& cfg,
    const std::vector<double>& cos_t,
    const std::vector<double>& sin_t,
    const std::vector<double>& cos_p,
    const std::vector<double>& sin_p,
    std::mt19937_64& rng,
    std::vector<float>& map,
    Vec3 e_true[3]
) {
    double alpha = cfg.alpha_deg * PI / 180.0;
    double L_over_R = 2.0 * std::cos(alpha);
    double dk = 2.0 * PI / L_over_R; // dimensionless k * R_* spacing
    int nm = cfg.n_kmax;

    std::normal_distribution<double> gauss(0.0, 1.0);
    std::vector<Mode3D> modes;
    modes.reserve((2 * nm + 1) * (2 * nm + 1) * (nm + 1));

    // Half-space lattice (to enforce real field via conjugate symmetry)
    for (int nx = -nm; nx <= nm; ++nx) {
        for (int ny = -nm; ny <= nm; ++ny) {
            for (int nz = 0; nz <= nm; ++nz) {
                if (nz == 0 && ny < 0) continue;
                if (nz == 0 && ny == 0 && nx <= 0) continue;
                int n2 = nx * nx + ny * ny + nz * nz;
                if (n2 == 0 || n2 > nm * nm) continue;
                double n_norm = std::sqrt(double(n2));
                double k = dk * n_norm;
                // Scale-invariant-like Sachs-Wolfe amplitude with smooth UV damping
                double sigma = std::pow(k, -1.5) * std::exp(-0.5 * std::pow(n_norm / (0.65 * nm), 2));
                modes.push_back({nx, ny, nz, dk * nx, dk * ny, dk * nz,
                                 gauss(rng) * sigma, gauss(rng) * sigma});
            }
        }
    }

    double R[3][3];
    random_rotation(rng, R);
    e_true[0] = Vec3{R[0][0], R[1][0], R[2][0]}.normalized();
    e_true[1] = Vec3{R[0][1], R[1][1], R[2][1]}.normalized();
    e_true[2] = Vec3{R[0][2], R[1][2], R[2][2]}.normalized();

    const int n_lat = cfg.n_lat;
    const int n_lon = cfg.n_lon;
    map.assign(n_lat * n_lon, 0.0f);

    for (int il = 0; il < n_lat; ++il) {
        double st = sin_t[il], ct = cos_t[il];
        for (int ip = 0; ip < n_lon; ++ip) {
            double gx = st * cos_p[ip];
            double gy = st * sin_p[ip];
            double gz = ct;
            // Transform Galactic direction into torus principal frame: p = R^T * g
            double px = R[0][0] * gx + R[1][0] * gy + R[2][0] * gz;
            double py = R[0][1] * gx + R[1][1] * gy + R[2][1] * gz;
            double pz = R[0][2] * gx + R[1][2] * gy + R[2][2] * gz;
            double val = 0.0;
            for (const auto& m : modes) {
                double phase = m.kx * px + m.ky * py + m.kz * pz;
                val += 2.0 * (m.amp_re * std::cos(phase) - m.amp_im * std::sin(phase));
            }
            map[il * n_lon + ip] = static_cast<float>(val);
        }
    }
}

static void normalize_map(std::vector<float>& map) {
    double sum = 0.0, sum2 = 0.0;
    size_t n = map.size();
    for (float v : map) {
        sum += v;
        sum2 += double(v) * double(v);
    }
    double mean = sum / double(n);
    double var = std::max(1e-20, sum2 / double(n) - mean * mean);
    double inv_std = 1.0 / std::sqrt(var);
    for (float& v : map) v = static_cast<float>((v - mean) * inv_std);
}

static void add_noise(std::vector<float>& map, double noise_std, std::mt19937_64& rng) {
    if (noise_std <= 0.0) return;
    std::normal_distribution<double> gauss(0.0, noise_std);
    for (float& v : map) v += static_cast<float>(gauss(rng));
}

// Compute minimum rotation angle (degrees) between detected triad and true triad
// modulo the 24 proper rotations of the cubic symmetry group O.
static double cubic_orientation_error_deg(const Vec3 det[3], const Vec3 truth[3]) {
    double max_trace = -3.0;
    // All 6 permutations x 4 proper sign combinations = 24 elements of O
    static const int perms[6][3] = {
        {0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}
    };
    static const int sgn_parity[6] = {1, -1, -1, 1, 1, -1};
    for (int p = 0; p < 6; ++p) {
        for (int s0 = -1; s0 <= 1; s0 += 2) {
            for (int s1 = -1; s1 <= 1; s1 += 2) {
                int s2 = sgn_parity[p] * s0 * s1;
                int s[3] = {s0, s1, s2};
                double tr = 0.0;
                for (int i = 0; i < 3; ++i) {
                    tr += s[i] * det[i].dot(truth[perms[p][i]]);
                }
                if (tr > max_trace) max_trace = tr;
            }
        }
    }
    double cos_ang = std::clamp(0.5 * (max_trace - 1.0), -1.0, 1.0);
    return std::acos(cos_ang) * 180.0 / PI;
}

// Precomputed SO(3) orientation triad
struct Orientation {
    Vec3 e[3];
    bool eligible = false;
    // For each axis a in {0,1,2}, store pairs of pixel indices (p1, p2) that are unmasked
    std::vector<int> p1[3];
    std::vector<int> p2[3];
};

static double eval_orientation(const Orientation& ori, const std::vector<float>& map) {
    double s_sum = 0.0;
    for (int a = 0; a < 3; ++a) {
        const auto& a1 = ori.p1[a];
        const auto& a2 = ori.p2[a];
        size_t n = a1.size();
        double num = 0.0, den = 0.0;
        for (size_t j = 0; j < n; ++j) {
            double t1 = map[a1[j]];
            double t2 = map[a2[j]];
            num += t1 * t2;
            den += t1 * t1 + t2 * t2;
        }
        s_sum += (den > 1e-20) ? (2.0 * num / den) : 0.0;
    }
    return s_sum / 3.0;
}

static double percentile(std::vector<double> v, double p) {
    if (v.empty()) return 0.0;
    std::sort(v.begin(), v.end());
    double idx = p * double(v.size() - 1);
    size_t lo = static_cast<size_t>(std::floor(idx));
    size_t hi = std::min(v.size() - 1, lo + 1);
    double frac = idx - double(lo);
    return v[lo] * (1.0 - frac) + v[hi] * frac;
}

static void stats_summary(const std::vector<double>& v, double& mean, double& sd, double& mn, double& mx) {
    mean = sd = mn = mx = 0.0;
    if (v.empty()) return;
    mn = mx = v[0];
    double s = 0.0;
    for (double x : v) {
        s += x;
        mn = std::min(mn, x);
        mx = std::max(mx, x);
    }
    mean = s / double(v.size());
    double s2 = 0.0;
    for (double x : v) s2 += (x - mean) * (x - mean);
    sd = std::sqrt(s2 / std::max(1.0, double(v.size() - 1)));
}

static Config parse_args(int argc, char** argv) {
    Config c;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto next_i = [&]() { return std::stoi(argv[++i]); };
        auto next_d = [&]() { return std::stod(argv[++i]); };
        if (a == "--task-id") c.task_id = next_i();
        else if (a == "--num-tasks") c.num_tasks = next_i();
        else if (a == "--n-lat") c.n_lat = next_i();
        else if (a == "--n-lon") c.n_lon = next_i();
        else if (a == "--lmax") c.lmax = next_i();
        else if (a == "--n-kmax") c.n_kmax = next_i();
        else if (a == "--n-axis") c.n_axis = next_i();
        else if (a == "--n-roll") c.n_roll = next_i();
        else if (a == "--n-phi") c.n_phi = next_i();
        else if (a == "--n-sim-h0") c.n_sim_h0 = next_i();
        else if (a == "--n-sim-h1") c.n_sim_h1 = next_i();
        else if (a == "--alpha-deg") c.alpha_deg = next_d();
        else if (a == "--gal-cut-deg") c.gal_cut_deg = next_d();
        else if (a == "--noise-frac") c.noise_frac = next_d();
        else if (a == "--non-sw-frac") c.non_sw_frac = next_d();
        else if (a == "--min-unmask") c.min_unmask = next_d();
        else if (a == "--seed") c.seed = std::stoull(argv[++i]);
        else if (a == "--out") c.out_path = argv[++i];
    }
    return c;
}

int main(int argc, char** argv) {
    auto t0 = std::chrono::steady_clock::now();
    Config cfg = parse_args(argc, argv);

    int n_threads = 1;
#ifdef _OPENMP
    n_threads = omp_get_max_threads();
#endif

    // Precompute latitude/longitude trig tables
    std::vector<double> cos_t(cfg.n_lat), sin_t(cfg.n_lat);
    std::vector<double> cos_p(cfg.n_lon), sin_p(cfg.n_lon);
    std::vector<double> cos_mp((cfg.lmax + 1) * cfg.n_lon);
    std::vector<double> sin_mp((cfg.lmax + 1) * cfg.n_lon);
    for (int il = 0; il < cfg.n_lat; ++il) {
        double th = (il + 0.5) * PI / double(cfg.n_lat);
        cos_t[il] = std::cos(th);
        sin_t[il] = std::sin(th);
    }
    for (int ip = 0; ip < cfg.n_lon; ++ip) {
        double ph = (ip + 0.5) * 2.0 * PI / double(cfg.n_lon);
        cos_p[ip] = std::cos(ph);
        sin_p[ip] = std::sin(ph);
        for (int m = 0; m <= cfg.lmax; ++m) {
            cos_mp[m * cfg.n_lon + ip] = std::cos(m * ph);
            sin_mp[m * cfg.n_lon + ip] = std::sin(m * ph);
        }
    }

    // Power spectrum
    std::vector<double> cl(cfg.lmax + 1, 0.0);
    for (int l = 2; l <= cfg.lmax; ++l) cl[l] = cmb_cl(l);

    // Mask
    double f_sky = 1.0;
    std::vector<uint8_t> mask = build_mask(cfg.n_lat, cfg.n_lon, cfg.gal_cut_deg, f_sky);

    // Precompute SO(3) grid and unmasked circle pixel pairs
    const double alpha = cfg.alpha_deg * PI / 180.0;
    const double ca = std::cos(alpha), sa = std::sin(alpha);
    std::vector<double> cphi(cfg.n_phi), sphi(cfg.n_phi);
    for (int j = 0; j < cfg.n_phi; ++j) {
        double ph = 2.0 * PI * j / double(cfg.n_phi);
        cphi[j] = std::cos(ph);
        sphi[j] = std::sin(ph);
    }

    auto axes = fibonacci_hemisphere(cfg.n_axis);
    std::vector<Orientation> grid;
    grid.reserve(cfg.n_axis * cfg.n_roll);
    int n_eligible = 0;
    const int min_pts = static_cast<int>(std::ceil(cfg.min_unmask * cfg.n_phi));

    for (int ia = 0; ia < cfg.n_axis; ++ia) {
        for (int ir = 0; ir < cfg.n_roll; ++ir) {
            double psi = (0.5 * PI) * (double(ir) / double(cfg.n_roll));
            Orientation ori;
            ori.e[0] = axes[ia];
            build_triad(ori.e[0], psi, ori.e[1], ori.e[2]);
            bool ok = true;
            for (int a = 0; a < 3; ++a) {
                Vec3 ea = ori.e[a];
                Vec3 u = ori.e[(a + 1) % 3];
                Vec3 v = ori.e[(a + 2) % 3];
                ori.p1[a].reserve(cfg.n_phi);
                ori.p2[a].reserve(cfg.n_phi);
                for (int j = 0; j < cfg.n_phi; ++j) {
                    Vec3 radial = (u * cphi[j] + v * sphi[j]) * sa;
                    Vec3 p1 = (ea * ca + radial);
                    Vec3 p2 = (ea * (-ca) + radial);
                    int i1 = dir_to_pix(p1, cfg.n_lat, cfg.n_lon);
                    int i2 = dir_to_pix(p2, cfg.n_lat, cfg.n_lon);
                    if (mask[i1] && mask[i2]) {
                        ori.p1[a].push_back(i1);
                        ori.p2[a].push_back(i2);
                    }
                }
                if (int(ori.p1[a].size()) < min_pts) {
                    ok = false;
                    break;
                }
            }
            ori.eligible = ok;
            if (ok) {
                grid.push_back(std::move(ori));
                ++n_eligible;
            }
        }
    }

    auto t_grid = std::chrono::steady_clock::now();

    // Run H0 (simply connected Gaussian) Monte Carlo ensemble
    std::vector<double> h0_smax(cfg.n_sim_h0, 0.0);
    std::vector<double> h0_smean(cfg.n_sim_h0, 0.0);
    for (int s = 0; s < cfg.n_sim_h0; ++s) {
        std::mt19937_64 rng(cfg.seed + 100000ULL * uint64_t(cfg.task_id) + uint64_t(s));
        std::vector<float> map;
        synthesize_gaussian_sky(cfg, cl, cos_t, sin_t, cos_mp, sin_mp, rng, map);
        normalize_map(map);
        add_noise(map, cfg.noise_frac, rng);

        double best = -1e9;
        double sum = 0.0;
        #pragma omp parallel for reduction(max:best) reduction(+:sum) schedule(static)
        for (int g = 0; g < n_eligible; ++g) {
            double val = eval_orientation(grid[g], map);
            if (val > best) best = val;
            sum += val;
        }
        h0_smax[s] = best;
        h0_smean[s] = sum / std::max(1, n_eligible);
    }

    // Run H1 (cubic 3-torus T^3) Monte Carlo ensemble
    std::vector<double> h1_smax(cfg.n_sim_h1, 0.0);
    std::vector<double> h1_sbest_err_deg(cfg.n_sim_h1, 0.0);
    double w_sw = std::sqrt(std::max(0.0, 1.0 - cfg.non_sw_frac));
    double w_ns = std::sqrt(std::max(0.0, cfg.non_sw_frac));

    for (int s = 0; s < cfg.n_sim_h1; ++s) {
        std::mt19937_64 rng(cfg.seed + 5000000ULL + 100000ULL * uint64_t(cfg.task_id) + uint64_t(s));
        std::vector<float> t3_map, bg_map;
        Vec3 e_true[3];
        synthesize_torus_sky(cfg, cos_t, sin_t, cos_p, sin_p, rng, t3_map, e_true);
        normalize_map(t3_map);
        if (w_ns > 0.0) {
            synthesize_gaussian_sky(cfg, cl, cos_t, sin_t, cos_mp, sin_mp, rng, bg_map);
            normalize_map(bg_map);
            for (size_t i = 0; i < t3_map.size(); ++i) {
                t3_map[i] = static_cast<float>(w_sw * t3_map[i] + w_ns * bg_map[i]);
            }
        }
        add_noise(t3_map, cfg.noise_frac, rng);

        double best = -1e9;
        int best_g = 0;
        #pragma omp parallel
        {
            double lbest = -1e9;
            int lg = 0;
            #pragma omp for schedule(static)
            for (int g = 0; g < n_eligible; ++g) {
                double val = eval_orientation(grid[g], t3_map);
                if (val > lbest) {
                    lbest = val;
                    lg = g;
                }
            }
            #pragma omp critical
            {
                if (lbest > best) {
                    best = lbest;
                    best_g = lg;
                }
            }
        }
        h1_smax[s] = best;
        h1_sbest_err_deg[s] = cubic_orientation_error_deg(grid[best_g].e, e_true);
    }

    auto t1 = std::chrono::steady_clock::now();
    double wall_s = std::chrono::duration<double>(t1 - t0).count();
    double grid_s = std::chrono::duration<double>(t_grid - t0).count();

    // Summary statistics
    double h0_mean, h0_sd, h0_min, h0_max;
    double h1_mean, h1_sd, h1_min, h1_max;
    double err_mean, err_sd, err_min, err_max;
    stats_summary(h0_smax, h0_mean, h0_sd, h0_min, h0_max);
    stats_summary(h1_smax, h1_mean, h1_sd, h1_min, h1_max);
    stats_summary(h1_sbest_err_deg, err_mean, err_sd, err_min, err_max);

    double thr_95 = percentile(h0_smax, 0.95);
    double thr_99 = percentile(h0_smax, 0.99);
    int det95 = 0, det99 = 0;
    for (double x : h1_smax) {
        if (x > thr_95) ++det95;
        if (x > thr_99) ++det99;
    }
    double power_95 = double(det95) / std::max(1, cfg.n_sim_h1);
    double power_99 = double(det99) / std::max(1, cfg.n_sim_h1);

    // Detection within 5 deg of true cubic orientation
    int rec5 = 0;
    for (double e : h1_sbest_err_deg) {
        if (e < 5.0) ++rec5;
    }
    double rec5_frac = double(rec5) / std::max(1, cfg.n_sim_h1);

    // Total orientation evaluations performed
    double total_evals = double(cfg.n_sim_h0 + cfg.n_sim_h1) * double(n_eligible);
    double evals_per_sec = total_evals / std::max(1e-6, wall_s - grid_s);

    // Write structured JSON
    std::ofstream out(cfg.out_path);
    out << std::setprecision(10);
    out << "{\n";
    out << "  \"problem\": \"PC-000126\",\n";
    out << "  \"task_id\": " << cfg.task_id << ",\n";
    out << "  \"num_tasks\": " << cfg.num_tasks << ",\n";
    out << "  \"omp_threads\": " << n_threads << ",\n";
    out << "  \"params\": {\n";
    out << "    \"alpha_deg\": " << cfg.alpha_deg << ",\n";
    out << "    \"L_over_2Rstar\": " << std::cos(alpha) << ",\n";
    out << "    \"gal_cut_deg\": " << cfg.gal_cut_deg << ",\n";
    out << "    \"f_sky\": " << f_sky << ",\n";
    out << "    \"noise_frac\": " << cfg.noise_frac << ",\n";
    out << "    \"non_sw_frac\": " << cfg.non_sw_frac << ",\n";
    out << "    \"n_lat\": " << cfg.n_lat << ",\n";
    out << "    \"n_lon\": " << cfg.n_lon << ",\n";
    out << "    \"lmax\": " << cfg.lmax << ",\n";
    out << "    \"n_kmax\": " << cfg.n_kmax << ",\n";
    out << "    \"n_axis\": " << cfg.n_axis << ",\n";
    out << "    \"n_roll\": " << cfg.n_roll << ",\n";
    out << "    \"n_phi\": " << cfg.n_phi << ",\n";
    out << "    \"n_grid_total\": " << (cfg.n_axis * cfg.n_roll) << ",\n";
    out << "    \"n_grid_eligible\": " << n_eligible << ",\n";
    out << "    \"n_sim_h0\": " << cfg.n_sim_h0 << ",\n";
    out << "    \"n_sim_h1\": " << cfg.n_sim_h1 << ",\n";
    out << "    \"seed\": " << cfg.seed << "\n";
    out << "  },\n";
    out << "  \"h0_null\": {\n";
    out << "    \"mean_smax\": " << h0_mean << ",\n";
    out << "    \"std_smax\": " << h0_sd << ",\n";
    out << "    \"min_smax\": " << h0_min << ",\n";
    out << "    \"max_smax\": " << h0_max << ",\n";
    out << "    \"p50\": " << percentile(h0_smax, 0.50) << ",\n";
    out << "    \"p90\": " << percentile(h0_smax, 0.90) << ",\n";
    out << "    \"p95\": " << thr_95 << ",\n";
    out << "    \"p99\": " << thr_99 << ",\n";
    out << "    \"smax_samples\": [";
    for (size_t i = 0; i < h0_smax.size(); ++i) {
        if (i) out << ",";
        out << h0_smax[i];
    }
    out << "]\n  },\n";
    out << "  \"h1_torus\": {\n";
    out << "    \"mean_smax\": " << h1_mean << ",\n";
    out << "    \"std_smax\": " << h1_sd << ",\n";
    out << "    \"min_smax\": " << h1_min << ",\n";
    out << "    \"max_smax\": " << h1_max << ",\n";
    out << "    \"p50\": " << percentile(h1_smax, 0.50) << ",\n";
    out << "    \"p05\": " << percentile(h1_smax, 0.05) << ",\n";
    out << "    \"power_at_fap_0p05\": " << power_95 << ",\n";
    out << "    \"power_at_fap_0p01\": " << power_99 << ",\n";
    out << "    \"mean_orient_err_deg\": " << err_mean << ",\n";
    out << "    \"std_orient_err_deg\": " << err_sd << ",\n";
    out << "    \"median_orient_err_deg\": " << percentile(h1_sbest_err_deg, 0.50) << ",\n";
    out << "    \"frac_recovered_5deg\": " << rec5_frac << ",\n";
    out << "    \"smax_samples\": [";
    for (size_t i = 0; i < h1_smax.size(); ++i) {
        if (i) out << ",";
        out << h1_smax[i];
    }
    out << "],\n";
    out << "    \"orient_err_deg_samples\": [";
    for (size_t i = 0; i < h1_sbest_err_deg.size(); ++i) {
        if (i) out << ",";
        out << h1_sbest_err_deg[i];
    }
    out << "]\n  },\n";
    out << "  \"timing\": {\n";
    out << "    \"grid_build_s\": " << grid_s << ",\n";
    out << "    \"wall_s\": " << wall_s << ",\n";
    out << "    \"total_orientation_evals\": " << total_evals << ",\n";
    out << "    \"evals_per_sec\": " << evals_per_sec << "\n";
    out << "  }\n";
    out << "}\n";
    out.close();

    std::cout << "PC-126 task " << cfg.task_id
              << " done in " << wall_s << "s"
              << " | eligible=" << n_eligible
              << " | H0 Smax=" << h0_mean << "+/-" << h0_sd
              << " | H1 Smax=" << h1_mean << "+/-" << h1_sd
              << " | power@0.05=" << power_95
              << " | rec<5deg=" << rec5_frac << "\n";
    return 0;
}
