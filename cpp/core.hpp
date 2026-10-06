#pragma once
// Grid interpolation and pair evaluation, adapted from the research evaluator.
// Numerical formulas are preserved; the public wrapper validates input domains.
#include <stdexcept>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>
#include <chrono>
#include <charconv>
#include <cstdlib>
#ifdef _OPENMP
#include <omp.h>
#endif

using std::size_t;
static const double KCAL = 627.5095;
static const double DEG = M_PI / 180.0;

// ---------------------------------------------------------------- binary reader ----
struct Reader {
    std::vector<char> buf; size_t pos = 0;
    explicit Reader(const std::string& path) {
        std::ifstream f(path, std::ios::binary);
        if (!f) throw std::runtime_error("Cannot open model: " + path);
        buf.assign(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
    }
    void need(size_t n) { if(n > buf.size()-pos) throw std::runtime_error("Truncated model"); }
    int32_t i32() { need(4); int32_t v; memcpy(&v, buf.data()+pos, 4); pos += 4; return v; }
    double f64() { need(8); double v; memcpy(&v, buf.data()+pos, 8); pos += 8; return v; }
    // length-prefixed f64 array, C order; fills `shape`
    std::vector<double> arr(std::vector<int>& shape) {
        int nd = i32(); if(nd < 1 || nd > 5) throw std::runtime_error("Invalid array rank"); shape.resize(nd); size_t n = 1;
        for (int d = 0; d < nd; ++d) { shape[d] = i32(); if(shape[d] < 1 || (size_t)shape[d] > buf.size()/8/n) throw std::runtime_error("Invalid array size"); n *= (size_t)shape[d]; }
        need(n*8); std::vector<double> a(n);
        memcpy(a.data(), buf.data()+pos, n*8); pos += n*8;
        return a;
    }
    std::vector<double> arr() { std::vector<int> s; return arr(s); }
};

// ---------------------------------------------------------------------- model ------
struct Model {
    double cut_off, eref, two, offset, theta_a_base, roh_ref, ang_ref, A_dipole, c0, c1;
    int L6, M6, Ma, nbas;
    int mstencil;
    std::vector<double> max1, max2, max3, mval;                 // monomer grid
    std::vector<double> bax1, bax2, bax3, bval;                 // 3D base grid
    std::vector<double> kt0, kt1, kt2, cspl;                    // coef6 B-spline
    std::vector<int> cshape;
    std::vector<double> bref6, tail_pc;
    double r6;
    bool has_compact = false;
    double compact_on = 0.0, compact_off = 0.0;
    double compact_roh = 0.0, compact_ang = 0.0, compact_kcal = 627.509;
    std::vector<double> compact_c;
};

static Model read_model(const std::string& path) {
    Reader r(path);
    r.need(8); char magic[9] = {0}; memcpy(magic, r.buf.data(), 8); r.pos = 8;
    bool v1 = !strcmp(magic, "BGFIT001");
    bool v2 = !strcmp(magic, "BGFIT002");
    if (!v1 && !v2) throw std::runtime_error("Unsupported model format");
    Model m;
    m.cut_off = r.f64(); m.eref = r.f64(); m.two = r.f64(); m.offset = r.f64();
    m.theta_a_base = r.f64(); m.roh_ref = r.f64(); m.ang_ref = r.f64();
    m.A_dipole = r.f64(); m.c0 = r.f64(); m.c1 = r.f64();
    m.L6 = r.i32(); m.M6 = r.i32(); m.Ma = r.i32();
    if(m.L6<0||m.L6>32||m.M6<0||m.M6>32||m.Ma<0||m.Ma>32)
        throw std::runtime_error("Invalid angular dimensions");
    m.nbas = (m.L6+1) * (2*m.M6+1) * (2*m.Ma+1);
    m.mstencil = r.i32();
    m.max1 = r.arr(); m.max2 = r.arr(); m.max3 = r.arr(); m.mval = r.arr();
    m.bax1 = r.arr(); m.bax2 = r.arr(); m.bax3 = r.arr(); m.bval = r.arr();
    m.kt0 = r.arr(); m.kt1 = r.arr(); m.kt2 = r.arr();
    m.cspl = r.arr(m.cshape);
    m.bref6 = r.arr(); m.tail_pc = r.arr();
    m.r6 = r.f64();
    if (v2) {
        m.has_compact = r.i32() != 0;
        if (m.has_compact) {
            m.compact_on = r.f64(); m.compact_off = r.f64();
            m.compact_roh = r.f64(); m.compact_ang = r.f64();
            m.compact_kcal = r.f64();
            m.compact_c = r.arr();
            if (m.compact_c.size() != 490) {
                fprintf(stderr, "compact coefficient count %zu, expected 490\n",
                        m.compact_c.size()); throw std::runtime_error("Invalid model dimensions");
            }
        }
    }
    if ((int)m.bref6.size() != m.nbas) throw std::runtime_error("Invalid angular reference size");
    if(m.mstencil<1||m.mstencil>8)throw std::runtime_error("Invalid monomer stencil");
    for(auto ax:{m.max1,m.max2,m.max3,m.bax1,m.bax2,m.bax3}) {
        if(ax.size()<size_t(std::max(2,m.mstencil)))throw std::runtime_error("Grid axis too short");
        for(size_t i=0;i<ax.size();++i)if(!std::isfinite(ax[i])||(i&&ax[i]<=ax[i-1]))throw std::runtime_error("Invalid grid axis");
    }
    if(m.mval.size()!=m.max1.size()*m.max2.size()*m.max3.size()||m.bval.size()!=m.bax1.size()*m.bax2.size()*m.bax3.size())throw std::runtime_error("Grid size mismatch");
    if(m.cshape.size()!=4||m.cshape[3]!=m.nbas||m.tail_pc.size()!=size_t(m.nbas))throw std::runtime_error("Spline shape mismatch");
    int dim=0;
    for(const auto& knots:{m.kt0,m.kt1,m.kt2}) {
        if(knots.size()!=size_t(m.cshape[dim++]+4)||knots.size()<8||!std::is_sorted(knots.begin(),knots.end())||knots[3]>=knots[knots.size()-4])throw std::runtime_error("Invalid spline knots");
    }
    for(const auto& values:{m.mval,m.bval,m.cspl,m.kt0,m.kt1,m.kt2,m.bref6,m.tail_pc})
        for(double v:values)if(!std::isfinite(v))throw std::runtime_error("Nonfinite model value");
    for(double v:{m.cut_off,m.eref,m.two,m.offset,m.theta_a_base,m.roh_ref,m.ang_ref,m.A_dipole,m.c0,m.c1,m.r6})
        if(!std::isfinite(v))throw std::runtime_error("Nonfinite model parameter");
    if(m.r6<=0||m.cut_off<=0)throw std::runtime_error("Invalid radial parameter");
    return m;
}

// ------------------------------------------------------------------ interpolation ---
// Local Lagrange on `stencil` nearest nodes per axis -- mirrors
// bestgrid.LocalLagrangeInterpolator exactly, including its index clamping.
static void lagrange_w(const std::vector<double>& ax, double x, int m,
                       int& lo, double* w) {
    int n = (int)ax.size();
    m = std::min(m, n);
    int i = (int)(std::lower_bound(ax.begin(), ax.end(), x) - ax.begin());  // np.searchsorted 'left'
    lo = std::min(std::max(i - m/2, 0), n - m);
    for (int j = 0; j < m; ++j) {
        double p = 1.0;
        for (int k = 0; k < m; ++k)
            if (k != j) p *= (x - ax[lo+k]) / (ax[lo+j] - ax[lo+k]);
        w[j] = p;
    }
}

static double mono_interp(const Model& M, double r1, double r2, double a1) {
    int m = M.mstencil, l0, l1, l2;
    double w0[8], w1[8], w2[8];
    lagrange_w(M.max1, r1, m, l0, w0);
    lagrange_w(M.max2, r2, m, l1, w1);
    lagrange_w(M.max3, a1, m, l2, w2);
    size_t n1 = M.max2.size(), n2 = M.max3.size();
    double s = 0.0;
    for (int i = 0; i < m; ++i) for (int j = 0; j < m; ++j) {
        const double wij = w0[i]*w1[j];
        const double* row = &M.mval[((size_t)(l0+i)*n1 + (l1+j))*n2 + l2];
        double t = 0.0;
        for (int k = 0; k < m; ++k) t += w2[k]*row[k];
        s += wij*t;
    }
    return s;
}

// trilinear with clamping, matching RGI(method='linear') + Predictor._clip
static double base_interp(const Model& M, double ro, double td, double phi) {
    auto cell = [](const std::vector<double>& a, double x, int& i, double& f) {
        x = std::min(std::max(x, a.front()), a.back());
        int n = (int)a.size();
        i = (int)(std::upper_bound(a.begin(), a.end(), x) - a.begin()) - 1;
        i = std::min(std::max(i, 0), n-2);
        f = (x - a[i]) / (a[i+1] - a[i]);
    };
    int i, j, k; double u, v, w;
    cell(M.bax1, ro, i, u); cell(M.bax2, td, j, v); cell(M.bax3, phi, k, w);
    size_t n1 = M.bax2.size(), n2 = M.bax3.size();
    auto V = [&](int a, int b, int c) {
        return M.bval[((size_t)a*n1 + b)*n2 + c];
    };
    double c00 = V(i,j,k)*(1-w) + V(i,j,k+1)*w;
    double c01 = V(i,j+1,k)*(1-w) + V(i,j+1,k+1)*w;
    double c10 = V(i+1,j,k)*(1-w) + V(i+1,j,k+1)*w;
    double c11 = V(i+1,j+1,k)*(1-w) + V(i+1,j+1,k+1)*w;
    return (c00*(1-v) + c01*v)*(1-u) + (c10*(1-v) + c11*v)*u;
}

// cubic B-spline basis at x: returns the 4 non-zero values and the index of the first.
// Standard de Boor / Cox recursion for k=3 on the knot vector scipy itself built.
static void bspl4(const std::vector<double>& t, double x, int& ileft, double* b) {
    const int k = 3;
    int n = (int)t.size() - k - 1;                 // number of coefficients
    double xx = std::min(std::max(x, t[k]), t[n]); // clamp into the valid span
    int i = k;
    while (i < n-1 && xx >= t[i+1]) ++i;
    ileft = i - k;
    // Cox-de Boor, triangular scheme
    double d[4] = {1.0, 0.0, 0.0, 0.0};
    for (int r = 1; r <= k; ++r) {
        double saved = 0.0;
        for (int j = 0; j < r; ++j) {
            double den = t[i+1+j] - t[i+1+j-r];
            double term = (den > 0.0) ? d[j]/den : 0.0;
            d[j] = saved + (t[i+1+j] - xx)*term;
            saved = (xx - t[i+1+j-r])*term;
        }
        d[r] = saved;
    }
    for (int j = 0; j <= k; ++j) b[j] = d[j];
}

// Contract the tricubic B-spline coefficient field against an already-weighted angular
// basis, returning delta_ang directly.
//
// LOOP ORDER MATTERS. The obvious form materialises the 150 interpolated coefficients
// first -- 64 stencil points each doing a read-modify-write pass over a 150-element
// buffer, i.e. 64x150 loads AND 64x150 stores -- then dots them with the basis. Since
//
//   d_ang = sum_p [ sum_s w_s C[s,p] ] g_p  =  sum_s w_s [ sum_p C[s,p] g_p ]
//
// the sums commute, so we can instead do 64 contiguous 150-length dot products and
// accumulate a scalar: same loads, ZERO stores, and each dot vectorises cleanly.
static double coef6_contract(const Model& M, double ro, double td, double phi,
                             const double* g) {
    int i0, i1, i2; double b0[4], b1[4], b2[4];
    bspl4(M.kt0, ro, i0, b0);
    bspl4(M.kt1, td, i1, b1);
    bspl4(M.kt2, phi, i2, b2);
    const int n1 = M.cshape[1], n2 = M.cshape[2], np = M.cshape[3];
    double acc = 0.0;
    for (int a = 0; a < 4; ++a) for (int b = 0; b < 4; ++b) {
        const double wab = b0[a]*b1[b];
        if (wab == 0.0) continue;
        for (int c = 0; c < 4; ++c) {
            const double w = wab*b2[c];
            if (w == 0.0) continue;
            const double* src = &M.cspl[((((size_t)(i0+a)*n1 + (i1+b))*n2) + (i2+c))*np];
            double dot = 0.0;
            for (int q = 0; q < np; ++q) dot += src[q]*g[q];
            acc += w*dot;
        }
    }
    return acc;
}

// angular basis: P_l(cos th_a) * F_m(chi_d) * G_k(chi_a), same ordering as
// bestgrid_fit.angular_basis (einsum nl,nm,nk->nlmk then reshape).
static void angular_basis(const Model& M, double ta, double cd, double ca, double* out) {
    double x = std::cos(ta*DEG);
    double P[33];
    P[0] = 1.0; if (M.L6 >= 1) P[1] = x;
    for (int l = 2; l <= M.L6; ++l) P[l] = ((2*l-1)*x*P[l-1] - (l-1)*P[l-2]) / l;
    auto fourier = [](double deg, int order, double* f) {
        double u = deg*DEG*2.0;
        f[0] = 1.0;
        for (int m = 1; m <= order; ++m) { f[2*m-1] = std::cos(m*u); f[2*m] = std::sin(m*u); }
    };
    double F[65],G[65]; fourier(cd, M.M6, F); fourier(ca, M.Ma, G);
    int idx = 0;
    for (int l = 0; l <= M.L6; ++l)
        for (int m = 0; m < 2*M.M6+1; ++m)
            for (int k = 0; k < 2*M.Ma+1; ++k)
                out[idx++] = P[l]*F[m]*G[k];
}

// ------------------------------------------------------------------- geometry ------
struct V3 { double x, y, z; };
static inline V3 sub(const V3&a, const V3&b){ return {a.x-b.x, a.y-b.y, a.z-b.z}; }
static inline V3 add(const V3&a, const V3&b){ return {a.x+b.x, a.y+b.y, a.z+b.z}; }
static inline double dot(const V3&a, const V3&b){ return a.x*b.x+a.y*b.y+a.z*b.z; }
static inline V3 cross(const V3&a, const V3&b){
    return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
static inline double nrm(const V3&a){ return std::sqrt(dot(a,a)); }
static inline V3 unit(const V3&a){ double n = nrm(a); return {a.x/n, a.y/n, a.z/n}; }
static double angle_deg(const V3&a, const V3&b, const V3&c) {
    V3 u = unit(sub(a,b)), v = unit(sub(c,b));
    return std::acos(std::min(1.0, std::max(-1.0, dot(u,v)))) / DEG;
}
static double dihedral_deg(const V3&a, const V3&b, const V3&c, const V3&d) {
    V3 b0 = sub(a,b), b1 = unit(sub(c,b)), b2 = sub(d,c);
    V3 v = sub(b0, {b1.x*dot(b0,b1), b1.y*dot(b0,b1), b1.z*dot(b0,b1)});
    V3 w = sub(b2, {b1.x*dot(b2,b1), b1.y*dot(b2,b1), b1.z*dot(b2,b1)});
    return std::atan2(dot(cross(b1,v), w), dot(v,w)) / DEG;
}
// X = predgrid.bisector_point(O,H1,H2) = O + (H1-O) + (H2-O). NOT normalised: with
// unequal O-H lengths the raw sum points in a DIFFERENT direction from the normalised
// one, which shifts theta_d / theta_a / phi_d on every flexible monomer.
struct Water { V3 O, H1, H2, X; };

// ------------------------------------------------------------------ the model ------
struct Pair {
    double ro, td, ta, phi, cd, ca, cth;
    double rdb, rdf, hohd, ran, raf, hoha;
};

// Mirrors predgrid.extract_target_dimer_rows' donor/acceptor choice: the donor is
// whichever molecule owns the H closest to the other's O.
static bool pair_coords(const Water& wi, const Water& wj, double cutoff, Pair& p) {
    double roo = nrm(sub(wj.O, wi.O));
    if (roo > cutoff) return false;
    struct Cand { double d; const Water* don; const Water* acc; V3 Hb; };
    Cand c[4] = {
        {nrm(sub(wi.H1, wj.O)), &wi, &wj, wi.H1},
        {nrm(sub(wi.H2, wj.O)), &wi, &wj, wi.H2},
        {nrm(sub(wj.H1, wi.O)), &wj, &wi, wj.H1},
        {nrm(sub(wj.H2, wi.O)), &wj, &wi, wj.H2},
    };
    int best = 0; for (int k = 1; k < 4; ++k) if (c[k].d < c[best].d) best = k;
    const Water& D = *c[best].don; const Water& A = *c[best].acc;
    const V3 Hb = c[best].Hb;
    const V3 Hf = (best % 2 == 0) ? D.H2 : D.H1;
    const bool near1 = nrm(sub(A.H1, D.O)) <= nrm(sub(A.H2, D.O));
    const V3 Han = near1 ? A.H1 : A.H2;
    const V3 Haf = near1 ? A.H2 : A.H1;
    // Argument order copied verbatim from predgrid.dimer_internal_coords -- these are
    // not interchangeable, and getting `ah` wrong (it is the angle at Od, not at Hb)
    // feeds a wrong cos(th_HB) straight into delta_flex.
    p.ro  = nrm(sub(A.O, D.O));
    p.td  = angle_deg(D.X, D.O, A.O);          // theta_d = Xd-Od-Oa
    p.ta  = angle_deg(D.O, A.O, A.X);          // theta_a = Od-Oa-Xa
    p.phi = dihedral_deg(D.X, D.O, A.O, A.X);  // phi_d   = Xd-Od-Oa-Xa
    p.cd  = dihedral_deg(A.O, D.X, D.O, Hb);   // chi_d   = Oa-Xd-Od-Hb
    // chi_a uses the acceptor's FILE-ORDER H1, not the nearer H: extract_target_dimer_
    // rows passes acceptor["H1"], and chi_a is taken mod 180 so the H-swap is exact.
    p.ca  = dihedral_deg(D.O, A.X, A.O, A.H1); // chi_a   = Od-Xa-Oa-Ha
    p.cth = angle_deg(Hb, D.O, A.O);           // ah = Hb-Od-Oa, the angle at Od
    p.rdb = nrm(sub(Hb, D.O));                 // donated O-H
    p.rdf = nrm(sub(Hf, D.O));                 // free donor O-H
    p.hohd = angle_deg(D.H1, D.O, D.H2);
    p.ran = nrm(sub(Han, A.O));                 // acceptor H nearer donor O
    p.raf = nrm(sub(Haf, A.O));
    p.hoha = angle_deg(A.H1, A.O, A.H2);
    return true;
}

static double compact_switch(const Model& M, double ro) {
    if (ro <= M.compact_on) return 1.0;
    if (ro >= M.compact_off) return 0.0;
    double x = 0.5*M_PI*(ro-M.compact_on)/(M.compact_off-M.compact_on);
    double c = std::cos(x);
    return c*c;
}

// Exact scalar contraction of the fitting scripts' 490-column full_design matrix.
// The returned value is hartree. The coefficient ordering is
//   7 anchors | 6x66 linear couplings | 21 quadratic couplings | 66 additive terms.
static double compact_correction(const Model& M, const Pair& p, double rigid) {
    if (!M.has_compact) return 0.0;
    const double q[6] = {
        p.rdb-M.compact_roh, p.rdf-M.compact_roh,
        (p.hohd-M.compact_ang)*DEG,
        p.ran-M.compact_roh, p.raf-M.compact_roh,
        (p.hoha-M.compact_ang)*DEG,
    };
    const double cthm1 = std::cos(p.cth*DEG)-1.0;
    const double z[10] = {
        (p.ro-4.0)/2.0,
        std::cos(p.td*DEG), std::cos(p.ta*DEG),
        std::cos(p.phi*DEG), std::sin(p.phi*DEG),
        std::cos(2.0*p.cd*DEG), std::sin(2.0*p.cd*DEG),
        std::cos(2.0*p.ca*DEG), std::sin(2.0*p.ca*DEG), cthm1,
    };
    double phi[66]; int nphi = 0;
    phi[nphi++] = 1.0;
    for (double v : z) phi[nphi++] = v;
    for (int i = 0; i < 10; ++i)
        for (int j = i; j < 10; ++j) phi[nphi++] = z[i]*z[j];
    if (nphi != 66) { fprintf(stderr, "internal compact basis error\n"); exit(1); }

    const auto& c = M.compact_c;
    int k = 0;
    double scale = 0.0;
    for (int i = 0; i < 6; ++i) scale += c[k++]*q[i];
    scale += c[k++]*q[0]*cthm1;
    const double sw = compact_switch(M, p.ro);
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 66; ++j) scale += sw*c[k++]*q[i]*phi[j];
    for (int i = 0; i < 6; ++i)
        for (int j = i; j < 6; ++j) scale += c[k++]*q[i]*q[j];
    double additive = 0.0;
    for (int j = 0; j < 66; ++j) additive += c[k++]*phi[j];
    if (k != 490) { fprintf(stderr, "internal compact coefficient error\n"); exit(1); }
    return rigid*scale + sw*additive/M.compact_kcal;
}

static double two_body(const Model& M, const Pair& p, double* cbuf, double* bbuf) {
    // Hard cutoff: retain the existing tail at exactly 15 Angstrom.
    if (p.ro > 15.0) return 0.0;
    double phi = std::fmod(p.phi + 180.0, 360.0); if (phi < 0) phi += 360.0; phi -= 180.0;
    double cd = std::fmod(p.cd, 180.0); if (cd < 0) cd += 180.0;
    double ca = std::fmod(p.ca, 180.0); if (ca < 0) ca += 180.0;
    bool inside = p.ro <= M.cut_off;

    if (!inside) {
        // anchored dipole tail: A * f(angles) / max(ro,Rc)^3, independent of the grid
        double f = std::sin(p.td*DEG)*std::sin(p.ta*DEG)*std::cos(phi*DEG)
                 + 2.0*std::cos(p.td*DEG)*std::cos(p.ta*DEG);
        double r = std::max(p.ro, M.cut_off);
        double rigid = M.A_dipole * f / (r*r*r);
        return rigid + compact_correction(M, p, rigid);
    }

    double base_t = base_interp(M, p.ro, p.td, phi) - M.two;

    // Fold the per-coefficient radial tail into the BASIS difference rather than the
    // coefficients. Identical arithmetic (both scale the same product), but it lets the
    // stencil contraction below stay a plain dot product.
    //
    // pow(fr, pex) -> exp2(pex * log2(fr)): ONE log per pair instead of 150 pows.
    // Measured at 37% of the 2B loop before this change -- the single largest cost in
    // it, because 84% of pairs at bulk density sit beyond r6 = 6 A and so took the
    // 150-pow path.
    angular_basis(M, p.ta, cd, ca, bbuf);
    if (M.r6 < M.cut_off && p.ro > M.r6) {
        const double lf = std::log2(M.r6 / std::max(p.ro, M.r6));
        for (int i = 0; i < M.nbas; ++i)
            cbuf[i] = (bbuf[i] - M.bref6[i]) * std::exp2(M.tail_pc[i]*lf);
    } else {
        for (int i = 0; i < M.nbas; ++i) cbuf[i] = bbuf[i] - M.bref6[i];
    }
    double d_ang = coef6_contract(M, p.ro, p.td, phi, cbuf);

    double rigid = base_t + d_ang;
    double drd = p.rdb - M.roh_ref;
    double d_flex = rigid * (M.c0*drd + M.c1*drd*(std::cos(p.cth*DEG) - 1.0));
    double total = rigid + d_flex;
    return total + compact_correction(M, p, total);
}
