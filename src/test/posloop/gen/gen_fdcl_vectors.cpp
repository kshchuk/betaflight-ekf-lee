#include <cstring>
// Generator of oracle vectors from FDCL's position_control(). See header comment it emits.
#include "fdcl/control.hpp"
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

typedef Eigen::Matrix<double,3,1> V3;
typedef Eigen::Matrix<double,3,3> M3;

static const double PI = 3.14159265358979323846;
static M3 D;

struct Seq { double m,g,kx[3],kv[3],ki,c1,dt,isat; int nsteps, first; };
struct Step { double x[3],v[3],xd[3],vd[3],ad[3],b1d[3],R[3][3],F[3],f,Rc[3][3],eI[3],eR[3]; };

static std::vector<Seq> seqs;
static std::vector<Step> steps;

static std::mt19937_64 rng(20261202ULL);
static double U01() { return (double)(rng() >> 11) * (1.0 / 9007199254740992.0); }
static double U(double a, double b) { return a + (b - a) * U01(); }

static void setkey(const char *k, std::vector<double> v) { fdcl::param::store()[k] = v; }

struct Ctl {
    fdcl::state_t *st; fdcl::command_t *cm; fdcl::param *pm; fdcl::control *c;
    Ctl(const Seq &s) {
        st = new fdcl::state_t(); cm = new fdcl::command_t(); pm = new fdcl::param();
        c = new fdcl::control(st, cm, pm);
        c->dt = s.dt;
    }
    ~Ctl() { delete c; delete pm; delete cm; delete st; }
};

static void load_params(const Seq &s)
{
    setkey("integral.use_integral", {1});
    setkey("control.use_decoupled_yaw", {1});
    setkey("control.kX", {s.kx[0], s.kx[1], s.kx[2]});
    setkey("control.kV", {s.kv[0], s.kv[1], s.kv[2]});
    setkey("integral.kIX", {s.ki});
    setkey("integral.c1", {s.c1});
    setkey("control.kR", {1.6, 1.6, 0.6});
    setkey("control.kW", {0.4, 0.4, 0.1});
    setkey("integral.kIR", {0.015});
    setkey("integral.c2", {1.0});
    setkey("integral.c3", {1.0});
    setkey("integral.kyI", {0.02});
    setkey("integral.ki", {0.01});
    setkey("integral.kI", {0.01});
    setkey("control.c_tf", {0.0135});
    setkey("control.l", {0.1});
    setkey("uav.J", {0.02,0,0, 0,0.02,0, 0,0,0.04});
    setkey("uav.m", {s.m});
    setkey("uav.g", {s.g});
}

static V3 vec(const double *a) { return V3(a[0], a[1], a[2]); }
static M3 mat(double R[3][3]) { M3 m; for (int i=0;i<3;i++) for (int j=0;j<3;j++) m(i,j)=R[i][j]; return m; }
static void put(double *o, const V3 &v) { for (int i=0;i<3;i++) o[i]=v(i); }

static int nfail = 0;
#define REQ(cond, msg) do { if (!(cond)) { std::fprintf(stderr, "ASSERT FAIL: %s (seq %zu)\n", msg, seqs.size()); nfail++; } } while (0)

static void feed(Ctl &k, const Step &t, const M3 &Rf)
{
    k.st->x = D * vec(t.x);
    k.st->v = D * vec(t.v);
    k.st->a.setZero();
    k.st->R = Rf;
    k.st->W.setZero();
    k.cm->xd = D * vec(t.xd);
    k.cm->xd_dot = D * vec(t.vd);
    k.cm->xd_2dot = D * vec(t.ad);
    k.cm->xd_3dot.setZero(); k.cm->xd_4dot.setZero();
    k.cm->b1d = D * vec(t.b1d);
    k.cm->b1d_dot.setZero(); k.cm->b1d_ddot.setZero();
}

static double min_sin = 1e9;
static int sat_steps_seen = 0;

static void run_seq(Seq s, const std::vector<Step> &inputs)
{
    s.nsteps = (int)inputs.size();
    s.first = (int)steps.size();
    load_params(s);
    Ctl a(s), b(s);   // a: real attitude; b: lockstep with R = Rd of a
    bool sat = false;
    for (size_t i = 0; i < inputs.size(); i++) {
        Step t = inputs[i];
        M3 Rours = mat(t.R);
        feed(a, t, D * Rours * D);
        a.c->position_control();
        M3 Rdf = a.cm->Rd;
        feed(b, t, Rdf);
        b.c->position_control();

        M3 Rc = D * Rdf * D;
        V3 b3c = -(D * a.cm->b3d);
        V3 b1c = D * a.cm->b1c;
        REQ((b3c - Rc.col(2)).norm() < 1e-14, "b3c == Rc col 2");
        REQ((b1c - Rc.col(0)).norm() < 1e-14, "b1c == Rc col 0");
        REQ((a.c->eIX.error - b.c->eIX.error).norm() == 0.0, "integrals equal");
        REQ((Rc.transpose() * Rc - M3::Identity()).norm() < 1e-12, "Rc orthonormal");
        V3 F = b.c->f_total * b3c;
        double f = a.c->f_total;
        V3 eI = D * a.c->eIX.error;
        // cross-check f = F . (R e3) in our frame
        REQ(std::fabs(f - F.dot(Rours.col(2))) < 1e-9 * (1.0 + std::fabs(f)), "f == F.Re3");
        double sn = b3c.cross(vec(t.b1d)).norm();
        if (sn < min_sin) min_sin = sn;
        for (int k = 0; k < 3; k++) if (std::fabs(eI(k)) >= s.isat) sat = true;

        put(t.F, F); t.f = f;
        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) t.Rc[r][c] = Rc(r, c);
        put(t.eI, eI);
        put(t.eR, D * a.c->eR);   // instance 1 (real R): 0.5*vee(Rd^T R - R^T Rd), mapped
        steps.push_back(t);
    }
    if (sat) sat_steps_seen++;
    seqs.push_back(s);
}

static Seq base_seq(double m, double dt)
{
    Seq s; s.m = m; s.g = 9.80665; for (int i=0;i<3;i++){ s.kx[i]=8.0; s.kv[i]=5.0; }
    s.ki = 2.0; s.c1 = 1.0; s.dt = dt; s.isat = 1.8; s.nsteps = 0; s.first = 0; return s;
}

static Step blank(const M3 &R, V3 b1d)
{
    Step t; std::memset(&t, 0, sizeof t);
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) t.R[i][j]=R(i,j);
    put(t.b1d, b1d);
    return t;
}
static M3 Rz(double a){ M3 r; r<<cos(a),-sin(a),0, sin(a),cos(a),0, 0,0,1; return r; }
static M3 Ry(double a){ M3 r; r<<cos(a),0,sin(a), 0,1,0, -sin(a),0,cos(a); return r; }
static M3 Rx(double a){ M3 r; r<<1,0,0, 0,cos(a),-sin(a), 0,sin(a),cos(a); return r; }

static void single(const Step &t, double m = 1.0)
{
    Seq s = base_seq(m, 0.01);
    std::vector<Step> v(1, t);
    run_seq(s, v);
}

int main()
{
    D = V3(1, -1, -1).asDiagonal();
    const double deg = PI / 180.0;
    const M3 I = M3::Identity();
    V3 ex1(1, 0, 0);

    // ---- structured single-step cases (integral starts at zero) ----
    { Step t = blank(I, ex1); single(t); }                                   // 0 hover
    for (int ax = 0; ax < 3; ax++) for (int sg = -1; sg <= 1; sg += 2) {     // 1..6
        Step t = blank(I, ex1); t.x[ax] = 0.3 * sg; single(t); }
    { Step t = blank(I, ex1); t.v[0] = 0.5; t.v[1] = -0.4; t.v[2] = 0.3; single(t); }  // 7 velocity error
    { Step t = blank(I, ex1); t.ad[0] = 1.0; t.ad[1] = -1.5; t.ad[2] = 0.7; single(t); } // 8 accel ff
    { Step t = blank(Rz(30*deg) * Ry(10*deg) * Rx(-5*deg), ex1);
      t.x[0] = 0.2; t.x[1] = -0.1; t.x[2] = 0.15; t.v[0] = 0.1; t.ad[1] = 0.5; single(t); } // 9 tilted R
    double yaws[3] = {90.0, 180.0, -135.0};
    for (int k = 0; k < 3; k++) {                                             // 10..12
        Step t = blank(I, V3(cos(yaws[k]*deg), sin(yaws[k]*deg), 0));
        t.x[0] = 0.2; t.x[1] = -0.15; t.x[2] = 0.1; single(t); }
    { // 13: large error, F tilted ~40 deg (horizontal = tan40 * mg, ignoring tiny integral)
      Seq s = base_seq(1.0, 0.01);
      double ex = -std::tan(40.0*deg) * s.m * s.g / s.kx[0];
      Step t = blank(I, ex1); t.x[0] = ex;
      run_seq(s, std::vector<Step>(1, t));
      const Step &o = steps.back();
      double tilt = std::atan2(std::hypot(o.F[0], o.F[1]), o.F[2]) / deg;
      std::fprintf(stderr, "large-error case: F tilt = %.3f deg\n", tilt);
      REQ(std::fabs(tilt - 40.0) < 0.5, "F tilt ~40 deg"); }
    int nstruct = (int)seqs.size();

    // ---- 20 random sequences x 50 steps ----
    const double ms[3] = {0.029, 1.0, 1.95};
    for (int q = 0; q < 20; q++) {
        bool satq = q < 8;   // sequences 0..7: persistent error, large c1 (see header)
        Seq s = base_seq(ms[(int)(U01() * 3) % 3], satq ? 0.01 : (U01() < 0.5 ? 0.002 : 0.01));
        for (int i = 0; i < 3; i++) { s.kx[i] = U(2, 12); s.kv[i] = U(2, 12); }
        s.ki = U(0.5, 4.0);
        s.c1 = satq ? U(10.0, 15.0) : U(0.5, 3.0);
        double sg[3], mg[3], vg[3];
        for (int i = 0; i < 3; i++) { sg[i] = U01() < 0.5 ? -1 : 1; mg[i] = U(0.5, 0.58); vg[i] = U(0.8, 0.95); }
        std::vector<Step> in;
        for (int n = 0; n < 50; n++) {
            double yaw = U(-PI, PI), tilt = U(0, 35.0) * deg, az = U(-PI, PI);
            V3 ax(cos(az), sin(az), 0);
            Eigen::AngleAxisd aa(tilt, ax);
            M3 R = Rz(yaw) * aa.toRotationMatrix();
            double by = U(-PI, PI);
            Step t = blank(R, V3(cos(by), sin(by), 0));
            for (int i = 0; i < 3; i++) {
                t.xd[i] = U(-1, 1);       // desired pos arbitrary offset; error is what matters
                t.vd[i] = U(-0.5, 0.5);
                t.ad[i] = U(-2, 2);
                double ex, ev;
                if (satq) {
                    double flip = (q >= 4 && n >= 38) ? -1.0 : 1.0;
                    ex = flip * sg[i] * mg[i] * U(0.95, 1.0);
                    ev = flip * sg[i] * vg[i] * U(0.95, 1.0);
                } else { ex = U(-0.6, 0.6); ev = U(-1, 1); }
                t.x[i] = t.xd[i] + ex;
                t.v[i] = t.vd[i] + ev;
            }
            in.push_back(t);
        }
        run_seq(s, in);
    }
    std::fprintf(stderr, "sequences hitting +-1.8 saturation: %d, min |b3c x b1d| = %.4g, assertion fails = %d\n",
                 sat_steps_seen, min_sin, nfail);
    if (nfail || sat_steps_seen < 5) return 1;

    // hand check hover: F=(0,0,mg), f=mg, Rc=I (case 0 has x=v=0 so integral is exactly 0)
    { const Step &h = steps[0]; const Seq &s = seqs[0];
      REQ(std::fabs(h.F[0]) < 1e-12 && std::fabs(h.F[1]) < 1e-12 && std::fabs(h.F[2] - s.m*s.g) < 1e-12, "hover F");
      REQ(std::fabs(h.f - s.m*s.g) < 1e-12, "hover f");
      REQ(std::fabs(h.Rc[0][0]-1)<1e-12 && std::fabs(h.Rc[1][1]-1)<1e-12 && std::fabs(h.Rc[2][2]-1)<1e-12, "hover Rc=I");
      if (nfail) return 1; }

    // ---- emit header ----
    FILE *o = std::fopen("fdcl_vectors.h", "w");
    std::fprintf(o,
"/*\n"
" * fdcl_vectors.h -- oracle test vectors from FDCL's C++ geometric position controller.\n"
" * GENERATED FILE. Do not edit. Generator: gen_fdcl_vectors.cpp (fdcl::control::position_control()).\n"
" *\n"
" * Provenance: https://github.com/fdcl-gwu/uav_geometric_control, commit f5fcb51, MIT license:\n"
" *\n"
" *   Copyright (c) 2020 Flight Dynamics and Control Lab\n"
" *\n"
" *   Permission is hereby granted, free of charge, to any person obtaining a copy\n"
" *   of this software and associated documentation files (the \"Software\"), to deal\n"
" *   in the Software without restriction, including without limitation the rights\n"
" *   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell\n"
" *   copies of the Software, and to permit persons to whom the Software is\n"
" *   furnished to do so, subject to the following conditions:\n"
" *\n"
" *   The above copyright notice and this permission notice shall be included in\n"
" *   all copies or substantial portions of the Software.\n"
" *\n"
" *   THE SOFTWARE IS PROVIDED \"AS IS\", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR\n"
" *   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,\n"
" *   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE\n"
" *   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER\n"
" *   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,\n"
" *   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE\n"
" *   SOFTWARE.\n"
" *\n"
" * Frames: FDCL is NED / body FRD (thrust along -b3). This port is z-up world / FLU body.\n"
" * D = diag(1,-1,-1). Ours -> FDCL: x_f=D x, v_f=D v, xd_f=D xd, xd_dot_f=D vd, xd_2dot_f=D ad,\n"
" * b1d_f=D b1d, R_f=D R D (R = body->world). FDCL -> ours: Rc=D Rd_f D, f=f_total,\n"
" * eI=D eIX.error, b3c=-D command->b3d (== Rc col 2), b1c=D command->b1c (== Rc col 0).\n"
" * All values below are in OUR frame. R[i][j] = row i, column j. Rc columns are b1c, b2c, b3c.\n"
" * eI is the integral after this step's integration and saturation.\n"
" * eR = D * eR_f, eR_f = control::eR (public member) of instance 1 (real R) = 0.5*vee(Rd^T R - R^T Rd);\n"
" * in our frame eR = 0.5*vee(Rc^T R - R^T Rc). No FDCL file copy was needed for it.\n"
" * F (desired force, z-up; FDCL keeps it local as A) is recovered with a second controller\n"
" * instance stepped in lockstep with identical inputs except state->R = first instance's Rd of\n"
" * the same step: F = f2 * b3c, f2 = |A|. Both integrals were asserted bit-equal.\n"
" *\n"
" * Settings: use_integral=1, use_decoupled_yaw=1, J=diag(.02,.02,.04), l=0.1, c_tf=0.0135,\n"
" * W=0, xd_3dot=xd_4dot=b1d_dot=b1d_ddot=0, controller.dt set per sequence (public member).\n"
" * Each sequence starts with zero integral and zero previous integrand.\n"
" * Sequences 0..%d are single-step structured cases; %d..%d are 50-step random sequences.\n"
" * Random sequences 0..7 (global %d..%d) are saturation-drive sequences: persistent error with\n"
" * c1 in [10,15] (outside the nominal [0.5,3], which cannot reach 1.8 in 50 steps); sequences 4..7\n"
" * of those flip the error sign for the last 12 steps to exercise leaving saturation.\n"
" *\n"
" * Stub/copy notes: fdcl/param.hpp is our own in-memory stub of the missing fdcl_param submodule\n"
" * (it also includes <time.h>, which upstream gets via fdcl_param). No FDCL source was modified\n"
" * or copied.\n"
" */\n"
"#ifndef FDCL_VECTORS_H\n#define FDCL_VECTORS_H\n\n"
"typedef struct { double m, g, kx[3], kv[3], ki, c1, dt, isat; int nsteps; int first; } fdclSeq_t;\n"
"typedef struct { double x[3], v[3], xd[3], vd[3], ad[3], b1d[3], R[3][3]; double F[3], f, Rc[3][3], eI[3]; double eR[3]; } fdclStep_t;\n\n",
        nstruct - 1, nstruct, (int)seqs.size() - 1, nstruct, nstruct + 7);
    std::fprintf(o, "#define FDCL_NSEQS %d\n#define FDCL_NSTEPS %d\n#define FDCL_NSTRUCT %d\n",
                 (int)seqs.size(), (int)steps.size(), nstruct);
    std::fprintf(o, "static const int fdclNumSeqs = %d;\nstatic const int fdclNumSteps = %d;\n\n",
                 (int)seqs.size(), (int)steps.size());
    std::fprintf(o, "static const fdclSeq_t fdclSeqs[] = {\n");
    for (size_t i = 0; i < seqs.size(); i++) {
        const Seq &s = seqs[i];
        std::fprintf(o, "  { %.17g, %.17g, {%.17g, %.17g, %.17g}, {%.17g, %.17g, %.17g}, %.17g, %.17g, %.17g, %.17g, %d, %d },\n",
            s.m, s.g, s.kx[0], s.kx[1], s.kx[2], s.kv[0], s.kv[1], s.kv[2], s.ki, s.c1, s.dt, s.isat, s.nsteps, s.first);
    }
    std::fprintf(o, "};\n\nstatic const fdclStep_t fdclSteps[] = {\n");
    auto p3 = [&](const double *a) { std::fprintf(o, "{%.17g, %.17g, %.17g}", a[0], a[1], a[2]); };
    auto p33 = [&](double a[3][3]) { std::fprintf(o, "{"); for (int r = 0; r < 3; r++) { p3(a[r]); std::fprintf(o, r<2?", ":""); } std::fprintf(o, "}"); };
    for (size_t i = 0; i < steps.size(); i++) {
        Step t = steps[i];
        std::fprintf(o, "  { ");
        p3(t.x); std::fprintf(o, ", "); p3(t.v); std::fprintf(o, ", "); p3(t.xd); std::fprintf(o, ", ");
        p3(t.vd); std::fprintf(o, ", "); p3(t.ad); std::fprintf(o, ", "); p3(t.b1d); std::fprintf(o, ",\n    ");
        p33(t.R); std::fprintf(o, ",\n    ");
        p3(t.F); std::fprintf(o, ", %.17g, ", t.f); p33(t.Rc); std::fprintf(o, ", "); p3(t.eI); std::fprintf(o, ", "); p3(t.eR);
        std::fprintf(o, " },\n");
    }
    std::fprintf(o, "};\n\n#endif /* FDCL_VECTORS_H */\n");
    std::fclose(o);
    return 0;
}
