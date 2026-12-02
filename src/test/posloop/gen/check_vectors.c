/* Recomputes F, f, Rc, eI, eR from fdcl_vectors.h inputs with the z-up formulas; prints max abs errors. */
#include <stdio.h>
#include <math.h>
#include "fdcl_vectors.h"

static void cross(const double a[3], const double b[3], double o[3])
{ o[0]=a[1]*b[2]-a[2]*b[1]; o[1]=a[2]*b[0]-a[0]*b[2]; o[2]=a[0]*b[1]-a[1]*b[0]; }
static double nrm(const double a[3]) { return sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]); }
static double mx = 0, mF = 0, mf = 0, mR = 0, mI = 0, mE = 0;
static void upd(double *m, double a, double b) { double d = fabs(a - b); if (!(d <= *m)) *m = d; /* NaN-safe */ }

int main(void)
{
    for (int q = 0; q < fdclNumSeqs; q++) {
        const fdclSeq_t *s = &fdclSeqs[q];
        double eI[3] = {0,0,0}, prev[3] = {0,0,0};
        for (int n = 0; n < s->nsteps; n++) {
            const fdclStep_t *t = &fdclSteps[s->first + n];
            double F[3];
            for (int i = 0; i < 3; i++) {
                double ex = t->x[i] - t->xd[i], ev = t->v[i] - t->vd[i];
                double ig = s->c1 * ex + ev;
                eI[i] += (prev[i] + ig) * s->dt / 2.0;
                prev[i] = ig;
                if (eI[i] > s->isat) eI[i] = s->isat; else if (eI[i] < -s->isat) eI[i] = -s->isat;
                F[i] = -s->kx[i] * ex - s->kv[i] * ev - s->ki * eI[i] + s->m * t->ad[i];
            }
            F[2] += s->m * s->g;
            double f = F[0]*t->R[0][2] + F[1]*t->R[1][2] + F[2]*t->R[2][2];
            double nF = nrm(F), b3[3] = {F[0]/nF, F[1]/nF, F[2]/nF}, c[3], b2[3], b1[3];
            cross(b3, t->b1d, c);
            double nc = nrm(c);
            for (int i = 0; i < 3; i++) b2[i] = c[i] / nc;
            cross(b2, b3, b1);
            double Rc[3][3];
            for (int i = 0; i < 3; i++) { Rc[i][0] = b1[i]; Rc[i][1] = b2[i]; Rc[i][2] = b3[i]; }
            /* eR = 0.5*vee(Rc^T R - R^T Rc) */
            double S[3][3];
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                double a = 0, b = 0;
                for (int k = 0; k < 3; k++) { a += Rc[k][i]*t->R[k][j]; b += t->R[k][i]*Rc[k][j]; }
                S[i][j] = a - b;
            }
            double eR[3] = {0.5*S[2][1], 0.5*S[0][2], 0.5*S[1][0]};
            for (int i = 0; i < 3; i++) {
                upd(&mF, F[i], t->F[i]); upd(&mI, eI[i], t->eI[i]); upd(&mE, eR[i], t->eR[i]);
                for (int j = 0; j < 3; j++) upd(&mR, Rc[i][j], t->Rc[i][j]);
            }
            upd(&mf, f, t->f);
        }
    }
    mx = mF; if (mf>mx) mx=mf; if (mR>mx) mx=mR; if (mI>mx) mx=mI; if (mE>mx) mx=mE;
    printf("seqs=%d steps=%d  maxerr: F=%.3g f=%.3g Rc=%.3g eI=%.3g eR=%.3g  overall=%.3g\n",
           fdclNumSeqs, fdclNumSteps, mF, mf, mR, mI, mE, mx);
    if (!(mx < 1e-9)) { printf("FAIL\n"); return 1; }
    printf("PASS\n");
    return 0;
}
