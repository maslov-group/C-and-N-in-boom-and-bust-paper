/* Two species in a random sequence of booms (fixed C:N ratio, every boom runs to completion). Counting growth of the resident backward from the end of a boom, v = ln(final / present biomass),
   the resident's limiting nutrient is X(1-exp(-v)) at every v, whatever the boom: X is the amount in the system (cells and medium) after the boom. So the sequence enters only through
   W[x][v]: the number of booms with this X that reach back to v. For each pair: sum over x, v of W * (mu_inv/mu_res - 1). */
#include <math.h>
void exponents(int np, const float *gr, const float *kcr, const float *knr, const float *Yc, const float *Yn, const float *gi, const float *kci, const float *kni, const float *uc, const float *un,
               int nx, const float *X, int nv, const float *ev, const float *W, float *out) {
    for (int a = 0; a < np; a++) {
        float M = 0; int lim = Yc[a] * uc[a] <= Yn[a] * un[a]; float bt = lim ? Yc[a] * uc[a] : Yn[a] * un[a], r = gi[a] / gr[a];
        for (int x = 0; x < nx; x++) {
            float C = uc[a] * X[x], N = un[a] * X[x], dc = bt * X[x] / Yc[a], dn = bt * X[x] / Yn[a], m = 0; const float *w = W + (long)x * nv;
#pragma GCC ivdep
            for (int v = 0; v < nv; v++) {
                float c = lim ? C * (1 - ev[v]) : C - dc * ev[v], n = lim ? N - dn * ev[v] : N * (1 - ev[v]);
                float cr = c * (knr[a] + n), nr = n * (kcr[a] + c), dr = (kcr[a] + c) * (knr[a] + n), ci = c * (kni[a] + n), ni = n * (kci[a] + c), di = (kci[a] + c) * (kni[a] + n);
                m += w[v] * (r * fminf(ci, ni) * dr / (di * fminf(cr, nr)) - 1);
            }
            M += m;
        }
        out[a] = M;
    }
}
