/* Two species in an environment of separate booms and busts (SI S6). A boom adds nutrients in the proportions of the medium, and the resident then
   grows until one nutrient is used up; a bust divides everything by D. Law of the minimum with Monod growth.
   For each of n pairs: the growth exponent of the rare invader minus that of the resident, summed over all booms after the first `skip`.
   sc, sn: carbon and nitrogen added by a boom of size 1. type[e]: 0 boom of size val[e], 1 bust with dilution factor val[e]. */
#include <math.h>
static inline double least(double a, double b) { return a < b ? a : b; }
static inline double monod(double c, double n, double kc, double kn) { return least(c / (kc + c), n / (kn + n)); }
void exponents(int np, const double *gr, const double *kcr, const double *knr, const double *Ycr, const double *Ynr, const double *gi, const double *kci, const double *kni,
               const double *sc, const double *sn, int ne, const int *type, const double *val, const double *valn, int skip, double *out) {
    const int n1 = 24, n2 = 40;
    for (int a = 0; a < np; a++) {
        double b = 0, c = 0, n = 0, M = 0; int booms = 0;
        for (int e = 0; e < ne; e++) {
            if (type[e]) { b /= val[e]; c /= val[e]; n /= val[e]; continue; }
            c += sc[a] * val[e]; n += sn[a] * valn[e];
            int lim = Ycr[a] * c <= Ynr[a] * n ? 0 : 1;                    /* the nutrient that the resident uses up: 0 carbon, 1 nitrogen */
            double s0 = lim ? n : c, Y = lim ? Ynr[a] : Ycr[a], b0 = b, b1 = b + Y * s0;
            if (booms++ >= skip && b0 > 0) {
                double c0 = c, nn0 = n, prev = 0, xp = 0, bm = b0 + 0.5 * Y * s0, l0 = log(b0), l1 = log(bm);
                for (int m = 0; m <= n1; m++) {                            /* first half of the nutrient: even steps in ln b */
                    double x = l0 + (l1 - l0) * m / n1, bb = exp(x), cc = c0 - (bb - b0) / Ycr[a], nn = nn0 - (bb - b0) / Ynr[a];
                    double h = gi[a] * monod(cc, nn, kci[a], kni[a]) / (gr[a] * monod(cc, nn, kcr[a], knr[a])) - 1;
                    if (m) M += 0.5 * (h + prev) * (x - xp); prev = h; xp = x;
                }
                double u0 = log(0.5 * s0), du = 16.0 / n2; prev = 0;
                for (int m = 0; m <= n2; m++) {                            /* second half: even steps in ln s, down to 1e-7 of the start */
                    double s = exp(u0 - du * m), bb = b1 - Y * s, cc = c0 - (bb - b0) / Ycr[a], nn = nn0 - (bb - b0) / Ynr[a];
                    if (lim) nn = s; else cc = s;
                    double h = (gi[a] * monod(cc, nn, kci[a], kni[a]) / (gr[a] * monod(cc, nn, kcr[a], knr[a])) - 1) * Y * s / bb;
                    if (m) M += 0.5 * (h + prev) * du; prev = h;
                }
            }
            b = b1;
            if (lim) { c -= (b1 - b0) / Ycr[a]; n = 0; if (c < 0) c = 0; } else { n -= (b1 - b0) / Ynr[a]; c = 0; if (n < 0) n = 0; }
        }
        out[a] = M;
    }
}
