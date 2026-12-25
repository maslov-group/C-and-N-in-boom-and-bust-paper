/* Two species that share one carbon and one nitrogen source, serial dilution, law of the minimum with Monod growth.
   For each of n pairs: does the periodic monoculture of the resident exist, and the growth exponent per cycle of the rare invader minus ln D
   (by quadrature along the cycle of the resident). Founder control: both monocultures exist and both exponents are negative.
   mode 0: the scarcer nutrient sets the growth rates (the model); mode 1: only the nutrient that the resident exhausts does.
   T: interval between transfers. S[nS]: grid from 0 to 1 for the biomass within a cycle, see two_species.py. */
#include <math.h>
static inline double rate(double g, double kc, double kn, double c, double n, int mode, int lim) {
    double a = c / (kc + c), b = n / (kn + n);
    if (mode == 0) return g * (a < b ? a : b);
    return g * (lim == 0 ? a : b);
}
/* time the resident needs to grow from Be/D to Be = Bmax (1 - phi); phi: the share of its limiting nutrient that is left */
static double cycle_time(double g, double kc, double kn, double Yc, double Yn, double C, double N, double D, double phi, int mode, int lim, const double *S, int nS, double Bmax) {
    double Be = Bmax * (1.0 - phi), q = 1.0 - 1.0 / D, T = 0, fprev = 0, Bprev = 0;
    for (int m = 0; m < nS; m++) {
        double B = Be * (1.0 - q * S[m]), c = C - B / Yc, n = N - B / Yn; if (c < 0) c = 0; if (n < 0) n = 0;
        double mr = rate(g, kc, kn, c, n, mode, lim), f = (mr * B > 0) ? 1.0 / (mr * B) : 1e300;
        if (m > 0) T += 0.5 * (f + fprev) * (Bprev - B);
        fprev = f; Bprev = B;
    }
    return T;
}
void invade(int n, const double *gr, const double *kcr, const double *knr, const double *Ycr, const double *Ynr, const double *gi, const double *kci, const double *kni,
            const double *C, const double *N, double D, double T, int mode, const double *S, int nS, int *exists, double *exponent) {
    double q = 1.0 - 1.0 / D;
    for (int a = 0; a < n; a++) {
        double Bc = Ycr[a] * C[a], Bn = Ynr[a] * N[a], Bmax = Bc < Bn ? Bc : Bn, phi = 1e-14; int lim = (Bc <= Bn) ? 0 : 1;
        int complete = cycle_time(gr[a], kcr[a], knr[a], Ycr[a], Ynr[a], C[a], N[a], D, phi, mode, lim, S, nS, Bmax) <= T;
        exists[a] = cycle_time(gr[a], kcr[a], knr[a], Ycr[a], Ynr[a], C[a], N[a], D, 1.0 - 1e-9, mode, lim, S, nS, Bmax) < T;
        if (!exists[a]) { exponent[a] = NAN; continue; }
        if (!complete) {                                                  /* growth is cut short by the next transfer: find what is left */
            double lo = -14.0, hi = log10(1.0 - 1e-9);
            for (int it = 0; it < 40; it++) { double mid = 0.5 * (lo + hi); if (cycle_time(gr[a], kcr[a], knr[a], Ycr[a], Ynr[a], C[a], N[a], D, pow(10.0, mid), mode, lim, S, nS, Bmax) > T) lo = mid; else hi = mid; }
            phi = pow(10.0, 0.5 * (lo + hi));
        }
        double Be = Bmax * (1.0 - phi), M = 0, hprev = 0, Bprev = 0;
        for (int m = 0; m < nS; m++) {
            double B = Be * (1.0 - q * S[m]), c = C[a] - B / Ycr[a], nn = N[a] - B / Ynr[a]; if (c < 0) c = 0; if (nn < 0) nn = 0;
            double mr = rate(gr[a], kcr[a], knr[a], c, nn, mode, lim), mi = rate(gi[a], kci[a], kni[a], c, nn, mode, lim), h = (((mr > 0) ? mi / mr : 0.0) - 1.0) / B;
            if (m > 0) M += 0.5 * (h + hprev) * (Bprev - B);
            hprev = h; Bprev = B;
        }
        exponent[a] = M;
    }
}
