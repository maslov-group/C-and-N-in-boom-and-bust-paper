/* Communities in a random sequence of booms and busts that repeats after P booms. Boom j: everything is diluted by F[j] (the busts since the previous boom), the amounts
   A[j]*S are added, and the community grows until one element is used up (at most TB[j] time units). Uses growth_cycle of the paper's community.c, which divides by D and adds
   S (1 - 1/D): with D = 2, densities multiplied by 2/F beforehand and S = 2 A S this is exactly the boom described. */
#include "community.c"
double noise_settle(int E, int K, int n, const double *g, const double *Y, const double *k, const double *S, int P, const double *F, const double *A, const double *TB,
                    double rtol, double tol, int pmin, int pmax, double *y, double *expo, double *meanB) {
    Pool p; fill(&p, E, K, n, g, Y, k, S); double lag[2 * NM] = {0}, starved[NM] = {0}, old[NM], sth = 0.1 / 0.9; int limiting[NM] = {0}, ok = 0, N = n + E * K;
    memcpy(old, y, sizeof(double) * n);
    for (int r = 1; r <= pmax; r++) {
        for (int a = 0; a < n; a++) meanB[a] = 0;
        for (int j = 0; j < P; j++) {
            double f = 2 / F[j]; for (int i = 0; i < N; i++) y[i] *= f;
            for (int e = 0; e < E; e++) for (int l = 0; l < K; l++) p.S[e][l] = 2 * A[j] * S[e * K + l];
            if (growth_cycle(&p, 2, TB[j], rtol, y, lag, limiting, starved, 0, sth)) return -2;
            double B = 0; for (int a = 0; a < n; a++) { if (y[a] < 1e-280) y[a] = 1e-280; B += y[a]; } for (int a = 0; a < n; a++) meanB[a] += y[a] / B / P;
        }
        double m = largest_change(n, y, old); for (int a = 0; a < n; a++) expo[a] = log(y[a] / old[a]); memcpy(old, y, sizeof(double) * n);
        ok = m < tol ? ok + 1 : 0; if (ok >= 2 && r >= pmin) return r;
    }
    return -1;
}
