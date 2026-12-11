/*
 * Compiled kernels for the Voronoi prototype (step 3 after V3b).
 *
 * The two operators that dominate a shallow-water tendency (V2 probe:
 * perp_flux 58 %, cell_to_vertex 15 %) as plain loops over edges and
 * vertices, OpenMP-parallel. Each transcribes the NumPy expression in
 * operators.py; ckernels.py builds this file with the machine's own gcc on
 * first use (as src/dynamics/cnh.py does) and test_ckernels.py checks every
 * kernel against NumPy. Compiled with -ffp-contract=off so a product is
 * rounded as NumPy rounds it.
 */
#include <omp.h>
#include <stdint.h>

int vk_set_threads(int n)
{
    if (n > 0) omp_set_num_threads(n);
    return omp_get_max_threads();
}

/* out[e] = sum_j w[e,j] * F[eoe[e,j]] * (0.5 * (q[e] + q[eoe[e,j]]))
 * (TRiSK energy-conserving PV flux; Ringler et al. 2010) */
void vk_perp_flux(int64_t ne, int maxn, const int *eoe, const double *w,
                  const double *F, const double *q, double *out)
{
    #pragma omp parallel for schedule(static)
    for (int64_t e = 0; e < ne; e++) {
        const int *ix = eoe + e * (int64_t)maxn;
        const double *we = w + e * (int64_t)maxn;
        double s = 0.0;
        for (int j = 0; j < maxn; j++) {
            int k = ix[j];
            s += (we[j] * F[k]) * (0.5 * (q[e] + q[k]));
        }
        out[e] = s;
    }
}

/* out[e] = sum_j w[e,j] * u[eoe[e,j]]  (TRiSK tangential velocity) */
void vk_perp(int64_t ne, int maxn, const int *eoe, const double *w,
             const double *u, double *out)
{
    #pragma omp parallel for schedule(static)
    for (int64_t e = 0; e < ne; e++) {
        const int *ix = eoe + e * (int64_t)maxn;
        const double *we = w + e * (int64_t)maxn;
        double s = 0.0;
        for (int j = 0; j < maxn; j++) s += we[j] * u[ix[j]];
        out[e] = s;
    }
}

/* out[v] = sum_k kite[v,k] * h[cov[v,k]] / area[v] */
void vk_cell_to_vertex(int64_t nv, const int64_t *cov, const double *kite,
                       const double *h, const double *area, double *out)
{
    #pragma omp parallel for schedule(static)
    for (int64_t v = 0; v < nv; v++) {
        const int64_t *c = cov + 3 * v;
        const double *k = kite + 3 * v;
        out[v] = (k[0] * h[c[0]] + k[1] * h[c[1]] + k[2] * h[c[2]]) / area[v];
    }
}

/* ------------------------------------------------------------------------
 * Fused shallow-water tendency (test V3f): the whole of
 * swe.ShallowWaterSphere.tendencies in five parallel loops. Index tables are
 * int32; -1 marks an edge or vertex cut away by a regional mesh (it is
 * skipped, as the NumPy bincounts skip it). Work arrays come from the caller.
 */
void vk_swe_tend(int64_t nc, int64_t ne, int64_t nv, int maxE, int maxn,
                 const int *nEdgesOnCell, const int *edgesOnCell,
                 const int *edgeSignOnCell, const int *cellsOnEdge,
                 const int *verticesOnEdge, const int *cellsOnVertex,
                 const int *edgesOnVertex, const int *edgeSignOnVertex,
                 const double *kite, const double *areaCell,
                 const double *areaTri, const double *dc, const double *dv,
                 const int *eoe, const double *w,
                 const double *h, const double *u, const double *b,
                 const double *fv, double g,
                 double *F, double *Bc, double *q, double *qe,
                 double *dh, double *du)
{
    #pragma omp parallel
    {
        /* 1: thickness flux on edges */
        #pragma omp for schedule(static)
        for (int64_t e = 0; e < ne; e++) {
            const int *c = cellsOnEdge + 2 * e;
            F[e] = 0.5 * (h[c[0]] + h[c[1]]) * u[e];
        }
        /* 2: cells: divergence, kinetic energy, Bernoulli function */
        #pragma omp for schedule(static)
        for (int64_t i = 0; i < nc; i++) {
            const int *eo = edgesOnCell + i * (int64_t)maxE;
            const int *so = edgeSignOnCell + i * (int64_t)maxE;
            double dsum = 0.0, ke = 0.0;
            for (int k = 0; k < nEdgesOnCell[i]; k++) {
                int e = eo[k];
                if (e < 0) continue;
                dsum += so[k] * dv[e] * F[e];
                ke += 0.25 * dc[e] * dv[e] * u[e] * u[e];
            }
            dh[i] = -dsum / areaCell[i];
            Bc[i] = ke / areaCell[i] + g * (h[i] + b[i]);
        }
        /* 3: vertices: thickness, relative vorticity, potential vorticity */
        #pragma omp for schedule(static)
        for (int64_t v = 0; v < nv; v++) {
            const int *c = cellsOnVertex + 3 * v;
            const int *ev = edgesOnVertex + 3 * v;
            const int *sv = edgeSignOnVertex + 3 * v;
            const double *k = kite + 3 * v;
            double hv = (k[0] * h[c[0]] + k[1] * h[c[1]] + k[2] * h[c[2]])
                        / areaTri[v];
            double circ = 0.0;
            for (int j = 0; j < 3; j++) circ += sv[j] * dc[ev[j]] * u[ev[j]];
            q[v] = (circ / areaTri[v] + fv[v]) / hv;
        }
        /* 4: potential vorticity on edges */
        #pragma omp for schedule(static)
        for (int64_t e = 0; e < ne; e++) {
            int v0 = verticesOnEdge[2 * e], v1 = verticesOnEdge[2 * e + 1];
            double a = v0 >= 0 ? q[v0] : q[v1];
            double c = v1 >= 0 ? q[v1] : a;
            qe[e] = 0.5 * (a + c);
        }
        /* 5: momentum: PV flux minus Bernoulli gradient */
        #pragma omp for schedule(static)
        for (int64_t e = 0; e < ne; e++) {
            const int *ix = eoe + e * (int64_t)maxn;
            const double *we = w + e * (int64_t)maxn;
            double s = 0.0;
            for (int j = 0; j < maxn; j++) {
                int k = ix[j];
                s += (we[j] * F[k]) * (0.5 * (qe[e] + qe[k]));
            }
            const int *c = cellsOnEdge + 2 * e;
            du[e] = s - (Bc[c[1]] - Bc[c[0]]) / dc[e];
        }
    }
}

/* ------------------------------------------------------------------------
 * V4d: the adiabatic 3-D tendency of the Voronoi sigma core, transcribing
 * sigma_core.VoronoiSigma.tendencies (and LayerOps, sigma.py's
 * hydrostatic_geopotential and vertical_advection). Fields are (nz, n),
 * level-major, as in NumPy. Index tables are int64 and already padded as
 * LayerOps pads them: eoc == ne and v0/v1 == nv mean "dummy, value 0".
 * mode_theta: 0 = "tref", 1 = "level_mean". hyper: 0 = off, 1 = on.
 * mode (V4e): bit 1 = PGF on u, bit 2 = MASS (dpi, theta flux and its
 * vertical advection), bit 4 = SLOW (PV flux, kinetic energy, vertical
 * advection of u, both del^4 terms); 7 = the whole V4a tendency.
 * All work arrays come from the caller.
 * ---------------------------------------------------------------------- */
#include <math.h>

/* physical constants, set from src/dynamics/constants.py (one definition) */
static double RD_ = 0.0, P0_ = 0.0, KAPPA_ = 0.0;

void vk_sigma_constants(double rd, double p0, double kappa)
{
    RD_ = rd; P0_ = p0; KAPPA_ = kappa;
}

static inline double vadv_point(const double *a, const double *sd, int64_t n,
                                int nz, int k, int64_t i, const double *ds)
{
    /* sigma.vertical_advection at level k of column i: a (nz, n), sd (nz+1, n) */
    double ah_lo = (k == 0) ? a[i] : 0.5 * (a[(k - 1) * n + i] + a[k * n + i]);
    double ah_hi = (k == nz - 1) ? a[k * n + i] : 0.5 * (a[k * n + i] + a[(k + 1) * n + i]);
    double f_lo = sd[k * n + i] * ah_lo, f_hi = sd[(k + 1) * n + i] * ah_hi;
    double dflux = (f_hi - f_lo) / ds[k];
    double dsd = (sd[(k + 1) * n + i] - sd[k * n + i]) / ds[k];
    return dflux - a[k * n + i] * dsd;
}

void vk_sigma_tend(
    int nz, int64_t nc, int64_t ne, int64_t nv, int maxE, int maxn,
    /* mesh tables */
    const int64_t *c0, const int64_t *c1, const int64_t *v0, const int64_t *v1,
    const uint8_t *vmissing, const int64_t *eoc, const double *div_w,
    const double *ke_w, const int64_t *eov, const double *curl_w,
    const int64_t *cov, const double *c2v_w, const int64_t *eoe,
    const double *w, const double *dc, const double *dv, const double *area,
    const double *fv, const double *phi_s, const double *nu_e,
    const double *nu_c,
    /* levels */
    const double *sigma, const double *sigma_half, const double *ds,
    double p_top, int hyper, int mode_theta, int mode,
    /* state */
    const double *u, const double *theta, const double *pi,
    /* out */
    double *du, double *dth, double *dpi,
    /* work */
    double *pe, double *F, double *divF, double *sdot, double *p,
    double *lnp, double *T, double *phi, double *T0, double *lnpbar,
    double *piv, double *q, double *qe, double *K, double *sdot_e,
    double *Fth, double *wc1, double *wc2, double *we1, double *we2,
    double *wv1)
{
    double asum = 0.0;
    for (int64_t c = 0; c < nc; c++) asum += area[c];
    const int pgf = mode & 1, mass = mode & 2, slow = mode & 4;
    #pragma omp parallel
    {
        /* 1. pi at edges; mass flux F = pi_e u */
        #pragma omp for schedule(static)
        for (int64_t e = 0; e < ne; e++) pe[e] = 0.5 * (pi[c0[e]] + pi[c1[e]]);
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) F[k * ne + e] = pe[e] * u[k * ne + e];
        /* 2. divF; kinetic energy; pressure, ln p, T */
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                const int64_t *ix = eoc + c * (int64_t)maxE;
                const double *dw = div_w + c * (int64_t)maxE;
                const double *kw = ke_w + c * (int64_t)maxE;
                double s = 0.0, kk = 0.0;
                for (int j = 0; j < maxE; j++) {
                    int64_t e = ix[j];
                    double f = (e < ne) ? F[k * ne + e] : 0.0;
                    double ue = (e < ne) ? u[k * ne + e] : 0.0;
                    s += f * dw[j];
                    kk += (ue * ue) * kw[j];
                }
                divF[k * nc + c] = s;
                K[k * nc + c] = kk;
                double pp = p_top + sigma[k] * pi[c];
                p[k * nc + c] = pp;
                lnp[k * nc + c] = log(pp);
                T[k * nc + c] = theta[k * nc + c] * pow(pp / P0_, KAPPA_);
            }
        /* 3. columns: dpi, sigma-dot (nz+1 half levels), geopotential */
        #pragma omp for schedule(static)
        for (int64_t c = 0; c < nc; c++) {
            double total = 0.0;
            for (int k = 0; k < nz; k++) total += divF[k * nc + c] * ds[k];
            double dp = -total;
            dpi[c] = dp;
            double part = 0.0;
            sdot[c] = (-0.0 - sigma_half[0] * dp) / pi[c];
            for (int k = 0; k < nz; k++) {
                part += divF[k * nc + c] * ds[k];
                sdot[(k + 1) * nc + c] = (-part - sigma_half[k + 1] * dp) / pi[c];
            }
            if (!pgf) continue;
            int kb = nz - 1;
            phi[kb * nc + c] = phi_s[c] + RD_ * T[kb * nc + c]
                               * log((p_top + pi[c]) / p[kb * nc + c]);
            for (int k = nz - 2; k >= 0; k--) {
                double Tl = 0.5 * (T[k * nc + c] + T[(k + 1) * nc + c]);
                phi[k * nc + c] = phi[(k + 1) * nc + c]
                                  + RD_ * Tl * log(p[(k + 1) * nc + c] / p[k * nc + c]);
            }
        }
        /* 4. level means (area-weighted) of T and ln p */
        #pragma omp for schedule(static)
        for (int k = 0; k < nz; k++) {
            double s = 0.0, sl = 0.0;
            for (int64_t c = 0; c < nc; c++) {
                s += T[k * nc + c] * area[c];
                sl += lnp[k * nc + c] * area[c];
            }
            T0[k] = s / asum;
            lnpbar[k] = sl / asum;
        }
        /* 5. psi = phi + R T0 ln p into wc1; pi at vertices */
        if (pgf)
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++)
                wc1[k * nc + c] = phi[k * nc + c] + RD_ * T0[k] * lnp[k * nc + c];
        if (slow)
        #pragma omp for schedule(static)
        for (int64_t v = 0; v < nv; v++) {
            const int64_t *cv = cov + 3 * v;
            const double *kw = c2v_w + 3 * v;
            piv[v] = pi[cv[0]] * kw[0] + pi[cv[1]] * kw[1] + pi[cv[2]] * kw[2];
        }
        /* 6. potential vorticity at vertices */
        if (slow)
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t v = 0; v < nv; v++) {
                const int64_t *ev = eov + 3 * v;
                const double *cw = curl_w + 3 * v;
                double cu = u[k * ne + ev[0]] * cw[0] + u[k * ne + ev[1]] * cw[1]
                            + u[k * ne + ev[2]] * cw[2];
                q[k * nv + v] = (cu + fv[v]) / piv[v];
            }
        /* 7. edges: qe, sigma-dot at edges, theta flux */
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) {
                if (slow) {
                    double a = (v0[e] < nv) ? q[k * nv + v0[e]] : 0.0;
                    double b = (v1[e] < nv) ? q[k * nv + v1[e]] : 0.0;
                    qe[k * ne + e] = 0.5 * (a + b);
                }
                Fth[k * ne + e] = F[k * ne + e]
                    * (0.5 * (theta[k * nc + c0[e]] + theta[k * nc + c1[e]]));
            }
        if (slow)
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz + 1; k++)
            for (int64_t e = 0; e < ne; e++)
                sdot_e[k * ne + e] = 0.5 * (sdot[k * nc + c0[e]] + sdot[k * nc + c1[e]]);
        /* 8. du: PV flux - grad K + PGF - vertical advection */
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) {
                int64_t a = c0[e], b = c1[e];
                double r = 0.0;
                if (pgf) {      /* as NumPy: du = 0 - (grad psi + R Tm grad ln p) */
                    double gpsi = (wc1[k * nc + b] - wc1[k * nc + a]) / dc[e];
                    double glnp = (lnp[k * nc + b] - lnp[k * nc + a]) / dc[e];
                    double Tm = 0.5 * ((T[k * nc + a] - T0[k]) + (T[k * nc + b] - T0[k]));
                    r = r - (gpsi + (RD_ * Tm) * glnp);
                }
                if (slow) {
                    const int64_t *ix = eoe + e * (int64_t)maxn;
                    const double *we = w + e * (int64_t)maxn;
                    double qk = qe[k * ne + e], s = 0.0;
                    for (int j = 0; j < maxn; j++) {
                        int64_t m = ix[j];
                        s += (we[j] * F[k * ne + m]) * (0.5 * (qk + qe[k * ne + m]));
                    }
                    double gK = (K[k * nc + b] - K[k * nc + a]) / dc[e];
                    r = r + ((s - gK) - vadv_point(u, sdot_e, ne, nz, k, e, ds));
                }
                du[k * ne + e] = r;
            }
        /* 9. dtheta: flux form horizontally, then vertical advection */
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                if (!mass) { dth[k * nc + c] = 0.0; continue; }
                const int64_t *ix = eoc + c * (int64_t)maxE;
                const double *dw = div_w + c * (int64_t)maxE;
                double s = 0.0;
                for (int j = 0; j < maxE; j++) {
                    int64_t e = ix[j];
                    s += ((e < ne) ? Fth[k * ne + e] : 0.0) * dw[j];
                }
                dth[k * nc + c] = 0.0 + ((-(s - theta[k * nc + c] * divF[k * nc + c]) / pi[c])
                                         - vadv_point(theta, sdot, nc, nz, k, c, ds));
            }
        if (!mass) {
            #pragma omp for schedule(static)
            for (int64_t c = 0; c < nc; c++) dpi[c] = 0.0;
        }
        if (hyper && slow) {
            /* 10. del^4 on u: L = grad(div u) + rot(curl u), twice */
            for (int pass = 0; pass < 2; pass++) {
                const double *src = pass == 0 ? u : we1;
                double *dst = pass == 0 ? we1 : we2;
                #pragma omp for collapse(2) schedule(static)
                for (int k = 0; k < nz; k++)
                    for (int64_t c = 0; c < nc; c++) {
                        const int64_t *ix = eoc + c * (int64_t)maxE;
                        const double *dw = div_w + c * (int64_t)maxE;
                        double s = 0.0;
                        for (int j = 0; j < maxE; j++) {
                            int64_t e = ix[j];
                            s += ((e < ne) ? src[k * ne + e] : 0.0) * dw[j];
                        }
                        wc2[k * nc + c] = s;
                    }
                #pragma omp for collapse(2) schedule(static)
                for (int k = 0; k < nz; k++)
                    for (int64_t v = 0; v < nv; v++) {
                        const int64_t *ev = eov + 3 * v;
                        const double *cw = curl_w + 3 * v;
                        wv1[k * nv + v] = src[k * ne + ev[0]] * cw[0]
                                          + src[k * ne + ev[1]] * cw[1]
                                          + src[k * ne + ev[2]] * cw[2];
                    }
                #pragma omp for collapse(2) schedule(static)
                for (int k = 0; k < nz; k++)
                    for (int64_t e = 0; e < ne; e++) {
                        double g = (wc2[k * nc + c1[e]] - wc2[k * nc + c0[e]]) / dc[e];
                        double r = 0.0;
                        if (!vmissing[e]) {
                            double a = (v0[e] < nv) ? wv1[k * nv + v0[e]] : 0.0;
                            double b = (v1[e] < nv) ? wv1[k * nv + v1[e]] : 0.0;
                            r = -(b - a) / dv[e];
                        }
                        dst[k * ne + e] = g + r;
                    }
            }
            #pragma omp for collapse(2) schedule(static)
            for (int k = 0; k < nz; k++)
                for (int64_t e = 0; e < ne; e++)
                    du[k * ne + e] -= nu_e[e] * we2[k * ne + e];
            /* 11. del^4 on theta - reference */
            #pragma omp for collapse(2) schedule(static)
            for (int k = 0; k < nz; k++)
                for (int64_t c = 0; c < nc; c++) {
                    double th = theta[k * nc + c];
                    if (mode_theta == 1) {
                        wc1[k * nc + c] = th;          /* level mean removed below */
                    } else {
                        double x = lnp[k * nc + c], Tr;
                        if (x <= lnpbar[0]) Tr = T0[0];
                        else if (x >= lnpbar[nz - 1]) Tr = T0[nz - 1];
                        else {
                            int lo = 0, hi = nz - 1;
                            while (hi - lo > 1) {
                                int mid = (lo + hi) / 2;
                                if (lnpbar[mid] <= x) lo = mid; else hi = mid;
                            }
                            double slope = (T0[hi] - T0[lo]) / (lnpbar[hi] - lnpbar[lo]);
                            Tr = slope * (x - lnpbar[lo]) + T0[lo];
                        }
                        wc1[k * nc + c] = th - Tr * pow(P0_ / p[k * nc + c], KAPPA_);
                    }
                }
            if (mode_theta == 1) {
                #pragma omp for schedule(static)
                for (int k = 0; k < nz; k++) {
                    double s = 0.0;
                    for (int64_t c = 0; c < nc; c++) s += wc1[k * nc + c];
                    double mbar = s / (double)nc;
                    for (int64_t c = 0; c < nc; c++) wc1[k * nc + c] -= mbar;
                }
            }
            for (int pass = 0; pass < 2; pass++) {
                const double *src = pass == 0 ? wc1 : wc2;
                double *dst = pass == 0 ? wc2 : wc1;
                #pragma omp for collapse(2) schedule(static)
                for (int k = 0; k < nz; k++)
                    for (int64_t e = 0; e < ne; e++)
                        we1[k * ne + e] = (src[k * nc + c1[e]] - src[k * nc + c0[e]]) / dc[e];
                #pragma omp for collapse(2) schedule(static)
                for (int k = 0; k < nz; k++)
                    for (int64_t c = 0; c < nc; c++) {
                        const int64_t *ix = eoc + c * (int64_t)maxE;
                        const double *dw = div_w + c * (int64_t)maxE;
                        double s = 0.0;
                        for (int j = 0; j < maxE; j++) {
                            int64_t e = ix[j];
                            s += ((e < ne) ? we1[k * ne + e] : 0.0) * dw[j];
                        }
                        dst[k * nc + c] = s;
                    }
            }
            #pragma omp for collapse(2) schedule(static)
            for (int k = 0; k < nz; k++)
                for (int64_t c = 0; c < nc; c++)
                    dth[k * nc + c] -= nu_c[c] * wc1[k * nc + c];
        }
    }
}

/* ------------------------------------------------------------------------
 * V4f: all nsub forward-backward small steps of one RK stage of the split-
 * explicit scheme (sigma_regional.SplitRegionalVoronoiSigma.step), in one
 * call. Starting from (u, th, pi) = the state at the start of the large step
 * (overwritten with the result), each small step j:
 *   u  += dts (Su + PGF(pi, th) + nu_small grad(div u))
 *   th += dts (St + MASS_theta(u_new, th, pi)); pi += dts (Sp + MASS_pi)
 *   specified zone reset to lb0 + (j+1)/nsub (lb1 - lb0).
 * Operation order follows the NumPy loop (VoronoiSigma.tendencies modes
 * PGF and MASS). nu_small may be NULL (no damping).
 * ---------------------------------------------------------------------- */
void vk_sigma_small(
    int nz, int64_t nc, int64_t ne, int maxE, int nsub, double dts,
    const int64_t *c0, const int64_t *c1, const int64_t *eoc,
    const double *div_w, const double *dc, const double *area,
    const double *phi_s, const double *nu_small,
    const double *sigma, const double *sigma_half, const double *ds, double p_top,
    const double *Su, const double *St, const double *Sp,
    const uint8_t *spec_e, const uint8_t *spec_c,
    const double *ub0, const double *tb0, const double *pb0,
    const double *ub1, const double *tb1, const double *pb1,
    double *u, double *th, double *pi,
    /* work */
    double *pe, double *F, double *divF, double *sdot, double *p, double *lnp,
    double *T, double *phi, double *T0, double *psi, double *Fth, double *dvu,
    double *dpi, double *dth)
{
    double asum = 0.0;
    for (int64_t c = 0; c < nc; c++) asum += area[c];
    #pragma omp parallel
    for (int j = 0; j < nsub; j++) {
        /* --- PGF from the current pi, theta --- */
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                double pp = p_top + sigma[k] * pi[c];
                p[k * nc + c] = pp;
                lnp[k * nc + c] = log(pp);
                T[k * nc + c] = th[k * nc + c] * pow(pp / P0_, KAPPA_);
            }
        #pragma omp for schedule(static)
        for (int64_t c = 0; c < nc; c++) {
            int kb = nz - 1;
            phi[kb * nc + c] = phi_s[c] + RD_ * T[kb * nc + c]
                               * log((p_top + pi[c]) / p[kb * nc + c]);
            for (int k = nz - 2; k >= 0; k--) {
                double Tl = 0.5 * (T[k * nc + c] + T[(k + 1) * nc + c]);
                phi[k * nc + c] = phi[(k + 1) * nc + c]
                                  + RD_ * Tl * log(p[(k + 1) * nc + c] / p[k * nc + c]);
            }
        }
        #pragma omp for schedule(static)
        for (int k = 0; k < nz; k++) {
            double s = 0.0;
            for (int64_t c = 0; c < nc; c++) s += T[k * nc + c] * area[c];
            T0[k] = s / asum;
        }
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                psi[k * nc + c] = phi[k * nc + c] + RD_ * T0[k] * lnp[k * nc + c];
                if (nu_small) {             /* div u for the damping */
                    const int64_t *ix = eoc + c * (int64_t)maxE;
                    const double *dw = div_w + c * (int64_t)maxE;
                    double s = 0.0;
                    for (int m = 0; m < maxE; m++) {
                        int64_t e = ix[m];
                        s += ((e < ne) ? u[k * ne + e] : 0.0) * dw[m];
                    }
                    dvu[k * nc + c] = s;
                }
            }
        /* --- u forward --- */
        double w1 = (double)(j + 1) / (double)nsub;
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) {
                int64_t a = c0[e], b = c1[e];
                double gpsi = (psi[k * nc + b] - psi[k * nc + a]) / dc[e];
                double glnp = (lnp[k * nc + b] - lnp[k * nc + a]) / dc[e];
                double Tm = 0.5 * ((T[k * nc + a] - T0[k]) + (T[k * nc + b] - T0[k]));
                double r = 0.0 - (gpsi + (RD_ * Tm) * glnp);
                if (nu_small)
                    r = r + nu_small[e] * ((dvu[k * nc + b] - dvu[k * nc + a]) / dc[e]);
                /* the specified zone is reset after the mass step, as in NumPy */
                F[k * ne + e] = u[k * ne + e] + dts * (Su[k * ne + e] + r);
            }
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) u[k * ne + e] = F[k * ne + e];
        /* --- MASS with the new u, old pi and theta --- */
        #pragma omp for schedule(static)
        for (int64_t e = 0; e < ne; e++) pe[e] = 0.5 * (pi[c0[e]] + pi[c1[e]]);
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++) {
                double f = pe[e] * u[k * ne + e];
                F[k * ne + e] = f;
                Fth[k * ne + e] = f * (0.5 * (th[k * nc + c0[e]] + th[k * nc + c1[e]]));
            }
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                const int64_t *ix = eoc + c * (int64_t)maxE;
                const double *dw = div_w + c * (int64_t)maxE;
                double s = 0.0, sth = 0.0;
                for (int m = 0; m < maxE; m++) {
                    int64_t e = ix[m];
                    s += ((e < ne) ? F[k * ne + e] : 0.0) * dw[m];
                    sth += ((e < ne) ? Fth[k * ne + e] : 0.0) * dw[m];
                }
                divF[k * nc + c] = s;
                dth[k * nc + c] = sth;      /* div(F theta) for now */
            }
        #pragma omp for schedule(static)
        for (int64_t c = 0; c < nc; c++) {
            double total = 0.0;
            for (int k = 0; k < nz; k++) total += divF[k * nc + c] * ds[k];
            double dp = -total;
            dpi[c] = dp;
            double part = 0.0;
            sdot[c] = (-0.0 - sigma_half[0] * dp) / pi[c];
            for (int k = 0; k < nz; k++) {
                part += divF[k * nc + c] * ds[k];
                sdot[(k + 1) * nc + c] = (-part - sigma_half[k + 1] * dp) / pi[c];
            }
        }
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                double t = 0.0 + ((-(dth[k * nc + c] - th[k * nc + c] * divF[k * nc + c]) / pi[c])
                                  - vadv_point(th, sdot, nc, nz, k, c, ds));
                psi[k * nc + c] = th[k * nc + c] + dts * (St[k * nc + c] + t);  /* new theta */
            }
        #pragma omp for schedule(static)
        for (int64_t c = 0; c < nc; c++) {
            double pn = pi[c] + dts * (Sp[c] + dpi[c]);
            if (spec_c[c]) pn = pb0[c] + w1 * (pb1[c] - pb0[c]);
            dpi[c] = pn;                    /* new pi, held */
        }
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t c = 0; c < nc; c++) {
                double tn = psi[k * nc + c];
                if (spec_c[c]) {
                    double x0 = tb0[k * nc + c], x1 = tb1[k * nc + c];
                    tn = x0 + w1 * (x1 - x0);
                }
                th[k * nc + c] = tn;
            }
        #pragma omp for schedule(static)
        for (int64_t c = 0; c < nc; c++) pi[c] = dpi[c];
        #pragma omp for collapse(2) schedule(static)
        for (int k = 0; k < nz; k++)
            for (int64_t e = 0; e < ne; e++)
                if (spec_e[e]) {
                    double x0 = ub0[k * ne + e], x1 = ub1[k * ne + e];
                    u[k * ne + e] = x0 + w1 * (x1 - x0);
                }
    }
}
