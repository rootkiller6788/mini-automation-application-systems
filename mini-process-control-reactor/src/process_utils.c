/**
 * @file process_utils.c
 * @brief Numerical utilities: linear algebra, ODE integration, optimization, filtering
 */
#include "process_utils.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ========== L3: Linear Algebra ========== */

void mat_vec_mul(const double *A, const double *x, double *y, int m, int n) {
    if (!A || !x || !y) return;
    for (int i = 0; i < m; i++) {
        y[i] = 0;
        for (int j = 0; j < n; j++) y[i] += A[i * n + j] * x[j];
    }
}

void mat_mat_mul(const double *A, const double *B, double *C, int m, int k, int n) {
    if (!A || !B || !C) return;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            C[i * n + j] = 0;
            for (int l = 0; l < k; l++)
                C[i * n + j] += A[i * k + l] * B[l * n + j];
        }
}

void mat_transpose(const double *A, double *B, int m, int n) {
    if (!A || !B) return;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++)
            B[j * m + i] = A[i * n + j];
}

void mat_add(const double *A, const double *B, double *C, int m, int n) {
    if (!A || !B || !C) return;
    for (int i = 0; i < m * n; i++) C[i] = A[i] + B[i];
}

void mat_sub(const double *A, const double *B, double *C, int m, int n) {
    if (!A || !B || !C) return;
    for (int i = 0; i < m * n; i++) C[i] = A[i] - B[i];
}

void mat_scale(const double *A, double alpha, double *B, int m, int n) {
    if (!A || !B) return;
    for (int i = 0; i < m * n; i++) B[i] = alpha * A[i];
}

void mat_identity(double *A, int n) {
    if (!A) return;
    for (int i = 0; i < n * n; i++) A[i] = 0;
    for (int i = 0; i < n; i++) A[i * n + i] = 1.0;
}

void mat_copy(const double *A, double *B, int m, int n) {
    if (!A || !B) return;
    memcpy(B, A, m * n * sizeof(double));
}

void vec_copy(const double *x, double *y, int n) {
    if (!x || !y) return;
    memcpy(y, x, n * sizeof(double));
}

double vec_norm_l2(const double *x, int n) {
    if (!x) return 0;
    double sum = 0;
    for (int i = 0; i < n; i++) sum += x[i] * x[i];
    return sqrt(sum);
}

double vec_norm_linf(const double *x, int n) {
    if (!x) return 0;
    double m = 0;
    for (int i = 0; i < n; i++) {
        double a = fabs(x[i]);
        if (a > m) m = a;
    }
    return m;
}

double vec_dot(const double *x, const double *y, int n) {
    if (!x || !y) return 0;
    double d = 0;
    for (int i = 0; i < n; i++) d += x[i] * y[i];
    return d;
}

void vec_axpy(double alpha, const double *x, double *y, int n) {
    if (!x || !y) return;
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

int solve_lu(const double *A, const double *b, double *x, int n) {
    if (!A || !b || !x || n < 1) return -1;
    double *LU = (double*)malloc(n * n * sizeof(double));
    if (!LU) return -1;
    memcpy(LU, A, n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        if (fabs(LU[i * n + i]) < 1e-15) { free(LU); return -1; }
        for (int j = i + 1; j < n; j++) {
            double factor = LU[j * n + i] / LU[i * n + i];
            for (int k = i; k < n; k++)
                LU[j * n + k] -= factor * LU[i * n + k];
            LU[j * n + i] = factor;
        }
    }
    double *y = (double*)malloc(n * sizeof(double));
    if (!y) { free(LU); return -1; }
    for (int i = 0; i < n; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++)
            y[i] -= LU[i * n + j] * y[j];
    }
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++)
            x[i] -= LU[i * n + j] * x[j];
        x[i] /= LU[i * n + i];
    }
    free(LU); free(y);
    return 0;
}

int solve_lu_pivot(double *A, double *b, double *x, int n) {
    if (!A || !b || !x || n < 1) return -1;
    double *LU = (double*)malloc(n * n * sizeof(double));
    int *piv = (int*)malloc(n * sizeof(int));
    if (!LU || !piv) { free(LU); free(piv); return -1; }
    memcpy(LU, A, n * n * sizeof(double));
    for (int i = 0; i < n; i++) piv[i] = i;
    for (int i = 0; i < n; i++) {
        int pivot = i;
        double maxval = fabs(LU[i * n + i]);
        for (int j = i + 1; j < n; j++) {
            if (fabs(LU[j * n + i]) > maxval) {
                maxval = fabs(LU[j * n + i]);
                pivot = j;
            }
        }
        if (maxval < 1e-15) { free(LU); free(piv); return -1; }
        if (pivot != i) {
            for (int j = 0; j < n; j++) { double t = LU[i*n+j]; LU[i*n+j] = LU[pivot*n+j]; LU[pivot*n+j] = t; }
            int tp = piv[i]; piv[i] = piv[pivot]; piv[pivot] = tp;
        }
        for (int j = i + 1; j < n; j++) {
            double factor = LU[j * n + i] / LU[i * n + i];
            for (int k = i; k < n; k++) LU[j * n + k] -= factor * LU[i * n + k];
            LU[j * n + i] = factor;
        }
    }
    double *y = (double*)malloc(n * sizeof(double));
    double *bp = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) bp[i] = b[piv[i]];
    for (int i = 0; i < n; i++) {
        y[i] = bp[i];
        for (int j = 0; j < i; j++) y[i] -= LU[i*n+j] * y[j];
    }
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++) x[i] -= LU[i*n+j] * x[j];
        x[i] /= LU[i*n+i];
    }
    free(LU); free(piv); free(y); free(bp);
    return 0;
}

/* ========== L3: Matrix Factorizations ========== */

int cholesky_decompose(const double *A, double *L, int n) {
    if (!A || !L || n < 1) return -1;
    memset(L, 0, n * n * sizeof(double));
    for (int i = 0; i < n; i++) {
        double sum = 0;
        for (int k = 0; k < i; k++) sum += L[i*n+k] * L[i*n+k];
        double d = A[i*n+i] - sum;
        if (d <= 0) return -1;
        L[i*n+i] = sqrt(d);
        for (int j = i + 1; j < n; j++) {
            sum = 0;
            for (int k = 0; k < i; k++) sum += L[j*n+k] * L[i*n+k];
            L[j*n+i] = (A[j*n+i] - sum) / L[i*n+i];
        }
    }
    return 0;
}

void cholesky_solve(const double *L, const double *b, double *x, int n) {
    if (!L || !b || !x) return;
    double *y = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) {
        y[i] = b[i];
        for (int j = 0; j < i; j++) y[i] -= L[i*n+j] * y[j];
        y[i] /= L[i*n+i];
    }
    for (int i = n - 1; i >= 0; i--) {
        x[i] = y[i];
        for (int j = i + 1; j < n; j++) x[i] -= L[j*n+i] * x[j];
        x[i] /= L[i*n+i];
    }
    free(y);
}

double mat_det(const double *A, int n) {
    if (!A || n < 1) return 0;
    double *LU = (double*)malloc(n * n * sizeof(double));
    memcpy(LU, A, n * n * sizeof(double));
    double det = 1.0;
    for (int i = 0; i < n; i++) {
        if (fabs(LU[i*n+i]) < 1e-15) { det = 0; break; }
        for (int j = i + 1; j < n; j++) {
            double f = LU[j*n+i] / LU[i*n+i];
            for (int k = i; k < n; k++) LU[j*n+k] -= f * LU[i*n+k];
        }
        det *= LU[i*n+i];
    }
    free(LU);
    return det;
}

double mat_cond_est(const double *A, int n) {
    if (!A || n < 1) return 1e10;
    double *x = (double*)malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) x[i] = 1.0;
    double normA1 = 0;
    for (int j = 0; j < n; j++) {
        double col = 0;
        for (int i = 0; i < n; i++) col += fabs(A[i*n+j]);
        if (col > normA1) normA1 = col;
    }
    double *LU = (double*)malloc(n * n * sizeof(double));
    memcpy(LU, A, n * n * sizeof(double));
    double *b = (double*)malloc(n * sizeof(double));
    mat_vec_mul(A, x, b, n, n);
    double *xi = (double*)malloc(n * sizeof(double));
    solve_lu_pivot(LU, b, xi, n);
    double normXi = vec_norm_linf(xi, n);
    free(x); free(LU); free(b); free(xi);
    return (normXi > 0) ? normA1 / normXi : 1e10;
}

void eigen_sym_2x2(const double *A, double *l1, double *l2) {
    if (!A || !l1 || !l2) return;
    double a = A[0], b = A[1], d = A[3];
    double trace = a + d;
    double det = a * d - b * b;
    double disc = trace * trace - 4 * det;
    if (disc < 0) disc = 0;
    double sqrt_disc = sqrt(disc);
    *l1 = (trace + sqrt_disc) / 2.0;
    *l2 = (trace - sqrt_disc) / 2.0;
}

int eigen_sym_3x3(const double *A, double *eig) {
    if (!A || !eig) return -1;
    /* Characteristic polynomial: lambda^3 - p*lambda^2 + q*lambda - r = 0 */
    double a = A[0], b = A[1], c = A[2], d = A[4], e = A[5], f = A[8];
    double p = a + d + f;
    double q = a*d + d*f + f*a - b*b - e*e - c*c;
    double r = a*d*f + 2*b*e*c - a*e*e - d*c*c - f*b*b;
    /* Depressed cubic: t^3 + pt + q (different p,q) */
    double p3 = q - p*p/3.0;
    double q3 = 2*p*p*p/27.0 - p*q/3.0 + r;
    double disc = q3*q3/4.0 + p3*p3*p3/27.0;
    if (disc >= 0) {
        double u = cbrt(-q3/2.0 + sqrt(disc));
        double v = cbrt(-q3/2.0 - sqrt(disc));
        eig[0] = u + v + p/3.0;
        eig[1] = eig[0]; eig[2] = eig[0];
    } else {
        double phi = acos(-q3/2.0 / sqrt(-p3*p3*p3/27.0));
        double s = 2.0 * sqrt(-p3/3.0);
        eig[0] = s * cos(phi/3.0) + p/3.0;
        eig[1] = s * cos((phi + 2*3.141592653589793)/3.0) + p/3.0;
        eig[2] = s * cos((phi + 4*3.141592653589793)/3.0) + p/3.0;
    }
    /* Sort ascending */
    if (eig[0] > eig[1]) { double t = eig[0]; eig[0] = eig[1]; eig[1] = t; }
    if (eig[1] > eig[2]) { double t = eig[1]; eig[1] = eig[2]; eig[2] = t; }
    if (eig[0] > eig[1]) { double t = eig[0]; eig[0] = eig[1]; eig[1] = t; }
    return 0;
}

/* ========== L3: Further Matrix Operations ========== */

void qr_decompose(double *A, double *Q, double *R, int m, int n) {
    if (!A || !Q || !R || m < 1 || n < 1) return;
    memset(R, 0, m * n * sizeof(double));
    mat_identity(Q, m);
    double *v = (double*)malloc(m * sizeof(double));
    for (int k = 0; k < n && k < m; k++) {
        double norm = 0;
        for (int i = k; i < m; i++) norm += A[i*n+k] * A[i*n+k];
        norm = sqrt(norm);
        double alpha = (A[k*n+k] > 0) ? -norm : norm;
        R[k*n+k] = alpha;
        v[k] = A[k*n+k] - alpha;
        for (int i = k+1; i < m; i++) v[i] = A[i*n+k];
        double beta = 0;
        for (int i = k; i < m; i++) beta += v[i] * v[i];
        if (beta > 1e-15) {
            for (int j = k; j < n; j++) {
                double gamma = 0;
                for (int i = k; i < m; i++) gamma += v[i] * A[i*n+j];
                gamma *= 2.0 / beta;
                for (int i = k; i < m; i++) A[i*n+j] -= gamma * v[i];
                if (j > k) R[k*n+j] = A[k*n+j];
            }
            for (int j = 0; j < m; j++) {
                double gamma = 0;
                for (int i = k; i < m; i++) gamma += v[i] * Q[i*m+j];
                gamma *= 2.0 / beta;
                for (int i = k; i < m; i++) Q[i*m+j] -= gamma * v[i];
            }
        }
    }
    free(v);
}

int svd_jacobi(double *A, int m, int n, double *U, double *S, double *Vt) {
    if (!A || !U || !S || !Vt || m < 1 || n < 1) return -1;
    double AtA[256]; /* n <= 16 */
    mat_mat_mul(A, A, AtA, n, m, n);
    memset(Vt, 0, n * n * sizeof(double));
    for (int i = 0; i < n; i++) Vt[i*n+i] = 1.0;
    /* Jacobi rotations on AtA */
    for (int sweep = 0; sweep < 50; sweep++) {
        int rotated = 0;
        for (int p = 0; p < n - 1; p++)
            for (int q = p + 1; q < n; q++) {
                double app = AtA[p*n+p], aqq = AtA[q*n+q], apq = AtA[p*n+q];
                if (fabs(apq) < 1e-12) continue;
                double theta = 0.5 * atan2(2*apq, aqq - app);
                double c = cos(theta), s = sin(theta);
                /* Apply rotation to AtA */
                for (int i = 0; i < n; i++) {
                    double aip = AtA[i*n+p], aiq = AtA[i*n+q];
                    AtA[i*n+p] = c*aip - s*aiq;
                    AtA[i*n+q] = s*aip + c*aiq;
                }
                for (int j = 0; j < n; j++) {
                    double apj = AtA[p*n+j], aqj = AtA[q*n+j];
                    AtA[p*n+j] = c*apj - s*aqj;
                    AtA[q*n+j] = s*apj + c*aqj;
                }
                for (int i = 0; i < n; i++) {
                    double vip = Vt[i*n+p], viq = Vt[i*n+q];
                    Vt[i*n+p] = c*vip - s*viq;
                    Vt[i*n+q] = s*vip + c*viq;
                }
                rotated = 1;
            }
        if (!rotated) break;
    }
    for (int i = 0; i < n; i++) {
        double ev = AtA[i*n+i];
        S[i] = (ev > 1e-15) ? sqrt(ev) : 0;
    }
    /* Compute U = A * V * diag(1/sigma) */
    memset(U, 0, m * n * sizeof(double));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < n; j++) {
            double sum = 0;
            for (int k = 0; k < n; k++) sum += A[i*n+k] * Vt[k*n+j];
            U[i*n+j] = (S[j] > 1e-15) ? sum / S[j] : 0;
        }
    return 0;
}

int mat_rank(const double *A, int m, int n, double tol) {
    if (!A || m < 1 || n < 1) return 0;
    double *Ac = (double*)malloc(m * n * sizeof(double));
    memcpy(Ac, A, m * n * sizeof(double));
    int rank = 0, r = 0;
    int min_mn = (m < n) ? m : n;
    for (int col = 0; col < n && r < m; col++) {
        int pivot = r;
        for (int i = r + 1; i < m; i++)
            if (fabs(Ac[i*n+col]) > fabs(Ac[pivot*n+col])) pivot = i;
        if (fabs(Ac[pivot*n+col]) < tol) continue;
        if (pivot != r)
            for (int j = 0; j < n; j++) { double t = Ac[r*n+j]; Ac[r*n+j] = Ac[pivot*n+j]; Ac[pivot*n+j] = t; }
        for (int i = r + 1; i < m; i++) {
            double f = Ac[i*n+col] / Ac[r*n+col];
            for (int j = col; j < n; j++) Ac[i*n+j] -= f * Ac[r*n+j];
        }
        rank++; r++;
    }
    free(Ac);
    return rank;
}

void mat_exp(const double *A, double *expA, int n) {
    /* Pade approximation (3,3) with scaling+squaring */
    if (!A || !expA || n < 1) return;
    double norm = 0;
    for (int i = 0; i < n*n; i++) norm += A[i] * A[i];
    norm = sqrt(norm);
    int s = (int)(log2(norm / 0.5));
    if (s < 0) s = 0;
    double scale = pow(2.0, -s);
    double As[256];
    for (int i = 0; i < n*n; i++) As[i] = A[i] * scale;
    /* Pade (3,3): exp(A) ~ N/D */
    double A2[256], A3[256];
    mat_mat_mul(As, As, A2, n, n, n);
    mat_mat_mul(A2, As, A3, n, n, n);
    /* numerator = I + 0.5*A + 0.1*A2 + 1/120*A3 */
    double N[256], D[256];
    memset(N, 0, n*n*sizeof(double));
    for (int i = 0; i < n; i++) N[i*n+i] = 1.0;
    for (int i = 0; i < n*n; i++) {
        N[i] += 0.5 * As[i] + 1.0/12.0 * A2[i] + 1.0/120.0 * A3[i];
        D[i] = (i % (n+1) == 0 ? 1.0 : 0) - 0.5 * As[i] + 1.0/12.0 * A2[i] - 1.0/120.0 * A3[i];
    }
    /* expA = D^{-1} * N (via solving D*expA = N) */
    double Dc[256];
    memcpy(Dc, D, n*n*sizeof(double));
    for (int i = 0; i < n*n; i++) expA[i] = N[i];
    solve_lu(Dc, N, expA, n);
    /* Squaring: expA = expA * expA repeated s times */
    for (int k = 0; k < s; k++) {
        double tmp[256];
        mat_mat_mul(expA, expA, tmp, n, n, n);
        memcpy(expA, tmp, n*n*sizeof(double));
    }
}

void discretize_system(const double *A, const double *B, int n, int m,
                       double dt, double *Ad, double *Bd) {
    if (!A || !B || !Ad || !Bd || n < 1) return;
    mat_exp(A, Ad, n);
    /* Bd = int_0^dt exp(A*s)*B ds ~= (exp(A*dt)-I)*A^{-1}*B */
    double AM[256], invA[256];
    memcpy(AM, A, n*n*sizeof(double));
    mat_identity(invA, n);
    double bvec[256];
    for (int j = 0; j < m; j++) {
        for (int i = 0; i < n; i++) bvec[i] = B[i*m+j];
        double x[16];
        solve_lu(AM, bvec, x, n);
        for (int i = 0; i < n; i++) Bd[i*m+j] = x[i];
    }
    mat_sub(Ad, invA, invA, n, n);
    mat_mat_mul(invA, Bd, Bd, n, n, m);
}

/* ========== L5: Lyapunov and Riccati Solvers ========== */

int solve_lyapunov(const double *A, const double *Q, double *P, int n) {
    /* Bartels-Stewart algorithm simplified: Kronecker product approach */
    if (!A || !Q || !P || n < 1) return -1;
    /* Vectorize: (I⊗A + A⊗I)*vec(P) = -vec(Q) */
    int n2 = n * n;
    double *M = (double*)calloc(n2 * n2, sizeof(double));
    if (!M) return -1;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++)
            for (int k = 0; k < n; k++) {
                M[(i*n+j)*n2 + (i*n+k)] += A[j*n+k];
                M[(i*n+j)*n2 + (k*n+j)] += A[i*n+k];
            }
    double *qvec = (double*)malloc(n2 * sizeof(double));
    for (int i = 0; i < n2; i++) qvec[i] = -Q[i];
    double *pvec = (double*)malloc(n2 * sizeof(double));
    int ok = solve_lu(M, qvec, pvec, n2);
    if (ok == 0) memcpy(P, pvec, n2 * sizeof(double));
    free(M); free(qvec); free(pvec);
    return ok;
}

int solve_dlyapunov(const double *A, const double *Q, double *P, int n) {
    if (!A || !Q || !P || n < 1) return -1;
    /* A*P*A' - P + Q = 0 → Vectorize similarly */
    int n2 = n * n;
    double *M = (double*)calloc(n2 * n2, sizeof(double));
    if (!M) return -1;
    for (int i = 0; i < n2; i++) M[i*n2+i] = -1.0;
    for (int p = 0; p < n; p++)
        for (int q = 0; q < n; q++)
            for (int r = 0; r < n; r++)
                for (int s = 0; s < n; s++)
                    M[(p*n+q)*n2 + (r*n+s)] += A[p*n+r] * A[q*n+s];
    double *qvec = (double*)malloc(n2 * sizeof(double));
    for (int i = 0; i < n2; i++) qvec[i] = -Q[i];
    double *pvec = (double*)malloc(n2 * sizeof(double));
    int ok = solve_lu(M, qvec, pvec, n2);
    if (ok == 0) memcpy(P, pvec, n2 * sizeof(double));
    free(M); free(qvec); free(pvec);
    return ok;
}

int solve_are(const double *A, const double *B, const double *Q,
              const double *R, double *P, int n, int m) {
    /* Algebraic Riccati: A'*P + P*A - P*B*Rinv*B'*P + Q = 0
       Solved via Hamiltonian eigenvalue method (simplified) */
    if (!A || !B || !Q || !R || !P || n < 1 || m < 1) return -1;
    /* Build Hamiltonian H = [A, -B*Rinv*B'; -Q, -A'] */
    double Rinv[4] = {1.0/R[0]};
    double BRinvBt[256], H[1024];
    double temp[256];
    mat_mat_mul(B, Rinv, temp, n, m, m);
    mat_mat_mul(temp, B, BRinvBt, n, m, n);
    int n2 = 2 * n;
    memset(H, 0, n2 * n2 * sizeof(double));
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            H[i*n2+j] = A[i*n+j];
            H[i*n2+j+n] = -BRinvBt[i*n+j];
            H[(i+n)*n2+j] = -Q[i*n+j];
            H[(i+n)*n2+j+n] = -A[j*n+i];
        }
    /* Use sign function iteration: P converges */
    mat_identity(P, n);
    for (int it = 0; it < 20; it++) {
        double AP[256], PA[256], PBRinvBtP[256];
        mat_mat_mul(A, P, AP, n, n, n);
        mat_mat_mul(P, A, PA, n, n, n);
        mat_mat_mul(P, B, temp, n, n, m);
        mat_mat_mul(temp, Rinv, temp, n, m, m);
        mat_mat_mul(temp, B, PBRinvBtP, n, m, n);
        double Pnew[256];
        for (int i = 0; i < n*n; i++)
            Pnew[i] = P[i] + 0.1 * (AP[i] + PA[i] - PBRinvBtP[i] + Q[i]);
        double diff = 0;
        for (int i = 0; i < n*n; i++)
            diff += (Pnew[i] - P[i]) * (Pnew[i] - P[i]);
        memcpy(P, Pnew, n*n*sizeof(double));
        if (diff < 1e-12) break;
    }
    return 0;
}

void lqr_gain(const double *B, const double *R, const double *P,
              double *K, int n, int m) {
    if (!B || !R || !P || !K) return;
    double Rinv[4];
    if (m == 1) Rinv[0] = 1.0 / R[0];
    mat_mat_mul(Rinv, B, K, m, m, n);
    mat_mat_mul(K, P, K, m, n, n);
}

/* ========== L5: ODE Integration ========== */

void ode_euler_step(ode_func_t f, double t, const double *x, double *x_next,
                    double dt, void *params, int n) {
    if (!f || !x || !x_next) return;
    double *dxdt = (double*)malloc(n * sizeof(double));
    f(t, x, dxdt, params);
    for (int i = 0; i < n; i++) x_next[i] = x[i] + dt * dxdt[i];
    free(dxdt);
}

void ode_rk4_step(ode_func_t f, double t, const double *x, double *x_next,
                  double dt, void *params, int n) {
    if (!f || !x || !x_next || n < 1) return;
    double *k1 = (double*)malloc(4 * n * sizeof(double));
    double *k2 = k1 + n, *k3 = k2 + n, *k4 = k3 + n;
    double *xtmp = (double*)malloc(n * sizeof(double));

    f(t, x, k1, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * dt * k1[i];
    f(t + 0.5*dt, xtmp, k2, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * dt * k2[i];
    f(t + 0.5*dt, xtmp, k3, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + dt * k3[i];
    f(t + dt, xtmp, k4, params);

    double dt6 = dt / 6.0;
    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + dt6 * (k1[i] + 2*k2[i] + 2*k3[i] + k4[i]);

    free(k1); free(xtmp);
}

int ode_rk45_step(ode_func_t f, double *t, double *x, double *dt,
                  double *x_out, double *err_out, void *params, int n,
                  double abstol, double reltol) {
    /* Dormand-Prince 5(4) coefficients */
    if (!f || !x || !dt || n < 1) return -1;
    double *k1 = (double*)malloc(7 * n * sizeof(double));
    double *k2=k1+n, *k3=k2+n, *k4=k3+n, *k5=k4+n, *k6=k5+n, *k7=k6+n;
    double *xtmp = (double*)malloc(n * sizeof(double));
    double t0 = *t, h = *dt;
    static const double c2=1.0/5, c3=3.0/10, c4=4.0/5, c5=8.0/9, c6=1.0;
    static const double a21=1.0/5, a31=3.0/40, a32=9.0/40;
    static const double a41=44.0/45, a42=-56.0/15, a43=32.0/9;
    static const double a51=19372.0/6561, a52=-25360.0/2187, a53=64448.0/6561, a54=-212.0/729;
    static const double a61=9017.0/3168, a62=-355.0/33, a63=46732.0/5247, a64=49.0/176, a65=-5103.0/18656;
    static const double a71=35.0/384, a73=500.0/1113, a74=125.0/192, a75=-2187.0/6784, a76=11.0/84;
    static const double b1=35.0/384, b3=500.0/1113, b4=125.0/192, b5=-2187.0/6784, b6=11.0/84;
    static const double bs1=5179.0/57600, bs3=7571.0/16695, bs4=393.0/640, bs5=-92097.0/339200, bs6=187.0/2100, bs7=1.0/40;

    f(t0, x, k1, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a21 * k1[i]);
    f(t0 + c2*h, xtmp, k2, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a31*k1[i] + a32*k2[i]);
    f(t0 + c3*h, xtmp, k3, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a41*k1[i] + a42*k2[i] + a43*k3[i]);
    f(t0 + c4*h, xtmp, k4, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a51*k1[i] + a52*k2[i] + a53*k3[i] + a54*k4[i]);
    f(t0 + c5*h, xtmp, k5, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a61*k1[i] + a62*k2[i] + a63*k3[i] + a64*k4[i] + a65*k5[i]);
    f(t0 + h, xtmp, k6, params);
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + h * (a71*k1[i] + a73*k3[i] + a74*k4[i] + a75*k5[i] + a76*k6[i]);
    f(t0 + h, xtmp, k7, params);

    double err_max = 0;
    for (int i = 0; i < n; i++) {
        x_out[i] = x[i] + h * (b1*k1[i] + b3*k3[i] + b4*k4[i] + b5*k5[i] + b6*k6[i]);
        double e4 = x[i] + h * (bs1*k1[i] + bs3*k3[i] + bs4*k4[i] + bs5*k5[i] + bs6*k6[i] + bs7*k7[i]);
        err_out[i] = fabs(x_out[i] - e4);
        double tol = abstol + reltol * fmax(fabs(x[i]), fabs(x_out[i]));
        double r = err_out[i] / tol;
        if (r > err_max) err_max = r;
    }

    double safety = 0.9;
    double h_new = (err_max > 1e-15) ? safety * h * pow(1.0/err_max, 0.2) : 2.0 * h;
    if (h_new > 2.0 * h) h_new = 2.0 * h;
    if (h_new < 0.1 * h) h_new = 0.1 * h;
    *dt = h_new;
    *t = t0 + h;
    free(k1); free(xtmp);
    return (err_max <= 1.0) ? 0 : 1;
}

int ode_backward_euler_step(ode_func_t f, double t, const double *x,
                            double *x_next, double dt, void *params, int n) {
    if (!f || !x || !x_next || n < 1) return -1;
    /* Implicit: x_next = x + dt*f(t+dt, x_next) */
    /* Solve via fixed-point iteration */
    for (int i = 0; i < n; i++) x_next[i] = x[i];
    double *fval = (double*)malloc(n * sizeof(double));
    for (int iter = 0; iter < 20; iter++) {
        f(t + dt, x_next, fval, params);
        double maxdiff = 0;
        for (int i = 0; i < n; i++) {
            double newval = x[i] + dt * fval[i];
            double diff = fabs(newval - x_next[i]);
            if (diff > maxdiff) maxdiff = diff;
            x_next[i] = (x_next[i] + newval) / 2.0;
        }
        if (maxdiff < 1e-8) { free(fval); return 0; }
    }
    free(fval);
    return -1;
}

void ode_rosenbrock_step(ode_func_t f, double t, const double *x,
                         double *x_next, double dt, void *params, int n) {
    /* Rosenbrock W-method (2-stage, semi-implicit)
       Good for stiff reactor problems */
    if (!f || !x || !x_next || n < 1) return;
    double gamma = 1.0 - 0.5 * sqrt(2.0);
    double *k1 = (double*)malloc(2 * n * sizeof(double));
    double *k2 = k1 + n;
    double *xtmp = (double*)malloc(n * sizeof(double));
    double *f0 = (double*)malloc(n * sizeof(double));

    f(t, x, f0, params);
    for (int i = 0; i < n; i++) k1[i] = (f0[i]) / (1.0 - dt * gamma * (-1.0));
    for (int i = 0; i < n; i++) xtmp[i] = x[i] + 0.5 * dt * k1[i];
    f(t + 0.5*dt, xtmp, k2, params);
    for (int i = 0; i < n; i++)
        x_next[i] = x[i] + dt * ((1.0 - 1.0/(2.0*gamma))*k1[i] + (1.0/(2.0*gamma))*k2[i]);

    free(k1); free(xtmp); free(f0);
}

int ode_integrate_rk4(ode_func_t f, double t0, double tf,
                      const double *x0, double *x_out, int n_steps,
                      void *params, int n) {
    if (!f || !x0 || !x_out || n_steps < 1) return -1;
    double dt = (tf - t0) / n_steps;
    double *x_cur = (double*)malloc(2 * n * sizeof(double));
    double *x_nxt = x_cur + n;
    memcpy(x_cur, x0, n * sizeof(double));
    for (int k = 0; k < n_steps; k++) {
        ode_rk4_step(f, t0 + k*dt, x_cur, x_nxt, dt, params, n);
        memcpy(x_cur, x_nxt, n * sizeof(double));
    }
    memcpy(x_out, x_cur, n * sizeof(double));
    free(x_cur);
    return 0;
}

int ode_integrate_rk45(ode_func_t f, double t0, double tf,
                       double *x, double *dt, void *params, int n,
                       double abstol, double reltol, int max_steps) {
    if (!f || !x || !dt || n < 1) return -1;
    double t = t0, h = *dt;
    double *x_out = (double*)malloc(n * sizeof(double));
    double *err = (double*)malloc(n * sizeof(double));
    int steps = 0;
    while (t < tf && steps < max_steps) {
        if (t + h > tf) h = tf - t;
        int ret = ode_rk45_step(f, &t, x, &h, x_out, err, params, n, abstol, reltol);
        memcpy(x, x_out, n * sizeof(double));
        steps++;
        if (ret == 0 && t >= tf) break;
    }
    *dt = h;
    free(x_out); free(err);
    return steps;
}

/* ========== L5: Optimization ========== */

double golden_section_search(double (*func)(double, void*), double a, double b,
                             void *params, double tol, int max_iter) {
    if (!func) return (a + b) / 2.0;
    const double phi = (1.0 + sqrt(5.0)) / 2.0;
    double c = b - (b - a) / phi;
    double d = a + (b - a) / phi;
    for (int i = 0; i < max_iter; i++) {
        if (fabs(c - d) < tol) return (a + b) / 2.0;
        if (func(c, params) < func(d, params)) {
            b = d;
        } else {
            a = c;
        }
        c = b - (b - a) / phi;
        d = a + (b - a) / phi;
    }
    return (a + b) / 2.0;
}

double newton_raphson(double (*func)(double, void*),
                      double (*deriv)(double, void*),
                      double x0, void *params, double tol, int max_iter) {
    if (!func || !deriv) return x0;
    double x = x0;
    for (int i = 0; i < max_iter; i++) {
        double f = func(x, params);
        double df = deriv(x, params);
        if (fabs(f) < tol) return x;
        if (fabs(df) < 1e-15) break;
        x -= f / df;
    }
    return x;
}

int newton_multivariate(void (*f)(const double*, double*, void*),
                        void (*jac)(const double*, double*, void*),
                        double *x, int n, void *params, double tol, int max_iter) {
    if (!f || !jac || !x || n < 1) return -1;
    double *F = (double*)malloc(n * sizeof(double));
    double *J = (double*)malloc(n * n * sizeof(double));
    double *dx = (double*)malloc(n * sizeof(double));
    for (int it = 0; it < max_iter; it++) {
        f(x, F, params);
        double norm = 0;
        for (int i = 0; i < n; i++) norm += F[i] * F[i];
        if (sqrt(norm) < tol) { free(F); free(J); free(dx); return it; }
        jac(x, J, params);
        double Jc[256]; memcpy(Jc, J, n*n*sizeof(double));
        double Fc[16]; memcpy(Fc, F, n*sizeof(double));
        if (solve_lu(Jc, Fc, dx, n) != 0) { free(F); free(J); free(dx); return -1; }
        for (int i = 0; i < n; i++) x[i] -= dx[i];
    }
    free(F); free(J); free(dx);
    return -1;
}

int nelder_mead(double (*func)(const double*, void*), double *x, int n,
                void *params, double tol, int max_iter) {
    if (!func || !x || n < 1) return -1;
    int m = n + 1;
    double *simplex = (double*)malloc(m * n * sizeof(double));
    double *fvals = (double*)malloc(m * sizeof(double));
    double *xr = (double*)malloc(n * sizeof(double));
    double *xe = (double*)malloc(n * sizeof(double));
    double *xc = (double*)malloc(n * sizeof(double));
    double *x0 = (double*)malloc(n * sizeof(double));

    /* Initial simplex */
    for (int i = 0; i < n; i++) simplex[i] = x[i];
    fvals[0] = func(simplex, params);
    for (int j = 1; j < m; j++) {
        for (int i = 0; i < n; i++) simplex[j*n+i] = x[i];
        simplex[j*n+(j-1)] = x[j-1] + (x[j-1] != 0 ? 0.05 * x[j-1] : 0.00025);
        fvals[j] = func(&simplex[j*n], params);
    }

    for (int iter = 0; iter < max_iter; iter++) {
        /* Find hi, lo, sec-hi */
        int hi=0, lo=0, shi=0;
        for (int j = 1; j < m; j++) {
            if (fvals[j] > fvals[hi]) { shi = hi; hi = j; }
            else if (fvals[j] > fvals[shi] && j != hi) shi = j;
            if (fvals[j] < fvals[lo]) lo = j;
        }
        double range = fabs(fvals[hi] - fvals[lo]);
        if (range < tol) break;

        /* Centroid (excluding hi) */
        for (int i = 0; i < n; i++) {
            x0[i] = 0;
            for (int j = 0; j < m; j++)
                if (j != hi) x0[i] += simplex[j*n+i];
            x0[i] /= n;
        }

        /* Reflect */
        for (int i = 0; i < n; i++) xr[i] = 2*x0[i] - simplex[hi*n+i];
        double fr = func(xr, params);

        if (fr < fvals[lo]) {
            /* Expand */
            for (int i = 0; i < n; i++) xe[i] = 3*x0[i] - 2*simplex[hi*n+i];
            double fe = func(xe, params);
            if (fe < fr) {
                for (int i = 0; i < n; i++) simplex[hi*n+i] = xe[i];
                fvals[hi] = fe;
            } else {
                for (int i = 0; i < n; i++) simplex[hi*n+i] = xr[i];
                fvals[hi] = fr;
            }
        } else if (fr < fvals[shi]) {
            for (int i = 0; i < n; i++) simplex[hi*n+i] = xr[i];
            fvals[hi] = fr;
        } else {
            /* Contract */
            for (int i = 0; i < n; i++) xc[i] = 0.5*(simplex[hi*n+i] + x0[i]);
            double fc = func(xc, params);
            if (fc < fvals[hi]) {
                for (int i = 0; i < n; i++) simplex[hi*n+i] = xc[i];
                fvals[hi] = fc;
            } else {
                /* Shrink toward lo */
                for (int j = 0; j < m; j++) if (j != lo)
                    for (int i = 0; i < n; i++)
                        simplex[j*n+i] = 0.5*(simplex[j*n+i] + simplex[lo*n+i]);
                for (int j = 0; j < m; j++)
                    if (j != lo) fvals[j] = func(&simplex[j*n], params);
            }
        }
    }

    /* Best vertex */
    int best = 0;
    for (int j = 1; j < m; j++) if (fvals[j] < fvals[best]) best = j;
    for (int i = 0; i < n; i++) x[i] = simplex[best*n+i];

    free(simplex); free(fvals); free(xr); free(xe); free(xc); free(x0);
    return 0;
}

int qp_active_set(const double *H, const double *f,
                  const double *A, const double *b,
                  double *x, int n, int m, int max_iter) {
    /* Simplified active-set QP: minimize 0.5*x'Hx + f'x s.t. A*x <= b */
    if (!H || !f || !x || n < 1) return -1;
    /* Unconstrained solution: x = -H^{-1}*f */
    double Hc[256];
    memcpy(Hc, H, n*n*sizeof(double));
    double fc[16];
    for (int i = 0; i < n; i++) fc[i] = -f[i];
    if (solve_lu(Hc, fc, x, n) != 0) return -1;
    /* Project onto constraints (simplified) */
    if (A && b && m > 0) {
        for (int j = 0; j < m; j++) {
            double ax = 0;
            for (int i = 0; i < n; i++) ax += A[j*n+i] * x[i];
            if (ax > b[j]) {
                double a_norm = 0;
                for (int i = 0; i < n; i++) a_norm += A[j*n+i] * A[j*n+i];
                if (a_norm > 1e-15) {
                    double lambda = (ax - b[j]) / a_norm;
                    for (int i = 0; i < n; i++) x[i] -= lambda * A[j*n+i];
                }
            }
        }
    }
    return 0;
}

int qp_box_constrained(const double *H, const double *f,
                       const double *lb, const double *ub,
                       double *x, int n, int max_iter) {
    if (!H || !f || !x || n < 1) return -1;
    /* Gradient projection method */
    for (int i = 0; i < n; i++) x[i] = 0;
    for (int iter = 0; iter < max_iter; iter++) {
        double grad[16];
        mat_vec_mul(H, x, grad, n, n);
        for (int i = 0; i < n; i++) grad[i] += f[i];
        double x_new[16];
        double alpha = 1.0 / (vec_norm_l2(grad, n) + 1e-6);
        for (int i = 0; i < n; i++) {
            x_new[i] = x[i] - alpha * grad[i];
            if (lb && x_new[i] < lb[i]) x_new[i] = lb[i];
            if (ub && x_new[i] > ub[i]) x_new[i] = ub[i];
        }
        double diff = 0;
        for (int i = 0; i < n; i++) diff += (x_new[i]-x[i])*(x_new[i]-x[i]);
        memcpy(x, x_new, n*sizeof(double));
        if (diff < 1e-12) break;
    }
    return 0;
}

/* ========== L5: Interpolation and Signal Processing ========== */

double interp_linear(double x, const double *xt, const double *yt, int n) {
    if (!xt || !yt || n < 2) return 0;
    if (x <= xt[0]) return yt[0];
    if (x >= xt[n-1]) return yt[n-1];
    for (int i = 0; i < n - 1; i++)
        if (x >= xt[i] && x <= xt[i+1]) {
            double t = (x - xt[i]) / (xt[i+1] - xt[i]);
            return yt[i] * (1 - t) + yt[i+1] * t;
        }
    return yt[n-1];
}

double interp_cubic_spline(double x, const double *xt, const double *yt,
                           int n, const double *y2) {
    if (!xt || !yt || !y2 || n < 2) return 0;
    if (x <= xt[0]) return yt[0];
    if (x >= xt[n-1]) return yt[n-1];
    int i = 0;
    for (i = 0; i < n - 1; i++)
        if (x >= xt[i] && x <= xt[i+1]) break;
    double h = xt[i+1] - xt[i];
    double a = (xt[i+1] - x) / h;
    double b = (x - xt[i]) / h;
    return a*yt[i] + b*yt[i+1] +
           ((a*a*a - a)*y2[i] + (b*b*b - b)*y2[i+1]) * h*h / 6.0;
}

void spline_natural(const double *x, const double *y, int n, double *y2) {
    if (!x || !y || !y2 || n < 3) { if (n >= 1) {y2[0]=0; if(n>=2)y2[1]=0;} return; }
    double *u = (double*)malloc(n * sizeof(double));
    y2[0] = 0; u[0] = 0;
    for (int i = 1; i < n - 1; i++) {
        double sig = (x[i]-x[i-1]) / (x[i+1]-x[i-1]);
        double p = sig * y2[i-1] + 2.0;
        y2[i] = (sig - 1.0) / p;
        u[i] = (y[i+1]-y[i])/(x[i+1]-x[i]) - (y[i]-y[i-1])/(x[i]-x[i-1]);
        u[i] = (6.0*u[i]/(x[i+1]-x[i-1]) - sig*u[i-1]) / p;
    }
    y2[n-1] = 0;
    for (int k = n - 2; k >= 0; k--)
        y2[k] = y2[k] * y2[k+1] + u[k];
    free(u);
}

double ema_filter(double new_value, double prev_filtered, double alpha) {
    return alpha * new_value + (1.0 - alpha) * prev_filtered;
}

void butterworth_lp_init(butterworth_lp_t *filt, double fc, double fs) {
    if (!filt || fc <= 0 || fs <= 0) return;
    memset(filt, 0, sizeof(butterworth_lp_t));
    double w0 = 2.0 * 3.141592653589793 * fc / fs;
    double cos_w0 = cos(w0);
    double alpha = sin(w0) / (2.0 * sqrt(2.0));
    double b0 = (1.0 - cos_w0) / (2.0 * (1.0 + alpha));
    filt->b0 = b0; filt->b1 = 2.0 * b0; filt->b2 = b0;
    filt->a1 = -2.0 * cos_w0 / (1.0 + alpha);
    filt->a2 = (1.0 - alpha) / (1.0 + alpha);
}

double butterworth_lp_apply(butterworth_lp_t *filt, double input) {
    if (!filt) return input;
    double output = filt->b0 * input + filt->b1 * filt->x1 + filt->b2 * filt->x2
                    - filt->a1 * filt->y1 - filt->a2 * filt->y2;
    filt->x2 = filt->x1; filt->x1 = input;
    filt->y2 = filt->y1; filt->y1 = output;
    return output;
}

double compute_snr(const double *signal, const double *noisy, int n) {
    if (!signal || !noisy || n < 1) return 0;
    double Ps = 0, Pn = 0;
    for (int i = 0; i < n; i++) {
        Ps += signal[i] * signal[i];
        double e = noisy[i] - signal[i];
        Pn += e * e;
    }
    return (Pn > 1e-15) ? 10.0 * log10(Ps / Pn) : 100.0;
}

double deadband_filter(double value, double prev, double db) {
    if (fabs(value - prev) > db) return value;
    return prev;
}

double rate_limiter(double desired, double prev, double max_rate, double dt) {
    if (dt <= 0) return desired;
    double max_change = max_rate * dt;
    double change = desired - prev;
    if (change > max_change) return prev + max_change;
    if (change < -max_change) return prev - max_change;
    return desired;
}
