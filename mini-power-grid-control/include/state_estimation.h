/**
 * state_estimation.h
 *
 * Power System State Estimation (SE).
 * Implements Weighted Least Squares (WLS) estimation, bad data
 * detection, and observability analysis for power grids.
 *
 * Knowledge coverage:
 *   L1: Measurement types, SEEstimator struct, state vector definition
 *   L2: Observability, redundancy, bad data concept
 *   L3: WLS optimization, Jacobian (H), Gain matrix (G = H^T*W*H)
 *   L4: Gauss-Markov theorem, chi-squared test for bad data
 *   L5: WLS iterative algorithm, normalized residual test
 *   L6: IEEE 14-bus state estimation benchmark
 *   L8: Largest normalized residual (LNR) test for bad data
 *
 * Reference: Abur & Gomez-Exposito, "Power System State Estimation:
 *   Theory and Implementation" (2004).
 */

#ifndef STATE_ESTIMATION_H
#define STATE_ESTIMATION_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define SE_MAX_BUSES   300
#define SE_MAX_MEAS   1200

typedef enum {
    MEAS_V_MAG   = 0,
    MEAS_V_ANG   = 1,
    MEAS_P_INJ   = 2,
    MEAS_Q_INJ   = 3,
    MEAS_P_FLOW  = 4,
    MEAS_Q_FLOW  = 5,
    MEAS_I_MAG   = 6,
    MEAS_P_INJ_PMU = 7,
    MEAS_Q_INJ_PMU = 8
} MeasurementType;

typedef struct {
    int             id;
    MeasurementType type;
    int             bus_i;
    int             bus_j;
    double          value;
    double          std_dev;
    double          weight;
} Measurement;

typedef struct {
    int     max_iter;
    double  tolerance;
    double  bad_data_threshold;
    int     use_pmu;
} SEConfig;

typedef struct {
    int           n_buses;
    int           n_meas;
    int           n_states;
    Measurement   meas[SE_MAX_MEAS];
    SEConfig      config;
    double       *H;
    double       *W;
    double       *G;
    double       *x;
    double       *z;
    double       *r;
    double       *r_norm;
    int           converged;
    int           iterations;
    double        obj_value;
} SEEstimator;

SEEstimator* se_estimator_create(int n_buses, const SEConfig *config);
void se_estimator_free(SEEstimator *se);
int se_add_measurement(SEEstimator *se, MeasurementType type,
                       int bus_i, int bus_j, double value, double std_dev);
void se_build_jacobian(const SEEstimator *se, const double *V,
                       const double *theta, const double *G_bus,
                       const double *B_bus, double *H);
void se_compute_h(const SEEstimator *se, const double *V,
                  const double *theta, const double *G_bus,
                  const double *B_bus, double *z_est);
void se_build_gain_matrix(const double *H, const double *weights,
                          int n_meas, int n_states, double *G);
int se_solve_normal_equations(double *G, const double *H,
                               const double *weights,
                               const double *dz, int n_meas,
                               int n_states, double *dx);
double se_wls_iteration(SEEstimator *se, const double *V,
                        const double *theta, const double *G_bus,
                        const double *B_bus);
void se_run_estimation(SEEstimator *se, const double *V_init,
                       const double *theta_init, const double *G_bus,
                       const double *B_bus);
int se_detect_bad_data(SEEstimator *se);
int se_chi_squared_test(const SEEstimator *se, double confidence);
int se_check_observability(const SEEstimator *se);
double se_residual_covariance(const SEEstimator *se, int meas_idx);

#ifdef __cplusplus
}
#endif

#endif /* STATE_ESTIMATION_H */
