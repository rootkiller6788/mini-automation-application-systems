/**
 * ex_state_estimation.c
 *
 * State Estimation demonstration using a 3-bus system.
 * Shows measurement configuration, WLS estimation, and
 * bad data detection.
 */

#include "state_estimation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Power System State Estimation Demo ===\n\n");

    /* Simple 3-bus system */
    int n_buses = 3;
    SEConfig cfg = {50, 1e-4, 3.0, 0};
    SEEstimator *se = se_estimator_create(n_buses, &cfg);

    printf("System: %d buses, state vector size: %d\n",
           se->n_buses, se->n_states);

    /* Add measurements to make the system observable */
    /* Voltage magnitude at all buses */
    se_add_measurement(se, MEAS_V_MAG, 0, -1, 1.05, 0.005);
    se_add_measurement(se, MEAS_V_MAG, 1, -1, 1.02, 0.005);
    se_add_measurement(se, MEAS_V_MAG, 2, -1, 0.98, 0.005);

    /* Active power injections */
    se_add_measurement(se, MEAS_P_INJ, 0, -1, 0.80, 0.01);
    se_add_measurement(se, MEAS_P_INJ, 1, -1, -0.30, 0.01);
    se_add_measurement(se, MEAS_P_INJ, 2, -1, -0.50, 0.01);

    /* Reactive power injections */
    se_add_measurement(se, MEAS_Q_INJ, 0, -1, 0.30, 0.01);
    se_add_measurement(se, MEAS_Q_INJ, 1, -1, -0.10, 0.01);
    se_add_measurement(se, MEAS_Q_INJ, 2, -1, -0.15, 0.01);

    /* Power flows for redundancy */
    se_add_measurement(se, MEAS_P_FLOW, 0, 1, 0.45, 0.01);
    se_add_measurement(se, MEAS_P_FLOW, 0, 2, 0.35, 0.01);

    printf("Measurements: %d (minimum needed for observability: %d)\n",
           se->n_meas, se->n_states);
    printf("Redundancy ratio: %.1f\n", (double)se->n_meas / se->n_states);

    /* Simple Ybus (conductance + susceptance for 3-bus system) */
    double G[9] = {3.0, -1.0, -2.0, -1.0, 2.0, -1.0, -2.0, -1.0, 3.0};
    double B[9] = {-10.0, 5.0, 5.0, 5.0, -8.0, 3.0, 5.0, 3.0, -8.0};

    /* Initial guess for state */
    double V_init[3] = {1.0, 1.0, 1.0};
    double theta_init[3] = {0.0, 0.0, 0.0};

    /* Compute h(x) at initial guess */
    double z_est[11];
    se_compute_h(se, V_init, theta_init, G, B, z_est);

    printf("\nMeasurement function h(x) at flat start:\n");
    printf("  Type      Measured  Estimated  Residual\n");
    printf("  --------  --------  ---------  --------\n");
    for (int k = 0; k < se->n_meas; k++) {
        double res = se->meas[k].value - z_est[k];
        printf("  %-8s  %8.3f  %9.3f  %8.4f\n",
               (se->meas[k].type == MEAS_V_MAG) ? "V_mag" :
               (se->meas[k].type == MEAS_P_INJ) ? "P_inj" :
               (se->meas[k].type == MEAS_Q_INJ) ? "Q_inj" : "P_flow",
               se->meas[k].value, z_est[k], res);
    }

    /* Run one WLS iteration */
    double max_dx = se_wls_iteration(se, V_init, theta_init, G, B);
    printf("\nAfter 1 WLS iteration: max |dx| = %.6f\n", max_dx);
    printf("Objective J(x) = %.6f\n", se->obj_value);

    /* Chi-squared test */
    int chi2 = se_chi_squared_test(se, 0.95);
    printf("Chi-squared test (95%% confidence): %s\n",
           chi2 ? "PASS" : "FAIL (bad data suspected)");

    /* Bad data detection */
    int suspect = se_detect_bad_data(se);
    if (suspect >= 0) {
        printf("Suspected bad measurement: index %d (threshold: %.1f)\n",
               suspect, se->config.bad_data_threshold);
    } else {
        printf("No bad data detected.\n");
    }

    se_estimator_free(se);
    printf("\n=== State Estimation Demo Complete ===\n");
    return 0;
}