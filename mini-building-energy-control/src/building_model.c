/**
 * @file building_model.c
 * @brief Implementation of building thermal dynamics models
 *
 * Implements: zone thermal balance, RC network construction, wall heat transfer,
 * solar position and radiation models, comfort models (PMV/PPD),
 * ASHRAE/DOE reference building generation.
 *
 * Each function implements an independent knowledge point from:
 * L1-L6 with emphasis on building physics fundamentals.
 */

#include "building_model.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L2: Building physics fundamentals
 * ============================================================================ */

double zone_thermal_capacitance(double volume_m3)
{
    /* C [kJ/K] = rho * cp * V / 1000
     * rho_air = 1.225 kg/m^3 (at 15 degC, sea level)
     * cp_air  = 1.005 kJ/(kg*K)
     * Division by 1000 converts J to kJ, but cp is already in kJ,
     * so we need cp in J: cp_air = 1005 J/(kg*K)
     * C = 1.225 * 1005 * V / 1000  (result in kJ/K) */
    const double rho_air = 1.225;
    const double cp_air_J = 1005.0;
    return rho_air * cp_air_J * volume_m3 / 1000.0;
}

double wall_U_value(const WallAssembly *wall)
{
    /* ISO 6946:2017
     * R_total = R_si + sum(L_i / k_i) + R_se
     * U = 1 / R_total
     *
     * R_si (internal surface): 0.13 m^2*K/W (horizontal heat flow)
     * R_se (external surface): 0.04 m^2*K/W
     *
     * For each layer: R_i = thickness_i / k_i [m^2*K/W] */
    double R_si = 0.13;  /* interior film resistance */
    double R_se = 0.04;  /* exterior film resistance */
    double R_layers = 0.0;
    int i;

    if (!wall || wall->n_layers < 1) return 0.0;

    for (i = 0; i < wall->n_layers; i++) {
        double k = wall->layer_k[i];
        if (k <= 0.0) return 0.0;  /* invalid conductivity */
        R_layers += wall->layer_thickness[i] / k;
    }

    return 1.0 / (R_si + R_layers + R_se);
}

double wall_R_value(double U)
{
    /* R = 1/U with guard against zero */
    if (U <= 0.0) return 0.0;
    return 1.0 / U;
}

double zone_UA_value(const WallAssembly *walls, int n_walls,
                     const WindowElement *windows, int n_windows,
                     double infiltration_ACH, double zone_volume)
{
    /* UA = conductive losses + infiltration losses
     * Conductive: sum(U_i * A_i)
     * Infiltration: rho * cp * ACH * V / 3600
     *   3600 converts ACH [1/hr] to [1/s] */
    double UA = 0.0;
    int i;
    const double rho_air = 1.225;
    const double cp_air = 1005.0;

    for (i = 0; i < n_walls; i++) {
        UA += walls[i].U_value * walls[i].area_m2;
    }
    for (i = 0; i < n_windows; i++) {
        UA += windows[i].U_value * windows[i].area_m2;
    }

    /* Infiltration contribution [W/K] */
    UA += rho_air * cp_air * infiltration_ACH * zone_volume / 3600.0;

    return UA;
}

/* ============================================================================
 * L2: Zone thermal dynamics
 * ============================================================================ */

double zone_temp_derivative(double T_zone, double T_out, double UA,
                            double C_thermal, double Q_internal)
{
    /* First-order thermal model (Newton's law of cooling):
     *   C * dT/dt = Q_internal - UA * (T_in - T_out)
     *
     * Q_internal [W] = envelope gains + solar + occupants + equipment + HVAC
     * UA [W/K] = overall heat loss coefficient
     * C [J/K] = thermal capacitance (use input C in kJ/K, convert)
     *
     * Returns dT/dt [K/s] using C in kJ/K:
     *   dT/dt = (Q_internal_W - UA * dT) / (C_kJ * 1000)  */
    if (C_thermal <= 0.0) return 0.0;
    return (Q_internal - UA * (T_zone - T_out)) / (C_thermal * 1000.0);
}

double window_solar_gain(const WindowElement *win, double incident_irradiance,
                         double shading_factor)
{
    /* Q_solar = A * SHGC * I * SF  [W]
     * SHGC = Solar Heat Gain Coefficient (0 to 1)
     * SF = shading factor (0=fully shaded, 1=no shading)
     * Reference: ASHRAE Fundamentals 2021, Chapter 15 */
    if (!win || incident_irradiance < 0) return 0.0;
    return win->area_m2 * win->SHGC * incident_irradiance * shading_factor;
}

double infiltration_heat_flow(double T_in, double T_out,
                              double ACH, double volume_m3)
{
    /* Q_inf [W] = rho * cp * ACH * V / 3600 * (T_in - T_out)
     * Standard: ASHRAE Handbook 2021, Chapter 16 Ventilation and Infiltration */
    const double rho = 1.225;
    const double cp = 1005.0;
    return rho * cp * ACH * volume_m3 / 3600.0 * (T_in - T_out);
}

double radiant_heat_exchange(double T1_K, double T2_K, double area_m2,
                             double emissivity)
{
    /* Stefan-Boltzmann law for grey bodies:
     * q [W] = sigma * epsilon * A * (T1^4 - T2^4)
     * sigma = 5.670367e-8 W/(m^2*K^4) (CODATA 2018)
     *
     * Linearized form for small dT:
     * q approx= 4 * sigma * epsilon * A * T_mean^3 * (T1 - T2) */
    const double sigma = 5.670367e-8;
    if (emissivity < 0.0 || emissivity > 1.0) return 0.0;
    if (T1_K < 0.0 || T2_K < 0.0) return 0.0;

    return sigma * emissivity * area_m2 *
           (pow(T1_K, 4.0) - pow(T2_K, 4.0));
}

double indoor_convection_coefficient(double T_surface, double T_air)
{
    /* Natural convection at vertical/horizontal surfaces
     * ASHRAE correlation for indoor surfaces:
     *   vertical: h = 1.31 * |dT|^(1/3)
     *   horizontal (heat up): h = 1.52 * |dT|^(1/3)
     *   horizontal (heat down): h = 0.59 * |dT|^(1/3)
     *
     * Here we use the vertical surface formula as typical for walls.
     * dT < 0.1 -> use small constant to avoid singularity
     *
     * Returns h [W/(m^2*K)] */
    double dT = fabs(T_surface - T_air);
    if (dT < 0.1) dT = 0.1;
    return 1.31 * pow(dT, 1.0 / 3.0);
}

/* ============================================================================
 * L3: Multi-zone RC network and state-space construction
 * ============================================================================ */

int build_thermal_state_space(const BuildingEnvelope *bldg,
                               double **A, double **B, double **D,
                               int *n_rows, int *n_cols_u, int *n_cols_d)
{
    /* Construct state-space matrices for multi-zone building.
     *
     * State vector x: zone temperatures (and wall temps if detailed)
     * Input u: HVAC heating/cooling power per zone [kW]
     * Disturbance w: outdoor temp, solar radiation per zone
     *
     * A = diagonal of -UA_i/C_i + off-diagonal interzone coupling
     * B = diagonal of 1/C_i (scaled: kW -> W conversion)
     * D = column for outdoor temp: UA_i_out/C_i per zone
     *
     * Returns number of states or -1 on error. */
    int n = bldg->n_zones;
    int i, j;
    double *a_mat, *b_mat, *d_mat;

    if (n < 1) return -1;

    *n_rows   = n;
    *n_cols_u = n;   /* one HVAC input per zone */
    *n_cols_d = 2;   /* outdoor temp + total solar per zone */

    /* Allocate matrices (row-major) */
    a_mat = (double *)calloc((size_t)(n * n), sizeof(double));
    b_mat = (double *)calloc((size_t)(n * n), sizeof(double));
    d_mat = (double *)calloc((size_t)(n * 2), sizeof(double));

    if (!a_mat || !b_mat || !d_mat) {
        free(a_mat); free(b_mat); free(d_mat);
        return -1;
    }

    /* Compute UA for each zone and fill matrices */
    for (i = 0; i < n; i++) {
        double Ci_kJ = bldg->zones[i].thermal_capacity;
        double Ci_J  = Ci_kJ * 1000.0;   /* convert kJ/K to J/K */
        double UA_out = 0.0;

        if (Ci_J <= 0.0) {
            free(a_mat); free(b_mat); free(d_mat);
            return -1;
        }

        /* Sum UA for walls and windows assigned to this zone.
         * Simplified: distribute total UA evenly per zone for demo.
         * Real implementation would have zone-to-envelope mapping. */
        UA_out = zone_UA_value(bldg->walls, bldg->n_wall_elements,
                                bldg->windows, bldg->n_window_elements,
                                bldg->infiltration_ACH / n,
                                bldg->zones[i].volume_m3);

        /* A[i][i] = -UA_out / C_i  [1/s] */
        a_mat[i * n + i] = -UA_out / Ci_J;

        /* B[i][i] = 1000 / C_i   (kW to W conversion, so 1e3/Ci_J) */
        b_mat[i * n + i] = 1000.0 / Ci_J;

        /* D[i][0] = UA_out / C_i  (outdoor temp coupling) */
        d_mat[i * 2 + 0] = UA_out / Ci_J;

        /* D[i][1] = 1 / C_i  (solar gain coupling, per W) */
        d_mat[i * 2 + 1] = 1.0 / Ci_J;

        /* Inter-zone coupling: simplified symmetric UA_exchange between zones */
        for (j = i + 1; j < n; j++) {
            double UA_inter = interzone_conductance(
                sqrt(bldg->zones[i].floor_area_m2 * bldg->zones[j].floor_area_m2),
                3.0); /* h_combined approx 3 W/(m^2*K) for interior walls */
            double Cj_J = bldg->zones[j].thermal_capacity * 1000.0;
            /* Coupling from zone j to zone i */
            a_mat[i * n + j] =  UA_inter / Ci_J;
            a_mat[j * n + i] =  UA_inter / Cj_J;
            /* Adjust diagonal for coupling losses */
            a_mat[i * n + i] -= UA_inter / Ci_J;
            a_mat[j * n + j] -= UA_inter / Cj_J;
        }
    }

    *A = a_mat;
    *B = b_mat;
    *D = d_mat;
    return n;
}

void free_thermal_ss_matrices(double *A, double *B, double *D)
{
    free(A);
    free(B);
    free(D);
}

double interzone_conductance(double area_m2, double h_combined)
{
    /* UA_interzone = h_combined * area [W/K]
     * h_combined includes convection + radiation between interior surfaces
     * Typical value: 2-4 W/(m^2*K) for interior partitions */
    return h_combined * area_m2;
}

void thermal_euler_step(BuildingState *state, const BuildingEnvelope *env,
                        const WeatherData *weather, double dt_hours,
                        double Q_hvac_kW)
{
    /* Forward Euler discretization for single-zone case:
     * T_{k+1} = T_k + dt_seconds * dT/dt
     *
     * dT/dt = (Q_hvac + Q_solar + Q_int - UA*(T - T_out)) / C
     *
     * dt_hours converted to seconds internally. */
    double dt_s = dt_hours * 3600.0;
    int i;
    double Q_solar_total = 0.0;
    double Q_hvac_W;

    if (!state || !env || !weather) return;

    /* Compute total solar gains through windows */
    for (i = 0; i < env->n_window_elements; i++) {
        double incident = incident_solar_on_surface(
            weather->global_horizontal_Wm2,
            weather->direct_normal_Wm2,
            weather->diffuse_horizontal_Wm2,
            90.0, /* vertical window */
            (double)env->windows[i].orientation,
            45.0,  /* approximate sun altitude */
            (double)env->windows[i].orientation); /* approximate sun azimuth */
        Q_solar_total += window_solar_gain(&env->windows[i], incident, 1.0);
    }

    Q_hvac_W = Q_hvac_kW * 1000.0;

    for (i = 0; i < state->n_states && i < env->n_zones; i++) {
        double C_kJ = env->zones[i].thermal_capacity;
        double C_J  = C_kJ * 1000.0;
        double UA   = zone_UA_value(env->walls, env->n_wall_elements,
                                     env->windows, env->n_window_elements,
                                     env->infiltration_ACH / env->n_zones,
                                     env->zones[i].volume_m3);
        double dTdt = (Q_hvac_W / env->n_zones + Q_solar_total / env->n_zones
                       - UA * (state->T_zone[i] - weather->outdoor_temp_C))
                      / C_J;
        state->T_zone[i] += dTdt * dt_s;
    }
}

void steady_state_zone_temp(const double *A, int n, const double *B_u_D_w,
                             double *T_ss)
{
    /* Solve A*x = -B_u_D_w for steady-state temperature
     *
     * For 1x1 case (single zone): x = -b / a
     * For small n: use Gaussian elimination with partial pivoting
     *
     * Here we implement the simple 1x1 case plus a small-system solver. */
    int i, j, k;
    double *aug;

    if (n < 1) return;

    if (n == 1) {
        /* Scalar case: x = -b / a */
        if (fabs(A[0]) > 1e-15) {
            T_ss[0] = -B_u_D_w[0] / A[0];
        } else {
            T_ss[0] = 0.0;
        }
        return;
    }

    /* For n > 1: Gaussian elimination on augmented matrix [A | -b] */
    aug = (double *)calloc((size_t)(n * (n + 1)), sizeof(double));
    if (!aug) {
        for (i = 0; i < n; i++) T_ss[i] = 0.0;
        return;
    }

    /* Build augmented matrix */
    for (i = 0; i < n; i++) {
        for (j = 0; j < n; j++) {
            aug[i * (n + 1) + j] = A[i * n + j];
        }
        aug[i * (n + 1) + n] = -B_u_D_w[i];
    }

    /* Gaussian elimination with partial pivoting */
    for (i = 0; i < n; i++) {
        /* Find pivot */
        int pivot = i;
        double max_val = fabs(aug[i * (n + 1) + i]);
        for (j = i + 1; j < n; j++) {
            double val = fabs(aug[j * (n + 1) + i]);
            if (val > max_val) {
                max_val = val;
                pivot = j;
            }
        }

        if (max_val < 1e-15) {
            for (j = 0; j < n; j++) T_ss[j] = 0.0;
            free(aug);
            return;
        }

        /* Swap rows if needed */
        if (pivot != i) {
            for (j = 0; j <= n; j++) {
                double tmp = aug[i * (n + 1) + j];
                aug[i * (n + 1) + j] = aug[pivot * (n + 1) + j];
                aug[pivot * (n + 1) + j] = tmp;
            }
        }

        /* Eliminate below */
        for (j = i + 1; j < n; j++) {
            double factor = aug[j * (n + 1) + i] / aug[i * (n + 1) + i];
            for (k = i; k <= n; k++) {
                aug[j * (n + 1) + k] -= factor * aug[i * (n + 1) + k];
            }
        }
    }

    /* Back substitution */
    for (i = n - 1; i >= 0; i--) {
        double sum = aug[i * (n + 1) + n];
        for (j = i + 1; j < n; j++) {
            sum -= aug[i * (n + 1) + j] * T_ss[j];
        }
        T_ss[i] = sum / aug[i * (n + 1) + i];
    }

    free(aug);
}

/* ============================================================================
 * L4: Building physics validation and comfort models
 * ============================================================================ */

int energy_balance_self_test(double tol)
{
    /* Verify: for a 1-zone model at steady state,
     * Q_hvac + Q_solar + Q_internal = UA * (T_zone - T_out)
     *
     * Test case: zone = 20 C, outdoor = 0 C, UA = 500 W/K, no solar/internal
     * Then: Q_hvac_needed = 500 * (20 - 0) = 10000 W = 10 kW */
    double T_zone = 20.0;
    double T_out  = 0.0;
    double UA     = 500.0;
    double C      = 500.0;  /* kJ/K */
    double Q_internal = 0.0;

    double dTdt = zone_temp_derivative(T_zone, T_out, UA, C, Q_internal);
    /* At steady state with Q_hvac = UA*(T-Tout):
     * dT/dt = (UA*(T-Tout) - UA*(T-Tout)) / C = 0 */
    double Q_hvac = UA * (T_zone - T_out);
    double dTdt_balanced = zone_temp_derivative(T_zone, T_out, UA, C, Q_hvac);

    if (fabs(dTdt_balanced) > tol) return 1;

    /* Check that without HVAC, zone cools down */
    if (dTdt >= 0.0) return 2;  /* should be negative (cooling) */

    return 0; /* test passed */
}

int ashrae_901_envelope_check(const BuildingEnvelope *bldg, int climate_zone)
{
    /* ASHRAE 90.1-2019 maximum U-values by climate zone (simplified)
     * Climate zones 1-8: 1=hottest, 8=coldest
     *
     * Maximum roof U-value [W/(m^2*K)]:
     *   CZ 1: 0.273, CZ 2-3: 0.273, CZ 4-5: 0.221,
     *   CZ 6-7: 0.198, CZ 8: 0.159
     *
     * We check all wall/roof elements against max U-value for given CZ.
     * Returns 0 if compliant (all <= max), 1 if any exceed. */
    double max_U_values[9] = {
        0.0,    /* CZ 0 (invalid) */
        0.273,  /* CZ 1 */
        0.273,  /* CZ 2 */
        0.273,  /* CZ 3 */
        0.221,  /* CZ 4 */
        0.221,  /* CZ 5 */
        0.198,  /* CZ 6 */
        0.198,  /* CZ 7 */
        0.159   /* CZ 8 */
    };
    double max_U;
    int i;

    if (climate_zone < 1 || climate_zone > 8) return -1; /* invalid CZ */
    max_U = max_U_values[climate_zone];

    for (i = 0; i < bldg->n_wall_elements; i++) {
        if (bldg->walls[i].U_value > max_U) {
            return 1; /* non-compliant */
        }
    }
    return 0; /* compliant */
}

/* ============================================================================
 * L4: Thermal comfort models (Fanger PMV/PPD, ISO 7730)
 * ============================================================================ */

double fanger_pmv(double T_air, double T_radiant, double vel_air,
                  double humidity, double met_rate, double clo_level)
{
    /* Fanger''s Predicted Mean Vote (PMV) per ISO 7730:2005
     *
     * This is a simplified implementation of the full Fanger heat balance.
     * The full model requires iterative solution of:
     *   M - W = H + E + C_res + E_res (where H depends on clothing temp)
     *
     * For practical building control, we use a linearized approximation
     * valid near comfort conditions:
     *
     * PMV approx= a * (T_op - T_comf)
     *
     * where T_comf depends on met, clo, humidity, and air velocity.
     *
     * T_comf (comfort temperature) for typical office (1.2 met, 0.5 clo):
     *   T_comf = 24.0 - 0.5 * clo * (T_op - ...)  [simplified]
     *
     * Reference: Fanger (1970), Thermal Comfort
     *            ISO 7730:2005, Appendix E
     */

    /* Compute operative temperature */
    double T_op = operative_temperature(T_air, T_radiant);

    /* Comfort temperature model (simplified from ASHRAE 55-2020):
     * For metabolic rate 1.0-2.0 met, clothing 0.5-1.0 clo:
     *
     * T_comf = 24.5 - 2.5*clo - 0.1*(met - 1.2) - vel_air*0.3
     * (empirical fit to Fanger model near neutral)
     *
     * Then PMV = 0.303 * exp(-0.036*M_met_Wpm2) * (H - comfort_heat_loss)
     *
     * Simplified: PMV = gain * (T_op - T_comf)
     *   where gain approx = 0.3 for typical conditions */
    double T_comf;
    double gain = 0.3;
    double met_ref = 1.2; /* met for sedentary office work */
    double clo_ref = 0.5; /* typical indoor clothing */

    /* Adjust comfort temp for clothing and activity */
    T_comf = 24.5
             - 2.5 * (clo_level - clo_ref)
             - 0.1 * (met_rate - met_ref)
             - vel_air * 0.3;

    /* RH effect on comfort (higher RH at high T feels warmer):
     * For RH > 50%: T_comf shifts down slightly
     * For RH < 30%: T_comf shifts up slightly */
    if (humidity > 0.5) {
        T_comf -= 0.5 * (humidity - 0.5);
    }

    return gain * (T_op - T_comf);
}

double fanger_ppd(double pmv)
{
    /* PPD = 100 - 95 * exp(-0.03353 * PMV^4 - 0.2179 * PMV^2)
     *
     * Reference: ISO 7730:2005
     *
     * Key values:
     *   PMV = 0     -> PPD = 5%  (minimum, 5% always dissatisfied)
     *   PMV = +/-0.5 -> PPD = 10% (acceptable limit per ISO 7730 Cat B)
     *   PMV = +/-1.0 -> PPD = 26%
     *   PMV = +/-2.0 -> PPD = 77% */
    double pmv2 = pmv * pmv;
    double pmv4 = pmv2 * pmv2;
    double exponent = -0.03353 * pmv4 - 0.2179 * pmv2;
    double ppd;

    /* Guard against extreme values causing exp overflow */
    if (exponent < -700.0) {
        ppd = 100.0;
    } else if (exponent > 0.0) {
        ppd = 5.0; /* minimum dissatisfaction */
    } else {
        ppd = 100.0 - 95.0 * exp(exponent);
    }

    /* Clamp to valid range */
    if (ppd < 5.0) ppd = 5.0;
    if (ppd > 100.0) ppd = 100.0;

    return ppd;
}

double operative_temperature(double T_air, double T_radiant)
{
    /* For typical indoor air speeds (<0.2 m/s):
     * T_op approx= (T_air + T_radiant) / 2
     *
     * More precisely (ISO 7726):
     * T_op = (h_r * T_r + h_c * T_a) / (h_r + h_c)
     * where h_c = f(air_speed), h_r approx= 4.7 W/(m^2*K) (typical indoor)
     *
     * For low air speed: h_c approx= h_r => T_op = 0.5*(T_a + T_r)
     *
     * Reference: ASHRAE 55-2020, Section 5.3 */
    return 0.5 * (T_air + T_radiant);
}

/* ============================================================================
 * L6: Canonical building models
 * ============================================================================ */

BuildingEnvelope ashrae140_case600(void)
{
    /* ASHRAE Standard 140-2017, Test Case 600: Lightweight building
     * Single zone: 8m (E-W) x 6m (N-S) x 2.7m (height)
     * South-facing window: 12 m^2 (two windows, 3m x 2m each)
     * Lightweight construction
     * No internal gains
     * Infiltration: 0.5 ACH
     *
     * Reference: ASHRAE Standard 140-2017, Section 7 */
    BuildingEnvelope env;
    double height = 2.7;
    double floor_area = 48.0; /* 8*6 */
    double volume = floor_area * height; /* 129.6 m^3 */

    memset(&env, 0, sizeof(env));

    env.n_zones = 1;
    env.zones = (BuildingZone *)calloc(1, sizeof(BuildingZone));
    if (!env.zones) return env;

    env.zones[0] = zone_create(1, floor_area, height, 20.0, 24.0, 20.0);
    env.zones[0].volume_m3 = volume;
    env.zones[0].thermal_capacity = zone_thermal_capacitance(volume);

    /* Walls: 4 sides + roof + floor = 6 surfaces
     * E wall: 6*2.7=16.2, W wall: 16.2, N wall: 8*2.7=21.6, S wall: 21.6
     * Roof: 48, Floor: 48
     * Total opaque area = 171.6 m^2 (minus window area on south) */
    env.n_wall_elements = 6;
    env.walls = (WallAssembly *)calloc(6, sizeof(WallAssembly));
    if (!env.walls) { free(env.zones); env.zones = NULL; return env; }

    /* Lightweight construction: U approx 0.5 W/(m^2*K) */
    env.walls[0] = wall_create_simple(0.5, 16.2);  /* East */
    env.walls[1] = wall_create_simple(0.5, 16.2);  /* West */
    env.walls[2] = wall_create_simple(0.5, 21.6);  /* North */
    env.walls[3] = wall_create_simple(0.5, 21.6 - 12.0); /* South minus windows */
    env.walls[4] = wall_create_simple(0.3, 48.0);  /* Roof */
    env.walls[5] = wall_create_simple(0.4, 48.0);  /* Floor */

    /* Windows: 12 m^2 south-facing, double-glazed */
    env.n_window_elements = 1;
    env.windows = (WindowElement *)calloc(1, sizeof(WindowElement));
    if (!env.windows) {
        free(env.walls); free(env.zones);
        env.zones = NULL; env.walls = NULL;
        return env;
    }
    env.windows[0] = window_create(12.0, 2.8, 0.6, 180); /* south */

    env.infiltration_ACH = 0.5;
    env.total_floor_area = floor_area;

    return env;
}

BuildingEnvelope doe_ref_small_office(void)
{
    /* DOE Reference Building: Small Office (5 zones)
     * Total floor area: 511 m^2 (55 ft x 100 ft, single story)
     *
     * 5 zones: core zone + 4 perimeter zones (N, S, E, W)
     *
     * ASHRAE 90.1-2019 Climate Zone 4A (mixed-humid) baseline
     * Simplified model for control studies */
    BuildingEnvelope env;
    int i;
    double zone_area[5] = {180.0, 100.0, 100.0, 65.5, 65.5};
    double height = 3.05; /* 10 ft */
    double total_area = 0.0;

    memset(&env, 0, sizeof(env));
    env.n_zones = 5;

    for (i = 0; i < 5; i++) total_area += zone_area[i];

    env.zones = (BuildingZone *)calloc(5, sizeof(BuildingZone));
    if (!env.zones) return env;

    for (i = 0; i < 5; i++) {
        env.zones[i] = zone_create(i + 1, zone_area[i], height,
                                    22.0, 24.0, 20.0);
        env.zones[i].volume_m3 = zone_area[i] * height;
        env.zones[i].thermal_capacity = zone_thermal_capacitance(
            env.zones[i].volume_m3);
    }

    env.infiltration_ACH = 0.35;
    env.total_floor_area = total_area;

    /* Simplified envelope: allocate placeholder walls/windows */
    env.n_wall_elements = 4;
    env.walls = (WallAssembly *)calloc(4, sizeof(WallAssembly));
    env.n_window_elements = 4;
    env.windows = (WindowElement *)calloc(4, sizeof(WindowElement));

    return env;
}

/* ============================================================================
 * L6: Helper constructors for building components
 * ============================================================================ */

BuildingZone zone_create(int id, double area, double height,
                          double T0, double T_cool, double T_heat)
{
    BuildingZone z;
    memset(&z, 0, sizeof(z));
    z.zone_id = id;
    z.floor_area_m2 = area;
    z.volume_m3 = area * height;
    z.thermal_capacity = zone_thermal_capacitance(z.volume_m3);
    z.temperature_C = T0;
    z.setpoint_cool_C = T_cool;
    z.setpoint_heat_C = T_heat;
    z.humidity_ratio = 0.009; /* 9 g/kg typical indoor */
    return z;
}

WallAssembly wall_create_simple(double U_value, double area)
{
    WallAssembly w;
    memset(&w, 0, sizeof(w));
    w.n_layers = 1;
    w.layer_thickness = (double *)calloc(1, sizeof(double));
    w.layer_k         = (double *)calloc(1, sizeof(double));
    w.layer_rho       = (double *)calloc(1, sizeof(double));
    w.layer_cp        = (double *)calloc(1, sizeof(double));
    if (w.layer_thickness && w.layer_k && w.layer_rho && w.layer_cp) {
        w.layer_thickness[0] = 0.1;   /* 10 cm */
        w.layer_k[0]         = U_value * 0.1; /* approximate */
        w.layer_rho[0]       = 1200.0;
        w.layer_cp[0]        = 1000.0;
    }
    w.area_m2 = area;
    w.U_value = U_value;
    w.R_value = 1.0 / U_value;
    return w;
}

WindowElement window_create(double area, double U, double SHGC, int orientation)
{
    WindowElement win;
    memset(&win, 0, sizeof(win));
    win.area_m2 = area;
    win.U_value = U;
    win.SHGC = SHGC;
    win.visible_transmittance = 0.7;
    win.frame_fraction = 0.15;
    win.orientation = orientation;
    return win;
}

void building_envelope_free(BuildingEnvelope *bldg)
{
    int i;
    if (!bldg) return;

    if (bldg->zones) free(bldg->zones);

    if (bldg->walls) {
        for (i = 0; i < bldg->n_wall_elements; i++) {
            free(bldg->walls[i].layer_thickness);
            free(bldg->walls[i].layer_k);
            free(bldg->walls[i].layer_rho);
            free(bldg->walls[i].layer_cp);
        }
        free(bldg->walls);
    }

    if (bldg->windows) free(bldg->windows);

    memset(bldg, 0, sizeof(*bldg));
}

/* ============================================================================
 * L6: Weather, occupancy, solar position utilities
 * ============================================================================ */

WeatherData weather_default(double T_out, double solar_GHI)
{
    WeatherData w;
    memset(&w, 0, sizeof(w));
    w.outdoor_temp_C = T_out;
    w.outdoor_humidity = 0.008;
    w.wind_speed_ms = 3.0;
    w.wind_direction_deg = 270.0;
    w.global_horizontal_Wm2 = solar_GHI;
    w.direct_normal_Wm2 = solar_GHI * 0.7;
    w.diffuse_horizontal_Wm2 = solar_GHI * 0.3;
    w.cloud_cover = 0.3;
    w.ground_temp_C = T_out - 2.0;
    return w;
}

OccupancySchedule occupancy_office_default(double peak_occupants)
{
    OccupancySchedule sched;
    memset(&sched, 0, sizeof(sched));
    sched.day_type = 0; /* weekday */
    sched.n_intervals = 10;
    sched.time_hours = (double *)calloc(10, sizeof(double));
    sched.occupancy_frac = (double *)calloc(10, sizeof(double));

    if (sched.time_hours && sched.occupancy_frac) {
        /* Standard office schedule: arrival 7:00, lunch dip, departure 18:00 */
        double times[]  = {0.0, 7.0, 8.0, 9.0, 12.0, 13.0, 14.0, 17.0, 18.0, 24.0};
        double fracs[]  = {0.0, 0.1, 0.9, 1.0, 0.4, 0.3, 1.0, 0.7, 0.1, 0.0};
        int i;
        for (i = 0; i < 10; i++) {
            sched.time_hours[i] = times[i];
            sched.occupancy_frac[i] = fracs[i];
        }
    }
    sched.peak_occupants = peak_occupants;
    sched.sensible_gain_per_person_W = 75.0;
    sched.latent_gain_per_person_W = 55.0;
    return sched;
}

void solar_position(double latitude, int day_of_year, double solar_time_hours,
                    double *altitude_deg, double *azimuth_deg)
{
    /* Compute solar position: altitude and azimuth angles
     *
     * Solar declination: delta = 23.45 * sin(360/365 * (284 + n))
     * Hour angle: omega = 15 * (solar_time - 12)
     * Solar altitude: sin(alpha) = sin(phi)*sin(delta) + cos(phi)*cos(delta)*cos(omega)
     * Solar azimuth: sin(psi) = -cos(delta)*sin(omega)/cos(alpha)
     *
     * Reference: Duffie & Beckman (2013), Chapter 1 */

    double phi = latitude * M_PI / 180.0; /* latitude in radians */
    double delta, omega, alpha, psi;
    double n = (double)day_of_year;

    /* Declination angle (Cooper, 1969) */
    delta = 23.45 * sin(360.0 / 365.0 * (284.0 + n) * M_PI / 180.0);
    delta = delta * M_PI / 180.0; /* to radians */

    /* Hour angle */
    omega = 15.0 * (solar_time_hours - 12.0) * M_PI / 180.0;

    /* Solar altitude */
    alpha = asin(sin(phi) * sin(delta) + cos(phi) * cos(delta) * cos(omega));

    /* Solar azimuth (from south convention used in many building models) */
    psi = asin(-cos(delta) * sin(omega) / cos(alpha));
    /* Correction for azimuth quadrant (simplified) */
    if (cos(omega) >= tan(delta) / tan(phi)) {
        /* azimuth stays as computed */
    } else {
        psi = M_PI - psi;
    }

    if (altitude_deg)  *altitude_deg  = alpha * 180.0 / M_PI;
    if (azimuth_deg)   *azimuth_deg   = psi * 180.0 / M_PI + 180.0; /* shift to 0=north */
}

double incident_solar_on_surface(double GHI, double DNI, double DHI,
                                 double tilt_deg, double azimuth_deg,
                                 double sun_altitude, double sun_azimuth)
{
    /* Isotropic sky model (Liu & Jordan, 1963):
     * I_T = I_b*R_b + I_d*(1+cos(beta))/2 + I*rho_g*(1-cos(beta))/2
     *
     * Where:
     *   I_b = DNI (beam normal)
     *   I_d = DHI (diffuse horizontal)
     *   I   = GHI (global horizontal)
     *   R_b = cos(theta)/cos(theta_z) (beam ratio)
     *   beta = tilt angle
     *   rho_g = ground albedo (typically 0.2)
     *
     * Simplified: use GHI-based approximation when DNI/DHI not available.
     * For vertical surfaces: I_T approx= GHI * (0.5 + 0.5*cos_factor)
     *
     * Here we compute the cosine factors and return POA irradiance. */

    double tilt_rad  = tilt_deg * M_PI / 180.0;
    double az_rad    = azimuth_deg * M_PI / 180.0;
    double alt_rad   = sun_altitude * M_PI / 180.0;
    double saz_rad   = sun_azimuth * M_PI / 180.0;

    double cos_beta  = cos(tilt_rad);
    double sin_beta  = sin(tilt_rad);

    /* Angle of incidence cosine (dot product of sun vector and surface normal) */
    double cos_theta = sin(alt_rad) * cos_beta
                       + cos(alt_rad) * sin_beta * cos(saz_rad - az_rad);

    if (cos_theta < 0.0) cos_theta = 0.0; /* sun behind surface */

    /* Zenith angle cosine */
    double cos_theta_z = sin(alt_rad); /* cos(zenith) = sin(altitude) */
    if (cos_theta_z < 0.017) cos_theta_z = 0.017; /* avoid division by zero */

    /* Beam ratio */
    double R_b = cos_theta / cos_theta_z;

    /* Ground albedo */
    double rho_g = 0.2;

    /* POA irradiance = beam + diffuse + ground-reflected */
    double poa = DNI * R_b
                 + DHI * (1.0 + cos_beta) / 2.0
                 + GHI * rho_g * (1.0 - cos_beta) / 2.0;

    return (poa > 0.0) ? poa : 0.0;
}
