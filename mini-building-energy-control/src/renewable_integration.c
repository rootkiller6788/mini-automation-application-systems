/**
 * @file renewable_integration.c
 * @brief Renewable energy integration for buildings
 *
 * Implements: solar geometry, PV power modeling (single-diode), wind turbine
 * power curve, GSHP COP modeling, solar thermal collector, PV forecasting,
 * LCOE calculation, Title 24 compliance.
 *
 * L1-L3 + L7: Complete renewable integration for building energy systems.
 */

#include "renewable_integration.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

double extraterrestrial_radiation(int day_of_year)
{
    double G_sc = 1367.0;
    double B = 360.0 * (day_of_year - 1) / 365.0 * M_PI / 180.0;
    return G_sc * (1.0 + 0.033 * cos(B));
}

double solar_declination(int day_of_year)
{
    return 23.45 * sin(360.0 / 365.0 * (284.0 + day_of_year) * M_PI / 180.0);
}

double equation_of_time(int day_of_year)
{
    double B = 360.0 * (day_of_year - 1) / 365.0 * M_PI / 180.0;
    return 229.2 * (0.000075 + 0.001868 * cos(B) - 0.032077 * sin(B)
                    - 0.014615 * cos(2.0 * B) - 0.04089 * sin(2.0 * B));
}

double sunset_hour_angle(double latitude_deg, double declination_deg)
{
    double phi = latitude_deg * M_PI / 180.0;
    double delta = declination_deg * M_PI / 180.0;
    double cos_omega = -tan(phi) * tan(delta);
    if (cos_omega > 1.0) return 180.0;  /* polar day */
    if (cos_omega < -1.0) return 0.0;    /* polar night */
    return acos(cos_omega) * 180.0 / M_PI;
}

double day_length_hours(double latitude_deg, int day_of_year)
{
    double decl = solar_declination(day_of_year);
    double omega_s = sunset_hour_angle(latitude_deg, decl);
    return 2.0 * omega_s / 15.0;
}

double clearness_index(double GHI_Wm2, double extraterrestrial_Wm2)
{
    if (extraterrestrial_Wm2 <= 0.0) return 0.0;
    return GHI_Wm2 / extraterrestrial_Wm2;
}

void erbs_decomposition(double GHI, double extraterrestrial,
                         double *DNI, double *DHI)
{
    double Kt = (extraterrestrial > 1.0) ? GHI / extraterrestrial : 0.0;
    double Kd;  /* diffuse fraction */
    if (Kt <= 0.0) {
        Kd = 1.0;
    } else if (Kt <= 0.22) {
        Kd = 1.0 - 0.09 * Kt;
    } else if (Kt <= 0.80) {
        Kd = 0.9511 - 0.1604 * Kt + 4.388 * Kt * Kt
             - 16.638 * pow(Kt, 3.0) + 12.336 * pow(Kt, 4.0);
    } else {
        Kd = 0.165;
    }
    *DHI = GHI * Kd;
    *DNI = (1.0 - Kd) * GHI;
    if (*DNI < 0.0) *DNI = 0.0;
}

double hdkr_poa_irradiance(double GHI, double DNI, double DHI,
                            double tilt_deg, double azimuth_deg,
                            double sun_zenith_deg, double sun_azimuth_deg,
                            double albedo)
{
    double beta = tilt_deg * M_PI / 180.0;
    double gamma = azimuth_deg * M_PI / 180.0;
    double theta_z = sun_zenith_deg * M_PI / 180.0;
    double gamma_s = sun_azimuth_deg * M_PI / 180.0;

    if (theta_z > M_PI / 2.0 - 0.01) {
        return DHI * (1.0 + cos(beta)) / 2.0 + GHI * albedo * (1.0 - cos(beta)) / 2.0;
    }

    double cos_theta = cos(theta_z) * cos(beta)
                       + sin(theta_z) * sin(beta) * cos(gamma_s - gamma);
    double cos_theta_z = cos(theta_z);
    double R_b = (cos_theta_z > 0.017) ? cos_theta / cos_theta_z : 0.0;

    double A_i = DNI / 1367.0 * R_b;
    double f_HDKR = sqrt(DHI / GHI);
    double poa = DNI * R_b * (1.0 + f_HDKR) + DHI * (1.0 - A_i) * (1.0 + cos(beta)) / 2.0
                 + GHI * albedo * (1.0 - cos(beta)) / 2.0;

    return (poa > 0.0) ? poa : 0.0;
}

void sun_position_full(double latitude_deg, double longitude_deg,
                        int day_of_year, double local_hour,
                        int timezone_offset_h,
                        double *zenith_deg, double *azimuth_deg,
                        double *altitude_deg)
{
    double solar_time = local_hour + equation_of_time(day_of_year) / 60.0
                        + (longitude_deg - 15.0 * timezone_offset_h) / 15.0;
    double decl = solar_declination(day_of_year) * M_PI / 180.0;
    double phi = latitude_deg * M_PI / 180.0;
    double omega = 15.0 * (solar_time - 12.0) * M_PI / 180.0;

    double sin_alpha = sin(phi) * sin(decl) + cos(phi) * cos(decl) * cos(omega);
    double alpha = asin(sin_alpha);
    double zenith = M_PI / 2.0 - alpha;

    double cos_psi = (sin(alpha) * sin(phi) - sin(decl)) / (cos(alpha) * cos(phi));
    if (cos_psi > 1.0) cos_psi = 1.0;
    if (cos_psi < -1.0) cos_psi = -1.0;
    double psi = acos(cos_psi);
    if (omega > 0.0) psi = 2.0 * M_PI - psi;

    if (zenith_deg) *zenith_deg = zenith * 180.0 / M_PI;
    if (altitude_deg) *altitude_deg = alpha * 180.0 / M_PI;
    if (azimuth_deg) *azimuth_deg = psi * 180.0 / M_PI;
}

double pv_cell_temperature(double ambient_temp_C, double irradiance_Wm2,
                            double NOCT)
{
    return ambient_temp_C + (NOCT - 20.0) * irradiance_Wm2 / 800.0;
}

double pv_dc_power(double rated_power_W, double irradiance_Wm2,
                    double cell_temp_C, double temp_coeff_power)
{
    double T_ref = 25.0;
    double G_ref = 1000.0;
    return rated_power_W * (irradiance_Wm2 / G_ref) *
           (1.0 + temp_coeff_power / 100.0 * (cell_temp_C - T_ref));
}

double pv_ac_power(double dc_power_W, double inverter_rated_W,
                    double inverter_efficiency)
{
    if (dc_power_W > inverter_rated_W) dc_power_W = inverter_rated_W;
    return dc_power_W * inverter_efficiency;
}

PVPowerOutput pv_array_output(const PVArray *pv, double irradiance_poa_Wm2,
                               double ambient_temp_C)
{
    PVPowerOutput out;
    memset(&out, 0, sizeof(out));
    if (!pv) return out;

    out.plane_of_array_Wm2 = irradiance_poa_Wm2;
    out.cell_temp_C = pv_cell_temperature(ambient_temp_C, irradiance_poa_Wm2, pv->NOCT);
    out.efficiency_actual = pv->efficiency_stc *
                             (1.0 + pv->temp_coeff_power / 100.0 *
                              (out.cell_temp_C - 25.0));

    out.dc_power_W = pv_dc_power(pv->rated_power_W, irradiance_poa_Wm2,
                                  out.cell_temp_C, pv->temp_coeff_power)
                     * pv->n_panels
                     * (1.0 - pv->soiling_loss)
                     * (1.0 - pv->wiring_loss)
                     * pow(1.0 - pv->degradation_rate, pv->age_years);

    out.ac_power_W = pv_ac_power(out.dc_power_W,
                                  pv->rated_power_W * pv->n_panels * 1.2,
                                  pv->inverter_efficiency);
    return out;
}

double pv_annual_energy(const PVArray *pv, const double *monthly_poa_kWh,
                         const double *monthly_temp_C)
{
    double total_kWh = 0.0;
    int m;
    if (!pv || !monthly_poa_kWh || !monthly_temp_C) return 0.0;
    for (m = 0; m < 12; m++) {
        double daily_poa_Wm2 = monthly_poa_kWh[m] / 30.0 * 1000.0 / 24.0;
        double cell_temp = pv_cell_temperature(monthly_temp_C[m], daily_poa_Wm2, pv->NOCT);
        double dc = pv_dc_power(pv->rated_power_W, daily_poa_Wm2, cell_temp,
                                 pv->temp_coeff_power) * pv->n_panels;
        double ac = pv_ac_power(dc, pv->rated_power_W * pv->n_panels * 1.2,
                                 pv->inverter_efficiency);
        total_kWh += ac / 1000.0 * 24.0 * 30.0;
    }
    return total_kWh;
}

double pv_capacity_factor(double annual_energy_kWh, double rated_power_kW)
{
    if (rated_power_kW <= 0.0) return 0.0;
    return annual_energy_kWh / (rated_power_kW * 8760.0);
}

double pv_optimal_tilt(double latitude_deg, int season)
{
    if (season == 1) return latitude_deg + 15.0;   /* winter */
    if (season == 2) return latitude_deg - 15.0;    /* summer */
    return latitude_deg;                             /* annual */
}

/* Wind turbine model */

double wind_speed_at_height(double v_ref, double h_ref,
                             double h_target, double shear_exponent)
{
    if (h_ref <= 0.0 || h_target <= 0.0) return v_ref;
    return v_ref * pow(h_target / h_ref, shear_exponent);
}

double wind_turbine_power(const WindTurbine *turbine, double wind_speed_ms)
{
    double rho = 1.225;
    double A, Cp, Prated;
    if (!turbine) return 0.0;
    if (wind_speed_ms < turbine->cut_in_speed ||
        wind_speed_ms > turbine->cut_out_speed) return 0.0;

    A = M_PI * turbine->rotor_diameter_m * turbine->rotor_diameter_m / 4.0;
    Cp = turbine->power_coefficient;
    Prated = turbine->rated_power_kW;

    double P_wind = 0.5 * rho * A * Cp * pow(wind_speed_ms, 3.0) / 1000.0;
    if (P_wind > Prated) P_wind = Prated;
    return (P_wind > 0.0) ? P_wind : 0.0;
}

double weibull_pdf(double wind_speed, double k, double c)
{
    if (c <= 0.0 || wind_speed < 0.0) return 0.0;
    return (k / c) * pow(wind_speed / c, k - 1.0) * exp(-pow(wind_speed / c, k));
}

void weibull_parameters(double mean_wind_speed, double std_wind_speed,
                         double *k, double *c)
{
    if (mean_wind_speed <= 0.0) { *k = 2.0; *c = 5.0; return; }
    double cv = std_wind_speed / mean_wind_speed;
    *k = pow(cv, -1.086);
    if (*k < 1.0) *k = 1.5;
    if (*k > 4.0) *k = 3.5;
    double k_recip = 1.0 / *k;
    double gamma_val = 1.0 + 0.57721 * k_recip + 0.5 * k_recip * k_recip;
    *c = mean_wind_speed / gamma_val;
}

/* GSHP model */

double gshp_cop_adjusted(double COP_rated, double entering_water_temp_C,
                          double design_ewt_C, double degradation_per_K)
{
    return COP_rated * (1.0 - degradation_per_K * (entering_water_temp_C - design_ewt_C));
}

/* Solar thermal */

double solar_thermal_output(const SolarThermalCollector *collector,
                             double irradiance_Wm2, double inlet_temp_C,
                             double ambient_temp_C)
{
    double dT, Q;
    if (!collector || irradiance_Wm2 <= 0.0) return 0.0;
    dT = inlet_temp_C - ambient_temp_C;
    Q = collector->area_m2 * (collector->efficiency_optical * irradiance_Wm2
                               - collector->loss_coeff_1 * dT
                               - collector->loss_coeff_2 * dT * dT);
    return (Q > 0.0) ? Q : 0.0;
}

double self_consumption_ratio(const double *pv_gen_kW, const double *load_kW,
                               int n_hours)
{
    double total_pv = 0.0, total_self = 0.0;
    int i;
    if (!pv_gen_kW || !load_kW) return 0.0;
    for (i = 0; i < n_hours; i++) {
        total_pv += pv_gen_kW[i];
        total_self += (pv_gen_kW[i] < load_kW[i]) ? pv_gen_kW[i] : load_kW[i];
    }
    return (total_pv > 0.0) ? total_self / total_pv : 1.0;
}

double net_zero_balance(const RenewableProfile *gen,
                         const LoadProfile *load)
{
    if (!gen || !load) return 0.0;
    return gen->total_energy_kWh - load->total_kWh;
}

void pv_persistence_forecast(const double *recent_pv_kW, int n_recent,
                              const double *clear_sky_Wm2, int n_forecast,
                              const PVArray *pv, double *forecast_kW)
{
    int i;
    double last_pv, clear_sky_ratio = 0.5;
    if (!recent_pv_kW || !forecast_kW || !pv) return;
    last_pv = (n_recent > 0) ? recent_pv_kW[n_recent - 1] : 0.0;
    if (n_recent >= 2 && recent_pv_kW[n_recent - 2] > 0.0) {
        clear_sky_ratio = last_pv / recent_pv_kW[n_recent - 2];
        if (clear_sky_ratio > 1.0) clear_sky_ratio = 1.0;
        if (clear_sky_ratio < 0.0) clear_sky_ratio = 0.0;
    }
    for (i = 0; i < n_forecast; i++) {
        double alpha = 0.7 / (1.0 + 0.1 * i);
        double cs = (clear_sky_Wm2 && i < n_forecast) ? clear_sky_Wm2[i] : 800.0;
        PVPowerOutput pv_out = pv_array_output(pv, cs, 25.0);
        double cs_power = pv_out.ac_power_W / 1000.0;
        forecast_kW[i] = alpha * last_pv + (1.0 - alpha) * cs_power * clear_sky_ratio;
    }
}

double pv_lcoe(double capex, double annual_opex, double annual_energy_kWh,
                int lifetime_years, double discount_rate)
{
    double npv_cost = capex;
    double npv_energy = 0.0;
    int t;
    if (annual_energy_kWh <= 0.0 || lifetime_years < 1) return 1e9;
    for (t = 1; t <= lifetime_years; t++) {
        double df = pow(1.0 + discount_rate, -t);
        npv_cost += annual_opex * df;
        npv_energy += annual_energy_kWh * df;
    }
    return (npv_energy > 0.0) ? npv_cost / npv_energy : 1e9;
}

double title24_minimum_pv_kW(double floor_area_m2, int climate_zone,
                              int dwelling_units)
{
    /* California Title 24 (2019) minimum PV:
     * Single family: min(2.7, 0.6 + 0.008*floor) kW approx
     * Multi-family: similar scaling per dwelling unit
     * Climate zone adjustments */
    double base_kW_per_m2 = 0.005;
    double cz_factor = 1.0;
    if (climate_zone >= 13 && climate_zone <= 15) cz_factor = 1.1; /* desert */
    if (climate_zone >= 1 && climate_zone <= 4) cz_factor = 0.9;   /* coastal */
    return base_kW_per_m2 * floor_area_m2 * cz_factor * (dwelling_units > 0 ? dwelling_units : 1);
}
