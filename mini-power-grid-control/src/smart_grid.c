/**
 * smart_grid.c
 *
 * Smart Grid and Distributed Energy Resources (DER) implementation.
 * Covers solar/wind power computation, battery SOC tracking,
 * islanding detection, microgrid dispatch, demand response,
 * and LCOE calculation.
 *
 * Every function implements one independent knowledge point
 * from smart grid and renewable energy integration theory.
 *
 * Reference: IEEE 1547-2018; Hatziargyriou, "Microgrids:
 *   Architectures and Control" (2014); NREL SAM documentation.
 */

#include "smart_grid.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ================================================================
 * L1: DER initialization
 * ================================================================ */

void sg_der_init(DER *der, DERType type, int bus_id, double P_rated,
                 double soc_init, double efficiency, double ramp_rate) {
    if (!der) return;
    der->id = 0;
    der->type = type;
    der->bus_id = bus_id;
    der->P_rated = P_rated;
    der->P_current = 0.0;
    der->Q_current = 0.0;
    der->soc = soc_init;
    der->soc_min = 0.1;
    der->soc_max = 0.9;
    der->efficiency = efficiency;
    der->ramp_rate = ramp_rate;
    der->online = 1;
}

/* ================================================================
 * L3: Renewable power generation models (physical engineering)
 * ================================================================ */

double sg_solar_power(double irradiance, double area, double efficiency,
                      double temperature, double beta) {
    /* P = irradiance * area * eta * (1 - beta * (T_cell - T_ref))
     * irradiance: W/m^2
     * area: m^2
     * eta: module efficiency (0-1)
     * temperature: cell temperature in Celsius
     * beta: temperature coefficient (typically -0.004 to -0.005 per degree C)
     * T_ref: 25 C (standard test conditions)
     *
     * Returns power in Watts.
     * Reference: Duffie & Beckman, "Solar Engineering of Thermal
     *   Processes" (4th ed, 2013). */
    if (irradiance < 0.0) irradiance = 0.0;
    if (area < 0.0) return 0.0;
    if (efficiency < 0.0 || efficiency > 1.0) return 0.0;

    double temp_factor = 1.0 + beta * (temperature - 25.0);
    if (temp_factor < 0.0) temp_factor = 0.0;

    return irradiance * area * efficiency * temp_factor;
}

double sg_wind_power(double wind_speed, double air_density,
                     double rotor_area, double Cp) {
    /* P = 0.5 * rho * A * Cp * v^3
     * rho: air density (kg/m^3), typically 1.225 at sea level
     * A: rotor swept area (m^2), A = pi * R^2
     * Cp: power coefficient (Betz limit: max = 16/27 ~= 0.593)
     * v: wind speed (m/s)
     *
     * Returns power in Watts.
     * Reference: Manwell, McGowan, Rogers, "Wind Energy Explained"
     *   (2nd ed, 2009). */
    if (wind_speed < 0.0) return 0.0;
    if (air_density <= 0.0) return 0.0;
    if (rotor_area <= 0.0) return 0.0;
    if (Cp < 0.0 || Cp > 0.593) Cp = 0.35;  /* Typical modern turbine */

    return 0.5 * air_density * rotor_area * Cp *
           wind_speed * wind_speed * wind_speed;
}

/* ================================================================
 * L5: Battery state of charge tracking
 * ================================================================ */

double sg_battery_soc_update(double soc_current, double P, double dt,
                              double capacity, double efficiency) {
    /* SOC_new = SOC_old + (P_charge * eta - P_discharge/eta) * dt / E_cap
     *
     * P > 0: charging (power flows into battery)
     * P < 0: discharging (power flows out of battery)
     * capacity: Wh (watt-hours) or J (consistent with dt and P units)
     * dt: time step in hours (if P in W and capacity in Wh)
     *
     * Returns new SOC (clamped between 0 and 1).
     * Reference: Tremblay & Dessaint (2009), "Generic Battery Model". */

    if (capacity <= 0.0) return soc_current;
    if (efficiency <= 0.0 || efficiency > 1.0) efficiency = 0.9;

    double energy_change;
    if (P >= 0.0) {
        /* Charging: energy stored = P * dt * eta */
        energy_change = P * dt * efficiency;
    } else {
        /* Discharging: energy extracted = |P| * dt / eta */
        energy_change = P * dt / efficiency;  /* P is negative */
    }

    double delta_soc = energy_change / capacity;
    double new_soc = soc_current + delta_soc;

    /* Clamp to [0, 1] */
    if (new_soc < 0.0) new_soc = 0.0;
    if (new_soc > 1.0) new_soc = 1.0;

    return new_soc;
}

/* ================================================================
 * L2: Islanding detection methods (IEEE 1547)
 * ================================================================ */

int sg_islanding_detect_rocof(double df_dt, double threshold) {
    /* Rate of Change of Frequency (ROCOF) method.
     * If |df/dt| > threshold, islanding is likely.
     * Typical thresholds: 0.1 to 1.0 Hz/s.
     *
     * Reference: IEEE 1547-2018, Clause 6.4. */
    if (threshold <= 0.0) return 0;
    return (fabs(df_dt) > threshold) ? 1 : 0;
}

int sg_islanding_detect_vector_shift(double delta_theta, double threshold) {
    /* Vector shift (phase jump) detection.
     * When islanding occurs, the phase angle between voltage
     * and current shifts abruptly.
     * Typical threshold: 3 to 10 degrees (0.05 to 0.17 radians).
     *
     * Reference: IEC 62116. */
    if (threshold <= 0.0) return 0;
    return (fabs(delta_theta) > threshold) ? 1 : 0;
}

/* ================================================================
 * L2: Frequency droop control for islanded microgrids
 * ================================================================ */

double sg_frequency_droop(double f_meas, double f_nominal, double K_f) {
    /* P-frequency droop: Delta_P = -K_f * (f_meas - f_nominal)
     * K_f: droop gain (MW/Hz), typically negative for generator action.
     *
     * When frequency drops below nominal (sign of load > generation),
     * the droop controller commands increased generation.
     *
     * Reference: Kundur, Ch.11; IEEE Std 1547. */
    if (K_f >= 0.0) {
        /* Default sign: K_f should be negative for P-f droop */
        return 0.0;
    }
    return K_f * (f_meas - f_nominal);
}

/* ================================================================
 * L7: Microgrid dispatch algorithm
 * ================================================================ */

void sg_microgrid_dispatch(Microgrid *mg) {
    if (!mg) return;

    /* Compute net power imbalance */
    double P_load = mg->P_load_total;
    double P_gen = 0.0;
    double P_renew = 0.0;
    double P_batt_avail = 0.0;

    /* Sum available generation by type */
    for (int i = 0; i < mg->n_ders; i++) {
        DER *der = &mg->ders[i];
        if (!der->online) continue;

        switch (der->type) {
            case DER_SOLAR:
            case DER_WIND:
                /* Renewables: use current available power */
                P_renew += der->P_current;
                P_gen += der->P_current;
                break;
            case DER_BATTERY:
                /* Battery available for dispatch */
                if (der->soc > der->soc_min && der->P_current > 0) {
                    P_batt_avail += der->P_current;
                }
                P_gen += der->P_current;
                break;
            default:
                /* Dispatchable (fuel cell, microturbine, diesel) */
                P_gen += fmin(der->P_current, der->P_rated);
                break;
        }
    }

    mg->P_gen_total = P_gen;

    /* If islanded and deficit, increase dispatchable generation */
    if (mg->is_islanded && P_gen < P_load) {
        double deficit = P_load - P_gen;
        for (int i = 0; i < mg->n_ders && deficit > 0.01; i++) {
            DER *der = &mg->ders[i];
            if (!der->online) continue;
            if (der->type == DER_SOLAR || der->type == DER_WIND) continue;
            if (der->type == DER_BATTERY) {
                /* Discharge battery to meet deficit */
                double batt_p = fmin(deficit, der->P_rated);
                if (der->soc > der->soc_min) {
                    der->P_current += batt_p;
                    deficit -= batt_p;
                }
            } else {
                /* Increase dispatchable DER */
                double headroom = der->P_rated - der->P_current;
                double increase = fmin(deficit, headroom);
                if (increase > 0.0) {
                    der->P_current += increase;
                    deficit -= increase;
                }
            }
        }
    }

    /* If surplus and batteries can charge, store excess */
    if (mg->is_islanded && P_gen > P_load) {
        double surplus = P_gen - P_load;
        for (int i = 0; i < mg->n_ders && surplus > 0.01; i++) {
            DER *der = &mg->ders[i];
            if (der->type == DER_BATTERY && der->soc < der->soc_max) {
                double charge_p = fmin(surplus, der->P_rated);
                der->P_current -= charge_p;  /* Reduce net output = charge */
                surplus -= charge_p;
            }
        }
    }

    mg->P_gen_total = 0.0;
    for (int i = 0; i < mg->n_ders; i++) {
        if (mg->ders[i].online) {
            mg->P_gen_total += mg->ders[i].P_current;
        }
    }
}

double sg_power_balance(const Microgrid *mg) {
    if (!mg) return 0.0;
    return mg->P_gen_total - mg->P_load_total;
}

/* ================================================================
 * L7: Demand response optimization
 * ================================================================ */

double sg_demand_response_curtailment(double flexible_load, double price,
                                       double base_price, double elasticity) {
    /* Linear demand response model:
     * Q_DR = flexible_load * [1 + elasticity * (price - base_price)/base_price]
     * Curtailment = flexible_load - Q_DR
     *
     * elasticity < 0 (demand decreases as price increases)
     * typical values: -0.1 to -0.5 for short-term residential
     *
     * Returns: curtailed load (MW), in [0, flexible_load].
     * Reference: Kirschen & Strbac, "Fundamentals of Power System
     *   Economics" (2nd ed, 2018). */
    if (flexible_load <= 0.0) return 0.0;
    if (base_price <= 0.0) return 0.0;

    double price_ratio = (price - base_price) / base_price;
    double q_dr = flexible_load * (1.0 + elasticity * price_ratio);
    if (q_dr < 0.0) q_dr = 0.0;
    if (q_dr > flexible_load) q_dr = flexible_load;

    double curtailment = flexible_load - q_dr;
    return curtailment;
}

/* ================================================================
 * L8: Renewable forecasting (persistence baseline)
 * ================================================================ */

double sg_forecast_solar_persistence(double current_irradiance) {
    /* Persistence forecast: next value equals current value.
     * This is the simplest forecasting method and serves as
     * the baseline for more advanced models (ARIMA, neural networks).
     * Surprisingly effective for very short horizons (< 1 hour). */
    return current_irradiance;
}

double sg_forecast_wind_persistence(double current_wind_speed) {
    return current_wind_speed;
}

/* ================================================================
 * L2: Microgrid self-sufficiency check
 * ================================================================ */

int sg_microgrid_self_sufficiency(const Microgrid *mg) {
    if (!mg) return 0;
    /* Sum max output of all online DERs */
    double P_max_total = 0.0;
    for (int i = 0; i < mg->n_ders; i++) {
        if (mg->ders[i].online) {
            P_max_total += mg->ders[i].P_rated;
        }
    }
    /* Consider battery energy reserve */
    for (int i = 0; i < mg->n_ders; i++) {
        if (mg->ders[i].type == DER_BATTERY) {
            /* Battery can provide rated power for some duration */
            /* But rated power already counted above */
        }
    }
    return (P_max_total >= mg->P_load_total * 1.1) ? 1 : 0;
}

/* ================================================================
 * L7: Levelized Cost of Energy (LCOE)
 * ================================================================ */

double sg_lcoe(double capital_cost, double om_cost, double P_rated,
               double capacity_factor, double discount_rate, int lifetime_years) {
    /* LCOE = (C_cap * CRF + C_OM) / (8760 * CF * P_rated)
     *
     * CRF = r * (1+r)^n / ((1+r)^n - 1)  (capital recovery factor)
     * C_cap: total capital cost ($)
     * C_OM: annual O&M cost ($/year)
     * P_rated: rated power (kW)
     * CF: capacity factor (0-1)
     * r: discount rate (0-1, e.g., 0.05 = 5%)
     * n: lifetime (years)
     *
     * Returns LCOE in $/kWh.
     * Reference: NREL, "Simple Levelized Cost of Energy Calculator". */

    if (P_rated <= 0.0 || capacity_factor <= 0.0 || lifetime_years <= 0) {
        return 1e10;  /* Infinite cost */
    }

    /* Capital Recovery Factor */
    double crf;
    if (discount_rate <= 0.0) {
        crf = 1.0 / (double)lifetime_years;  /* Simple straight-line */
    } else {
        double rp1_n = pow(1.0 + discount_rate, (double)lifetime_years);
        crf = discount_rate * rp1_n / (rp1_n - 1.0);
    }

    double annual_capital = capital_cost * crf;
    double annual_total = annual_capital + om_cost;
    double annual_energy = 8760.0 * capacity_factor * P_rated;  /* kWh/year */

    if (annual_energy <= 0.0) return 1e10;

    return annual_total / annual_energy;
}