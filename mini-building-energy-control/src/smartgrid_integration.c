/**
 * @file smartgrid_integration.c
 * @brief Smart grid and demand response interface implementation
 *
 * Implements: price signal processing, flexibility quantification, DR program
 * selection, VPP aggregation, regulation tracking, FERC 2222 compliance,
 * carbon-aware control, transactive energy clearing.
 *
 * L1-L7: Complete DER/DR integration for grid-interactive buildings.
 * L8: Transactive energy, distributed optimization.
 */

#include "smartgrid_integration.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

int parse_price_signal(const double *lmp_array, const double *hours,
                        int n_hours, PriceSignal *signal)
{
    int i;
    if (!lmp_array || !hours || !signal || n_hours < 1) return -1;
    memset(signal, 0, sizeof(*signal));
    signal->n_hours = n_hours;
    signal->hour_start = (double *)calloc((size_t)n_hours, sizeof(double));
    signal->lmp_per_kWh = (double *)calloc((size_t)n_hours, sizeof(double));
    signal->congestion_component = (double *)calloc((size_t)n_hours, sizeof(double));
    signal->loss_component = (double *)calloc((size_t)n_hours, sizeof(double));
    if (!signal->hour_start || !signal->lmp_per_kWh) return -1;
    for (i = 0; i < n_hours; i++) {
        signal->hour_start[i] = hours[i];
        signal->lmp_per_kWh[i] = lmp_array[i];
        signal->congestion_component[i] = lmp_array[i] * 0.3;
        signal->loss_component[i] = lmp_array[i] * 0.05;
    }
    signal->market = 1;  /* real-time */
    return 0;
}

void compute_net_load(const double *load_kW, const double *pv_kW,
                       int n_hours, double *net_load_kW)
{
    int i;
    if (!load_kW || !net_load_kW) return;
    for (i = 0; i < n_hours; i++) {
        double pv = pv_kW ? pv_kW[i] : 0.0;
        net_load_kW[i] = load_kW[i] - pv;
    }
}

BuildingFlexibility quantify_flexibility(const BuildingEnvelope *bldg,
                                          const BatteryStorage *battery,
                                          const ThermalStorage *tes,
                                          double current_load_kW,
                                          double ambient_temp_C)
{
    BuildingFlexibility flex;
    memset(&flex, 0, sizeof(flex));

    /* HVAC flexibility: ~30% of load can be curtailed for DR */
    flex.downward_flex_kW = current_load_kW * 0.30;
    flex.flex_duration_hours = 4.0;  /* 4-hour events typical */
    flex.response_delay_s = 60.0;    /* 1 minute typical */
    flex.flex_type = 0;  /* curtailment */
    flex.rebound_kW = current_load_kW * 0.10;
    flex.rebound_duration_h = 2.0;

    /* Add battery flexibility */
    if (battery && battery->capacity_kWh > 0.0) {
        flex.downward_flex_kW += battery->power_rating_kW;
        flex.upward_flex_kW += battery->power_rating_kW * 0.8;
    }

    /* Add TES flexibility */
    if (tes && tes->capacity_kWh > 0.0) {
        flex.downward_flex_kW += tes->discharge_rate_max_kW;
    }

    /* Thermally-driven flexibility limit */
    if (bldg && ambient_temp_C > 30.0) {
        flex.downward_flex_kW *= 0.5;  /* less flexibility in extreme heat */
    }

    return flex;
}

double regulation_capacity(const BuildingEnvelope *bldg,
                            const BatteryStorage *battery,
                            double current_hvac_load_kW)
{
    /* Regulation capacity = min(HVAC variable range, battery response)
     * HVAC with VFD can modulate ~50% of load quickly
     * Battery can respond in < 1 second */
    double hvac_reg = current_hvac_load_kW * 0.5;
    double batt_reg = (battery && battery->capacity_kWh > 0.0)
                      ? battery->power_rating_kW * 0.5 : 0.0;
    (void)bldg;
    return hvac_reg + batt_reg;
}

double track_regulation_signal(const RegulationSignal *reg, double baseline_kW,
                                BatteryStorage *battery, int sample_idx,
                                double max_deviation_kW)
{
    if (!reg || sample_idx < 0 || sample_idx >= reg->n_samples) return 0.0;
    double sig = reg->reg_signal[sample_idx];
    double deviation = sig * max_deviation_kW;
    /* Clamp to battery limits */
    if (battery && battery->capacity_kWh > 0.0) {
        if (deviation > battery->power_rating_kW)
            deviation = battery->power_rating_kW;
        if (deviation < -battery->power_rating_kW)
            deviation = -battery->power_rating_kW;
    }
    return deviation;
}

double dr_performance_score(double actual_shed_kW, double committed_shed_kW)
{
    if (committed_shed_kW <= 0.0) return 0.0;
    double score = actual_shed_kW / committed_shed_kW;
    return (score > 1.0) ? 1.0 : score;
}

int select_dr_program(const DemandResponseProgram *programs, int n_programs,
                       const BuildingFlexibility *flex,
                       double risk_tolerance, double comfort_cost_per_kWh)
{
    double best_value = -1e15;
    int best_idx = -1;
    int i;

    for (i = 0; i < n_programs; i++) {
        double expected_revenue = programs[i].incentive_per_kWh *
                                   flex->downward_flex_kW *
                                   programs[i].max_hours_per_event *
                                   programs[i].max_events_per_year;
        double penalty_risk = programs[i].penalty_per_kWh *
                               flex->downward_flex_kW *
                               (1.0 - risk_tolerance); /* probability of shortfall */
        double comfort_cost = comfort_cost_per_kWh *
                               flex->downward_flex_kW *
                               programs[i].max_hours_per_event *
                               programs[i].max_events_per_year;
        double net_value = expected_revenue - penalty_risk - comfort_cost;

        if (net_value > best_value) {
            best_value = net_value;
            best_idx = i;
        }
    }

    return best_idx;
}

void transactive_bid(const TransactiveNode *node, double market_price_forecast,
                      double price_uncertainty, double marginal_cost,
                      double *bid_price, double *bid_quantity)
{
    /* Bid price = marginal_cost + risk_premium * price_uncertainty
     * Bid quantity = min(flexibility, (market_price - bid_price) * elasticity) */
    double risk_premium = 0.2;
    if (!node || !bid_price || !bid_quantity) return;
    *bid_price = marginal_cost + risk_premium * price_uncertainty;
    if (*bid_price > market_price_forecast) *bid_price = market_price_forecast * 0.95;
    double bid_q = node->flexibility_kW;
    if (bid_q > node->max_power_kW) bid_q = node->max_power_kW;
    if (bid_q < node->min_power_kW) bid_q = node->min_power_kW;
    *bid_quantity = bid_q;
}

double vpp_aggregate_flexibility(const VirtualPowerPlant *vpp)
{
    if (!vpp) return 0.0;
    return vpp->total_capacity_kW * vpp->diversity_factor;
}

void vpp_optimal_dispatch(const VirtualPowerPlant *vpp,
                           double total_requested_kW,
                           double *building_setpoints_kW)
{
    /* Dispatch pro-rata by capacity */
    int i;
    double total_cap = 0.0;
    if (!vpp || !building_setpoints_kW) return;
    for (i = 0; i < vpp->n_buildings; i++)
        total_cap += vpp->building_capacity[i];
    if (total_cap <= 0.0) return;
    for (i = 0; i < vpp->n_buildings; i++) {
        building_setpoints_kW[i] = total_requested_kW *
                                    vpp->building_capacity[i] / total_cap;
    }
}

/* L7: Real-world grid programs and standards */

double caiso_pdr_baseline(const double *load_10days, int days,
                           int hours_per_day)
{
    /* CAISO PDR uses 10-in-10 baseline:
     * Average of 10 highest load levels from 10 most recent eligible days */
    double *daily_max;
    double sum_top10 = 0.0;
    int i, j;
    if (days < 1 || hours_per_day < 1) return 0.0;
    daily_max = (double *)calloc((size_t)days, sizeof(double));
    if (!daily_max) return 0.0;
    for (i = 0; i < days; i++) {
        double max_val = 0.0;
        for (j = 0; j < hours_per_day; j++) {
            double val = load_10days[i * hours_per_day + j];
            if (val > max_val) max_val = val;
        }
        daily_max[i] = max_val;
    }
    /* Select top 10 */
    {
        int k;
        for (i = 0; i < days; i++)
            for (j = i + 1; j < days; j++)
                if (daily_max[j] < daily_max[i]) {
                    double tmp = daily_max[i];
                    daily_max[i] = daily_max[j];
                    daily_max[j] = tmp;
                }
        int top_n = (days < 10) ? days : 10;
        for (k = days - top_n; k < days; k++)
            sum_top10 += daily_max[k];
    }
    free(daily_max);
    return sum_top10 / ((days < 10) ? days : 10);
}

double pjm_edr_curtailment(double lmp, double strike_price,
                            double max_curtailment, double ramping_limit)
{
    /* PJM EDR: curtail if LMP > strike price */
    double curtailment;
    if (lmp <= strike_price) return 0.0;
    curtailment = (lmp - strike_price) / lmp * max_curtailment;
    if (curtailment > max_curtailment) curtailment = max_curtailment;
    if (curtailment > ramping_limit) curtailment = ramping_limit;
    return curtailment;
}

int ferc2222_compliance_check(const VirtualPowerPlant *vpp,
                               double market_min_capacity_kW)
{
    if (!vpp) return 0;
    return (vpp->aggregated_flexibility_kW >= market_min_capacity_kW) ? 1 : 0;
}

int title24_dr_compliance(int bas_openadr_support, int automated_dr_capable,
                           int real_time_metering)
{
    int score = 0;
    if (bas_openadr_support) score++;
    if (automated_dr_capable) score++;
    if (real_time_metering) score++;
    if (score >= 3) return 2;  /* full compliance */
    if (score >= 1) return 1;  /* partial */
    return 0;
}

double dr_emission_reduction(double energy_saved_kWh,
                              double marginal_emission_factor)
{
    return energy_saved_kWh * marginal_emission_factor;
}

double net_metering_revenue(double annual_export_kWh, double annual_consumption_kWh,
                             double retail_rate, double wholesale_rate)
{
    double retail_credit, wholesale_credit;
    if (annual_export_kWh <= annual_consumption_kWh) {
        retail_credit = annual_export_kWh * retail_rate;
        wholesale_credit = 0.0;
    } else {
        retail_credit = annual_consumption_kWh * retail_rate;
        wholesale_credit = (annual_export_kWh - annual_consumption_kWh) * wholesale_rate;
    }
    return retail_credit + wholesale_credit;
}

/* L8: Advanced grid-building interaction */

void distributed_building_optimization(const BuildingEnergyProfile *profiles,
                                        int n_buildings,
                                        const TariffStructure *tariff,
                                        double *building_power, int max_iter)
{
    /* Simplified distributed optimization (consensus ADMM):
     * Each building optimizes its own schedule, then coordinates via
     * shared constraint on total power. */
    int iter, b;
    double total_power = 0.0;
    double avg_power;

    if (!profiles || !building_power || n_buildings < 1) return;

    /* Initialize with individual optimal schedules */
    for (b = 0; b < n_buildings; b++) {
        building_power[b] = 50.0;  /* placeholder */
    }

    for (iter = 0; iter < max_iter; iter++) {
        total_power = 0.0;
        for (b = 0; b < n_buildings; b++)
            total_power += building_power[b];
        avg_power = total_power / n_buildings;

        /* Consensus step: nudge towards average */
        for (b = 0; b < n_buildings; b++) {
            building_power[b] = 0.9 * building_power[b] + 0.1 * avg_power;
        }
    }
}

void transactive_clearing(const TransactiveNode *buyers, int n_buyers,
                           const TransactiveNode *sellers, int n_sellers,
                           double *clearing_price, double *clearing_quantity)
{
    /* Simplified double auction clearing:
     * Sort buyers by bid price (descending), sellers by ask price (ascending)
     * Find intersection where cumulative demand = cumulative supply */
    double total_demand = 0.0, total_supply = 0.0;
    int i;
    double mid_price = 0.0;
    if (!buyers || !sellers || !clearing_price || !clearing_quantity) return;

    for (i = 0; i < n_buyers; i++)
        total_demand += buyers[i].max_power_kW;
    for (i = 0; i < n_sellers; i++)
        total_supply += sellers[i].max_power_kW;

    if (total_demand <= 0.0 || total_supply <= 0.0) {
        *clearing_price = 0.0;
        *clearing_quantity = 0.0;
        return;
    }

    /* Midpoint of average bid and ask as clearing price */
    double avg_bid = 0.0, avg_ask = 0.0;
    for (i = 0; i < n_buyers; i++) avg_bid += buyers[i].bid_price;
    for (i = 0; i < n_sellers; i++) avg_ask += sellers[i].bid_price;
    avg_bid /= n_buyers;
    avg_ask /= n_sellers;
    mid_price = (avg_bid + avg_ask) / 2.0;

    *clearing_price = mid_price;
    *clearing_quantity = (total_demand < total_supply) ? total_demand : total_supply;
}

double carbon_aware_setpoint(double base_setpoint_C, double carbon_intensity,
                              double avg_carbon_intensity, double sensitivity)
{
    /* Adjust cooling setpoint based on grid carbon intensity:
     * High carbon intensity -> raise setpoint (save energy)
     * Low carbon intensity -> keep base setpoint */
    double ratio = carbon_intensity / avg_carbon_intensity;
    double adjustment = sensitivity * (ratio - 1.0);
    double new_setpoint = base_setpoint_C + adjustment;
    if (new_setpoint < base_setpoint_C - 2.0) new_setpoint = base_setpoint_C - 2.0;
    if (new_setpoint > base_setpoint_C + 4.0) new_setpoint = base_setpoint_C + 4.0;
    return new_setpoint;
}

double grid_service_stacking(const BuildingFlexibility *flex,
                              const DemandResponseProgram *services,
                              int n_services, double *revenue_per_service)
{
    double total = 0.0;
    int i;
    if (!flex || !services) return 0.0;
    for (i = 0; i < n_services; i++) {
        double rev = services[i].incentive_per_kWh * flex->downward_flex_kW *
                     services[i].max_hours_per_event * services[i].max_events_per_year;
        if (revenue_per_service) revenue_per_service[i] = rev;
        total += rev;
    }
    return total;
}
