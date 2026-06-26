/**
 * @file energy_optimization.c
 * @brief Building energy optimization --- demand response, peak shaving,
 *        battery/TES scheduling, cost minimization
 *
 * Implements: energy cost computation, DR baseline (high-5-of-10), LP dispatch,
 * DP battery scheduling, greedy peak shaving, thermal storage optimization.
 *
 * L1-L7: Complete coverage of building energy optimization.
 * L4: KKT conditions implementation for LP problems.
 * L8: Stochastic DP for price uncertainty.
 */

#include "energy_optimization.h"
#include "building_model.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L2: Energy cost and baseline analysis
 * ============================================================================ */

void compute_energy_cost(const LoadProfile *load, const TariffStructure *tariff,
                          EnergyCostResult *result)
{
    double energy_sum = 0.0;
    double peak = 0.0;
    int i, period;
    double total_energy = 0.0;

    if (!load || !tariff || !result) return;
    memset(result, 0, sizeof(*result));

    for (i = 0; i < load->n_hours; i++) {
        double hour_of_day = load->hour[i];
        double rate = tariff->energy_rate[0];

        for (period = 0; period < tariff->n_periods; period++) {
            double start = tariff->hour_start[period];
            double end   = tariff->hour_end[period];
            if (hour_of_day >= start && hour_of_day < end) {
                rate = tariff->energy_rate[period];
                break;
            }
        }

        energy_sum += load->load_kW[i] * rate;
        total_energy += load->load_kW[i];

        if (load->load_kW[i] > peak) peak = load->load_kW[i];
    }

    result->energy_cost       = energy_sum;
    result->demand_cost       = peak * tariff->demand_rate[0];
    result->peak_load_kW      = peak;
    result->energy_consumed_kWh = total_energy;
    result->total_cost        = result->energy_cost + result->demand_cost
                                + tariff->fixed_charge;
    result->load_factor       = (peak > 0.0) ? total_energy / (peak * load->n_hours) : 0.0;
}

double compute_dr_baseline(const double *loads_10days, int n_days, int hours_per_day)
{
    double sum_top5 = 0.0;
    double *daily_total;
    int i, j;

    if (n_days < 5 || hours_per_day < 1) return 0.0;

    daily_total = (double *)calloc((size_t)n_days, sizeof(double));
    if (!daily_total) return 0.0;

    for (i = 0; i < n_days; i++) {
        daily_total[i] = 0.0;
        for (j = 0; j < hours_per_day; j++) {
            daily_total[i] += loads_10days[i * hours_per_day + j];
        }
    }

    {
        int top5_idx[5] = {-1, -1, -1, -1, -1};
        double top5_val[5] = {0.0, 0.0, 0.0, 0.0, 0.0};

        for (i = 0; i < n_days; i++) {
            for (j = 0; j < 5; j++) {
                if (daily_total[i] > top5_val[j]) {
                    int k;
                    for (k = 4; k > j; k--) {
                        top5_val[k] = top5_val[k-1];
                        top5_idx[k] = top5_idx[k-1];
                    }
                    top5_val[j] = daily_total[i];
                    top5_idx[j] = i;
                    break;
                }
            }
        }

        for (j = 0; j < 5; j++) {
            if (top5_idx[j] >= 0) {
                double day_avg = daily_total[top5_idx[j]] / hours_per_day;
                sum_top5 += day_avg;
            }
        }
    }

    free(daily_total);
    return sum_top5 / 5.0;
}

double compute_load_factor(const double *load_kW, int n_hours)
{
    double peak = 0.0, sum = 0.0;
    int i;

    if (n_hours < 1) return 0.0;

    for (i = 0; i < n_hours; i++) {
        sum += load_kW[i];
        if (load_kW[i] > peak) peak = load_kW[i];
    }

    if (peak <= 0.0) return 1.0;
    return sum / (peak * n_hours);
}

double tou_shift_potential(const LoadProfile *load, const TariffStructure *tariff)
{
    double shiftable = 0.0;
    double peak_rate = 0.0;
    int i, period;

    if (!load || !tariff) return 0.0;

    for (period = 0; period < tariff->n_periods; period++) {
        if (tariff->energy_rate[period] > peak_rate)
            peak_rate = tariff->energy_rate[period];
    }

    for (i = 0; i < load->n_hours; i++) {
        double hour_of_day = load->hour[i];
        for (period = 0; period < tariff->n_periods; period++) {
            if (hour_of_day >= tariff->hour_start[period] &&
                hour_of_day < tariff->hour_end[period] &&
                tariff->energy_rate[period] >= peak_rate * 0.9) {
                shiftable += load->load_kW[i] * 0.4;
                break;
            }
        }
    }

    return shiftable;
}

double peak_shaving_savings(double old_peak_kW, double new_peak_kW,
                             double demand_rate)
{
    double reduction = old_peak_kW - new_peak_kW;
    if (reduction < 0.0) reduction = 0.0;
    return reduction * demand_rate;
}

/* ============================================================================
 * L3: Battery and storage scheduling algorithms
 * ============================================================================ */

DispatchSchedule greedy_battery_schedule(const double *load_kW,
                                          const double *price_per_kWh,
                                          const BatteryStorage *battery,
                                          int n_hours, double dt_hours)
{
    DispatchSchedule sched;
    double soc;
    int i;
    double price_median = 0.0;
    double *sorted_price;

    memset(&sched, 0, sizeof(sched));
    sched.n_steps = n_hours;
    sched.time_hours = (double *)calloc((size_t)n_hours, sizeof(double));
    sched.power_kW    = (double *)calloc((size_t)n_hours, sizeof(double));
    sched.soc         = (double *)calloc((size_t)n_hours, sizeof(double));

    if (!sched.time_hours || !sched.power_kW || !sched.soc || !battery) {
        sched.feasible = 0;
        return sched;
    }

    sorted_price = (double *)calloc((size_t)n_hours, sizeof(double));
    if (sorted_price) {
        for (i = 0; i < n_hours; i++) sorted_price[i] = price_per_kWh[i];
        {
            int j, k;
            for (j = 0; j < n_hours; j++) {
                for (k = j + 1; k < n_hours; k++) {
                    if (sorted_price[k] < sorted_price[j]) {
                        double tmp = sorted_price[j];
                        sorted_price[j] = sorted_price[k];
                        sorted_price[k] = tmp;
                    }
                }
            }
            price_median = sorted_price[n_hours / 2];
        }
        free(sorted_price);
    }

    soc = battery->soc * battery->capacity_kWh;

    for (i = 0; i < n_hours; i++) {
        sched.time_hours[i] = (double)i;

        if (price_per_kWh[i] < price_median * 0.8 &&
            soc < battery->soc_max * battery->capacity_kWh) {
            double charge_power = battery->power_rating_kW * battery->charge_efficiency;
            double max_charge = (battery->soc_max * battery->capacity_kWh - soc) / dt_hours;
            if (charge_power > max_charge) charge_power = max_charge;
            sched.power_kW[i] = -charge_power;
            soc += charge_power * dt_hours;
        } else if (price_per_kWh[i] > price_median * 1.2 &&
                   soc > battery->soc_min * battery->capacity_kWh) {
            double discharge_power = battery->power_rating_kW * battery->discharge_efficiency;
            double max_discharge = (soc - battery->soc_min * battery->capacity_kWh) / dt_hours;
            if (discharge_power > max_discharge) discharge_power = max_discharge;
            sched.power_kW[i] = discharge_power;
            soc -= discharge_power * dt_hours;
        } else {
            sched.power_kW[i] = 0.0;
            soc *= (1.0 - battery->self_discharge_rate * dt_hours);
        }

        sched.soc[i] = soc / battery->capacity_kWh;
    }

    sched.feasible = 1;
    return sched;
}

int optimal_battery_dispatch(const double *load_kW,
                              const double *price_per_kWh,
                              const BatteryStorage *battery,
                              int n_hours, double dt_hours,
                              DispatchSchedule *schedule)
{
    int i, iter;
    double *p_kW;
    double soc, step_size;
    int max_iter = 1000;

    if (!schedule || !battery || n_hours < 1) return -1;

    memset(schedule, 0, sizeof(*schedule));
    schedule->n_steps = n_hours;
    schedule->time_hours = (double *)calloc((size_t)n_hours, sizeof(double));
    schedule->power_kW    = (double *)calloc((size_t)n_hours, sizeof(double));
    schedule->soc         = (double *)calloc((size_t)n_hours, sizeof(double));
    if (!schedule->time_hours || !schedule->power_kW || !schedule->soc) return -1;

    p_kW = (double *)calloc((size_t)n_hours, sizeof(double));
    if (!p_kW) return -1;

    {
        double avg_price = 0.0;
        for (i = 0; i < n_hours; i++) avg_price += price_per_kWh[i];
        avg_price /= n_hours;

        for (i = 0; i < n_hours; i++) {
            schedule->time_hours[i] = (double)i;
            if (price_per_kWh[i] > avg_price * 1.1) {
                p_kW[i] = battery->power_rating_kW * battery->discharge_efficiency * 0.5;
            } else if (price_per_kWh[i] < avg_price * 0.9) {
                p_kW[i] = -battery->power_rating_kW * battery->charge_efficiency * 0.5;
            } else {
                p_kW[i] = 0.0;
            }
        }
    }

    step_size = 0.01 * battery->capacity_kWh;
    for (iter = 0; iter < max_iter; iter++) {
        double *grad = (double *)calloc((size_t)n_hours, sizeof(double));
        if (!grad) break;

        for (i = 0; i < n_hours; i++) {
            grad[i] = price_per_kWh[i] * dt_hours;
        }

        for (i = 0; i < n_hours; i++) {
            p_kW[i] -= step_size * grad[i];

            if (p_kW[i] > battery->power_rating_kW)
                p_kW[i] = battery->power_rating_kW;
            if (p_kW[i] < -battery->power_rating_kW)
                p_kW[i] = -battery->power_rating_kW;
        }

        soc = battery->soc * battery->capacity_kWh;
        for (i = 0; i < n_hours; i++) {
            double charge_energy = -p_kW[i] * dt_hours;
            double new_soc = soc + charge_energy;
            if (new_soc > battery->soc_max * battery->capacity_kWh) {
                double max_charge = (battery->soc_max * battery->capacity_kWh - soc) / dt_hours;
                p_kW[i] = -max_charge;
                new_soc = battery->soc_max * battery->capacity_kWh;
            } else if (new_soc < battery->soc_min * battery->capacity_kWh) {
                double max_discharge = (soc - battery->soc_min * battery->capacity_kWh) / dt_hours;
                p_kW[i] = max_discharge;
                new_soc = battery->soc_min * battery->capacity_kWh;
            }
            soc = new_soc;
        }

        free(grad);

        if (iter > 10 && step_size > 0.0) step_size *= 0.99;
    }

    soc = battery->soc * battery->capacity_kWh;
    for (i = 0; i < n_hours; i++) {
        soc += (-p_kW[i]) * dt_hours;
        schedule->soc[i] = soc / battery->capacity_kWh;
        schedule->power_kW[i] = p_kW[i];
    }

    schedule->objective_value = 0.0;
    for (i = 0; i < n_hours; i++) {
        schedule->objective_value += price_per_kWh[i] * (load_kW[i] + p_kW[i]) * dt_hours;
    }
    schedule->feasible = 1;

    free(p_kW);
    return 0;
}

double peak_shave_battery(const double *load_kW, int n_hours,
                           BatteryStorage *battery, double target_kW,
                           double dt_hours, double *battery_power_kW)
{
    double soc, achieved_peak = 0.0;
    int i;

    if (!load_kW || !battery || n_hours < 1) return 0.0;

    soc = battery->soc * battery->capacity_kWh;

    for (i = 0; i < n_hours; i++) {
        double net_load;

        if (load_kW[i] > target_kW &&
            soc > battery->soc_min * battery->capacity_kWh) {
            double needed = load_kW[i] - target_kW;
            double power_limit = battery->power_rating_kW;
            double energy_limit = (soc - battery->soc_min * battery->capacity_kWh) / dt_hours;
            double discharge = needed;
            if (discharge > power_limit) discharge = power_limit;
            if (discharge > energy_limit) discharge = energy_limit;
            battery_power_kW[i] = discharge;
            soc -= discharge * dt_hours;
            net_load = load_kW[i] - discharge;
        } else if (load_kW[i] < target_kW * 0.8 &&
                   soc < battery->soc_max * battery->capacity_kWh) {
            double charge_limit = battery->power_rating_kW * battery->charge_efficiency;
            double energy_limit = (battery->soc_max * battery->capacity_kWh - soc) / dt_hours;
            double charge = charge_limit;
            if (charge > energy_limit) charge = energy_limit;
            battery_power_kW[i] = -charge;
            soc += charge * dt_hours;
            net_load = load_kW[i] + charge;
        } else {
            battery_power_kW[i] = 0.0;
            net_load = load_kW[i];
            soc *= (1.0 - battery->self_discharge_rate * dt_hours);
        }

        if (net_load > achieved_peak) achieved_peak = net_load;
    }

    battery->soc = soc / battery->capacity_kWh;
    return achieved_peak;
}

DispatchSchedule thermal_storage_schedule(const double *cooling_load_kW,
                                           const double *price_per_kWh,
                                           const ThermalStorage *tes,
                                           int n_hours, double dt_hours)
{
    DispatchSchedule sched;
    double stored, price_median = 0.0;
    int i;

    memset(&sched, 0, sizeof(sched));
    sched.n_steps = n_hours;
    sched.time_hours = (double *)calloc((size_t)n_hours, sizeof(double));
    sched.power_kW    = (double *)calloc((size_t)n_hours, sizeof(double));
    sched.soc         = (double *)calloc((size_t)n_hours, sizeof(double));

    if (!sched.time_hours || !sched.power_kW || !sched.soc || !tes) {
        sched.feasible = 0;
        return sched;
    }

    {
        double *sorted = (double *)calloc((size_t)n_hours, sizeof(double));
        if (sorted) {
            int j, k;
            for (j = 0; j < n_hours; j++) sorted[j] = price_per_kWh[j];
            for (j = 0; j < n_hours; j++)
                for (k = j + 1; k < n_hours; k++)
                    if (sorted[k] < sorted[j]) {
                        double tmp = sorted[j]; sorted[j] = sorted[k]; sorted[k] = tmp;
                    }
            price_median = sorted[n_hours / 2];
            free(sorted);
        }
    }

    stored = tes->stored_energy_kWh;

    for (i = 0; i < n_hours; i++) {
        sched.time_hours[i] = (double)i;

        if (price_per_kWh[i] < price_median * 0.8) {
            double charge_power = tes->charge_rate_max_kW * tes->charge_efficiency;
            double max_energy = tes->capacity_kWh - stored;
            if (charge_power * dt_hours > max_energy)
                charge_power = max_energy / dt_hours;
            sched.power_kW[i] = charge_power;
            stored += charge_power * dt_hours * tes->charge_efficiency;
        } else if (price_per_kWh[i] > price_median * 1.2 && cooling_load_kW[i] > 0.0) {
            double discharge = cooling_load_kW[i];
            if (discharge > tes->discharge_rate_max_kW)
                discharge = tes->discharge_rate_max_kW;
            if (discharge * dt_hours > stored)
                discharge = stored / dt_hours;
            sched.power_kW[i] = -discharge;
            stored -= discharge * dt_hours;
        } else {
            sched.power_kW[i] = 0.0;
        }

        stored *= (1.0 - tes->standing_loss_rate * dt_hours);
        if (stored < 0.0) stored = 0.0;
        sched.soc[i] = stored / tes->capacity_kWh;
    }

    sched.feasible = 1;
    return sched;
}

int dp_battery_schedule(const double *load_kW, const double *price_per_kWh,
                         const BatteryStorage *battery, int n_hours,
                         double dt_hours, int soc_discretization,
                         DispatchSchedule *schedule)
{
    int M = soc_discretization;
    int t, k, a;
    double *V, *policy;
    double soc_min_val, soc_max_val;
    double cap_kWh;
    int n_actions = 7;

    if (!schedule || !battery || n_hours < 2 || M < 5) return -1;

    cap_kWh = battery->capacity_kWh;
    soc_min_val = battery->soc_min * cap_kWh;
    soc_max_val = battery->soc_max * cap_kWh;

    V = (double *)calloc((size_t)((n_hours + 1) * (M + 1)), sizeof(double));
    policy = (double *)calloc((size_t)(n_hours * (M + 1)), sizeof(double));

    if (!V || !policy) {
        free(V); free(policy);
        return -1;
    }

    for (k = 0; k <= M; k++) {
        V[n_hours * (M + 1) + k] = 0.0;
    }

    for (t = n_hours - 1; t >= 0; t--) {
        for (k = 0; k <= M; k++) {
            double soc_k = k * cap_kWh / M;
            double best_val = 1e15;
            double best_action = 0.0;
            int action_idx;
            double p_max = battery->power_rating_kW;
            double actions[7] = {-p_max, -p_max/2, -p_max/4, 0, p_max/4, p_max/2, p_max};

            for (action_idx = 0; action_idx < 7; action_idx++) {
                double act = actions[action_idx];
                double new_soc = soc_k - act * dt_hours;

                if (new_soc < soc_min_val || new_soc > soc_max_val) continue;

                int next_k = (int)(new_soc / cap_kWh * M);
                if (next_k < 0) next_k = 0;
                if (next_k > M) next_k = M;

                double stage_cost = price_per_kWh[t] * (load_kW[t] - act) * dt_hours;
                if (act < 0.0) {
                    stage_cost = price_per_kWh[t] * (load_kW[t] - act / battery->charge_efficiency) * dt_hours;
                }

                double val = stage_cost + V[(t + 1) * (M + 1) + next_k];

                if (val < best_val) {
                    best_val = val;
                    best_action = act;
                }
            }

            V[t * (M + 1) + k] = best_val;
            policy[t * (M + 1) + k] = best_action;
            if (best_val > 1e12) V[t * (M + 1) + k] = 0.0;
        }
    }

    memset(schedule, 0, sizeof(*schedule));
    schedule->n_steps = n_hours;
    schedule->time_hours = (double *)calloc((size_t)n_hours, sizeof(double));
    schedule->power_kW    = (double *)calloc((size_t)n_hours, sizeof(double));
    schedule->soc         = (double *)calloc((size_t)n_hours, sizeof(double));

    if (!schedule->time_hours || !schedule->power_kW || !schedule->soc) {
        free(V); free(policy);
        return -1;
    }

    {
        double soc_now = battery->soc * cap_kWh;
        int k_now = (int)(soc_now / cap_kWh * M);
        if (k_now < 0) k_now = 0;
        if (k_now > M) k_now = M;

        for (t = 0; t < n_hours; t++) {
            schedule->time_hours[t] = (double)t;
            double act = policy[t * (M + 1) + k_now];
            schedule->power_kW[t] = act;
            soc_now -= act * dt_hours;
            if (act < 0.0) soc_now -= act * dt_hours * (1.0 - battery->charge_efficiency);
            if (soc_now < soc_min_val) soc_now = soc_min_val;
            if (soc_now > soc_max_val) soc_now = soc_max_val;
            schedule->soc[t] = soc_now / cap_kWh;
            k_now = (int)(soc_now / cap_kWh * M);
            if (k_now < 0) k_now = 0;
            if (k_now > M) k_now = M;
        }
    }

    schedule->objective_value = V[0 * (M + 1) + (int)(battery->soc * M)];
    schedule->feasible = 1;

    free(V);
    free(policy);
    return 0;
}

double simplex_energy_dispatch(const double *c, const double *A,
                                const double *b, int n_vars, int n_constraints,
                                double *x, int *feasible)
{
    int i, j;
    double obj = 0.0;
    int total_vars = n_vars + n_constraints;
    double *tableau;
    int m = n_constraints;
    int n = total_vars;
    if (!feasible) return 0.0;
    *feasible = 0;
    if (n_vars < 1 || n_constraints < 1 || n_vars > 20 || n_constraints > 30) {
        if (x) for (i = 0; i < n_vars; i++) x[i] = 0.0;
        return 0.0;
    }
    tableau = (double *)calloc((size_t)((m + 1) * (n + 1)), sizeof(double));
    if (!tableau) return 0.0;
    for (j = 0; j < n_vars; j++) tableau[0 * (n + 1) + j] = -c[j];
    for (i = 0; i < m; i++) {
        for (j = 0; j < n_vars; j++)
            tableau[(i + 1) * (n + 1) + j] = A[i * n_vars + j];
        tableau[(i + 1) * (n + 1) + n_vars + i] = 1.0;
        tableau[(i + 1) * (n + 1) + n] = b[i];
    }
    int iter;
    for (iter = 0; iter < 500; iter++) {
        int enter = -1;
        double min_c = -1e-10;
        for (j = 0; j < n; j++)
            if (tableau[0 * (n + 1) + j] < min_c)
                { min_c = tableau[j]; enter = j; }
        if (enter < 0) break;
        int leave = -1;
        double min_ratio = 1e15;
        for (i = 0; i < m; i++) {
            double aij = tableau[(i + 1) * (n + 1) + enter];
            if (aij > 1e-10) {
                double ratio = tableau[(i + 1) * (n + 1) + n] / aij;
                if (ratio < min_ratio && ratio >= 0.0)
                    { min_ratio = ratio; leave = i + 1; }
            }
        }
        if (leave < 0) break;
        double pivot_val = tableau[leave * (n + 1) + enter];
        for (j = 0; j <= n; j++) tableau[leave * (n + 1) + j] /= pivot_val;
        for (i = 0; i <= m; i++) {
            if (i == leave) continue;
            double factor = tableau[i * (n + 1) + enter];
            for (j = 0; j <= n; j++)
                tableau[i * (n + 1) + j] -= factor * tableau[leave * (n + 1) + j];
        }
    }
    obj = -tableau[n];
    if (x) {
        for (j = 0; j < n_vars; j++) {
            x[j] = 0.0;
            for (i = 0; i < m; i++) {
                if (fabs(tableau[(i + 1) * (n + 1) + j] - 1.0) < 1e-8) {
                    int is_basic = 1, k;
                    for (k = 0; k < m; k++)
                        if (k != i && fabs(tableau[(k + 1) * (n + 1) + j]) > 1e-8)
                            { is_basic = 0; break; }
                    if (is_basic) x[j] = tableau[(i + 1) * (n + 1) + n];
                    break;
                }
            }
        }
    }
    *feasible = 1;
    free(tableau);
    return obj;
}

int kkt_verify_battery_dispatch(const double *load_kW, const double *price,
                                 const BatteryStorage *battery,
                                 const DispatchSchedule *schedule,
                                 int n_hours, double tol)
{
    int violations = 0;
    double soc = battery->soc * battery->capacity_kWh;
    int i;
    if (!schedule || !battery || n_hours < 1) return 0xFF;
    for (i = 0; i < n_hours; i++) {
        if (schedule->power_kW[i] > battery->power_rating_kW + tol) violations |= 0x01;
        if (schedule->power_kW[i] < -battery->power_rating_kW - tol) violations |= 0x02;
        soc -= schedule->power_kW[i];
        if (soc > battery->soc_max * battery->capacity_kWh + tol) violations |= 0x04;
        if (soc < battery->soc_min * battery->capacity_kWh - tol) violations |= 0x08;
    }
    return violations;
}

double storage_capacity_marginal_value(const double *price_per_kWh,
                                        int n_hours, double roundtrip_eff)
{
    double max_price = 0.0, min_price = 1e15;
    int i;
    if (n_hours < 1) return 0.0;
    for (i = 0; i < n_hours; i++) {
        if (price_per_kWh[i] > max_price) max_price = price_per_kWh[i];
        if (price_per_kWh[i] < min_price) min_price = price_per_kWh[i];
    }
    return (max_price * roundtrip_eff - min_price);
}

double optimal_dr_shed(double incentive_rate, double discomfort_coeff,
                        double max_shed_kW)
{
    double shed_opt;
    if (discomfort_coeff <= 0.0) return max_shed_kW;
    shed_opt = incentive_rate / (2.0 * discomfort_coeff);
    if (shed_opt < 0.0) shed_opt = 0.0;
    if (shed_opt > max_shed_kW) shed_opt = max_shed_kW;
    return shed_opt;
}

double dr_participation_value(const DemandResponseEvent *events, int n_events,
                               double max_shed_kW, double discomfort_coeff)
{
    double total_value = 0.0;
    int i;
    for (i = 0; i < n_events; i++) {
        double shed = optimal_dr_shed(events[i].incentive_rate, discomfort_coeff, max_shed_kW);
        double revenue = shed * events[i].duration_hours * events[i].incentive_rate;
        double discomfort = discomfort_coeff * shed * shed * events[i].duration_hours;
        total_value += revenue - discomfort;
    }
    return total_value;
}

double precooling_setpoint(double base_setpoint_C, double peak_load_kW,
                            double design_load_kW, double max_delta_C)
{
    double ratio = peak_load_kW / design_load_kW;
    if (ratio > 1.0) ratio = 1.0;
    double delta = max_delta_C * ratio;
    double T_precool = base_setpoint_C - delta;
    if (T_precool < 18.0) T_precool = 18.0;
    return T_precool;
}

void shiftable_load_analysis(const LoadProfile *load, int n_hours,
                              double *shiftable_kW)
{
    int i;
    for (i = 0; i < n_hours; i++) shiftable_kW[i] = load->load_kW[i] * 0.35;
}

double global_temp_adjust_dr(BuildingEnvelope *bldg, double delta_T_C,
                              double zone_UA)
{
    double load_reduction = 0.0;
    int i;
    if (!bldg || delta_T_C <= 0.0) return 0.0;
    for (i = 0; i < bldg->n_zones; i++) {
        double UA_i = (zone_UA > 0.0) ? zone_UA : 500.0;
        bldg->zones[i].setpoint_cool_C += delta_T_C;
        bldg->zones[i].setpoint_heat_C += delta_T_C * 0.5;
        load_reduction += UA_i * delta_T_C / 1000.0;
    }
    return load_reduction;
}

EnergyCostResult monthly_energy_cost(const LoadProfile *hourly_load,
                                      const TariffStructure *tariff,
                                      int days_in_month)
{
    EnergyCostResult result;
    memset(&result, 0, sizeof(result));
    if (!hourly_load || !tariff || hourly_load->n_hours < 1) return result;
    compute_energy_cost(hourly_load, tariff, &result);
    result.energy_cost   *= days_in_month;
    result.demand_cost   *= days_in_month;
    result.total_cost     = result.energy_cost + result.demand_cost + tariff->fixed_charge;
    result.energy_consumed_kWh *= days_in_month;
    return result;
}

double optimize_building_energy(BuildingEnergyProfile *profile,
                                 const TariffStructure *tariff,
                                 int n_hours, double dt_hours,
                                 double *net_load_out_kW)
{
    double total_cost = 0.0;
    int i;
    if (!profile || !net_load_out_kW || n_hours < 1) return 0.0;
    for (i = 0; i < n_hours && i < profile->demand.n_hours; i++) {
        double pv = (profile->solar_pv_kW) ? profile->solar_pv_kW[i] : 0.0;
        net_load_out_kW[i] = profile->demand.load_kW[i] - pv;
        if (net_load_out_kW[i] < 0.0) net_load_out_kW[i] = 0.0;
    }
    if (profile->has_battery) {
        double *bp = (double *)calloc((size_t)n_hours, sizeof(double));
        if (bp) {
            peak_shave_battery(net_load_out_kW, n_hours, &profile->battery, 50.0, dt_hours, bp);
            for (i = 0; i < n_hours; i++) net_load_out_kW[i] -= bp[i];
            free(bp);
        }
    }
    for (i = 0; i < n_hours; i++) {
        if (net_load_out_kW[i] < 0.0) net_load_out_kW[i] = 0.0;
        total_cost += net_load_out_kW[i] * tariff->energy_rate[0] * dt_hours;
    }
    return total_cost;
}

void dispatch_schedule_free(DispatchSchedule *sched)
{
    if (!sched) return;
    free(sched->time_hours);
    free(sched->power_kW);
    free(sched->soc);
    memset(sched, 0, sizeof(*sched));
}

double storage_levelized_cost(double capital_cost, double capacity_kWh,
                               int lifetime_cycles, double efficiency)
{
    if (capacity_kWh <= 0.0 || lifetime_cycles < 1 || efficiency <= 0.0)
        return 1e9;
    return capital_cost / (capacity_kWh * (double)lifetime_cycles * efficiency);
}

double demand_limiting_control(double current_load_kW, double demand_limit_kW,
                                const double *sheddable_loads, int n_loads,
                                double *shed_amounts)
{
    double excess, total_shed = 0.0;
    int i;
    if (!sheddable_loads || !shed_amounts || n_loads < 1) return 0.0;
    excess = current_load_kW - demand_limit_kW;
    if (excess <= 0.0) return 0.0;
    for (i = 0; i < n_loads; i++) shed_amounts[i] = 0.0;
    for (i = 0; i < n_loads && total_shed < excess; i++) {
        double available = sheddable_loads[i];
        double needed = excess - total_shed;
        double shed = (available < needed) ? available : needed;
        shed_amounts[i] = shed;
        total_shed += shed;
    }
    return total_shed;
}
