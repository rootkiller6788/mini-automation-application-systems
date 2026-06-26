/**
 * @example ex_energy_optimization.c
 * @brief Building energy cost optimization with battery and PV
 *
 * Demonstrates: TOU tariff optimization, battery dispatch, solar self-consumption,
 * demand charge reduction, peak shaving.
 */
#include "energy_optimization.h"
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    printf("=== Building Energy Cost Optimization ===\n\n");

    /* Create 24-hour load profile */
    double load_arr[24], hour_arr[24];
    int i;
    for (i = 0; i < 24; i++) {
        hour_arr[i] = (double)i;
        /* Commercial building: low at night, peak afternoon */
        if (i < 6 || i > 20)      load_arr[i] = 20.0;
        else if (i < 10)          load_arr[i] = 40.0 + (i - 6) * 5.0;
        else if (i < 14)          load_arr[i] = 60.0;
        else if (i < 17)          load_arr[i] = 70.0;
        else if (i < 19)          load_arr[i] = 50.0;
        else                      load_arr[i] = 30.0;
    }

    LoadProfile load;
    load.n_hours = 24;
    load.hour = hour_arr;
    load.load_kW = load_arr;
    load.cooling_load_kW = load_arr;
    load.heating_load_kW = NULL;
    load.peak_kW = 70.0;
    load.total_kWh = 0.0;
    for (i = 0; i < 24; i++) load.total_kWh += load_arr[i];

    /* TOU tariff: peak 12-18, off-peak rest */
    double rates[2] = {0.08, 0.25};
    double starts[2] = {0.0, 12.0};
    double ends[2] = {12.0, 18.0};
    double demand_r[1] = {12.0};

    TariffStructure tariff;
    tariff.n_periods = 2;
    tariff.hour_start = starts;
    tariff.hour_end = ends;
    tariff.energy_rate = rates;
    tariff.demand_rate = demand_r;
    tariff.fixed_charge = 50.0;

    /* Baseline cost */
    EnergyCostResult result;
    compute_energy_cost(&load, &tariff, &result);
    printf("Baseline: energy=$%.2f  demand=$%.2f  total=$%.2f\n",
           result.energy_cost, result.demand_cost, result.total_cost);
    printf("Peak load: %.1f kW, Load factor: %.2f\n\n",
           result.peak_load_kW, result.load_factor);

    /* Add battery storage */
    BatteryStorage batt;
    memset(&batt, 0, sizeof(batt));
    batt.capacity_kWh = 50.0;
    batt.power_rating_kW = 15.0;
    batt.soc = 0.5;
    batt.soc_min = 0.1;
    batt.soc_max = 0.9;
    batt.charge_efficiency = 0.95;
    batt.discharge_efficiency = 0.95;

    double prices[24];
    for (i = 0; i < 24; i++) {
        prices[i] = (i >= 12 && i < 18) ? 0.25 : 0.08;
    }

    DispatchSchedule sched = greedy_battery_schedule(load_arr, prices, &batt, 24, 1.0);
    printf("Battery dispatch:\n");
    printf("Hour  Load(kW)  Batt(kW)  SOC\n");
    for (i = 0; i < 24; i++) {
        printf(" %2d    %6.1f    %6.1f    %.2f\n",
               i, load_arr[i], sched.power_kW[i], sched.soc[i]);
    }

    printf("\nDemand response analysis:\n");
    double shiftable = tou_shift_potential(&load, &tariff);
    printf("Shiftable load: %.1f kWh/day\n", shiftable);

    double savings = peak_shaving_savings(70.0, 55.0, 12.0);
    printf("Peak shaving savings (70->55 kW): $%.2f/month\n", savings);

    dispatch_schedule_free(&sched);
    printf("\nOptimization complete.\n");
    return 0;
}
