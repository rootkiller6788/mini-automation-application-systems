/**
 * power_system_model.h
 *
 * Core power system data structures and functions for modeling
 * electrical grids. Defines buses, branches, generators, and the
 * bus admittance matrix (Ybus) -- the fundamental mathematical
 * object for power flow analysis.
 *
 * Knowledge coverage:
 *   L1: BusType, Bus, Branch, Generator, PowerSystem structs
 *   L2: Power balance concept, Ybus as network representation
 *   L3: Complex power (P+jQ), admittance matrix (linear algebra)
 *   L4: Kirchhoff Current Law encoded in Ybus I = Y*V
 *   L5: Ybus construction algorithm from branch data
 *
 * Reference: Wood & Wollenberg, "Power Generation, Operation,
 *   and Control" (3rd ed, 2014); Kundur, "Power System Stability
 *   and Control" (1994); Grainger & Stevenson, "Power System
 *   Analysis" (1994).
 */

#ifndef POWER_SYSTEM_MODEL_H
#define POWER_SYSTEM_MODEL_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/** Complex power: S = P (active, MW) + j Q (reactive, MVAr) */
typedef struct {
    double P;
    double Q;
} ComplexPower;

/** Bus classification for power flow analysis */
typedef enum {
    BUS_PQ     = 0,
    BUS_PV     = 1,
    BUS_SLACK  = 2
} BusType;

/** Single bus in a power system network */
typedef struct {
    int      id;
    BusType  type;
    double   voltage_mag;
    double   voltage_ang;
    double   P_gen;
    double   Q_gen;
    double   P_load;
    double   Q_load;
    double   G_shunt;
    double   B_shunt;
    double   V_setpoint;
} Bus;

/** Transmission line or transformer branch */
typedef struct {
    int     id;
    int     from;
    int     to;
    double  R;
    double  X;
    double  B_charging;
    double  tap_ratio;
    double  phase_shift;
    int     status;
} Branch;

/** Generator unit with economic characteristics and physical limits */
typedef struct {
    int     id;
    int     bus_id;
    double  P_min;
    double  P_max;
    double  Q_min;
    double  Q_max;
    double  cost_a;
    double  cost_b;
    double  cost_c;
    double  ramp_up;
    double  ramp_down;
    double  P_current;
} Generator;

#define MAX_BUSES     300
#define MAX_BRANCHES  500
#define MAX_GENERATORS 100

/** Complete power system model */
typedef struct {
    int       nb;
    int       nbr;
    int       ng;
    double    base_mva;
    Bus       buses[MAX_BUSES];
    Branch    branches[MAX_BRANCHES];
    Generator generators[MAX_GENERATORS];
} PowerSystem;

/** Complex bus admittance matrix Ybus = G + j*B */
typedef struct {
    int     n;
    double *G;
    double *B;
} YbusMatrix;

/** Sparse triplet for incremental Ybus construction */
typedef struct {
    int     i;
    int     j;
    double  G_val;
    double  B_val;
} YbusEntry;

/** Power flow solution results */
typedef struct {
    int     n_buses;
    double *voltage_mag;
    double *voltage_ang;
    double *P_inj;
    double *Q_inj;
    int     iterations;
    double  mismatch_max;
    int     converged;
} PowerFlowResult;

/* ---- API: System construction ---- */
PowerSystem* power_system_create(double base_mva);
void power_system_free(PowerSystem *ps);
int ps_add_bus(PowerSystem *ps, BusType type, double V_mag, double V_ang,
               double P_load, double Q_load, double G_sh, double B_sh);
int ps_add_branch(PowerSystem *ps, int from, int to,
                  double R, double X, double B_ch,
                  double tap, double phase_shift);
int ps_add_generator(PowerSystem *ps, int bus_id,
                     double P_min, double P_max, double Q_min, double Q_max,
                     double cost_a, double cost_b, double cost_c,
                     double ramp_up, double ramp_down);
int ps_set_bus_voltage(PowerSystem *ps, int bus_i, double V_mag);
int ps_set_gen_output(PowerSystem *ps, int gen_i, double P_mw);
int ps_find_bus(const PowerSystem *ps, int bus_id);
int ps_find_generator(const PowerSystem *ps, int bus_id);
ComplexPower ps_bus_net_injection(const PowerSystem *ps, int bus_i);
ComplexPower ps_total_load(const PowerSystem *ps);
double ps_total_gen_capacity(const PowerSystem *ps);

/* ---- API: Ybus ---- */
YbusMatrix* ybus_allocate(int n);
void ybus_free(YbusMatrix *ym);
void ybus_zero(YbusMatrix *ym);
void ybus_add_element(YbusMatrix *ym, int i, int j, double G, double B);
int ybus_build(const PowerSystem *ps, YbusMatrix *ym);
void ybus_print(const YbusMatrix *ym);

/* ---- API: Power mismatch ---- */
double ps_mismatch_P(const YbusMatrix *ym, const double *V,
                     const double *theta, int i, double P_sched);
double ps_mismatch_Q(const YbusMatrix *ym, const double *V,
                     const double *theta, int i, double Q_sched);
int ps_validate(const PowerSystem *ps);
void ps_count_bus_types(const PowerSystem *ps,
                        int *pq_count, int *pv_count, int *slack_count);
void ps_extract_angles(const PowerSystem *ps, double *theta);
void ps_extract_voltages(const PowerSystem *ps, double *V);
void ps_build_P_scheduled(const PowerSystem *ps, double *P_sched);
void ps_build_Q_scheduled(const PowerSystem *ps, double *Q_sched);

#ifdef __cplusplus
}
#endif

#endif /* POWER_SYSTEM_MODEL_H */
