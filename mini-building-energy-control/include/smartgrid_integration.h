/**
 * @file smartgrid_integration.h
 * @brief Smart grid / demand response interface for building energy control
 *
 * L1 --- Definitions: GridSignal, DemandResponseProgram, TransactiveEnergy,
 *       Aggregator, VirtualPowerPlant, PriceSignal
 * L2 --- Core Concepts: grid-interactive efficient buildings (GEB),
 *       demand-side management, frequency regulation, load flexibility
 * L3 --- Math Structures: price-response curves, flexibility envelopes,
 *       ancillary service capacity quantification
 * L7 --- Applications: ISO market participation (CAISO, ERCOT, PJM, ISO-NE),
 *       California Rule 24, FERC Order 2222 DER aggregation
 * L8 --- Advanced Topics: transactive energy, multi-agent coordination,
 *       distributed ledger for energy transactions
 * L9 --- Research Frontiers: GEB (DOE/BTO), autonomous grid operation,
 *       building-to-grid integration (NREL, LBNL)
 *
 * Course alignment:
 *   MIT 15.031 Energy Markets and Policy / 6.974 Smart Grids
 *   Stanford CEE 272R Modern Power Systems Engineering
 *   Berkeley CE 295 Smart Grid and Demand Response
 *   ETH 227-0528 Power System Dynamics and Control
 *   Tsinghua Smart Grid and Building Energy Integration
 *
 * Textbook: Momoh, "Smart Grid: Fundamentals of Design and Analysis" (2012)
 *           Sioshansi, "Smart Grid: Integrating Renewable, Distributed &
 *           Efficient Energy" (2011)
 *           DOE/BTO "Grid-interactive Efficient Buildings Technical Report" (2019)
 */

#ifndef SMARTGRID_INTEGRATION_H
#define SMARTGRID_INTEGRATION_H

#include "building_model.h"
#include "energy_optimization.h"

/* -----------------------------------------------------------------------------
 * L1: Smart grid type definitions
 * ----------------------------------------------------------------------------- */

/** Grid price signal (real-time or day-ahead LMP) */
typedef struct {
    int     n_hours;            /**< hours in price forecast */
    double *hour_start;         /**< hour index */
    double *lmp_per_kWh;        /**< locational marginal price [$/kWh] */
    double *congestion_component;/**< congestion cost component */
    double *loss_component;     /**< marginal loss component */
    char    node_id[32];        /**< pricing node identifier */
    int     market;             /**< 0=day-ahead, 1=real-time, 2=hour-ahead */
} PriceSignal;

/** Demand response program definition */
typedef struct {
    char    program_name[64];   /**< program name (e.g., "CAISO DRAM") */
    int     program_type;       /**< 0=capacity, 1=energy, 2=regulation, 3=reserves */
    double  capacity_commitment_kW; /**< committed capacity [kW] */
    double  incentive_per_kWh;  /**< performance payment [$/kWh] */
    double  penalty_per_kWh;    /**< underperformance penalty [$/kWh] */
    int     max_events_per_year;/**< maximum DR events per year */
    int     max_hours_per_event;/**< maximum hours per event */
    int     notification_minutes;/**< advance notice [minutes] */
    double  min_shed_kW;        /**< minimum load shed [kW] */
    double  response_time_seconds;/**< required response time [s] */
} DemandResponseProgram;

/** Transactive energy node (building as market participant) */
typedef struct {
    double desired_power_kW;    /**< desired net power (+import/-export) */
    double min_power_kW;        /**< minimum feasible power */
    double max_power_kW;        /**< maximum feasible power */
    double bid_price;           /**< willingness to pay [$/kWh] */
    double flexibility_kW;      /**< available flexibility [kW] */
    double ramp_rate_kW_per_s;  /**< power ramp rate [kW/s] */
} TransactiveNode;

/** Virtual power plant (VPP) aggregating multiple buildings */
typedef struct {
    int     n_buildings;        /**< number of aggregated buildings */
    double *building_capacity;  /**< flexible capacity per building [kW] */
    double *building_baseline;  /**< baseline load per building [kW] */
    double  total_capacity_kW;  /**< total VPP capacity [kW] */
    double  aggregated_flexibility_kW; /**< total flexibility [kW] */
    double  diversity_factor;   /**< peak diversity factor (<1) */
} VirtualPowerPlant;

/** Frequency regulation signal (PJM RegA/RegD, CAISO regulation) */
typedef struct {
    int     n_samples;          /**< number of regulation samples */
    double *time_seconds;       /**< time [s] */
    double *reg_signal;         /**< regulation signal [-1, +1] */
    double  mean_signal;        /**< mean (should be ~0 for regulation) */
    double  mileage;            /**< regulation mileage (sum |Delta|) */
} RegulationSignal;

/** Building flexibility characterization */
typedef struct {
    double upward_flex_kW;      /**< load increase capability [kW] */
    double downward_flex_kW;    /**< load decrease capability [kW] */
    double flex_duration_hours; /**< maximum duration [hours] */
    double rebound_kW;          /**< payback/rebound after flex event [kW] */
    double rebound_duration_h;  /**< rebound duration [hours] */
    double response_delay_s;    /**< response delay [s] */
    int    flex_type;           /**< 0=curtailment, 1=shift, 2=generation, 3=storage */
} BuildingFlexibility;

/** Grid service transaction record */
typedef struct {
    int     transaction_id;
    double  start_hour;
    double  end_hour;
    double  committed_kW;       /**< committed power [kW] */
    double  actual_kW;          /**< delivered power [kW] */
    double  baseline_kW;        /**< baseline load [kW] */
    double  revenue;            /**< earned revenue [$] */
    double  penalty;            /**< incurred penalty [$] */
    int     settled;            /**< 1=settlement complete */
} GridTransaction;

/* -----------------------------------------------------------------------------
 * L2: Grid signal processing and building response
 * ----------------------------------------------------------------------------- */

/** Parse day-ahead LMP price signal from ISO data
 *  Returns 0 on success, -1 on error */
int parse_price_signal(const double *lmp_array, const double *hours,
                        int n_hours, PriceSignal *signal);

/** Compute building net load after PV: net = load - pv_generation
 *  Negative net = export to grid */
void compute_net_load(const double *load_kW, const double *pv_kW,
                       int n_hours, double *net_load_kW);

/** Quantify building load flexibility envelope
 *  Based on HVAC cooling capacity available for curtailment,
 *  thermal mass storage, and battery capacity */
BuildingFlexibility quantify_flexibility(const BuildingEnvelope *bldg,
                                          const BatteryStorage *battery,
                                          const ThermalStorage *tes,
                                          double current_load_kW,
                                          double ambient_temp_C);

/** Compute regulation capacity available from building [kW]
 *  Based on HVAC variable-speed drive capability, battery response speed,
 *  and thermal mass buffering */
double regulation_capacity(const BuildingEnvelope *bldg,
                            const BatteryStorage *battery,
                            double current_hvac_load_kW);

/** Track frequency regulation signal and modulate building load
 *  Modifies HVAC/battery power to follow regulation signal
 *  Returns actual power deviation delivered [kW] */
double track_regulation_signal(const RegulationSignal *reg, double baseline_kW,
                                BatteryStorage *battery, int sample_idx,
                                double max_deviation_kW);

/** Compute performance score for DR event
 *  Score = actual_shed / committed_shed (capped at 1.0)
 *  Below 0.8 typically triggers penalty */
double dr_performance_score(double actual_shed_kW, double committed_shed_kW);

/* -----------------------------------------------------------------------------
 * L3: Market participation optimization
 * ----------------------------------------------------------------------------- */

/** Optimize DR program selection: which programs to enroll in
 *  maximize expected revenue - penalty risk - comfort cost
 *  Returns selected program index, -1 if none beneficial */
int select_dr_program(const DemandResponseProgram *programs, int n_programs,
                       const BuildingFlexibility *flex,
                       double risk_tolerance, double comfort_cost_per_kWh);

/** Bid optimization for transactive energy market
 *  Determine bid price and quantity to maximize expected surplus
 *  bid_quantity = min(flexibility, (market_price - marginal_cost) * elasticity) */
void transactive_bid(const TransactiveNode *node, double market_price_forecast,
                      double price_uncertainty, double marginal_cost,
                      double *bid_price, double *bid_quantity);

/** Compute VPP aggregated flexibility considering diversity
 *  Total = sum(capacity_i) * diversity_factor
 *  Diversity factor < 1 because not all loads peak simultaneously */
double vpp_aggregate_flexibility(const VirtualPowerPlant *vpp);

/** Optimal VPP dispatch across buildings
 *  Distribute total requested power among buildings minimizing cost
 *  min sum(cost_i(p_i)) s.t. sum(p_i) = P_requested */
void vpp_optimal_dispatch(const VirtualPowerPlant *vpp,
                           double total_requested_kW,
                           double *building_setpoints_kW);

/* -----------------------------------------------------------------------------
 * L7: Real-world grid programs and standards
 * ----------------------------------------------------------------------------- */

/** CAISO Proxy Demand Response (PDR) baseline calculation
 *  10-in-10 baseline: average of 10 highest loads from 10 most recent
 *  non-event weekdays (excluding holidays and event days)
 *  Reference: CAISO Tariff Section 4.1.3 */
double caiso_pdr_baseline(const double *load_10days, int days,
                           int hours_per_day);

/** PJM Economic Demand Response participation model
 *  Compares LMP with strike price to decide curtailment
 *  Curtail if LMP > strike_price
 *  Returns curtailment amount [kW] */
double pjm_edr_curtailment(double lmp, double strike_price,
                            double max_curtailment, double ramping_limit);

/** FERC Order 2222 compliance: DER aggregation in wholesale markets
 *  Check if building portfolio meets minimum capacity threshold
 *  Returns 1 if compliant, 0 otherwise */
int ferc2222_compliance_check(const VirtualPowerPlant *vpp,
                               double market_min_capacity_kW);

/** California Title 24 / Rule 24 DR requirements
 *  Check if building BAS supports OpenADR 2.0b communication
 *  Returns compliance status: 0=non-compliant, 1=partial, 2=full */
int title24_dr_compliance(int bas_openadr_support, int automated_dr_capable,
                           int real_time_metering);

/** Compute greenhouse gas (GHG) emissions reduction from DR [kg CO2]
 *  Emission_reduction = energy_saved * emission_factor
 *  emission_factor = grid marginal emission rate [kg CO2/kWh]
 *  Reference: EPA AVERT / eGRID emission factors */
double dr_emission_reduction(double energy_saved_kWh,
                              double marginal_emission_factor);

/** Compute building grid export revenue under net metering / feed-in tariff
 *  NEM 2.0 (CA): export credited at retail rate up to annual consumption,
 *  excess at wholesale (~$0.03/kWh)
 *  Returns annual export revenue [$] */
double net_metering_revenue(double annual_export_kWh, double annual_consumption_kWh,
                             double retail_rate, double wholesale_rate);

/* -----------------------------------------------------------------------------
 * L8: Advanced grid-building interaction
 * ----------------------------------------------------------------------------- */

/** Distributed optimization for multiple buildings (ADMM-based)
 *  Minimize aggregate cost while respecting individual constraints
 *  Reference: Boyd et al. (2011), Distributed Optimization via ADMM */
void distributed_building_optimization(const BuildingEnergyProfile *profiles,
                                        int n_buildings,
                                        const TariffStructure *tariff,
                                        double *building_power, int max_iter);

/** Transactive energy double auction clearing
 *  Intersection of supply and demand curves from multiple buildings
 *  Returns market-clearing price and quantity */
void transactive_clearing(const TransactiveNode *buyers, int n_buyers,
                           const TransactiveNode *sellers, int n_sellers,
                           double *clearing_price, double *clearing_quantity);

/** Compute building carbon-aware control signal
 *  Modifies temperature setpoint based on grid carbon intensity
 *  Higher carbon intensity -> tighter deadband (conserve energy)
 *  Returns adjusted cooling setpoint [degC] */
double carbon_aware_setpoint(double base_setpoint_C, double carbon_intensity,
                              double avg_carbon_intensity, double sensitivity);

/** Compute grid service stacking value
 *  A building can simultaneously provide multiple grid services if
 *  they do not conflict (e.g., energy arbitrage + frequency regulation)
 *  Returns total potential revenue [$/year] */
double grid_service_stacking(const BuildingFlexibility *flex,
                              const DemandResponseProgram *services,
                              int n_services, double *revenue_per_service);

#endif /* SMARTGRID_INTEGRATION_H */
