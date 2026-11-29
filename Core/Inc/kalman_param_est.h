/**
 * @file    kalman_param_est.h
 * @brief   Online Simultaneous Lk & Rs Parameter Estimator for DAB Converter
 *          supporting:
 *            - KF_MODE_FHA_NOCOMP    : Stage 1A — FHA 2x2 Linear Admittance KF (No DT Comp)
 *            - KF_MODE_FHA_DTCOMP    : Stage 1B — FHA 2x2 Linear Admittance KF (With DT Comp)
 *            - KF_MODE_EKF_MH_NOCOMP : Stage 2A — Multi-Harmonic EKF (No DT Comp)
 *            - KF_MODE_EKF_MH_DTCOMP : Stage 2B — Multi-Harmonic EKF (With DT Comp, Default)
 *
 * Includes:
 *   - Joseph Form 2x2 covariance update (numerical PSD stability on float32 FPU)
 *   - Trust-region step clamping & physical bounds (Lk in [1, 20] uH, Rs in [0.01, 5.0] Ohm)
 *   - Adaptive measurement variance inflation in dead-time transition zones
 *   - Quasi-steady-state Settling Gate (|Delta V2| <= 50 mV) + minimum load guard
 *   - Self-Calibration V_ref auto-sweep state machine (20V -> 24V -> 28V)
 */

#ifndef KALMAN_PARAM_EST_H
#define KALMAN_PARAM_EST_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stdint.h>
#include "deadtime_comp.h"

/** @brief Estimator architecture mode (Live-Expression selectable) */
typedef enum {
    KF_MODE_FHA_NOCOMP    = 0U, /**< Stage 1A: FHA Linear Admittance KF without DT comp */
    KF_MODE_FHA_DTCOMP    = 1U, /**< Stage 1B: FHA Linear Admittance KF with DT comp */
    KF_MODE_EKF_MH_NOCOMP = 2U, /**< Stage 2A: Multi-Harmonic EKF without DT comp */
    KF_MODE_EKF_MH_DTCOMP = 3U  /**< Stage 2B: Multi-Harmonic EKF with DT comp (Recommended) */
} DAB_EstimatorMode_t;

/** @brief Self-Calibration V_ref auto-sweep FSM states */
typedef enum {
    CAL_STATE_IDLE     = 0U,
    CAL_STATE_STEP_20V = 1U,
    CAL_STATE_STEP_24V = 2U,
    CAL_STATE_STEP_28V = 3U,
    CAL_STATE_DONE     = 4U
} DAB_SelfCalState_t;

/** @brief Quasi-steady-state Settling Gate state */
typedef struct {
    float    v_thresh_v;       /**< Max |V2 - V2_slow| allowed [V] (default 0.05f) */
    float    i2_min_a;         /**< Minimum load current guard [A] (default 1.0f) */
    float    d0_min_half;      /**< Minimum half-period phase shift guard (default 0.03f) */
    float    alpha_slow;       /**< Slow EMA coefficient for |Delta V2| check (default 0.25f) */
    uint16_t req_ticks;        /**< Consecutive settled ticks required (default 5U) */

    float    v2_slow;          /**< Internal slow EMA of V2 */
    uint16_t settled_cnt;      /**< Consecutive settled ticks counter */
    uint8_t  initialized;      /**< Initialization flag */
    uint8_t  is_settled;       /**< Latest gate output (1U = update enabled) */
} DAB_SettlingGate_t;

/** @brief Unified DAB Online Parameter Estimator Context (zero dynamic allocation) */
typedef struct {
    /* Configuration */
    DAB_EstimatorMode_t  mode;
    DAB_DeadTimeConfig_t dt_cfg;
    uint8_t              n_harmonics;  /**< Number of odd harmonics: 3 -> {1,3,5}, 5 -> {1,3,5,7,9} */

    /* Physical clamping bounds */
    float lk_min_uH;
    float lk_max_uH;
    float rs_min_ohm;
    float rs_max_ohm;

    /* Noise covariances */
    float q_ekf_lk;     /**< EKF process noise variance for Lk [uH^2] */
    float q_ekf_rs;     /**< EKF process noise variance for Rs [Ohm^2] */
    float q_kf_b;       /**< Admittance KF process noise variance for B [S^2] */
    float q_kf_g;       /**< Admittance KF process noise variance for G [S^2] */
    float r_meas;       /**< Output current measurement noise variance [A^2] */

    /* Internal 2-state vectors and symmetric 2x2 covariances */
    float x_ekf[2];     /**< [Lk_uH, Rs_ohm] */
    float P_ekf[2][2];  /**< 2x2 EKF error covariance */
    float x_kf[2];      /**< [B_siemens, G_siemens] */
    float P_kf[2][2];   /**< 2x2 Admittance KF error covariance */

    /* Settling gate */
    DAB_SettlingGate_t gate;

    /* Latest diagnostic outputs (for Live Expressions & UART telemetry) */
    float                lk_est_uH;    /**< Current inductance estimate [uH] */
    float                rs_est_ohm;   /**< Current equivalent series resistance estimate [Ohm] */
    float                b_est_s;      /**< Current susceptance estimate B [S] */
    float                g_est_s;      /**< Current conductance estimate G [S] */
    float                d_eff_last;   /**< Last dead-time-compensated effective phase ratio */
    float                y_pred_a;     /**< Last predicted output current h(x) [A] */
    float                innov_a;      /**< Last innovation (I2_meas - y_pred) [A] */
    DAB_DeadTimeMode_t   dt_mode_last; /**< Last classified dead-time mode */
    uint8_t              updated_last; /**< 1U if KF/EKF updated on last step */
    uint32_t             update_count; /**< Cumulative number of gated updates performed */
} DAB_ParamEst_t;

/** @brief Self-Calibration Auto-Sweep Controller (20V -> 24V -> 28V, repeated) */
typedef struct {
    DAB_SelfCalState_t state;
    uint8_t            repeat_idx;
    uint8_t            max_repeats;       /**< Default 2 full 20->24->28V cycles */
    uint32_t           ticks_in_state;    /**< Counter in slow task ticks (10 ms/tick) */
    uint32_t           dwell_ticks;       /**< Ticks per voltage step (e.g. 150 = 1.5 s) */
    float              v_step_buck;       /**< Default 20.0f V */
    float              v_step_nom;        /**< Default 24.0f V */
    float              v_step_boost;      /**< Default 28.0f V */
    float              v_final_return;    /**< Voltage returned to after DONE (24.0f V) */
} DAB_SelfCalFSM_t;

/**
 * @brief Initialize parameter estimator with SPEC.md tuned defaults.
 */
void DAB_ParamEst_Init(
    DAB_ParamEst_t *est,
    DAB_EstimatorMode_t mode,
    float lk0_uH,
    float rs0_ohm,
    float t_dead_s);

/**
 * @brief Reset state estimates and error covariances (useful for Phase 4 initial-guess demos).
 */
void DAB_ParamEst_Reset(
    DAB_ParamEst_t *est,
    float lk0_uH,
    float rs0_ohm);

/**
 * @brief Evaluate multi-harmonic current model h(Lk_uH, Rs) and analytical Jacobian.
 */
void DAB_MultiHarmonic_Eval(
    float v1, float v2, float phi_eff,
    float lk_uH, float rs_ohm,
    float f_sw_hz, float n, uint8_t n_harmonics,
    float delta1, float delta2,
    float *h_out, float *dh_dLk_uH_out, float *dh_dRs_out);

/**
 * @brief Execute one slow-rate (100 Hz ~ 1 kHz) estimation tick.
 *
 * Performs Settling Gate check, dead-time effective phase computation,
 * and Joseph-form KF or Multi-Harmonic EKF state/covariance update.
 */
void DAB_ParamEst_Step(
    DAB_ParamEst_t *est,
    float v1_meas,
    float v2_meas,
    float i2_meas,
    float d0_half);

/**
 * @brief Initialize Self-Calibration auto-sweep state machine.
 */
void DAB_SelfCal_Init(DAB_SelfCalFSM_t *fsm, uint32_t dwell_ticks, uint8_t max_repeats);

/**
 * @brief Start/restart Self-Calibration sweep (20V -> 24V -> 28V).
 */
void DAB_SelfCal_Start(DAB_SelfCalFSM_t *fsm);

/**
 * @brief Abort Self-Calibration and return to IDLE.
 */
void DAB_SelfCal_Stop(DAB_SelfCalFSM_t *fsm);

/**
 * @brief Advance Self-Calibration FSM by one slow tick and output target V2_ref.
 * @return 1U if FSM is actively overriding V2_ref, 0U if IDLE/DONE.
 */
uint8_t DAB_SelfCal_Step(DAB_SelfCalFSM_t *fsm, float *v2_ref_out);

#ifdef __cplusplus
}
#endif

#endif /* KALMAN_PARAM_EST_H */
