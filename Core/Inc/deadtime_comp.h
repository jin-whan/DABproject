/**
 * @file    deadtime_comp.h
 * @brief   Analytical Dead-Time + Coss Resonant Polarity-Reversal Compensation
 *          for Dual Active Bridge (DAB) Converter under SPS Modulation.
 *
 * Pure C99 single-precision (float32) implementation suitable for both
 * STM32G474RE (Cortex-M4F FPU) and Altair PSIM C-Block / DLL simulation.
 *
 * Normalization convention (SPEC.md):
 *   - f_sw    : Switching frequency [Hz] (nominal 100e3f)
 *   - T_hs    : Half switching period = 0.5f / f_sw (nominal 5.0e-6f s)
 *   - D0_half : Commanded external phase shift normalized to T_hs, in [0, 0.5]
 *               (phi = pi * D0_half; note legacy full-period D0_full = 0.5f * D0_half)
 *   - D_dt    : Normalized dead-time = t_dead / T_hs
 */

#ifndef DEADTIME_COMP_H
#define DEADTIME_COMP_H

#ifdef __cplusplus
extern "C" {
#endif

#include <stdint.h>

/** @brief Dead-time operating mode classification */
typedef enum {
    DT_MODE_DUAL_ZVS      = 0U, /**< Both bridges soft-switch (only residual Coss diff) */
    DT_MODE_BUCK_SEC_HARD = 1U, /**< M < 1: secondary hard-switching (+D_dt shift) */
    DT_MODE_BUCK_SEC_ZC   = 2U, /**< M < 1: secondary zero-crossing clamping plateau */
    DT_MODE_BOOST_PRI_HARD = 3U, /**< M > 1: primary hard-switching (-D_dt shift) */
    DT_MODE_PRI_POL_REV   = 4U  /**< Primary voltage polarity reversal inside [0, t_d] */
} DAB_DeadTimeMode_t;

/** @brief Configuration parameters for analytical dead-time compensation */
typedef struct {
    float   f_sw_hz;      /**< Switching frequency [Hz] (e.g., 100000.0f) */
    float   turns_ratio;  /**< Transformer turns ratio n = Np / Ns (1.0f) */
    float   t_dead_s;     /**< Gate dead-time per leg [s] (150e-9f or 300e-9f) */
    float   t_hw_skew_s;  /**< Calibrated net (sec - pri) driver/MOSFET skew [s] */
    float   c_oss_f;      /**< Per-MOSFET output capacitance [F] (IRFB3806: 190e-12f) */
    uint8_t enable_coss;  /**< 1U = include Coss ramp & LC reversal timing, 0U = pure diode */
} DAB_DeadTimeConfig_t;

/** @brief Output structure from analytical dead-time compensation */
typedef struct {
    float              d_eff;      /**< Effective half-period normalized phase shift */
    float              phi_eff;    /**< Effective phase angle [rad] = PI * d_eff */
    float              delta1_rad; /**< Effective primary zero-voltage notch width [rad] */
    float              delta2_rad; /**< Effective secondary zero-voltage notch width [rad] */
    float              d_zvs_pri;  /**< Primary ZVS threshold (half-period norm) */
    float              d_zvs_sec;  /**< Secondary ZVS threshold (half-period norm) */
    float              iL_edge0_a; /**< Estimated inductor current at t = 0 [A] */
    float              iL_edge1_a; /**< Estimated inductor current at t = D_eff*Ths [A] */
    DAB_DeadTimeMode_t mode;       /**< Classified switching/dead-time mode */
} DAB_DeadTimeResult_t;

/**
 * @brief Initialize dead-time config with nominal SPEC.md defaults.
 * @param cfg       Pointer to config struct
 * @param t_dead_s  Hardware dead-time in seconds (e.g. 150e-9f or 300e-9f)
 */
void DeadTime_InitDefault(DAB_DeadTimeConfig_t *cfg, float t_dead_s);

/**
 * @brief Compute exact resistive steady-state SPS inductor currents at t=0 and t=D*Ths.
 */
void DeadTime_ResistiveEdgeCurrents(
    float v1, float v2, float d_half,
    float lk_h, float rs_ohm, float f_sw_hz, float n,
    float *i0_out, float *i1_out);

/**
 * @brief Compute exact resistive ZVS phase thresholds (half-period normalized).
 */
void DeadTime_ZvsBoundaries(
    float voltage_ratio_m, float alpha_loss,
    float *d_zvs_pri_out, float *d_zvs_sec_out);

/**
 * @brief Compute dead-time & Coss compensated effective phase D_eff and phi_eff.
 *
 * Uses a contractive 8-iteration damped fixed-point solver (< 1.5 us on Cortex-M4F).
 * Safe against division by zero, negative voltages, or zero dead-time.
 */
void DeadTime_ComputeEffectivePhase(
    float v1, float v2, float d0_half,
    float lk_h, float rs_ohm,
    const DAB_DeadTimeConfig_t *cfg,
    DAB_DeadTimeResult_t *res);

#ifdef __cplusplus
}
#endif

#endif /* DEADTIME_COMP_H */
