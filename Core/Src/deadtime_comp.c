/**
 * @file    deadtime_comp.c
 * @brief   Analytical Dead-Time + Coss Resonant Cosine-Arc Compensation
 *          (Pure C99 float32 — MISRA-friendly, zero nested function calls for
 *           100% compatibility with both STM32 arm-none-eabi-gcc and PSIM TCC Win64).
 */

#include "deadtime_comp.h"
#include <math.h>

#ifdef __TINYC__
#define DT_SINF(x)   ((float)sin((double)(x)))
#define DT_COSF(x)   ((float)cos((double)(x)))
#define DT_ACOSF(x)  ((float)acos((double)(x)))
#define DT_EXPF(x)   ((float)exp((double)(x)))
#define DT_LOGF(x)   ((float)log((double)(x)))
#define DT_SQRTF(x)  ((float)sqrt((double)(x)))
#else
#define DT_SINF(x)   sinf(x)
#define DT_COSF(x)   cosf(x)
#define DT_ACOSF(x)  acosf(x)
#define DT_EXPF(x)   expf(x)
#define DT_LOGF(x)   logf(x)
#define DT_SQRTF(x)  sqrtf(x)
#endif

#ifndef DT_PI_F
#define DT_PI_F 3.14159265358979323846f
#endif

#define DT_CLAMP(val, lo, hi) (((val) < (lo)) ? (lo) : (((val) > (hi)) ? (hi) : (val)))
#define DT_FABS(val)          (((val) < 0.0f) ? -(val) : (val))

static float dt_lc_reversal_shift(float t_rem, float m_ratio, float sqrt_lc)
{
    if (t_rem <= 0.0f) {
        return 0.0f;
    }
    if (sqrt_lc <= 1.0e-12f) {
        return (m_ratio >= 1.0f) ? t_rem : (0.5f * (1.0f + m_ratio) * t_rem);
    }

    float cos_raw   = (m_ratio - 1.0f) / (m_ratio + 1.0f);
    float cos_cl    = DT_CLAMP(cos_raw, -1.0f, 1.0f);
    float acos_val  = DT_ACOSF(cos_cl);
    float tau_clamp = sqrt_lc * acos_val;

    float t_arc      = (t_rem < tau_clamp) ? t_rem : tau_clamp;
    float theta      = t_arc / sqrt_lc;
    float sin_theta  = DT_SINF(theta);
    float dt_arc     = 0.5f * (1.0f + m_ratio) * (t_arc - sqrt_lc * sin_theta);
    float dt_clamped = (t_rem > tau_clamp) ? (t_rem - tau_clamp) : 0.0f;
    float dt_tot     = dt_arc + dt_clamped;

    return (dt_tot < t_rem) ? dt_tot : t_rem;
}

void DeadTime_InitDefault(DAB_DeadTimeConfig_t *cfg, float t_dead_s)
{
    if (cfg == (DAB_DeadTimeConfig_t *)0) {
        return;
    }
    cfg->f_sw_hz     = 100000.0f;
    cfg->turns_ratio = 1.0f;
    cfg->t_dead_s    = (t_dead_s >= 0.0f) ? t_dead_s : 150.0e-9f;
    cfg->t_hw_skew_s = 0.0f;
    cfg->c_oss_f     = 190.0e-12f; /* IRFB3806PBF datasheet Coss = 190 pF */
    cfg->enable_coss = 1U;
}

void DeadTime_ResistiveEdgeCurrents(
    float v1, float v2, float d_half,
    float lk_h, float rs_ohm, float f_sw_hz, float n,
    float *i0_out, float *i1_out)
{
    float v1_safe = (v1 > 1.0e-3f) ? v1 : 1.0e-3f;
    float lk_safe = (lk_h > 1.0e-8f) ? lk_h : 1.0e-8f;
    float rs_safe = (rs_ohm > 0.0f) ? rs_ohm : 0.0f;
    float d       = DT_CLAMP(d_half, 0.0f, 0.5f);
    float m_ratio = (n * v2) / v1_safe;
    float two_f_l = 2.0f * f_sw_hz * lk_safe;
    float alpha   = rs_safe / ((two_f_l > 1.0e-9f) ? two_f_l : 1.0e-9f);

    float i0;
    float i1;

    if (alpha < 1.0e-3f) {
        float scale = v1_safe / (2.0f * two_f_l);
        i0 = -scale * (1.0f + m_ratio * (2.0f * d - 1.0f));
        i1 =  scale * ((2.0f * d - 1.0f) + m_ratio);
    } else {
        float arg0  = -alpha;
        float arg1  = -alpha * d;
        float arg2  = -alpha * (1.0f - d);
        float ea    = DT_EXPF(arg0);
        float e_ad  = DT_EXPF(arg1);
        float e_a1d = DT_EXPF(arg2);
        float denom = rs_safe * (1.0f + ea);
        float inv_d = (denom > 1.0e-9f) ? (v1_safe / denom) : 0.0f;

        i0 = -inv_d * ((1.0f - ea) + m_ratio * (2.0f * e_a1d - 1.0f - ea));
        i1 =  inv_d * ((1.0f + ea - 2.0f * e_ad) + m_ratio * (1.0f - ea));
    }

    if (i0_out != (float *)0) {
        *i0_out = i0;
    }
    if (i1_out != (float *)0) {
        *i1_out = i1;
    }
}

void DeadTime_ZvsBoundaries(
    float voltage_ratio_m, float alpha_loss,
    float *d_zvs_pri_out, float *d_zvs_sec_out)
{
    float m_safe = (voltage_ratio_m > 1.0e-4f) ? voltage_ratio_m : 1.0e-4f;
    float d_pri;
    float d_sec;

    if (alpha_loss < 1.0e-3f) {
        float vp = (m_safe - 1.0f) / (2.0f * m_safe);
        float vs = (1.0f - m_safe) * 0.5f;
        d_pri = DT_CLAMP(vp, 0.0f, 0.5f);
        d_sec = DT_CLAMP(vs, 0.0f, 0.5f);
    } else {
        float neg_a = -alpha_loss;
        float ea    = DT_EXPF(neg_a);

        float arg_p = 0.5f * (1.0f + ea) - 0.5f * (1.0f - ea) / m_safe;
        if (arg_p <= ea) {
            d_pri = 0.0f;
        } else if (arg_p >= 1.0f) {
            d_pri = 0.5f;
        } else {
            float log_p = DT_LOGF(arg_p);
            float vp    = 1.0f + log_p / alpha_loss;
            d_pri       = DT_CLAMP(vp, 0.0f, 0.5f);
        }

        float arg_s = 0.5f * (1.0f + ea) + 0.5f * m_safe * (1.0f - ea);
        if (arg_s >= 1.0f) {
            d_sec = 0.0f;
        } else if (arg_s <= ea) {
            d_sec = 0.5f;
        } else {
            float log_s = DT_LOGF(arg_s);
            float vs    = -log_s / alpha_loss;
            d_sec       = DT_CLAMP(vs, 0.0f, 0.5f);
        }
    }

    if (d_zvs_pri_out != (float *)0) {
        *d_zvs_pri_out = d_pri;
    }
    if (d_zvs_sec_out != (float *)0) {
        *d_zvs_sec_out = d_sec;
    }
}

void DeadTime_ComputeEffectivePhase(
    float v1, float v2, float d0_half,
    float lk_h, float rs_ohm,
    const DAB_DeadTimeConfig_t *cfg,
    DAB_DeadTimeResult_t *res)
{
    if ((cfg == (const DAB_DeadTimeConfig_t *)0) || (res == (DAB_DeadTimeResult_t *)0)) {
        return;
    }

    float f_sw    = (cfg->f_sw_hz > 1.0f) ? cfg->f_sw_hz : 100000.0f;
    float n       = (cfg->turns_ratio > 1.0e-4f) ? cfg->turns_ratio : 1.0f;
    float t_hs    = 0.5f / f_sw;
    float t_dead  = (cfg->t_dead_s > 0.0f) ? cfg->t_dead_s : 0.0f;
    float d_dt    = t_dead / t_hs;
    float d_skew  = cfg->t_hw_skew_s / t_hs;

    float v1_safe = (v1 > 1.0f) ? v1 : 1.0f;
    float v2_safe = (v2 > 0.1f) ? v2 : 0.1f;
    float lk_safe = (lk_h > 1.0e-7f) ? lk_h : 1.0e-7f;
    float rs_safe = (rs_ohm > 0.0f) ? rs_ohm : 0.0f;
    float d0      = DT_CLAMP(d0_half, 0.0f, 0.495f);

    float m_ratio = (n * v2_safe) / v1_safe;
    float alpha   = rs_safe / (2.0f * f_sw * lk_safe);

    float d_zvs_pri = 0.0f;
    float d_zvs_sec = 0.0f;
    DeadTime_ZvsBoundaries(m_ratio, alpha, &d_zvs_pri, &d_zvs_sec);

    float i0_eff = 0.0f;
    float i1_eff = 0.0f;

    if (d_dt <= 1.0e-7f) {
        DeadTime_ResistiveEdgeCurrents(v1_safe, v2_safe, d0, lk_safe, rs_safe, f_sw, n, &i0_eff, &i1_eff);
        float d_out     = d0 + d_skew;
        res->d_eff      = DT_CLAMP(d_out, 0.001f, 0.495f);
        res->phi_eff    = DT_PI_F * res->d_eff;
        res->delta1_rad = 0.0f;
        res->delta2_rad = 0.0f;
        res->d_zvs_pri  = d_zvs_pri;
        res->d_zvs_sec  = d_zvs_sec;
        res->iL_edge0_a = i0_eff;
        res->iL_edge1_a = i1_eff;
        res->mode       = DT_MODE_DUAL_ZVS;
        return;
    }

    float sqrt_lc  = 0.0f;
    float tau_zc_s = 0.0f;
    if ((cfg->enable_coss != 0U) && (cfg->c_oss_f > 1.0e-15f)) {
        float lc_prod = lk_safe * cfg->c_oss_f;
        sqrt_lc       = DT_SQRTF(lc_prod);
        float cs_raw  = 1.0f / (1.0f + m_ratio);
        float cs_cl   = DT_CLAMP(cs_raw, -1.0f, 1.0f);
        float ac_s    = DT_ACOSF(cs_cl);
        tau_zc_s      = sqrt_lc * ac_s;
    }

    float d_eff;
    if ((m_ratio < 1.0f) && (d0 < d_zvs_sec)) {
        float d_plus = d0 + d_dt;
        d_eff = (d_plus < d_zvs_sec) ? d_plus : d_zvs_sec;
    } else if ((m_ratio > 1.0f) && ((d0 - d_dt) <= d_zvs_pri)) {
        float d_minus = d0 - d_dt;
        d_eff = DT_CLAMP(d_minus, 0.001f, 0.495f);
    } else {
        d_eff = DT_CLAMP(d0, 0.001f, 0.495f);
    }

    DAB_DeadTimeMode_t mode = DT_MODE_DUAL_ZVS;

    for (uint8_t iter = 0U; iter < 8U; iter++) {
        DeadTime_ResistiveEdgeCurrents(v1_safe, v2_safe, d_eff, lk_safe, rs_safe, f_sw, n, &i0_eff, &i1_eff);

        /* 1. Primary rising edge effective shift dt_p in [0, t_dead] */
        float dt_p;
        DAB_DeadTimeMode_t pri_mode = DT_MODE_DUAL_ZVS;

        if (i0_eff >= 0.0f) {
            dt_p     = t_dead;
            pri_mode = DT_MODE_BOOST_PRI_HARD;
        } else {
            float t_coss_p = 0.0f;
            if ((cfg->enable_coss != 0U) && (cfg->c_oss_f > 1.0e-15f)) {
                float abs_i0 = (-i0_eff > 0.05f) ? (-i0_eff) : 0.05f;
                t_coss_p = (2.0f * cfg->c_oss_f * v1_safe) / abs_i0;
                if (t_coss_p > t_dead) {
                    t_coss_p = t_dead;
                }
            }
            float slope_pos = (v1_safe + n * v2_safe - 0.5f * rs_safe * i0_eff) / lk_safe;
            if (slope_pos < 1.0e3f) {
                slope_pos = 1.0e3f;
            }
            float t_z1 = (-i0_eff) / slope_pos + 0.5f * t_coss_p;

            if (t_z1 < t_dead) {
                float t_rem  = t_dead - t_z1;
                float dt_rev = dt_lc_reversal_shift(t_rem, m_ratio, sqrt_lc);
                dt_p = dt_rev + 0.5f * t_coss_p;
                if (dt_p > t_dead) {
                    dt_p = t_dead;
                }
                if (dt_rev > (0.05f * t_dead)) {
                    pri_mode = DT_MODE_PRI_POL_REV;
                }
            } else {
                dt_p = 0.5f * t_coss_p;
            }
        }

        /* 2. Secondary rising edge effective shift dt_s in [0, t_dead] */
        float dt_s;
        DAB_DeadTimeMode_t sec_mode = DT_MODE_DUAL_ZVS;

        if ((m_ratio < 1.0f) && (d0 < d_zvs_sec)) {
            if ((d0 + d_dt) <= d_zvs_sec) {
                dt_s     = t_dead;
                sec_mode = DT_MODE_BUCK_SEC_HARD;
            } else {
                float t_z2_rel = (d_zvs_sec - d0) * t_hs;
                if (t_z2_rel < 0.0f) {
                    t_z2_rel = 0.0f;
                }
                dt_s = t_z2_rel + tau_zc_s;
                if (dt_s > t_dead) {
                    dt_s = t_dead;
                }
                sec_mode = DT_MODE_BUCK_SEC_ZC;
            }
        } else {
            if (i1_eff > 0.0f) {
                float t_coss_s = 0.0f;
                if ((cfg->enable_coss != 0U) && (cfg->c_oss_f > 1.0e-15f)) {
                    float i_sec = n * i1_eff;
                    if (i_sec < 0.05f) {
                        i_sec = 0.05f;
                    }
                    t_coss_s = (2.0f * cfg->c_oss_f * v2_safe) / i_sec;
                    if (t_coss_s > t_dead) {
                        t_coss_s = t_dead;
                    }
                }
                dt_s = 0.5f * t_coss_s;
            } else {
                dt_s     = t_dead;
                sec_mode = DT_MODE_BUCK_SEC_HARD;
            }
        }

        float d_raw    = d0 + (dt_s - dt_p) / t_hs;
        float d_target = DT_CLAMP(d_raw, 0.001f, 0.495f);

        if (pri_mode != DT_MODE_DUAL_ZVS) {
            mode = pri_mode;
        } else if (sec_mode != DT_MODE_DUAL_ZVS) {
            mode = sec_mode;
        } else {
            mode = DT_MODE_DUAL_ZVS;
        }

        float d_next = 0.5f * (d_eff + d_target);
        float d_diff = d_next - d_eff;
        if (DT_FABS(d_diff) < 1.0e-5f) {
            d_eff = d_next;
            break;
        }
        d_eff = d_next;
    }

    DeadTime_ResistiveEdgeCurrents(v1_safe, v2_safe, d_eff, lk_safe, rs_safe, f_sw, n, &i0_eff, &i1_eff);

    float d_fin     = d_eff + d_skew;
    res->d_eff      = DT_CLAMP(d_fin, 0.001f, 0.495f);
    res->phi_eff    = DT_PI_F * res->d_eff;
    res->delta1_rad = 0.0f;
    res->delta2_rad = 0.0f;
    res->d_zvs_pri  = d_zvs_pri;
    res->d_zvs_sec  = d_zvs_sec;
    res->iL_edge0_a = i0_eff;
    res->iL_edge1_a = i1_eff;
    res->mode       = mode;
}
