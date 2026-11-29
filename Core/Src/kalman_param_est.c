/**
 * @file    kalman_param_est.c
 * @brief   Online Simultaneous Lk & Rs Parameter Estimator for DAB Converter
 *          (Pure C99 float32 — Joseph Form 2x2 KF & Multi-Harmonic EKF,
 *           zero nested function calls for STM32 arm-none-eabi-gcc & PSIM TCC Win64).
 */

#include "kalman_param_est.h"
#include <math.h>

#ifdef __TINYC__
#define KF_SINF(x) ((float)sin((double)(x)))
#define KF_COSF(x) ((float)cos((double)(x)))
#else
#define KF_SINF(x) sinf(x)
#define KF_COSF(x) cosf(x)
#endif

#ifndef KF_PI_F
#define KF_PI_F     3.14159265358979323846f
#endif
#ifndef KF_INV_PI2
#define KF_INV_PI2  0.10132118364233777144f /* 1 / pi^2 */
#endif

#define KF_CLAMP(val, lo, hi) (((val) < (lo)) ? (lo) : (((val) > (hi)) ? (hi) : (val)))
#define KF_FABS(val)          (((val) < 0.0f) ? -(val) : (val))

static void kf_joseph_update_2x2(
    float P[2][2],
    const float P_pred[2][2],
    const float K[2],
    const float H[2],
    float R_eff,
    float diag_floor)
{
    /* A = I - K * H */
    float a00 = 1.0f - K[0] * H[0];
    float a01 = -K[0] * H[1];
    float a10 = -K[1] * H[0];
    float a11 = 1.0f - K[1] * H[1];

    /* T = A * P_pred */
    float t00 = a00 * P_pred[0][0] + a01 * P_pred[1][0];
    float t01 = a00 * P_pred[0][1] + a01 * P_pred[1][1];
    float t10 = a10 * P_pred[0][0] + a11 * P_pred[1][0];
    float t11 = a10 * P_pred[0][1] + a11 * P_pred[1][1];

    /* P_new = T * A^T + K * R_eff * K^T */
    float p00 = t00 * a00 + t01 * a01 + K[0] * K[0] * R_eff;
    float p01 = t00 * a10 + t01 * a11 + K[0] * K[1] * R_eff;
    float p10 = t10 * a00 + t11 * a01 + K[1] * K[0] * R_eff;
    float p11 = t10 * a10 + t11 * a11 + K[1] * K[1] * R_eff;

    /* Enforce symmetry & positive diagonal floor */
    float p_off = 0.5f * (p01 + p10);
    P[0][0] = (p00 > diag_floor) ? p00 : diag_floor;
    P[1][1] = (p11 > diag_floor) ? p11 : diag_floor;
    P[0][1] = p_off;
    P[1][0] = p_off;
}

static void kf_sync_admittance_from_params(DAB_ParamEst_t *est, float lk_uH, float rs_ohm)
{
    float omega = 2.0f * KF_PI_F * est->dt_cfg.f_sw_hz;
    float xl    = omega * (lk_uH * 1.0e-6f);
    float z2    = rs_ohm * rs_ohm + xl * xl;
    if (z2 < 1.0e-6f) {
        z2 = 1.0e-6f;
    }
    est->x_kf[0] = xl / z2;
    est->x_kf[1] = rs_ohm / z2;
    est->b_est_s = est->x_kf[0];
    est->g_est_s = est->x_kf[1];
}

static uint8_t kf_settling_gate_check(DAB_SettlingGate_t *g, float v2, float i2, float d0_half)
{
    if (g->initialized == 0U) {
        g->v2_slow     = v2;
        g->settled_cnt = 0U;
        g->initialized = 1U;
        g->is_settled  = 0U;
        return 0U;
    }

    float dv_raw = v2 - g->v2_slow;
    float dv     = KF_FABS(dv_raw);
    g->v2_slow   = ((1.0f - g->alpha_slow) * g->v2_slow) + (g->alpha_slow * v2);

    if ((dv <= g->v_thresh_v) && (i2 >= g->i2_min_a) && (d0_half >= g->d0_min_half)) {
        if (g->settled_cnt < 1000U) {
            g->settled_cnt++;
        }
    } else {
        g->settled_cnt = 0U;
    }

    g->is_settled = (g->settled_cnt >= g->req_ticks) ? 1U : 0U;
    return g->is_settled;
}

void DAB_ParamEst_Init(
    DAB_ParamEst_t *est,
    DAB_EstimatorMode_t mode,
    float lk0_uH,
    float rs0_ohm,
    float t_dead_s)
{
    if (est == (DAB_ParamEst_t *)0) {
        return;
    }

    est->mode        = mode;
    est->n_harmonics = 3U; /* Default SPEC.md Stage 2: m = {1, 3, 5} (set 5U for m = {1,3,5,7,9}) */
    DeadTime_InitDefault(&est->dt_cfg, t_dead_s);

    est->lk_min_uH  = 1.0f;
    est->lk_max_uH  = 20.0f;
    est->rs_min_ohm = 0.01f;
    est->rs_max_ohm = 5.0f;

    est->q_ekf_lk = 1.0e-3f;
    est->q_ekf_rs = 1.0e-3f;
    est->q_kf_b   = 1.0e-6f;
    est->q_kf_g   = 1.0e-6f;
    est->r_meas   = 4.0e-3f;

    est->gate.v_thresh_v  = 0.05f;
    est->gate.i2_min_a    = 1.0f;
    est->gate.d0_min_half = 0.03f;
    est->gate.alpha_slow  = 0.25f;
    est->gate.req_ticks   = 5U;

    DAB_ParamEst_Reset(est, lk0_uH, rs0_ohm);
}

void DAB_ParamEst_Reset(DAB_ParamEst_t *est, float lk0_uH, float rs0_ohm)
{
    if (est == (DAB_ParamEst_t *)0) {
        return;
    }

    float lk_init = KF_CLAMP(lk0_uH, est->lk_min_uH, est->lk_max_uH);
    float rs_init = KF_CLAMP(rs0_ohm, est->rs_min_ohm, est->rs_max_ohm);

    est->x_ekf[0] = lk_init;
    est->x_ekf[1] = rs_init;
    est->P_ekf[0][0] = 4.0f;
    est->P_ekf[0][1] = 0.0f;
    est->P_ekf[1][0] = 0.0f;
    est->P_ekf[1][1] = 0.50f;

    kf_sync_admittance_from_params(est, lk_init, rs_init);
    est->P_kf[0][0] = 0.05f;
    est->P_kf[0][1] = 0.0f;
    est->P_kf[1][0] = 0.0f;
    est->P_kf[1][1] = 0.05f;

    est->gate.v2_slow     = 0.0f;
    est->gate.settled_cnt = 0U;
    est->gate.initialized = 0U;
    est->gate.is_settled  = 0U;

    est->lk_est_uH    = lk_init;
    est->rs_est_ohm   = rs_init;
    est->d_eff_last   = 0.0f;
    est->y_pred_a     = 0.0f;
    est->innov_a      = 0.0f;
    est->dt_mode_last = DT_MODE_DUAL_ZVS;
    est->updated_last = 0U;
    est->update_count = 0U;
}

void DAB_MultiHarmonic_Eval(
    float v1, float v2, float phi_eff,
    float lk_uH, float rs_ohm,
    float f_sw_hz, float n, uint8_t n_harmonics,
    float delta1, float delta2,
    float *h_out, float *dh_dLk_uH_out, float *dh_dRs_out)
{
    uint8_t n_h = (n_harmonics >= 1U && n_harmonics <= 5U) ? n_harmonics : 3U;
    float omega_uH = 2.0f * KF_PI_F * f_sw_hz * 1.0e-6f;
    float xl_fund  = omega_uH * lk_uH;
    float base_k   = 8.0f * n * KF_INV_PI2;

    float h_val  = 0.0f;
    float dh_dLk = 0.0f;
    float dh_dRs = 0.0f;

    for (uint8_t idx = 0U; idx < n_h; idx++) {
        float m   = (float)(2U * idx + 1U);
        float cm  = base_k / (m * m);
        if (delta1 != 0.0f) {
            float a1 = 0.5f * m * delta1;
            float c1 = KF_COSF(a1);
            cm *= c1;
        }
        if (delta2 != 0.0f) {
            float a2 = 0.5f * m * delta2;
            float c2 = KF_COSF(a2);
            cm *= c2;
        }

        float xm      = m * xl_fund;
        float dxm_dLk = m * omega_uH;
        float m_phi   = m * phi_eff;
        float sm      = KF_SINF(m_phi);
        float qm      = KF_COSF(m_phi);

        float am = v1 * qm - n * v2;
        float nm = v1 * sm * xm + am * rs_ohm;
        float dm = rs_ohm * rs_ohm + xm * xm;
        if (dm < 1.0e-10f) {
            dm = 1.0e-10f;
        }
        float inv_dm  = 1.0f / dm;
        float inv_dm2 = inv_dm * inv_dm;

        h_val  += cm * nm * inv_dm;
        dh_dLk += cm * dxm_dLk * (v1 * sm * dm - 2.0f * xm * nm) * inv_dm2;
        dh_dRs += cm * (am * dm - 2.0f * rs_ohm * nm) * inv_dm2;
    }

    if (h_out != (float *)0) {
        *h_out = h_val;
    }
    if (dh_dLk_uH_out != (float *)0) {
        *dh_dLk_uH_out = dh_dLk;
    }
    if (dh_dRs_out != (float *)0) {
        *dh_dRs_out = dh_dRs;
    }
}

void DAB_ParamEst_Step(
    DAB_ParamEst_t *est,
    float v1_meas,
    float v2_meas,
    float i2_meas,
    float d0_half)
{
    if (est == (DAB_ParamEst_t *)0) {
        return;
    }

    uint8_t use_dt = ((est->mode == KF_MODE_FHA_DTCOMP) || (est->mode == KF_MODE_EKF_MH_DTCOMP)) ? 1U : 0U;
    float phi_eff  = KF_PI_F * d0_half;
    float delta1   = 0.0f;
    float delta2   = 0.0f;

    if (use_dt != 0U) {
        DAB_DeadTimeResult_t dt_res;
        float lk_h = est->lk_est_uH * 1.0e-6f;
        DeadTime_ComputeEffectivePhase(
            v1_meas, v2_meas, d0_half,
            lk_h, est->rs_est_ohm,
            &est->dt_cfg, &dt_res);
        phi_eff           = dt_res.phi_eff;
        delta1            = dt_res.delta1_rad;
        delta2            = dt_res.delta2_rad;
        est->d_eff_last   = dt_res.d_eff;
        est->dt_mode_last = dt_res.mode;
    } else {
        est->d_eff_last   = d0_half;
        est->dt_mode_last = DT_MODE_DUAL_ZVS;
    }

    uint8_t gate_ok = kf_settling_gate_check(&est->gate, v2_meas, i2_meas, d0_half);
    if (gate_ok == 0U) {
        est->updated_last = 0U;
        est->innov_a      = 0.0f;
        return;
    }

    float r_eff = (est->r_meas > 1.0e-7f) ? est->r_meas : 1.0e-7f;
    if (use_dt != 0U) {
        if (est->dt_mode_last == DT_MODE_BUCK_SEC_ZC) {
            r_eff *= 16.0f;
        } else if (est->dt_mode_last == DT_MODE_PRI_POL_REV) {
            r_eff *= 3.0f;
        }
    }

    float n     = est->dt_cfg.turns_ratio;
    float f_sw  = est->dt_cfg.f_sw_hz;
    float omega = 2.0f * KF_PI_F * f_sw;

    if ((est->mode == KF_MODE_FHA_NOCOMP) || (est->mode == KF_MODE_FHA_DTCOMP)) {
        /* ==================== STAGE 1: FHA 2x2 LINEAR ADMITTANCE KF ==================== */
        float P_pred[2][2];
        P_pred[0][0] = est->P_kf[0][0] + est->q_kf_b;
        P_pred[0][1] = est->P_kf[0][1];
        P_pred[1][0] = est->P_kf[1][0];
        P_pred[1][1] = est->P_kf[1][1] + est->q_kf_g;

        float hd1   = 0.5f * delta1;
        float hd2   = 0.5f * delta2;
        float c_d1  = KF_COSF(hd1);
        float c_d2  = KF_COSF(hd2);
        float k_fha = 8.0f * n * KF_INV_PI2 * c_d1 * c_d2;
        float s_phi = KF_SINF(phi_eff);
        float c_phi = KF_COSF(phi_eff);

        float H[2];
        H[0] = k_fha * v1_meas * s_phi;
        H[1] = k_fha * (v1_meas * c_phi - n * v2_meas);

        float y_hat = H[0] * est->x_kf[0] + H[1] * est->x_kf[1];
        float innov = i2_meas - y_hat;

        float ph0   = P_pred[0][0] * H[0] + P_pred[0][1] * H[1];
        float ph1   = P_pred[1][0] * H[0] + P_pred[1][1] * H[1];
        float s_var = H[0] * ph0 + H[1] * ph1 + r_eff;
        if (s_var < 1.0e-10f) {
            s_var = 1.0e-10f;
        }

        float K[2];
        K[0] = ph0 / s_var;
        K[1] = ph1 / s_var;

        float raw_dx0 = K[0] * innov;
        float raw_dx1 = K[1] * innov;
        est->x_kf[0] += KF_CLAMP(raw_dx0, -0.025f, 0.025f);
        est->x_kf[1] += KF_CLAMP(raw_dx1, -0.015f, 0.015f);

        kf_joseph_update_2x2(est->P_kf, P_pred, K, H, r_eff, 1.0e-10f);

        float B     = est->x_kf[0];
        float G     = est->x_kf[1];
        float denom = G * G + B * B;
        if (denom > 1.0e-8f) {
            float rs_raw = G / denom;
            float xl_raw = B / denom;
            float lk_raw = (xl_raw / omega) * 1.0e6f;

            float lk_c = KF_CLAMP(lk_raw, est->lk_min_uH, est->lk_max_uH);
            float rs_c = KF_CLAMP(rs_raw, est->rs_min_ohm, est->rs_max_ohm);
            est->lk_est_uH  = lk_c;
            est->rs_est_ohm = rs_c;
            est->x_ekf[0]   = lk_c;
            est->x_ekf[1]   = rs_c;

            if ((lk_c != lk_raw) || (rs_c != rs_raw)) {
                kf_sync_admittance_from_params(est, lk_c, rs_c);
            } else {
                est->b_est_s = B;
                est->g_est_s = G;
            }
        }

        est->y_pred_a = y_hat;
        est->innov_a  = innov;
    } else {
        /* ==================== STAGE 2: MULTI-HARMONIC EKF ==================== */
        float P_pred[2][2];
        P_pred[0][0] = est->P_ekf[0][0] + est->q_ekf_lk;
        P_pred[0][1] = est->P_ekf[0][1];
        P_pred[1][0] = est->P_ekf[1][0];
        P_pred[1][1] = est->P_ekf[1][1] + est->q_ekf_rs;

        float y_hat = 0.0f;
        float H[2]  = { 0.0f, 0.0f };
        DAB_MultiHarmonic_Eval(
            v1_meas, v2_meas, phi_eff,
            est->x_ekf[0], est->x_ekf[1],
            f_sw, n, est->n_harmonics,
            delta1, delta2,
            &y_hat, &H[0], &H[1]);

        float innov = i2_meas - y_hat;

        float ph0   = P_pred[0][0] * H[0] + P_pred[0][1] * H[1];
        float ph1   = P_pred[1][0] * H[0] + P_pred[1][1] * H[1];
        float s_var = H[0] * ph0 + H[1] * ph1 + r_eff;
        if (s_var < 1.0e-10f) {
            s_var = 1.0e-10f;
        }

        float K[2];
        K[0] = ph0 / s_var;
        K[1] = ph1 / s_var;

        float raw_dlk = K[0] * innov;
        float raw_drs = K[1] * innov;
        float d_lk    = KF_CLAMP(raw_dlk, -0.35f, 0.35f);
        float d_rs    = KF_CLAMP(raw_drs, -0.06f, 0.06f);
        float lk_next = est->x_ekf[0] + d_lk;
        float rs_next = est->x_ekf[1] + d_rs;
        est->x_ekf[0] = KF_CLAMP(lk_next, est->lk_min_uH, est->lk_max_uH);
        est->x_ekf[1] = KF_CLAMP(rs_next, est->rs_min_ohm, est->rs_max_ohm);

        kf_joseph_update_2x2(est->P_ekf, P_pred, K, H, r_eff, 1.0e-8f);

        est->lk_est_uH  = est->x_ekf[0];
        est->rs_est_ohm = est->x_ekf[1];
        kf_sync_admittance_from_params(est, est->lk_est_uH, est->rs_est_ohm);

        est->y_pred_a = y_hat;
        est->innov_a  = innov;
    }

    est->updated_last = 1U;
    est->update_count++;
}

void DAB_SelfCal_Init(DAB_SelfCalFSM_t *fsm, uint32_t dwell_ticks, uint8_t max_repeats)
{
    if (fsm == (DAB_SelfCalFSM_t *)0) {
        return;
    }
    fsm->state          = CAL_STATE_IDLE;
    fsm->repeat_idx     = 0U;
    fsm->max_repeats    = (max_repeats > 0U) ? max_repeats : 2U;
    fsm->ticks_in_state = 0U;
    fsm->dwell_ticks    = (dwell_ticks >= 20U) ? dwell_ticks : 120U;
    fsm->v_step_buck    = 20.0f;
    fsm->v_step_nom     = 24.0f;
    fsm->v_step_boost   = 28.0f;
    fsm->v_final_return = 24.0f;
}

void DAB_SelfCal_Start(DAB_SelfCalFSM_t *fsm)
{
    if (fsm == (DAB_SelfCalFSM_t *)0) {
        return;
    }
    fsm->state          = CAL_STATE_STEP_20V;
    fsm->repeat_idx     = 0U;
    fsm->ticks_in_state = 0U;
}

void DAB_SelfCal_Stop(DAB_SelfCalFSM_t *fsm)
{
    if (fsm == (DAB_SelfCalFSM_t *)0) {
        return;
    }
    fsm->state          = CAL_STATE_IDLE;
    fsm->ticks_in_state = 0U;
}

uint8_t DAB_SelfCal_Step(DAB_SelfCalFSM_t *fsm, float *v2_ref_out)
{
    if ((fsm == (DAB_SelfCalFSM_t *)0) || (v2_ref_out == (float *)0)) {
        return 0U;
    }

    switch (fsm->state) {
        case CAL_STATE_STEP_20V:
            *v2_ref_out = fsm->v_step_buck;
            fsm->ticks_in_state++;
            if (fsm->ticks_in_state >= fsm->dwell_ticks) {
                fsm->ticks_in_state = 0U;
                fsm->state          = CAL_STATE_STEP_24V;
            }
            return 1U;

        case CAL_STATE_STEP_24V:
            *v2_ref_out = fsm->v_step_nom;
            fsm->ticks_in_state++;
            if (fsm->ticks_in_state >= fsm->dwell_ticks) {
                fsm->ticks_in_state = 0U;
                fsm->state          = CAL_STATE_STEP_28V;
            }
            return 1U;

        case CAL_STATE_STEP_28V:
            *v2_ref_out = fsm->v_step_boost;
            fsm->ticks_in_state++;
            if (fsm->ticks_in_state >= fsm->dwell_ticks) {
                fsm->ticks_in_state = 0U;
                fsm->repeat_idx++;
                if (fsm->repeat_idx < fsm->max_repeats) {
                    fsm->state = CAL_STATE_STEP_20V;
                } else {
                    *v2_ref_out = fsm->v_final_return;
                    fsm->state  = CAL_STATE_DONE;
                }
            }
            return 1U;

        case CAL_STATE_DONE:
        case CAL_STATE_IDLE:
        default:
            return 0U;
    }
}
