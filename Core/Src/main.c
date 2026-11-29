/* USER CODE BEGIN Header */
/**
  ******************************************************************************
  * @file           : main.c
  * @brief          : DAB Converter Online Lk & Rs Estimation Firmware
  *                   (Dead-Time Compensation + Linear Admittance KF / Multi-Harmonic EKF)
  *
  * Architecture (SPEC.md Phase 3):
  *   - Fast Loop (1 kHz, 1 ms):
  *       * 3-stage ADC sensing (V2 via AMC1311 ADC1, I2 via TMCS1100 ADC2)
  *       * Closed-loop Voltage PI controller (V2_ref -> D0_half, Clamping Anti-Windup)
  *       * Strict hardware safety guards: D0_half <= 0.40 (72 deg), soft-ramp slew limit,
  *         HRTIM 8-ch synchronized PWM (MPER=54400, CMP1 in [108, 26800], CMP2=CMP1+27200)
  *   - Slow Background Task (100 Hz, 10 ms, Two-Rate separation):
  *       * Self-Calibration V_ref auto-sweep FSM (20V -> 24V -> 28V, trigger via Live Exp or USER PB)
  *       * Quasi-steady-state Settling Gate (|Delta V2| <= 50 mV, I2 >= 1.0 A, D0 >= 0.03)
  *       * Analytical Dead-Time + Coss Resonant Reversal Compensation (deadtime_comp.h/.c)
  *       * Selectable Estimator: FHA KF (No DT / DT) & Multi-Harmonic EKF (No DT / DT)
  *   - Telemetry (20 Hz CSV over ST-LINK VCP COM1 @ 115200 bps + Live Expressions)
  ******************************************************************************
  */
/* USER CODE END Header */
/* Includes ------------------------------------------------------------------*/
#include "main.h"
#include "adc.h"
#include "hrtim.h"
#include "gpio.h"

/* Private includes ----------------------------------------------------------*/
/* USER CODE BEGIN Includes */
#include <string.h>
#include "deadtime_comp.h"
#include "kalman_param_est.h"
/* USER CODE END Includes */

/* Private typedef -----------------------------------------------------------*/
/* USER CODE BEGIN PTD */

/* USER CODE END PTD */

/* Private define ------------------------------------------------------------*/
/* USER CODE BEGIN PD */
#define HRTIM_PERIOD_CNT    54400U   /* 100 kHz full switching period (5.44 GHz / 100 kHz) */
#define HRTIM_HALF_CNT      27200U   /* Exact 50.00% half-period count (T_hs = 5.0 us) */
#define HRTIM_SLAVE_PER     60000U   /* Slave rollover guard (> 54400) */
#define TPS_BASE_OFFSET     5440U    /* Minimum compare margin (0.10 * 54400) */
#define ADC_LPF_ALPHA       0.25f    /* 1 kHz fast-loop EMA filter coefficient */

/* Safety limits (SPEC.md Sections 2 & 6 — NEVER bypass) */
#define D0_HALF_MAX_SAFE    0.40f    /* Max half-period phase shift = 0.40 (72 deg = 10880 cnt) */
#define D0_HALF_MIN_SAFE    0.002f   /* Minimum positive forward phase shift */
#define D0_SLEW_STEP_HALF   0.004f   /* Soft-ramp limit per 1 ms tick (0.40 in 100 ms) */

/* Two-Rate scheduling dividers (base fast tick = 1 ms) */
#define KF_SLOW_DIV_MS      10U      /* 100 Hz background Kalman Filter task */
#define UART_LOG_DIV_TICKS  5U       /* 20 Hz UART CSV telemetry (every 50 ms) */

/* Calibrated sensor scaling (validated in Phase 4 troubleshooting report) */
#define V_SCALE_FACTOR      22.531f  /* AMC1311 differential gain -> V2 [V] */
#define I_SENSE_GAIN        0.20f    /* TMCS1100A1 sensitivity = 200 mV/A */

/* Default hardware dead-time matching hrtim.c (Prescaler MUL4, Rising=Falling=204 -> 300 ns).
 * If hrtim.c is reconfigured to Prescaler MUL8, Rising=Falling=204 (150 ns), set 150.0f
 * or adjust live via Live Expressions variable `kf_t_dead_ns`. */
#define HW_DEADTIME_NS_DEF  300.0f
/* USER CODE END PD */

/* Private macro -------------------------------------------------------------*/
/* USER CODE BEGIN PM */

/* USER CODE END PM */

/* Private variables ---------------------------------------------------------*/

COM_InitTypeDef BspCOMInit;

/* USER CODE BEGIN PV */
/* --- [1. ADC Sensing Variables (Live Expressions)] --- */
uint32_t raw_PA0    = 0U;      /* ADC1 differential raw (0..4095) */
uint32_t raw_PA4    = 0U;      /* ADC2 single-ended raw (0..4095) */
float    volt_PA0   = 0.0f;    /* AMC1311 diff voltage [V] */
float    volt_PA4   = 0.0f;    /* TMCS1100 single-ended voltage [V] */
float    V_out_inst = 0.0f;    /* Instantaneous V2 [V] */
float    I_out_inst = 0.0f;    /* Instantaneous I2 [A] */
float    V_out      = 0.0f;    /* Filtered output voltage V2 [V] */
float    I_out      = 0.0f;    /* Filtered output current I2 [A] */
float    P_out      = 0.0f;    /* Real-time output power V2 * I2 [W] */

/* --- [2. Closed-Loop Voltage PI & Phase-Shift Control (SPEC.md Half-Period D0 Convention)] --- */
/* v_pi_enable = 1: Closed-loop V2_ref tracking via D0_half (recommended for Self-Calibration)
 * v_pi_enable = 0: Manual open-loop D0_target_half test (for oscilloscope dead-time probing) */
uint8_t  v_pi_enable    = 1U;
float    V1_nominal     = 24.0f;   /* Known primary DC bus voltage [V] (Live-editable) */
float    V2_ref         = 24.0f;   /* Target output voltage [V] (swept 20->24->28 V in Self-Cal) */
float    V_err          = 0.0f;    /* Voltage tracking error (V2_ref - V_out) [V] */
float    Kp_v           = 0.015f;  /* Voltage PI proportional gain [p.u. / V] */
float    Ki_v           = 0.80f;   /* Voltage PI integral gain [p.u. / (V*s)] */
float    v_pi_integral  = 0.08f;   /* Voltage PI integrator state (half-period D0) */

float    D1             = 0.0f;    /* Primary internal shift = 0 (SPS mode for Lk/Rs estimation) */
float    D2             = 0.0f;    /* Secondary internal shift = 0 (SPS mode) */
float    D0_target_half = 0.08f;   /* Commanded half-period external phase shift [0..0.40] */
float    D0_applied     = 0.08f;   /* Soft-ramped half-period external phase shift [0..0.40] */

/* --- [3. Online Kalman Filter & Dead-Time Compensation Live Controls] --- */
uint8_t  kf_enable        = 1U;    /* 1: Run 100 Hz background parameter estimator */
uint8_t  kf_mode          = (uint8_t)KF_MODE_EKF_MH_DTCOMP; /* 0=FHA_NoDT,1=FHA_DT,2=EKF_NoDT,3=EKF_DT */
uint8_t  kf_n_harmonics   = 3U;    /* 3 -> m={1,3,5} (SPEC Stage 2); 5 -> m={1,3,5,7,9} */
float    kf_t_dead_ns     = HW_DEADTIME_NS_DEF; /* Hardware dead-time [ns] (300ns hrtim.c or 150ns) */
float    kf_t_hw_skew_ns  = 0.0f;  /* Phase 4 oscilloscope-calibrated driver/MOSFET skew [ns] */
float    kf_coss_pf       = 190.0f;/* Per-MOSFET Coss [pF] (IRFB3806PBF: 190 pF) */

/* Phase 4 Initial-Guess Convergence Demo Controls (Live Expressions):
 * Set kf_lk0_uH (e.g. 4.0 or 9.0) & kf_rs0_ohm (e.g. 0.05 or 1.0), then write kf_autocal_start = 1! */
float    kf_lk0_uH        = 4.0f;  /* Initial guess for Lk on reset/auto-cal [uH] */
float    kf_rs0_ohm       = 0.05f; /* Initial guess for Rs on reset/auto-cal [Ohm] */
uint8_t  kf_reset_cmd     = 0U;    /* Write 1 in Live Exp to reset estimator to (kf_lk0_uH, kf_rs0_ohm) */
uint8_t  kf_autocal_start = 0U;    /* Write 1 (or press USER PB) to reset & run 20->24->28V sweep */
uint8_t  kf_autocal_stop  = 0U;    /* Write 1 to abort auto-calibration sweep */
uint8_t  uart_log_enable  = 1U;    /* 1: Stream 20 Hz CSV telemetry on COM1 (115200 bps) */

/* --- [4. Online Estimation Outputs (Live Expressions Monitoring)] --- */
float    Lk_est_uH        = 6.165f;/* Online estimated total series inductance [uH] */
float    Rs_est_ohm       = 0.30f; /* Online estimated equivalent series resistance [Ohm] */
float    B_est_S          = 0.0f;  /* Admittance susceptance B [S] */
float    G_est_S          = 0.0f;  /* Admittance conductance G [S] */
float    D_eff_est        = 0.0f;  /* Dead-time-compensated effective phase shift [p.u.] */
float    kf_innov_A       = 0.0f;  /* Latest innovation (I2_meas - h(x)) [A] */
uint8_t  kf_settled       = 0U;    /* 1: Settling Gate & min-load guard active */
uint8_t  kf_dt_mode       = 0U;    /* 0=DualZVS, 1=BuckHard, 2=BuckZC, 3=BoostHard, 4=PolRev */
uint8_t  cal_state_mon    = 0U;    /* 0=IDLE, 1=20V, 2=24V, 3=28V, 4=DONE */
uint32_t kf_updates       = 0U;    /* Cumulative gated KF/EKF updates */

/* --- [5. HRTIM Compare Registers (Live Expressions Monitoring)] --- */
uint32_t mcmp1_legA       = TPS_BASE_OFFSET;
uint32_t mcmp2_legB       = TPS_BASE_OFFSET;
uint32_t mcmp3_legC       = TPS_BASE_OFFSET;
uint32_t mcmp4_legD       = TPS_BASE_OFFSET;
uint32_t phase_shift_cnt  = 0U;

/* Internal module contexts */
static DAB_ParamEst_t   g_param_est;
static DAB_SelfCalFSM_t g_selfcal;
static volatile uint8_t g_user_btn_flag = 0U;
static uint32_t         g_fast_tick_cnt = 0U;
static uint32_t         g_slow_tick_cnt = 0U;
/* USER CODE END PV */

/* Private function prototypes -----------------------------------------------*/
void SystemClock_Config(void);
/* USER CODE BEGIN PFP */
static void UART_SendCsvLine(uint32_t t_ms);
static void UART_SendCsvHeader(void);
static void SlowTask_100Hz_Step(uint32_t t_ms);
/* USER CODE END PFP */

/* Private user code ---------------------------------------------------------*/
/* USER CODE BEGIN 0 */

/**
 * @brief Lightweight fixed-point decimal formatter (works with --specs=nano.specs
 *        without requiring -u _printf_float linker bloat).
 */
static int fmt_fixed(char *dst, int cap, float val, int decimals)
{
    if (cap <= 1) {
        return 0;
    }
    int pos = 0;
    if (val < 0.0f) {
        dst[pos++] = '-';
        val = -val;
    }
    int32_t scale = 1;
    for (int i = 0; i < decimals; i++) {
        scale *= 10;
    }
    int32_t scaled = (int32_t)(val * (float)scale + 0.5f);
    int32_t whole  = scaled / scale;
    int32_t frac   = scaled % scale;

    int n = snprintf(dst + pos, (size_t)(cap - pos), "%ld", (long)whole);
    if (n < 0) return pos;
    pos += n;

    if ((decimals > 0) && (pos < cap - 1)) {
        dst[pos++] = '.';
        for (int div = scale / 10; div >= 1 && pos < cap - 1; div /= 10) {
            dst[pos++] = (char)('0' + ((frac / div) % 10));
        }
    }
    dst[pos] = '\0';
    return pos;
}

static void UART_SendStr(const char *s)
{
    size_t len = strlen(s);
    if (len > 0U) {
        (void)HAL_UART_Transmit(&hcom_uart[COM1], (uint8_t *)s, (uint16_t)len, 10U);
    }
}

static void UART_SendCsvHeader(void)
{
    UART_SendStr("t_ms,est_mode,cal_state,V2_ref,V2,I2,D0,D_eff,dt_mode,settled,Lk_uH,Rs_ohm,innov\r\n");
}

static void UART_SendCsvLine(uint32_t t_ms)
{
    char f_vref[16], f_v2[16], f_i2[16], f_d0[16], f_deff[16], f_lk[16], f_rs[16], f_inn[16];
    char line[160];

    fmt_fixed(f_vref, (int)sizeof(f_vref), V2_ref,      2);
    fmt_fixed(f_v2,   (int)sizeof(f_v2),   V_out,       3);
    fmt_fixed(f_i2,   (int)sizeof(f_i2),   I_out,       3);
    fmt_fixed(f_d0,   (int)sizeof(f_d0),   D0_applied,  5);
    fmt_fixed(f_deff, (int)sizeof(f_deff), D_eff_est,   5);
    fmt_fixed(f_lk,   (int)sizeof(f_lk),   Lk_est_uH,   3);
    fmt_fixed(f_rs,   (int)sizeof(f_rs),   Rs_est_ohm,  4);
    fmt_fixed(f_inn,  (int)sizeof(f_inn),  kf_innov_A,  4);

    int len = snprintf(line, sizeof(line), "%lu,%u,%u,%s,%s,%s,%s,%s,%u,%u,%s,%s,%s\r\n",
                       (unsigned long)t_ms,
                       (unsigned)g_param_est.mode,
                       (unsigned)g_selfcal.state,
                       f_vref, f_v2, f_i2, f_d0, f_deff,
                       (unsigned)kf_dt_mode,
                       (unsigned)kf_settled,
                       f_lk, f_rs, f_inn);
    if (len > 0) {
        (void)HAL_UART_Transmit(&hcom_uart[COM1], (uint8_t *)line, (uint16_t)len, 10U);
    }
}

/**
 * @brief NUCLEO-G474RE USER Push-Button EXTI callback (triggers Self-Calibration sweep).
 */
void BSP_PB_Callback(Button_TypeDef Button)
{
    if (Button == BUTTON_USER) {
        g_user_btn_flag = 1U;
    }
}

/**
 * @brief 100 Hz Two-Rate Background Estimation & Self-Calibration Task.
 */
static void SlowTask_100Hz_Step(uint32_t t_ms)
{
    /* Sync Live-Expression runtime configuration parameters */
    if (kf_mode <= (uint8_t)KF_MODE_EKF_MH_DTCOMP) {
        g_param_est.mode = (DAB_EstimatorMode_t)kf_mode;
    }
    if ((kf_n_harmonics >= 1U) && (kf_n_harmonics <= 5U)) {
        g_param_est.n_harmonics = kf_n_harmonics;
    }
    g_param_est.dt_cfg.t_dead_s    = (kf_t_dead_ns >= 0.0f) ? (kf_t_dead_ns * 1.0e-9f) : 0.0f;
    g_param_est.dt_cfg.t_hw_skew_s = kf_t_hw_skew_ns * 1.0e-9f;
    g_param_est.dt_cfg.c_oss_f     = (kf_coss_pf >= 0.0f) ? (kf_coss_pf * 1.0e-12f) : 0.0f;

    /* Handle USER button or Live-Expression start/reset commands */
    if (g_user_btn_flag != 0U) {
        g_user_btn_flag  = 0U;
        kf_autocal_start = 1U;
    }
    if (kf_autocal_stop != 0U) {
        kf_autocal_stop = 0U;
        DAB_SelfCal_Stop(&g_selfcal);
    }
    if (kf_reset_cmd != 0U) {
        kf_reset_cmd = 0U;
        DAB_ParamEst_Reset(&g_param_est, kf_lk0_uH, kf_rs0_ohm);
    }
    if (kf_autocal_start != 0U) {
        kf_autocal_start = 0U;
        v_pi_enable      = 1U;
        D1               = 0.0f;
        D2               = 0.0f;
        DAB_ParamEst_Reset(&g_param_est, kf_lk0_uH, kf_rs0_ohm);
        DAB_SelfCal_Start(&g_selfcal);
        if (uart_log_enable != 0U) {
            UART_SendCsvHeader();
        }
    }

    /* Advance Self-Calibration V_ref auto-sweep FSM (20V -> 24V -> 28V) */
    uint8_t is_idle = (V_out < 0.5f && I_out < 0.05f) ? 1U : 0U;
    if (is_idle == 0U) {
        float v_cmd = V2_ref;
        if (DAB_SelfCal_Step(&g_selfcal, &v_cmd) != 0U) {
            V2_ref = v_cmd;
        }
        if (kf_enable != 0U) {
            DAB_ParamEst_Step(&g_param_est, V1_nominal, V_out, I_out, D0_applied);
        }
    } else {
        g_param_est.gate.is_settled  = 0U;
        g_param_est.gate.settled_cnt = 0U;
    }

    /* Mirror estimator state to Live Expressions globals */
    Lk_est_uH     = g_param_est.lk_est_uH;
    Rs_est_ohm    = g_param_est.rs_est_ohm;
    B_est_S       = g_param_est.b_est_s;
    G_est_S       = g_param_est.g_est_s;
    D_eff_est     = g_param_est.d_eff_last;
    kf_innov_A    = g_param_est.innov_a;
    kf_settled    = g_param_est.gate.is_settled;
    kf_dt_mode    = (uint8_t)g_param_est.dt_mode_last;
    cal_state_mon = (uint8_t)g_selfcal.state;
    kf_updates    = g_param_est.update_count;

    /* 20 Hz CSV UART Telemetry */
    g_slow_tick_cnt++;
    if ((uart_log_enable != 0U) && ((g_slow_tick_cnt % UART_LOG_DIV_TICKS) == 0U)) {
        UART_SendCsvLine(t_ms);
    }
}
/* USER CODE END 0 */

/**
  * @brief  The application entry point.
  * @retval int
  */
int main(void)
{

  /* USER CODE BEGIN 1 */

  /* USER CODE END 1 */

  /* MCU Configuration--------------------------------------------------------*/

  /* Reset of all peripherals, Initializes the Flash interface and the Systick. */
  HAL_Init();

  /* USER CODE BEGIN Init */

  /* USER CODE END Init */

  /* Configure the system clock */
  SystemClock_Config();

  /* USER CODE BEGIN SysInit */

  /* USER CODE END SysInit */

  /* Initialize all configured peripherals */
  MX_GPIO_Init();
  MX_ADC1_Init();
  MX_ADC2_Init();
  MX_HRTIM1_Init();
  /* USER CODE BEGIN 2 */
    /* 1. Hardware ADC1 (differential) & ADC2 (single-ended) calibration */
    HAL_ADCEx_Calibration_Start(&hadc1, ADC_DIFFERENTIAL_ENDED);
    HAL_ADCEx_Calibration_Start(&hadc2, ADC_SINGLE_ENDED);

    /* 2. Initialize Online Parameter Estimator & Self-Calibration FSM */
    DAB_ParamEst_Init(&g_param_est, (DAB_EstimatorMode_t)kf_mode, 6.165f, 0.30f, kf_t_dead_ns * 1.0e-9f);
    g_param_est.n_harmonics      = kf_n_harmonics;
    g_param_est.dt_cfg.c_oss_f   = kf_coss_pf * 1.0e-12f;
    g_param_est.gate.i2_min_a    = 1.0f;   /* SPEC.md Section 6 minimum load guard */
    g_param_est.gate.d0_min_half = 0.03f;  /* Allow compensated Buck light-medium load */
    DAB_SelfCal_Init(&g_selfcal, 120U, 3U); /* 1.2 s dwell per step x 3 cycles (20->24->28 V) */

    /* 3. HRTIM Master & Slave (Timer A~D) 100% half-wave symmetric PWM setup (UNCHANGED safety) */
    hhrtim1.Instance->sMasterRegs.MCR =
        (hhrtim1.Instance->sMasterRegs.MCR & ~(HRTIM_MCR_CK_PSC | HRTIM_MCR_MCEN)) |
        HRTIM_PRESCALERRATIO_MUL32 | HRTIM_MCR_CONT | HRTIM_MCR_PREEN | HRTIM_MCR_MREPU;
    hhrtim1.Instance->sMasterRegs.MPER = HRTIM_PERIOD_CNT;

    /* Initial safe compare counts (SPS: D1=0, D2=0, D0_applied normalized to half-period 27200) */
    mcmp1_legA = TPS_BASE_OFFSET;
    mcmp2_legB = TPS_BASE_OFFSET + (uint32_t)(D1 * (float)HRTIM_PERIOD_CNT + 0.5f);
    mcmp3_legC = TPS_BASE_OFFSET + (uint32_t)(D0_applied * (float)HRTIM_HALF_CNT + 0.5f);
    mcmp4_legD = mcmp3_legC + (uint32_t)(D2 * (float)HRTIM_PERIOD_CNT + 0.5f);

    uint32_t init_cmp1[4] = { mcmp1_legA, mcmp2_legB, mcmp3_legC, mcmp4_legD };

    for (int t = 0; t < 4; t++) {
        hhrtim1.Instance->sTimerxRegs[t].TIMxCR =
            (hhrtim1.Instance->sTimerxRegs[t].TIMxCR & ~(HRTIM_TIMCR_CK_PSC | HRTIM_TIMCR_DELCMP2)) |
            HRTIM_PRESCALERRATIO_MUL32 | HRTIM_TIMCR_CONT |
            HRTIM_TIMCR_PREEN | HRTIM_TIMCR_TRSTU | HRTIM_TIMUPDATETRIGGER_MASTER;

        hhrtim1.Instance->sTimerxRegs[t].PERxR  = HRTIM_SLAVE_PER;
        hhrtim1.Instance->sTimerxRegs[t].RSTxR  = HRTIM_TIMRESETTRIGGER_MASTER_PER;
        hhrtim1.Instance->sTimerxRegs[t].CMP1xR = init_cmp1[t];
        hhrtim1.Instance->sTimerxRegs[t].CMP2xR = init_cmp1[t] + HRTIM_HALF_CNT;
    }

    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_A].SETx1R = HRTIM_OUTPUTSET_TIMCMP1;
    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_A].RSTx1R = HRTIM_OUTPUTRESET_TIMCMP2;

    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_B].SETx1R = HRTIM_OUTPUTSET_TIMCMP2;
    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_B].RSTx1R = HRTIM_OUTPUTRESET_TIMCMP1;

    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_C].SETx1R = HRTIM_OUTPUTSET_TIMCMP1;
    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_C].RSTx1R = HRTIM_OUTPUTRESET_TIMCMP2;

    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_D].SETx1R = HRTIM_OUTPUTSET_TIMCMP2;
    hhrtim1.Instance->sTimerxRegs[HRTIM_TIMERINDEX_TIMER_D].RSTx1R = HRTIM_OUTPUTRESET_TIMCMP1;

    hhrtim1.Instance->sCommonRegs.CR2 |=
        HRTIM_CR2_MSWU | HRTIM_CR2_TASWU | HRTIM_CR2_TBSWU | HRTIM_CR2_TCSWU | HRTIM_CR2_TDSWU;

    /* 4. Enable 8-channel HRTIM outputs and start Master + Slave A~D counters synchronously */
    HAL_HRTIM_WaveformOutputStart(&hhrtim1,
        HRTIM_OUTPUT_TA1 | HRTIM_OUTPUT_TA2 |
        HRTIM_OUTPUT_TB1 | HRTIM_OUTPUT_TB2 |
        HRTIM_OUTPUT_TC1 | HRTIM_OUTPUT_TC2 |
        HRTIM_OUTPUT_TD1 | HRTIM_OUTPUT_TD2);

    HAL_HRTIM_WaveformCounterStart(&hhrtim1,
        HRTIM_TIMERID_MASTER | HRTIM_TIMERID_TIMER_A |
        HRTIM_TIMERID_TIMER_B | HRTIM_TIMERID_TIMER_C |
        HRTIM_TIMERID_TIMER_D);
  /* USER CODE END 2 */

  /* Initialize led */
  BSP_LED_Init(LED_GREEN);

  /* Initialize USER push-button, will be used to trigger an interrupt each time it's pressed.*/
  BSP_PB_Init(BUTTON_USER, BUTTON_MODE_EXTI);

  /* Initialize COM1 port (115200, 8 bits, 1 stop bit, no parity) */
  BspCOMInit.BaudRate   = 115200;
  BspCOMInit.WordLength = COM_WORDLENGTH_8B;
  BspCOMInit.StopBits   = COM_STOPBITS_1;
  BspCOMInit.Parity     = COM_PARITY_NONE;
  BspCOMInit.HwFlowCtl  = COM_HWCONTROL_NONE;
  if (BSP_COM_Init(COM1, &BspCOMInit) != BSP_ERROR_NONE)
  {
    Error_Handler();
  }

  /* Infinite loop */
  /* USER CODE BEGIN WHILE */
  if (uart_log_enable != 0U) {
      UART_SendCsvHeader();
  }
  uint32_t last_tick_ms = HAL_GetTick();

  while (1)
  {
    /* USER CODE END WHILE */

    /* USER CODE BEGIN 3 */
      /* Deterministic 1 kHz (1 ms) fast control pacing */
      uint32_t now_ms = HAL_GetTick();
      if ((now_ms - last_tick_ms) < 1U) {
          continue;
      }
      last_tick_ms = now_ms;

      /* 1. ADC1 (V2 via AMC1311: 640.5 cycles + 16x HW oversampling + EMA LPF) */
      HAL_ADC_Start(&hadc1);
      if (HAL_ADC_PollForConversion(&hadc1, 10) == HAL_OK) {
          raw_PA0    = HAL_ADC_GetValue(&hadc1);
          volt_PA0   = (((float)raw_PA0 - 2048.0f) * 3.3f) / 2048.0f;
          V_out_inst = volt_PA0 * V_SCALE_FACTOR;
          if (V_out_inst < 0.0f) {
              V_out_inst = 0.0f;
          }
          V_out = ((1.0f - ADC_LPF_ALPHA) * V_out) + (ADC_LPF_ALPHA * V_out_inst);
      }

      /* 2. ADC2 (I2 via TMCS1100A1: 640.5 cycles + 16x HW oversampling + EMA LPF) */
      HAL_ADC_Start(&hadc2);
      if (HAL_ADC_PollForConversion(&hadc2, 10) == HAL_OK) {
          raw_PA4    = HAL_ADC_GetValue(&hadc2);
          volt_PA4   = ((float)raw_PA4 * 3.3f) / 4095.0f;
          I_out_inst = volt_PA4 / I_SENSE_GAIN;
          I_out      = ((1.0f - ADC_LPF_ALPHA) * I_out) + (ADC_LPF_ALPHA * I_out_inst);
      }

      P_out = V_out * I_out;

      /* 3. Fast 1 kHz Closed-Loop Voltage PI Controller (D0_half in [0.002, 0.40]) */
      if (v_pi_enable == 0U) {
          V_err         = 0.0f;
          v_pi_integral = D0_target_half;
      } else {
          if (V_out < 0.5f && I_out < 0.05f) {
              /* Safe idle state: power stage unpowered */
              V_err          = 0.0f;
              v_pi_integral  = 0.04f;
              D0_target_half = 0.04f;
              D0_applied     = 0.04f;
          } else {
              V_err = V2_ref - V_out;

              /* Clamping Anti-Windup within safe [D0_HALF_MIN_SAFE, D0_HALF_MAX_SAFE] */
              if (!((D0_target_half >= D0_HALF_MAX_SAFE && V_err > 0.0f) ||
                    (D0_target_half <= D0_HALF_MIN_SAFE && V_err < 0.0f))) {
                  v_pi_integral += (Ki_v * V_err * 0.001f);
              }
              if (v_pi_integral > D0_HALF_MAX_SAFE) v_pi_integral = D0_HALF_MAX_SAFE;
              if (v_pi_integral < D0_HALF_MIN_SAFE) v_pi_integral = D0_HALF_MIN_SAFE;

              D0_target_half = (Kp_v * V_err) + v_pi_integral;
              if (D0_target_half > D0_HALF_MAX_SAFE) D0_target_half = D0_HALF_MAX_SAFE;
              if (D0_target_half < D0_HALF_MIN_SAFE) D0_target_half = D0_HALF_MIN_SAFE;
          }
      }

      /* Soft-start / slew-rate ramp limiter (always active for both PI and manual mode) */
      if (D0_target_half > D0_HALF_MAX_SAFE) D0_target_half = D0_HALF_MAX_SAFE;
      if (D0_target_half < D0_HALF_MIN_SAFE) D0_target_half = D0_HALF_MIN_SAFE;

      if (D0_target_half > D0_applied) {
          D0_applied += D0_SLEW_STEP_HALF;
          if (D0_applied > D0_target_half) D0_applied = D0_target_half;
      } else {
          D0_applied -= D0_SLEW_STEP_HALF;
          if (D0_applied < D0_target_half) D0_applied = D0_target_half;
      }

      /* 4. Safety Clamping & HRTIM Compare Register Update (HALF-PERIOD D0 * 27200) */
      if (D1 < 0.0f)  D1 = 0.0f;
      if (D1 > 0.35f) D1 = 0.35f;
      if (D2 < 0.0f)  D2 = 0.0f;
      if (D2 > 0.35f) D2 = 0.35f;
      if (D0_applied < D0_HALF_MIN_SAFE) D0_applied = D0_HALF_MIN_SAFE;
      if (D0_applied > D0_HALF_MAX_SAFE) D0_applied = D0_HALF_MAX_SAFE;

      int32_t d1_cnt  = (int32_t)(D1 * (float)HRTIM_PERIOD_CNT + 0.5f);
      int32_t d2_cnt  = (int32_t)(D2 * (float)HRTIM_PERIOD_CNT + 0.5f);
      int32_t d0_cnt  = (int32_t)(D0_applied * (float)HRTIM_HALF_CNT + 0.5f);
      phase_shift_cnt = (uint32_t)(d0_cnt >= 0 ? d0_cnt : 0);

      int32_t c1 = (int32_t)TPS_BASE_OFFSET;
      int32_t c2 = (int32_t)TPS_BASE_OFFSET + d1_cnt;
      int32_t c3 = (int32_t)TPS_BASE_OFFSET + d0_cnt;
      int32_t c4 = (int32_t)TPS_BASE_OFFSET + d0_cnt + d2_cnt;

      /* Strict HRTIM minimum/maximum compare bounds [108, 26800] -> CMP2 in [27308, 54000] */
      if (c2 < 108)   c2 = 108;
      if (c2 > 26800) c2 = 26800;
      if (c3 < 108)   c3 = 108;
      if (c3 > 26800) c3 = 26800;
      if (c4 < 108)   c4 = 108;
      if (c4 > 26800) c4 = 26800;

      mcmp1_legA = (uint32_t)c1;
      mcmp2_legB = (uint32_t)c2;
      mcmp3_legC = (uint32_t)c3;
      mcmp4_legD = (uint32_t)c4;

      uint32_t target_cmp1[4] = { mcmp1_legA, mcmp2_legB, mcmp3_legC, mcmp4_legD };
      for (int t = 0; t < 4; t++) {
          uint32_t cmp1_val = target_cmp1[t];
          uint32_t cmp2_val = cmp1_val + HRTIM_HALF_CNT;
          if (hhrtim1.Instance->sTimerxRegs[t].CMP1xR != cmp1_val) {
              hhrtim1.Instance->sTimerxRegs[t].CMP1xR = cmp1_val;
          }
          if (hhrtim1.Instance->sTimerxRegs[t].CMP2xR != cmp2_val) {
              hhrtim1.Instance->sTimerxRegs[t].CMP2xR = cmp2_val;
          }
      }

      /* 5. Two-Rate Slow Background Task (100 Hz = every 10 ms) */
      g_fast_tick_cnt++;
      if ((g_fast_tick_cnt % KF_SLOW_DIV_MS) == 0U) {
          SlowTask_100Hz_Step(now_ms);
      }

      /* Heartbeat LED toggle every 100 ms (fast blink when Self-Cal active) */
      if ((g_fast_tick_cnt % ((g_selfcal.state != CAL_STATE_IDLE && g_selfcal.state != CAL_STATE_DONE) ? 50U : 250U)) == 0U) {
          HAL_GPIO_TogglePin(LED2_GPIO_PORT, LED2_PIN);
      }
  }
  /* USER CODE END 3 */
}

/**
  * @brief System Clock Configuration
  * @retval None
  */
void SystemClock_Config(void)
{
  RCC_OscInitTypeDef RCC_OscInitStruct = {0};
  RCC_ClkInitTypeDef RCC_ClkInitStruct = {0};

  /** Configure the main internal regulator output voltage
  */
  HAL_PWREx_ControlVoltageScaling(PWR_REGULATOR_VOLTAGE_SCALE1_BOOST);

  /** Initializes the RCC Oscillators according to the specified parameters
  * in the RCC_OscInitTypeDef structure.
  */
  RCC_OscInitStruct.OscillatorType = RCC_OSCILLATORTYPE_HSI;
  RCC_OscInitStruct.HSIState = RCC_HSI_ON;
  RCC_OscInitStruct.HSICalibrationValue = RCC_HSICALIBRATION_DEFAULT;
  RCC_OscInitStruct.PLL.PLLState = RCC_PLL_ON;
  RCC_OscInitStruct.PLL.PLLSource = RCC_PLLSOURCE_HSI;
  RCC_OscInitStruct.PLL.PLLM = RCC_PLLM_DIV4;
  RCC_OscInitStruct.PLL.PLLN = 85;
  RCC_OscInitStruct.PLL.PLLP = RCC_PLLP_DIV2;
  RCC_OscInitStruct.PLL.PLLQ = RCC_PLLQ_DIV2;
  RCC_OscInitStruct.PLL.PLLR = RCC_PLLR_DIV2;
  if (HAL_RCC_OscConfig(&RCC_OscInitStruct) != HAL_OK)
  {
    Error_Handler();
  }

  /** Initializes the CPU, AHB and APB buses clocks
  */
  RCC_ClkInitStruct.ClockType = RCC_CLOCKTYPE_HCLK|RCC_CLOCKTYPE_SYSCLK
                              |RCC_CLOCKTYPE_PCLK1|RCC_CLOCKTYPE_PCLK2;
  RCC_ClkInitStruct.SYSCLKSource = RCC_SYSCLKSOURCE_PLLCLK;
  RCC_ClkInitStruct.AHBCLKDivider = RCC_SYSCLK_DIV1;
  RCC_ClkInitStruct.APB1CLKDivider = RCC_HCLK_DIV1;
  RCC_ClkInitStruct.APB2CLKDivider = RCC_HCLK_DIV1;

  if (HAL_RCC_ClockConfig(&RCC_ClkInitStruct, FLASH_LATENCY_4) != HAL_OK)
  {
    Error_Handler();
  }
}

/* USER CODE BEGIN 4 */

/* USER CODE END 4 */

/**
  * @brief  This function is executed in case of error occurrence.
  * @retval None
  */
void Error_Handler(void)
{
  /* USER CODE BEGIN Error_Handler_Debug */
  __disable_irq();
  while (1)
  {
  }
  /* USER CODE END Error_Handler_Debug */
}
#ifdef USE_FULL_ASSERT
/**
  * @brief  Reports the name of the source file and the source line number
  *         where the assert_param error has occurred.
  * @param  file: pointer to the source file name
  * @param  line: assert_param error line source number
  * @retval None
  */
void assert_failed(uint8_t *file, uint32_t line)
{
  /* USER CODE BEGIN 6 */
  (void)file;
  (void)line;
  /* USER CODE END 6 */
}
#endif /* USE_FULL_ASSERT */
