#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * kalman.c —— 卡尔曼滤波参数估计模块实现
 * ----------------------------------------------------------------------------
 * 关键设计说明:
 *
 * [1] 参数索引与槽位
 *     状态数组按"全局参数索引"组织(X[0..66])。每颗卫星按 PRN 注册一个
 *     模糊度槽 s(0..31)，对应参数索引 3+2s (L1)、3+2s+1 (L2)。历元更新时
 *     只处理"本历元有效"的参数子集(位置 3 个 + 本历元非参考星模糊度 2m 个)，
 *     用 ix[] 记录子状态到全局索引的映射，实现"按索引抽取—滤波—回写"。
 *
 * [2] 参考星切换的模糊度变换(长时段 RTK 的关键问题)
 *     双差模糊度的定义依赖参考星: N_k = b_k - b_ref。若参考星由 r1 切到 r2，
 *     则新状态 N'_k = N_k - N_r2，即"所有模糊度减去 r2 的槽值"。由于 r2 在
 *     切换前是普通非参考星，其槽值正是 b_r2 - b_r1，故该变换严格成立:
 *         X'_i = X_i - X_r2                       (i 为全部模糊度参数)
 *         P' = T·P·T^T,  T = diag(I3, I - 1·e_r2^T)
 *     变换后 r2 的槽值恒为 0(参考星无待估模糊度)，与观测方程中不含其
 *     模糊度参数的事实一致。这样在一个整天的观测弧段内，无需在每次参考星
 *     切换时丢弃全部模糊度信息。
 *
 * [3] 滤波更新采用 Joseph 形式 P = (I-KH)P(I-KH)^T + K·R·K^T，
 *     在长时间递推下保持协方差矩阵的对称正定性。
 * 语言标准：纯 C
 * ========================================================================== */
#include "kalman.h"

#include <string.h>
#include <math.h>

/* ============================== 状态存储 ================================== */
static double g_X[RTK_MAX_STATE];                        /* 状态估值      */
static double g_P[RTK_MAX_STATE][RTK_MAX_STATE];         /* 参数协方差    */
static int    g_slot[RTK_MAX_SAT + 1];                   /* PRN → 槽号    */
static int    g_valid[RTK_MAX_SAT + 1];                  /* PRN 模糊度有效 */
static int    g_nslot;                                   /* 已注册槽数    */
static int    g_first;                                   /* 首历元标志    */
static int    g_fix_pos;                                 /* 检核模式: 固定位置 */

/* ============================== 滤波工作区 ================================ */
static double W_Xs[RTK_MAX_STATE];                       /* 抽取的子状态  */
static double W_Ps[RTK_MAX_STATE][RTK_MAX_STATE];        /* 抽取的子协方差 */
static double W_HX[RTK_MAX_OBS];                         /* H·x           */
static double W_V[RTK_MAX_OBS];                          /* 验前/验后残差 */
static double W_HP[RTK_MAX_OBS][RTK_MAX_STATE];          /* H·Ps          */
static double W_S[RTK_MAX_OBS][RTK_MAX_OBS];             /* S = H·P·H^T+R */
static double W_SI[RTK_MAX_OBS][RTK_MAX_OBS];            /* S^-1          */
static double W_PHt[RTK_MAX_STATE][RTK_MAX_OBS];         /* Ps·H^T        */
static double W_K[RTK_MAX_STATE][RTK_MAX_OBS];           /* 卡尔曼增益    */
static double W_IKH[RTK_MAX_STATE][RTK_MAX_STATE];       /* I - K·H       */
static double W_T1[RTK_MAX_STATE][RTK_MAX_STATE];        /* (I-KH)·Ps     */
static double W_T2[RTK_MAX_STATE][RTK_MAX_OBS];          /* K·R           */
static double W_TMP[RTK_MAX_STATE][RTK_MAX_STATE];       /* 临时矩阵      */
static double W_RES[RTK_MAX_OBS];                        /* 验后残差      */
static double W_INN[RTK_MAX_OBS];                        /* 验前残差      */

/* ============================== 内部工具 ================================== */
static int kal_register(int prn)
{
    if (prn < 1 || prn > RTK_MAX_SAT) return -1;
    if (g_slot[prn] >= 0) return g_slot[prn];
    if (g_nslot >= RTK_MAX_SAT) return -1;
    g_slot[prn] = g_nslot;
    return g_nslot++;
}

/* 给指定槽赋模糊度初值并重置其协方差行/列 */
static void amb_set(int slot, double n1, double n2)
{
    int i, f;
    if (slot < 0) return;
    for (f = 0; f < 2; f++)
    {
        int p = 3 + 2 * slot + f;
        g_X[p] = (f == 0) ? n1 : n2;
        for (i = 0; i < RTK_MAX_STATE; i++)
        {
            g_P[p][i] = 0.0;
            g_P[i][p] = 0.0;
        }
        g_P[p][p] = KAL_AMB_PRIOR_VAR;
    }
}

/* 判断 PRN 是否在周跳列表中 */
static int in_list(const int* list, int n, int prn)
{
    int i;
    if (!list) return 0;
    for (i = 0; i < n; i++)
        if (list[i] == prn) return 1;
    return 0;
}

/* 由当前载波观测与位置估值初始化第 o 颗非参考星的双差模糊度
 * 说明: N = (双差载波 - 位置项) / λ，即用当前精度较高的位置估值反算模糊度，
 *       较"用双差伪距反算"可显著降低初值噪声(伪距双差噪声约 0.5 m，
 *       而收敛后的位置精度为厘米级)。重置后该卫星载波方程与本历元观测自洽，
 *       位置由其余卫星与伪距观测继续约束。                                */
static void amb_init_from_phase(const DdObs* dm, int o)
{
    int slot = g_slot[dm->prn[o]];
    int r1 = 2 * dm->m + o;
    int r2 = 3 * dm->m + o;
    double pred, n1, n2;

    if (slot < 0) return;

    pred = dm->H[r1][0] * g_X[0] + dm->H[r1][1] * g_X[1]
         + dm->H[r1][2] * g_X[2];

    n1 = (dm->z[r1] - pred) / GC_LAM1;
    n2 = (dm->z[r2] - pred) / GC_LAM2;
    amb_set(slot, n1, n2);
}

/* 参数索引 i 所属频点的参考星参数索引(L1→pL1, L2→pL2)；非模糊度参数返回 -1 */
static int ref_param_of(int i, int pL1, int pL2)
{
    if (i < 3) return -1;
    return (((i - 3) % 2) == 0) ? pL1 : pL2;
}

/* 参考星切换时对模糊度状态做线性变换(见文件头 [2])
 * 变换: 对 L1、L2 两类模糊度分别执行 N_k <- N_k - N_ref(同频点)，
 *       即 T 的行为 row_i = e_i - e_{ref(i)}，P' = T·P·T^T。            */
static void amb_ref_transform(int prn_new)
{
    int s = g_slot[prn_new];
    int i, j;
    int pL1, pL2;
    const int NS = RTK_MAX_STATE;

    if (s < 0) return;
    pL1 = 3 + 2 * s;
    pL2 = pL1 + 1;

    /* ---- 状态: 按频点分别减去参考星槽值（位置参数不变） ---- */
    for (i = 3; i < NS; i++)
    {
        int p = ((i - 3) % 2 == 0) ? pL1 : pL2;
        g_X[i] -= g_X[p];
    }

    /* ---- 协方差: P' = T·P·T^T ---- */
    for (i = 0; i < NS; i++)
    {
        int pi = ref_param_of(i, pL1, pL2);
        for (j = 0; j < NS; j++)
        {
            int pj = ref_param_of(j, pL1, pL2);
            double v = g_P[i][j];
            if (pi >= 0)            v -= g_P[pi][j];
            if (pj >= 0)            v -= g_P[i][pj];
            if (pi >= 0 && pj >= 0) v += g_P[pi][pj];
            W_TMP[i][j] = v;
        }
    }
    for (i = 0; i < NS; i++)
        for (j = 0; j < NS; j++)
            g_P[i][j] = W_TMP[i][j];

    /* ---- 参考星槽固定为 0（参考星无待估模糊度） ---- */
    for (i = 0; i < NS; i++)
    {
        g_P[pL1][i] = 0.0; g_P[i][pL1] = 0.0;
        g_P[pL2][i] = 0.0; g_P[i][pL2] = 0.0;
    }
    g_X[pL1] = 0.0;
    g_X[pL2] = 0.0;
}

/* ================================ 初始化 ================================== */
void kal_init(double pos_sigma)
{
    int i, j;

    for (i = 0; i < RTK_MAX_STATE; i++)
    {
        g_X[i] = 0.0;
        for (j = 0; j < RTK_MAX_STATE; j++) g_P[i][j] = 0.0;
    }

    for (i = 0; i < 3; i++) g_P[i][i] = pos_sigma * pos_sigma;

    for (i = 0; i <= RTK_MAX_SAT; i++)
    {
        g_slot[i]  = -1;
        g_valid[i] = 0;
    }
    g_nslot = 0;
    g_first = 1;
}

/* ============================== 时间预测 ================================== */
void kal_predict(double dt)
{
    double q;

    /* 静态接收机: F = I；按历元跨度叠加位置过程噪声(默认采样率 30 s) */
    q = KAL_POS_PROC_VAR;
    if (dt > 0.0) q *= (dt / 30.0);
    if (q <= 0.0) q = KAL_POS_PROC_VAR;

    if (g_fix_pos) return;          /* 检核模式: 位置固定, 不加过程噪声 */

    g_P[0][0] += q;
    g_P[1][1] += q;
    g_P[2][2] += q;
}

/* 检核模式: 固定位置参数(把位置行列协方差置零, 使其不参与滤波修正)
 * 仅用于"以真值为线性化点、检核观测模型一致性"的调试, 正式运行不调用 */
void kal_fix_position(int on)
{
    int i;

    g_fix_pos = on ? 1 : 0;
    if (!g_fix_pos) return;

    for (i = 0; i < RTK_MAX_STATE; i++)
    {
        g_P[0][i] = 0.0; g_P[i][0] = 0.0;
        g_P[1][i] = 0.0; g_P[i][1] = 0.0;
        g_P[2][i] = 0.0; g_P[i][2] = 0.0;
    }
}

/* ========================= 历元模糊度状态维护 ============================= */
void kal_amb_maint(const DdObs* dm, int ref_slip, int ref_changed,
                   const int* slip_prn, int nslip)
{
    int o, f, i;
    int rs, reset_all;

    if (!dm || dm->m < 1) return;

    rs = kal_register(dm->ref_prn);
    if (rs < 0) return;

    /* 需要整体重建的条件：首历元 / 参考星周跳 /
     * 参考星发生变化但其模糊度状态无效(无法做线性变换) */
    reset_all = g_first || ref_slip || (ref_changed && !g_valid[dm->ref_prn]);

    if (reset_all)
    {
        /* ---- 全部模糊度参数重置为"仅含先验"状态 ---- */
        for (i = 3; i < RTK_MAX_STATE; i++)
        {
            int j;
            g_X[i] = 0.0;
            for (j = 0; j < RTK_MAX_STATE; j++)
            {
                g_P[i][j] = 0.0;
                g_P[j][i] = 0.0;
            }
            g_P[i][i] = KAL_AMB_PRIOR_VAR;
        }
        for (i = 0; i <= RTK_MAX_SAT; i++) g_valid[i] = 0;
    }
    else if (ref_changed)
    {
        /* ---- 参考星切换: 模糊度状态线性变换 ---- */
        amb_ref_transform(dm->ref_prn);
    }

    /* ---- 参考星槽：固定为 0，方差为 0 ---- */
    for (f = 0; f < 2; f++)
    {
        int p = 3 + 2 * rs + f;
        g_X[p] = 0.0;
        for (i = 0; i < RTK_MAX_STATE; i++)
        {
            g_P[p][i] = 0.0;
            g_P[i][p] = 0.0;
        }
    }
    g_valid[dm->ref_prn] = 1;

    /* ---- 非参考星：新弧段/周跳的卫星按本历元载波观测赋浮点初值 ---- */
    for (o = 0; o < dm->m; o++)
    {
        int prn = dm->prn[o];
        int s   = kal_register(prn);
        int slip = in_list(slip_prn, nslip, prn);

        if (s < 0) continue;

        if (!g_valid[prn] || slip)
        {
            /* 浮点初值: 由双差载波观测与当前位置估值反算(见 amb_init_from_phase) */
            amb_init_from_phase(dm, o);
            g_valid[prn] = 1;
        }
    }

    g_first = 0;
}

/* ============================ 相位粗差/周跳兜底 =========================== */
int kal_screen_phase(const DdObs* dm)
{
    int o, nreset = 0;

    if (!dm || dm->m < 1) return 0;

    for (o = 0; o < dm->m; o++)
    {
        int prn  = dm->prn[o];
        int slot = g_slot[prn];
        int r1   = 2 * dm->m + o;      /* L1 载波行 */
        int r2   = 3 * dm->m + o;      /* L2 载波行 */
        double pred_pos, vL1, vL2;

        if (slot < 0) continue;

        /* 由位置参数与模糊度构成的载波预测量（抑制粗差时只信位置与模糊度） */
        pred_pos = dm->H[r1][0] * g_X[0] + dm->H[r1][1] * g_X[1]
                 + dm->H[r1][2] * g_X[2];

        vL1 = dm->z[r1] - (pred_pos + GC_LAM1 * g_X[3 + 2 * slot]);
        vL2 = dm->z[r2] - (pred_pos + GC_LAM2 * g_X[4 + 2 * slot]);

        if (fabs(vL1) > KAL_PHASE_SCREEN || fabs(vL2) > KAL_PHASE_SCREEN)
        {
            double n1 = (dm->z[r1] - dm->z[o]) / GC_LAM1;
            double n2 = (dm->z[r2] - dm->z[dm->m + o]) / GC_LAM2;
            amb_set(slot, n1, n2);
            g_valid[prn] = 1;
            nreset++;
        }
    }
    return nreset;
}

/* ============================== 量测更新 ================================== */
int kal_update(const DdObs* dm)
{
    int ix[RTK_MAX_STATE];
    int ns, nz, i, j, k, o;

    if (!dm || dm->m < 1) return 0;
    ns = dm->npar;
    nz = dm->nz;
    if (ns < 3 || nz < 1 || ns > RTK_MAX_STATE || nz > RTK_MAX_OBS) return 0;

    /* ---- 1. 参数索引映射 ---- */
    ix[0] = 0; ix[1] = 1; ix[2] = 2;
    for (o = 0; o < dm->m; o++)
    {
        int s = g_slot[dm->prn[o]];
        if (s < 0) return 0;
        ix[3 + 2 * o]     = 3 + 2 * s;
        ix[3 + 2 * o + 1] = 4 + 2 * s;
    }

    /* ---- 2. 抽取子状态与子协方差 ---- */
    for (i = 0; i < ns; i++) W_Xs[i] = g_X[ix[i]];
    for (i = 0; i < ns; i++)
        for (j = 0; j < ns; j++)
            W_Ps[i][j] = g_P[ix[i]][ix[j]];

    /* ---- 3. 验前残差 v = z - H·x ---- */
    for (i = 0; i < nz; i++)
    {
        double hx = 0.0;
        for (j = 0; j < ns; j++) hx += dm->H[i][j] * W_Xs[j];
        W_HX[i] = hx;
        W_V[i]  = dm->z[i] - hx;
        W_INN[i] = W_V[i];
    }

    /* ---- 4. 验前残差协方差 S = H·Ps·H^T + R ---- */
    for (i = 0; i < nz; i++)
        for (k = 0; k < ns; k++)
        {
            double s = 0.0;
            for (j = 0; j < ns; j++) s += dm->H[i][j] * W_Ps[j][k];
            W_HP[i][k] = s;
        }
    for (i = 0; i < nz; i++)
        for (j = 0; j < nz; j++)
        {
            double s = 0.0;
            for (k = 0; k < ns; k++) s += W_HP[i][k] * dm->H[j][k];
            W_S[i][j] = s + dm->R[i][j];
        }

    if (!gc_mat_inv(nz, W_S, W_SI)) return 0;

    /* ---- 5. 卡尔曼增益 K = Ps·H^T·S^-1 ---- */
    for (i = 0; i < ns; i++)
        for (j = 0; j < nz; j++)
        {
            double s = 0.0;
            for (k = 0; k < ns; k++) s += W_Ps[i][k] * dm->H[j][k];
            W_PHt[i][j] = s;
        }
    for (i = 0; i < ns; i++)
        for (j = 0; j < nz; j++)
        {
            double s = 0.0;
            for (k = 0; k < nz; k++) s += W_PHt[i][k] * W_SI[k][j];
            W_K[i][j] = s;
        }

    /* ---- 6. 状态修正 x = x + K·v ---- */
    for (i = 0; i < ns; i++)
    {
        double dx = 0.0;
        for (j = 0; j < nz; j++) dx += W_K[i][j] * W_V[j];
        W_Xs[i] += dx;
    }

    /* ---- 7. Joseph 形式协方差更新 ---- */
    for (i = 0; i < ns; i++)
        for (j = 0; j < ns; j++)
        {
            double v = (i == j) ? 1.0 : 0.0;
            for (k = 0; k < nz; k++) v -= W_K[i][k] * dm->H[k][j];
            W_IKH[i][j] = v;
        }
    for (i = 0; i < ns; i++)
        for (j = 0; j < ns; j++)
        {
            double s = 0.0;
            for (k = 0; k < ns; k++) s += W_IKH[i][k] * W_Ps[k][j];
            W_T1[i][j] = s;
        }
    for (i = 0; i < ns; i++)
        for (j = 0; j < ns; j++)
        {
            double s = 0.0;
            for (k = 0; k < ns; k++) s += W_T1[i][k] * W_IKH[j][k];
            W_Ps[i][j] = s;
        }
    for (i = 0; i < ns; i++)
        for (j = 0; j < nz; j++)
        {
            double s = 0.0;
            for (k = 0; k < nz; k++) s += W_K[i][k] * dm->R[k][j];
            W_T2[i][j] = s;
        }
    for (i = 0; i < ns; i++)
        for (j = 0; j < ns; j++)
        {
            double s = 0.0;
            for (k = 0; k < nz; k++) s += W_T2[i][k] * W_K[j][k];
            W_Ps[i][j] += s;
        }

    /* ---- 8. 按索引回写状态与协方差 ---- */
    for (i = 0; i < ns; i++)
    {
        g_X[ix[i]] = W_Xs[i];
        for (j = 0; j < ns; j++) g_P[ix[i]][ix[j]] = W_Ps[i][j];
    }

    /* ---- 9. 验后残差 v = z - H·x^+ ---- */
    for (i = 0; i < nz; i++)
    {
        double hx = 0.0;
        for (j = 0; j < ns; j++) hx += dm->H[i][j] * W_Xs[j];
        W_RES[i] = dm->z[i] - hx;
    }
    return 1;
}

/* ================================ 查询接口 ================================ */
double kal_state(int i)
{
    if (i < 0 || i >= RTK_MAX_STATE) return 0.0;
    return g_X[i];
}

double kal_var(int i)
{
    if (i < 0 || i >= RTK_MAX_STATE) return 0.0;
    return g_P[i][i];
}

double kal_resid(int i)
{
    if (i < 0 || i >= RTK_MAX_OBS) return 0.0;
    return W_RES[i];
}

double kal_innov(int i)
{
    if (i < 0 || i >= RTK_MAX_OBS) return 0.0;
    return W_INN[i];
}

void kal_invalidate_prn(int prn)
{
    if (prn < 0 || prn > RTK_MAX_SAT) return;
    g_valid[prn] = 0;
}

int kal_amb_valid(int prn)
{
    if (prn < 1 || prn > RTK_MAX_SAT) return 0;
    return g_valid[prn];
}

int kal_slot_of(int prn)
{
    if (prn < 1 || prn > RTK_MAX_SAT) return -1;
    return g_slot[prn];
}
