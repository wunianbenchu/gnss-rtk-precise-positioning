#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * ndmodel.c —— 非差（单站）观测模型构建模块实现
 * ----------------------------------------------------------------------------
 * 处理流程（逐卫星）:
 *   1. 取 L1/L2 双频伪距与载波观测，载波由周换算为米
 *   2. gc_satpos 解算卫星位置与钟差（含传播时间迭代）
 *   3. 几何距离 + Sagnac 地球自转改正，并求视线单位向量
 *   4. 高度角/方位角 → 对流层(Saastamoinen)与电离层(Klobuchar)延迟
 *   5. 接收机/卫星天线相位中心改正(PCO+PCV)
 *   6. 组观测值: 伪距扣电离层、载波加电离层；再扣卫星钟差与对流层，
 *      与几何距离相减得到非差残差
 * 语言标准：纯 C
 * ========================================================================== */
#include "ndmodel.h"

#include <string.h>
#include <math.h>
#include <stdio.h>

/* --------------------- 卫星天线相位中心查询缓存 --------------------------- */
/* atx_get_sat_at 需在天线库(约 800 条记录)中顺序查找，若逐历元逐星调用将
 * 成为性能瓶颈。同一颗卫星的天线有效期一般以天计，故按 PRN 缓存 1 小时，
 * 到期后重新查询，兼顾效率与天线更换的正确性。                              */
#define SATCACHE_SPAN   3600.0        /* 缓存有效期 (s) */

static AtxAntenna s_ant_sat[RTK_MAX_SAT + 1];
static int        s_ant_sat_ok[RTK_MAX_SAT + 1];
static int        s_ant_sat_hit[RTK_MAX_SAT + 1];
static double     s_ant_sat_t[RTK_MAX_SAT + 1];

void nd_reset_sat_ant_cache(void)
{
    memset(s_ant_sat_ok, 0, sizeof(s_ant_sat_ok));
    memset(s_ant_sat_hit, 0, sizeof(s_ant_sat_hit));
    memset(s_ant_sat_t, 0, sizeof(s_ant_sat_t));
}

/* 查询卫星天线(带缓存)：返回 1 找到，0 未找到 */
static int get_sat_antenna(const AtxData* atx, int prn, double sow,
                           const ObsEpoch* ep, AtxAntenna* out)
{
    char code[8];
    int idx;

    if (!atx || prn < 0 || prn > RTK_MAX_SAT) return 0;
    idx = prn;

    if (s_ant_sat_hit[idx] && fabs(sow - s_ant_sat_t[idx]) <= SATCACHE_SPAN)
    {
        if (s_ant_sat_ok[idx] && out) *out = s_ant_sat[idx];
        return s_ant_sat_ok[idx];
    }

    s_ant_sat_hit[idx] = 1;
    s_ant_sat_t[idx]   = sow;
    sprintf(code, "G%02d", prn);
    s_ant_sat_ok[idx] = atx_get_sat_at(atx, code,
                                      ep->year, ep->month, ep->day,
                                      ep->hour, ep->minute, ep->second,
                                      &s_ant_sat[idx]);
    if (s_ant_sat_ok[idx] && out) *out = s_ant_sat[idx];
    return s_ant_sat_ok[idx];
}

/* ======================== 单站单历元非差模型构建 ========================== */
int nd_process_station(const NavData* nav, const AtxData* atx,
                       const ObsEpoch* ep,
                       const double xyz[3], const double llh[3],
                       const AtxAntenna* ant_rcv,
                       SatRes sr[RTK_MAX_SAT])
{
    int i, n = 0;
    double t_rx;

    if (!nav || !ep || !xyz || !llh || !sr) return 0;

    t_rx = rnx_nav_ymd2sow(ep->year, ep->month, ep->day,
                           ep->hour, ep->minute, ep->second);

    for (i = 0; i < ep->sat_num && n < RTK_MAX_SAT; i++)
    {
        const SatData* sd = &ep->sat[i];
        SatRes* S;
        double xs[3], dts, d[3], rho0, sag;
        double iono2, anti1, anti2;
        double Oc1, Oc2, Ol1, Ol2;
        AtxAntenna ant_sat;
        int sat_ok;
        int k;

        if (sd->sys != 'G') continue;                              /* 仅 GPS */
        if (sd->freq[0].C <= 0.0 || sd->freq[1].C <= 0.0) continue; /* 需双频伪距 */
        if (sd->freq[0].L <= 0.0 || sd->freq[1].L <= 0.0) continue; /* 需双频载波 */
        if (sd->prn < 1 || sd->prn > RTK_MAX_SAT) continue;

        S = &sr[n];
        memset(S, 0, sizeof(*S));
        S->prn = sd->prn;
        S->C1  = sd->freq[0].C;
        S->C2  = sd->freq[1].C;
        S->L1  = sd->freq[0].L * GC_LAM1;
        S->L2  = sd->freq[1].L * GC_LAM2;

        /* ---- 卫星位置与钟差 ---- */
        if (!gc_satpos(nav, S->prn, t_rx, S->C1, xyz, xs, &dts)) continue;
        for (k = 0; k < 3; k++) S->xs[k] = xs[k];
        S->dts = dts;

        /* ---- 几何距离与视线向量（含 Sagnac 改正） ---- */
        for (k = 0; k < 3; k++) d[k] = xs[k] - xyz[k];
        rho0 = gc_norm3(d);
        if (!(rho0 > 1.0e6)) continue;
        for (k = 0; k < 3; k++) S->e[k] = d[k] / rho0;
        sag   = GC_WE / GC_C * (xs[0] * xyz[1] - xs[1] * xyz[0]);
        S->rho = rho0 + sag;

        /* ---- 高度角/方位角 ---- */
        gc_azel(llh, xyz, xs, &S->el, &S->az);

        /* ---- 对流层与电离层 ---- */
        S->trop = gc_trop_saas(llh, S->el);
        S->iono = gc_iono_klob(nav, t_rx, llh, S->el, S->az);

        /* ---- 天线相位中心改正 ---- */
        sat_ok = get_sat_antenna(atx, S->prn, t_rx, ep, &ant_sat);
        anti1 = gc_ant_corr(ant_rcv, sat_ok ? &ant_sat : NULL,
                            S->el, S->az, S->e, xs, '1');
        anti2 = gc_ant_corr(ant_rcv, sat_ok ? &ant_sat : NULL,
                            S->el, S->az, S->e, xs, '2');

        /* ---- 组观测值并求非差残差 ---- */
        iono2 = S->iono * (GC_F1 * GC_F1) / (GC_F2 * GC_F2);   /* L2 电离层 */

        Oc1 = S->C1 + GC_C * dts - S->trop - S->iono;
        Oc2 = S->C2 + GC_C * dts - S->trop - iono2;
        Ol1 = S->L1 + GC_C * dts - S->trop + S->iono;
        Ol2 = S->L2 + GC_C * dts - S->trop + iono2;

        S->resC1 = (Oc1 + anti1) - S->rho;
        S->resC2 = (Oc2 + anti2) - S->rho;
        S->resL1 = (Ol1 + anti1) - S->rho;
        S->resL2 = (Ol2 + anti2) - S->rho;
        n++;
    }
    return n;
}
