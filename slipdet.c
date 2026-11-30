#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * slipdet.c —— 周跳探测模块实现
 * ----------------------------------------------------------------------------
 * 双频组合定义（单位均为 m，载波已乘波长）:
 *   几何无关组合:  GF = L1 - L2                 (仅含电离层与模糊度差)
 *   Melbourne-Wübbena:
 *      MW = λ_wl·(N1 - N2) + ε
 *         = (f1·L1 - f2·L2)/(f1 - f2) - (f1·P1 + f2·P2)/(f1 + f2)
 *   其中 λ_wl = c/(f1 - f2) = 0.8620 m
 *
 * 判定准则(任一满足即判为周跳/新弧段):
 *   [1] |ΔGF| > 0.30 m          —— 大幅周跳(如 L2 数十周跳变)
 *   [2] |GF(t)-2GF(t-1)+GF(t-2)| > 0.05 m
 *                               —— 模糊度台阶引起的"折点"，对电离层缓慢变化
 *                                  不敏感，可有效抑制 30 s 采样下的误判
 *   [3] |ΔMW| > 1.50 m          —— 宽巷周跳
 * 语言标准：纯 C
 * ========================================================================== */
#include "slipdet.h"

#include <math.h>
#include <string.h>

/* ---------------- 探测统计(供主程序输出周跳探测统计表) ------------------- */
static long s_cnt_newarc = 0;      /* 新弧段次数                                */
static long s_cnt_gf1    = 0;      /* GF 一阶差分触发次数                       */
static long s_cnt_gf2    = 0;      /* GF 二阶差分触发次数                       */
static long s_cnt_mw     = 0;      /* MW 组合触发次数                           */

void slip_reset_stat(void)
{
    s_cnt_newarc = s_cnt_gf1 = s_cnt_gf2 = s_cnt_mw = 0;
}

void slip_get_stat(long* newarc, long* gf1, long* gf2, long* mw)
{
    if (newarc) *newarc = s_cnt_newarc;
    if (gf1) *gf1 = s_cnt_gf1;
    if (gf2) *gf2 = s_cnt_gf2;
    if (mw) *mw = s_cnt_mw;
}

void slip_init(SlipDet* d)
{
    if (!d) return;
    memset(d, 0, sizeof(*d));
}

int slip_check(SlipDet* d, int prn, double L1, double L2,
               double C1, double C2)
{
    SlipSlot* s;
    double gf, mw, dgf, dmw, d2gf;
    int slip = 0;

    if (!d || prn < 0 || prn > RTK_MAX_SAT) return 0;
    s = &d->slot[prn];

    /* 几何无关组合 */
    gf = L1 - L2;

    /* Melbourne-Wübbena 组合 */
    mw = (GC_F1 * L1 - GC_F2 * L2) / (GC_F1 - GC_F2)
       - (GC_F1 * C1 + GC_F2 * C2) / (GC_F1 + GC_F2);

    if (s->n <= 0)
    {
        /* 新弧段: 记录当前组合值, 要求重新初始化模糊度 */
        s->gf1 = gf;
        s->gf2 = gf;
        s->mw  = mw;
        s->n   = 1;
        s_cnt_newarc++;
        return 1;
    }

    dgf  = gf - s->gf1;
    dmw  = mw - s->mw;
    d2gf = gf - 2.0 * s->gf1 + s->gf2;

    /* 阈值判定（n>=2 时二阶差分有效） */
    if (fabs(dgf) > SLIP_GF_D1_THRES)                { slip = 1; s_cnt_gf1++; }
    if (s->n >= 2 && fabs(d2gf) > SLIP_GF_D2_THRES)  { slip = 1; s_cnt_gf2++; }
    if (fabs(dmw) > SLIP_MW_THRES)                   { slip = 1; s_cnt_mw++;  }

    /* 更新探测状态 */
    s->gf2 = s->gf1;
    s->gf1 = gf;
    s->mw  = mw;
    if (s->n < 2) s->n = 2;

    if (slip)
    {
        /* 周跳后弧段重启: 下一历元按新弧段处理 */
        s->n   = 1;
        s->gf2 = gf;
    }
    return slip;
}

void slip_invalidate(SlipDet* d, int prn)
{
    if (!d || prn < 0 || prn > RTK_MAX_SAT) return;
    d->slot[prn].n = 0;
}
