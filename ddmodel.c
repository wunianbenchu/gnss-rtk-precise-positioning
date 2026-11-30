#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * ddmodel.c —— 双差观测模型构建模块实现
 * ----------------------------------------------------------------------------
 * 数据处理流程:
 *   1. 参考星选取: 优先取"已有连续模糊度状态"的卫星(两站平均高度角最高)，
 *      避免参考星切换后模糊度状态失效；若不存在有效状态卫星则取高度角最高者。
 *   2. 非参考星按 PRN 升序排列，逐颗形成 4 个双差观测(C1/C2/L1/L2)。
 *   3. 观测向量 z: DDx = (流动站 res_x - 参考站 res_x)
 *                         - (流动站 res_ref - 参考站 res_ref)
 *   4. 设计矩阵 H: 位置系数 a = -(e_rov_k - e_rov_ref)，四个观测行相同；
 *      载波行在模糊度列附加波长系数 λ1/λ2。
 *   5. 噪声矩阵 R: 非差方差 σ² = σ0²·(1 + 1/sin²E)，单差为两站之和，
 *      双差按 [1, -1] 传播得 Q_dd = q_k + q_ref。
 * 语言标准：纯 C
 * ========================================================================== */
#include "ddmodel.h"

#include <string.h>
#include <math.h>

/* 在两站通道结果中查找指定 PRN */
static const SatRes* find_sat(const SatRes* sr, int n, int prn)
{
    int i;
    for (i = 0; i < n; i++)
        if (sr[i].prn == prn) return &sr[i];
    return NULL;
}

/* 取得指定卫星的两站平均高度角 */
static double avg_el(const SatRes* sr_ref, int nr,
                     const SatRes* sr_rov, int nv, int prn)
{
    const SatRes* a = find_sat(sr_ref, nr, prn);
    const SatRes* b = find_sat(sr_rov, nv, prn);
    if (!a || !b) return -90.0;
    return 0.5 * (a->el + b->el);
}

/* ============================== 参考星选取 ================================ */
static int select_ref(const SatRes* sr_ref, int nr,
                      const SatRes* sr_rov, int nv,
                      const int* common, int nc,
                      const int* amb_valid, int pref_ref)
{
    int c, best = -1;
    double best_el;

    /* 第零轮: 沿用上一历元参考星(保持参考星稳定, 减少模糊度变换) */
    if (amb_valid && pref_ref > 0 && pref_ref <= RTK_MAX_SAT && amb_valid[pref_ref])
        for (c = 0; c < nc; c++)
            if (common[c] == pref_ref
                && avg_el(sr_ref, nr, sr_rov, nv, pref_ref) >= 15.0)
                return pref_ref;

    /* 第一轮: 已有连续模糊度状态且高度角不低于 20° 的卫星 */
    best = -1; best_el = -1e9;
    if (amb_valid)
        for (c = 0; c < nc; c++)
        {
            int prn = common[c];
            double el = avg_el(sr_ref, nr, sr_rov, nv, prn);
            if (prn >= 0 && prn <= RTK_MAX_SAT && amb_valid[prn] && el >= 20.0 && el > best_el)
            {
                best_el = el;
                best    = prn;
            }
        }
    if (best > 0) return best;

    /* 第二轮: 有连续模糊度状态(不限高度角) */
    best = -1; best_el = -1e9;
    if (amb_valid)
        for (c = 0; c < nc; c++)
        {
            int prn = common[c];
            double el = avg_el(sr_ref, nr, sr_rov, nv, prn);
            if (prn >= 0 && prn <= RTK_MAX_SAT && amb_valid[prn] && el > best_el)
            {
                best_el = el;
                best    = prn;
            }
        }
    if (best > 0) return best;

    /* 第三轮: 直接取平均高度角最高者(此时模糊度状态需全部重建) */
    best = -1; best_el = -1e9;
    for (c = 0; c < nc; c++)
    {
        double el = avg_el(sr_ref, nr, sr_rov, nv, common[c]);
        if (el > best_el) { best_el = el; best = common[c]; }
    }
    return best;
}

/* ============================ 双差模型主函数 ============================== */
int dd_build(const SatRes* sr_ref, int nr,
             const SatRes* sr_rov, int nv,
             const int* common, int nc,
             const int* amb_valid, int pref_ref,
             DdObs* dm)
{
    int is_ref, m, o, rr, bi, bj;
    int ord[RTK_MAX_NDD], no = 0;
    const SatRes* Rr = NULL;
    const SatRes* Vr = NULL;
    double qP[RTK_MAX_NDD + 1], qL[RTK_MAX_NDD + 1];
    int sats[RTK_MAX_NDD + 1];

    if (!sr_ref || !sr_rov || !common || !dm || nc < 2) return 0;

    memset(dm, 0, sizeof(*dm));

    /* ---- 1. 参考星 ---- */
    is_ref = select_ref(sr_ref, nr, sr_rov, nv, common, nc, amb_valid, pref_ref);
    if (is_ref <= 0) return 0;
    dm->ref_prn = is_ref;

    Rr = find_sat(sr_ref, nr, is_ref);
    Vr = find_sat(sr_rov, nv, is_ref);
    if (!Rr || !Vr) return 0;

    /* ---- 2. 非参考星按 PRN 升序 ---- */
    for (o = 0; o < nc; o++)
        if (common[o] != is_ref) ord[no++] = o;

    for (o = 0; o < no - 1; o++)
        for (m = o + 1; m < no; m++)
            if (common[ord[o]] > common[ord[m]])
            {
                int t = ord[o]; ord[o] = ord[m]; ord[m] = t;
            }

    for (o = 0; o < no; o++) dm->prn[o] = common[ord[o]];

    /* ---- 3. 逐颗卫星装配观测向量与设计矩阵 ---- */
    dm->m    = no;
    dm->nz   = 4 * no;
    dm->npar = 3 + 2 * no;

    for (o = 0; o < no; o++)
    {
        int prn_n = dm->prn[o];
        const SatRes* Rn = find_sat(sr_ref, nr, prn_n);
        const SatRes* Vn = find_sat(sr_rov, nv, prn_n);
        double ddC1, ddC2, ddL1, ddL2, a[3], lam[2];

        if (!Rn || !Vn) return 0;          /* 公共星必然两站齐全，防御性返回 */

        dm->el_avg[o] = 0.5 * (Rn->el + Vn->el);

        /* 双差观测值 */
        ddC1 = (Vn->resC1 - Rn->resC1) - (Vr->resC1 - Rr->resC1);
        ddC2 = (Vn->resC2 - Rn->resC2) - (Vr->resC2 - Rr->resC2);
        ddL1 = (Vn->resL1 - Rn->resL1) - (Vr->resL1 - Rr->resL1);
        ddL2 = (Vn->resL2 - Rn->resL2) - (Vr->resL2 - Rr->resL2);

        dm->z[o]             = ddC1;
        dm->z[dm->m + o]     = ddC2;
        dm->z[2 * dm->m + o] = ddL1;
        dm->z[3 * dm->m + o] = ddL2;

        /* 位置系数 a = -(e_rov_k - e_rov_ref) */
        for (rr = 0; rr < 3; rr++) a[rr] = -(Vn->e[rr] - Vr->e[rr]);

        lam[0] = GC_LAM1;
        lam[1] = GC_LAM2;

        for (rr = 0; rr < 4; rr++)
        {
            int row = rr * dm->m + o;
            dm->H[row][0] = a[0];
            dm->H[row][1] = a[1];
            dm->H[row][2] = a[2];
            if (rr == 2) dm->H[row][3 + 2 * o]     = lam[0];   /* L1 模糊度 */
            if (rr == 3) dm->H[row][3 + 2 * o + 1] = lam[1];   /* L2 模糊度 */
        }
    }

    /* ---- 4. 观测噪声协方差 ---- */
    for (o = 0; o < dm->m; o++) sats[o] = dm->prn[o];
    sats[dm->m] = dm->ref_prn;

    for (o = 0; o <= dm->m; o++)
    {
        const SatRes* a = find_sat(sr_ref, nr, sats[o]);
        const SatRes* b = find_sat(sr_rov, nv, sats[o]);
        double sr0 = 0.1, sv0 = 0.1;

        if (a) sr0 = sin(a->el * GC_D2R);
        if (b) sv0 = sin(b->el * GC_D2R);
        if (sr0 < 0.1) sr0 = 0.1;
        if (sv0 < 0.1) sv0 = 0.1;

        /* 单差(两站非差之和)方差，双差再叠加参考星项 */
        qP[o] = DD_SIGP0 * DD_SIGP0 * (2.0 + 1.0 / (sr0 * sr0) + 1.0 / (sv0 * sv0));
        qL[o] = DD_SIGL0 * DD_SIGL0 * (2.0 + 1.0 / (sr0 * sr0) + 1.0 / (sv0 * sv0));
    }

    memset(dm->R, 0, sizeof(dm->R));
    for (bi = 0; bi < 4; bi++)
        for (bj = 0; bj < 4; bj++)
        {
            int useL;
            int i, j;
            if (bi != bj) continue;                 /* 类型间不相关 */
            useL = (bi >= 2);
            for (i = 0; i < dm->m; i++)
                for (j = 0; j < dm->m; j++)
                {
                    double dij = (i == j) ? 1.0 : 0.0;
                    dm->R[bi * dm->m + i][bj * dm->m + j] = useL
                        ? (dij * qL[i] + qL[dm->m])
                        : (dij * qP[i] + qP[dm->m]);
                }
        }
    return 1;
}
