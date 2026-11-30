#ifndef NDMODEL_H
#define NDMODEL_H
/* ============================================================================
 * ndmodel.h —— 非差（单站）观测模型构建模块
 * ----------------------------------------------------------------------------
 * 功能：对单个测站、单个历元，逐颗 GPS 卫星完成"观测值 → 非差残差"的全部
 *       误差改正与线性化准备，输出 RTK 双差模型所需的单站通道结果 SatRes：
 *         - 双频伪距 C1/C2、双频载波 L1/L2（已换算为米）
 *         - 卫星 ECEF 坐标、卫星钟差、几何距离（含 Sagnac 改正）
 *         - 视线单位向量、高度角/方位角
 *         - 对流层延迟、L1 电离层延迟、天线相位中心改正
 *         - 改正后的非差伪距/载波残差（扣除卫星钟差、对流层、电离层、
 *           天线相位中心，并相对测站近似坐标的几何距离归算）
 *
 * 观测模型（与前期实验一致）：
 *   伪距: O_C = C + c·dt_sv - T - I + Ant
 *   载波: O_L = L·λ + c·dt_sv - T + I + Ant
 *   非差残差 res = O - ρ(测站近似坐标)
 * 其中 dt_sv = 广播钟差多项式 - TGD + 相对论周期项。
 * 语言标准：纯 C
 * ========================================================================== */

#include "gnss_common.h"
#include "24o.h"

/* ---------------------------- 单星单站通道结果 ---------------------------- */
typedef struct
{
    int    prn;             /* GPS PRN 号                                   */
    double C1, C2;          /* L1/L2 伪距观测 (m)                           */
    double L1, L2;          /* L1/L2 载波观测 (m, 周数×波长)                */
    double xs[3];           /* 卫星 ECEF 坐标 (m)                           */
    double dts;             /* 卫星钟差 (s, 含 TGD 与相对论)                */
    double rho;             /* 几何距离 (m, 含 Sagnac 改正)                 */
    double e[3];            /* 测站→卫星视线单位向量                        */
    double el, az;          /* 高度角/方位角 (deg)                          */
    double trop;            /* 对流层延迟 (m)                               */
    double iono;            /* L1 电离层延迟 (m)                            */
    double resC1, resC2;    /* 改正后非差伪距残差 (m)                       */
    double resL1, resL2;    /* 改正后非差载波残差 (m)                       */
} SatRes;

/* 单站单历元非差观测模型构建
 * 输入: nav     -- 广播星历集合
 *       atx     -- 天线相位中心数据集合
 *       ep      -- 当前观测历元（24o 模块读取）
 *       xyz     -- 测站近似坐标(ECEF, m)
 *       llh     -- 测站大地坐标 {纬度(rad), 经度(rad), 高(m)}
 *       ant_rcv -- 接收机天线记录（可为 NULL 表示不做接收机天线改正）
 * 输出: sr[0..返回值为-1] -- 各卫星通道结果
 * 返回: 成功构建的卫星数（>=0）
 * 说明: 仅处理同时具备 L1/L2 双频伪距与载波的 GPS 卫星。               */
int nd_process_station(const NavData* nav, const AtxData* atx,
                       const ObsEpoch* ep,
                       const double xyz[3], const double llh[3],
                       const AtxAntenna* ant_rcv,
                       SatRes sr[RTK_MAX_SAT]);

/* 清空卫星天线相位中心缓存（换日或换数据时调用） */
void nd_reset_sat_ant_cache(void);

#endif /* NDMODEL_H */
