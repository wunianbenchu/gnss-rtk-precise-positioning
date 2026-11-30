/* ============================================================================
 * DF_PPP.h —— GPS 双频伪距单点定位(DF-SPP)模块接口
 * ----------------------------------------------------------------------------
 * 功能：基于 RINEX 观测文件(经 24o 模块读取)与广播星历(经 rnx 模块读取)，
 *       利用 GPS L1/L2 双频伪距消电离层组合，实现逐历元伪距单点定位，
 *       输出流动站坐标、接收机钟差、卫星数与 PDOP。
 * 语言标准：纯 C（无任何外部依赖库，仅使用标准 math.h）
 * ============================================================================ */
#ifndef DF_PPP_H
#define DF_PPP_H

#include "24o.h"   /* ObsEpoch / SatData */
#include "rnx.h"   /* NavData  / NavEph  */

/* 解算诊断开关：1=输出迭代过程诊断到stderr(测试期)；0=静默(已验收) */
#ifndef DFPP_DEBUG
#define DFPP_DEBUG 0
#endif

/* ------------------------------ 解算结果结构 ------------------------------- */
typedef struct
{
    int    year, month, day;     /* 历元日期                             */
    int    hour, minute;         /* 历元时刻                             */
    double second;               /* 历元秒                               */
    double x, y, z;              /* 解算的接收机天线坐标(m, ECEF)        */
    double clk_m;                /* 接收机钟差(等效距离, m)              */
    int    nsat;                 /* 参与解算的卫星数                     */
    double pdop;                 /* PDOP                                 */
    double rms;                  /* 伪距残差RMS(m)                       */
    int    status;               /* 1=解算成功; 0=卫星不足或解算失败     */
} PPPResult;

/* ------------------------------ 辅助结构体 -------------------------------- */
typedef struct
{
    double lat_rad;              /* 大地纬度(rad)                        */
    double lon_rad;              /* 大地经度(rad)                        */
    double h;                    /* 大地高(m)                            */
} LLA;

typedef struct
{
    double e, n, u;              /* 相对参考点的东/北/天分量(m)          */
} ENU;

/* ------------------------------- 函数声明 --------------------------------- */
/* 单历元双频伪距单点定位
 * 输入: nav  -- 广播星历数据集合(已读取)
 *       ep   -- 单个观测历元(24o 模块读取)
 *       xyz0 -- 迭代初值(ECEF, m)；可传上一历元结果或先验近似坐标，
 *               必须距真值足够近以保证 Gauss-Newton 收敛(如 SNX 坐标)
 *       res  -- 输出解算结果
 * 返回: 1 成功；0 失败(可用卫星<4 或解算不收敛)                          */
int dfpp_spp_solve(const NavData* nav, const ObsEpoch* ep,
                   const double xyz0[3], PPPResult* res);

/* ECEF XYZ → 大地坐标(气球 WGS84, 迭代 6 次) */
void dfpp_xyz2lla(const double* xyz, LLA* lla);

/* 以 ref 为参考点，将 xyz 转成局部站心 ENU 分量(东/北/天) */
void dfpp_xyz2enu(const double* ref, const double* xyz, ENU* enu);

#endif /* DF_PPP_H */