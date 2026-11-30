/* ============================================================================
 * snx.h —— SINEX 2.02 测站解算结果文件(.SNX)解析模块接口
 * ----------------------------------------------------------------------------
 * 功能：解析 IGS0OPSSNX_20242740000_01D_01D_CRD.SNX 这类 SINEX 2.02 文件，
 *       提取测站最终估计坐标(SOLUTION/ESTIMATE 块 STAX/STAY/STAZ)与
 *       天线偏心量(SITE/ECCENTRICITY 块 UNE，即天线相对测站标记点的
 *       UP/NORTH/EAST 偏移，其中 UP 即通常所说的"天线高")。
 * 语言标准：纯 C（无任何外部依赖库）
 * ============================================================================ */
#ifndef RINEX_SNX_H
#define RINEX_SNX_H

#include <stdio.h>

#define MAX_SNX_SITE 512   /* 最多容纳的测站数（本文件约 470 站） */

/* ---------------------------- 单个测站记录 -------------------------------- */
typedef struct
{
    char   code[8];          /* 测站4字符代码(如 WUH2 / WUHN)              */
    double x, y, z;          /* SOLUTION/ESTIMATE 最终估计坐标(m, ITRF)    */
    int    xyz_valid;        /* 1 = XYZ 三轴均已从 ESTIMATE 块解析成功     */
    double une_u;            /* 天线相对测站标记点偏心量 UP 分量(m, 天线高)*/
    double une_n;            /* 偏心量 NORTH 分量(m)                       */
    double une_e;            /* 偏心量 EAST 分量(m)                        */
    int    une_valid;        /* 1 = UNE 三项均已从 ECCENTRICITY 块解析成功 */
} SnxSite;

/* ---------------------------- 测站数据集合 -------------------------------- */
typedef struct
{
    int     n;               /* 已解析的测站数                             */
    SnxSite site[MAX_SNX_SITE];
} SnxData;

/* ------------------------------- 函数声明 --------------------------------- */
/* 解析 SINEX 文件，提取测站坐标与天线偏心量
 * 输入: d        -- 数据集合指针(调用方分配)
 *       filename -- SNX 文件路径
 * 返回: 0 成功；-1 打开失败                                               */
int snx_read(SnxData* d, const char* filename);

/* 按测站代码查找测站记录
 * 输入: d    -- 已读取的数据集合
 *       code -- 4字符测站代码(如 "WUH2")
 *       out  -- 输出测站记录指针
 * 返回: 1 找到；0 未找到                                                  */
int snx_get_site(const SnxData* d, const char* code, SnxSite* out);

/* 清空/复位数据集合 */
void snx_clear(SnxData* d);

#endif /* RINEX_SNX_H */