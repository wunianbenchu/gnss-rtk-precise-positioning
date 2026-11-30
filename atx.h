#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * atx.h —— ANTEX 天线相位中心文件(.atx)解析模块接口
 * ----------------------------------------------------------------------------
 * 功能：解析 igs20_2317.atx 这类 ANTEX 1.4 文件，提取接收机与卫星天线的
 *       相位中心偏移(PCO: NORTH/EAST/UP) 及相位中心变化(PCV)表，
 *       供 RTK 非差/双差模型构建时进行天线相位中心改正调用。
 * 语言标准：纯 C（无任何外部依赖库）
 * ============================================================================ */
#ifndef RINEX_ATX_H
#define RINEX_ATX_H

#include <stdio.h>

#define MAX_ATX_ANT   1024   /* 天线记录最大条数（本文件约 793 条）          */
#define MAX_ATX_FREQ  32     /* 单根天线最大频点数                           */

/* ---------------------------- 单个频点记录 -------------------------------- */
typedef struct
{
    char   code[4];          /* 频点代码，如 "G01"/"G02"                     */
    double north;            /* PCO 北分量(mm)                               */
    double east;             /* PCO 东分量(mm)                               */
    double up;               /* PCO 天顶分量(mm)                             */
    double dazi;             /* 方位角网格步长(deg)，0 表示仅天顶依赖(NOAZI) */
    double zen1, zen2, dzen; /* 天顶角网格起止与步长(deg)                    */
    int    nazi;             /* 方位角行数(NOAZI 时为 1)                     */
    int    nzen;             /* 天顶角列数                                   */
    double* pcv;             /* PCV 表(mm)，dazi>0 时为方位角网格(az 0..355) ，
                              * 展平为 nazi*nzen；dazi==0 时为 NOAZI 单行     */
    double* pcv_noazi;       /* NOAZI 行(mm)，dazi>0 时额外保留(len=nzen)；
                              * dazi==0 时与 pcv 相同内容，保持 NULL          */
} AtxFreq;

/* ---------------------------- 单根天线记录 -------------------------------- */
typedef struct
{
    char   type[21];         /* 天线型号(如 "TRM59800.00C" / "BLOCK IIA")    */
    char   serial[21];       /* 序列号(接收机如 "NONE"；卫星如 "G032")        */
    char   satcode[4];       /* 卫星代码(如 "G01")，接收机天线为空串         */
    int    is_satellite;     /* 1=卫星天线, 0=接收机天线                     */
    int    nfreq;            /* 频点数                                       */
    AtxFreq freq[MAX_ATX_FREQ];
    /* 有效期(卫星天线) */
    int    vf_year, vf_month, vf_day, vf_hour, vf_min;
    double vf_sec;
    int    vu_year, vu_month, vu_day, vu_hour, vu_min;
    double vu_sec;
    int    valid_valid;      /* 1=有效期已解析                               */
} AtxAntenna;

/* ---------------------------- 天线数据集合 -------------------------------- */
typedef struct
{
    int     n;               /* 已解析天线数                                 */
    AtxAntenna ant[MAX_ATX_ANT];
} AtxData;

/* ------------------------------- 函数声明 --------------------------------- */
/* 解析 ANTEX 文件，全部内容读入内存
 * 输入: d        -- 数据集合指针(调用方分配)
 *       filename -- ATX 文件路径
 * 返回: 0 成功；-1 打开/解析失败                                           */
int atx_read(AtxData* d, const char* filename);

/* 按天线型号与序列号查找接收机天线
 * 输入: d      -- 已读取的数据集合
 *       type   -- 天线型号(如 "TRM59800.00C")
 *       serial -- 序列号(如 "NONE")
 *       out    -- 输出天线记录指针
 * 返回: 1 找到；0 未找到                                                    */
int atx_get_ant(const AtxData* d, const char* type, const char* serial, AtxAntenna* out);

/* 按天线型号查找接收机天线（忽略序列号，返回首个匹配）
 * 输入: d    -- 已读取的数据集合
 *       type -- 天线型号(如 "TRM59800.00C")
 *       out  -- 输出天线记录指针
 * 返回: 1 找到；0 未找到                                                    */
int atx_get_ant_by_type(const AtxData* d, const char* type, AtxAntenna* out);

/* 按卫星代码查找卫星天线
 * 输入: d        -- 已读取的数据集合
 *       sat_code -- 卫星代码(如 "G01")
 *       out      -- 输出天线记录指针
 * 返回: 1 找到；0 未找到                                                    */
int atx_get_sat(const AtxData* d, const char* sat_code, AtxAntenna* out);

/* 按卫星代码与观测时刻查找有效期覆盖的卫星天线
 * 输入: d        -- 已读取的数据集合
 *       sat_code -- 卫星代码(如 "G01")
 *       year...sec -- 观测时刻(GPS时)
 *       out      -- 输出天线记录指针
 * 返回: 1 找到；0 未找到(无有效期数据时退化为首个匹配)                      */
int atx_get_sat_at(const AtxData* d, const char* sat_code,
                   int year, int month, int day,
                   int hour, int min, double sec,
                   AtxAntenna* out);

/* 从天线记录中取指定频点的 PCO(mm)
 * 输入: ant       -- 天线记录
 *       freq_code -- 频点代码(如 "G01")
 * 输出: north/east/up -- PCO 三分量(mm)
 * 返回: 1 成功；0 该频点不存在                                               */
int atx_get_freq_pco(const AtxAntenna* ant, const char* freq_code,
                     double* north, double* east, double* up);

/* 从天线记录中取指定频点的结构指针(用于 PCV 插值等)
 * 输入: ant       -- 天线记录
 *       freq_code -- 频点代码(如 "G01")
 * 返回: 频点结构指针；NULL 表示该频点不存在                                 */
const AtxFreq* atx_get_freq(const AtxAntenna* ant, const char* freq_code);

/* 从频点记录中取指定频点的 PCO(mm)
 * 输入: freq      -- 频点记录
 * 输出: north/east/up -- PCO 三分量(mm)                                     */
void atx_freq_pco(const AtxFreq* freq, double* north, double* east, double* up);

/* 插值获取给定方位角/天顶角的 PCV 值(mm)
 * 输入: freq   -- 频点记录
 *       az_deg -- 方位角(deg, 0~360)
 *       zn_deg -- 天顶角(deg, 0~90)
 * 返回: PCV 值(mm)；无 PCV 表时返回 0.0                                     */
double atx_interp_pcv(const AtxFreq* freq, double az_deg, double zn_deg);

/* 清空/复位数据集合（释放 PCV 内存） */
void atx_clear(AtxData* d);

#endif /* RINEX_ATX_H */
