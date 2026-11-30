/* ============================================================================
 * rnx.h —— RINEX 3.04 广播星历文件(.rnx 混合导航文件)解析模块接口
 * ----------------------------------------------------------------------------
 * 功能：解析 BRDC00IGS_R_20242740000_01D_MN.rnx 这类 RINEX3.x 多系统广播星
 *       历合并文件，提取 GPS 广播星历记录、GPS Klobuchar 电离层参数与跳秒数，
 *       供伪距单点定位模块(DF_PPP)计算卫星位置/钟差时调用。
 * 语言标准：纯 C（无任何外部依赖库）
 * ============================================================================ */
#ifndef RINEX_NAV_H
#define RINEX_NAV_H

#include <stdio.h>

#define MAX_NAV_EPH  2048   /* 广播星历记录最大条数（GPS 全部卫星一日约 400+ 条） */

/* 解析诊断开关：1=输出解析过程诊断到stderr(测试期)；0=静默(已验收) */
#ifndef RNX_DEBUG
#define RNX_DEBUG 0
#endif

/* ------------------------- GPS 广播星历单条记录 ---------------------------- */
typedef struct
{
    int    prn;                    /* 卫星PRN号                              */
    int    year, month, day;       /* 星历参考时刻(年/月/日, GPS时)         */
    int    hour, minute;           /* 星历参考时刻(时/分, GPS时)            */
    double sec;                    /* 星历参考时刻(秒, GPS时)               */

    double af0, af1, af2;          /* 卫星钟差多项式系数(s, s/s, s/s^2)     */
    double iode, iodc;             /* 数据龄期 IODE / IODC                  */
    double crs, dn, m0;            /* Crs(m), Δn(rad/s), M0(rad)            */
    double cuc, e, cus, sqrta;     /* Cuc/Cus(rad), 偏心率e, sqrt(A)(m^1/2) */
    double toe;                    /* 星历参考时刻(GPS周内秒)               */
    double cic, omg0, cis;         /* Cic/Cis(rad), Ω0(rad)                 */
    double i0, crc, omg, omgd;     /* i0(rad), Crc(m), ω(rad), Ωdot(rad/s)  */
    double idot;                   /* 轨道倾角变化率(rad/s)                 */
    double tgd;                    /* 群延迟(s)                             */
    double svh, sva;               /* 卫星健康状况 / 用户测距精度           */
    double codes_l2, l2pflag;      /* L2信号码类型标志 / L2P数据标志(第6行) */
    double ttm;                    /* 电文发射时刻(GPS周内秒, 第8行)        */
    double fit;                    /* 拟合区间(h)，用于外推时间窗口判断     */
    int    week;                   /* GPS周                                 */
} NavEph;

/* ------------------------- 广播星历文件数据集合 ---------------------------- */
typedef struct
{
    int     n;                     /* 已解析出的GPS星历条数                 */
    NavEph  eph[MAX_NAV_EPH];      /* GPS星历记录数组                       */
    double  iono_alpha[4];         /* Klobuchar α 系数(出自 GPSA 行)        */
    double  iono_beta[4];          /* Klobuchar β 系数(出自 GPSB 行)        */
    int     iono_valid;            /* α/β 是否均解析成功                    */
    int     leap_seconds;          /* 跳秒(出自 LEAP SECONDS 行)            */
} NavData;

/* ------------------------------- 函数声明 --------------------------------- */
/* 解析 RINEX 广播星历文件，全部内容一次性读入内存
 * 输入: nav      -- 数据集合指针(调用方分配)
 *       filename -- 广播星历文件路径
 * 返回: 0 成功(且至少解析到1条GPS星历)；-1 打开/解析失败                   */
int rnx_nav_read(NavData* nav, const char* filename);

/* 按 PRN 与 GPS 周内秒选取最合适的一条星历
 * 输入: nav -- 已读取的数据集合
 *       prn -- 卫星PRN号
 *       sow -- 观测时刻的GPS周内秒
 *       out -- 输出星历记录指针
 * 返回: 1 成功选出；0 无匹配星历(该PRN无记录或超出拟合窗口)                */
int rnx_nav_sel_eph(const NavData* nav, int prn, double sow, NavEph* out);

/* 公历日期时间(GPS时) → GPS周内秒(返回值范围 0 ~ 604800)
 * 说明: GPS时间起点 1980-01-06 00:00:00 对应的整数MJD=44244             */
double rnx_nav_ymd2sow(int y, int m, int d, int hh, int mm, double ss);

/* 清空/复位数据集合 */
void rnx_nav_clear(NavData* nav);

#endif /* RINEX_NAV_H */