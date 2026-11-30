#ifndef GNSS_COMMON_H
#define GNSS_COMMON_H
/* ============================================================================
 * gnss_common.h —— GNSS RTK 公共基础模块（常量 / 数学工具 / 卫星位置 / 误差模型）
 * ----------------------------------------------------------------------------
 * 本模块提供 RTK 精密定位程序各算法模块共用的底层能力：
 *   1. 物理常量与 GPS L1/L2 频率、波长，以及各模块共享的容量上限宏；
 *   2. 向量运算、XYZ→大地坐标、高度角/方位角、通用矩阵求逆等数学工具；
 *   3. 广播星历 → 卫星 ECEF 位置与钟差（含信号传播时间迭代、相对论改正）；
 *   4. 对流层(Saastamoinen)、电离层(Klobuchar)与天线相位中心(PCO+PCV)改正。
 *
 * 说明：以上算法与前期实验中已验证的实现保持一致（同一套公式与常数），
 *       本模块仅按"公共库"的方式重新组织，未改动任何算法逻辑。
 * 语言标准：纯 C（仅依赖 C 标准库 math.h/stdio.h）
 * ========================================================================== */

#include <stdio.h>
#include "rnx.h"
#include "atx.h"

/* ------------------------------ 容量上限 ---------------------------------- */
#define RTK_MAX_SAT     32                     /* GPS PRN 上限                  */
#define RTK_MAX_NDD     31                     /* 单历元非参考星上限            */
#define RTK_MAX_OBS     (4 * RTK_MAX_NDD)      /* 观测方程维数上限 = 4*m        */
#define RTK_MAX_STATE   (3 + 2 * RTK_MAX_SAT)  /* 状态参数上限 = 3 + 2*32       */

/* ------------------------------ 物理常量 ---------------------------------- */
#define GC_C        299792458.0                /* 光速 (m/s)                    */
#define GC_MU       3.9860050e14               /* 地球引力常数 (m^3/s^2)        */
#define GC_WE       7.2921151467e-5            /* 地球自转角速度 (rad/s)        */
#define GC_F_REL    (-4.442807633e-10)         /* 相对论改正系数 (s/sqrt(m))    */
#define GC_PI       3.14159265358979323846
#define GC_R2D      (180.0 / GC_PI)
#define GC_D2R      (GC_PI / 180.0)

#define GC_F1       1575.42e6                  /* GPS L1 频率 (Hz)              */
#define GC_F2       1227.60e6                  /* GPS L2 频率 (Hz)              */
#define GC_LAM1     (GC_C / GC_F1)             /* L1 波长 (m)                   */
#define GC_LAM2     (GC_C / GC_F2)             /* L2 波长 (m)                   */

/* ============================== 基础接口 ================================== */
/* 三维向量点积 / 模长 */
double gc_dot3(const double a[3], const double b[3]);
double gc_norm3(const double a[3]);

/* 历元时间 → 文本 "YYYY-MM-DD HH:MM:SS.mmm" (buf 至少 32 字节) */
void gc_epoch_str(char* buf, int y, int mo, int d, int h, int mi, double s);

/* 通用方阵求逆：高斯-约当消元 + 列主元，n <= RTK_MAX_OBS
 * 输入: A[n][n] 原矩阵(内容会被破坏); 输出: inv[n][n]
 * 返回: 1 成功; 0 奇异或数值异常                                        */
int gc_mat_inv(int n, double A[][RTK_MAX_OBS], double inv[][RTK_MAX_OBS]);

/* ECEF XYZ → 大地坐标 (WGS84)  llh = {纬度(rad), 经度(rad), 大地高(m)} */
void gc_xyz2llh(const double xyz[3], double llh[3]);

/* 高度角/方位角(deg)：测站 llh/pos_rcv 与卫星 pos_sat 之间
 * 输出: *el 高度角(deg), *az 方位角(deg, 0~360)                         */
void gc_azel(const double llh[3], const double pos_rcv[3],
             const double pos_sat[3], double* el, double* az);

/* Saastamoinen 对流层延迟(m)：标准大气 P=1013.25hPa/T=15℃/RH=50%，
 * 映射函数 1/sin(el)                                                    */
double gc_trop_saas(const double llh[3], double el_deg);

/* Klobuchar 电离层延迟(m, L1 频率)：读取广播星历中的 GPSA/GPSB 系数，
 * t_sow 为观测时刻 GPS 周内秒                                          */
double gc_iono_klob(const NavData* nav, double t_sow, const double llh[3],
                    double el_deg, double az_deg);

/* 天线相位中心改正(m)：接收机 PCO+PCV 与卫星 PCO+PCV
 * 输入: ant_rcv/ant_sat 可为 NULL(表示无该天线改正)
 *       e 为测站→卫星视线单位向量, xs 为卫星坐标
 *       band 为频段字符 '1'/'2'                                        */
double gc_ant_corr(const AtxAntenna* ant_rcv, const AtxAntenna* ant_sat,
                   double el_deg, double az_deg,
                   const double e[3], const double xs[3], char band);

/* 广播星历 → 卫星位置(ECEF, m)与钟差(s, 已含 TGD 与相对论周期项)
 * 输入: eph -- 星历记录; t_tx -- 信号发射时刻 GPS 周内秒               */
int gc_eph2pos(const NavEph* eph, double t_tx, double pos[3], double* dts);

/* 卫星位置/钟差完整解算：含信号传播时间 2 次迭代
 * 输入: nav -- 星历集合; prn -- 卫星号; t_rx -- 接收时刻周内秒
 *       pr -- 伪距观测(m); xyz -- 测站近似坐标(用于传播时间迭代)
 * 返回: 1 成功; 0 该历元/该卫星无可用星历                               */
int gc_satpos(const NavData* nav, int prn, double t_rx, double pr,
              const double xyz[3], double pos[3], double* dts);

#endif /* GNSS_COMMON_H */
