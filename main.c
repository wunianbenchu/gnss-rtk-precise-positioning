#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * 05_GNSS RTK 精密定位程序 —— 主程序
 * ----------------------------------------------------------------------------
 * 课程大作业：GNSS RTK 精密定位程序设计
 * 观测数据：2024-09-30 (DOY 274) 武汉 WUHN(参考站) / WUH2(流动站) GPS 双频数据
 * 处理内容：全天 30 s 采样、高度角截止 10°、GPS L1/L2 双差 RTK 浮点解
 *
 * 程序总体架构（模块划分）:
 *   ┌──────────────────────────────────────────────────────────────┐
 *   │ main.c        主流程: 数据准备 → 历元循环 → 模型调用 → 输出统计 │
 *   ├──────────────────────────────────────────────────────────────┤
 *   │ 24o.c/rnx.c/snx.c/atx.c/DF_PPP.c   数据读取与单点定位(复用模块) │
 *   │ gnss_common.c 公共算法库(常量/数学/卫星位置/误差改正/矩阵求逆)   │
 *   │ ndmodel.c     非差观测模型(单站误差改正与线性化)                 │
 *   │ ddmodel.c     双差观测模型(z/H/R 构建、参考星选取、随机模型)     │
 *   │ slipdet.c     周跳探测(GF + MW 组合)                            │
 *   │ kalman.c      卡尔曼滤波(状态初始化/时间预测/量测更新/状态回写)   │
 *   └──────────────────────────────────────────────────────────────┘
 *
 * 处理流程:
 *   1. 数据准备: 广播星历、SINEX 测站坐标与天线偏心、ANTEX 天线相位中心、
 *      RINEX 观测文件打开、流动站概略坐标(文件头)与首历元伪距单点定位
 *   2. 逐历元: 两站非差模型 → 公共星选取 → 周跳探测 → 双差模型 →
 *      模糊度状态维护 → 时间预测 → 量测更新 → 结果输出
 *   3. 统计: 定位精度(RMS/STD)、收敛性能、残差统计、周跳与参考星统计
 *
 * 输出文件:
 *   05_output.txt     逐历元定位结果与双差残差/模糊度估值
 *   05_statistics.txt 解算统计报告
 * 语言标准：纯 C（Visual Studio 2022，x64，C 标准库 + Win32 控制台编码）
 * ========================================================================== */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <windows.h>

#include "24o.h"
#include "rnx.h"
#include "snx.h"
#include "atx.h"
#include "DF_PPP.h"
#include "gnss_common.h"
#include "ndmodel.h"
#include "ddmodel.h"
#include "slipdet.h"
#include "kalman.h"

/* ------------------------------ 数据文件 ---------------------------------- */
#define OBS_REF   "wuhn2740.24o"                          /* 参考站 WUHN 观测 */
#define OBS_ROV   "wuh22740.24o"                          /* 流动站 WUH2 观测 */
#define NAV_FILE  "BRDC00IGS_R_20242740000_01D_MN.rnx"    /* 广播星历         */
#define SNX_FILE  "IGS0OPSSNX_20242740000_01D_01D_CRD.SNX"/* 测站坐标         */
#define ATX_FILE  "igs20_2317.atx"                        /* 天线相位中心     */
#define OUT_FILE  "05_output.txt"                         /* 逐历元结果       */
#define STAT_FILE "05_statistics.txt"                     /* 统计报告         */

#define REF_CODE  "WUHN"                                  /* 参考站代码       */
#define ROV_CODE  "WUH2"                                  /* 流动站代码       */

/* ------------------------------ 处理配置 ---------------------------------- */
#define EL_MASK          10.0      /* 高度角截止 (deg)                        */
#define POS_PRIOR_SIGMA  10.0      /* 流动站位置先验标准差 (m)                */
#define MAX_EPOCHS       3000      /* 统计数组容量(30 s 采样全天 2880)        */
#define EPOCH_TOL        1.0e-3    /* 两站历元时间匹配容差 (s)                */
#define MISS_INVALID     5         /* 连续缺失历元数阈值(超过则弧段中断)      */

/* -------------------------- 模型检核调试开关(正式运行置 0) ------------------ */
/* DIAG_BASE_TRUTH : 1 = 以 SINEX 真值作为滤波线性化参考点(用于检核观测模型)
 * DIAG_NO_RCV_ANT : 1 = 关闭接收机天线相位中心改正(用于检核该项影响)       */
#define DIAG_BASE_TRUTH  0
#define DIAG_NO_RCV_ANT  0
#define DIAG_FIX_POS     0

/* ============================== 全局数据 ================================== */
static NavData        g_nav;
static SnxData        g_snx;
static AtxData        g_atx;
static RinexObsReader g_obs_ref, g_obs_rov;

static double g_pos_ref[3],  g_pos_rov[3];      /* 两站真值 ARP 坐标 (m)      */
static double g_llh_ref[3],  g_llh_rov[3];      /* 两站真值大地坐标           */
static double g_base[3];                        /* 流动站线性化参考点(SPP 解) */
static double g_base_llh[3];

static AtxAntenna g_ant_ref, g_ant_rov;         /* 接收机天线记录             */

static SatRes  g_sr_ref[RTK_MAX_SAT], g_sr_rov[RTK_MAX_SAT];
static DdObs   g_dm;
static SlipDet g_slip_ref, g_slip_rov;
static int     g_miss[RTK_MAX_SAT + 1];         /* 各卫星连续缺失历元计数    */

/* ---------------------------- 统计累积 ------------------------------------ */
static double st_sow[MAX_EPOCHS];
static double st_e[MAX_EPOCHS], st_n[MAX_EPOCHS], st_u[MAX_EPOCHS];
static double st_se[MAX_EPOCHS], st_sn[MAX_EPOCHS], st_su[MAX_EPOCHS];
static int    st_nsat[MAX_EPOCHS];

/* ============================== 工具函数 ================================== */

/* 历元 → GPS 周内秒 */
static double ep_sow(const ObsEpoch* ep)
{
    return rnx_nav_ymd2sow(ep->year, ep->month, ep->day,
                           ep->hour, ep->minute, ep->second);
}

/* 从 RINEX 观测文件头读取测站概略坐标 APPROX POSITION XYZ
 * 说明: 现有读取模块(24o)只解析观测类型，不提供概略坐标，故在此补充实现。
 * 返回: 1 成功; 0 未找到 */
static int read_rinex_approx(const char* filename, double xyz[3])
{
    FILE* fp;
    char line[512];
    int ok = 0;

    if (!filename || !xyz) return 0;
    fp = fopen(filename, "r");
    if (!fp) return 0;

    while (fgets(line, sizeof(line), fp))
    {
        char label[32];
        char* s;
        char* t;

        memset(label, 0, sizeof(label));
        if (strlen(line) >= 60) strncpy(label, line + 60, 20);
        s = label;
        while (*s == ' ') s++;
        t = s + strlen(s) - 1;
        while (t >= s && (*t == ' ' || *t == '\r' || *t == '\n')) *t-- = '\0';

        if (strcmp(s, "APPROX POSITION XYZ") == 0)
        {
            if (sscanf(line, "%lf %lf %lf", &xyz[0], &xyz[1], &xyz[2]) == 3) ok = 1;
            break;
        }
        if (strcmp(s, "END OF HEADER") == 0) break;
    }
    fclose(fp);
    return ok;
}

/* 由 SINEX 标记点坐标 + 天线偏心量 UNE 归算天线参考点(ARP)坐标
 * 说明：与实验二"天线高归算"约定一致(标记点 → ARP) */
static int arp_from_snx(const SnxData* snx, const char* code,
                        double xyz[3], double llh[3])
{
    SnxSite site;
    double ref[3], une[3], d_ant[3];
    double sl, cl, so, co;

    if (!snx || !snx_get_site(snx, code, &site) || !site.xyz_valid) return 0;

    ref[0] = site.x; ref[1] = site.y; ref[2] = site.z;
    une[0] = site.une_e; une[1] = site.une_n; une[2] = site.une_u;

    gc_xyz2llh(ref, llh);
    sl = sin(llh[0]); cl = cos(llh[0]);
    so = sin(llh[1]); co = cos(llh[1]);

    d_ant[0] = -so * une[0] - sl * co * une[1] + cl * co * une[2];
    d_ant[1] =  co * une[0] - sl * so * une[1] + cl * so * une[2];
    d_ant[2] =                 cl * une[1] + sl * une[2];

    xyz[0] = ref[0] + d_ant[0];
    xyz[1] = ref[1] + d_ant[1];
    xyz[2] = ref[2] + d_ant[2];
    gc_xyz2llh(xyz, llh);
    return 1;
}

/* XYZ 偏差 → ENU 分量 (以 llh 处的站心坐标系) */
static void xyz2enu(const double llh[3], const double dxyz[3], double enu[3])
{
    double sl = sin(llh[0]), cl = cos(llh[0]);
    double so = sin(llh[1]), co = cos(llh[1]);

    enu[0] =             -so * dxyz[0] + co * dxyz[1];
    enu[1] = -sl * co * dxyz[0] - sl * so * dxyz[1] + cl * dxyz[2];
    enu[2] =  cl * co * dxyz[0] + cl * so * dxyz[1] + sl * dxyz[2];
}

/* 从 RINEX 头部读取天线型号与序列号 */
static void rinex_ant_type(const char* filename, char* type, char* serial)
{
    FILE* fp = fopen(filename, "r");
    char line[1024], label[32];

    type[0] = '\0';
    serial[0] = '\0';
    if (!fp) return;

    while (fgets(line, sizeof(line), fp))
    {
        char* s;
        char* t;

        memset(label, 0, sizeof(label));
        if (strlen(line) >= 60) strncpy(label, line + 60, 31);
        s = label;
        while (*s == ' ') s++;
        t = s + strlen(s) - 1;
        while (t > s && *t <= ' ') *t-- = '\0';

        if (strcmp(s, "ANT # / TYPE") == 0)
        {
            char tmp[32];
            strncpy(serial, line, 20); serial[20] = '\0';
            strncpy(type, line + 20, 20); type[20] = '\0';

            s = serial; while (*s == ' ') s++; memmove(serial, s, strlen(s) + 1);
            t = serial + strlen(serial) - 1;
            while (t >= serial && *t == ' ') *t-- = '\0';

            strncpy(tmp, type, 20); tmp[20] = '\0';
            if (sscanf(tmp, "%20s", type) != 1) type[0] = '\0';
            break;
        }
        if (strcmp(s, "END OF HEADER") == 0) break;
    }
    fclose(fp);
}

/* 判断 PRN 是否在列表中 */
static int prn_in(const int* list, int n, int prn)
{
    int i;
    for (i = 0; i < n; i++) if (list[i] == prn) return 1;
    return 0;
}

/* 计算均值/标准差/RMS/最大绝对值/95% 分位 */
static int cmp_double(const void* a, const void* b)
{
    double x = *(const double*)a, y = *(const double*)b;
    if (x < y) return -1;
    if (x > y) return 1;
    return 0;
}

/* 统计区间 [i0, n)：偏移后调用 stat_basic */
static void stat_basic(const double* v, int n,
                       double* mean, double* stdv, double* rms,
                       double* vmax, double* p95);

static void stat_range(const double* v, int i0, int n,
                       double* mean, double* stdv, double* rms,
                       double* vmax, double* p95)
{
    if (i0 < 0) i0 = 0;
    if (i0 >= n) { *mean = *stdv = *rms = *vmax = *p95 = 0.0; return; }
    stat_basic(v + i0, n - i0, mean, stdv, rms, vmax, p95);
}

/* 首次连续 20 个历元满足判据的历元序号，-1 表示未达到 */
static int conv_epoch(const double* e, const double* nn, const double* u,
                      int n, double thres, int use_h)
{
    int i, j;
    for (i = 0; i + 20 < n; i++)
    {
        int ok = 1;
        for (j = 0; j < 20; j++)
        {
            double v;
            if (use_h) v = e[i + j] * e[i + j] + nn[i + j] * nn[i + j];
            else       v = e[i + j] * e[i + j] + nn[i + j] * nn[i + j]
                         + u[i + j] * u[i + j];
            if (v > thres * thres) { ok = 0; break; }
        }
        if (ok) return i;
    }
    return -1;
}

static void stat_basic(const double* v, int n,
                       double* mean, double* stdv, double* rms,
                       double* vmax, double* p95)
{
    static double buf[MAX_EPOCHS];
    double sum = 0.0, sum2 = 0.0, mx = 0.0;
    int i;

    *mean = *stdv = *rms = *vmax = *p95 = 0.0;
    if (!v || n <= 0) return;
    if (n > MAX_EPOCHS) n = MAX_EPOCHS;

    for (i = 0; i < n; i++)
    {
        buf[i] = fabs(v[i]);                /* 95% 分位按误差绝对值统计 */
        sum   += v[i];
        sum2  += v[i] * v[i];
        if (fabs(v[i]) > mx) mx = fabs(v[i]);
    }
    *mean = sum / n;
    *rms  = sqrt(sum2 / n);
    *stdv = sqrt(fabs(sum2 / n - (*mean) * (*mean)));
    *vmax = mx;

    qsort(buf, n, sizeof(double), cmp_double);
    *p95 = buf[(int)(0.95 * (n - 1))];
    return;
}

/* ================================ 主程序 ================================== */
int main(void)
{
    char ts[32];
    char ts0[32];
    char type[32], serial[32];
    char spp_time[32] = "";
    double approx[3] = { 0.0, 0.0, 0.0 };
    int approx_ok = 0;
    int have_r = 0, have_v = 0;
    int n_match = 0, n_ok = 0, n_fail = 0;
    int base_ready = 0;
    int spp_ok = 0;
    int prev_ref = 0;
    double prev_sow = 0.0;
    int n_ref_change = 0, n_slip = 0, n_screen = 0;
    double spp_err[3] = { 0.0, 0.0, 0.0 };
    double spp_pos[3] = { 0.0, 0.0, 0.0 };
    FILE* fout = NULL;
    FILE* fstat = NULL;
    ObsEpoch ep_ref, ep_rov;

    /* 非差残差累积 [站][C1 C2 L1 L2] */
    static double nd_sumsq[2][4];
    static long   nd_cnt[2];
    /* 双差残差累积 */
    double dd_sumsq_code = 0.0, dd_sumsq_phase = 0.0;
    long   dd_cnt_code = 0, dd_cnt_phase = 0;
    double sum_nsat = 0.0, sum_ncom = 0.0;

    SetConsoleOutputCP(65001);
    SetConsoleCP(65001);

    slip_init(&g_slip_ref);
    slip_init(&g_slip_rov);
    slip_reset_stat();

    printf("=================================================================\n");
    printf(" GNSS RTK 精密定位程序 (WUHN 参考站 / WUH2 流动站, GPS L1+L2)\n");
    printf(" 观测日期: 2024-09-30   采样: 30 s   高度角截止: %.0f deg\n", EL_MASK);
    printf("=================================================================\n");

    /* ---------------- 1. 数据准备 ---------------- */
    printf("[1/6] 读取广播星历 %s ...\n", NAV_FILE);
    if (rnx_nav_read(&g_nav, NAV_FILE) != 0)
    {
        printf("错误: 广播星历读取失败\n");
        return 1;
    }
    printf("      成功: %d 条 GPS 星历, Klobuchar 参数 %s\n",
           g_nav.n, g_nav.iono_valid ? "有效" : "无效(电离层改正置零)");

    printf("[2/6] 读取 SINEX 测站坐标与天线偏心 %s ...\n", SNX_FILE);
    if (snx_read(&g_snx, SNX_FILE) != 0)
    {
        printf("错误: SINEX 读取失败\n");
        return 1;
    }
    if (!arp_from_snx(&g_snx, REF_CODE, g_pos_ref, g_llh_ref))
    {
        printf("错误: SINEX 中未找到参考站 %s\n", REF_CODE);
        return 1;
    }
    if (!arp_from_snx(&g_snx, ROV_CODE, g_pos_rov, g_llh_rov))
    {
        printf("错误: SINEX 中未找到流动站 %s\n", ROV_CODE);
        return 1;
    }
    printf("      参考站 %s ARP = %13.4f %13.4f %13.4f\n",
           REF_CODE, g_pos_ref[0], g_pos_ref[1], g_pos_ref[2]);
    printf("      流动站 %s ARP = %13.4f %13.4f %13.4f\n",
           ROV_CODE, g_pos_rov[0], g_pos_rov[1], g_pos_rov[2]);

    printf("[3/6] 读取 ANTEX 天线相位中心 %s ...\n", ATX_FILE);
    if (atx_read(&g_atx, ATX_FILE) != 0)
    {
        printf("错误: ANTEX 读取失败\n");
        return 1;
    }
    printf("      成功: %d 条天线记录\n", g_atx.n);

    printf("[4/6] 读取 RINEX 头部信息与概略坐标 ...\n");
    rinex_ant_type(OBS_REF, type, serial);
    if (!atx_get_ant(&g_atx, type, serial, &g_ant_ref)
        && !atx_get_ant_by_type(&g_atx, type, &g_ant_ref))
    {
        printf("错误: ANTEX 中未找到参考站天线 %s\n", type);
        return 1;
    }
    printf("      参考站天线: %s (序列号 %s)\n", g_ant_ref.type, g_ant_ref.serial);

    rinex_ant_type(OBS_ROV, type, serial);
    if (!atx_get_ant(&g_atx, type, serial, &g_ant_rov)
        && !atx_get_ant_by_type(&g_atx, type, &g_ant_rov))
    {
        printf("错误: ANTEX 中未找到流动站天线 %s\n", type);
        return 1;
    }
    printf("      流动站天线: %s (序列号 %s)\n", g_ant_rov.type, g_ant_rov.serial);

    approx_ok = read_rinex_approx(OBS_ROV, approx);
    if (approx_ok)
        printf("      流动站概略坐标: %13.4f %13.4f %13.4f\n",
               approx[0], approx[1], approx[2]);
    else
    {
        printf("      警告: 未读到概略坐标, 以 SINEX 真值作为单点定位初值\n");
        approx[0] = g_pos_rov[0];
        approx[1] = g_pos_rov[1];
        approx[2] = g_pos_rov[2];
    }

    printf("[5/6] 打开观测文件 ...\n");
    if (rnx_obs_open(&g_obs_ref, OBS_REF) != 0)
    {
        printf("错误: 参考站观测文件打开失败 %s\n", OBS_REF);
        return 1;
    }
    if (rnx_obs_open(&g_obs_rov, OBS_ROV) != 0)
    {
        printf("错误: 流动站观测文件打开失败 %s\n", OBS_ROV);
        rnx_obs_close(&g_obs_ref);
        return 1;
    }
    printf("      %s (参考站), %s (流动站)\n", OBS_REF, OBS_ROV);

    fout = fopen(OUT_FILE, "w");
    if (!fout)
    {
        printf("错误: 无法创建 %s\n", OUT_FILE);
        return 1;
    }
    fstat = fopen(STAT_FILE, "w");
    if (!fstat)
    {
        printf("错误: 无法创建 %s\n", STAT_FILE);
        fclose(fout);
        return 1;
    }

    /* ---------------- 输出文件头 ---------------- */
    fprintf(fout, "# ====================================================================\n");
    fprintf(fout, "# GNSS RTK 精密定位程序 —— 逐历元解算结果\n");
    fprintf(fout, "# 参考站: %s    流动站: %s    观测日期: 2024-09-30 (DOY 274)\n",
            REF_CODE, ROV_CODE);
    fprintf(fout, "# 系统/频率: GPS L1 + L2    采样间隔: 30 s    高度角截止: %.0f deg\n",
            EL_MASK);
    fprintf(fout, "# 坐标基准: 天线参考点 ARP (SINEX 标记点坐标 + 天线偏心 UNE 归算)\n");
    fprintf(fout, "# 定位模式: 站间 + 星间双差, 卡尔曼滤波浮点解(位置 + 双差模糊度)\n");
    fprintf(fout, "# --------------------------------------------------------------------\n");
    fprintf(fout, "# EPOCH 行: 时间 / 可见卫星数 / 公共卫星数 / 参考星 / 双差卫星数 /\n");
    fprintf(fout, "#           流动站 XYZ 估值(m) / 相对真值的 ENU 误差(m) / 位置标准差(m)\n");
    fprintf(fout, "# SAT   行: 卫星 PRN / 高度角 / 方位角 / 双差伪距与载波验后残差(m) /\n");
    fprintf(fout, "#           双差模糊度估值(周); 参考星以 REF 1 标识(残差与模糊度无定义)\n");
    fprintf(fout, "# --------------------------------------------------------------------\n");
    fflush(fout);

    /* ---------------- 2. 历元循环 ---------------- */
    printf("[6/6] 历元循环处理 (RTK 双差卡尔曼滤波) ...\n");

    for (;;)
    {
        int i, k;
        int nr, nv, nc = 0, nslip = 0;
        int common[RTK_MAX_SAT];
        int slip_prn[RTK_MAX_SAT];
        int amb_ok[RTK_MAX_SAT + 1];
        double sow_r, sow_v, sow, dt;
        double enu[3];

        if (!have_r)
        {
            if (rnx_obs_read_epoch(&g_obs_ref, &ep_ref) != 1) break;
            have_r = 1;
        }
        if (!have_v)
        {
            if (rnx_obs_read_epoch(&g_obs_rov, &ep_rov) != 1) break;
            have_v = 1;
        }

        sow_r = ep_sow(&ep_ref);
        sow_v = ep_sow(&ep_rov);

        if (sow_r < sow_v - EPOCH_TOL) { have_r = 0; continue; }   /* 参考站落后 */
        if (sow_v < sow_r - EPOCH_TOL) { have_v = 0; continue; }   /* 流动站落后 */

        /* ---- 历元对齐, 开始处理(先消耗两站历元标志, 后续 continue 均安全) ---- */
        have_r = have_v = 0;
        sow = sow_r;
        n_match++;
        gc_epoch_str(ts, ep_ref.year, ep_ref.month, ep_ref.day,
                     ep_ref.hour, ep_ref.minute, ep_ref.second);

        /* ---- 流动站初始坐标: 首历元伪距单点定位(DF-SPP) ---- */
        if (!base_ready)
        {
            PPPResult spp;
            double xyz0[3] = { approx[0], approx[1], approx[2] };
            int ok = dfpp_spp_solve(&g_nav, &ep_rov, xyz0, &spp);

            if (ok && spp.x == spp.x && spp.y == spp.y && spp.z == spp.z)
            {
                g_base[0] = spp.x; g_base[1] = spp.y; g_base[2] = spp.z;
                spp_pos[0] = spp.x; spp_pos[1] = spp.y; spp_pos[2] = spp.z;
                spp_err[0] = spp.x - g_pos_rov[0];
                spp_err[1] = spp.y - g_pos_rov[1];
                spp_err[2] = spp.z - g_pos_rov[2];
                spp_ok = 1;
                kal_init(POS_PRIOR_SIGMA);
                base_ready = 1;
                strcpy(spp_time, ts);
                printf("      首历元 %s 单点定位成功: 卫星数 %d, PDOP %.2f\n",
                       spp_time, spp.nsat, spp.pdop);
            }
            else if (n_match > 10)
            {
                /* 连续多历元单点定位失败: 退化使用文件头概略坐标 */
                g_base[0] = approx[0];
                g_base[1] = approx[1];
                g_base[2] = approx[2];
                kal_init(POS_PRIOR_SIGMA);
                base_ready = 1;
                printf("      警告: 单点定位失败, 采用 RINEX 概略坐标作为线性化参考点\n");
            }
            else
            {
                continue;                       /* 本历元跳过, 继续尝试 */
            }
            gc_xyz2llh(g_base, g_base_llh);
        }

#if DIAG_FIX_POS
        kal_fix_position(1);
#endif

#if DIAG_BASE_TRUTH
        /* 检核模式: 线性化参考点取 SINEX 真值 */
        g_base[0] = g_pos_rov[0];
        g_base[1] = g_pos_rov[1];
        g_base[2] = g_pos_rov[2];
        gc_xyz2llh(g_base, g_base_llh);
#endif

        /* ---- 非差观测模型: 两站 ---- */
        nr = nd_process_station(&g_nav, &g_atx, &ep_ref,
                                g_pos_ref, g_llh_ref,
                                DIAG_NO_RCV_ANT ? NULL : &g_ant_ref, g_sr_ref);
        nv = nd_process_station(&g_nav, &g_atx, &ep_rov,
                                g_base, g_base_llh,
                                DIAG_NO_RCV_ANT ? NULL : &g_ant_rov, g_sr_rov);
        if (nr < 2 || nv < 2) { n_fail++; continue; }

        /* ---- 公共星列表(两站均可见且高度角大于截止角) ---- */
        for (i = 0; i < nr; i++)
        {
            int s = g_sr_ref[i].prn;
            for (k = 0; k < nv; k++)
            {
                if (g_sr_rov[k].prn != s) continue;
                if (g_sr_ref[i].el <= EL_MASK || g_sr_rov[k].el <= EL_MASK) continue;
                common[nc++] = s;
                break;
            }
        }
        if (nc < 2) { n_fail++; continue; }

        /* ---- 周跳探测(GF + MW 组合, 两站分别探测后取并集) ---- */
        for (i = 0; i < nr; i++)
            if (slip_check(&g_slip_ref, g_sr_ref[i].prn,
                           g_sr_ref[i].L1, g_sr_ref[i].L2,
                           g_sr_ref[i].C1, g_sr_ref[i].C2))
            {
                if (!prn_in(slip_prn, nslip, g_sr_ref[i].prn))
                    slip_prn[nslip++] = g_sr_ref[i].prn;
            }
        for (i = 0; i < nv; i++)
            if (slip_check(&g_slip_rov, g_sr_rov[i].prn,
                           g_sr_rov[i].L1, g_sr_rov[i].L2,
                           g_sr_rov[i].C1, g_sr_rov[i].C2))
            {
                if (!prn_in(slip_prn, nslip, g_sr_rov[i].prn))
                    slip_prn[nslip++] = g_sr_rov[i].prn;
            }

        /* ---- 中断弧段: 连续多个历元不在公共星中的卫星, 模糊度状态失效 ----
         * 说明: 高度角在截止角附近抖动时卫星会短暂进出公共星集合, 若立即
         *       作废其模糊度会频繁丢失连续弧段信息; 故连续缺失 MISS_INVALID
         *       个历元以上(约 2 min)才判定弧段真正中断。                    */
        for (k = 1; k <= RTK_MAX_SAT; k++)
        {
            if (prn_in(common, nc, k)) { g_miss[k] = 0; continue; }
            if (g_miss[k] < 10000) g_miss[k]++;
            if (g_miss[k] == MISS_INVALID)
            {
                slip_invalidate(&g_slip_ref, k);
                slip_invalidate(&g_slip_rov, k);
                kal_invalidate_prn(k);
            }
        }

        /* ---- 接收机钟差扣除 + 非差残差统计 ---- */
        {
            double mC1r = 0, mC2r = 0, mL1r = 0, mL2r = 0;
            double mC1v = 0, mC2v = 0, mL1v = 0, mL2v = 0;

            for (i = 0; i < nr; i++)
            {
                double w = prn_in(common, nc, g_sr_ref[i].prn) ? 1.0 : 0.0;
                mC1r += w * g_sr_ref[i].resC1;
                mC2r += w * g_sr_ref[i].resC2;
                mL1r += w * g_sr_ref[i].resL1;
                mL2r += w * g_sr_ref[i].resL2;
            }
            for (i = 0; i < nv; i++)
            {
                double w = prn_in(common, nc, g_sr_rov[i].prn) ? 1.0 : 0.0;
                mC1v += w * g_sr_rov[i].resC1;
                mC2v += w * g_sr_rov[i].resC2;
                mL1v += w * g_sr_rov[i].resL1;
                mL2v += w * g_sr_rov[i].resL2;
            }
            mC1r /= nc; mC2r /= nc; mL1r /= nc; mL2r /= nc;
            mC1v /= nc; mC2v /= nc; mL1v /= nc; mL2v /= nc;

            for (i = 0; i < nr; i++)
            {
                int hit = prn_in(common, nc, g_sr_ref[i].prn);
                g_sr_ref[i].resC1 -= mC1r; g_sr_ref[i].resC2 -= mC2r;
                g_sr_ref[i].resL1 -= mL1r; g_sr_ref[i].resL2 -= mL2r;
                if (!hit) continue;             /* 仅统计参与双差的公共卫星 */
                nd_sumsq[0][0] += g_sr_ref[i].resC1 * g_sr_ref[i].resC1;
                nd_sumsq[0][1] += g_sr_ref[i].resC2 * g_sr_ref[i].resC2;
                nd_sumsq[0][2] += g_sr_ref[i].resL1 * g_sr_ref[i].resL1;
                nd_sumsq[0][3] += g_sr_ref[i].resL2 * g_sr_ref[i].resL2;
                nd_cnt[0]++;
            }
            for (i = 0; i < nv; i++)
            {
                int hit = prn_in(common, nc, g_sr_rov[i].prn);
                g_sr_rov[i].resC1 -= mC1v; g_sr_rov[i].resC2 -= mC2v;
                g_sr_rov[i].resL1 -= mL1v; g_sr_rov[i].resL2 -= mL2v;
                if (!hit) continue;
                nd_sumsq[1][0] += g_sr_rov[i].resC1 * g_sr_rov[i].resC1;
                nd_sumsq[1][1] += g_sr_rov[i].resC2 * g_sr_rov[i].resC2;
                nd_sumsq[1][2] += g_sr_rov[i].resL1 * g_sr_rov[i].resL1;
                nd_sumsq[1][3] += g_sr_rov[i].resL2 * g_sr_rov[i].resL2;
                nd_cnt[1]++;
            }
        }

        /* ---- 双差观测模型 ---- */
        for (k = 0; k <= RTK_MAX_SAT; k++) amb_ok[k] = kal_amb_valid(k);
        if (!dd_build(g_sr_ref, nr, g_sr_rov, nv, common, nc, amb_ok, prev_ref, &g_dm))
        {
            n_fail++;
            continue;
        }

        /* ---- 模糊度状态维护 + 时间预测 + 量测更新 ---- */
        {
            int ref_slip = prn_in(slip_prn, nslip, g_dm.ref_prn);
            int ref_changed = (prev_ref > 0 && prev_ref != g_dm.ref_prn);

            if (ref_changed) n_ref_change++;
            n_slip += nslip;

            kal_amb_maint(&g_dm, ref_slip, ref_changed, slip_prn, nslip);

            /* 相位预测量粗差筛选(周跳探测兜底) */
            n_screen += kal_screen_phase(&g_dm);

            dt = prev_sow > 0.0 ? (sow - prev_sow) : 0.0;
            if (dt < 0.0 || dt > 300.0) dt = 30.0;
            kal_predict(dt);

            if (!kal_update(&g_dm))
            {
                n_fail++;
                printf("      警告: %s 滤波更新数值失败, 跳过\n", ts);
                continue;
            }
        }

        /* ---- 历元解算结果 ---- */
        {
            double xyz[3], dxyz[3], sig[3];
            int o;

            xyz[0] = g_base[0] + kal_state(0);
            xyz[1] = g_base[1] + kal_state(1);
            xyz[2] = g_base[2] + kal_state(2);

            dxyz[0] = xyz[0] - g_pos_rov[0];
            dxyz[1] = xyz[1] - g_pos_rov[1];
            dxyz[2] = xyz[2] - g_pos_rov[2];
            xyz2enu(g_llh_rov, dxyz, enu);

            sig[0] = sqrt(fabs(kal_var(0)));
            sig[1] = sqrt(fabs(kal_var(1)));
            sig[2] = sqrt(fabs(kal_var(2)));

            fprintf(fout, "EPOCH %s NSAT %d NCOM %d REF G%02d NDD %d "
                          "XYZ %.4f %.4f %.4f ENU %.4f %.4f %.4f "
                          "SIG %.4f %.4f %.4f\n",
                    ts, ep_ref.sat_num, nc, g_dm.ref_prn, g_dm.m,
                    xyz[0], xyz[1], xyz[2],
                    enu[0], enu[1], enu[2],
                    sig[0], sig[1], sig[2]);

            /* 卫星通道结果: 公共星全部输出(参考星标注 REF 1) */
            for (o = 0; o < g_dm.m; o++)
            {
                int prn = g_dm.prn[o];
                int slot = kal_slot_of(prn);
                const SatRes* R = NULL;
                const SatRes* V = NULL;
                double el = 0.0, az = 0.0;

                for (i = 0; i < nr; i++) if (g_sr_ref[i].prn == prn) { R = &g_sr_ref[i]; break; }
                for (i = 0; i < nv; i++) if (g_sr_rov[i].prn == prn) { V = &g_sr_rov[i]; break; }
                if (!R || !V) continue;

                el = 0.5 * (R->el + V->el);
                az = V->az;

                fprintf(fout, "SAT %s G%02d EL %.2f AZ %.2f "
                              "VC1 %.4f VC2 %.4f VL1 %.4f VL2 %.4f "
                              "N1 %.3f N2 %.3f\n",
                        ts, prn, el, az,
                        kal_resid(o), kal_resid(g_dm.m + o),
                        kal_resid(2 * g_dm.m + o), kal_resid(3 * g_dm.m + o),
                        slot >= 0 ? kal_state(3 + 2 * slot) : 0.0,
                        slot >= 0 ? kal_state(3 + 2 * slot + 1) : 0.0);

                dd_sumsq_code  += kal_resid(o) * kal_resid(o);
                dd_sumsq_code  += kal_resid(g_dm.m + o) * kal_resid(g_dm.m + o);
                dd_sumsq_phase += kal_resid(2 * g_dm.m + o) * kal_resid(2 * g_dm.m + o);
                dd_sumsq_phase += kal_resid(3 * g_dm.m + o) * kal_resid(3 * g_dm.m + o);
                dd_cnt_code  += 2;
                dd_cnt_phase += 2;
            }

            /* 参考星(仅记录高度角与方位角, 供可见性分析) */
            {
                const SatRes* R = NULL;
                const SatRes* V = NULL;
                for (i = 0; i < nr; i++)
                    if (g_sr_ref[i].prn == g_dm.ref_prn) { R = &g_sr_ref[i]; break; }
                for (i = 0; i < nv; i++)
                    if (g_sr_rov[i].prn == g_dm.ref_prn) { V = &g_sr_rov[i]; break; }
                if (R && V)
                    fprintf(fout, "SAT %s G%02d EL %.2f AZ %.2f REF 1\n",
                            ts, g_dm.ref_prn,
                            0.5 * (R->el + V->el), V->az);
            }

            /* 统计累积 */
            if (n_ok < MAX_EPOCHS)
            {
                st_sow[n_ok] = sow;
                st_e[n_ok] = enu[0];
                st_n[n_ok] = enu[1];
                st_u[n_ok] = enu[2];
                st_se[n_ok] = sig[0];
                st_sn[n_ok] = sig[1];
                st_su[n_ok] = sig[2];
                st_nsat[n_ok] = g_dm.m + 1;
            }
            n_ok++;
            sum_nsat += g_dm.m + 1;
            sum_ncom += nc;
        }

        prev_ref = g_dm.ref_prn;
        prev_sow = sow;

        if (n_match % 240 == 0)
            printf("      已处理 %4d 个历元 (成功 %4d)  %s\n",
                   n_match, n_ok, ts);
    }

    rnx_obs_close(&g_obs_ref);
    rnx_obs_close(&g_obs_rov);
    fclose(fout);

    /* ---------------- 3. 统计与报告 ---------------- */
    {
        double meanE, stdE, rmsE, maxE, p95E;
        double meanN, stdN, rmsN, maxN, p95N;
        double meanU, stdU, rmsU, maxU, p95U;
        double rmsH, rms3d;
        int nstat = n_ok < MAX_EPOCHS ? n_ok : MAX_EPOCHS;
        double final_xyz[3], final_dxyz[3], final_enu[3];
        int n_conv = -1;
        int i;

        stat_basic(st_e, nstat, &meanE, &stdE, &rmsE, &maxE, &p95E);
        stat_basic(st_n, nstat, &meanN, &stdN, &rmsN, &maxN, &p95N);
        stat_basic(st_u, nstat, &meanU, &stdU, &rmsU, &maxU, &p95U);

        rmsH  = sqrt(rmsE * rmsE + rmsN * rmsN);
        rms3d = sqrt(rmsE * rmsE + rmsN * rmsN + rmsU * rmsU);

        final_xyz[0] = g_base[0] + kal_state(0);
        final_xyz[1] = g_base[1] + kal_state(1);
        final_xyz[2] = g_base[2] + kal_state(2);
        final_dxyz[0] = final_xyz[0] - g_pos_rov[0];
        final_dxyz[1] = final_xyz[1] - g_pos_rov[1];
        final_dxyz[2] = final_xyz[2] - g_pos_rov[2];
        xyz2enu(g_llh_rov, final_dxyz, final_enu);

        /* 收敛判据: 连续 20 个历元水平误差均小于 0.20 m */
        for (i = 0; i + 20 < nstat; i++)
        {
            int j, ok = 1;
            for (j = 0; j < 20; j++)
            {
                double e2 = st_e[i + j] * st_e[i + j]
                          + st_n[i + j] * st_n[i + j];
                if (e2 > 0.20 * 0.20) { ok = 0; break; }
            }
            if (ok) { n_conv = i; break; }
        }

        fprintf(fstat, "=====================================================================\n");
        fprintf(fstat, " GNSS RTK 精密定位程序 —— 解算统计报告\n");
        fprintf(fstat, "=====================================================================\n");
        fprintf(fstat, " [1] 输入数据\n");
        fprintf(fstat, "     参考站观测   : %s\n", OBS_REF);
        fprintf(fstat, "     流动站观测   : %s\n", OBS_ROV);
        fprintf(fstat, "     广播星历     : %s (%d 条 GPS 星历)\n", NAV_FILE, g_nav.n);
        fprintf(fstat, "     测站坐标     : %s\n", SNX_FILE);
        fprintf(fstat, "     天线相位中心 : %s (%d 条天线记录)\n", ATX_FILE, g_atx.n);
        fprintf(fstat, "\n [2] 处理配置\n");
        fprintf(fstat, "     处理系统     : GPS (L1 %.2f MHz / L2 %.2f MHz)\n",
                GC_F1 / 1e6, GC_F2 / 1e6);
        fprintf(fstat, "     观测类型     : 双频伪距 C1/C2 + 双频载波 L1/L2\n");
        fprintf(fstat, "     采样间隔     : 30 s;  高度角截止: %.0f deg\n", EL_MASK);
        fprintf(fstat, "     定位模式     : 站间+星间双差, 卡尔曼滤波浮点解\n");
        fprintf(fstat, "     状态参数     : 位置改正量 3 + 双差模糊度 2m (按 PRN 注册槽位)\n");
        fprintf(fstat, "     伪距/载波 sigma0: %.2f m / %.4f m\n", DD_SIGP0, DD_SIGL0);
        fprintf(fstat, "\n [3] 历元处理统计\n");
        fprintf(fstat, "     两站对齐历元数     : %d\n", n_match);
        fprintf(fstat, "     成功解算历元数     : %d\n", n_ok);
        fprintf(fstat, "     失败/跳过历元数    : %d\n", n_fail);
        fprintf(fstat, "     解算成功率         : %.2f %%\n",
                n_match > 0 ? 100.0 * n_ok / n_match : 0.0);
        fprintf(fstat, "     平均公共(双差)卫星数 : %.2f\n", n_ok > 0 ? sum_ncom / n_ok : 0.0);
        fprintf(fstat, "     参考星切换次数     : %d\n", n_ref_change);
        fprintf(fstat, "     周跳/新弧段标记数  : %d\n", n_slip);
        fprintf(fstat, "     相位兜底重置次数   : %d\n", n_screen);
        fprintf(fstat, "\n [4] 流动站初始坐标(首历元双频伪距单点定位)\n");
        if (spp_ok)
        {
            double se[3];
            xyz2enu(g_llh_rov, spp_err, se);
            fprintf(fstat, "     单点定位历元       : %s\n", spp_time);
            fprintf(fstat, "     单点定位坐标 XYZ   : %.4f %.4f %.4f (m)\n",
                    spp_pos[0], spp_pos[1], spp_pos[2]);
            fprintf(fstat, "     相对真值误差 ENU   : %.3f %.3f %.3f (m)\n",
                    se[0], se[1], se[2]);
        }
        else
        {
            fprintf(fstat, "     单点定位失败, 使用 RINEX 概略坐标作为初值\n");
        }
        fprintf(fstat, "     滤波线性化参考点   : %.4f %.4f %.4f (m)\n",
                g_base[0], g_base[1], g_base[2]);

        fprintf(fstat, "\n [5] RTK 定位精度 (相对 SINEX 天线参考点真值, 全部 %d 个历元)\n", nstat);
        fprintf(fstat, "     %-6s %12s %12s %12s %12s %12s\n",
                "方向", "均值(m)", "标准差(m)", "RMS(m)", "最大(m)", "95%(m)");
        fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                "E", meanE, stdE, rmsE, maxE, p95E);
        fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                "N", meanN, stdN, rmsN, maxN, p95N);
        fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                "U", meanU, stdU, rmsU, maxU, p95U);
        fprintf(fstat, "     水平(H) RMS = %.4f m;  三维(3D) RMS = %.4f m\n", rmsH, rms3d);
        fprintf(fstat, "     最终历元坐标 XYZ = %.4f %.4f %.4f (m)\n",
                final_xyz[0], final_xyz[1], final_xyz[2]);
        fprintf(fstat, "     最终历元误差 ENU = %.4f %.4f %.4f (m); 三维 %.4f m\n",
                final_enu[0], final_enu[1], final_enu[2],
                sqrt(final_enu[0] * final_enu[0] + final_enu[1] * final_enu[1]
                   + final_enu[2] * final_enu[2]));

        fprintf(fstat, "\n [6] 收敛性能 (判据: 连续 20 个历元满足给定误差限)\n");
        {
            int c_h20 = conv_epoch(st_e, st_n, st_u, nstat, 0.20, 1);
            int c_h10 = conv_epoch(st_e, st_n, st_u, nstat, 0.10, 1);
            int c_3d = conv_epoch(st_e, st_n, st_u, nstat, 0.20, 0);

            if (c_h20 >= 0)
                fprintf(fstat, "     水平误差 < 0.20 m 起始历元 : 第 %d 个 (约 %.1f min)\n",
                        c_h20 + 1, (c_h20 + 1) * 30.0 / 60.0);
            else
                fprintf(fstat, "     水平误差 < 0.20 m : 未达到\n");
            if (c_h10 >= 0)
                fprintf(fstat, "     水平误差 < 0.10 m 起始历元 : 第 %d 个 (约 %.1f min)\n",
                        c_h10 + 1, (c_h10 + 1) * 30.0 / 60.0);
            else
                fprintf(fstat, "     水平误差 < 0.10 m : 未达到\n");
            if (c_3d >= 0)
                fprintf(fstat, "     三维误差 < 0.20 m 起始历元 : 第 %d 个 (约 %.1f min)\n",
                        c_3d + 1, (c_3d + 1) * 30.0 / 60.0);
            else
                fprintf(fstat, "     三维误差 < 0.20 m : 未达到\n");
        }

        /* 稳态精度: 最后 6 小时(其余时段包含滤波收敛过程与参考星切换过渡) */
        {
            int i0 = 0, i;
            double mE, sE, rE, xE, pE, mN, sN, rN, xN, pN, mU, sU, rU, xU, pU;
            double hR, dR;

            for (i = 0; i < nstat; i++)
                if (st_sow[i] - st_sow[0] >= 18 * 3600.0) { i0 = i; break; }

            stat_range(st_e, i0, nstat, &mE, &sE, &rE, &xE, &pE);
            stat_range(st_n, i0, nstat, &mN, &sN, &rN, &xN, &pN);
            stat_range(st_u, i0, nstat, &mU, &sU, &rU, &xU, &pU);
            hR = sqrt(rE * rE + rN * rN);
            dR = sqrt(rE * rE + rN * rN + rU * rU);

            fprintf(fstat, "\n [7] 稳态精度 (最后 6 小时, %d 个历元)\n", nstat - i0);
            fprintf(fstat, "     %-6s %12s %12s %12s %12s %12s\n",
                    "方向", "均值(m)", "标准差(m)", "RMS(m)", "最大(m)", "95%(m)");
            fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                    "E", mE, sE, rE, xE, pE);
            fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                    "N", mN, sN, rN, xN, pN);
            fprintf(fstat, "     %-6s %12.4f %12.4f %12.4f %12.4f %12.4f\n",
                    "U", mU, sU, rU, xU, pU);
            fprintf(fstat, "     水平(H) RMS = %.4f m;  三维(3D) RMS = %.4f m\n", hR, dR);
        }

        fprintf(fstat, "\n [8] 观测残差统计\n");
        fprintf(fstat, "     双差伪距验后残差 RMS : %.4f m (样本 %ld)\n",
                dd_cnt_code > 0 ? sqrt(dd_sumsq_code / dd_cnt_code) : 0.0, dd_cnt_code);
        fprintf(fstat, "     双差载波验后残差 RMS : %.4f m (样本 %ld)\n",
                dd_cnt_phase > 0 ? sqrt(dd_sumsq_phase / dd_cnt_phase) : 0.0, dd_cnt_phase);
        fprintf(fstat, "     非差 C1 残差 RMS(参考站/流动站) : %.3f / %.3f m\n",
                nd_cnt[0] > 0 ? sqrt(nd_sumsq[0][0] / nd_cnt[0]) : 0.0,
                nd_cnt[1] > 0 ? sqrt(nd_sumsq[1][0] / nd_cnt[1]) : 0.0);
        fprintf(fstat, "     非差 L1 残差 RMS(参考站/流动站) : %.3f / %.3f m\n",
                nd_cnt[0] > 0 ? sqrt(nd_sumsq[0][2] / nd_cnt[0]) : 0.0,
                nd_cnt[1] > 0 ? sqrt(nd_sumsq[1][2] / nd_cnt[1]) : 0.0);
        fprintf(fstat, "     注: 非差残差已扣除接收机钟差均值, 但仍包含电离层模型误差(数米)\n");
        fprintf(fstat, "         与载波模糊度; 这些公共误差在站间+星间双差中基本抵消。\n");

        {
            long n_newarc = 0, n_gf1 = 0, n_gf2 = 0, n_mw = 0;
            slip_get_stat(&n_newarc, &n_gf1, &n_gf2, &n_mw);
            fprintf(fstat, "\n [9] 周跳探测统计 (GF 一阶/二阶 + MW 组合, 两站合计)\n");
            fprintf(fstat, "     新弧段(卫星升起/中断后重现) : %ld\n", n_newarc);
            fprintf(fstat, "     几何无关组合一阶差分触发   : %ld\n", n_gf1);
            fprintf(fstat, "     几何无关组合二阶差分触发   : %ld\n", n_gf2);
            fprintf(fstat, "     Melbourne-Wübbena 触发     : %ld\n", n_mw);
        }

        fprintf(fstat, "\n [10] 说明\n");
        fprintf(fstat, "     - 坐标基准为天线参考点(ARP), 由 SINEX 标记点坐标与天线偏心\n");
        fprintf(fstat, "       UNE 分量归算; 载波相位已做天线相位中心(PCO+PCV)改正。\n");
        fprintf(fstat, "     - 定位结果为双差浮点解; 模糊度固定(整数解)未在本程序实现,\n");
        fprintf(fstat, "       可作为下一步工作(见实验报告)。\n");
        fprintf(fstat, "=====================================================================\n");
        fclose(fstat);

        /* 控制台摘要 */
        printf("\n---------------- 解算完成 ----------------\n");
        printf(" 对齐历元 %d, 成功 %d, 成功率 %.2f %%\n", n_match, n_ok,
               n_match > 0 ? 100.0 * n_ok / n_match : 0.0);
        printf(" ENU RMS : %.4f / %.4f / %.4f m\n", rmsE, rmsN, rmsU);
        printf(" 水平 RMS: %.4f m   三维 RMS: %.4f m\n", rmsH, rms3d);
        printf(" 最终 ENU 误差: %.4f %.4f %.4f m\n",
               final_enu[0], final_enu[1], final_enu[2]);
        if (n_conv >= 0)
            printf(" 水平误差<0.2m 起始历元: 第 %d 个 (约 %.1f min)\n",
                   n_conv + 1, (n_conv + 1) * 30.0 / 60.0);
        printf(" 输出文件: %s , %s\n", OUT_FILE, STAT_FILE);
        printf("------------------------------------------\n");
        (void)ts0;
    }

    atx_clear(&g_atx);
    return 0;
}
