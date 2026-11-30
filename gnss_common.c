#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * gnss_common.c —— GNSS RTK 公共基础模块实现
 * ----------------------------------------------------------------------------
 * 算法来源：与前期实验(02/03/04)中已验证的实现保持一致：
 *   - 广播星历卫星位置/钟差：开普勒根数演化 + 9 项摄动改正 + 相对论钟改正
 *   - Sagnac 地球自转改正：将发射时刻卫星坐标旋至接收时刻坐标系
 *   - 对流层：Saastamoinen 模型(标准大气、相对湿度 50%、1/sin(el) 映射)
 *   - 电离层：Klobuchar 模型(广播星历 GPSA/GPSB 系数)
 *   - 天线相位中心：PCO 在视线方向投影 + PCV 按方位角/天顶角插值
 * 语言标准：纯 C（无任何外部依赖库）
 * ========================================================================== */
#include "gnss_common.h"

#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ============================== 向量与文本 ================================ */
double gc_dot3(const double a[3], const double b[3])
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

double gc_norm3(const double a[3])
{
    return sqrt(gc_dot3(a, a));
}

void gc_epoch_str(char* buf, int y, int mo, int d, int h, int mi, double s)
{
    if (!buf) return;
    sprintf(buf, "%04d-%02d-%02d %02d:%02d:%06.3f", y, mo, d, h, mi, s);
}

/* ============================== 矩阵求逆 ================================== */
/* 高斯-约当消元求逆，列主元选取；工作缓冲区为静态区(约 240KB)以避免栈溢出 */
int gc_mat_inv(int n, double A[][RTK_MAX_OBS], double inv[][RTK_MAX_OBS])
{
    static double W[RTK_MAX_OBS][2 * RTK_MAX_OBS];
    int i, j, k;

    if (!A || !inv || n < 1 || n > RTK_MAX_OBS) return 0;

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
        {
            W[i][j]     = A[i][j];
            W[i][j + n] = (i == j) ? 1.0 : 0.0;
        }

    for (j = 0; j < n; j++)
    {
        int p = j;
        for (i = j + 1; i < n; i++)
            if (fabs(W[i][j]) > fabs(W[p][j])) p = i;

        double piv = W[p][j];
        if (!(piv == piv) || fabs(piv) < 1e-18) return 0;   /* 奇异 */

        if (p != j)
            for (k = 0; k < 2 * n; k++)
            {
                double t = W[p][k];
                W[p][k] = W[j][k];
                W[j][k] = t;
            }

        for (k = 0; k < 2 * n; k++) W[j][k] /= piv;

        for (i = 0; i < n; i++)
        {
            double q;
            if (i == j) continue;
            q = W[i][j];
            if (fabs(q) < 1e-20) continue;
            for (k = 0; k < 2 * n; k++) W[i][k] -= q * W[j][k];
        }
    }

    for (i = 0; i < n; i++)
        for (j = 0; j < n; j++)
            inv[i][j] = W[i][j + n];
    return 1;
}

/* ============================ 坐标与角度 ================================== */
void gc_xyz2llh(const double xyz[3], double llh[3])
{
    const double a  = 6378137.0;              /* WGS84 长半轴 (m)   */
    const double f  = 1.0 / 298.257223563;    /* WGS84 扁率         */
    const double e2 = f * (2.0 - f);
    double p, lon, lat, h;
    int i;

    p   = sqrt(xyz[0] * xyz[0] + xyz[1] * xyz[1]);
    lon = atan2(xyz[1], xyz[0]);
    lat = atan2(xyz[2], p * (1.0 - e2));
    h   = 0.0;

    if (p < 1e-9)                             /* 极点附近特殊处理 */
    {
        llh[0] = (xyz[2] >= 0.0) ? 0.5 * GC_PI : -0.5 * GC_PI;
        llh[1] = 0.0;
        llh[2] = fabs(xyz[2]) - a * (1.0 - f);
        return;
    }

    for (i = 0; i < 10; i++)
    {
        double sl = sin(lat);
        double N  = a / sqrt(1.0 - e2 * sl * sl);
        h   = p / cos(lat) - N;
        lat = atan2(xyz[2], p * (1.0 - e2 * N / (N + h)));
    }
    llh[0] = lat;
    llh[1] = lon;
    llh[2] = h;
}

void gc_azel(const double llh[3], const double pos_rcv[3],
             const double pos_sat[3], double* el, double* az)
{
    double d[3], ex[3], ey[3], ez[3];
    double lat = llh[0], lon = llh[1];
    double sl, cl, so, co;
    double ee, nn, uu, hh;
    int i;

    for (i = 0; i < 3; i++) d[i] = pos_sat[i] - pos_rcv[i];

    sl = sin(lat); cl = cos(lat);
    so = sin(lon); co = cos(lon);
    ex[0] = -so;        ex[1] = co;        ex[2] = 0.0;   /* 东向 */
    ey[0] = -sl * co;   ey[1] = -sl * so;  ey[2] = cl;    /* 北向 */
    ez[0] =  cl * co;   ez[1] =  cl * so;  ez[2] = sl;    /* 天向 */

    ee = gc_dot3(d, ex);
    nn = gc_dot3(d, ey);
    uu = gc_dot3(d, ez);
    hh = sqrt(ee * ee + nn * nn);

    *el = atan2(uu, hh) * GC_R2D;
    *az = atan2(ee, nn) * GC_R2D;
    if (*az < 0.0) *az += 360.0;
}

/* ============================== 误差模型 ================================== */
double gc_trop_saas(const double llh[3], double el_deg)
{
    double lat = llh[0], h = llh[2];
    double el  = el_deg * GC_D2R;
    double P, T, RH, e, den, zhd, zwd, ztd;

    if (el < 0.05) el = 0.05;                /* 极低高度角保护 */

    P  = 1013.25;                            /* 气压 (hPa)      */
    T  = 15.0;                               /* 温度 (℃)        */
    RH = 50.0;                               /* 相对湿度 (%)    */
    e  = 6.108 * exp((17.15 * T) / (T + 238.7)) * RH / 100.0;

    den = 1.0 - 0.00266 * cos(2.0 * lat) - 0.00000028 * h;
    zhd = 0.0022768 * P / den;                                     /* 天顶干延迟 */
    zwd = 0.002277 * (1255.0 / (T + 273.15) + 0.05) * e / den;      /* 天顶湿延迟 */
    ztd = zhd + zwd;

    return ztd / sin(el);
}

double gc_iono_klob(const NavData* nav, double t_sow, const double llh[3],
                    double el_deg, double az_deg)
{
    const double* a;
    const double* b;
    double el, az, lat, lon, psi, phi_i, lam_i, phi_m, tloc, per, x, amp, F, iz;

    if (!nav || !nav->iono_valid) return 0.0;

    a = nav->iono_alpha;
    b = nav->iono_beta;

    el  = el_deg * GC_D2R;
    az  = az_deg * GC_D2R;
    lat = llh[0];
    lon = llh[1];

    psi   = 0.0137 / (el / GC_PI + 0.11) - 0.022;
    phi_i = lat + psi * cos(az);
    if (phi_i > 0.416)  phi_i = 0.416;
    if (phi_i < -0.416) phi_i = -0.416;
    lam_i = lon + psi * sin(az) / cos(phi_i);
    phi_m = phi_i + 0.064 * cos(lam_i - 1.617);

    tloc = 4.32e4 * lam_i + t_sow;
    tloc -= 86400.0 * floor(tloc / 86400.0);

    per = b[0] + b[1] * phi_m + b[2] * phi_m * phi_m
        + b[3] * phi_m * phi_m * phi_m;
    if (per < 72000.0) per = 72000.0;

    x   = 2.0 * GC_PI * (tloc - 50400.0) / per;
    amp = a[0] + a[1] * phi_m + a[2] * phi_m * phi_m
        + a[3] * phi_m * phi_m * phi_m;
    if (amp < 0.0) amp = 0.0;

    F = 1.0 + 16.0 * pow(0.53 - el / GC_PI, 3.0);
    if (fabs(x) > 1.57) iz = F * 5.0e-9;
    else iz = F * (5.0e-9 + amp * (1.0 - x * x / 2.0 + pow(x, 4.0) / 24.0));

    return iz * GC_C;
}

double gc_ant_corr(const AtxAntenna* ant_rcv, const AtxAntenna* ant_sat,
                   double el_deg, double az_deg,
                   const double e[3], const double xs[3], char band)
{
    char code[4];
    double corr = 0.0;

    code[0] = 'G';
    code[1] = '0';
    code[2] = band;
    code[3] = '\0';

    if (ant_rcv)
    {
        const AtxFreq* f = atx_get_freq(ant_rcv, code);
        if (f)
        {
            double el = el_deg * GC_D2R, az = az_deg * GC_D2R;
            double e_enu[3];
            e_enu[0] = cos(el) * sin(az);      /* 东 */
            e_enu[1] = cos(el) * cos(az);      /* 北 */
            e_enu[2] = sin(el);                /* 天 */
            corr += (f->east * e_enu[0] + f->north * e_enu[1] + f->up * e_enu[2]) / 1000.0;
            corr += atx_interp_pcv(f, az_deg, 90.0 - el_deg) / 1000.0;
        }
    }

    if (ant_sat)
    {
        const AtxFreq* f = atx_get_freq(ant_sat, code);
        if (f)
        {
            double rs    = gc_norm3(xs);
            double cosn  = -gc_dot3(e, xs) / rs;      /* 天底角余弦 */
            double nadir;
            if (cosn >  1.0) cosn =  1.0;
            if (cosn < -1.0) cosn = -1.0;
            nadir = acos(cosn) * GC_R2D;
            corr += f->up / 1000.0 * cosn;
            corr += atx_interp_pcv(f, 0.0, nadir) / 1000.0;
        }
    }
    return corr;
}

/* ======================= 广播星历 → 卫星位置/钟差 ========================= */
int gc_eph2pos(const NavEph* eph, double t_tx, double pos[3], double* dts)
{
    double a, tk, n, M, E, E_new, e2, nu, phi, du, dr, di;
    double u, r, inc, xp, yp, OM, ci, si, cO, sO;
    int i;

    if (!eph || !pos || !dts) return 0;

    a  = eph->sqrta * eph->sqrta;
    tk = fmod(t_tx - eph->toe, 604800.0);
    if (tk >  302400.0) tk -= 604800.0;
    if (tk < -302400.0) tk += 604800.0;

    n = sqrt(GC_MU / (a * a * a)) + eph->dn;
    M = eph->m0 + n * tk;

    E = M;                                    /* 开普勒方程迭代求解偏近点角 */
    for (i = 0; i < 10; i++)
    {
        E_new = M + eph->e * sin(E);
        if (fabs(E_new - E) < 1e-13) { E = E_new; break; }
        E = E_new;
    }

    e2  = eph->e * eph->e;
    nu  = atan2(sqrt(1.0 - e2) * sin(E), cos(E) - eph->e);
    phi = nu + eph->omg;
    du  = eph->cus * sin(2.0 * phi) + eph->cuc * cos(2.0 * phi);
    dr  = eph->crs * sin(2.0 * phi) + eph->crc * cos(2.0 * phi);
    di  = eph->cis * sin(2.0 * phi) + eph->cic * cos(2.0 * phi);
    u   = phi + du;
    r   = a * (1.0 - eph->e * cos(E)) + dr;
    inc = eph->i0 + di + eph->idot * tk;

    xp = r * cos(u);
    yp = r * sin(u);
    OM = eph->omg0 + (eph->omgd - GC_WE) * tk - GC_WE * eph->toe;

    ci = cos(inc); si = sin(inc);
    cO = cos(OM);  sO = sin(OM);
    pos[0] = xp * cO - yp * ci * sO;
    pos[1] = xp * sO + yp * ci * cO;
    pos[2] = yp * si;

    /* 卫星钟差: 多项式 + TGD 群延迟 + 相对论周期项 */
    *dts = eph->af0 + eph->af1 * tk + eph->af2 * tk * tk
         - eph->tgd + GC_F_REL * eph->e * eph->sqrta * sin(E);
    return 1;
}

int gc_satpos(const NavData* nav, int prn, double t_rx, double pr,
              const double xyz[3], double pos[3], double* dts)
{
    NavEph eph;
    double tau, t_tx, dd[3];
    int it, k;

    if (!nav || !pos || !dts) return 0;

    tau = pr / GC_C;                          /* 初始传播时间 */
    if (tau < 0.03 || tau > 0.15) tau = 0.075;

    for (it = 0; it < 2; it++)
    {
        t_tx = t_rx - tau;
        if (!rnx_nav_sel_eph(nav, prn, t_tx, &eph)) return 0;
        if (!gc_eph2pos(&eph, t_tx, pos, dts))      return 0;

        for (k = 0; k < 3; k++) dd[k] = pos[k] - xyz[k];
        tau = gc_norm3(dd) / GC_C;
    }
    return 1;
}
