#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * DF_PPP.c —— GPS 双频伪距单点定位(DF-SPP)模块实现
 * ----------------------------------------------------------------------------
 * 算法链路(逐历元):
 *   1. 历元时间 → GPS周内秒(复用 rnx_nav_ymd2sow)
 *   2. 对每颗 GPS 卫星(需 L1/L2 双频伪距均有效):
 *        a. rnx_nav_sel_eph 选择最合适广播星历
 *        b. 消电离层组合  Pc = α·P1 - β·P2
 *           α = f1²/(f1²-f2²) ≈ 2.54573, β = f2²/(f1²-f2²) ≈ 1.54573
 *           (双频 IF 组合在数学上自动消除 C1C 的 TGD 偏差)
 *        c. 发射时刻 2 次迭代: ts = trx - ρ/c - dts
 *        d. 卫星位置: Kepler 六根数演化 + 9 项摄动改正(标准广播星历算法)
 *        e. Sagnac 地球自转改正(发射时刻坐标系旋至接收时刻)
 *        f. 卫星钟差: 多项式 + 相对论改正 F·e·sqrt(A)·sinE
 *        g. Saastamoinen 对流层(标准大气 + 相对湿度50% + 简化映射函数)
 *        h. 高度角掩码 10°
 *   3. Gauss-Newton 迭代解算 4 未知数 [dX dY dZ c·dt]:
 *        法矩阵 4x4 求逆消元, 收敛阈值 ||dx|| < 1e-4 m, 最多 10 轮
 *   4. PDOP = sqrt(Q11 + Q22 + Q33) (Q 为法矩阵逆)
 * ============================================================================ */
#include "DF_PPP.h"
#include <string.h>
#include <math.h>
#include <stdio.h>

#if DFPP_DEBUG
#define DBG(...) fprintf(stderr, __VA_ARGS__)
#else
#define DBG(...) ((void)0)
#endif

/* ------------------------------- 常量 -------------------------------------- */
#define OMGE   7.2921151467e-5    /* WGS84 地球自转角速度 (rad/s)  */
#define C_LIGHT 299792458.0       /* 光速 (m/s)                   */
#define MU_GPS  3.986005e14       /* 地球引力常数 GM (m^3/s^2)    */
#define REL_F  -4.442807633e-10   /* 相对论改正系数 (s/sqrt(m))   */

static const double F1_L = 1575.42e6;   /* GPS L1 频率 (Hz) */
static const double F2_L = 1227.60e6;   /* GPS L2 频率 (Hz) */

/* -------------------------- ECEF → 大地坐标 -------------------------------- */
void dfpp_xyz2lla(const double* xyz, LLA* lla)
{
    const double a   = 6378137.0;            /* WGS84 长半轴 (m)      */
    const double f   = 1.0 / 298.257223563;  /* WGS84 扁率            */
    double e2 = f * (2.0 - f);
    double p  = sqrt(xyz[0] * xyz[0] + xyz[1] * xyz[1]);
    double lon = atan2(xyz[1], xyz[0]);
    double lat = atan2(xyz[2], p * (1.0 - e2));
    double h = 0.0;
    int i;
    for (i = 0; i < 6; i++)
    {
        double sl = sin(lat);
        double N  = a / sqrt(1.0 - e2 * sl * sl);
        h   = p / cos(lat) - N;
        lat = atan2(xyz[2], p * (1.0 - e2 * N / (N + h)));
    }
    lla->lat_rad = lat;
    lla->lon_rad = lon;
    lla->h       = h;
}

/* ----------------------- 参考点站心坐标系 ENU 分量 -------------------------- */
void dfpp_xyz2enu(const double* ref, const double* xyz, ENU* enu)
{
    LLA lla;
    dfpp_xyz2lla(ref, &lla);
    double sl = sin(lla.lat_rad), cl = cos(lla.lat_rad);
    double so = sin(lla.lon_rad), co = cos(lla.lon_rad);
    double dx = xyz[0] - ref[0];
    double dy = xyz[1] - ref[1];
    double dz = xyz[2] - ref[2];
    enu->e = -so * dx + co * dy;
    enu->n = -sl * co * dx - sl * so * dy + cl * dz;
    enu->u =  cl * co * dx + cl * so * dy + sl * dz;
}

/* ----------------------------------------------------------------------------
 * 广播星历 → 卫星位置(ECEF, 发射时刻近似)与卫星钟差
 * 输入: e   -- 星历记录
 *       ts  -- 信号发射时刻(GPS周内秒)
 * 输出: rs  -- 卫星 ECEF 坐标(m)
 *       dts -- 卫星钟差(s, 含相对论改正)
 * -------------------------------------------------------------------------- */
static void sat_pos_clk(const NavEph* e, double ts, double rs[3], double* dts)
{
    double A  = e->sqrta * e->sqrta;
    double n0 = sqrt(MU_GPS / (A * A * A));
    double tk = ts - e->toe;
    /* 折半周归一化 */
    if (tk >  302400.0) tk -= 604800.0;
    if (tk < -302400.0) tk += 604800.0;

    double n  = n0 + e->dn;
    double Mk = e->m0 + n * tk;
    /* 牛顿迭代解偏近点角 Ek */
    double Ek = Mk, Ek1;
    int i;
    for (i = 0; i < 8; i++)
    {
        Ek1 = Mk + e->e * sin(Ek);
        if (fabs(Ek1 - Ek) < 1e-12) { Ek = Ek1; break; }
        Ek = Ek1;
    }

    double cosEk = cos(Ek), sinEk = sin(Ek);
    double vk  = atan2(sqrt(1.0 - e->e * e->e) * sinEk, cosEk - e->e);
    double phk = vk + e->omg;
    double su  = sin(phk), cu = cos(phk);
    double c2  = cu * cu - su * su;
    double s2  = 2.0 * su * cu;

    double du = e->cuc * c2 + e->cus * s2;
    double dr = e->crc * c2 + e->crs * s2;
    double di = e->cic * c2 + e->cis * s2;

    double u = phk + du;
    double r = A * (1.0 - e->e * cosEk) + dr;
    double inc = e->i0 + di + e->idot * tk;

    double xp = r * cos(u);
    double yp = r * sin(u);
    double omk = e->omg0 + (e->omgd - OMGE) * tk - OMGE * e->toe;

    double co = cos(omk), so = sin(omk);
    double ci = cos(inc), si = sin(inc);
    rs[0] = xp * co - yp * ci * so;
    rs[1] = xp * so + yp * ci * co;
    rs[2] = yp * si;

    /* 卫星钟差: 多项式 + 相对论改正 */
    double t = ts - e->toe;
    *dts = e->af0 + e->af1 * t + e->af2 * t * t
         + REL_F * e->e * e->sqrta * sinEk;
}

/* ----------------------- Sagnac 地球自转改正 -------------------------------- */
static void sagnac_rot(double rs[3], double tau)
{
    double th = OMGE * tau;
    double x  =  rs[0] * cos(th) + rs[1] * sin(th);
    double y  = -rs[0] * sin(th) + rs[1] * cos(th);
    rs[0] = x;
    rs[1] = y;
}

/* ----------------------------------------------------------------------------
 * Saastamoinen 对流层延迟(米)
 * 模型假设: 标准大气温度递减率、相对湿度 50%(无实测气象数据时的工程默认)
 * 输入: xyz -- 测站近似坐标(m)
 *       el  -- 卫星高度角(rad)
 * -------------------------------------------------------------------------- */
static double tropo_delay(const double* xyz, double el)
{
    LLA lla;
    dfpp_xyz2lla(xyz, &lla);
    double h   = lla.h;
    double lat = lla.lat_rad;
    double T   = 288.15 - 0.0065 * h;                          /* K   标准大气 */
    double P   = 1013.25 * pow(1.0 - 2.25577e-5 * h, 5.25588); /* hPa 标准大气 */
    double es  = 6.1078 * pow(10.0, 7.5 * (T - 273.15) / (T - 273.15 + 237.3));
    double e   = 0.5 * es;                                     /* 相对湿度50%  */
    if (e < 0.0) e = 0.0;

    double zhd = 0.0022768 * P / (1.0 - 0.00266 * cos(2.0 * lat) - 0.28e-6 * h);
    double zwd = 0.002277 * (1255.0 / T + 0.05) * e;
    /* 简化映射函数(干湿共用, 高度角≥10°时误差<2%) */
    double mw = 1.001 / sqrt(0.002001 + sin(el) * sin(el));
    return (zhd + zwd) * mw;
}

/* ---------------------- 4x4 矩阵求逆(约当消元) ------------------------------ */
static int inverse4(const double M[4][4], double inv[4][4])
{
    double A[4][8];
    int r, c, k;
    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
        {
            A[r][c]     = M[r][c];
            A[r][c + 4] = (r == c) ? 1.0 : 0.0;
        }
    for (c = 0; c < 4; c++)
    {
        int p = c;
        for (r = c + 1; r < 4; r++)
            if (fabs(A[r][c]) > fabs(A[p][c])) p = r;
        /* 选主元: 主元非有限值或过小 → 矩阵病态, 放弃 */
        double piv = A[p][c];
        if (!(piv == piv) || fabs(piv) < 1e-15) return 0;
        if (p != c)
            for (k = 0; k < 8; k++)
            {
                double t = A[p][k]; A[p][k] = A[c][k]; A[c][k] = t;
            }
        for (k = 0; k < 8; k++) A[c][k] /= piv;
        for (r = 0; r < 4; r++)
        {
            if (r == c) continue;
            double q = A[r][c];
            if (fabs(q) < 1e-18) continue;
            for (k = 0; k < 8; k++) A[r][k] -= q * A[c][k];
        }
    }
    for (r = 0; r < 4; r++)
        for (c = 0; c < 4; c++)
            inv[r][c] = A[r][c + 4];
    return 1;
}

/* ----------------------- 矩阵乘向量: y = M·x (4x4) -------------------------- */
static void mat_vec4(const double M[4][4], const double x[4], double y[4])
{
    int r, c;
    for (r = 0; r < 4; r++)
    {
        y[r] = 0.0;
        for (c = 0; c < 4; c++) y[r] += M[r][c] * x[c];
    }
}

/* ----------------------------------------------------------------------------
 * 单历元双频伪距单点定位
 * 返回: 1 成功；0 失败
 * -------------------------------------------------------------------------- */
int dfpp_spp_solve(const NavData* nav, const ObsEpoch* ep,
                   const double xyz0[3], PPPResult* res)
{
    if (!nav || !ep || !xyz0 || !res) return 0;

#if DFPP_DEBUG
    /* 诊断打印限频: 仅前3个历元与整百历元输出, 避免刷屏 */
    static long dbg_ep = 0;
    dbg_ep++;
    int dbg = (dbg_ep <= 3 || dbg_ep % 600 == 0);
#endif

    memset(res, 0, sizeof(*res));
    res->year = ep->year;  res->month = ep->month;  res->day = ep->day;
    res->hour = ep->hour;  res->minute = ep->minute; res->second = ep->second;
    res->status = 0;

    double sow = rnx_nav_ymd2sow(ep->year, ep->month, ep->day,
                                 ep->hour, ep->minute, ep->second);
    double rx[3] = { xyz0[0], xyz0[1], xyz0[2] };
    double clk_m = 0.0;

    double g = (F1_L * F1_L) / (F1_L * F1_L - F2_L * F2_L);  /* ≈2.54573 */

    int iter, nsat = 0;
    double pdop = 0.0, rms = 0.0;

    for (iter = 0; iter < 10; iter++)
    {
        double N[4][4] = { {0.0} }, b[4] = { 0.0 };
        double sum_r2 = 0.0;
        int n = 0, i;

        for (i = 0; i < ep->sat_num; i++)
        {
            const SatData* sat = &ep->sat[i];
            if (sat->sys != 'G') continue;          /* 仅 GPS */
            double P1 = sat->freq[0].C;             /* L1 伪距 */
            double P2 = sat->freq[1].C;             /* L2 伪距 */
            if (P1 <= 0.0 || P2 <= 0.0) continue;   /* 双频必需 */

            NavEph eph;
            if (!rnx_nav_sel_eph(nav, sat->prn, sow, &eph)) continue;

            double pc = g * P1 + (1.0 - g) * P2;    /* 消电离层组合 */

            /* ---- 发射时刻 2 次迭代求卫星位置 ---- */
            double tau = pc / C_LIGHT;
            double ts  = sow - tau;
            double rs[3], dts;
            sat_pos_clk(&eph, ts, rs, &dts);
            sagnac_rot(rs, tau);

            double vs[3], rho;
            int k;
            for (k = 0; k < 2; k++)
            {
                vs[0] = rx[0] - rs[0];
                vs[1] = rx[1] - rs[1];
                vs[2] = rx[2] - rs[2];
                rho = sqrt(vs[0] * vs[0] + vs[1] * vs[1] + vs[2] * vs[2]);
                tau = rho / C_LIGHT;
                ts  = sow - tau - dts;
                sat_pos_clk(&eph, ts, rs, &dts);
                sagnac_rot(rs, tau);
            }
            vs[0] = rx[0] - rs[0];
            vs[1] = rx[1] - rs[1];
            vs[2] = rx[2] - rs[2];
            rho = sqrt(vs[0] * vs[0] + vs[1] * vs[1] + vs[2] * vs[2]);

            /* ---- 高度角掩码 10° ---- */
            LLA lla;
            dfpp_xyz2lla(rx, &lla);
            double up[3] = { cos(lla.lat_rad) * cos(lla.lon_rad),
                             cos(lla.lat_rad) * sin(lla.lon_rad),
                             sin(lla.lat_rad) };
            double el = asin(-(vs[0] * up[0] + vs[1] * up[1] + vs[2] * up[2]) / rho);
            if (el < 0.1745329252) continue;        /* 10° */

            /* ---- 对流层 ---- */
            double trop = tropo_delay(rx, el);

            /* ---- 观测方程: pc = ρ + c·dt_r - c·dt_sv + T + ε
             * 线性化残差(在当前点 rx, clk_m 处展开, 扣除钟差当前估计):
             *     y = pc - ρ - T + c·dt_sv - clk_m → 解出钟差增量
             * 注意: 必须扣除 clk_m, 否则钟差每轮被重复解出而线性漂移 */
            double y_i = pc - rho - trop + C_LIGHT * dts - clk_m;
            /* 单位矢量分量: ∂ρ/∂x_i = (rx-rs)_i/ρ = vs_i/ρ */
            double ex = vs[0] / rho;
            double ey = vs[1] / rho;
            double ez = vs[2] / rho;

            /* 线性化: δP = (∂ρ/∂x)·δx + δ(c·dt) → A行 = [ex ey ez 1]
             * 注意: 必须为正号, 取负号会导致迭代坐标改正方向反相发散 */
            double A[4];
            A[0] = ex; A[1] = ey; A[2] = ez; A[3] = 1.0;

            for (int r = 0; r < 4; r++)
            {
                b[r] += A[r] * y_i;
                for (int c = 0; c < 4; c++)
                    N[r][c] += A[r] * A[c];
            }
            sum_r2 += y_i * y_i;      /* y_i 已扣除钟差估计, 直接累加后验残差平方 */
            n++;

#if DFPP_DEBUG
            if (dbg && iter == 0 && n <= 20)
                DBG("[dfpp] prn=G%02d P1=%13.3f P2=%13.3f pc=%13.3f rho=%13.3f"
                    " el=%.3f trop=%.3f y=%.3f\n",
                    sat->prn, P1, P2, pc, rho, el, trop, y_i);
#endif
        }

        nsat = n;
        if (n < 4) { res->status = 0; res->nsat = n; return 0; }

        double inv[4][4];
        if (!inverse4(N, inv)) { res->status = 0; res->nsat = n; return 0; }

        double dx4[4];
        mat_vec4(inv, b, dx4);

        /* 非有限值/发散防护: 解向量异常则本历元判失败 */
        if (!(dx4[0] == dx4[0] && dx4[1] == dx4[1] && dx4[2] == dx4[2] && dx4[3] == dx4[3])
            || fabs(dx4[0]) > 1e5 || fabs(dx4[1]) > 1e5 || fabs(dx4[2]) > 1e5)
        {
            res->status = 0;
            res->nsat = n;
            return 0;
        }

        rx[0] += dx4[0];
        rx[1] += dx4[1];
        rx[2] += dx4[2];
        clk_m += dx4[3];

        pdop = sqrt(inv[0][0] + inv[1][1] + inv[2][2]);
        rms  = sqrt(sum_r2 / n);

#if DFPP_DEBUG
        if (dbg)
            DBG("[dfpp] iter=%d n=%d dx=(%.4f %.4f %.4f %.4f) clk=%.3f pdop=%.3f\n",
                iter, n, dx4[0], dx4[1], dx4[2], dx4[3], clk_m, pdop);
#endif

        if (sqrt(dx4[0]*dx4[0] + dx4[1]*dx4[1] + dx4[2]*dx4[2]) < 1e-4
            && fabs(dx4[3]) < 1e-3)
            break;
    }

    if (nsat < 4)
    {
        res->nsat = nsat;
        return 0;
    }

    res->x = rx[0];   res->y = rx[1];   res->z = rx[2];
    res->clk_m = clk_m;
    res->nsat  = nsat;
    res->pdop  = pdop;
    res->rms   = rms;
    res->status = 1;
    return 1;
}