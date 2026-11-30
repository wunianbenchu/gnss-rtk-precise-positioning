#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * rnx.c —— RINEX 3.04 广播星历文件(.rnx)解析模块实现
 * ----------------------------------------------------------------------------
 * 解析对象：BRDC00IGS_R_20242740000_01D_MN.rnx（RINEX 3.04 多系统导航文件）
 *   - 头部解析：GPSA/GPSB 行 → Klobuchar 电离层系数；LEAP SECONDS 行 → 跳秒
 *   - 数据解析：仅识别 'G'+两位PRN 开头的 GPS 星历记录，每条记录 8 行，
 *     字段布局遵循 RINEX 3.04 表 A4(A5) GPS NAV DATA 定义：
 *       第1行: PRN y m d h m s  af0  af1  af2
 *       第2行: IODE  Crs      Δn        M0
 *       第3行: Cuc   e        Cus       sqrt(A)
 *       第4行: toe   Cic      Ω0        Cis
 *       第5行: i0    Crc      ω         Ωdot
 *       第6行: IDOT  L2码     GPS周     L2P标志
 *       第7行: 精度  健康     TGD       IODC
 *       第8行: 电文发射时刻    拟合区间
 *   其余系统(E/R/C/J等)记录直接跳过，不占用星历数组。
 *   - 数值格式中的 'D' 指数(如 1.85D-04)统一替换为 'E' 后再做 sscanf 解析，
 *     保证 MSVC/glibc 均可正确处理。
 *   - 诊断：定义 RNX_DEBUG 宏后，解析过程的关键计数与失败原因打印到 stderr，
 *     便于验证阶段逐字段核对；未定义该宏时无任何附加输出。
 * ============================================================================ */
#include "rnx.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <ctype.h>

#if RNX_DEBUG
#define DBG(...) fprintf(stderr, __VA_ARGS__)
#else
#define DBG(...) ((void)0)
#endif

/* ------------------------------ 内部工具 ---------------------------------- */
/* 读一行：去 \r\n，并把科学计数法中的 D/d 指数替换为 E */
static int get_fix_line(FILE* fp, char* line, int len)
{
    if (!fgets(line, len, fp)) return 0;
    line[strcspn(line, "\r\n")] = '\0';
    for (char* p = line; *p; p++)
        if (*p == 'D' || *p == 'd') *p = 'E';
    return 1;
}

/* 公历日期(GPS时) → 整数MJD日（Meeus 儒略日算法） */
static long ymd2mjd(int y, int m, int d)
{
    long a  = (14 - m) / 12;
    long yy = y + 4800 - a;
    long mm = m + 12 * a - 3;
    long jdn = d + (153 * mm + 2) / 5 + 365 * yy
             + yy / 4 - yy / 100 + yy / 400 - 32045;
    return jdn - 2400001;   /* MJD整数日 = JDN - 2400000.5 向下取整 */
}

/* 公历日期时间(GPS时) → GPS周内秒(0 ~ 604800)
 * 说明: GPS时间起点 1980-01-06(Sunday) 00:00:00 对应整数MJD=44244       */
double rnx_nav_ymd2sow(int y, int m, int d, int hh, int mm, double ss)
{
    long mjd = ymd2mjd(y, m, d);
    long day = mjd - 44244;                     /* 1980-01-06 的整数MJD */
    double total = (double)day * 86400.0 + hh * 3600.0 + mm * 60.0 + ss;
    total = fmod(total, 604800.0);
    if (total < 0.0) total += 604800.0;
    return total;
}

/* 清空/复位数据集合 */
void rnx_nav_clear(NavData* nav)
{
    if (!nav) return;
    memset(nav, 0, sizeof(*nav));
}

/* ----------------------------------------------------------------------------
 * 解析 RINEX 3.x 广播星历文件
 * 返回: 0 成功；-1 打开失败或未解析到任何GPS星历
 * -------------------------------------------------------------------------- */
int rnx_nav_read(NavData* nav, const char* filename)
{
    if (!nav || !filename) return -1;
    rnx_nav_clear(nav);

    FILE* fp = fopen(filename, "r");
    if (!fp) return -1;

    char  line[256] = { 0 };
    int   in_header = 1;
    int   got_alpha = 0, got_beta = 0;

#if RNX_DEBUG
    long  total_lines = 0;   /* 累计读到的行数           */
    long  hdr_lines   = 0;   /* 头部区处理行数           */
    int   eoh_found   = 0;   /* END OF HEADER 命中标志   */
    long  gps_hit     = 0;   /* 数据区 GPS 候选行命中次数 */
    long  reject      = 0;   /* 字段校验被丢弃的条数      */
    int   dbg_first_reject = 1;
#endif

    while (fgets(line, sizeof(line), fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        /* 注意：关键词检测(END OF HEADER/LEAP SECONDS)必须先于 D→E 替换，
         * 否则 "END" 中的 D 被换成 E 后无法匹配。D→E 只在数值解析前进行。 */

#if RNX_DEBUG
        total_lines++;
#endif

        /* ---- END OF HEADER：行内任意位置包含即视为头部结束(容错，不依赖列位置) ---- */
        if (strstr(line, "END OF HEADER") != NULL)
        {
            in_header = 0;
#if RNX_DEBUG
            eoh_found = 1;
            DBG("[rnx] END OF HEADER at line %ld\n", total_lines);
#endif
            continue;
        }

        if (in_header)
        {
#if RNX_DEBUG
            hdr_lines++;
#endif
            if (strstr(line, "LEAP SECONDS") != NULL)
            {
                int cur = 0, fut = 0;
                if (sscanf(line, "%d %d", &cur, &fut) >= 1)
                    nav->leap_seconds = cur;
                DBG("[rnx] LEAP SECONDS = %d (line %ld)\n", cur, total_lines);
                continue;
            }
            if (strncmp(line, "GPSA", 4) == 0)
            {
                if (sscanf(line + 4, "%lf %lf %lf %lf",
                       &nav->iono_alpha[0], &nav->iono_alpha[1],
                       &nav->iono_alpha[2], &nav->iono_alpha[3]) == 4)
                    got_alpha = 1;
                DBG("[rnx] GPSA ok (line %ld)\n", total_lines);
                continue;
            }
            if (strncmp(line, "GPSB", 4) == 0)
            {
                if (sscanf(line + 4, "%lf %lf %lf %lf",
                       &nav->iono_beta[0], &nav->iono_beta[1],
                       &nav->iono_beta[2], &nav->iono_beta[3]) == 4)
                    got_beta = 1;
                DBG("[rnx] GPSB ok (line %ld)\n", total_lines);
                continue;
            }
            continue;   /* 其余头部行忽略 */
        }

        /* ---- 数据区：仅识别 GPS 星历记录(G + 两位PRN) ---- */
        if (line[0] == 'G'
            && isdigit((unsigned char)line[1])
            && isdigit((unsigned char)line[2]))
        {
            char rec[8][128];
            double l2codes = 0.0, week_f = 0.0, l2pflag = 0.0, ttm = 0.0;
            int  ok = 1, i;

#if RNX_DEBUG
            gps_hit++;
#endif
            strncpy(rec[0], line, sizeof(rec[0]) - 1);
            rec[0][sizeof(rec[0]) - 1] = '\0';
            /* 第1行的 D 指数 → E，其余行由 get_fix_line 处理 */
            for (char* p = rec[0]; *p; p++)
                if (*p == 'D' || *p == 'd') *p = 'E';

            for (i = 1; i < 8; i++)
            {
                if (!get_fix_line(fp, rec[i], sizeof(rec[i]))) { ok = 0; break; }
            }
            if (!ok) continue;            /* 剩余行不足8行，文件异常，安全退出 */

            NavEph e;
            memset(&e, 0, sizeof(e));
            e.fit = 4.0;                  /* 解析失败时沿用最常见拟合区间 */

            int n1 = sscanf(rec[0] + 1, "%d %d %d %d %d %d %lf %lf %lf %lf",
                            &e.prn, &e.year, &e.month, &e.day, &e.hour, &e.minute,
                            &e.sec, &e.af0, &e.af1, &e.af2);
            int n2 = sscanf(rec[1], "%lf %lf %lf %lf", &e.iode, &e.crs, &e.dn, &e.m0);
            int n3 = sscanf(rec[2], "%lf %lf %lf %lf", &e.cuc, &e.e, &e.cus, &e.sqrta);
            int n4 = sscanf(rec[3], "%lf %lf %lf %lf", &e.toe, &e.cic, &e.omg0, &e.cis);
            int n5 = sscanf(rec[4], "%lf %lf %lf %lf", &e.i0, &e.crc, &e.omg, &e.omgd);
            int n6 = sscanf(rec[5], "%lf %lf %lf %lf", &e.idot, &l2codes, &week_f, &l2pflag);
            int n7 = sscanf(rec[6], "%lf %lf %lf %lf", &e.sva, &e.svh, &e.tgd, &e.iodc);
            int n8 = sscanf(rec[7], "%lf %lf", &ttm, &e.fit);

            /* 核心字段必须完整，否则丢弃该记录 */
            if (n1 != 10 || n2 != 4 || n3 != 4 || n4 != 4 || n5 != 4 || n6 < 3 || n7 < 3)
            {
#if RNX_DEBUG
                reject++;
                if (dbg_first_reject)
                {
                    DBG("[rnx] reject: n1=%d n2=%d n3=%d n4=%d n5=%d n6=%d n7=%d n8=%d\n",
                        n1, n2, n3, n4, n5, n6, n7, n8);
                    DBG("[rnx]   line=%s\n", line);
                    dbg_first_reject = 0;
                }
#endif
                continue;
            }
            if (n8 < 2) e.fit = 4.0;
            if (e.fit <= 0.0) e.fit = 4.0;

            /* 保留第6/8行的次要字段，便于测试时与原文件逐字段核对 */
            e.codes_l2 = l2codes;
            e.l2pflag  = l2pflag;
            e.ttm      = ttm;

            /* GPS周直接由星历参考时刻换算，比文件中的week字段更可靠 */
            e.week = (int)((ymd2mjd(e.year, e.month, e.day) - 44244) / 7);

            if (nav->n < MAX_NAV_EPH)
                nav->eph[nav->n++] = e;
        }
    }
    fclose(fp);

    nav->iono_valid = (got_alpha && got_beta) ? 1 : 0;

#if RNX_DEBUG
    DBG("[rnx] summary: total_lines=%ld hdr_lines=%ld eoh_found=%d gps_hit=%ld stored=%d reject=%ld\n",
        total_lines, hdr_lines, eoh_found, gps_hit, nav->n, reject);
#endif

    return nav->n > 0 ? 0 : -1;
}

/* ----------------------------------------------------------------------------
 * 按 PRN 与 GPS 周内秒选取最合适的一条星历
 * 说明：将 (sow - toe) 折半周归一化到 [-302400, 302400]，选择位于拟合区间
 *       (fit/2 对应秒数 = fit*1800) 内且 |sow-toe| 最小的记录。
 * 返回: 1 成功；0 无匹配
 * -------------------------------------------------------------------------- */
int rnx_nav_sel_eph(const NavData* nav, int prn, double sow, NavEph* out)
{
    if (!nav || !out) return 0;

    int    best = -1;
    double best_dt = 1.0e18;

    for (int i = 0; i < nav->n; i++)
    {
        const NavEph* e = &nav->eph[i];
        if (e->prn != prn) continue;

        double dt = fmod(sow - e->toe, 604800.0);
        if (dt >  302400.0) dt -= 604800.0;
        if (dt < -302400.0) dt += 604800.0;

        if (fabs(dt) <= e->fit * 1800.0 && fabs(dt) < best_dt)
        {
            best_dt = fabs(dt);
            best = i;
        }
    }

    if (best < 0) return 0;
    *out = nav->eph[best];
    return 1;
}