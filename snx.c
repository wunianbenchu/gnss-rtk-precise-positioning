#define _CRT_SECURE_NO_WARNINGS
/* ============================================================================
 * snx.c —— SINEX 2.02 测站解算结果文件(.SNX)解析模块实现
 * ----------------------------------------------------------------------------
 * 解析对象：IGS0OPSSNX_20242740000_01D_01D_CRD.SNX（IGS 组合日解）
 *   - SITE/ECCENTRICITY 块：UNE 行 = 天线相对测站标记点的 U/N/E 偏心量，
 *     其中 UP 分量即"天线高"（WUH2=0.1206m、WUHN=2.3612m）。
 *   - SOLUTION/ESTIMATE 块：STAX/STAY/STAZ 行 = 最终估计坐标(ITRF, m)，
 *     带标准差 mm 级精度，作为测站"真实坐标"。
 *   - SOLUTION/APRIORI 块：先验坐标，仅用于解算初始化，整体跳过。
 *   - 解析方式：按块边界行(+/-...)划分数据区，块内数据行按空白分隔
 *     token 切分(sscanf)，兼容 SINEX 2.02 自由列宽格式。
 *   - 站名以首次出现的 4 字符代码注册，ECC/ESTIMATE 数据合并到同一条
 *     测站记录中。
 * ============================================================================ */
#include "snx.h"
#include <string.h>
#include <stdlib.h>

/* 按代码查找已有测站记录，不存在则新建 */
static SnxSite* find_or_add(SnxData* d, const char* code)
{
    int i;
    for (i = 0; i < d->n; i++)
        if (strcmp(d->site[i].code, code) == 0)
            return &d->site[i];
    if (d->n >= MAX_SNX_SITE) return NULL;
    SnxSite* s = &d->site[d->n++];
    memset(s, 0, sizeof(*s));
    strncpy(s->code, code, sizeof(s->code) - 1);
    s->code[sizeof(s->code) - 1] = '\0';
    return s;
}

/* 清空/复位数据集合 */
void snx_clear(SnxData* d)
{
    if (!d) return;
    memset(d, 0, sizeof(*d));
}

/* ----------------------------------------------------------------------------
 * 解析 SINEX 文件
 * 返回: 0 成功；-1 打开失败
 * -------------------------------------------------------------------------- */
int snx_read(SnxData* d, const char* filename)
{
    if (!d || !filename) return -1;
    snx_clear(d);

    FILE* fp = fopen(filename, "r");
    if (!fp) return -1;

    char line[512];
    int  in_ecc = 0, in_apr = 0, in_est = 0;

    while (fgets(line, sizeof(line), fp))
    {
        line[strcspn(line, "\r\n")] = '\0';

        /* ---- 块边界识别（行内包含即切换，不依赖列位置） ---- */
        if (strstr(line, "+SITE/ECCENTRICITY") != NULL) { in_ecc = 1; continue; }
        if (strstr(line, "-SITE/ECCENTRICITY") != NULL) { in_ecc = 0; continue; }
        if (strstr(line, "+SOLUTION/APRIORI")    != NULL) { in_apr = 1; continue; }
        if (strstr(line, "-SOLUTION/APRIORI")    != NULL) { in_apr = 0; continue; }
        if (strstr(line, "+SOLUTION/ESTIMATE")   != NULL) { in_est = 1; continue; }
        if (strstr(line, "-SOLUTION/ESTIMATE")   != NULL) { in_est = 0; continue; }

        if (line[0] == '*') continue;   /* 块间注释行 */

        if (in_ecc)
        {
            /* 行如: " WUH2  A ---- P 11:159:43200 00:000:00000 UNE   0.1206   0.0000   0.0000"
             * token: code pt soln t date1 date2 vectorType U N E                     */
            char   code[8], pt[4], soln[8], t[4], d1[16], d2[16], vt[8];
            double u, n, e;
            if (sscanf(line, "%7s %3s %7s %3s %15s %15s %7s %lf %lf %lf",
                       code, pt, soln, t, d1, d2, vt, &u, &n, &e) == 10)
            {
                if (strcmp(vt, "UNE") == 0)      /* 天线偏心量：UP/NORTH/EAST */
                {
                    SnxSite* s = find_or_add(d, code);
                    if (s)
                    {
                        s->une_u = u;
                        s->une_n = n;
                        s->une_e = e;
                        s->une_valid = 1;
                    }
                }
            }
            continue;
        }

        if (in_apr)  continue;   /* 先验坐标块：跳过，不属最终解 */

        if (in_est)
        {
            /* 行如: "  1342 STAX   WUH2  A    6 24:274:43200 m    2 -2.26775027745738e+06 1.24070e-03"
             * token: idx type code pt soln date unit constraint value [std]
             * 注意: constraint 字段必须用 %*s 跳过——若用定宽 %3s 会把
             *       value 的负号"-2."吞掉，导致数值错位解析出天文数字。   */
            char   typ[8], code[8], pt[4], soln[8], d1[16], unit[8];
            double v;
            int nn = sscanf(line, "%*d %7s %7s %3s %7s %15s %7s %*s %lf",
                            typ, code, pt, soln, d1, unit, &v);
            if (nn == 7
                && (strcmp(typ, "STAX") == 0 || strcmp(typ, "STAY") == 0 || strcmp(typ, "STAZ") == 0))
            {
                SnxSite* s = find_or_add(d, code);
                if (!s) continue;
                if      (strcmp(typ, "STAX") == 0) s->x = v;
                else if (strcmp(typ, "STAY") == 0) s->y = v;
                else                               s->z = v;
            }
            continue;
        }
    }
    fclose(fp);

    /* 三轴均非零视为完整坐标（真实坐标不可能为 0） */
    for (int i = 0; i < d->n; i++)
    {
        SnxSite* s = &d->site[i];
        s->xyz_valid = (s->x != 0.0 && s->y != 0.0 && s->z != 0.0) ? 1 : 0;
    }
    return 0;
}

/* ----------------------------------------------------------------------------
 * 按测站代码查找测站记录
 * 返回: 1 找到；0 未找到
 * -------------------------------------------------------------------------- */
int snx_get_site(const SnxData* d, const char* code, SnxSite* out)
{
    if (!d || !code || !out) return 0;
    for (int i = 0; i < d->n; i++)
    {
        if (strcmp(d->site[i].code, code) == 0)
        {
            *out = d->site[i];
            return 1;
        }
    }
    return 0;
}