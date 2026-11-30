#define _CRT_SECURE_NO_WARNINGS
#include "atx.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ============================================================================
 * atx.c —— ANTEX 天线相位中心文件(.atx)解析模块实现
 * ----------------------------------------------------------------------------
 * 解析 ANTEX 1.4 格式文件，提取每根天线的各频点 PCO(NORTH/EAST/UP, mm)
 * 与 PCV 表(方位角×天顶角, mm)。接收机与卫星天线均支持。
 * ========================================================================== */

#define ATX_LINE_LEN 1024

/* 去除字符串首尾空白 */
static void trim_str(char* s)
{
    char* start = s;
    while (*start == ' ' || *start == '\t') start++;
    if (start != s) memmove(s, start, strlen(start) + 1);
    char* end = s + strlen(s) - 1;
    while (end >= s && (*end == ' ' || *end == '\t' || *end == '\r' || *end == '\n')) *end-- = '\0';
}

/* 取第61~80列作为标签 */
static void get_atx_label(const char* line, char* label)
{
    memset(label, 0, 21);
    size_t len = strlen(line);
    if (len >= 60)
    {
        strncpy(label, line + 60, 20);
        label[20] = '\0';
    }
    trim_str(label);
}

/* 从行的指定列区间(1-based,闭区间)提取子串 */
static void substr_col(const char* line, int c1, int c2, char* out)
{
    int i, j = 0;
    int len = (int)strlen(line);
    for (i = c1 - 1; i <= c2 - 1 && i < len; i++)
        out[j++] = line[i];
    out[j] = '\0';
    trim_str(out);
}

/* 判断字符串是否为卫星代码(如 G01, R05) */
static int is_sat_code(const char* s)
{
    if (strlen(s) != 3) return 0;
    if (s[0] != 'G' && s[0] != 'R' && s[0] != 'C' && s[0] != 'E' && s[0] != 'J' && s[0] != 'I' && s[0] != 'S')
        return 0;
    if (s[1] < '0' || s[1] > '9') return 0;
    if (s[2] < '0' || s[2] > '9') return 0;
    return 1;
}

/* ----------------------------------------------------------------------------
 * 从 PCV 数据行解析 nzen 个值（跳过分隔的首个 token：NOAZI 或方位角值）
 * 输入: line -- 已去除行尾换行的整行
 *       vals -- 输出数组(len>=nzen)
 *       nzen -- 取值个数
 * 返回: 实际解析到的数值个数
 * -------------------------------------------------------------------------- */
static int parse_pcv_vals(const char* line, double* vals, int nzen)
{
    const char* p = line;
    /* 跳过行首空白 */
    while (*p == ' ' || *p == '\t') p++;
    /* 跳过第一个 token（NOAZI 或方位角值） */
    while (*p != ' ' && *p != '\t' && *p != '\0') p++;
    int c = 0;
    for (c = 0; c < nzen; c++)
    {
        while (*p == ' ' || *p == '\t') p++;
        if (*p == '\0') break;
        if (sscanf(p, "%lf", &vals[c]) != 1) break;   /* 非数值 token(如标签行) → 中止 */
        while (*p != ' ' && *p != '\t' && *p != '\0') p++;
    }
    if (c < nzen)
    {
        /* 不足部分置零，保持与网格尺寸一致 */
        for (int i = c; i < nzen; i++) vals[i] = 0.0;
    }
    return c;
}

/* ----------------------------------------------------------------------------
 * 解析单个频点的 PCV 表
 * 输入: fp      -- 文件指针(已定位到 NORTH/EAST/UP 行的下一行，即首行 PCV)
 *       freq    -- 频点结构(已填 PCO 与网格参数)
 * 返回: 0 成功；-1 解析失败
 * 说明: 调用前 freq->dazi/zen1/zen2/dzen/nazi/nzen 必须已正确填充；
 *       本函数分配 freq->pcv(及 dazi>0 时的 freq->pcv_noazi)内存并填充。
 *       格式: dazi==0 时仅一行 NOAZI(nzen 个值)；
 *             dazi>0 时首行 NOAZI(nzen 个值) + nazi 行方位角网格(az=0..355)。
 * -------------------------------------------------------------------------- */
static int parse_pcv_table(FILE* fp, AtxFreq* freq, char* line)
{
    int nzen = freq->nzen;
    if (nzen <= 0) return -1;

    if (freq->dazi > 0.0)
    {
        /* 首行：NOAZI（天顶依赖分量，单独保留） */
        freq->pcv_noazi = (double*)malloc(sizeof(double) * nzen);
        if (!freq->pcv_noazi) return -1;
        memset(freq->pcv_noazi, 0, sizeof(double) * nzen);
        if (!fgets(line, ATX_LINE_LEN, fp)) return -1;
        line[strcspn(line, "\r\n")] = '\0';
        if (parse_pcv_vals(line, freq->pcv_noazi, nzen) < 1)
        {
            free(freq->pcv_noazi);
            freq->pcv_noazi = NULL;
        }

        /* 后续 nazi 行：方位角网格(az = 0, dazi, 2*dazi, ...) */
        int nazi = freq->nazi;
        freq->pcv = (double*)malloc(sizeof(double) * nazi * nzen);
        if (!freq->pcv) return -1;
        memset(freq->pcv, 0, sizeof(double) * nazi * nzen);

        for (int r = 0; r < nazi; r++)
        {
            if (!fgets(line, ATX_LINE_LEN, fp)) return -1;
            line[strcspn(line, "\r\n")] = '\0';
            /* 标签行(如 END OF FREQUENCY)解析不到数值，返回 0 → 中断，缺失行保持 0 */
            if (parse_pcv_vals(line, &freq->pcv[r * nzen], nzen) < 1) break;
        }
        return 0;
    }

    /* dazi==0：仅一行 NOAZI */
    freq->nazi = 1;
    freq->pcv = (double*)malloc(sizeof(double) * nzen);
    if (!freq->pcv) return -1;
    memset(freq->pcv, 0, sizeof(double) * nzen);
    if (!fgets(line, ATX_LINE_LEN, fp)) return -1;
    line[strcspn(line, "\r\n")] = '\0';
    parse_pcv_vals(line, freq->pcv, nzen);
    return 0;
}

/* ----------------------------------------------------------------------------
 * 解析单根天线记录（文件指针已定位到 START OF ANTENNA 的下一行）
 * 返回: 0 成功；-1 解析失败；1 遇到 END OF ANTENNA 正常结束
 * -------------------------------------------------------------------------- */
static int parse_antenna(FILE* fp, AtxAntenna* ant, char* line)
{
    char label[21];
    memset(ant, 0, sizeof(*ant));
    ant->is_satellite = 0;
    int cur_freq = 0;   /* 当前频点索引 */

    /* 有效期默认值：无 VALID FROM/UNTIL 时视为永久有效 */
    ant->vf_year = 0; ant->vf_month = 0; ant->vf_day = 0;
    ant->vf_hour = 0; ant->vf_min = 0; ant->vf_sec = 0.0;
    ant->vu_year = 9999; ant->vu_month = 12; ant->vu_day = 31;
    ant->vu_hour = 23; ant->vu_min = 59; ant->vu_sec = 59.9;

    /* 默认网格参数 */
    double dazi = 0.0, zen1 = 0.0, zen2 = 0.0, dzen = 0.0;

    while (fgets(line, ATX_LINE_LEN, fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        get_atx_label(line, label);

        if (strcmp(label, "END OF ANTENNA") == 0)
        {
            ant->nfreq = cur_freq;
            return 0;
        }

        if (strcmp(label, "TYPE / SERIAL NO") == 0)
        {
            char field1[21] = { 0 }, field2[21] = { 0 }, field3[21] = { 0 };
            substr_col(line, 1, 20, field1);
            substr_col(line, 21, 40, field2);
            substr_col(line, 41, 60, field3);

            /* 卫星天线：cols 21-40 为卫星代码(如 G01) */
            if (is_sat_code(field2))
            {
                ant->is_satellite = 1;
                strncpy(ant->type, field1, 20);
                strncpy(ant->satcode, field2, 3);
                ant->satcode[3] = '\0';
                /* cols 41-60 = SVN号(如 G064) + COSPAR号(如 2014-008A)，
                 * 仅取首个 token(SVN) 作为序列号 */
                char svn[21] = { 0 };
                if (sscanf(field3, "%20s", svn) >= 1)
                    strncpy(ant->serial, svn, 20);
                else
                    strncpy(ant->serial, field3, 20);
            }
            else
            {
                /* 接收机天线：
                 *   标准格式: type(cols1-20) + serial(cols21-40)
                 *   紧凑格式: type 和 serial 都在 cols1-20，以空格分隔
                 */
                ant->is_satellite = 0;
                if (field2[0] != '\0')
                {
                    strncpy(ant->type, field1, 20);
                    strncpy(ant->serial, field2, 20);
                }
                else
                {
                    /* 从 field1 中分离 type 和 serial */
                    char tmp[21];
                    strncpy(tmp, field1, 20);
                    tmp[20] = '\0';
                    /* 找最后一个空格分隔符 */
                    char* last_sp = strrchr(tmp, ' ');
                    if (last_sp)
                    {
                        *last_sp = '\0';
                        trim_str(tmp);
                        strncpy(ant->type, tmp, 20);
                        strncpy(ant->serial, last_sp + 1, 20);
                    }
                    else
                    {
                        strncpy(ant->type, tmp, 20);
                        ant->serial[0] = '\0';
                    }
                }
            }
        }
        else if (strcmp(label, "DAZI") == 0)
        {
            sscanf(line, "%lf", &dazi);
        }
        else if (strcmp(label, "ZEN1 / ZEN2 / DZEN") == 0)
        {
            sscanf(line, "%lf %lf %lf", &zen1, &zen2, &dzen);
        }
        else if (strcmp(label, "# OF FREQUENCIES") == 0)
        {
            /* 仅记录声明的频点数，实际数以解析到的 START OF FREQUENCY 为准 */
            int declared = 0;
            sscanf(line, "%d", &declared);
            (void)declared;
        }
        else if (strcmp(label, "VALID FROM") == 0)
        {
            if (sscanf(line, "%d %d %d %d %d %lf",
                       &ant->vf_year, &ant->vf_month, &ant->vf_day,
                       &ant->vf_hour, &ant->vf_min, &ant->vf_sec) == 6)
                ant->valid_valid = 1;
        }
        else if (strcmp(label, "VALID UNTIL") == 0)
        {
            if (sscanf(line, "%d %d %d %d %d %lf",
                       &ant->vu_year, &ant->vu_month, &ant->vu_day,
                       &ant->vu_hour, &ant->vu_min, &ant->vu_sec) == 6)
                ant->valid_valid = 1;
        }
        else if (strcmp(label, "START OF FREQUENCY") == 0)
        {
            if (cur_freq >= MAX_ATX_FREQ)
            {
                /* 超出容量，跳过该频点的后续行直到 END OF FREQUENCY */
                while (fgets(line, ATX_LINE_LEN, fp))
                {
                    line[strcspn(line, "\r\n")] = '\0';
                    get_atx_label(line, label);
                    if (strcmp(label, "END OF FREQUENCY") == 0) break;
                }
                continue;
            }
            AtxFreq* f = &ant->freq[cur_freq];
            memset(f, 0, sizeof(*f));
            /* 频点代码在行首(格式: "   G01 ...") */
            char fcode[4] = { 0 };
            substr_col(line, 4, 6, fcode);
            strncpy(f->code, fcode, 3);
            f->code[3] = '\0';

            /* 读取 NORTH / EAST / UP */
            if (!fgets(line, ATX_LINE_LEN, fp)) return -1;
            line[strcspn(line, "\r\n")] = '\0';
            get_atx_label(line, label);
            if (strcmp(label, "NORTH / EAST / UP") == 0)
            {
                sscanf(line, "%lf %lf %lf", &f->north, &f->east, &f->up);
            }
            else
            {
                f->north = f->east = f->up = 0.0;
            }

            f->dazi = dazi;
            f->zen1 = zen1;
            f->zen2 = zen2;
            f->dzen = dzen;
            if (dazi > 0.0)
                f->nazi = (int)(360.0 / dazi + 0.5);
            else
                f->nazi = 1;
            if (dzen > 0.0)
                f->nzen = (int)((zen2 - zen1) / dzen + 1.5);
            else
                f->nzen = 0;

            /* 解析 PCV 表 */
            if (f->nzen > 0)
            {
                if (parse_pcv_table(fp, f, line) != 0)
                {
                    if (f->pcv) { free(f->pcv); f->pcv = NULL; }
                }
            }
            cur_freq++;
        }
        /* 其他标签(METH, VALID FROM/UNTIL, SINEX CODE, COMMENT 等)直接跳过 */
    }
    ant->nfreq = cur_freq;
    return 0;
}

/* ----------------------------------------------------------------------------
 * 解析整个 ATX 文件
 * -------------------------------------------------------------------------- */
int atx_read(AtxData* d, const char* filename)
{
    if (!d || !filename) return -1;
    memset(d, 0, sizeof(*d));

    FILE* fp = fopen(filename, "r");
    if (!fp) return -1;

    char line[ATX_LINE_LEN] = { 0 };
    char label[21] = { 0 };
    int header_done = 0;

    /* 跳过头部 */
    while (fgets(line, ATX_LINE_LEN, fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        get_atx_label(line, label);
        if (strcmp(label, "END OF HEADER") == 0)
        {
            header_done = 1;
            break;
        }
    }
    if (!header_done) { fclose(fp); return -1; }

    /* 逐根天线解析 */
    while (fgets(line, ATX_LINE_LEN, fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        get_atx_label(line, label);
        if (strcmp(label, "START OF ANTENNA") == 0)
        {
            if (d->n >= MAX_ATX_ANT) break;
            if (parse_antenna(fp, &d->ant[d->n], line) == 0)
                d->n++;
        }
    }

    fclose(fp);
    return (d->n > 0) ? 0 : -1;
}

/* ----------------------------------------------------------------------------
 * 按型号+序列号查找接收机天线
 * -------------------------------------------------------------------------- */
int atx_get_ant(const AtxData* d, const char* type, const char* serial, AtxAntenna* out)
{
    if (!d || !type || !serial || !out) return 0;
    for (int i = 0; i < d->n; i++)
    {
        if (d->ant[i].is_satellite) continue;
        if (strcmp(d->ant[i].type, type) == 0 && strcmp(d->ant[i].serial, serial) == 0)
        {
            *out = d->ant[i];
            return 1;
        }
    }
    return 0;
}

/* ----------------------------------------------------------------------------
 * 按天线型号查找接收机天线（忽略序列号，返回首个匹配）
 * -------------------------------------------------------------------------- */
int atx_get_ant_by_type(const AtxData* d, const char* type, AtxAntenna* out)
{
    if (!d || !type || !out) return 0;
    for (int i = 0; i < d->n; i++)
    {
        if (d->ant[i].is_satellite) continue;
        if (strcmp(d->ant[i].type, type) == 0)
        {
            *out = d->ant[i];
            return 1;
        }
    }
    return 0;
}

/* ----------------------------------------------------------------------------
 * 按卫星代码查找卫星天线
 * -------------------------------------------------------------------------- */
int atx_get_sat(const AtxData* d, const char* sat_code, AtxAntenna* out)
{
    if (!d || !sat_code || !out) return 0;
    for (int i = 0; i < d->n; i++)
    {
        if (!d->ant[i].is_satellite) continue;
        if (strcmp(d->ant[i].satcode, sat_code) == 0)
        {
            *out = d->ant[i];
            return 1;
        }
    }
    return 0;
}

/* 将(年,月,日,时,分,秒)转为可比较的双精度值(用于先后比较，非物理意义) */
static double time_to_compare(int y, int m, int d, int hh, int mm, double ss)
{
    /* 近似：年*1000 + 年内天数*1.0 + 秒/86400，仅用于大小比较 */
    static const int mdays[] = {0,31,28,31,30,31,30,31,31,30,31,30,31};
    int leap = ((y % 4 == 0 && y % 100 != 0) || (y % 400 == 0)) ? 1 : 0;
    int doy = 0;
    for (int i = 1; i < m; i++) doy += mdays[i] + (i == 2 ? leap : 0);
    doy += d;
    return (double)y * 1000.0 + (double)doy + ((double)hh * 3600.0 + (double)mm * 60.0 + ss) / 86400.0;
}

/* ----------------------------------------------------------------------------
 * 按卫星代码与观测时刻查找有效期覆盖的卫星天线
 * -------------------------------------------------------------------------- */
int atx_get_sat_at(const AtxData* d, const char* sat_code,
                   int year, int month, int day,
                   int hour, int min, double sec,
                   AtxAntenna* out)
{
    if (!d || !sat_code || !out) return 0;
    double t_obs = time_to_compare(year, month, day, hour, min, sec);
    int first_idx = -1;
    for (int i = 0; i < d->n; i++)
    {
        if (!d->ant[i].is_satellite) continue;
        if (strcmp(d->ant[i].satcode, sat_code) != 0) continue;
        if (first_idx == -1) first_idx = i;
        if (!d->ant[i].valid_valid) continue;
        double t_from = time_to_compare(d->ant[i].vf_year, d->ant[i].vf_month, d->ant[i].vf_day,
                                        d->ant[i].vf_hour, d->ant[i].vf_min, d->ant[i].vf_sec);
        double t_until = time_to_compare(d->ant[i].vu_year, d->ant[i].vu_month, d->ant[i].vu_day,
                                         d->ant[i].vu_hour, d->ant[i].vu_min, d->ant[i].vu_sec);
        if (t_obs >= t_from && t_obs <= t_until)
        {
            *out = d->ant[i];
            return 1;
        }
    }
    /* 未找到有效期覆盖的记录，退化为首个匹配 */
    if (first_idx != -1)
    {
        *out = d->ant[first_idx];
        return 1;
    }
    return 0;
}

/* ----------------------------------------------------------------------------
 * 取指定频点的 PCO
 * -------------------------------------------------------------------------- */
int atx_get_freq_pco(const AtxAntenna* ant, const char* freq_code,
                     double* north, double* east, double* up)
{
    if (!ant || !freq_code) return 0;
    for (int i = 0; i < ant->nfreq; i++)
    {
        if (strcmp(ant->freq[i].code, freq_code) == 0)
        {
            if (north) *north = ant->freq[i].north;
            if (east)  *east  = ant->freq[i].east;
            if (up)    *up    = ant->freq[i].up;
            return 1;
        }
    }
    return 0;
}

const AtxFreq* atx_get_freq(const AtxAntenna* ant, const char* freq_code)
{
    if (!ant || !freq_code) return NULL;
    for (int i = 0; i < ant->nfreq; i++)
    {
        if (strcmp(ant->freq[i].code, freq_code) == 0)
            return &ant->freq[i];
    }
    return NULL;
}

void atx_freq_pco(const AtxFreq* freq, double* north, double* east, double* up)
{
    if (!freq) return;
    if (north) *north = freq->north;
    if (east)  *east  = freq->east;
    if (up)    *up    = freq->up;
}

/* ----------------------------------------------------------------------------
 * 插值获取 PCV(mm)
 * -------------------------------------------------------------------------- */
double atx_interp_pcv(const AtxFreq* freq, double az_deg, double zn_deg)
{
    if (!freq || !freq->pcv || freq->nzen <= 0) return 0.0;

    /* 天顶角夹逼 */
    double zn = zn_deg;
    if (zn < freq->zen1) zn = freq->zen1;
    if (zn > freq->zen2) zn = freq->zen2;
    double zidx = (zn - freq->zen1) / freq->dzen;
    int zi = (int)floor(zidx);
    if (zi < 0) zi = 0;
    if (zi >= freq->nzen - 1) zi = freq->nzen - 2;
    double zfrac = zidx - zi;

    if (freq->nazi <= 1 || freq->dazi <= 0.0)
    {
        /* 仅天顶依赖(NOAZI / 卫星) */
        double v0 = freq->pcv[zi];
        double v1 = freq->pcv[zi + 1];
        return v0 + (v1 - v0) * zfrac;
    }

    /* 方位角夹逼 */
    double az = az_deg;
    while (az < 0.0) az += 360.0;
    while (az >= 360.0) az -= 360.0;
    double aidx = az / freq->dazi;
    int ai = (int)floor(aidx);
    if (ai < 0) ai = 0;
    if (ai >= freq->nazi - 1) ai = freq->nazi - 2;
    double afrac = aidx - ai;

    double v00 = freq->pcv[ai * freq->nzen + zi];
    double v01 = freq->pcv[ai * freq->nzen + zi + 1];
    double v10 = freq->pcv[(ai + 1) * freq->nzen + zi];
    double v11 = freq->pcv[(ai + 1) * freq->nzen + zi + 1];

    double vz0 = v00 + (v10 - v00) * afrac;
    double vz1 = v01 + (v11 - v01) * afrac;
    return vz0 + (vz1 - vz0) * zfrac;
}

/* ----------------------------------------------------------------------------
 * 清空数据集合
 * -------------------------------------------------------------------------- */
void atx_clear(AtxData* d)
{
    if (!d) return;
    for (int i = 0; i < d->n; i++)
    {
        for (int j = 0; j < d->ant[i].nfreq; j++)
        {
            if (d->ant[i].freq[j].pcv)
            {
                free(d->ant[i].freq[j].pcv);
                d->ant[i].freq[j].pcv = NULL;
            }
            if (d->ant[i].freq[j].pcv_noazi)
            {
                free(d->ant[i].freq[j].pcv_noazi);
                d->ant[i].freq[j].pcv_noazi = NULL;
            }
        }
    }
    d->n = 0;
}
