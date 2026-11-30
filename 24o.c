#define _CRT_SECURE_NO_WARNINGS
#include "24o.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

/* ============================================================================
 * 24o.c —— RINEX 观测数据文件(.24o)读取模块实现
 * ----------------------------------------------------------------------------
 * 读取逻辑与「01_实验一_观测文件读取\RINEX_Parser\main1.c」完全一致：
 *   - 头部解析：SYS / # / OBS TYPES、PRN / # OF OBS、END OF HEADER
 *   - 历元解析：历元头">"行 8 字段；卫星记录行按 3+i*16 列偏移取 14 列数值
 *   - 频点选择：按 系统频段+跟踪码优先级串 选择两个频点(主频/次频)的 C/L/D/S
 * 仅做了模块化封装(open/read_epoch/close)，未修改任何解析规则。
 * ========================================================================== */

/* 各系统频点跟踪码优先级串（与原实现一致，字符串越靠后优先级越高） */
static const char* GPS_L1_PRI  = "CSLXPWYM";  /* GPS L1    */
static const char* GPS_L2_PRI  = "CDSLXPWYM"; /* GPS L2    */
static const char* GLO_PRI     = "CP";        /* GLONASS   */
static const char* BDS_PRI     = "IQX";       /* BDS       */
static const char* GAL_E1_PRI  = "ABCXZ";     /* Galileo E1 */
static const char* GAL_E5A_PRI = "IQX";       /* Galileo E5a */

/* 系统字符 → 优先级索引（与原实现一致） */
static int get_sys_idx(char c)
{
    switch (c) {
    case 'E': return SYS_GAL;
    case 'C': return SYS_BDS;
    case 'R': return SYS_GLO;
    case 'G': return SYS_GPS;
    default:  return -1;
    }
}

/* 获取码在优先级串中的位置（与原实现一致） */
static int get_priority(char code, const char* pri_str)
{
    char* pos = strchr(pri_str, code);
    return pos ? (int)(pos - pri_str) : -1;
}

/* 历元内卫星排序：按 系统索引+PRN 升序（与原实现 write_epoch 中的排序一致） */
static int sat_cmp(const void* a, const void* b)
{
    const SatData* sa = (const SatData*)a;
    const SatData* sb = (const SatData*)b;
    int idx_a = get_sys_idx(sa->sys);
    int idx_b = get_sys_idx(sb->sys);
    if (idx_a != idx_b) return idx_a - idx_b;
    return sa->prn - sb->prn;
}

/* 提取头文件标签：取第61~80列并去掉首尾空白（与原实现一致） */
static void get_rinex_label(char* line, char* label)
{
    memset(label, 0, 21);
    size_t len = strlen(line);
    if (len >= 60)
    {
        strncpy(label, line + 60, 20);
        label[20] = '\0';
    }
    char* start = label;
    while (*start == ' ') start++;
    char* end = start + strlen(start) - 1;
    while (end > start && (*end == ' ' || *end == '\r' || *end == '\n')) end--;
    *(end + 1) = '\0';
    memmove(label, start, strlen(start) + 1);
}

/* ----------------------------------------------------------------------------
 * 打开观测文件并解析文件头
 * 返回: 0 成功；-1 打开失败或未找到 END OF HEADER
 * -------------------------------------------------------------------------- */
int rnx_obs_open(RinexObsReader* r, const char* filename)
{
    if (!r || !filename) return -1;
    memset(r, 0, sizeof(*r));
    r->fp = fopen(filename, "r");
    if (!r->fp) return -1;

    char line[MAX_LINE_LEN] = { 0 };
    char label[21] = { 0 };
    int header_end = 0;
    int cur_sys = -1;
    int cur_prn_sys = -1;
    int cur_prn_num = -1;
    int cur_type_idx = 0;      /* 统计卫星实际非零观测类型数量 */
    int type_index = 0;        /* 跨行类型序号（原实现新增） */

    while (fgets(line, MAX_LINE_LEN, r->fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        get_rinex_label(line, label);

        if (strcmp(label, "END OF HEADER") == 0)
        {
            header_end = 1;
            /* 保存最后一个卫星的计数（与原实现一致） */
            if (cur_prn_sys != -1 && cur_prn_num != -1)
                r->prn_obs_count[cur_prn_sys][cur_prn_num] = cur_type_idx;
            break;   /* 文件指针已位于 END OF HEADER 的下一行 */
        }

        if (strcmp(label, "SYS / # / OBS TYPES") == 0)
        {
            if (line[0] != ' ')
            {
                char sys_c = line[0];
                cur_sys = get_sys_idx(sys_c);
                if (cur_sys == -1)
                {
                    cur_sys = -1;
                    continue;
                }
                sscanf(line + 4, "%d", &r->sys_obs_count[cur_sys]);
                memset(r->obs_types[cur_sys], 0, sizeof(r->obs_types[cur_sys]));

                int idx = 0;
                char* p = line + 6;
                while (idx < r->sys_obs_count[cur_sys] && idx < MAX_OBS_PER_SYS)
                {
                    while (*p == ' ') p++;
                    if (!*p) break;
                    if (p - line >= 60) break;
                    strncpy(r->obs_types[cur_sys][idx], p, 3);
                    r->obs_types[cur_sys][idx][3] = '\0';
                    idx++;
                    p += 3;
                }
            }
            else if (cur_sys != -1)   /* 续行：继续追加观测类型 */
            {
                int idx = 0;
                while (idx < r->sys_obs_count[cur_sys] && r->obs_types[cur_sys][idx][0] != '\0') idx++;
                char* p = line + 6;
                while (idx < r->sys_obs_count[cur_sys] && idx < MAX_OBS_PER_SYS)
                {
                    while (*p == ' ') p++;
                    if (!*p) break;
                    if (p - line >= 60) break;
                    strncpy(r->obs_types[cur_sys][idx], p, 3);
                    r->obs_types[cur_sys][idx][3] = '\0';
                    idx++;
                    p += 3;
                }
            }
        }
        else if (strcmp(label, "PRN / # OF OBS") == 0)   /* RINEX2.x 风格头兼容解析 */
        {
            char sys_buf[2] = { 0 };
            int prn;

            /* 如果行首是字母，说明开始新卫星 */
            if (sscanf(line, " %1[a-zA-Z]%2d", sys_buf, &prn) == 2)
            {
                /* 保存上一个卫星的统计 */
                if (cur_prn_sys != -1 && cur_prn_num != -1)
                    r->prn_obs_count[cur_prn_sys][cur_prn_num] = cur_type_idx;

                /* 初始化新卫星 */
                cur_prn_sys = get_sys_idx(sys_buf[0]);
                cur_prn_num = prn;
                cur_type_idx = 0;        /* 重置非零计数器 */
                type_index = 0;          /* 类型序号从0开始 */
            }

            if (cur_prn_sys != -1 && cur_prn_num != -1)
            {
                int total = r->sys_obs_count[cur_prn_sys];
                char* p = line + 6;      /* 数据区从第7列开始（索引6） */

                while (type_index < total && p < line + 60)
                {
                    char field[7] = { 0 };
                    int val;
                    strncpy(field, p, 6);          /* 每个计数值占6列 */
                    if (sscanf(field, "%d", &val) == 1)
                    {
                        if (val > 0)
                            cur_type_idx++;         /* 只有实际存在的类型才计数 */
                    }
                    type_index++;
                    p += 6;
                }
            }
        }
        memset(line, 0, MAX_LINE_LEN);
    }

    if (!header_end)
    {
        fclose(r->fp);
        r->fp = NULL;
        return -1;
    }
    r->header_end = 1;
    return 0;
}

/* ----------------------------------------------------------------------------
 * 内部函数：把内部缓冲中已收集完整的历元发射到调用方
 * 说明：与原实现"遇到下一个'>'行时输出上一个历元、文件结束输出最后一个历元"
 *       的行为完全等价；排序规则与原实现 write_epoch 一致。
 * -------------------------------------------------------------------------- */
static void emit_pending(RinexObsReader* r, ObsEpoch* ep)
{
    ep->year       = r->pend_year;
    ep->month      = r->pend_month;
    ep->day        = r->pend_day;
    ep->hour       = r->pend_hour;
    ep->minute     = r->pend_minute;
    ep->second     = r->pend_second;
    ep->epoch_flag = r->pend_flag;
    ep->sat_num    = r->pend_count;
    memcpy(ep->sat, r->pend_sat, sizeof(SatData) * r->pend_count);
    /* 按 系统索引+PRN 升序排序（与原实现一致） */
    qsort(ep->sat, ep->sat_num, sizeof(SatData), sat_cmp);
    r->pend_count = 0;
}

/* ----------------------------------------------------------------------------
 * 读取下一个历元
 * 返回: 1 成功读取一个历元；0 文件结束；-1 参数错误
 * 说明：与原实现不同之处仅在于——原实现只输出"整分且秒为0"的历元用于演示，
 *       本模块返回全部正常历元（事件历元仍按原逻辑跳过），保证数据完整。
 * -------------------------------------------------------------------------- */
int rnx_obs_read_epoch(RinexObsReader* r, ObsEpoch* ep)
{
    if (!r || !r->fp || !ep) return -1;

    char line[MAX_LINE_LEN] = { 0 };
    size_t line_len = 0;
    int emitted = 0;

    while (fgets(line, MAX_LINE_LEN, r->fp))
    {
        line[strcspn(line, "\r\n")] = '\0';
        line_len = strlen(line);

        if (line[0] == '>')
        {
            /* 上一个历元的卫星记录已全部读入，先发射（与原实现一致） */
            if (r->pend_count > 0)
            {
                emit_pending(r, ep);
                emitted = 1;
            }

            /* 解析新历元头：8个字段（与原实现一致） */
            int sat_num_decl = 0;
            sscanf(line + 1, "%d %d %d %d %d %lf %d %d",
                &r->pend_year, &r->pend_month, &r->pend_day,
                &r->pend_hour, &r->pend_minute, &r->pend_second,
                &r->pend_flag, &sat_num_decl);
            if (r->pend_year < 100) r->pend_year += 1900;

            if (r->pend_flag != 0)
            {
                /* 事件历元：跳过其全部卫星记录行（与原实现一致） */
                for (int i = 0; i < sat_num_decl; i++)
                    fgets(line, MAX_LINE_LEN, r->fp);
                if (emitted) return 1;   /* 先交回已完成的历元 */
                continue;                /* 事件历元本身不构成输出历元 */
            }

            if (emitted) return 1;       /* 新历元的数据行留待下次调用读取 */
        }
        else
        {
            if (r->pend_count >= MAX_SAT_PER_EPOCH || (int)line_len < 3) continue;

            char sys = line[0];
            int prn;
            sscanf(line + 1, "%2d", &prn);
            int sys_idx = get_sys_idx(sys);
            if (sys_idx == -1 || r->sys_obs_count[sys_idx] == 0) continue;

            /* 与原实现一致：始终使用系统定义的观测类型总数，确保字段对齐 */
            int obs_cnt = r->sys_obs_count[sys_idx];
            SatData* sat = &r->pend_sat[r->pend_count];
            /* 等价于原实现"每个历元头处 memset(sat_list,0)"的整体清零，
             * 避免上一历元同槽位卫星的残留数据泄漏到本历元 */
            memset(sat, 0, sizeof(*sat));
            sat->sys = sys; sat->prn = prn;

            /* 观测值读取（与原实现一致：从字段起始取14列） */
            double obs_vals[MAX_OBS_PER_SYS] = { 0 };
            for (int i = 0; i < obs_cnt && i < MAX_OBS_PER_SYS; i++)
            {
                int val_start = 3 + i * 16;                /* 该观测字段的起始列（0-based） */
                if (val_start + 14 > (int)line_len) continue;   /* 确保完整字段存在 */
                char val_buf[15] = { 0 };
                strncpy(val_buf, line + val_start, 14);    /* 提取数值部分（14列） */
                if (sscanf(val_buf, "%lf", &obs_vals[i]) != 1)
                    obs_vals[i] = 0.0;                     /* 解析失败则置零 */
            }

            /* 频点和优先级配置（与原实现完全一致） */
            const char* pri_str[2] = { 0 };
            char target_bands[2][8] = { 0 };
            switch (sys_idx)
            {
            case SYS_GPS: pri_str[0] = GPS_L1_PRI; pri_str[1] = GPS_L2_PRI; strcpy(target_bands[0], "1"); strcpy(target_bands[1], "2"); break;
            case SYS_GLO: pri_str[0] = GLO_PRI; pri_str[1] = GLO_PRI; strcpy(target_bands[0], "1"); strcpy(target_bands[1], "2"); break;
            case SYS_BDS: pri_str[0] = BDS_PRI; pri_str[1] = BDS_PRI; strcpy(target_bands[0], "2"); strcpy(target_bands[1], "6"); break;
            case SYS_GAL: pri_str[0] = GAL_E1_PRI; pri_str[1] = GAL_E5A_PRI; strcpy(target_bands[0], "1"); strcpy(target_bands[1], "5"); break;
            }

            /* 为两个频点各自选择优先级最高的伪距观测（与原实现一致） */
            int best_c_idx[2] = { -1, -1 };
            char best_band[2] = { 0 }, best_code[2] = { 0 };
            int best_pri[2] = { -1, -1 };
            for (int f = 0; f < 2; f++)
            {
                for (int i = 0; i < obs_cnt && i < MAX_OBS_PER_SYS; i++)
                {
                    char* type = r->obs_types[sys_idx][i];
                    if (type[0] != 'C' || !strchr(target_bands[f], type[1]) || fabs(obs_vals[i]) < 1000.0)
                        continue;
                    int p = get_priority(type[2], pri_str[f]);
                    if (p > best_pri[f])
                    {
                        best_pri[f] = p; best_code[f] = type[2]; best_c_idx[f] = i; best_band[f] = type[1];
                    }
                }
            }

            /* 按选定的 频段+码 匹配同频点的 L/D/S 观测（与原实现一致） */
            for (int f = 0; f < 2; f++)
            {
                if (best_c_idx[f] == -1) continue;
                char band = best_band[f], code = best_code[f];
                int c_idx = best_c_idx[f], d_idx = -1, l_idx = -1, s_idx = -1;

                for (int i = 0; i < obs_cnt && i < MAX_OBS_PER_SYS; i++)
                {
                    char* type = r->obs_types[sys_idx][i];
                    if (type[1] == band && type[2] == code)
                    {
                        if (type[0] == 'D') d_idx = i;
                        else if (type[0] == 'L') l_idx = i;
                        else if (type[0] == 'S') s_idx = i;
                    }
                }
                sat->freq[f].code = code;
                sat->freq[f].band = band;
                sat->freq[f].C = obs_vals[c_idx];
                if (d_idx != -1) sat->freq[f].D = obs_vals[d_idx];
                if (l_idx != -1) sat->freq[f].L = obs_vals[l_idx];
                if (s_idx != -1) sat->freq[f].S = obs_vals[s_idx];
            }
            r->pend_count++;
        }
        memset(line, 0, MAX_LINE_LEN);
    }

    /* 文件结束：发射最后一个历元（与原实现文件尾输出逻辑等价） */
    if (r->pend_count > 0)
    {
        emit_pending(r, ep);
        return 1;
    }
    return 0;
}

/* 关闭观测文件并复位句柄 */
void rnx_obs_close(RinexObsReader* r)
{
    if (!r) return;
    if (r->fp)
    {
        fclose(r->fp);
        r->fp = NULL;
    }
}