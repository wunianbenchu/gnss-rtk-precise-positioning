/* ============================================================================
 * 24o.h —— RINEX 观测数据文件（.24o）读取模块接口
 * ----------------------------------------------------------------------------
 * 来源说明：从「01_实验一_观测文件读取\RINEX_Parser\main1.c」中提取的观测文件
 *           读取核心逻辑，封装为独立可复用模块。所有解析规则与原实现完全一致，
 *           未做任何读取逻辑修改。
 * 语言标准：纯 C（无任何外部依赖库）
 * ============================================================================ */
#ifndef RINEX_24O_H
#define RINEX_24O_H

#include <stdio.h>

/* ------------------------------- 宏定义 ---------------------------------- */
#define MAX_LINE_LEN       4096   /* 观测文件单行最大长度(字符)            */
#define MAX_OBS_PER_SYS    128    /* 单个系统最大观测类型数量              */
#define MAX_SAT_PER_EPOCH  512    /* 单个历元最大卫星数量                  */
#define MAX_PRN_PER_SYS    64     /* 单个系统最大PRN数量                   */

/* 系统优先级索引：Galileo→BDS→GLONASS→GPS（与原实现一致） */
#define SYS_GAL  0
#define SYS_BDS  1
#define SYS_GLO  2
#define SYS_GPS  3

/* ------------------------------ 结构体定义 -------------------------------- */
/* 单个频点的观测值 */
typedef struct
{
    double C;      /* 伪距(m)       */
    double L;      /* 载波相位(周)  */
    double D;      /* 多普勒(Hz)    */
    double S;      /* 信噪比(dBHz)  */
    char   band;   /* 该频点所属频段字符(如GPS为'1'/'2')，未选中时为'\0' */
    char   code;   /* 跟踪模式(码)，如 C/W/X/P/Y 等，未选中时为'\0'      */
} FreqObs;

/* 单颗卫星的双频数据：freq[0]=主频，freq[1]=次频 */
typedef struct
{
    char    sys;        /* 系统标识(G/R/C/E)                                */
    int     prn;        /* 卫星PRN号                                        */
    FreqObs freq[2];    /* 两个频点的观测值                                 */
} SatData;

/* 单个完整历元 */
typedef struct
{
    int    year, month, day;      /* 观测日期(文件记录时间系)               */
    int    hour, minute;          /* 观测时刻                               */
    double second;                /* 观测秒(含小数)                         */
    int    epoch_flag;            /* 历元标志(0正常历元，非0事件历元)        */
    int    sat_num;               /* 本历元实际解析出的卫星个数              */
    SatData sat[MAX_SAT_PER_EPOCH]; /* 卫星列表(已按 系统索引+PRN 升序排列)  */
} ObsEpoch;

/* RINEX 观测文件句柄：内容对调用方透明，只能配合下方三个接口函数使用 */
typedef struct
{
    FILE* fp;                              /* 文件指针                      */
    int   header_end;                       /* 头部是否解析完成               */
    int   sys_obs_count[4];                 /* 各系统观测类型总数             */
    char  obs_types[4][MAX_OBS_PER_SYS][4]; /* 各系统观测类型列表             */
    int   prn_obs_count[4][MAX_PRN_PER_SYS];
    /* 兼容 RINEX2.x 风格头的 PRN / # OF OBS 统计（与原实现一致，保留） */

    /* ---- 跨调用历元缓冲（内部使用，调用方无需关心） ---- */
    int    pend_year, pend_month, pend_day, pend_hour, pend_minute;
    double pend_second;
    int    pend_flag;                       /* 当前未返回历元的历元标志      */
    int    pend_count;                      /* 已收集的卫星数                */
    SatData pend_sat[MAX_SAT_PER_EPOCH];
} RinexObsReader;

/* ------------------------------- 函数声明 -------------------------------- */
/* 打开观测文件并解析文件头
 * 输入: r        -- 句柄指针(由调用方分配，可为栈上对象)
 *       filename -- 观测文件路径
 * 返回: 0 成功；-1 打开失败或头部解析失败                                  */
int rnx_obs_open(RinexObsReader* r, const char* filename);

/* 读取下一个历元
 * 输入: r  -- 已打开的句柄指针
 *       ep -- 历元结构指针(本函数填充 年/月/日/时/分/秒、历元标志、
 *             卫星列表 sat[] 与卫星数 sat_num)
 * 返回: 1 成功读取一个历元；0 文件结束；-1 参数或格式错误                  */
int rnx_obs_read_epoch(RinexObsReader* r, ObsEpoch* ep);

/* 关闭观测文件并复位句柄 */
void rnx_obs_close(RinexObsReader* r);

#endif /* RINEX_24O_H */