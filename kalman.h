#ifndef KALMAN_H
#define KALMAN_H
/* ============================================================================
 * kalman.h —— 卡尔曼滤波参数估计模块（状态初始化 / 时间预测 / 量测更新 / 回写）
 * ----------------------------------------------------------------------------
 * 状态向量（按参数索引组织，全局唯一定义）:
 *     X = [ dx, dy, dz, N1_1, N2_1, N1_2, N2_2, ... ]^T
 *   索引 0/1/2   : 流动站坐标改正量(相对线性化参考点，m)
 *   索引 3+2s    : 第 s 号模糊度槽的 L1 双差模糊度(周)
 *   索引 3+2s+1  : 第 s 号模糊度槽的 L2 双差模糊度(周)
 *   模糊度槽按卫星 PRN 注册，同一颗卫星在一个连续弧段内复用同一槽位。
 *
 * 滤波流程:
 *   1. kal_amb_maint   —— 历元间模糊度状态维护(新弧段/周跳初值、参考星切换变换)
 *   2. kal_predict     —— 时间预测 P = F·P·F^T + Q (F = I，静态)
 *   3. kal_update      —— 按参数索引抽取子状态与子协方差，计算验前残差、
 *                         验前残差协方差 S = H·P·H^T + R、增益 K = P·H^T·S^-1、
 *                         状态修正，Joseph 形式更新协方差，按索引回写
 * 语言标准：纯 C
 * ========================================================================== */

#include "gnss_common.h"
#include "ddmodel.h"

/* ------------------------------ 滤波参数配置 ------------------------------ */
#define KAL_AMB_PRIOR_VAR   25.0          /* 模糊度先验方差 (5 周)^2             */
#define KAL_POS_PROC_VAR    25.0e-6      /* 位置过程噪声方差 (5 mm)^2/历元      */
#define KAL_PHASE_SCREEN    0.50         /* 相位预测量残差筛选阈值 (m)          */

/* 初始化：位置先验标准差 pos_sigma (m)，其余状态清零 */
void kal_init(double pos_sigma);

/* 检核模式：固定位置参数(仅调试用) */
void kal_fix_position(int on);

/* 时间预测：状态转移 F = I（静态），仅叠加位置过程噪声 */
void kal_predict(double dt);

/* 相位预测量残差筛选：用预测状态(位置 + 模糊度)计算双差载波预测量，
 * 若某卫星残差超过 KAL_PHASE_SCREEN(米)，说明该卫星模糊度已失效(未探测到
 * 的周跳、粗差或新弧段)，按当前观测重新赋予浮点初值。返回重置的卫星数。
 * 该步骤作为周跳探测的兜底，避免单颗卫星粗差被滤波吸收后污染整个解。 */
int kal_screen_phase(const DdObs* dm);

/* 历元模糊度状态维护
 * 输入: dm         -- 本历元双差观测系统（提供参考星/非参考星与观测值）
 *       ref_slip   -- 参考星本历元是否发生周跳/新弧段
 *       ref_changed-- 参考星是否与上一历元不同
 *       slip_prn   -- 本历元发生周跳(或新弧段)的卫星 PRN 列表
 *       nslip      -- 列表长度
 * 说明: 首历元、参考星周跳、或新参考星尚无有效模糊度状态时，全部模糊度
 *       按本历元双差观测重新赋予浮点初值；否则仅在参考星变化时对模糊度
 *       状态做线性变换(见实现说明)，并逐个初始化新弧段卫星。            */
void kal_amb_maint(const DdObs* dm, int ref_slip, int ref_changed,
                   const int* slip_prn, int nslip);

/* 量测更新：返回 1 成功，0 数值失败（奇异或维数越界） */
int kal_update(const DdObs* dm);

/* 状态/方差/残差查询 */
double kal_state(int i);        /* 第 i 号参数估值            */
double kal_var(int i);          /* 第 i 号参数方差            */
double kal_resid(int i);        /* 第 i 个观测的验后残差      */
double kal_innov(int i);        /* 第 i 个观测的验前残差      */

/* 卫星本历元缺失：使其模糊度状态失效，再出现时按新弧段重新初始化 */
void kal_invalidate_prn(int prn);

/* 查询某卫星的模糊度状态是否有效（供参考星选取使用） */
int kal_amb_valid(int prn);

/* 查询某卫星的模糊度槽号（-1 表示未注册） */
int kal_slot_of(int prn);

#endif /* KALMAN_H */
