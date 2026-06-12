"""
===============================================================================
IEEE 10机39节点系统 短路计算程序
===============================================================================

基于对称分量法(Symmetrical Components)，计算电力系统四种短路故障类型下的
故障电流、节点电压和支路电流。

理论基础:
    对称分量法将不对称的三相系统分解为三个独立的对称序分量:
    - 正序 (positive sequence): 与正常运行方向相同的对称三相系统
    - 负序 (negative sequence): 与正常运行方向相反的对称三相系统
    - 零序 (zero sequence): 三相同相位的分量

    对于故障点f,利用戴维南定理可得三个序网的电压方程:
        U_f(1) = U_f(0) - Z_ff(1) * I_f(1)    ... (5-1)
        U_f(2) = 0      - Z_ff(2) * I_f(2)    ... (5-1)
        U_f(0) = 0      - Z_ff(0) * I_f(0)    ... (5-1)

    其中:
        U_f(1), U_f(2), U_f(0) — 故障点正序、负序、零序电压
        I_f(1), I_f(2), I_f(0) — 故障点正序、负序、零序电流
        Z_ff(1), Z_ff(2), Z_ff(0) — 故障点各序自阻抗（阻抗矩阵对角元素）
        U_f(0)（右侧） — 故障前正常电压（标幺值取1.0）

四种短路类型的边界条件和故障电流公式:

    1) 单相接地短路 (Single Phase Ground Fault):
       边界条件: I_f(1) = I_f(2) = I_f(0)
       故障电流: I_f(1) = I_f(2) = I_f(0) = U0 / (Z_ff(1) + Z_ff(2) + Z_ff(0))  ... (5-6)

    2) 两相短路 (Phase-to-Phase Fault):
       边界条件: I_f(1) = -I_f(2), I_f(0) = 0
       故障电流: I_f(1) = -I_f(2) = U0 / (Z_ff(1) + Z_ff(2)), I_f(0) = 0          ... (5-7)

    3) 两相短路接地 (Double Phase Ground Fault):
       边界条件: U_f(1) = U_f(2) = U_f(0)
       故障电流: I_f(1) = U0 / (Z_ff(1) + Z_ff(2)//Z_ff(0))                        ... (5-8)
                 I_f(2) = -Z_ff(0)/(Z_ff(2)+Z_ff(0)) * I_f(1)
                 I_f(0) = -Z_ff(2)/(Z_ff(2)+Z_ff(0)) * I_f(1)

    4) 三相短路 (Three Phase Fault):
       边界条件: U_f(1) = U_f(2) = 0, I_f(0) = 0
       故障电流: I_f(1) = U0 / Z_ff(1), I_f(2) = 0, I_f(0) = 0                    ... (5-9)

各节点电压计算公式:
    U_i(1) = U0 - Z_if(1) * I_f(1)    ... (5-11)
    U_i(2) = 0   - Z_if(2) * I_f(2)
    U_i(0) = 0   - Z_if(0) * I_f(0)

    其中 Z_if(k) 为第k序网阻抗矩阵第i行第f列的元素。

阻抗矩阵列向量求解:
    阻抗矩阵第f列等于导纳矩阵Y求解以下线性方程的结果:
        Y * Z_f = e_f    ... (5-12)
    其中 e_f 为第f个分量为1、其余为0的单位向量。

计算流程:
    1) 读取原始数据（支路参数、发电机参数）
    2) 形成正序、负序、零序三个序网的节点导纳矩阵
    3) 对给定故障节点，求解各序网阻抗矩阵的第f列
    4) 根据故障类型计算故障点三序电流
    5) 计算各节点三序电压
    6) 计算各支路三序电流和三相电流

参考文献: 韦化等编写的《电力系统程序设计指导书》
===============================================================================
"""
# ============================================================
# 依赖库导入
# ============================================================
import numpy as np       # 数值计算: 矩阵运算、复数运算、线性方程组求解
import yaml              # YAML配置: 读取config/config.yaml配置文件
import csv               # CSV输出: 将计算结果保存为CSV文件（可用Excel打开）
import argparse          # 命令行参数: 解析 --config, --bus, --types 等参数
import logging           # 日志系统: 同时输出到控制台和日志文件
import sys               # 系统模块: 用于日志输出到stdout
from datetime import datetime  # 时间戳: 记录运行时间，用于日志和参数记录
from pathlib import Path       # 路径处理: 跨平台的文件路径操作

# 可视化相关
import matplotlib
matplotlib.use('Agg')  # 使用非交互式后端，无需GUI即可生成PNG图片
import matplotlib.pyplot as plt  # 绘图: 生成电压柱状图、电流对比图等5种图表
# 中文字体设置: 优先使用SimHei和Microsoft YaHei，确保中文标签正常显示
matplotlib.rcParams['font.sans-serif'] = ['SimHei', 'Microsoft YaHei', 'DejaVu Sans']
matplotlib.rcParams['axes.unicode_minus'] = False  # 解决负号显示为方块的问题


# ============================================================
# 1. 原始数据定义
# ============================================================
# IEEE 10机39节点系统（New England System）是一个广泛用于电力系统分析研究的
# 标准测试系统，包含39个节点、10台发电机、46条支路。

# 支路数据格式: [序号, 支路类型, 节点i, 节点j, 正序电抗X, 零序电抗X0]
#
# 支路类型说明:
#   类型1 — 输电线路:
#     正序和零序网络中均为节点i与节点j之间的串联阻抗。
#     零序电抗通常为正序电抗的3倍左右（因零序电流需通过大地回路）。
#
#   类型2 — YN,yn变压器（星形接地-星形接地变压器）:
#     正序和零序网络中均为节点i与节点j之间的串联阻抗。
#     两侧中性点均接地，零序电流可以穿过变压器流通。
#
#   类型3 — YN,d变压器（星形接地-三角形变压器）:
#     正序/负序网络中: 节点i与节点j之间的串联阻抗。
#     零序网络中: 仅节点i（YN侧）通过漏抗接地，节点j（d侧）被隔离。
#     原因: 三角形接法使零序电流在绕组内环流，无法传递到另一侧。
#     注意: 节点i为YN侧（系统侧），节点j为d侧（发电机侧）。
#
# 所有电抗值均为标幺值（per unit）。

branch_data = [
    # ---- 输电线路 (类型1) ----
    [1,  1,  1,  2,  0.0411, 0.1233],   # 线路 1-2
    [2,  1,  1,  39, 0.025,  0.075],    # 线路 1-39
    [3,  1,  2,  3,  0.0151, 0.0453],   # 线路 2-3
    [4,  1,  2,  25, 0.0086, 0.0258],   # 线路 2-25
    [5,  1,  3,  4,  0.0213, 0.0639],   # 线路 3-4
    [6,  1,  3,  18, 0.0133, 0.0399],   # 线路 3-18
    [7,  1,  4,  5,  0.0128, 0.0384],   # 线路 4-5
    [8,  1,  4,  14, 0.0129, 0.0387],   # 线路 4-14
    [9,  1,  5,  6,  0.0026, 0.0078],   # 线路 5-6
    [10, 1,  5,  8,  0.0112, 0.0336],   # 线路 5-8
    [11, 1,  6,  7,  0.0092, 0.0276],   # 线路 6-7
    [12, 1,  6,  11, 0.0082, 0.0246],   # 线路 6-11
    [13, 1,  7,  8,  0.0046, 0.0138],   # 线路 7-8
    [14, 1,  8,  9,  0.0363, 0.1089],   # 线路 8-9
    [15, 1,  9,  39, 0.0250, 0.075],    # 线路 9-39
    [16, 1,  10, 11, 0.0043, 0.0129],   # 线路 10-11
    [17, 1,  10, 13, 0.0043, 0.0129],   # 线路 10-13
    [18, 1,  13, 14, 0.0101, 0.0303],   # 线路 13-14
    [19, 1,  14, 15, 0.0217, 0.0651],   # 线路 14-15
    [20, 1,  15, 16, 0.0094, 0.0282],   # 线路 15-16
    [21, 1,  16, 17, 0.0089, 0.0267],   # 线路 16-17
    [22, 1,  16, 19, 0.0195, 0.0585],   # 线路 16-19
    [23, 1,  16, 21, 0.0135, 0.0405],   # 线路 16-21
    [24, 1,  16, 24, 0.0059, 0.0177],   # 线路 16-24
    [25, 1,  17, 18, 0.0082, 0.0246],   # 线路 17-18
    [26, 1,  17, 27, 0.0173, 0.0519],   # 线路 17-27
    [27, 1,  21, 22, 0.014,  0.042],    # 线路 21-22
    [28, 1,  22, 23, 0.0096, 0.0288],   # 线路 22-23
    [29, 1,  23, 24, 0.035,  0.105],    # 线路 23-24
    [30, 1,  25, 26, 0.0323, 0.0969],   # 线路 25-26
    [31, 1,  26, 27, 0.0147, 0.0441],   # 线路 26-27
    [32, 1,  26, 28, 0.0474, 0.1422],   # 线路 26-28
    [33, 1,  26, 29, 0.0625, 0.1875],   # 线路 26-29
    [34, 1,  28, 29, 0.0151, 0.0453],   # 线路 28-29

    # ---- YN,yn变压器 (类型2) ----
    [35, 2,  12, 11, 0.0435, 0.087],    # 变压器 12(YN)-11(yn)
    [36, 2,  12, 13, 0.0435, 0.087],    # 变压器 12(YN)-13(yn)
    [46, 2,  19, 20, 0.0138, 0.0276],   # 变压器 19(YN)-20(yn)

    # ---- YN,d变压器 (类型3) ----
    # 节点i为YN侧（系统侧），节点j为d侧（发电机侧）
    [37, 3,  6,  31, 0.025,  0.05],     # 变压器 6(YN)-31(d), 连接发电机G31
    [38, 3,  10, 32, 0.02,   0.04],     # 变压器 10(YN)-32(d), 连接发电机G32
    [39, 3,  19, 33, 0.0142, 0.0284],   # 变压器 19(YN)-33(d), 连接发电机G33
    [40, 3,  20, 34, 0.018,  0.036],    # 变压器 20(YN)-34(d), 连接发电机G34
    [41, 3,  22, 35, 0.0143, 0.0286],   # 变压器 22(YN)-35(d), 连接发电机G35
    [42, 3,  23, 36, 0.0272, 0.0544],   # 变压器 23(YN)-36(d), 连接发电机G36
    [43, 3,  25, 37, 0.0232, 0.0464],   # 变压器 25(YN)-37(d), 连接发电机G37
    [44, 3,  2,  30, 0.0181, 0.0362],   # 变压器 2(YN)-30(d), 连接发电机G30
    [45, 3,  29, 38, 0.0156, 0.0312],   # 变压器 29(YN)-38(d), 连接发电机G38
]

# 发电机参数格式: [节点编号, 直轴次暂态电抗xd", 负序电抗x2]
#
# 在短路计算中:
#   - 正序网络: 发电机用次暂态电抗xd"表示，建模为从节点到参考节点的接地阻抗
#   - 负序网络: 发电机用负序电抗x2表示，同样建模为接地阻抗
#   - 零序网络: 发电机通过YNd变压器的三角形侧隔离，不参与零序网络
#
# 所有电抗值均为标幺值。

gen_data = [
    [30, 1.2019, 1.1475],   # 发电机G30: xd"=1.2019, x2=1.1475
    [31, 1.2245, 1.1222],   # 发电机G31: xd"=1.2245, x2=1.1222
    [32, 0.8394, 0.9642],   # 发电机G32: xd"=0.8394, x2=0.9642
    [33, 1.1103, 1.0651],   # 发电机G33: xd"=1.1103, x2=1.0651
    [34, 0.8616, 0.9583],   # 发电机G34: xd"=0.8616, x2=0.9583
    [35, 0.8251, 0.9610],   # 发电机G35: xd"=0.8251, x2=0.9610
    [36, 1.4465, 1.2302],   # 发电机G36: xd"=1.4465, x2=1.2302
    [37, 0.8455, 0.9488],   # 发电机G37: xd"=0.8455, x2=0.9488
    [38, 1.2165, 1.1358],   # 发电机G38: xd"=1.2165, x2=1.1358
    [39, 0.9572, 0.9966],   # 发电机G39: xd"=0.9572, x2=0.9966
]

N_BUS = 39  # 系统节点总数（编号1~39）


# ============================================================
# 2. 形成序网导纳矩阵
# ============================================================
#
# 节点导纳矩阵 Y 是 N×N 阶稀疏矩阵，其元素 Y_ij 的物理意义:
#   - 对角元素 Y_ii: 节点i的所有自导纳之和（包括接地支路）
#   - 非对角元素 Y_ij: 节点i与节点j之间的互导纳（负值）
#
# 对于连接节点i和节点j的串联阻抗 z，其导纳为 y = 1/z，对导纳矩阵的贡献:
#   Y_ii += y    (节点i的自导纳增加)
#   Y_jj += y    (节点j的自导纳增加)
#   Y_ij -= y    (互导纳)
#   Y_ji -= y    (互导纳，对称)
#
# 对于从节点i到参考节点（地）的接地阻抗 z，导纳 y = 1/z 的贡献:
#   Y_ii += y    (仅增加节点i的自导纳)
#
# 三个序网的导纳矩阵分别对应:
#   正序: 包含所有元件，发电机用xd"建模
#   负序: 拓扑与正序相同，发电机用x2建模
#   零序: 拓扑不同（受变压器接法影响），发电机不参与

def form_admittance_matrix(branches, generators, n_bus, seq='positive'):
    """
    形成序网节点导纳矩阵。

    参数:
        branches  — 支路数据列表
        generators — 发电机参数列表
        n_bus     — 节点总数
        seq       — 序网类型: 'positive'(正序), 'negative'(负序), 'zero'(零序)

    返回:
        Y — n_bus×n_bus 的复数导纳矩阵

    原理:
        根据各支路类型和序网类型，将支路导纳贡献累加到导纳矩阵中。
        正序和负序网络中，所有支路均为串联阻抗；
        零序网络中，YNd变压器仅在YN侧有接地支路。
    """
    # 初始化全零导纳矩阵
    Y = np.zeros((n_bus, n_bus), dtype=complex)

    # 遍历所有支路，将各支路的导纳贡献累加到矩阵中
    for br in branches:
        _, typ, i, j, X, X0 = br
        i -= 1  # 节点编号从1开始，转为0-based数组索引
        j -= 1

        if seq == 'zero':
            # ==================== 零序网络 ====================
            if typ == 1:
                # 类型1: 输电线路
                # 零序网络中，线路为节点i和节点j之间的串联零序阻抗 jX0
                z = 1j * X0          # 零序串联阻抗
                y = 1.0 / z          # 零序串联导纳
                Y[i, i] += y         # 节点i自导纳 += y
                Y[j, j] += y         # 节点j自导纳 += y
                Y[i, j] -= y         # 互导纳 -= y
                Y[j, i] -= y         # 互导纳 -= y（对称）

            elif typ == 2:
                # 类型2: YN,yn变压器
                # 两侧中性点均接地，零序电流可以穿过变压器
                # 在零序网络中等效为节点i和节点j之间的串联零序阻抗 jX0
                z = 1j * X0
                y = 1.0 / z
                Y[i, i] += y
                Y[j, j] += y
                Y[i, j] -= y
                Y[j, i] -= y

            elif typ == 3:
                # 类型3: YN,d变压器
                # YN侧（节点i）: 零序电流可通过中性点接地回路流通
                #   在零序网络中表现为节点i到参考节点（地）的接地阻抗
                # d侧（节点j）: 三角形接法使零序电流在绕组内环流
                #   节点j在零序网络中被完全隔离，无任何连接
                z = 1j * X0
                y = 1.0 / z
                Y[i, i] += y         # 仅YN侧(i)有接地导纳贡献
                # 注意: 节点j(d侧)无任何贡献

        else:
            # ==================== 正序/负序网络 ====================
            # 所有支路类型（线路、各类变压器）在正序/负序网络中
            # 均建模为节点i和节点j之间的串联正序阻抗 jX
            z = 1j * X
            y = 1.0 / z
            Y[i, i] += y
            Y[j, j] += y
            Y[i, j] -= y
            Y[j, i] -= y

    # ==================== 发电机接地支路 ====================
    # 发电机在短路计算中建模为从发电机节点到参考节点（地）的接地阻抗
    #   正序网络: 接地阻抗 = j * xd"（直轴次暂态电抗）
    #   负序网络: 接地阻抗 = j * x2（负序电抗）
    #   零序网络: 发电机通过YNd变压器的三角形侧与系统隔离
    #             不参与零序网络（无接地支路贡献）
    for gen in generators:
        bus, xd, x2 = gen
        bus -= 1  # 转为0-based索引
        if seq == 'positive':
            z = 1j * xd     # 正序: 用次暂态电抗
        elif seq == 'negative':
            z = 1j * x2     # 负序: 用负序电抗
        else:
            # 零序: 发电机被三角形接法隔离，不参与零序网络
            continue
        y = 1.0 / z
        Y[bus, bus] += y    # 发电机节点的自导纳 += 接地导纳

    return Y


# ============================================================
# 3. 求解阻抗矩阵列向量
# ============================================================
#
# 根据公式 (5-12): Y * Z_f = e_f
#   其中 Y 为导纳矩阵，Z_f 为阻抗矩阵第f列，e_f 为单位向量
#
# 求解方法: 直接求解线性方程组（等效于矩阵求逆的第f列）
#   在Matlab中对应"左除"操作: Z_f = Y \ e_f
#
# 特殊处理: 零序网络中，发电机节点（30-39）因YNd变压器的
#   三角形侧隔离而完全不连通，导致零序导纳矩阵奇异（不可逆）。
#   解决方法: 仅取出连通节点构成缩减矩阵进行求解。

def get_connected_buses(Y):
    """
    找出导纳矩阵中与参考节点（地）有电气连接的节点。

    判断依据: 节点的对角元素 Y_ii ≠ 0 表示该节点有接地支路或
    与其他节点有连接，属于连通网络的一部分。

    在零序网络中，发电机节点（30-39）的对角元素为0（无接地支路
    且YNd变压器的d侧被隔离），因此不连通。

    参数:
        Y — 导纳矩阵
    返回:
        连通节点的索引列表
    """
    n = Y.shape[0]
    connected = []
    for i in range(n):
        if abs(Y[i, i]) > 1e-12:  # 对角元素非零 → 节点连通
            connected.append(i)
    return connected


def solve_z_column(Y, f):
    """
    求解阻抗矩阵第f列元素，即求解线性方程组 Y * Z_f = e_f。

    对于非奇异矩阵（正序、负序），直接求解。
    对于奇异矩阵（零序），采用缩减系统方法:
      1. 识别连通节点（去除零序网络中不连通的发电机节点）
      2. 提取连通节点构成的缩减导纳矩阵
      3. 在缩减系统中求解
      4. 将结果映射回全系统（不连通节点的阻抗为0）

    参数:
        Y — N×N 导纳矩阵
        f — 故障节点索引（0-based）
    返回:
        Z_f — 长度为N的数组，阻抗矩阵第f列元素
    """
    n = Y.shape[0]
    connected = get_connected_buses(Y)

    # 如果故障节点本身不连通（如零序网络中的发电机节点），
    # 则该列所有元素均为零
    if f not in connected:
        return np.zeros(n, dtype=complex)

    # 建立全系统索引到缩减系统索引的映射关系
    idx_map = {bus: k for k, bus in enumerate(connected)}
    n_red = len(connected)

    # 从全系统导纳矩阵中提取连通节点构成的缩减导纳矩阵
    Y_red = np.zeros((n_red, n_red), dtype=complex)
    for i in range(n_red):
        for j in range(n_red):
            Y_red[i, j] = Y[connected[i], connected[j]]

    # 在缩减系统中求解: Y_red * Z_red = e_red
    e_red = np.zeros(n_red, dtype=complex)
    e_red[idx_map[f]] = 1.0   # 单位向量在故障节点位置为1
    Z_red = np.linalg.solve(Y_red, e_red)

    # 将缩减系统的结果映射回全系统
    # 不连通节点（如发电机节点在零序网络中）保持为0
    Z_f = np.zeros(n, dtype=complex)
    for k, bus in enumerate(connected):
        Z_f[bus] = Z_red[k]

    return Z_f


# ============================================================
# 4. 短路计算核心
# ============================================================

def calc_fault(fault_bus, fault_type, Y_pos, Y_neg, Y_zero):
    """
    计算指定节点发生指定类型短路故障时的故障电流和各节点电压。

    计算步骤:
      1) 求解各序网阻抗矩阵的第f列元素 Z_f
         — 这是短路计算的关键步骤，相当于求取故障点的戴维南等效阻抗
      2) 提取故障点自阻抗 Z_ff（阻抗矩阵第f行第f列的对角元素）
      3) 根据故障类型，利用公式 (5-6)~(5-9) 计算故障点三序电流
      4) 利用公式 (5-11) 计算各节点的三序电压
         — 正序电压: U_i(1) = U0 - Z_if(1) * I_f(1)
         — 负序电压: U_i(2) = 0 - Z_if(2) * I_f(2)
         — 零序电压: U_i(0) = 0 - Z_if(0) * I_f(0)

    参数:
        fault_bus  — 故障节点编号（1-based，如11表示节点11）
        fault_type — 故障类型字符串:
                     'single_phase'      — 单相接地短路
                     'two_phase'         — 两相短路
                     'two_phase_ground'  — 两相短路接地
                     'three_phase'       — 三相短路
        Y_pos, Y_neg, Y_zero — 三个序网的导纳矩阵

    返回:
        fault_currents — 元组 (If_pos, If_neg, If_zero)，故障点三序电流
        node_voltages  — 元组 (U_pos, U_neg, U_zero)，各节点三序电压数组
    """
    f = fault_bus - 1  # 节点编号转为0-based数组索引

    # ---- 步骤1: 求解各序网阻抗矩阵第f列 ----
    # Z_pos[i] = Z_if(1): 正序网阻抗矩阵第i行第f列的元素
    # Z_neg[i] = Z_if(2): 负序网阻抗矩阵第i行第f列的元素
    # Z_zero[i] = Z_if(0): 零序网阻抗矩阵第i行第f列的元素
    Z_pos = solve_z_column(Y_pos, f)
    Z_neg = solve_z_column(Y_neg, f)
    Z_zero = solve_z_column(Y_zero, f)

    # ---- 步骤2: 提取故障点自阻抗 ----
    # Z_ff(k) 是阻抗矩阵第f行第f列的对角元素，代表故障点的戴维南等效阻抗
    Zff_pos = Z_pos[f]     # 正序自阻抗
    Zff_neg = Z_neg[f]     # 负序自阻抗
    Zff_zero = Z_zero[f]   # 零序自阻抗

    # 故障前正常电压（标幺值取1.0，即额定电压）
    U0 = 1.0 + 0j

    # ---- 步骤3: 根据故障类型计算故障点三序电流 ----

    if fault_type == 'single_phase':
        # ============================================================
        # 单相接地短路（如a相接地）
        # 边界条件: I_f(1) = I_f(2) = I_f(0)
        # 推导: 将边界条件代入公式(5-1)，联立求解得:
        #   I_f(1) = I_f(2) = I_f(0) = U0 / (Z_ff(1) + Z_ff(2) + Z_ff(0))
        # ============================================================
        denom = Zff_pos + Zff_neg + Zff_zero
        If_pos = U0 / denom
        If_neg = If_pos      # I_f(2) = I_f(1)
        If_zero = If_pos     # I_f(0) = I_f(1)

    elif fault_type == 'two_phase':
        # ============================================================
        # 两相短路（如b相和c相短路，不接地）
        # 边界条件: I_f(1) = -I_f(2), I_f(0) = 0
        # 推导: 将边界条件代入公式(5-1)，联立求解得:
        #   I_f(1) = -I_f(2) = U0 / (Z_ff(1) + Z_ff(2))
        #   I_f(0) = 0（无零序电流）
        # ============================================================
        denom = Zff_pos + Zff_neg
        If_pos = U0 / denom
        If_neg = -If_pos     # I_f(2) = -I_f(1)
        If_zero = 0.0 + 0j   # 两相短路不接地，无零序电流

    elif fault_type == 'two_phase_ground':
        # ============================================================
        # 两相短路接地（如b相和c相短路并接地）
        # 边界条件: U_f(1) = U_f(2) = U_f(0)
        # 推导: 将边界条件代入公式(5-1)，联立求解得:
        #   负序和零序阻抗并联: Z_ff(2) // Z_ff(0) = Z_ff(2)*Z_ff(0)/(Z_ff(2)+Z_ff(0))
        #   I_f(1) = U0 / (Z_ff(1) + Z_ff(2)//Z_ff(0))
        #   I_f(2) = -Z_ff(0)/(Z_ff(2)+Z_ff(0)) * I_f(1)
        #   I_f(0) = -Z_ff(2)/(Z_ff(2)+Z_ff(0)) * I_f(1)
        # ============================================================
        Z_neg_zero_parallel = (Zff_neg * Zff_zero) / (Zff_neg + Zff_zero)
        denom = Zff_pos + Z_neg_zero_parallel
        If_pos = U0 / denom
        If_neg = -Zff_zero / (Zff_neg + Zff_zero) * If_pos
        If_zero = -Zff_neg / (Zff_neg + Zff_zero) * If_pos

    elif fault_type == 'three_phase':
        # ============================================================
        # 三相短路（对称故障）
        # 边界条件: U_f(1) = 0, U_f(2) = 0, I_f(0) = 0
        # 推导: 三相对称，仅有正序分量
        #   I_f(1) = U0 / Z_ff(1)
        #   I_f(2) = 0, I_f(0) = 0
        # ============================================================
        If_pos = U0 / Zff_pos
        If_neg = 0.0 + 0j    # 对称故障无负序分量
        If_zero = 0.0 + 0j   # 对称故障无零序分量

    # ---- 步骤4: 计算各节点三序电压 ----
    #
    # 根据公式 (5-11):
    #   U_i(1) = U0 - Z_if(1) * I_f(1)    正序电压 = 正常电压 - 正序故障分量
    #   U_i(2) = 0   - Z_if(2) * I_f(2)    负序电压 = 负序故障分量（正常时为0）
    #   U_i(0) = 0   - Z_if(0) * I_f(0)    零序电压 = 零序故障分量（正常时为0）
    #
    # Z_if(k) 是第k序网阻抗矩阵第i行第f列的互阻抗元素，
    # 反映了节点i与故障点f之间的电气耦合关系。

    n_bus = Y_pos.shape[0]
    U_pos = np.zeros(n_bus, dtype=complex)
    U_neg = np.zeros(n_bus, dtype=complex)
    U_zero = np.zeros(n_bus, dtype=complex)

    for i in range(n_bus):
        U_pos[i] = U0 - Z_pos[i] * If_pos     # 正序: U0 - Z_if(1) * I_f(1)
        U_neg[i] = 0.0 - Z_neg[i] * If_neg    # 负序: -Z_if(2) * I_f(2)
        U_zero[i] = 0.0 - Z_zero[i] * If_zero # 零序: -Z_if(0) * I_f(0)

    fault_currents = (If_pos, If_neg, If_zero)
    node_voltages = (U_pos, U_neg, U_zero)

    return fault_currents, node_voltages


# ============================================================
# 5. 支路电流计算
# ============================================================
#
# 在求得各节点三序电压后，利用欧姆定律计算各支路的三序电流:
#   I_ij(1) = (U_i(1) - U_j(1)) / z(1)   正序支路电流
#   I_ij(2) = (U_i(2) - U_j(2)) / z(1)   负序支路电流（负序阻抗与正序相同）
#   I_ij(0) = (U_i(0) - U_j(0)) / z(0)   零序支路电流
#
# 然后通过对称分量变换将三序电流合成为三相电流:
#   I_a = I(1) + I(2) + I(0)
#   I_b = a²·I(1) + a·I(2) + I(0)
#   I_c = a·I(1) + a²·I(2) + I(0)
#
# 其中 a = 1∠120° = exp(j·2π/3) = -0.5 + j·√3/2 是旋转算子。

def calc_branch_currents(branches, U_pos, U_neg, U_zero, n_bus):
    """
    计算各支路的三序电流和三相电流。

    参数:
        branches — 支路数据列表
        U_pos, U_neg, U_zero — 各节点三序电压数组（长度为n_bus）
        n_bus — 节点总数

    返回:
        支路电流结果列表，每个元素为字典，包含:
            branch, type, from, to — 支路基本信息
            I_pos, I_neg, I_zero — 三序电流（复数）
            I_a, I_b, I_c — 三相电流（复数）
    """
    results = []
    for br in branches:
        _, typ, i_node, j_node, X, X0 = br
        i = i_node - 1  # 转为0-based索引
        j = j_node - 1

        # ---- 正序支路电流 ----
        # 正序网络中，所有支路均为串联正序阻抗 jX
        # 电流 = (节点i电压 - 节点j电压) / 串联阻抗
        z_pos = 1j * X
        I_pos = (U_pos[i] - U_pos[j]) / z_pos

        # ---- 负序支路电流 ----
        # 负序网络的拓扑和阻抗与正序网络相同（除发电机用x2外）
        # 支路阻抗仍为 jX
        I_neg = (U_neg[i] - U_neg[j]) / z_pos

        # ---- 零序支路电流 ----
        if typ == 3:
            # YN,d变压器的特殊处理:
            # 在零序网络中，YNd变压器仅在YN侧（节点i）有接地支路
            # 节点j（d侧）在零序网络中被完全隔离
            # 因此，流过该变压器的零序电流为零
            # （零序电流仅在YN侧到地之间流通，不流过变压器到d侧）
            I_zero = 0.0 + 0j
        else:
            # 线路和YN,yn变压器:
            # 零序网络中为串联零序阻抗 jX0
            z_zero = 1j * X0
            I_zero = (U_zero[i] - U_zero[j]) / z_zero

        # ---- 对称分量变换: 三序电流 → 三相电流 ----
        # 使用旋转算子 a = 1∠120° 进行变换
        a = np.exp(1j * 2 * np.pi / 3)  # a = -0.5 + j·√3/2

        I_a = I_pos + I_neg + I_zero                # A相电流
        I_b = a**2 * I_pos + a * I_neg + I_zero     # B相电流
        I_c = a * I_pos + a**2 * I_neg + I_zero     # C相电流

        results.append({
            'branch': br[0],
            'type': typ,
            'from': i_node,
            'to': j_node,
            'I_pos': I_pos,
            'I_neg': I_neg,
            'I_zero': I_zero,
            'I_a': I_a,
            'I_b': I_b,
            'I_c': I_c,
        })

    return results


# ============================================================
# 6. 结果输出
# ============================================================

def format_complex(c):
    """
    格式化复数为工程表示法字符串。

    规则:
      - 绝对值极小视为零 → "0"
      - 纯虚数 → "j1.2345" 或 "-j1.2345"
      - 纯实数 → "1.2345"
      - 一般复数 → "1.2345+j0.6789" 或 "1.2345-j0.6789"
    """
    if abs(c) < 1e-10:
        return "0"
    real = c.real
    imag = c.imag
    if abs(real) < 1e-10:
        return f"-j{abs(imag):.4f}" if imag < 0 else f"j{imag:.4f}"
    if abs(imag) < 1e-10:
        return f"{real:.4f}"
    sign = "+" if imag >= 0 else "-"
    return f"{real:.4f}{sign}j{abs(imag):.4f}"


def print_results(fault_bus, fault_type_cn, fault_currents, node_voltages, branch_currents, branches):
    """
    格式化输出短路计算结果。

    输出内容:
      1. 故障点电流（三序分量）
      2. 故障点电压（三序分量和a相合成值）
      3. 所有节点的三序电压和a相电压
      4. 所有支路的三序电流和三相电流
    """
    If_pos, If_neg, If_zero = fault_currents
    U_pos, U_neg, U_zero = node_voltages

    print(f"\n{'='*70}")
    print(f"  故障类型: {fault_type_cn}   故障节点: {fault_bus}")
    print(f"{'='*70}")

    # ---- 故障点电流 ----
    print(f"\n  故障点电流:")
    print(f"    正序: {format_complex(If_pos)}")
    print(f"    负序: {format_complex(If_neg)}")
    print(f"    零序: {format_complex(If_zero)}")

    # ---- 故障点电压 ----
    f = fault_bus - 1
    Uf_a = U_pos[f] + U_neg[f] + U_zero[f]  # a相电压 = 三序电压之和
    print(f"\n  故障点电压:")
    print(f"    正序: {format_complex(U_pos[f])}")
    print(f"    负序: {format_complex(U_neg[f])}")
    print(f"    零序: {format_complex(U_zero[f])}")
    print(f"    a相:  {format_complex(Uf_a)}")

    # ---- 各节点电压 ----
    print(f"\n  各节点电压:")
    print(f"  {'节点':>4s}  {'正序':>12s}  {'负序':>12s}  {'零序':>12s}  {'a相':>14s}")
    print(f"  {'-'*4}  {'-'*12}  {'-'*12}  {'-'*12}  {'-'*14}")
    a = np.exp(1j * 2 * np.pi / 3)
    for i in range(N_BUS):
        U_a = U_pos[i] + U_neg[i] + U_zero[i]  # a相电压合成
        print(f"  {i+1:4d}  {format_complex(U_pos[i]):>12s}  {format_complex(U_neg[i]):>12s}  "
              f"{format_complex(U_zero[i]):>12s}  {format_complex(U_a):>14s}")

    # ---- 支路电流 ----
    print(f"\n  支路电流:")
    print(f"  {'支路':>4s}  {'类型':>2s}  {'起':>3s}  {'止':>3s}  {'正序':>12s}  {'负序':>12s}  "
          f"{'零序':>12s}  {'a相':>14s}  {'b相':>14s}  {'c相':>14s}")
    print(f"  {'-'*4}  {'-'*2}  {'-'*3}  {'-'*3}  {'-'*12}  {'-'*12}  {'-'*12}  {'-'*14}  {'-'*14}  {'-'*14}")
    for bc in branch_currents:
        print(f"  {bc['branch']:4d}  {bc['type']:2d}  {bc['from']:3d}  {bc['to']:3d}  "
              f"{format_complex(bc['I_pos']):>12s}  {format_complex(bc['I_neg']):>12s}  "
              f"{format_complex(bc['I_zero']):>12s}  {format_complex(bc['I_a']):>14s}  "
              f"{format_complex(bc['I_b']):>14s}  {format_complex(bc['I_c']):>14s}")


# ============================================================
# 主程序
# ============================================================

# ============================================================
# 全局故障类型定义
# ============================================================
# 所有支持的故障类型，键值对: 英文标识 → 中文名称
# 用于命令行参数解析和配置文件中的类型匹配
ALL_FAULT_TYPES = [
    ('single_phase',       '单相接地短路'),
    ('two_phase',          '两相短路'),
    ('three_phase',        '三相短路'),
    ('two_phase_ground',   '两相短路接地'),
]


def get_next_exp_dir(base_dir='run'):
    """
    自动获取下一个实验输出目录。

    扫描 base_dir 下已有的 exp1, exp2, ... 目录，返回第一个不存在的目录名。
    例如: 若 run/exp1, run/exp2 已存在，则返回 "run/exp3"。

    参数:
        base_dir — 基础目录，默认为 'run'
    返回:
        下一个可用的实验目录路径字符串
    """
    base = Path(base_dir)
    base.mkdir(parents=True, exist_ok=True)  # 确保基础目录存在
    n = 1
    while True:
        exp_dir = base / f"exp{n}"
        if not exp_dir.exists():  # 找到第一个不存在的目录编号
            return str(exp_dir)
        n += 1


def load_config(config_path):
    """
    加载YAML配置文件。

    读取 config/config.yaml 中的实验参数，包括:
    - experiment_name: 实验名称
    - fault.bus: 故障节点列表
    - fault.types: 故障类型列表
    - output: 输出控制选项

    参数:
        config_path — YAML配置文件路径
    返回:
        配置字典
    """
    with open(config_path, 'r', encoding='utf-8') as f:
        return yaml.safe_load(f)


def setup_logger(log_dir, experiment_name):
    """
    配置日志系统，同时输出到控制台和文件。

    创建两个日志handler:
    1. 文件handler: 输出DEBUG级别日志到 {log_dir}/{experiment_name}.log
    2. 控制台handler: 输出INFO级别日志到屏幕

    参数:
        log_dir — 日志文件保存目录
        experiment_name — 实验名称，用作日志文件名
    返回:
        配置好的logger对象
    """
    log_dir = Path(log_dir)
    log_dir.mkdir(parents=True, exist_ok=True)
    log_file = log_dir / f"{experiment_name}.log"

    # 创建名为 'short_circuit' 的logger
    logger = logging.getLogger('short_circuit')
    logger.setLevel(logging.DEBUG)

    # 清除已有的handler，避免重复输出
    logger.handlers.clear()

    # 文件handler: 记录所有级别(DEBUG及以上)的日志，带时间戳
    fh = logging.FileHandler(log_file, mode='w', encoding='utf-8')
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
    logger.addHandler(fh)

    # 控制台handler: 只显示INFO及以上级别的日志，不带时间戳
    ch = logging.StreamHandler(sys.stdout)
    ch.setLevel(logging.INFO)
    ch.setFormatter(logging.Formatter('%(message)s'))
    logger.addHandler(ch)

    return logger


def _c(z):
    """
    复数转字符串，用于CSV存储。

    将复数转换为工程表示法字符串，如:
    - 0.5+0j → "0.5"
    - 0+3.7j → "j3.7"
    - 0-3.7j → "-j3.7"

    参数:
        z — 复数
    返回:
        格式化后的字符串
    """
    return format_complex(z)


# ============================================================
# 支路类型映射
# ============================================================
# 将支路类型编号映射为中文名称，便于在CSV和图表中显示
# 类型1: 输电线路 — 正序/零序均为串联阻抗
# 类型2: YNyn变压器 — 两侧中性点均接地，零序可穿越
# 类型3: YNd变压器 — 零序仅YN侧接地，d侧隔离
BRANCH_TYPE_NAMES = {
    1: '输电线路',
    2: 'YNyn变压器',
    3: 'YNd变压器',
}


def save_results(output_dir, experiment_name, fault_bus, fault_type_cn,
                 fault_currents, node_voltages, branch_currents, config, logger):
    """
    将计算结果保存为一个综合CSV文件。

    CSV文件包含四个部分:
    1. 故障点电流 — 按式(5-6)至(5-9)计算的三序电流
    2. 故障点电压 — 故障点的三序电压和a相合成电压
    3. 各节点三序电压 — 按式(5-11)计算的39个节点的三序电压和a相电压
    4. 各支路三序电流和三相电流 — 46条支路的三序电流和a/b/c三相电流

    参数:
        output_dir — 输出目录路径
        experiment_name — 实验名称
        fault_bus — 故障节点编号
        fault_type_cn — 故障类型中文名称
        fault_currents — 故障电流元组 (If_pos, If_neg, If_zero)
        node_voltages — 节点电压元组 (U_pos, U_neg, U_zero)
        branch_currents — 支路电流结果列表
        config — 配置字典
        logger — 日志对象
    """
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    # 提取故障电流和节点电压
    If_pos, If_neg, If_zero = fault_currents
    U_pos, U_neg, U_zero = node_voltages
    f = fault_bus - 1  # 故障节点的0-based索引
    # 计算故障点a相电压: U_a = U(1) + U(2) + U(0)
    Uf_a = U_pos[f] + U_neg[f] + U_zero[f]

    # CSV文件名: result_{节点}_{故障类型}.csv
    csv_file = out / f"result_{fault_bus}_{fault_type_cn}.csv"
    with open(csv_file, 'w', encoding='utf-8-sig', newline='') as fp:
        writer = csv.writer(fp)
        # 使用 utf-8-sig 编码确保Excel打开时中文不乱码

        # ---- 第一部分: 故障点电流 ----
        # 按式(5-6)至(5-9)计算的故障点三序电流
        writer.writerow(['故障点电流'])
        writer.writerow(['故障类型', '故障节点', '正序电流(式5-6~5-9)', '负序电流', '零序电流'])
        writer.writerow([fault_type_cn, fault_bus, _c(If_pos), _c(If_neg), _c(If_zero)])
        writer.writerow([])  # 空行分隔

        # ---- 第二部分: 故障点电压 ----
        # 故障点的三序电压和a相合成电压
        # 旋转算子 a = 1∠120° = exp(j·2π/3)
        a = np.exp(1j * 2 * np.pi / 3)

        # 故障点三相电压（对称分量变换）
        Uf_b = a**2 * U_pos[f] + a * U_neg[f] + U_zero[f]  # b相 = a²·U(1) + a·U(2) + U(0)
        Uf_c = a * U_pos[f] + a**2 * U_neg[f] + U_zero[f]  # c相 = a·U(1) + a²·U(2) + U(0)

        writer.writerow(['故障点电压'])
        writer.writerow(['故障类型', '故障节点', '正序电压', '负序电压', '零序电压', 'a相电压', 'b相电压', 'c相电压'])
        writer.writerow([fault_type_cn, fault_bus, _c(U_pos[f]), _c(U_neg[f]), _c(U_zero[f]), _c(Uf_a), _c(Uf_b), _c(Uf_c)])
        writer.writerow([])

        # ---- 第三部分: 各节点三序电压和三相电压 (式5-11) ----
        # 按式(5-11): U_i(k) = U0 - Z_if(k) * I_f(k) 计算三序电压
        # 再通过对称分量变换计算三相电压:
        #   U_a = U(1) + U(2) + U(0)
        #   U_b = a²·U(1) + a·U(2) + U(0)
        #   U_c = a·U(1) + a²·U(2) + U(0)
        writer.writerow(['各节点三序电压和三相电压 (式5-11)'])
        writer.writerow(['节点', '正序电压', '负序电压', '零序电压', 'a相电压', 'b相电压', 'c相电压'])
        for i in range(N_BUS):
            # 三序电压
            U1, U2, U0 = U_pos[i], U_neg[i], U_zero[i]
            # 三相电压（对称分量变换）
            Ua = U1 + U2 + U0                    # a相
            Ub = a**2 * U1 + a * U2 + U0         # b相
            Uc = a * U1 + a**2 * U2 + U0         # c相
            writer.writerow([i+1, _c(U1), _c(U2), _c(U0), _c(Ua), _c(Ub), _c(Uc)])
        writer.writerow([])

        # ---- 第四部分: 各支路三序电流和三相电流 ----
        # 支路电流 = (节点i电压 - 节点j电压) / 支路阻抗
        # 三相电流通过对称分量变换获得
        writer.writerow(['各支路三序电流和三相电流'])
        writer.writerow(['支路号', '支路类型', '起始节点', '终止节点',
                         '正序电流', '负序电流', '零序电流',
                         'a相电流', 'b相电流', 'c相电流'])
        for bc in branch_currents:
            # 将支路类型编号转换为中文名称
            type_name = BRANCH_TYPE_NAMES.get(bc['type'], f"未知({bc['type']})")
            writer.writerow([
                bc['branch'], type_name, bc['from'], bc['to'],
                _c(bc['I_pos']), _c(bc['I_neg']), _c(bc['I_zero']),
                _c(bc['I_a']), _c(bc['I_b']), _c(bc['I_c'])
            ])

    logger.info(f"  结果已保存: {csv_file.name}")


# ============================================================
# ============================================================
# 可视化图表
# ============================================================
# 自动生成5种图表，保存为PNG格式:
#   图1: 各节点三序电压柱状图 — 对比正序、负序、零序电压
#   图2: a相电压分布折线图 — 展示39个节点的电压变化趋势
#   图3: 故障电流对比图 — 不同故障类型下故障点电流对比
#   图4: 支路电流排名图 — 按a相电流幅值排序的Top 20支路
#   图5: 电压跌落图 — 各节点电压相对于额定电压的下降百分比
#
# 图1/2/4/5 按故障类型分文件夹保存，图3保存在根目录

def plot_voltage_bars(fault_bus, fault_type_cn, node_voltages, output_dir):
    """
    图1: 各节点三序电压柱状图。

    用分组柱状图展示39个节点的正序、负序、零序电压，
    便于直观比较各序电压在不同节点的分布差异。

    参数:
        fault_bus — 故障节点编号
        fault_type_cn — 故障类型中文名称
        node_voltages — 节点电压元组 (U_pos, U_neg, U_zero)
        output_dir — 输出目录路径
    返回:
        保存的图片文件路径
    """
    U_pos, U_neg, U_zero = node_voltages
    buses = list(range(1, N_BUS + 1))  # 节点编号列表 [1, 2, ..., 39]
    x = np.arange(len(buses))          # 柱状图的x坐标位置 [0, 1, ..., 38]
    width = 0.25                       # 每根柱子的宽度

    # 创建画布，尺寸16×6英寸
    fig, ax = plt.subplots(figsize=(16, 6))

    # 画三组柱状图，每组偏移一个width位置，避免重叠
    # .real取实部（电压值主要是实数）
    ax.bar(x - width, [U_pos[i].real for i in range(N_BUS)], width, label='正序电压', color='#2196F3')
    ax.bar(x,         [U_neg[i].real for i in range(N_BUS)], width, label='负序电压', color='#FF9800')
    ax.bar(x + width, [U_zero[i].real for i in range(N_BUS)], width, label='零序电压', color='#4CAF50')

    # 设置坐标轴标签和标题
    ax.set_xlabel('节点编号')                              # x轴标签
    ax.set_ylabel('电压 (p.u.)')                           # y轴标签（标幺值）
    ax.set_title(f'节点{fault_bus} {fault_type_cn} — 各节点三序电压')  # 图表标题

    # 设置x轴刻度
    ax.set_xticks(x)                    # 刻度位置
    ax.set_xticklabels(buses, fontsize=7)  # 刻度标签显示节点编号，字号7

    ax.legend()                      # 显示图例
    ax.grid(axis='y', alpha=0.3)    # 显示y轴网格线，透明度0.3
    fig.tight_layout()               # 自动调整布局，避免标签被裁剪

    # 保存图片到故障类型子目录
    save_dir = Path(output_dir) / fault_type_cn  # 如 run/exp1/单相接地短路/
    save_dir.mkdir(parents=True, exist_ok=True)   # 创建目录（如果不存在）
    path = save_dir / f"plot_{fault_bus}_voltage_bars.png"  # 图片文件名
    fig.savefig(path, dpi=150)     # 保存图片，分辨率150dpi
    plt.close(fig)                 # 关闭画布，释放内存
    return path                    # 返回保存路径


def plot_voltage_profile(fault_bus, fault_type_cn, node_voltages, output_dir):
    """
    图2: 各节点a相电压分布折线图。

    展示故障时39个节点的a相电压幅值变化趋势，
    并标注额定电压(1.0 p.u.)和故障节点位置。
    可以直观看出哪些节点受故障影响最大。

    参数:
        fault_bus — 故障节点编号
        fault_type_cn — 故障类型中文名称
        node_voltages — 节点电压元组 (U_pos, U_neg, U_zero)
        output_dir — 输出目录路径
    返回:
        保存的图片文件路径
    """
    U_pos, U_neg, U_zero = node_voltages
    buses = list(range(1, N_BUS + 1))  # 节点编号列表

    # 计算各节点a相电压幅值: U_a = |U(1) + U(2) + U(0)|
    U_a = [abs(U_pos[i] + U_neg[i] + U_zero[i]) for i in range(N_BUS)]

    # 创建画布，尺寸14×5英寸
    fig, ax = plt.subplots(figsize=(14, 5))

    # 画折线图: 'o-'表示带圆点的折线，线宽2，点大小4
    ax.plot(buses, U_a, 'o-', color='#E91E63', linewidth=2, markersize=4, label='a相电压幅值')

    # 画两条参考线
    ax.axhline(y=1.0, color='gray', linestyle='--', alpha=0.5, label='额定电压')  # 水平参考线: 额定电压1.0
    ax.axvline(x=fault_bus, color='red', linestyle='--', alpha=0.5, label=f'故障节点({fault_bus})')  # 垂直线: 故障节点位置

    # 设置坐标轴和标题
    ax.set_xlabel('节点编号')                              # x轴标签
    ax.set_ylabel('电压幅值 (p.u.)')                       # y轴标签
    ax.set_title(f'节点{fault_bus} {fault_type_cn} — 各节点a相电压分布')  # 图表标题

    # 设置x轴刻度
    ax.set_xticks(buses)                  # 刻度位置
    ax.set_xticklabels(buses, fontsize=7) # 刻度标签，字号7

    ax.legend()           # 显示图例
    ax.grid(alpha=0.3)   # 显示网格线
    fig.tight_layout()

    save_dir = Path(output_dir) / fault_type_cn
    save_dir.mkdir(parents=True, exist_ok=True)
    path = save_dir / f"plot_{fault_bus}_voltage_profile.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_fault_currents(fault_bus, summary_data, output_dir):
    """
    图3: 不同故障类型下故障点电流对比柱状图。

    对比同一故障节点在不同故障类型下的正序、负序、零序电流幅值，
    便于分析各故障类型的严重程度和电流特征差异。

    参数:
        fault_bus — 故障节点编号
        summary_data — 汇总数据字典 {故障类型: (I1, I2, I0, V1, V2, V0)}
        output_dir — 输出目录路径
    返回:
        保存的图片文件路径
    """
    # 从汇总数据中提取各故障类型的电流幅值
    labels = []                    # 故障类型标签
    I1_vals, I2_vals, I0_vals = [], [], []  # 正序、负序、零序电流幅值
    for ft_cn, (I1, I2, I0, V1, V2, V0) in summary_data.items():
        labels.append(ft_cn)       # 故障类型名称
        I1_vals.append(abs(I1))    # 正序电流幅值
        I2_vals.append(abs(I2))    # 负序电流幅值
        I0_vals.append(abs(I0))    # 零序电流幅值

    x = np.arange(len(labels))  # 柱状图x坐标位置
    width = 0.25                 # 每根柱子的宽度

    # 创建画布，尺寸10×6英寸
    fig, ax = plt.subplots(figsize=(10, 6))

    # 画三组柱状图，分别对应正序、负序、零序电流
    ax.bar(x - width, I1_vals, width, label='正序电流 |I1|', color='#2196F3')
    ax.bar(x,         I2_vals, width, label='负序电流 |I2|', color='#FF9800')
    ax.bar(x + width, I0_vals, width, label='零序电流 |I0|', color='#4CAF50')

    # 在每根柱子顶部标注数值（大于0.01的才标注，避免标注0值）
    for i in range(len(labels)):
        for j, vals in enumerate([I1_vals, I2_vals, I0_vals]):
            if vals[i] > 0.01:
                # ax.text(x坐标, y坐标, 文字, 水平对齐, 字号)
                ax.text(x[i] + (j - 1) * width, vals[i] + 0.1,
                        f'{vals[i]:.2f}', ha='center', fontsize=8)

    # 设置坐标轴和标题
    ax.set_xlabel('故障类型')
    ax.set_ylabel('电流幅值 (p.u.)')
    ax.set_title(f'节点{fault_bus} — 各故障类型故障点电流对比')
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.legend()                      # 显示图例
    ax.grid(axis='y', alpha=0.3)    # 显示y轴网格线
    fig.tight_layout()

    path = Path(output_dir) / f"plot_{fault_bus}_fault_currents.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_branch_current_ranking(fault_bus, fault_type_cn, branch_currents, output_dir):
    """
    图4: 支路电流大小排名图。

    按a相电流幅值从大到小排序，展示Top 20支路的三相电流，
    帮助识别故障时电流最大的支路（通常是最靠近故障点的路径）。

    参数:
        fault_bus — 故障节点编号
        fault_type_cn — 故障类型中文名称
        branch_currents — 支路电流结果列表
        output_dir — 输出目录路径
    返回:
        保存的图片文件路径
    """
    # 按a相电流幅值从大到小排序，取前20条支路
    sorted_bc = sorted(branch_currents, key=lambda bc: abs(bc['I_a']), reverse=True)
    top_n = min(20, len(sorted_bc))  # 最多显示20条
    top = sorted_bc[:top_n]          # 取前N条

    # 提取标签和三相电流幅值
    labels = [f"{bc['from']}-{bc['to']}" for bc in top]  # 标签格式: "起始-终止"
    Ia_vals = [abs(bc['I_a']) for bc in top]  # a相电流幅值
    Ib_vals = [abs(bc['I_b']) for bc in top]  # b相电流幅值
    Ic_vals = [abs(bc['I_c']) for bc in top]  # c相电流幅值

    # 创建画布，尺寸12×6英寸
    fig, ax = plt.subplots(figsize=(12, 6))
    x = np.arange(len(labels))  # y轴坐标位置
    width = 0.25                 # 每根柱子的宽度

    # 画水平柱状图（barh），三相电流分别用不同颜色
    ax.barh(x + width, Ia_vals, width, label='|Ia|', color='#E91E63')
    ax.barh(x,         Ib_vals, width, label='|Ib|', color='#2196F3')
    ax.barh(x - width, Ic_vals, width, label='|Ic|', color='#4CAF50')

    # 设置y轴刻度（显示"起始-终止"标签）
    ax.set_yticks(x)
    ax.set_yticklabels(labels, fontsize=8)
    ax.set_xlabel('电流幅值 (p.u.)')
    ax.set_title(f'节点{fault_bus} {fault_type_cn} — 支路三相电流排名 (Top {top_n})')
    ax.legend(loc='lower right')   # 图例放在右下角
    ax.grid(axis='x', alpha=0.3)  # 显示x轴网格线
    ax.invert_yaxis()              # y轴反转，使电流最大的在最上面
    fig.tight_layout()

    save_dir = Path(output_dir) / fault_type_cn
    save_dir.mkdir(parents=True, exist_ok=True)
    path = save_dir / f"plot_{fault_bus}_branch_currents.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_voltage_drop(fault_bus, fault_type_cn, node_voltages, output_dir):
    """
    图5: a相电压跌落程度图。

    显示各节点电压相对于额定电压(1.0 p.u.)的下降百分比，
    用颜色编码区分跌落程度:
    - 红色: 跌落 > 80%（严重）
    - 橙色: 跌落 50%~80%（较严重）
    - 黄色: 跌落 20%~50%（一般）
    - 绿色: 跌落 < 20%（轻微）

    参数:
        fault_bus — 故障节点编号
        fault_type_cn — 故障类型中文名称
        node_voltages — 节点电压元组 (U_pos, U_neg, U_zero)
        output_dir — 输出目录路径
    返回:
        保存的图片文件路径
    """
    U_pos, U_neg, U_zero = node_voltages
    buses = list(range(1, N_BUS + 1))  # 节点编号列表

    # 计算各节点a相电压幅值
    U_a = [abs(U_pos[i] + U_neg[i] + U_zero[i]) for i in range(N_BUS)]
    # 计算电压下降百分比: (1.0 - 实际电压) * 100%
    drop_pct = [(1.0 - u) * 100 for u in U_a]

    # 创建画布，尺寸14×5英寸
    fig, ax = plt.subplots(figsize=(14, 5))

    # 根据跌落程度设置颜色: 红(>80%) > 橙(>50%) > 黄(>20%) > 绿(<20%)
    colors = ['#f44336' if d > 80 else '#FF9800' if d > 50 else '#FFC107' if d > 20 else '#4CAF50'
              for d in drop_pct]
    # 画柱状图，白色边框使柱子之间有间隔
    bars = ax.bar(buses, drop_pct, color=colors, edgecolor='white', linewidth=0.5)

    # 画垂直虚线标注故障节点位置
    ax.axvline(x=fault_bus, color='red', linestyle='--', alpha=0.7, label=f'故障节点({fault_bus})')

    # 用箭头标注故障节点的跌落百分比
    # xy: 箭头指向的坐标, xytext: 文字所在的坐标
    ax.annotate(f'故障点\n{drop_pct[fault_bus-1]:.1f}%', xy=(fault_bus, drop_pct[fault_bus-1]),
                xytext=(fault_bus + 2, drop_pct[fault_bus-1] + 5),
                arrowprops=dict(arrowstyle='->', color='red'), fontsize=9, color='red')

    # 设置坐标轴和标题
    ax.set_xlabel('节点编号')
    ax.set_ylabel('电压下降百分比 (%)')
    ax.set_title(f'节点{fault_bus} {fault_type_cn} — a相电压跌落程度')
    ax.set_xticks(buses)                  # 刻度位置
    ax.set_xticklabels(buses, fontsize=7) # 刻度标签，字号7
    ax.legend()
    ax.grid(axis='y', alpha=0.3)
    ax.set_ylim(0, 110)
    fig.tight_layout()

    save_dir = Path(output_dir) / fault_type_cn
    save_dir.mkdir(parents=True, exist_ok=True)
    path = save_dir / f"plot_{fault_bus}_voltage_drop.png"
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def save_params_record(param_file, config, exp_name, fault_buses, fault_type_list):
    """
    保存参数记录文件（带中文注释）。

    生成 params.yaml 文件，记录本次运行使用的全部参数，
    包括实验名称、运行时间、系统参数、故障设置、计算方法和输出控制。
    便于后续复现实验结果或对比不同实验。

    参数:
        param_file — 参数文件保存路径
        config — 配置字典
        exp_name — 实验名称
        fault_buses — 故障节点列表
        fault_type_list — 故障类型列表
    """
    with open(param_file, 'w', encoding='utf-8') as fp:
        fp.write("# ============================================================\n")
        fp.write("# 运行参数记录文件\n")
        fp.write("# 由程序自动生成，记录本次短路计算使用的全部参数\n")
        fp.write("# ============================================================\n\n")

        # 实验信息
        fp.write(f"# 实验名称\n")
        fp.write(f"experiment_name: \"{exp_name}\"\n\n")

        # 运行时间
        fp.write(f"# 运行时间\n")
        fp.write(f"run_time: \"{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\"\n\n")

        # 系统信息
        sys_cfg = config.get('system', {})
        fp.write(f"# ---- 系统参数 ----\n")
        fp.write(f"system:\n")
        fp.write(f"  # 系统名称\n")
        fp.write(f"  name: \"{sys_cfg.get('name', 'IEEE 10-Machine 39-Bus System')}\"\n")
        fp.write(f"  # 节点总数\n")
        fp.write(f"  n_bus: {sys_cfg.get('n_bus', 39)}\n\n")

        # 故障设置
        fp.write(f"# ---- 故障设置 ----\n")
        fp.write(f"fault:\n")
        fp.write(f"  # 故障节点编号列表 (节点编号从1开始)\n")
        fp.write(f"  bus: {fault_buses}\n")
        fp.write(f"  # 故障类型列表\n")
        fp.write(f"  #   single_phase      — 单相接地短路 (公式5-6)\n")
        fp.write(f"  #   two_phase         — 两相短路     (公式5-7)\n")
        fp.write(f"  #   three_phase       — 三相短路     (公式5-9)\n")
        fp.write(f"  #   two_phase_ground  — 两相短路接地 (公式5-8)\n")
        fp.write(f"  types: {[ft[1] for ft in fault_type_list]}\n")
        pre_v = config.get('fault', {}).get('pre_fault_voltage', 1.0)
        fp.write(f"  # 故障前电压 (标幺值)，正常运行时取1.0∠0°\n")
        fp.write(f"  pre_fault_voltage: {pre_v}\n\n")

        # 计算方法
        fp.write(f"# ---- 计算方法 ----\n")
        fp.write(f"method:\n")
        fp.write(f"  # 短路计算采用对称分量法\n")
        fp.write(f"  # 1) 按式(5-6)至(5-9)计算故障点三序电流\n")
        fp.write(f"  # 2) 按式(5-11)计算各节点三序电压: U_i(k) = U0 - Z_if(k) * I_f(k)\n")
        fp.write(f"  # 3) 计算各支路三序电流和三相电流\n")
        fp.write(f"  # 阻抗矩阵通过求解 Y * Z_f = e_f 获得 (式5-12)\n\n")

        # 输出控制
        out_cfg = config.get('output', {})
        fp.write(f"# ---- 输出控制 ----\n")
        fp.write(f"output:\n")
        fp.write(f"  # 是否输出故障点三序电流 (按式5-6至5-9计算)\n")
        fp.write(f"  fault_current: {out_cfg.get('fault_current', True)}\n")
        fp.write(f"  # 是否输出各节点三序电压 (按式5-11计算)\n")
        fp.write(f"  node_voltage: {out_cfg.get('node_voltage', True)}\n")
        fp.write(f"  # 是否输出各支路三序电流和三相电流\n")
        fp.write(f"  branch_current: {out_cfg.get('branch_current', True)}\n")
        fp.write(f"  # 是否输出文档参考结果对比\n")
        fp.write(f"  reference_comparison: {out_cfg.get('reference_comparison', True)}\n")

    print(f"  参数记录已保存: {param_file}")


def main():
    """
    主函数: 执行完整的短路计算流程。

    支持两种运行方式:
    1. 使用YAML配置文件: python short_circuit.py --config config/config.yaml
    2. 命令行直接指定: python short_circuit.py --bus 11 --types all

    执行流程:
      1. 解析命令行参数和配置文件
      2. 设置日志系统和输出目录
      3. 形成三个序网的节点导纳矩阵
      4. 对每个故障节点和故障类型进行计算
      5. 保存结果CSV、可视化图表、汇总表
      6. 输出参考结果对比

    输出文件:
      - result_{bus}_{type}.csv — 完整计算结果
      - summary.txt — 汇总表
      - params.yaml — 参数记录
      - *.log — 运行日志
      - *.png — 可视化图表
    """
    # ---- 解析命令行参数 ----
    # argparse模块用于解析命令行参数
    # --config: YAML配置文件路径
    # --bus: 故障节点编号列表（如 --bus 11 22）
    # --types: 故障类型列表（如 --types single_phase three_phase）
    parser = argparse.ArgumentParser(description='IEEE 10机39节点系统短路计算')
    parser.add_argument('--config', type=str, default=None,
                        help='YAML配置文件路径')
    parser.add_argument('--bus', type=int, nargs='+', default=None,
                        help='故障节点编号列表 (如 --bus 11 22)')
    parser.add_argument('--types', type=str, nargs='+', default=None,
                        help='故障类型列表 (如 --types single_phase three_phase)')
    parser.add_argument('--output', type=str, default=None,
                        help='输出目录')
    args = parser.parse_args()

    # ---- 加载配置 ----
    if args.config:
        config = load_config(args.config)
    else:
        config = {}

    # 命令行参数覆盖配置文件
    fault_cfg = config.get('fault', {})
    output_cfg = config.get('output', {})
    exp_name = config.get('experiment_name', 'default')
    # 自动编号: run/exp1, run/exp2, ...
    output_dir = args.output or get_next_exp_dir()

    fault_buses = args.bus or fault_cfg.get('bus', [11])
    fault_type_keys = args.types or fault_cfg.get('types', ['all'])
    show_fault_current = output_cfg.get('fault_current', True)
    show_node_voltage = output_cfg.get('node_voltage', True)
    show_branch_current = output_cfg.get('branch_current', True)
    show_reference = output_cfg.get('reference_comparison', True)

    # 展开 "all" 为全部类型
    if 'all' in fault_type_keys:
        fault_type_list = ALL_FAULT_TYPES
    else:
        type_map = {k: v for k, v in ALL_FAULT_TYPES}
        fault_type_list = []
        for key in fault_type_keys:
            if key in type_map:
                fault_type_list.append((key, type_map[key]))
            else:
                print(f"警告: 未知故障类型 '{key}'，已跳过")

    # ---- 设置日志 ----
    logger = setup_logger(output_dir, exp_name)
    logger.info("=" * 70)
    logger.info(f"  IEEE 10机39节点系统 短路计算")
    logger.info(f"  实验名称: {exp_name}")
    logger.info(f"  运行时间: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    logger.info("=" * 70)

    # 保存参数记录文件（带中文注释，用于记录本次运行的参数）
    out_path = Path(output_dir)
    out_path.mkdir(parents=True, exist_ok=True)
    param_file = out_path / "params.yaml"
    save_params_record(param_file, config, exp_name, fault_buses, fault_type_list)

    logger.info(f"\n故障节点: {fault_buses}")
    logger.info(f"故障类型: {[ft[1] for ft in fault_type_list]}")

    # 用于收集所有计算结果，生成汇总表
    summary_results = {}

    # ---- 步骤1: 形成三个序网的节点导纳矩阵 ----
    Y_pos = form_admittance_matrix(branch_data, gen_data, N_BUS, 'positive')
    Y_neg = form_admittance_matrix(branch_data, gen_data, N_BUS, 'negative')
    Y_zero = form_admittance_matrix(branch_data, gen_data, N_BUS, 'zero')

    logger.info(f"\n正序导纳矩阵维度: {Y_pos.shape}")
    logger.info(f"负序导纳矩阵维度: {Y_neg.shape}")
    logger.info(f"零序导纳矩阵维度: {Y_zero.shape}")

    # ---- 步骤2: 对每个故障节点和故障类型进行计算 ----
    for fault_bus in fault_buses:
        for ft_key, ft_cn in fault_type_list:
            logger.info(f"\n{'='*70}")
            logger.info(f"  计算: 节点{fault_bus} {ft_cn}")
            logger.info(f"{'='*70}")

            fault_currents, node_voltages = calc_fault(
                fault_bus, ft_key, Y_pos, Y_neg, Y_zero
            )
            branch_currents = calc_branch_currents(
                branch_data, node_voltages[0], node_voltages[1], node_voltages[2], N_BUS
            )

            # 控制台输出
            print_results(fault_bus, ft_cn, fault_currents, node_voltages, branch_currents, branch_data)

            # 保存结果文件
            save_results(output_dir, exp_name, fault_bus, ft_cn,
                         fault_currents, node_voltages, branch_currents, config, logger)

            # 收集汇总表数据
            If_pos, If_neg, If_zero = fault_currents
            f_idx = fault_bus - 1
            V1 = node_voltages[0][f_idx]
            V2 = node_voltages[1][f_idx]
            V0 = node_voltages[2][f_idx]
            if fault_bus not in summary_results:
                summary_results[fault_bus] = {}
            summary_results[fault_bus][ft_cn] = (If_pos, If_neg, If_zero, V1, V2, V0)

            # 生成可视化图表
            p1 = plot_voltage_bars(fault_bus, ft_cn, node_voltages, output_dir)
            p2 = plot_voltage_profile(fault_bus, ft_cn, node_voltages, output_dir)
            p3 = plot_voltage_drop(fault_bus, ft_cn, node_voltages, output_dir)
            p4 = plot_branch_current_ranking(fault_bus, ft_cn, branch_currents, output_dir)
            logger.info(f"  可视化图表已保存: {p1.name}, {p2.name}, {p3.name}, {p4.name}")

    # ---- 步骤3: 汇总表 ----
    for bus in fault_buses:
        if bus not in summary_results:
            continue
        logger.info(f"\n{'='*70}")
        logger.info(f"  {bus}号节点短路电流和电压汇总表")
        logger.info(f"{'='*70}")
        logger.info(f"  {'故障类型':<10s}  {'正序电流':>10s}  {'负序电流':>10s}  {'零序电流':>10s}  "
                     f"{'正序电压':>10s}  {'负序电压':>10s}  {'零序电压':>10s}")
        logger.info(f"  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}")
        for ft_cn in [ft[1] for ft in fault_type_list]:
            if ft_cn in summary_results[bus]:
                I1, I2, I0, V1, V2, V0 = summary_results[bus][ft_cn]
                logger.info(f"  {ft_cn:<10s}  {format_complex(I1):>10s}  {format_complex(I2):>10s}  "
                             f"{format_complex(I0):>10s}  {format_complex(V1):>10s}  "
                             f"{format_complex(V2):>10s}  {format_complex(V0):>10s}")

    # ---- 保存汇总表到文件 ----
    # 将所有故障类型的计算结果汇总到一个文件中，便于对比
    summary_file = Path(output_dir) / "summary.txt"
    with open(summary_file, 'w', encoding='utf-8') as sf:
        for bus in fault_buses:
            if bus not in summary_results:
                continue
            sf.write(f"{bus}号节点短路电流和电压汇总表\n")
            sf.write(f"{'='*70}\n")
            sf.write(f"  {'故障类型':<10s}  {'正序电流':>10s}  {'负序电流':>10s}  {'零序电流':>10s}  "
                     f"{'正序电压':>10s}  {'负序电压':>10s}  {'零序电压':>10s}\n")
            sf.write(f"  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}  {'-'*10}\n")
            for ft_cn in [ft[1] for ft in fault_type_list]:
                if ft_cn in summary_results[bus]:
                    I1, I2, I0, V1, V2, V0 = summary_results[bus][ft_cn]
                    sf.write(f"  {ft_cn:<10s}  {format_complex(I1):>10s}  {format_complex(I2):>10s}  "
                             f"{format_complex(I0):>10s}  {format_complex(V1):>10s}  "
                             f"{format_complex(V2):>10s}  {format_complex(V0):>10s}\n")
            sf.write("\n")
    logger.info(f"\n  汇总表已保存: {summary_file}")

    # ---- 步骤3.5: 生成故障电流对比图 ----
    # 对比同一节点在不同故障类型下的三序电流幅值
    for bus in fault_buses:
        if bus in summary_results:
            p = plot_fault_currents(bus, summary_results[bus], output_dir)
            logger.info(f"  故障电流对比图已保存: {p}")

    # ---- 步骤4: 输出文档参考结果 ----
    # 输出课程设计文档中节点11的参考计算结果，用于验证程序正确性
    # 参考值来自《电力系统程序设计指导书》（韦化等编写）
    if show_reference:
        logger.info(f"\n{'='*70}")
        logger.info("  文档参考结果 (节点11)")
        logger.info(f"{'='*70}")
        logger.info(f"  {'故障类型':<10s}  {'正序电流':>10s}  {'负序电流':>10s}  {'零序电流':>10s}  "
                     f"{'正序电压':>10s}  {'负序电压':>10s}  {'零序电压':>10s}")
        logger.info(f"  单相接地   -j3.7434    -j3.7434    -j3.7434     0.5534    -0.4582    -0.0953")
        logger.info(f"  两相短路   -j4.1375     j4.1375         0      0.5064     0.5064         0")
        logger.info(f"  三相短路   -j8.3827         0          0          0          0          0")
        logger.info(f"  两相接地   -j7.1245     j1.2263     j5.8982     0.1501     0.1501     0.1501")

    logger.info(f"\n{'='*70}")
    logger.info(f"  计算完成! 结果保存在: {output_dir}/")
    logger.info(f"{'='*70}")


if __name__ == '__main__':
    main()
