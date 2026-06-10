# IEEE 10机39节点系统短路计算

基于对称分量法的电力系统短路计算程序，适用于 IEEE 10机39节点系统（New England System）。

## 功能

- 四种短路类型计算：单相接地、两相短路、两相接地、三相短路
- 输出故障点三序电流（式5-6至5-9）
- 输出各节点三序电压（式5-11）
- 输出各支路三序电流和三相电流
- 自动编号输出目录（run/exp1, exp2, ...）
- 运行日志和参数记录自动保存
- 可视化图表自动生成

## 安装

```bash
pip install -r requirements.txt
```

## 使用方法

### 使用配置文件（推荐）

```bash
python short_circuit.py --config config/config.yaml
```

### 命令行指定

```bash
# 计算节点11和节点22的单相接地和三相短路
python short_circuit.py --bus 11 22 --types single_phase three_phase

# 计算节点11的全部故障类型
python short_circuit.py --bus 11 --types all
```

### 默认运行

```bash
python short_circuit.py
```

默认计算节点11的全部四种故障类型。

## 配置文件说明

配置文件位于 `config/config.yaml`：

```yaml
experiment_name: "expn1"

fault:
  bus: [11]           # 故障节点编号列表
  types: ["all"]      # 故障类型: all/single_phase/two_phase/three_phase/two_phase_ground
  pre_fault_voltage: 1.0

output:
  fault_current: true      # 输出故障点三序电流 (式5-6至5-9)
  node_voltage: true       # 输出各节点三序电压 (式5-11)
  branch_current: true     # 输出各支路三序电流和三相电流
  reference_comparison: true
```

## 输出目录结构

每次运行自动生成 `run/expN/` 目录：

```
run/exp1/
├── params.yaml                              # 参数记录
├── 11.log                                   # 运行日志
├── summary.txt                              # 汇总表
├── plot_11_fault_currents.png               # 故障电流对比图
├── result_11_单相接地短路.csv                # 完整结果CSV
├── result_11_两相短路.csv
├── result_11_三相短路.csv
├── result_11_两相短路接地.csv
├── 单相接地短路/
│   ├── plot_11_voltage_bars.png             # 三序电压柱状图
│   ├── plot_11_voltage_profile.png          # a相电压分布折线图
│   ├── plot_11_voltage_drop.png             # 电压跌落图
│   └── plot_11_branch_currents.png          # 支路电流排名图
├── 两相短路/
│   └── ...
├── 三相短路/
│   └── ...
└── 两相短路接地/
    └── ...
```

## CSV文件格式

每个CSV文件包含四部分：

1. **故障点电流** - 正序、负序、零序电流
2. **故障点电压** - 正序、负序、零序电压和a相电压
3. **各节点三序电压** - 39个节点的正序、负序、零序电压
4. **各支路三序电流和三相电流** - 46条支路的三序电流和a/b/c三相电流

支路类型说明：
- 输电线路：节点i-j之间的串联阻抗
- YNyn变压器：两侧中性点均接地，零序可穿越
- YNd变压器：零序仅YN侧接地，d侧隔离

## 可视化图表

自动生成5种图表：

1. **三序电压柱状图** - 各节点正序、负序、零序电压对比
2. **a相电压分布折线图** - 39个节点的a相电压变化趋势
3. **电压跌落图** - 各节点电压相对于额定电压的下降百分比
4. **支路电流排名图** - 按a相电流幅值排序的Top 20支路
5. **故障电流对比图** - 不同故障类型下故障点电流对比

## 理论基础

基于《电力系统程序设计指导书》（韦化等编写）的对称分量法：

- 将不对称三相系统分解为正序、负序、零序三个独立序网
- 利用戴维南定理建立故障点等效电路
- 通过求解导纳矩阵方程获取阻抗矩阵列向量
- 根据故障边界条件计算故障电流和电压

## 许可证

MIT License
