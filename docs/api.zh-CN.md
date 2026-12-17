# 接口和输入格式

[English](api.md)

## 几何与占位

| 参数 / NPZ数组 | 形状 | 含义 |
|---|---|---|
| `q` | `(N,3)` | 常规立方晶体坐标系中的FCC整数坐标，以 `a/2` 为单位；每行坐标和必须为偶数 |
| `cell` | `(3,3)` | 以行为晶胞矢量，笛卡尔坐标、单位angstrom；前两行张成周期表面 |
| `layer` | `(N,)` | 有限数值层标签，按从下表面到上表面的顺序编号，可不连续 |
| `pt` | `(N,)` | 二值化学占位，1=参考金属 M，0=所有其余组元 |
| `a` | 标量 | 常规FCC晶格常数，单位angstrom；省略时为3.9 |
| `species` | `(N,)`，可选 | 可选的 SRO 编码：0=M、1=X1、2=X2、3=X3；编码为 0 的位点须对应 `pt=1` |

可选字符串标量 `boundary` 和 `template_set` 用于记录非默认模式，旧 NPZ 不需要新增键。默认 `slab` 只在前两轴周期；`bulk` 三轴周期，仍须传入 `layer` 供分层、层内置换和 SRO 使用。体相没有自由表面，`surface_Pt_fraction` 为未定义。所有周期平移必须保留全部启用模板；每个位点只能出现一次。整数容差为 `1e-7`，不能直接传任意弛豫坐标。

扩展模式和体相模式拒绝同一三壳窗口内的周期像重叠。常规立方胞沿某周期轴重复奇数次时，平移可能改变变体，不能直接使用；请使用相容超胞。非周期方向不受此限。

若有空位，须同时移除其在 `q`、`layer`、`pt`、`species` 中的行，并重新建立引擎和阈值；`cell` 不变。此时占比分母为剩余实际位点数，不会自动换成原完整晶格的位点数。

M、X1、X2、X3 由调用者自行指定。旧输入键和输出字段继续兼容。二值分类可把任意多种其他组元合并；可选的 SRO 接口仅接收上表四种编码。

旧 SRO 字段中的 `Pt`、`Fe`、`Ni`、`Cu` 分别对应数值码 0、1、2、3。因此，`SRO_Pt_Fe` 表示 M–X1，`SRO_Pt_X` 表示 M 与全部 X 组元的合并统计。类似地，`surface_Pt_fraction`、`Pt_count`、`Pt_fraction` 以及合成输入选项 `pt_fraction` 都指 M，而不限定实际元素。这些名称仅为兼容旧文件和 API 保留。

## 选择模板和边界

```python
from mt_lod.analysis import analyze_snapshot, compare_template_sets

result = analyze_snapshot(q, cell, layer, pt, template_set="extended70", boundary="bulk")
paired = compare_template_sets(q=q, cell=cell, layer=layer, pt=pt, boundary="bulk", seed=42)
```

`SlabOrder` 和 `analyze_snapshot` 默认使用 `template_set="legacy22", boundary="slab"`。对照接口对同一输入分别运行两套模板，用相同的占位置换序列、各自的最大分数和阈值。CLI 的 `--template-set compare` 分目录保存两套结果。显式选项优先于 NPZ；仅新示例 `demo --pattern l13` 自动选择扩展模式。重新分析时，如需精确复现，请传入原种子和置换次数。

`NAMES` 仍为旧 22 个名称，按当前引擎的 `engine.names` 或输出的 `geometry.template_names` 解码。扩展表 `NAMES_70` 的 22–69 号依次为 `L13_t_0` 和 `L13_t_1`；`L13_VARIANTS[t]` 给出 (k, s, p, b)。`occupation(slab, variant=23, template_set="extended70")` 与 `occupation(slab, "l13")` 都生成第一个掩膜的补集，即理想富 M 变体。

## 核心调用

```python
engine = SlabOrder(q, cell, layer, a=3.9)
cal = engine.null_thresholds(pt_reference, rng, permutations=64)
metrics, local = engine.classify(pt, cal)
global_metrics = engine.global_order(pt)
sro_metrics = engine.sro(species)
diagnostics, trials = engine.layer_reference(pt, cal, rng, permutations=16)
layers, domain_layers = engine.layer_profiles(pt, local)
```

阈值对象绑定规范几何、位点顺序、模板集、周期边界及 M 总数；层保持校准还绑定各层的 M 数量。公共v2分类器不接受未绑定几何的旧阈值裸数组。同一几何/组分下可复用校准，任何绑定项变化后必须重新校准。

核心模块的 `RULES` 用于记录冻结实现的判据，不是供调用方调参的公共接口。保留的 `canonical_pt` 是可选的Java-shuffle数值兼容工具，不需要Java运行环境，且**不是CLI默认使用的校准参考**。

## 输出字段

| 字段 | 含义 |
|---|---|
| `L10_fraction`、`L11_fraction`、`L12_fraction` | 各已分配类型的位点占比，分母为N |
| `L10_eta`、`L11_eta`、`L12_eta` | 该类已分配位点的平均原始子晶格反差；无该类型时为NaN |
| `L13_fraction`、`L13_eta` | 扩展模式下 L1_3 的生长后占比及其条件平均反差 |
| `L12_L13_fraction` | 扩展模式中 L1_2 与 L1_3 的互斥并集，不是两套独立分类结果相加 |
| `ordered_fraction` | 当前所有类型的已分配占比之和 |
| `strict_*_fraction` | 成畴前双尺度同一有向变体的严格占比，含各类型、总体 ordered 及扩展模式的 L12_L13 |
| `*_sites` | 对应类型、并集或总体的整数位点数，含严格核心版本；以完整格点数为分母时请自行换算 |
| `interface_fraction` | 三壳评分超过95%阈值但未分配的位点；操作性标签，并非独立确认的几何相界 |
| `disordered_fraction` | 剩余弱信号比例，不证明是理想随机结构 |
| `strong_signal_fraction` | `1 - disordered_fraction` |
| `domain_count`、`largest_domain_fraction`、`mean_domain_sites` | 最终同变体连通畴的统计 |
| `legacy_seed_*` | 旧种子生长分组统计，用于对照 |
| `global_LRO_max` / `global_LRO_all_max` | 原 L1_0/L1_2 最大值 / 当前全部类型最大值；扩展模式另有 `global_L13` |
| `fcc_sublattice_h_Pt_fraction`、`fcc_sublattice_h_sites` | 四个FCC子晶格各自的 M 分数和位点数，h=0..3 |

`local` 包含从0开始的 `label`（生长后）、`strict_label`（严格核心）、`domain`、`domain_seed`，以及 `eta`、`gain`、`gap` 逐位数组。负标签表示未分配；只有非负标签才可用 `engine.names[label]` 查模板名。畴编号只在单个快照内有效，不是跨时间追踪的身份。

层内参考对每个指标提供均值、样本SD、95%/99%分位、观测减参考均值及不小于观测的经验比例。它们不是修正后的相分数，也不是校准过的显著性检验。逐层和畴内逐层表均提供位点数、M 比例及沿 slab法向的高度。

## 单快照高层接口

`mt_lod.analysis.analyze_snapshot(...)` 汇总分类、全局指标、可选SRO、层内参考和层剖面。设 `layer_permutations=0` 可跳过层内参考，不改变主分类。`load_snapshot` 使用 `allow_pickle=False`，无需加载外部路径或Python对象。

`write_result` 要求新建或空目录，输出：

- `summary.json`：版本、种子、几何、指标、层剖面和逐次层内随机参考；
- `labels.npz`：逐位结果数组；
- `thresholds.npz`：两种窗口的q99/q95数组；
- `input.npz`：CLI保存的本次输入。

输出不会加入推断出的原始文件绝对路径。未定义量在JSON中写为 `null`，在Python接口中保留为 `NaN`。
