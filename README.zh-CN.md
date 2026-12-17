# MT-LOD

[English](README.md) | [方法与公式](docs/method.zh-CN.md) | [接口和输入格式](docs/api.zh-CN.md)

**多模板局部有序分解（MT-LOD）**用于固定 FCC 薄膜和三维周期体相。选定参考金属 M 后，所有其余组元 X1、X2、X3 等合并为 X。默认 `legacy22` 比较 L1_0、L1_1 和 L1_2 的 22 个有向变体；`extended70` 追加 L1_3 的 24 个掩膜及其补集，全部 70 个变体一起竞争，独立重算随机阈值。

当前为**开发预览版**。软件包版本为 `0.3.0.dev0`，旧版算法为 `mt-lod-2.0.0`，扩展版为 `mt-lod-2.1.0`。仓库为 [populuscathayana/mt-lod](https://github.com/populuscathayana/mt-lod)。采用 **AGPL-3.0-only**，完整条款见 [LICENSE](LICENSE)，署名见 [NOTICE](NOTICE)。

## 许可证和引用

Copyright (C) 2026 **populuscathayana**。复制或分发时须按 AGPL-3.0 保留适用的作者、版权及许可证声明；分发受其覆盖的修改版，以及通过网络与修改版交互时，适用许可证中的对应源码提供义务。仅使用本软件，不代表必须公开无关的研究数据或论文。

如 MT-LOD 用于科研，请按 [CITATION.cff](CITATION.cff) 引用软件。这是**学术引用请求，不是额外许可条件**。当前暂以 GitHub 用户名署名，不填写尚未提供的论文或 DOI。

> populuscathayana (2026). MT-LOD: Multi-Template Local Order Decomposition (version 0.3.0.dev0) [Computer software]. https://github.com/populuscathayana/mt-lod

## 包含内容

- 仅依赖 NumPy 的 Python 库，不需要 Java、CE 模型、GPU 或原项目。
- 面内周期坐标规范化，以及绑定几何和组分的校准对象。
- 局部标签、连通畴、全局模板反差、层内随机参考及逐层组分。
- 从整数晶格坐标生成的合成示例和脱敏案例图，不含原轨迹、训练模型或本机路径。
- 测试覆盖 22 模板回归、70 模板在三个晶面及周期体相的识别、混合畴、缺位和输入输出。

## 安装和运行

需要 Python 3.10+ 和 NumPy 1.24+。请使用自己选定的 Python 环境。在仓库目录的 PowerShell 中执行：

```powershell
$python = (Get-Command python).Source
$runArgs = @('-m', 'pip', 'install', '.')
& $python @runArgs
$runArgs = @('-m', 'mt_lod', 'demo', '--facet', '111', '--pattern', 'l11', '--output', 'outputs/demo111')
& $python @runArgs
$runArgs = @('-m', 'unittest', 'discover', '-s', 'tests', '-v')
& $python @runArgs
```

POSIX shell 中的等价命令为 `python -m pip install .`、`python -m mt_lod demo --facet 111 --pattern l11 --output outputs/demo111` 和 `python -m unittest discover -s tests -v`。

示例生成 `input.npz`、`labels.npz`、`thresholds.npz`、`summary.json`。程序拒绝覆盖非空输出目录；重复执行时请换一个输出名称。默认全局置换64次、层内置换16次。

再独立分析刚才的输入：

```powershell
$runArgs = @('-m', 'mt_lod', 'analyze', 'outputs/demo111/input.npz', '--output', 'outputs/reanalyzed')
& $python @runArgs
```

安装后可以离开仓库目录运行；也提供 `mt-lod` 命令。示例不会自行修改 Python 环境或下载数据。

## 比较新旧模板

安装后运行 `python examples/compare_l13.py`，可直接比较一个合成的 L1_2/L1_3 混合体相构型。也可运行：

```text
python -m mt_lod demo --pattern l13 --boundary bulk --template-set compare --output outputs/pair
python -m mt_lod analyze snapshot.npz --boundary slab --template-set extended70 --output outputs/slab70
```

第一条命令在 `legacy22/` 和 `extended70/` 分别保存输入、阈值、标签及统计。比较严格核心时查看 `strict_L12_fraction`、`strict_L13_fraction` 和 `strict_L12_L13_fraction`；无前缀的指标为成畴及生长后的统计。旧模式未检测 L1_3，不能把缺失字段当成零。详见[接口说明](docs/api.zh-CN.md)。

## Python 接口

```python
import numpy as np
from mt_lod import SlabOrder
from mt_lod.synthetic import fcc_slab, occupation

slab = fcc_slab('100')
pt = occupation(slab, 'l10')  # 1 表示 M；0 表示所有其余组元
engine = SlabOrder(slab.q, slab.cell, slab.layer, a=slab.a)
calibration = engine.null_thresholds(pt, np.random.default_rng(42), permutations=64)
metrics, local = engine.classify(pt, calibration)
print(metrics['L10_fraction'], metrics['domain_count'])
```

完整示例见 [basic_api.py](examples/basic_api.py) 和 [vacancy_snapshot.py](examples/vacancy_snapshot.py)。也可使用兼容类名 `SlabOrderV2`。Python 返回 NumPy 数组，并以 `NaN` 表示未定义量；JSON 则写为 `null`。

[M–X 可视化示例](examples/mx_visualization/README.zh-CN.md)：可运行的 (100) 分层教程与两张脱敏体相有序畴示例。

## 解释时注意

1. `ordered_fraction` 是**核心加生长区域的完整分类占比**，不是某个 KMC 实现中单独定义的严格核心有序度。
2. 分母为传入引擎的位点数。空位若作为缺失位点，应移除相应坐标并重新校准；不能把空位编码为其他组元的原子。
3. `domain_count` 统计最终相同具体变体的连通区域；`legacy_seed_*` 和 `domain_seed` 保留旧种子生长分组用于比较。
4. 层内随机参考只提供诊断，不否决主分类；不能单独用它区分所有 仅由 M 构成的覆层与薄层有序结构。
5. `global_LRO_max` 始终是 max(L1_0,L1_2)；`global_LRO_all_max` 取当前启用的全部类型最大值。全局反差不是互斥的相占比。
6. 命令行使用当前输入占位和指定种子校准。即使总组分相同，更换校准参考或种子也可能使有限次置换的阈值改变。

局部分类合并所有非 M 组元，不区分 X1、X2、X3 等之间的有序。可选的分组元短程有序（SRO）接口接收四种编码：0=M、1=X1、2=X2、3=X3。旧字段名为兼容性保留，不限定实际元素。本库不负责弛豫结构的自动晶格映射，不推断结构形成历史，也不将局部类型占比当作平衡相分数。

## 开发与发布状态

测试使用标准库 `unittest`，运行依赖只有 NumPy。详见[验证和发布说明](docs/validation.md)、[改动记录](CHANGELOG.md)及[英文方法文档](docs/method.md)。开发预览版不代表已发表期刊论文或已注册 DOI。
