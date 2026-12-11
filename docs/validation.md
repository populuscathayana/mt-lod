# Validation / 验证说明

This release candidate contains **synthetic tests only**. It does not distribute private benchmarks or make claims based on unpublished trajectories.

本发布候选包只包含合成测试，不分发真实基准轨迹，也不使用未公开轨迹结果作为公开性能声明。

## Tests / 测试

Run after installation: `python -m unittest discover -s tests -v`.

| Area / 范围 | Checks / 检查 |
|---|---|
| Ideal ordering / 理想有序 | All 22 exact variants on 100, 110, 111; correct variant and one domain / 三晶面共66组，具体变体正确、单畴 |
| Geometry / 几何 | Whole-cell and individual periodic translations; invalid fractional/duplicate coordinates / 整周期及逐位周期平移、非整数及重复坐标 |
| Frozen rules / 冻结规则 | Local labels and fractions match the bundled legacy scoring/growth implementation at shared thresholds / 共用阈值时标签和占比一致 |
| Domains / 畴 | Reconnect assigned same-variant sites; preserve antiphases and old unassigned holes / 同变体连通合并，保留反相及未分配间隙 |
| Layer diagnostics / 层诊断 | Full randomized classification is non-veto; pure layered order remains assigned / 完整随机对照不否决纯层有序 |
| Composition / 组分 | Calibration binding, sublattice counts, pure compositions, explicit SRO channels / 阈值绑定、子晶格计数、纯组分及SRO通道 |
| Missing sites / 缺位 | Remove vacancy coordinates and use present-site denominator / 移除空位坐标、使用实际位点分母 |
| Interface / 接口 | NPZ round-trip without pickle, valid JSON nulls, CLI round-trip, no overwrite / 禁用pickle、JSON缺失值、CLI往返及防覆盖 |

Local unit-test run: 22 tests passed on Python 3.12.3 with NumPy 2.3.5, Windows, CPU. The 66 ideal structures are subcases, not 66 additional test methods. The chosen synthetic lattice constant is an example setting, not a physical fit.

本地单元测试：Windows、CPU、Python 3.12.3、NumPy 2.3.5，22项测试通过。66个理想结构是其中的子测试，不是额外66个测试方法。合成晶格常数仅用于示例，不代表物理拟合结果。

## Portability / 独立性

The distribution must be tested from an extracted source archive and an isolated installation target outside the source directory, with the original project absent from the module search path. The tests and examples must use only that installed package, NumPy and the standard library.

发布验证要求：从解压后的源码包构建，在源码目录之外的隔离安装位置运行测试和示例，模块搜索路径不得包含原项目。测试只能依赖安装后的本包、NumPy及标准库。

The package does not contain absolute host paths, real trajectory archives, external CE/Java code, server scripts, credentials or models. Distribution checks additionally verify that LICENSE, NOTICE and CITATION.cff are included; remote upload is a separate operation.

包内不含本机绝对路径、真实轨迹归档、外部CE/Java程序、服务器脚本、凭证或模型。分发验证另检查 LICENSE、NOTICE、CITATION.cff 是否随包提供；远程上传属于独立步骤。
