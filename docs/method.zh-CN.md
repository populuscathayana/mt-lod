# 方法与解释

[English](method.md)

## 1. 模板与邻域

对每个实际金属位点，Pt占位记为 $s_i=1$，其他金属记为0。晶格坐标满足

$$\mathbf R_i=\frac a2\mathbf q_i,\quad \mathbf q_i\in\mathbb Z^3,\quad q_{ix}+q_{iy}+q_{iz}\equiv0\pmod2.$$

所有窗口使用同一个绝对晶格原点。二值模板 $\tau_v(i)$ 标记预期富Pt子晶格；每个基本模板及互补模板同时使用：

- L1_0：$\mathbf1[q_{i\mu}\bmod2=0]$，$\mu=x,y,z$，共6变体。
- L1_2：$\mathbf1[h_i=h]$，其中 $h_i=2(q_{ix}\bmod2)+(q_{iy}\bmod2)$，$h=0,1,2,3$，共8变体。
- L1_1：$\mathbf1[((q_{ix}+\epsilon_yq_{iy}+\epsilon_zq_{iz})/2)\bmod2=0]$，$\epsilon_y,\epsilon_z=\pm1$，共8变体。

窗口 $W_i^{(2)}$、$W_i^{(3)}$ 包含中心及前两/前三近邻壳，分别满足 $|\Delta\mathbf q|^2\le4$、$\le6$，最多含19、43个不同的实际位点。第一近邻边满足 $|\Delta\mathbf q|^2=2$。缺失邻居不视为某种元素，真空方向不周期连接。

先将坐标在两个面内方向规范化。若整数周期平移为 $\mathbf T_1,\mathbf T_2$，则

$$\mathbf q'_i=\mathbf q_i-n_{i1}\mathbf T_1-n_{i2}\mathbf T_2.$$

所有模板必须满足 $\tau_v(\mathbf q+\mathbf T_\alpha)=\tau_v(\mathbf q)$。因此规范化保持模板及真实周期邻接关系不变；非整数坐标和包装后的重复位点会报错。

## 2. 局部评分

对固定中心、模板和窗口，定义

$$n_b=\sum_{j\in W_i^{(m)}}\mathbf1[\tau_v(j)=b],\quad
k_b=\sum_{j\in W_i^{(m)}}s_j\mathbf1[\tau_v(j)=b],\quad p_b=k_b/n_b.$$

$b=0,1$，$n=n_0+n_1$，$k=k_0+k_1$。局部原始反差为 $\eta_{iv}^{(m)}=p_1-p_0$。伯努利极大对数似然为

$$L(k,n)=k\ln(k/n)+(n-k)\ln(1-k/n),$$

约定 $0\ln0=0$。若任一子晶格为空或 $\eta\le0$，评分为0；否则

$$g_{iv}^{(m)}=\max\{0,L(k_1,n_1)+L(k_0,n_0)-L(k,n)\}.$$

该量是以nat为单位的似然增益，没有额外乘以2。取最高分的具体变体 $v_i^{(m)}$、分数 $G_i^{(m)}$ 及相对次高分的间隙 $\Delta_i^{(m)}$。局部 $\eta$ 不按当前组分可达上限归一化。

## 3. 随机校准与分类

保持总组分的全局置换中，**先对全部22个模板取最高分，再做校准**。按几何晶层汇集各次置换与位点评分，形成 $q_{\ell,m}^{(0.99)}$、$q_{\ell,m}^{(0.95)}$，匹配表面窗口大小；这不等于保持各层组分。

核心位点须同时满足

$$\begin{aligned}
G_i^{(3)}&>q_{\ell_i,3}^{(0.99)}+10^{-9}, &G_i^{(2)}&>q_{\ell_i,2}^{(0.99)}+10^{-9},\\
\Delta_i^{(3)}&\ge1, &\Delta_i^{(2)}&\ge0.5,\\
\eta_{i,v_i^{(3)}}^{(3)}&\ge0.2, &v_i^{(3)}&=v_i^{(2)}.
\end{aligned}$$

至少3个第一近邻连通、具体变体相同的核心位点形成种子。生长候选仅要求

$$G_i^{(3)}>q_{\ell_i,3}^{(0.95)}+10^{-9},\quad\Delta_i^{(3)}\ge0.3,\quad\eta_{i,v_i^{(3)}}^{(3)}\ge0.2.$$

保留旧同步生长：未分配候选点仅在相邻匹配变体畴编号恰好一个时加入该畴；多个匹配编号时不分配。因此可能留下未分配间隙，v2不会整体填充所有候选连通区域。

生长结束后，仅在已分配且具体变体相同的位点上重算最大连通分量。此步骤改变畴编号和大小，不改变位点标签；不同反相变体仍不合并。

## 4. 占比与层内参考

最终标签为 $\lambda_i$、类型映射为 $\mathcal F(v)$ 时，

$$f_P=\frac1N\sum_i\mathbf1[\lambda_i\ge0,\mathcal F(\lambda_i)=P].$$

令 $\mathcal O$ 为已分配位点集合、$\mathcal H$ 为三壳最高评分超过95%阈值的集合，则

$$f_{\mathrm{ord}}=|\mathcal O|/N,\quad f_{\mathrm{int}}=|\mathcal H\setminus\mathcal O|/N,\quad
f_{\mathrm{dis}}=1-|\mathcal H|/N.$$

某类平均局部幅度只在该类已分配位点上统计，具有筛选条件；弱有序区域退出分类后，剩余区域的平均幅度可能不变甚至升高。

额外的层保持置换在同一套主阈值下运行**完整分类**，输出各指标的参考分布、均值、样本SD和分位数，考察当前层组分剖面能重现多少分类信号。它不会否决主分类，也不从有序占比中扣除偏析。理想纯元素交替层可以完全有序，同时在层内随机化下保持不变。

## 5. 全局LRO和SRO

对模板 $v$，$f_v$ 为富Pt子晶格的几何位点比例，$c$ 为总Pt比例，$p_{1,v},p_{0,v}$ 为全局两类子晶格Pt比例。旧归一化反差为

$$\eta_v^{\mathrm{global}}=\operatorname{clip}_{[0,1]}\left(\frac{p_{1,v}-p_{0,v}}{M_v(c)}\right),\quad
M_v(c)=\min(1,c/f_v)-\max(0,(c-f_v)/(1-f_v)).$$

各类型对其变体取最大值。为兼容旧口径，`global_LRO_max` 不含L1_1，`global_LRO_all_max` 则包含它。纯组分的归一化LRO未定义。这些量不是类型独占的判据：理想L1_0、L1_2可能同时使多个全局模板反差达到上限，因此另外输出四子晶格完整占位分数。

可选的有向第一近邻SRO以保持层组分的随机排布为基线：

$$\alpha_{AB}=1-\frac{N_{AB}^{\mathrm{obs}}}{N_{AB}^{\mathrm{rnd}}},$$

$$N_{AB}^{\mathrm{rnd}}=\sum_{(i,j)\in\mathcal E}\frac{N_{\ell_i A}}{N_{\ell_i}}
\frac{N_{\ell_j B}-\delta_{\ell_i\ell_j}\delta_{AB}}{N_{\ell_j}-\delta_{\ell_i\ell_j}}.$$

$N_{\ell A}$ 为层 $\ell$ 中元素A的数量，$N_\ell$ 为该层位点数，$\mathcal E$ 为有向第一近邻边集。同层使用不放回修正；随机期望为0时SRO未定义，不补零。

## 6. 解释范围

同一规范化输入和校准下，发布整理保持v2局部分类不变；改变校准参考或种子则可能改变有限次置换阈值。经验99%阈值不是有序畴级别的误报率保证。局部模板结果是结构诊断，不是平衡相分数、唯一相类型鉴定、热平衡证明，也不能直接替代采用外部分母约定的严格核心量。
