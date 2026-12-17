# Method and interpretation

[中文](method.zh-CN.md)

## 1. Templates and neighborhoods

For each present metal site, let $s_i=1$ for the reference metal M and $s_i=0$ for every other constituent (X1, X2, X3, etc.). Coordinates obey

$$\mathbf R_i=\frac{a}{2}\mathbf q_i,\qquad \mathbf q_i\in\mathbb Z^3,\qquad q_{ix}+q_{iy}+q_{iz}\equiv0\pmod 2.$$

The same absolute lattice origin is used in every window. A binary template $\tau_v(i)$ marks the putative M-rich sublattice. Each base template and its complement are included:

- L1_0: $\mathbf1[q_{i\mu}\bmod2=0]$, for $\mu=x,y,z$; 6 variants.
- L1_2: $\mathbf1[h_i=h]$, where $h_i=2(q_{ix}\bmod2)+(q_{iy}\bmod2)$ and $h=0,1,2,3$; 8 variants.
- L1_1: $\mathbf1[((q_{ix}+\epsilon_y q_{iy}+\epsilon_z q_{iz})/2)\bmod2=0]$, for $\epsilon_y,\epsilon_z=\pm1$; 8 variants.

The extended mode adds the orthorhombic L1_3 prototype ([Mshumi et al., Acta Materialia 73, 326–336](https://doi.org/10.1016/j.actamat.2014.03.029)). Our integer-coordinate representation chooses axis k and orders the two remaining indices i < j:

$$\tau_{kspb}(\mathbf q)=\mathbf1[q_k\bmod 2=p]\,
\mathbf1[(q_i+s q_j+q_k)\bmod 4=b].$$

Enumerate k = 0, 1, 2; s = +1, −1; p = 0, 1; b = 0, 2, with b varying fastest. Mask t has ID 22 + 2t, its complement 23 + 2t. The 24 masks each occupy one quarter of an ideal bulk crystal; use a complement for three-quarters M. Use one absolute lattice origin across all sites and snapshots when tracking variants.

The windows $W_i^{(2)}$ and $W_i^{(3)}$ include the center and the first two or three neighbor shells, respectively. They have $|\Delta\mathbf q|^2\le4$ or $\le6$, with at most 19 or 43 distinct present sites. Nearest-neighbor edges use $|\Delta\mathbf q|^2=2$. Missing neighbors are not chemical species; no edge wraps across the vacuum.

Slab wrapping uses two in-plane translations; bulk wrapping adds the analogous third term. For a slab,

$$\mathbf q'_i=\mathbf q_i-n_{i1}\mathbf T_1-n_{i2}\mathbf T_2.$$

All templates must satisfy $\tau_v(\mathbf q+\mathbf T_\alpha)=\tau_v(\mathbf q)$. Canonicalization therefore preserves the template labels and physical periodic neighbors. Noninteger coordinates and duplicate wrapped sites are rejected.

## 2. Local score

For a fixed site, template and window, define

$$n_b=\sum_{j\in W_i^{(m)}}\mathbf1[\tau_v(j)=b],\quad
k_b=\sum_{j\in W_i^{(m)}}s_j\mathbf1[\tau_v(j)=b],\quad
p_b=k_b/n_b,\quad b=0,1.$$

Let $n=n_0+n_1$, $k=k_0+k_1$. The raw local contrast is $\eta_{iv}^{(m)}=p_1-p_0$. The maximized Bernoulli log-likelihood is

$$L(k,n)=k\ln(k/n)+(n-k)\ln(1-k/n),$$

with $0\ln0=0$. If either sublattice is empty or $\eta\le0$, the score is zero. Otherwise

$$g_{iv}^{(m)}=\max\{0,L(k_1,n_1)+L(k_0,n_0)-L(k,n)\}.$$

This is a log-likelihood gain in nats, not twice that gain. Choose the best exact variant $v_i^{(m)}$, its score $G_i^{(m)}$, and the gap $\Delta_i^{(m)}$ to the second-highest score. Raw local $\eta$ is not normalized by the composition-dependent attainable maximum.

## 3. Random calibration and classification

For each composition-preserving permutation take the maximum over **all active variants** (22 or 70) before estimating the 99% and 95% quantiles separately at each scale. Slabs pool within each geometric layer to account for surface truncation; periodic bulk pools across all present sites. Vacancies are omitted and their locations stay fixed. A null with several moving vacancies need not match this one. Never apply 22-template thresholds to the extended set.

A core site satisfies all of

$$\begin{aligned}
G_i^{(3)}&>q_{\ell_i,3}^{(0.99)}+10^{-9}, &G_i^{(2)}&>q_{\ell_i,2}^{(0.99)}+10^{-9},\\
\Delta_i^{(3)}&\ge1, &\Delta_i^{(2)}&\ge0.5,\\
\eta_{i,v_i^{(3)}}^{(3)}&\ge0.2, &v_i^{(3)}&=v_i^{(2)}.
\end{aligned}$$

Store all such sites in `strict_label` before any connectivity filter. At least three connected core sites with the same exact variant form a seed. A growth candidate must satisfy

$$G_i^{(3)}>q_{\ell_i,3}^{(0.95)}+10^{-9},\quad \Delta_i^{(3)}\ge0.3,\quad \eta_{i,v_i^{(3)}}^{(3)}\ge0.2.$$

Extended growth additionally requires the same directed winner on both scales and a short-window gap greater than `1e-9` to reject ties. Legacy growth retains the original candidate rule. Legacy synchronous growth is retained: an unassigned candidate joins a neighboring domain only when exactly one matching-variant domain ID is adjacent. Multiple matching IDs block that site's assignment. This can leave unassigned gaps; v2 does not fill them by relabeling the entire candidate component.

After growth, connected domains are recalculated on the graph of already-assigned sites with equal exact variant labels. This changes domain IDs and sizes, not site labels. Different antiphase labels remain separate.

## 4. Fractions and layer-reference diagnostics

Let $\lambda_i$ be the final label and $\mathcal F(v)$ its family. Then

$$f_P=\frac1N\sum_i\mathbf1[\lambda_i\ge0,\mathcal F(\lambda_i)=P].$$

If $\mathcal O$ is the assigned-site set and $\mathcal H$ the set above the three-shell 95% score threshold,

$$f_{\mathrm{ord}}=|\mathcal O|/N,\quad f_{\mathrm{int}}=|\mathcal H\setminus\mathcal O|/N,\quad
f_{\mathrm{dis}}=1-|\mathcal H|/N.$$

Each labeling is mutually exclusive. For strict and grown results separately, `L12_L13_sites = L12_sites + L13_sites`; fractions divide by the number of present sites. Strict cores include isolated sites that can fail the minimum seed size, so grown assignments need not be a superset.

The mean $\eta$ of a family is conditional on its assigned sites. Losing weakly ordered assignments can leave this conditional mean unchanged or even increase it.

Layer-preserving permutations additionally produce a distribution of each **complete classifier output**, using the same main thresholds. Its mean, sample SD and quantiles describe how much the observed layer profile can reproduce the assignments. They do not veto classifications or subtract segregation. Pure alternating layers can be both perfectly ordered and unchanged by layer shuffling.

## 5. Global LRO and SRO

For template $v$, let $f_v$ be its M-rich sublattice size divided by $N$, $c$ the total M fraction, and $p_{1,v},p_{0,v}$ the global sublattice M fractions. The legacy normalized contrast is

$$\eta_v^{\mathrm{global}}=\operatorname{clip}_{[0,1]}\left(\frac{p_{1,v}-p_{0,v}}{M_v(c)}\right),\quad
M_v(c)=\min(1,c/f_v)-\max(0,(c-f_v)/(1-f_v)).$$

Each family takes its maximum over variants. `global_LRO_max` is restricted to L1_0 and L1_2; `global_LRO_all_max` includes L1_1 and, if enabled, L1_3. Pure compositions have undefined normalized LRO. These contrasts are not type-exclusive: ideal L1_0 and L1_2 structures can maximize more than one family contrast. The four FCC sublattice occupation fractions are therefore reported separately.

Optional directed first-neighbor SRO is measured relative to random occupations preserving the layer composition:

$$\alpha_{AB}=1-\frac{N_{AB}^{\mathrm{obs}}}{N_{AB}^{\mathrm{rnd}}},$$

$$N_{AB}^{\mathrm{rnd}}=\sum_{(i,j)\in\mathcal E}\frac{N_{\ell_i A}}{N_{\ell_i}}
\frac{N_{\ell_j B}-\delta_{\ell_i\ell_j}\delta_{AB}}{N_{\ell_j}-\delta_{\ell_i\ell_j}}.$$

Here $N_{\ell A}$ is the number of species A in layer $\ell$, $N_\ell$ is that layer's site count, and $\mathcal E$ contains directed first-neighbor pairs. Same-layer sampling is without replacement. A zero random expectation gives an undefined SRO, not zero.

## 6. Scope

In legacy mode, identical normalized input and calibration preserve the v2 classifier's local labels; changing the reference occupation or random seed can change finite-permutation thresholds. Empirical 99% thresholds are not domain-level false-discovery guarantees. Template assignments are structural diagnostics, not thermodynamic phase fractions, unique chemical-phase identification, proof of equilibrium, or a strict-core quantity with an external denominator convention.
