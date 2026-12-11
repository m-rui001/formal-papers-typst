== Brauer 构形代数

设 $H$ 为有限非空集合，其元素称为角。

#definition[Brauer 构形][
一个带状角表示的 Brauer 构形是四元组 $Gamma = (H, sigma, psi, frak(m))$，其中 $sigma$ 是 $H$ 上的置换，$psi$ 是 $H$ 上的等价关系，$frak(m)$ 是 $sigma$-轨道集合上的正整数值函数，并且每个 $psi$-等价类至少含有两个角。$sigma$ 的轨道称为顶点，其集合记为 $Gamma_0$；$psi$ 的等价类称为多边形，其集合记为 $Gamma_1$。
]

记 $s(h)$ 为角 $h$ 所在的顶点，$[h]$ 为其所在的多边形。顶点 $w$ 的价 $op("val")(w)$ 是任一角在 $sigma$ 下的最小周期，$frak(m)(w)$ 是它的重数，而 $ell(h) = frak(m)(s(h)) op("val")(s(h))$ 称为角 $h$ 的特殊圈长。若 $frak(m)(w) op("val")(w) = 1$，称顶点 $w$ 截断；$op("val")(w) = 1$ 时称为外顶点。多边形 $U$ 在顶点 $w$ 处的出现数定义为 $op("occ")(w, U) = op("card") (s^(-1)(w) inter U)$。若每个多边形都含有顶点非截断的角，称 $Gamma$ 非退化；非退化且每个多边形恰含两个角的构形称为 Brauer 图。

把一个顶点的角按所在多边形分组，即得 $op("val")(w) = op("card") s^(-1)(w) = sum_(U in Gamma_1) op("occ")(w, U)$，从而
$ sum_(w in Gamma_0) op("val")(w) = sum_(U in Gamma_1) op("card") U = op("card") H. $
此外 $op("occ")(w, U) <= op("val")(w)$，并且
$ op("card") U <= sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U)^2. $
特别地，Brauer 图满足 $op("card") H = 2 op("card") Gamma_1$。反过来，给定 $H$ 上无不动点的对合 $tau$ 与无不动点的置换 $sigma$，以 $tau$ 的轨道为多边形，便得到一个 Brauer 图。

#definition[修剪箭图与构形代数][
修剪箭图 $Q_Gamma$ 以多边形为顶点；对每个顶点非截断的角 $h$ 有一条箭 $alpha_h : [h] -> [sigma(h)]$。记 $C(h, m)$ 为沿 $sigma$-轨道依次经过 $m$ 条箭的有向路，$C_h = C(h, ell(h))$。生成关系由三类元素组成：同一多边形上两个特殊圈之差 $C_h - C_(h')$、$alpha_h C_h$，以及一切不沿同一轨道相继的两条可复合箭之积 $beta alpha$。由它们生成的双边理想记为 $I_Gamma$，商代数 $Lambda_Gamma(k) = k Q_Gamma / I_Gamma$ 称为修剪 Brauer 构形代数。
]

#theorem[标准形基与维数][
设 $Gamma$ 非退化，$k$ 为交换环。则 $I_Gamma$ 是可容许理想，且 $Lambda_Gamma(k)$ 是自由 $k$-模，以各多边形的幂等元 $overline(e)_U$、各多边形选定的特殊圈 $overline(C)_U$ 以及所有真轨道段 $overline(C(h, m))$（$1 <= m < ell(h)$）为基。特别地，当 $k$ 非平凡时
$ op("dim")_k Lambda_Gamma(k) = 2 op("card") Gamma_1 + sum_(w in Gamma_0) op("val")(w) (frak(m)(w) op("val")(w) - 1), $
而对 Brauer 图，右端等于 $sum_(w in Gamma_0) frak(m)(w) op("val")(w)^2$。若 $k$ 是域，则 $Lambda_Gamma(k)$ 是 basic 代数，且 $Lambda_Gamma(k) / J(Lambda_Gamma(k)) approx k^(Gamma_1)$。
]

#proof[
箭图中的每条有向路或者是长度为 $0$ 的驻留路，或者等于某个轨道段 $C(h, m)$，或者含有第三类关系作为子路，因此模去 $I_Gamma$ 后只剩所列代表元。轨道步由其起点与步数唯一确定，由此得到的坐标函数给出这些代表元的线性无关性与张成性。
]

若对所有角都保留箭 $alpha_h : [h] -> [sigma(h)]$，则得到未修剪箭图 $tilde(Q)_Gamma$ 与未修剪代数 $tilde(Lambda)_Gamma(k)$，其关系由同一多边形上特殊圈之差以及不是任何特殊圈之子路的长度为 $2$ 的零关系生成。只要某个多边形同时含有截断顶点与非截断顶点处的角，未修剪理想就不是可容许的；但对非退化构形，删去截断箭并不改变代数本身。

#theorem[Gabriel 表示同构][
设 $Gamma$ 为有限角集上的非退化 Brauer 构形，$k$ 为交换环。则子箭图包含诱导出 $k$-代数同构 $Lambda_Gamma(k) approx_k tilde(Lambda)_Gamma(k)$。若 $Gamma$ 只有一个多边形且所有角都截断，则未修剪代数同构于对偶数代数 $k[epsilon] / (epsilon^2)$。
]

#proof[
两个方向的同态分别由箭的对应给出；利用标准形基逐项比较，可验证它们互为逆映射。后一断言只需把唯一的箭送到 $epsilon$。
]

#theorem[对称 Frobenius 结构][
设 $Gamma$ 非退化，$k$ 为交换环。则存在线性泛函 $phi_Gamma$，使 $Lambda_Gamma(k)$ 成为对称 Frobenius 代数：对任意基指标 $beta, beta'$ 有 $phi_Gamma(b_(beta') b_beta) = delta_(beta', beta^*)$，其中 $beta^*$ 是把驻留幂等元与特殊圈互换、把轨道段反向的对合。于是 $Lambda_Gamma(k) approx_k op("Hom")_k (Lambda_Gamma(k), k)$。当 $k$ 为域时，Nakayama 自同构为恒等，$Lambda_Gamma(k)$ 是拟 Frobenius 环，并且 $Gamma$ 连通当且仅当 $Lambda_Gamma(k)$ 没有非平凡的中心幂等元。
]

#proof[
取 $phi_Gamma$ 为对各多边形的特殊圈坐标函数求和所得的泛函。由标准形乘法表，两个基元之积只有在对偶指标配对时才在特殊圈上留下非零坐标，于是配对公式成立；对称性与非退化性随即由基展开得到。
]

#proposition[主投射模与 Cartan 不变量][
设 $Gamma$ 非退化，$K$ 为域，记 $P(U) = Lambda_Gamma(K) overline(e)_U$。则 $P(U)$ 是不可分解投射模，其根是唯一的极大子模，其基座由 $overline(C)_U$ 生成且一维。若 $U != W$，则
$ op("dim")_K op("Hom")(P(U), P(W)) = sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U) op("occ")(w, W), $
而
$ op("dim")_K op("End")(P(U)) = 2 - op("card") U + sum_(w in Gamma_0) frak(m)(w) op("occ")(w, U)^2. $
]

Brauer 树是每个多边形都是边、且底层简单图为树的 Brauer 构形。此时 $op("card") Gamma_0 = op("card") Gamma_1 + 1$，而例外重数 $1 + sum_(w in Gamma_0) (frak(m)(w) - 1)$ 等于 $1$ 当且仅当构形无重数。$e$ 条边的线性路给出 $A$ 型路图，其修剪代数与未修剪代数都同构于相应的 zigzag 代数。

#theorem[Rickard 导等价定理][
设 $K$ 为域。两个具有相同边数与相同例外重数的非退化 Brauer 树，其修剪 Brauer 构形代数是导 Morita 等价的。特别地，无重数的 Brauer 树的未修剪代数导 Morita 等价于 $A$ 型 zigzag 代数。反之，边数不同的两条线性路，或例外重数分别为 $1$ 与 $2$ 的两个单边 Brauer 树，其未修剪代数不导 Morita 等价。
]

#proof[
单边无重数的情形由未修剪代数同构于对偶数代数得到，线性路的情形由它与 $A$ 型 zigzag 代数的同构得到。边数不同的两条线性路，其未修剪代数的中心维数分别为 $e_1 + 1$ 与 $e_2 + 1$，这一不变量排除了导 Morita 等价。
]
