#import "/paper/lib/preamble.typ": *
#let unit-label = "统计学"
#set document(title: "统计学——Statistics", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[统计学]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Statistics]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[37 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 575 个模块的内容，分为 37 节，涵盖 High Dimensional、非参数、Time Series、贝叶斯、渐近、Estimation、Survival、因果、相关性、Sequential、Linear Model、Gaussian Process、Inferential Model、重抽样、稳健、双样本检验，等 40 个方向。各节先给出定义，再给出主要结果。

#remark[规模][High Dimensional 65 个模块；非参数 64 个模块；Time Series 47 个模块；贝叶斯 41 个模块；渐近 40 个模块；Estimation 35 个模块；Survival 29 个模块；因果 24 个模块；相关性 24 个模块；Sequential 21 个模块；Linear Model 15 个模块；Gaussian Process 14 个模块；Inferential Model 12 个模块；重抽样 12 个模块；稳健 12 个模块；双样本检验 12 个模块。]
#pagebreak()
== 渐近统计：随机阶、$U$ 统计量与估计方程

设 $l$ 为指标集上的滤子，$(mu_k)$ 为一族概率测度，$X_k$ 为其上的实值随机变量，$r_k$ 为速率。

#definition[依滤子的随机阶][若对任意 $epsilon > 0$ 存在 $M > 0$，使得沿 $l$ 最终有 $mu_k lr(\{ omega | M abs(r_k) < abs(X_k omega) \}) < epsilon$，则记 $X = O_P(r)$；若对任意 $delta > 0$ 该概率趋于 $0$，则记 $X = o_P(r)$。]

这些阶对数乘、加法、乘积以及最终的几乎处处控制封闭，$o_P(r)$ 蕴含 $O_P(r)$，并有刻画 $Omega_P(r)$、$omega_P(r)$ 与 $Theta_P(r)$ 的相应下界、单调性与等价形式。确定性关系 $f = o(r)$ 可嵌入为常随机变量，Markov 不等式把积分控制转为 $O_P$。一族事件 $E_k$ 称为以高概率成立，若 $mu_k(E_k) -> 1$；这一性质对滤子单调并对有限交封闭。依分布收敛蕴含范数的随机有界性；若 $Z$ 几乎必然非零，则 $abs(W_k)$ 以正概率一致远离零。在可分实赋范空间中，$U_k$ 依分布收敛于 $Z$ 而 $V_k = o_P(1)$ 时，$U_k + V_k$ 与 $U_k - V_k$ 均依分布收敛于 $Z$。若 $a_k -> +infinity$，$a_k (X_k - x_0)$ 依分布收敛于 $Y$，且 $phi$ 在 $x_0$ 处 Fréchet 可微，则 $a_k (phi(X_k) - phi(x_0))$ 依分布收敛于 $phi'(x_0) Y$。

设 $h$ 为 $m$ 元实核。完全有序 $U$ 统计量对全部 $m$ 元单射嵌入取 $h(x compose e)$ 的平均；递增元组版本 $U_(n, m)(h; x) = binom(n, m)^(-1) sum_e h(x compose e)$ 只对严格递增嵌入求和，核对称时二者相同。

#theorem[$U$ 统计量的集中、投影与极限][设样本独立同分布。若 $h$ 取值于 $[a, b]$，则中心化 $U$ 统计量满足 McDiarmid 型指数尾界，指数阶为 $n eta^2 / (m^2 (b - a)^2)$。若 $h$ 对称且平方可积，记 $theta = E h$，$g_1$ 为固定一个坐标的条件期望减去 $theta$，一阶 Hájek 投影为 $hat(U)_n = m / n sum_i g_1(x_i)$，则余项的均方为 $O(n^(-2))$，且 $sqrt(n)(U_n - theta)$ 依分布收敛于均值为零、方差为 $m^2 "Var"(g_1)$ 的正态分布。若 $h$ 可积，则 $U_n -> theta$ 依概率；有界或四次可积时几乎处处成立，在 $L^1$ 条件下借助倒向鞅表示亦得几乎处处收敛。]

#proof[有界差分给出单坐标振动的上界 $m (b - a) / n$，代入 McDiarmid 不等式即得尾界。投影正交分解后余项均方为 $O(n^(-2))$，主项是独立同分布和，由中心极限定理给出极限。]

凸解耦不等式把耦合和的凸函数期望控制在解耦和的常数倍之下，由此得到指数矩与累积量生成函数界。删一刀切法伪值的平均恰为 $U_n$，其平方偏差的样本平均依概率收敛。稀疏方差界 $n^(2 m - 1) V$ 与四阶中心矩界 $O(m^6 / n^2)$ 给出 $U_(n, m)$ 的集中不等式。

#theorem[扰动零点定理][设 $E$ 为 Banach 空间，$f(x_0) = 0$，$J_0 = f'(x_0)$ 为连续线性同构。若在闭球 $overline(B)(x_0, r)$ 上 $norm(J_0^(-1)) norm(f'(x) - J_0)$ 与 $norm(J_0^(-1)) norm(delta f'(x))$ 均不超过 $1 / 4$，且 $norm(J_0^(-1) delta f(x_0)) <= r / 2$，则扰动 Newton 算子 $T(x) = x - J_0^(-1)(f(x) + delta f(x))$ 是该闭球上的 $1 / 2$-压缩自映射，因而 $f + delta f$ 在其中有唯一零点，且该零点与 $x_0$ 的偏差满足一阶线性化界。]

#proof[导数估计给出 $T$ 的 Lipschitz 常数不超过 $1 / 2$ 与闭球的不变性，其不动点恰为 $f + delta f$ 的零点；线性化界由中值定理展开得到。内点条件不可省：根落在边界或导数退化时结论失效。]

#theorem[极值估计量与估计方程的渐近理论][设 $Theta$ 为紧度量空间。若极限准则 $Q_0$ 连续且在 $theta_0$ 处严格唯一极大，随机准则 $Q_k$ 依概率一致收敛于 $Q_0$，则任何 $o_P(1)$-近似极大点依概率收敛于 $theta_0$；若 $Q_k$ 构成 Lipschitz 或 Hölder 随机等度连续族，则逐点依概率收敛已足以推出上述一致收敛；若 $Q_k$ 几乎处处一致收敛，则近似极大点几乎处处收敛。若估计方程的极限映射在 $theta_0$ 处有可识别零点且随机方程一致逼近，则近似零点同样相合；若该映射在 $theta_0$ 处 Fréchet 可微且导数 $V$ 为同构，则有 Bahadur 线性表示，极限协方差为 $V^(-1) S V^(-1)$。]

#proof[紧性使 $theta_0$ 成为分离的极大点，逐点收敛加随机等度连续性由有限网推出上确界收敛；一致收敛与分离性结合即得相合性。]

二阶可微的欧氏极值估计量满足根号 $n$ 的 Bahadur 表示，共享同一极限 Hessian 的两个序列相减即得自助法差分展开。期望平方距离的极大点给出集合型强相合性；嵌入 Hilbert 空间时，其集合恰为外在均值的远点投影集之逆像。

#theorem[Wilks 型卡方极限][对有限列联表，独立同分布样本取自正乘积分布时，$2 n I(hat(p)_n)$ 依分布收敛于自由度 $(abs(alpha) - 1)(abs(beta) - 1)$ 的卡方分布；一维经验似然的对数似然比统计量在中心极限定理与二阶矩的弱大数定律下依分布收敛于 $chi_1^2$；两样本 Salicrú 散度统计量 $frac(2 N_1 N_2, N_1 + N_2) v d(theta_1, theta_2)$ 在标准化差渐近正态时亦收敛于 $chi_1^2$。]

#proof[列联表情形把统计量按交互子空间上的白化正交投影分解；经验似然与散度统计量的余项由二阶 Taylor 展开控制，主项即自归一化平方 $t$ 统计量。相应的接受域给出渐近水平 $alpha$ 的检验，其对偶即渐近覆盖率为 $1 - alpha$ 的置信域。]

局部渐近正态性假设对数似然比有展开 $Lambda_k(h) = lr(chevron.l h, Delta_k chevron.r) - 1 / 2 lr(chevron.l h, I_0 h chevron.r) + o_P(1)$。它推出基准测度与局部扰动测度相互相邻、中心得分在局部备择下平移以及局部正则估计量的极限分布。一维时，水平 $alpha$ 的检验在局部备择 $h$ 下的极限功效不超过 $1 - Phi(z_alpha - h sqrt(I_0))$，Pitman 斜率不超过 $sqrt(I_0)$，绝对 Pitman 效率不超过 $1$。Pearson 型列联二次型对零和扰动非负，并给出互信息在乘积分布附近的三次范数二次逼近。经验特征函数在有限网格上的协方差矩阵是 Hermite 半正定的，加权矩估计的三明治协方差在最优权重下退化为信息矩阵之逆并在 Loewner 序下最小，离散网格信息量不超过 Fisher 信息，故非高斯时协方差矩阵的 Cramér–Rao 型支配是严格的。

== 渐近相邻性、Hájek–Le Cam 卷积定理与鞅型局部渐近正态性

设 $(Omega_i, cal(F)_i, P_i)$ 与 $Q_i$ 是同一可测空间上沿滤子 $l$ 变化的两族测度。称 $Q$ 相对于 $P$ #emph[相邻]，若对任何可测事件族 $A_i$，只要 $P_i(A_i) -> 0$，便有 $Q_i(A_i) -> 0$；若两个方向同时成立，则称两族测度#emph[相互相邻]。这一关系是自反的、传递的，并在限制滤子、取严格单调子列以及测度的最终等同之下保持。对有限测度族，相邻性可等价地用实值质量刻画，并可由线性控制 $Q_i(A) <= c P_i(A) + b_i$ 或一致偏差 $abs(Q_i(A) - P_i(A)) <= b_i$（其中 $b_i -> 0$）推出。相邻性把依概率收敛与依测度收敛从一族测度传递到另一族，并在 Polish 空间上把分布族的胎紧性一并传递。

#definition[速率 $d$ 下的远距相邻][设 $d_i > 0$。称 $Q$ 相对于 $P$ 以速率 $d$ #emph[远距相邻]，若对任何取值于 $[0,1]$ 的可测检验函数族 $phi_i$，只要 $integral phi_i dif P_i = o(d_i)$，就有 $integral phi_i dif Q_i -> 0$。]

当 $P_i$ 有限而 $Q_i$ 为概率测度时，速率恒为 $1$ 的远距相邻性与经典相邻性等价；远距相邻性关于速率单调，并可由重标度的逆 Radon–Nikodym 导数 $d_i frac(dif P_i, dif Q_i)^(-1)$ 在 $Q_i$ 下的尾概率一致小来判定。其相应的序列版本即 Kleijn 型第一引理。

#theorem[Le Cam 第一引理][设 $P_i$ 为概率测度，$L_i = frac(dif Q_i, dif P_i)$ 在 $P_i$ 下依分布收敛于非负可积随机变量 $L$。则 $integral L <= 1$，且 $Q$ 相对于 $P$ 相邻当且仅当 $integral L = 1$。若 $Lambda_i$ 依分布收敛于方差为 $v$、均值为 $-v\/2$ 的正态分布，且 $exp(Lambda_i)$ 一致地逼近 $L_i$，则 $P$ 与 $Q$ 相互相邻。]

#proof[由依分布收敛与 Fatou 引理得到 $integral L <= 1$；奇异部分的质量趋于零当且仅当 $integral L = 1$，而这一条件又等价于相邻性。高斯情形下指数倾斜的期望恰为 $1$，故两个方向同时成立。]

#theorem[Le Cam 第三引理][若 $(X_i, L_i)$ 在 $P_i$ 下联合依分布收敛于 $(X, L)$，则 $X_i$ 在 $Q_i$ 下依分布收敛于按密度 $L$ 倾斜的极限分布。特别地，若 $(X_i, Lambda_i)$ 的极限为联合正态，且 $Lambda$ 与 $X$ 的协方差为 $tau$，则 $X_i$ 在 $Q_i$ 下的极限为均值平移 $tau$ 的正态分布；对线性二次型展开的对数似然比，此平移为 $I_0 h$。]

#proof[对有界连续函数用 Radon–Nikodym 导数作变量替换，再由联合收敛取极限；高斯情形下指数倾斜使均值平移而协方差不变。]

现设实验在参数 $theta_0$ 处是序列局部渐近正态的，Fisher 信息矩阵 $I_0$ 正定，$Delta_i$ 为得分向量，$psi$ 在 $theta_0$ 处可微、导数为 $J$。记最优影响分量为 $S_i^* = J I_0^(-1) Delta_i$，并定义残差 $U_i = r_i (T_i - psi(theta_0)) - S_i^*$，其中 $r_i -> infinity$。

#theorem[Hájek–Le Cam 卷积定理][若估计量序列 $T_i$ 局部正则，则存在 $bb(R)^k$ 上的概率测度 $nu$，使得 $r_i (T_i - psi(theta_0))$ 的极限分布为 $M = "N"(0, S) * nu$，其中 $S = J I_0^(-1) J^top$。若 $M$ 具有有限二阶矩，则 $nu$ 亦然，且 $op("Cov")(M) = S + op("Cov")(nu)$，从而 $op("Cov")(M) >= S$。]

#proof[残差序列的胎紧性由边际收敛得到；高斯卷积的左消去性给出 $nu$ 的唯一性，再对特征函数作指数倾斜的解析延拓即得分解。二阶矩的分解由卷积的独立性直接计算。]

效率由残差退化刻画：$M = "N"(0,S)$ 当且仅当 $nu$ 是 $0$ 处的点质量，等价地 $r_i(T_i - psi(theta_0)) - S_i^* -> 0$ 依概率成立。定理的证明依赖鞅方法。设 $xi_(n j)$ 是平方可积鞅差阵列，满足条件 Lindeberg 条件，则行内最大增量依概率趋于零，可选二次变差与可预测二次变差依概率等价（Lenglart 定理）。在对数似然比因子作二次平均展开的条件下，Hallin–van den Akker–Werker 的鞅二次展开给出：行和的对数似然比与二次型之间相差一个依概率趋于零的项，其可预测协方差矩阵给出信息矩阵。

#proposition[碗形损失与 Anderson 不等式][设 $W$ 非负且每个非负下水平集为闭凸的对称集。若 $mu$ 是有限维实内积空间上的中心化高斯测度，则对任何平移 $x$ 有 $integral W dif mu <= integral W(x - h) dif mu(h)$。]

#theorem[Le Cam–Hájek 局部渐近极小极大定理][在上述 LAN 实验中，对任何可测估计量序列 $T_i$ 与碗形损失 $W$，局部渐近极小极大风险不小于 $integral W dif "N"(0, I_0^(-1))$。取 $W(z) = norm(z)^2$ 得二次损失下的迹下界 $op("tr")(I_0^(-1))$。]

#proof[以协方差为 $tau^2 I$ 的高斯先验作倾斜，并用 Lipschitz 阶梯函数逼近截断损失；Anderson 不等式与坐标立方体的有限分割把先验风险化为有限个局部风险，再令 $tau$ 与分割精细度趋于极限。先验风险的选取由下半连续性保证。]

上述界是可达到的：一维正态位置模型 $X_n tilde "N"(theta, (n+1)^(-1))$ 中恒等估计量满足 LAN 条件并达到信息下界。

== Wald、Rao 与 Wilks 统计量的渐近等价

设 $I_0$ 为有限指标集，其基数记为 $p$，参数空间为 $bb(R)^(I_0)$，赋标准欧氏内积。对实矩阵 $A$ 与向量 $x$ 记 $Q_A(x) = chevron.l x, A x chevron.r$；当 $S$ 对称正定时，称 $q_S(x) = chevron.l x, S^(-1) x chevron.r$ 为 $S$ 相应的 Mahalanobis 二次型。若 $S^(1/2)$ 为 $S$ 的正定平方根，则 $S^(-1/2)$ 对称正定，并有白化表示
$ q_S(x) = norm(S^(-1/2) x)^2 . $
因此 $q_S$ 处处非负，且仅在 $x = 0$ 处取零值。

#definition[经典二次型统计量][
设 $theta_0$ 为零假设下的参数值，$hat(theta)$ 为估计量，$hat(I)$ 为信息矩阵的估计，$Delta$ 为得分向量，$ell$ 为对数似然函数，$r > 0$ 为局部化速率。分别称
$ W = chevron.l r (hat(theta) - theta_0), hat(I) r (hat(theta) - theta_0) chevron.r , $
$ R = chevron.l Delta, hat(I)^(-1) Delta chevron.r , $
$ L = 2 (ell(hat(theta)) - ell(theta_0)) $
为 Wald 统计量、Rao 得分统计量与 Wilks 似然比统计量。
]

#theorem[高斯 Mahalanobis 型的精确卡方分布][
设 $S$ 对称正定，$X$ 服从均值为 $m$、协方差为 $S$ 的多元高斯分布。则 $q_S(X)$ 服从自由度为 $p$、非中心参数为 $q_S(m)$ 的非中心卡方分布；特别地，当 $m = 0$ 时，$q_S(X)$ 服从自由度为 $p$ 的中心卡方分布。
]
#proof[映射 $x mapsto S^(-1/2) x$ 把该高斯分布推前为均值 $S^(-1/2) m$、协方差为单位阵的高斯分布，于是 $q_S(X)$ 是 $p$ 个独立高斯分量平方之和，其非中心参数为 $norm(S^(-1/2) m)^2 = q_S(m)$。]

以下设 $(P_i)$ 为一列概率测度，下标 $i$ 沿一条趋于无穷的指标列取值；依分布收敛记作 $arrow.r.squiggly$，依概率收敛记作 $arrow.r^(P)$。有限维矩阵的逐元素依概率收敛与按元素范数的依概率收敛互相等价，并且逐元素收敛满足连续映射定理；依概率收敛到零的量对加法封闭，差值收敛的传递性也成立。

#lemma[二次型的随机矩阵扰动][
若 $X_i arrow.r.squiggly Z$，且矩阵列 $A_i$ 逐元素依概率收敛于 $A_0$，则
$ chevron.l X_i, A_i X_i chevron.r - chevron.l X_i, A_0 X_i chevron.r arrow.r^(P) 0 . $
]
#proof[差值等于 $chevron.l X_i, (A_i - A_0) X_i chevron.r$。依分布收敛保证 $norm(X_i)$ 依概率有界，再对二次型应用逐元素收敛的连续映射即得。]

#theorem[三类统计量的渐近等价][
设 $Delta_i arrow.r.squiggly Z$；信息矩阵估计 $hat(I)_i$ 逐元素依概率收敛于对称正定矩阵 $I_0$；有效 Bahadur 展开 $r_i (hat(theta)_i - theta_0) - I_0^(-1) Delta_i arrow.r^(P) 0$ 成立；并设对数似然具有二次展开。则 $W_i$、$R_i$ 与 $L_i$ 均与先知得分二次型 $chevron.l Delta_i, I_0^(-1) Delta_i chevron.r$ 相差依概率趋于零的量，因而三者两两之差均依概率趋于零。
]
#proof[连续映射定理给出 $hat(I)_i^(-1) arrow.r^(P) I_0^(-1)$，结合上一引理即得 $R_i$ 的结论。将 Bahadur 展开代入 $W_i$ 并使用 $hat(I)_i arrow.r^(P) I_0$ 得 $W_i$ 的结论；二次展开把 $L_i$ 写成关于 $r_i (hat(theta)_i - theta_0)$ 的二次型，再代入同一展开即可。]

#theorem[Pitman 局部备择下的极限分布][
若进一步 $Delta_i arrow.r.squiggly N(I_0 h, I_0)$，则 $W_i$、$R_i$ 与 $L_i$ 均依分布收敛于自由度为 $p$、非中心参数为 $chevron.l h, I_0 h chevron.r$ 的非中心卡方分布。特别地，在零假设 $h = 0$ 下，三者均依分布收敛于自由度为 $p$ 的中心卡方分布。
]
#proof[先知二次型正是 $q_(I_0)(Delta_i)$，由精确卡方分布定理及非中心卡方族的极限稳定性得到它的极限；再用渐近等价性，并把极限变量替换为具有相同分布的随机变量。]

最后考虑光滑的复合约束。设 $psi : bb(R)^(I_0) -> bb(R)^(K_0)$ 在 $theta_0$ 处 Fréchet 可微，导数为 $J$，记 $V_psi = J I_0^(-1) J^T$。相应的复合约束 Wald 统计量为
$ W_psi = chevron.l r (psi(hat(theta)) - psi(theta_0)), hat(V)^(-1) r (psi(hat(theta)) - psi(theta_0)) chevron.r , $
其中 $hat(V)$ 是 $V_psi$ 的相合估计。

#theorem[复合约束 Wald 统计量的极限][
设 $V_psi$ 非奇异，$hat(V)_i$ 逐元素依概率收敛于 $V_psi$，且 $Delta_i arrow.r.squiggly N(I_0 h, I_0)$。则 $W_psi$ 依分布收敛于自由度为 $|K_0|$ 的非中心卡方分布，其非中心参数是 $J h$ 关于 $V_psi$ 的 Mahalanobis 二次型；当 $h = 0$ 时该极限是自由度为 $|K_0|$ 的中心卡方分布。
]
#proof[由 $psi$ 在 $theta_0$ 处的可微性，$psi(hat(theta)_i) - psi(theta_0)$ 与 $J (hat(theta)_i - theta_0)$ 相差高阶小量。代入 Bahadur 展开与 $Delta_i$ 的极限分布，并对二次型应用随机矩阵扰动引理即可。]

== 贝叶斯后验：适定性、稳定性与高斯共轭

设 $Theta$ 为可测参数空间，$psi_0$ 为其上的参考测度，一般取为概率先验。给定前因子 $A$ 与势函数 $Phi$，广义 Gibbs 后验用未归一化的似然 $A(theta) exp(-Phi(theta))$ 对先验加权。

#definition[广义 Gibbs 后验][
  配分函数与后验密度分别为
  $ Z_(psi_0)(A, Phi) = integral_Theta A(theta) exp(-Phi(theta)) dif psi_0(theta), quad f_(A, Phi)(theta) = Z_(psi_0)(A, Phi)^(-1) A(theta) exp(-Phi(theta)) $
  后验测度 $mu_(A, Phi)$ 是以 $f_(A, Phi)$ 为密度、相对于 $psi_0$ 的测度。
]

高斯失配的反问题都落在这一框架内：取 $Phi(theta) = norm(y - G(theta))^2 / (2 sigma^2)$，或取 $Phi(theta) = 1/2 lr(chevron.l y - G(theta), Gamma^(-1) (y - G(theta)) chevron.r)$，其中 $Gamma$ 为正定噪声协方差，各向同性时二者一致。

#theorem[适定性与 Hellinger 稳定性][
  若 $psi_0$ 为概率测度，$A > 0$ 几乎处处且似然可积，则 $Z_(psi_0)(A, Phi) > 0$ 且 $mu_(A, Phi)$ 为概率测度；势函数加常数不改变后验。若 $Phi$ 与 $hat(Phi)$ 非负可测，则
  $ abs(Z_(psi_0)(A, Phi) - Z_(psi_0)(A, hat(Phi))) <= sqrt(integral A dif psi_0) sqrt(integral A (Phi - hat(Phi))^2 dif psi_0) $
  且两个后验的平方 Hellinger 距离被同一 $A$-加权 $L^2(psi_0)$ 误差控制。
]

后验推过 Markov 核不增大平方 Hellinger 距离；对范数有界于 $M$ 的 Banach 值观测量，两个后验期望之差不超过 $2 M$ 倍 Hellinger 距离。各向同性 Student-$t$ 势关于前向预测全局 Lipschitz，常数为 $(alpha + d/2) / sqrt(2 beta)$，故前向模型的 $L^2$ 近似误差直接给出后验的线性稳定性。尺度重整后的后验在局部二次展开下依 $L^1$ 收敛于非退化高斯分布。

#theorem[高斯模型的共轭更新][
  设 $X tilde.eq product.co_i cal(N)(mu_0(i), v_0(i))$ 与 $N tilde.eq product.co_i cal(N)(0, v_N(i))$ 独立，$Z = X + N$。则 $X$ 给定 $Z = z$ 的正则条件分布仍为乘积高斯，其第 $i$ 个坐标的均值为 $mu_0(i) + v_0(i) / (v_0(i) + v_N(i)) (z_i - mu_0(i))$，方差为 $v_0(i) v_N(i) / (v_0(i) + v_N(i))$。
]

层次模型同样共轭：正态–逆 Wishart 先验下协方差的边缘仍为逆 Wishart，均值给定协方差的条件律为 $cal(N)(mu_0, tau^(-1) S)$，族在可逆仿射变换与坐标置换下等变；把逆 Gamma 尺度混合掉则得到多元 Student-$t$ 分布及其精确边缘化公式。

#theorem[条件期望的均方最优性][
  设 $(Omega, mu)$ 为有限测度空间，$E$ 为实 Hilbert 空间，$X in L^2(mu; E)$，$m$ 为子 $sigma$-代数。则残差 $X - mu[X | m]$ 与每个 $m$-可测的 $Z in L^2(mu; E)$ 正交，因而
  $ integral norm(X - Z)^2 dif mu = integral norm(X - mu[X | m])^2 dif mu + integral norm(mu[X | m] - Z)^2 dif mu $
  特别地，$mu[X | m]$ 是均方误差的极小元，且在几乎处处意义下唯一。
]

按坐标平均后，最小均方误差与贝叶斯重叠互补；条件于更细的 $sigma$-代数不增加最小均方误差，对观测量作可测后处理亦然。对角高斯模型中它化为后验方差的平均 $1/d sum_i v_0(i) v_N(i) / (v_0(i) + v_N(i))$。错配的高斯信道里，边缘密度的对数导数由后验均值给出。

#theorem[Doob 后验相合性][
  设 $Theta$ 为标准 Borel 空间，$cal(X)$ 为可数生成的观测空间，$R : Theta arrow.r.squiggly cal(X)$ 为单射 Markov 核。则对任意先验 $Q$、$Q$-几乎处处的 $theta$ 与独立同分布样本 $x_1, dots, x_n$，后验期望 $Q[f(theta) | x_1, dots, x_n]$ 几乎必然收敛于 $f(theta)$；对平方可积的 $f$ 亦在 $L^1$ 与 $L^2$ 中收敛。
]

可信集与频率覆盖的关系由同一套分解给出：水平 $1 - a$ 的可信集在先验质量为正的参数处以至少 $1 - a$ 除以该先验质量的概率覆盖该参数；有限样本空间上，Le Cam 型 Hellinger 检验给出非渐近的后验收缩。

高斯过程一侧，设 $K$ 为协方差核，$K_z$ 为样本 $z_1, dots, z_n$ 的 Gram 矩阵，$k_z(x)_i = K(z_i, x)$。正则化后验均值与方差为 $mu_n(x) = k_z(x)^top (K_z + lambda I)^(-1) y$ 与 $sigma_n^2(x) = K(x, x) - k_z(x)^top (K_z + lambda I)^(-1) k_z(x)$。无噪声时，先对设计点条件化再纳入新点，与一次性条件化给出同一后验，其协方差按秩一修正更新；信息增益 $1/2 log det(I + lambda^(-1) K_z)$ 非负且可望远镜求和，自归一化过程在条件次高斯噪声下构成指数超鞅，从而给出时间一致的置信界。岭回归的精度矩阵 $X^top X + op("diag")(psi)$ 在 $psi_i > 0$ 时正定，简单克里金与普通克里金则是常数趋势下广义最小二乘的特例。

采集函数方面，对 $Z tilde.eq cal(N)(m, s^2)$，记 $Phi$、$phi$ 为标准正态的分布函数与密度，标准化改进为 $zeta = (y^* - m) / s$，则期望改进为 $"EI" = (y^* - m) Phi(zeta) + s phi(zeta)$，其方差为 $"EI" (y^* - m - "EI") + s^2 Phi(zeta)$；二者分别是 $max(y^* - Z, 0)$ 的期望与方差，在 $s > 0$ 时严格为正且至多为 $s^2$。

#theorem[固定先验期望改进的收敛率][
  在 $bb(R)^d$（$d >= 1$）中具有非空内部的紧域上，取各向异性 Matérn-$frac(5, 2)$ 核与固定先验均值，只要目标函数属于相应的再生核 Hilbert 空间，则期望改进序列的累积遗憾以 $O(n^(-1/d))$ 的速率收敛。
]

其余模型给出各自的最优性刻画：有限类高斯朴素贝叶斯的判别式最大化与错误率互补，二项混淆率的极大似然估计，非参数混合的广义极大似然估计集及其拟合密度的唯一性，Gamma–Laplace 尺度混合的 Lomax 边缘化与迭代重加权 $ell_1$ 序列的单调下降，以及加权二次、熵与 LINEX 损失下 Bayes 估计的显式解与唯一性。

== 高斯平滑信道、倾斜后验与贝叶斯问题的适定性

设 $P_0$ 为 $bb(R)$ 上的 Borel 概率测度。把它送入方差为 $tau$ 的加性高斯噪声信道，观测的边缘分布具有密度 $q_tau$；同一信道在信噪比参数 $t = tau^(-1)$ 下又可写成对 $P_0$ 作二次倾斜所得的后验。两种描述之间的对偶是本节的主线。

#definition[平滑边缘密度、负熵与倾斜信道][
  对 $tau > 0$，令 $phi_tau(u) = (2 pi tau)^(-1/2) op("exp")(-u^2 / (2 tau))$，并定义
  $ q_tau(y) = integral_(bb(R)) phi_tau(y - x) dif P_0(x), quad E_(P_0)(tau) = integral_(bb(R)) q_tau(y) op("log") q_tau(y) dif y, quad J_(P_0)(tau) = integral_(bb(R)) (q_tau'(y))^2 / q_tau(y) dif y. $
  对 $t > 0$ 与 $b in bb(R)$，定义配分函数 $cal(Z)_(P_0)(t, b) = integral exp(b x - t x^2 / 2) dif P_0(x)$、倾斜后验 $dif Q_(P_0)(x; t, b) = cal(Z)_(P_0)(t, b)^(-1) exp(b x - t x^2 / 2) dif P_0(x)$ 及其均值 $f_(P_0)(t, b) = cal(Z)_(P_0)(t, b)^(-1) integral x exp(b x - t x^2 / 2) dif P_0(x)$，再令
  $ Psi_(P_0)(t) = integral cal(Z)_(P_0)(t, sqrt(t) xi) op("log") cal(Z)_(P_0)(t, sqrt(t) xi) dif cal(N)(0,1)(xi), quad Lambda_(P_0)(t) = integral cal(Z)_(P_0)(t, sqrt(t) xi) f_(P_0)(t, sqrt(t) xi)^2 dif cal(N)(0,1)(xi). $
]

对任意概率测度 $P_0$ 与 $tau > 0$，$q_tau$ 处处严格为正且积分为 $1$；无需任何矩假设，得分被核积分逐点控制，$y mapsto (q_tau'(y))^2 / q_tau(y)$ 属于 $"L"^1(bb(R))$。若二阶矩有限，则 $integral y^2 q_tau(y) dif y = integral x^2 dif P_0(x) + tau$，且在每个区间 $tau in [tau_1, tau_2]$ 上有一致的高斯下界与 $abs(op("log") q_tau(y) + 1) <= C (1 + y^2)$ 型的上界。$q_tau$ 关于 $tau$ 满足热方程 $partial_tau q_tau = 1/2 frac(partial^2 q_tau, partial y^2)$。倾斜一侧同样不需要矩假设：$x^k op("exp")(b x - t x^2 / 2)$ 对一切 $k$ 可积，$cal(Z)_(P_0)(t, b) > 0$，故 $Q_(P_0)(dot.c; t, b)$ 是概率测度。

#theorem[De Bruijn 恒等式][若 $P_0$ 的二阶矩有限，则对每个 $tau > 0$ 有 $E_(P_0)'(tau) = -1/2 J_(P_0)(tau)$。]
#proof[对 $tau$ 求导并代入热方程，再作两次分部积分；一致的二次增长界与二阶矩恒等式保证各项可积且边界项消失。]

#theorem[平滑—倾斜对偶与 Tweedie 公式][对任意概率测度 $P_0$、$tau > 0$ 与 $y in bb(R)$，
  $ q_tau(y) = phi_tau(y) cal(Z)_(P_0)(tau^(-1), y / tau), quad q_tau'(y) / q_tau(y) = (f_(P_0)(tau^(-1), y / tau) - y) / tau. $
  若二阶矩有限，则
  $ J_(P_0)(tau) = (Lambda_(P_0)(tau^(-1)) - integral x^2 dif P_0(x) + tau) / tau^2, $
  并且对 $t > 0$ 有 $Psi_(P_0)'(t) = 1/2 Lambda_(P_0)(t)$；此外 $Psi_(P_0)(t) >= 0$ 对一切 $t >= 0$ 成立。]
#proof[把 $phi_tau(y - x)$ 改写为 $phi_tau(y) op("exp")(x y / tau - x^2 / (2 tau))$ 即得分解；对 $y$ 求导并用 $f_(P_0)$ 的定义给出得分公式。将其代入 Fisher 信息，再利用高斯平均下的归一化恒等式 $integral cal(Z)_(P_0)(t, sqrt(t) xi) dif cal(N)(0,1)(xi) = 1$ 与自由能表示，即得 Fisher–重叠恒等式；对后者关于 $t$ 求导得到最后一式。]

对中心高斯先验 $P_0 = cal(N)(0, v)$，上述量都有闭式：$cal(Z)(t, b) = (1 + v t)^(-1/2) op("exp")(v b^2 / (2 (1 + v t)))$，倾斜后验为 $cal(N)(v b / (1 + v t), v / (1 + v t))$，$Lambda(t) = v^2 t / (1 + v t)$，$Psi(t) = (v t - op("log")(1 + v t)) / 2$，其右导数满足 $Psi'(t) = Lambda(t) / 2$。对一般的次高斯先验，$Lambda_(P_0)$ 在 $t = 0$ 处有右导数，并具有 $O(t^(3/2))$ 量级的定量小信噪比余项。

同一框架的有限维线性高斯版本是泛克里金。给定协方差矩阵 $Psi$（可加 nugget 正则项）、设计矩阵 $F$ 与观测 $y$，广义最小二乘趋势估计为 $hat(beta) = (F^T Psi^(-1) F)^(-1) F^T Psi^(-1) y$，对偶权重为 $hat(alpha) = Psi^(-1)(y - F hat(beta))$；对趋势向量 $f$ 与协方差向量 $psi$，最佳线性无偏预测的均值为 $hat(beta)^T f + hat(alpha)^T psi$，其方差由 $sigma^2 (psi_0 - psi^T Psi^(-1) psi + g^T (F^T Psi^(-1) F)^(-1) g)$ 给出，其中 $g = f - F^T Psi^(-1) psi$；把残差二次型代入似然即得剖面与集中对数似然目标。

#theorem[序贯后验的收敛与可识别性][设 $(Omega, cal(F), P)$ 为带离散时间滤流的概率空间，$A$ 为可测事件，$p_n$ 为条件概率 $P(A | cal(F)_n)$ 的一个版本。则 $(p_n)$ 是有界鞅，且 $p_n$ 几乎处处收敛于 $P(1_A | union.big_(n in bb(N)) cal(F)_n)$。若存在关于 $union.big_(n in bb(N)) cal(F)_n)$ 可测的 $g$ 使 $1_A = g$ 几乎处处成立，则 $p_n -> 1_A$ 几乎处处，并且对任意 $beta > 0$，停时 $tau_beta = op("inf") lr(\{ n >= 1 | op("min")(p_n, 1 - p_n) <= beta \})$ 几乎处处有限。]
#proof[有界鞅收敛定理给出第一部分；后一结论由条件期望的投影性质得到。条件独立同分布观测下，强大数定律给出分离的可观测量，从而验证可识别性。]

在两个条件独立同分布律的混合下，后验概率有显式的似然乘积公式，并满足一步贝叶斯递推。

在有限维欧氏空间中，设 $u^*$ 为目标随机向量，$(bar(u), bar(Sigma))$ 为预测子。称矩阵对 $(R, N)$ 为 $bar(Sigma)$ 的正交规范值域—零空间基，若 $R^T R = 1$、$N^T N = 1$、$R^T N = 0$ 且 $R R^T + N N^T = 1$；每个正半定矩阵都由谱分解得到这样的基。若对每个这样的基，$R^T (bar(u) - u^*)$ 服从协方差为 $R^T bar(Sigma) R$ 的中心高斯分布，且 $N^T (bar(u) - u^*) = 0$ 几乎处处成立，则称该预测子强校准。

#theorem[强校准的刻画与稳定性][设 $bar(Sigma)$ 正半定。$(bar(u), bar(Sigma))$ 强校准当且仅当 $bar(u) - u^*$ 服从协方差为 $bar(Sigma)$ 的中心高斯分布，且条件只需对任一固定的基验证。$bar(Sigma)$ 正定时，这等价于 $bar(Sigma)^(-1/2) (bar(u) - u^*)$ 服从标准多元正态分布。强校准关于 $u^*$ 与 $bar(u)$ 对称，并在仿射推前以及叠加独立中心高斯残差下保持；沿任一满足 $chevron.l w, bar(Sigma) w chevron.r > 0$ 的方向，标准化得分服从标准正态分布，其正态分布函数值在 $[0,1]$ 上均匀分布。]

二维的例子表明，奇异正半定协方差下强校准可以成立，而正定协方差下也可能失败。

#theorem[Stuart 适定性][设 $Z$、$Y$ 为赋范空间，$Phi : Z -> Y -> bb(R)$ 满足下界 $M - alpha norm(z)^2 <= Phi(z, y)$（当 $norm(y) < R$）、局部上界以及局部 Lipschitz 与连续性条件，$mu_0$ 为 $Z$ 上的概率先验，并存在 $c > 0$ 使 $integral op("exp")(c norm(z)^2) dif mu_0(z) < infinity$。则对每个 $y$，配分函数 $integral op("exp")(-Phi(z, y)) dif mu_0(z)$ 有限且严格为正，相应的 Gibbs 后验（其密度正比于 $op("exp")(-Phi(z, y))$）是概率测度；并且对每个 $r > 0$ 存在 $C > 0$，使当 $norm(y) < r$ 且 $norm(y') < r$ 时，海林格距离满足 $H(mu^y, mu^(y')) <= C norm(y - y')$。]
#proof[下界给出似然的二次指数控制，指数可积性给出配分函数的有限性；局部上界与 Lipschitz 条件给出它在有界数据球上的一致正下界以及后验对数据的局部 Lipschitz 性，再结合测度改变的标准估计得到稳定性。]

在第二可数的实 Banach 空间上，高斯先验与乘积高斯先验都满足上述指数可积性，故结论适用。二次失配势 $Phi(z, y) = (y - z)^2 / 2$ 在标准正态先验下满足全部条件；而 $Phi(z, y) = -2 abs(z)$ 虽满足正则条件，在标准拉普拉斯先验下似然却不可积，说明指数可积性不可省。

== 贝叶斯线性统计与奇异学习理论

设 $H$ 为实内积空间，并取定范数为 $1$ 的元素 $u in H$，它代表常数 $1$；随机量则用 $H$ 中的元素表示。预报、中心化与协方差都由内积给出。

#definition[预报、中心化与协方差][对 $x in H$，其贝叶斯线性预报为 $E(x) = chevron.l x, u chevron.r$，中心化为 $tilde(x) = x - E(x) u$。对指标族 $X = (X_i)_(i in iota)$ 与 $Y = (Y_j)_(j in kappa)$，互协方差矩阵的 $(i, j)$ 元定义为 $chevron.l tilde(X)_i, tilde(Y)_j chevron.r$；取 $Y = X$ 即得方差矩阵。]

这一框架与通常的概率论相容。设 $(Omega, cal(F), mu)$ 为概率空间，则 $L^2(mu)$ 中的常值函数 $mu(Omega)^(-1/2) 1_Omega$ 的范数为 $1$，可取作参考元素 $u$。

#theorem[$L^2$ 实现][在概率空间上，相对于该参考元素的贝叶斯线性预报等于期望积分 $integral f dif mu$；协方差矩阵的 $(i, j)$ 元等于 $integral (X_i - integral X_i dif mu)(Y_j - integral Y_j dif mu) dif mu$。]
#proof[常值函数在 $L^2(mu)$ 中的范数为 $1$，故内积 $chevron.l f, u chevron.r$ 正是 $integral f dif mu$；把中心化后的元素代入内积并展开即得协方差公式。]

观测到新的量之后，先前的预报应当修正。

#definition[贝叶斯线性调整][设 $Z = (Z_j)_(j in kappa)$ 为观测族，$X = (X_i)_(i in iota)$ 为目标族。调整期望与调整方差分别为
$ E_Z(X) = E(X) u + "Cov"(X, Z) "Var"(Z)^+ tilde(Z), $
$ "Var"_Z(X) = "Var"(X) - "Cov"(X, Z) "Var"(Z)^+ "Cov"(Z, X), $
其中 $M^+$ 表示矩阵 $M$ 的伪逆，各式按坐标解释。]

#theorem[调整的最优性][在所有形如 $c_i u + sum_j M_(i j) Z_j$ 的仿射估计量 $W$ 中，调整期望使 $sum_i norm(X_i - W_i)^2$ 取最小值，并且在保持预报不变且残差与 $Z$ 不相关的估计量中唯一。调整方差作为广义 Schur 补半正定，方差的减少量也半正定。]
#proof[把 $X_i$ 分解为它在由 $u$ 与 $Z_j$ 张成的闭子空间上的正交投影及与之正交的残差，最小二乘解由伪逆给出；方差公式则是这一正交分解的 Pythagoras 恒等式的矩阵形式。]

#proposition[信念分离与充分性][称 $A$ 与 $B$ 关于 $C$ 信念分离，若二者相对于 $C$ 的调整残差不相关。此时 $"Cov"(A, B) = "Cov"(A, C) "Var"(C)^+ "Cov"(C, B)$。若 $C$ 是 $Z$ 的仿射变换，且 $Z$ 与目标族关于 $C$ 信念分离，则对 $Z$ 调整与对 $C$ 调整给出相同的调整期望和调整方差。]

#corollary[子空间投影][设 $V subset H$ 为闭子空间且 $u in V$，$P_V$ 为到 $V$ 的正交投影。逐坐标投影保持先验预报，且对任意满足 $W_i in V$ 的族 $W$ 有
$ sum_i norm(X_i - W_i)^2 = sum_i norm(X_i - P_V X_i)^2 + sum_i norm(P_V X_i - W_i)^2, $
误差的方差矩阵相应地可加分解。若 $Z_j in V$，则先投影再对 $Z$ 调整与直接对 $Z$ 调整一致。]

奇异学习理论关心的则是另一类问题：似然函数在参数空间中可能处处奇异，此时后验的渐近行为由局部学习系数刻画。

#definition[局部渐近等价与局部学习系数][设 $f, g$ 为拓扑空间上的实值函数。称 $f$ 与 $g$ 在 $x_0$ 处局部渐近等价，记作 $f tilde.eq g$，若存在常数 $0 < c <= C$，使在 $x_0$ 的某邻域上 $c g(x) <= f(x) <= C g(x)$。设 $K$ 与非负权函数 $w$ 定义在有限维坐标空间 $iota -> bb(R)$ 上。称 $(lambda, m)$ 是 $K$ 在 $x_0$ 处关于 $w$ 的局部学习系数与重数，若 $0 <= lambda$、$1 <= m$，且存在 $x_0$ 的邻域 $U_0$，使对任意含 $x_0$ 且含于 $U_0$ 的开集 $U$，加权子水平集体积 $integral_(lr(\{ x in U | K(x) < epsilon \})) w(x) dif x$ 在 $epsilon -> 0^+$ 时被 $epsilon^lambda abs(log epsilon)^((m - 1)/2)$ 的两个正常数倍上下控制。权函数恒为 $1$ 时简称局部学习系数与重数。]

局部渐近等价是自反、对称、传递的，并在加法与有限和下保持；$x_0$ 处连续且严格为正的函数与常值函数 $1$ 局部渐近等价。

#theorem[不变性][局部学习系数与重数若存在则唯一。它在 $K$ 与 $w$ 同时换成局部渐近等价的函数时保持不变；特别地，$x_0$ 处连续且严格为正的权函数不改变它们。坐标重标号、平移、导数可逆的 $C^1$ 局部微分同胚以及添加无用坐标，也都不改变局部学习系数与重数。]
#proof[唯一性来自不同指数下 $epsilon^lambda abs(log epsilon)^((m - 1)/2)$ 在 $epsilon -> 0^+$ 时不可比较；不变性则由积分的换元公式以及正权函数在邻域上被两个正常数控制这一事实得到。]

#theorem[正定二次型][设 $Q : iota -> bb(R)$ 连续、二次齐次且正定。则存在常数 $0 < c <= C$，使 $c sum_i z_i^2 <= Q(z) <= C sum_i z_i^2$ 对一切 $z$ 成立，从而 $Q$ 在 $0$ 处与平方和局部渐近等价。任何正定矩阵给出的二次型也具有这一性质。]
#proof[$Q$ 在单位球面上连续且严格为正，故有正的最小值与有限的最大值；由二次齐次性即得所述的双边估计。]

#corollary[正则情形的局部学习系数][平方和 $K(z) = sum_i z_i^2$ 在 $0$ 处的局部学习系数为 $"card"(iota)/2$、重数为 $1$。因此若 $K = Q + R$，其中 $Q$ 连续、二次齐次且正定，$abs(R(z)) = o(norm(z)^2)$，则 $K$ 在 $0$ 处的局部学习系数仍为 $"card"(iota)/2$、重数为 $1$。特别地，若 $F$ 在 $x_0$ 附近非负、$F(x_0) = 0$、$F$ 在 $x_0$ 处二阶连续可微且其 Hessian 二次型正定，则 $F$ 在 $x_0$ 处的局部学习系数为 $"card"(iota)/2$、重数为 $1$。]
#proof[子水平集 $lr(\{ z | K(z) < epsilon \})$ 是半径 $sqrt(epsilon)$ 的球，其体积为常数乘 $epsilon^("card"(iota)/2)$，故重数为 $1$。其余情形由局部渐近等价的不变性与 Taylor 余项估计得到：二阶 Taylor 余项为 $o(norm(z)^2)$，解析情形下甚至被 $M norm(z)^3$ 控制。]

== 结构因果模型、因果图与嵌套马尔可夫模型

因果推断的图论语言以有向混合图为基础。有向混合图 $G = (V, D, B)$ 由有向图 $D$ 与无向简单图 $B$ 组成，双向边表示未观测的共同原因；$D$ 无环时称无环有向混合图，$B = emptyset$ 时即有向无环图。对顶点可定义父集、子集、祖先集与后代集，双向连通关系生成的等价类称为区。删去指向 $S$ 的弧得到 $G_(overline(S))$，删去从 $S$ 出发的弧得到 $G_(underline(S))$，二者都保持无环性。压缩内部顶点全在保留集之外的路径得到潜投影，它保持无环性并在祖先集上与诱导子图一致。无几乎有向环的无环有向混合图称为祖先图，若任意两个不相邻顶点之间都没有诱导路径则称为极大祖先图，这样的顶点对不能被任何可观测子集 m-分离。

#definition[分离准则][
设 $X, Y, Z$ 为有向图的顶点子集。若不存在从 $X$ 到 $Y$ 的 $Z$-活跃迹，则称 $Z$ 把 $X$ 与 $Y$ d-分离；活跃是指端点不在 $Z$ 中，非对撞的内部顶点不在 $Z$ 中，对撞的内部顶点属于 $Z$ 的祖先集。把有向步换成正向步、反向步或双向边步，即得混合图上的 m-分离。
]

#theorem[分离准则的等价形式][
$Z$ 把 $X$ 与 $Y$ d-分离，当且仅当在 $X union Y union Z$ 的祖先包所诱导子图的道德图中，$Z$ 把二者分开。d-分离满足对称性、分解、弱并与收缩公理；在无环图中，顶点与其非后代在给定父集时分离。在无环有向混合图中，每条祖先无阻的迹可化为路径，纯有向图上 m-分离与 d-分离一致。
]

#proof[
把活跃迹在对撞点处切开，可在祖先包内逐段改写为道德图中的无向路径，反向则把被阻断的无向路径还原为有向迹。
]

#definition[结构因果模型与解][
设内生变量 $(X_i)_(i in iota)$ 与外生变量 $(E_j)_(j in J)$ 取值于可测空间，外生变量具有乘积概率分布，机制为可测映射 $f_i (x, e)$。若 $E$ 的分布等于外生分布且 $X_i = f_i (X, E)$ 几乎处处成立，则 $(X, E)$ 是模型的解。若对每个内生子集 $O$，存在只依赖 $O$ 的父集的可测映射唯一确定 $O$ 中坐标，则称模型是简单的。
]

#theorem[干预与孪生网络][
简单的（可带环的）结构因果模型在两类构造下保持简单：把 $A$ 中坐标的机制换成常值的手术干预，以及把内生指标复制成两份的孪生网络。递归模型的结构方程有唯一解；若事实解在 $X$ 上已与干预赋值一致，则干预子模型的解与事实解处处相同。
]

#proof[
两类构造都只把机制限制到更小的父集上，把原有的唯一解映射与新机制复合即得新的唯一解映射。
]

识别部分从潜在结果出发：观测结果为 $Y_(A(omega))(omega)$，个体效应为 $Y_1 - Y_0$，其积分与条件期望分别给出平均处理效应与条件平均处理效应。子 σ-代数 $m_H$ 平衡 $m_G$ 当且仅当两个倾向得分几乎处处相等，故倾向得分足以保证无混杂，严格重叠下逆倾向加权给出效应的识别。工具变量在线性结构方程下给出 Wald 比的识别判据；在主分层框架下，排他性、独立性与工具单调性使 Wald 比等于依从者的平均效应，单调性又等价于违逆者层测度为零。必要性与充分性概率在反事实外生性下可识别，几乎处处单调时点识别为两处理组风险之差，否则只有界。

#theorem[后门与前门调整][
在有限无环贝叶斯网络中，若 $Z$ 不含 $x_0$ 的后代且在 $G_(overline({x_0}))$ 中把 $x_0$ 与 $y_0$ d-分离，联合分布严格正，则
$ P(y_0 = b_0 | "do"(x_0 = a_0)) = sum_(z) P(z) P(y_0 = b_0 | x_0 = a_0, z). $
在含潜变量的马尔可夫核模型中，固定处理值的切片核给出后门调整测度，中介核的积分给出前门调整测度；当处理机制为马尔可夫核且其后验分解存在时，二者分别等于真实的干预分布。
]

#proof[
在增广图中引入指向 $x_0$ 的干预根顶点，后门准则使它与 $y_0$ 被 $(x_0, Z)$ d-分离，于是可按 $Z$ 分层分解；前门情形先用后验分解消去潜变量，再对中介变量积分。
]

嵌套马尔可夫模型给出无环有向混合图的离散非参数刻画。在删去指向 $R$ 的弧并去掉与 $R$ 关联的双向边后，$R$ 按双向连通性分成若干诱导区；区与其非平凡后代不相交的顶点可固定，固定顺序不影响结果。可达且双向连通的顶点集称为内在集；交替取区闭包与祖先闭包所得的闭包在有限图上至多两倍顶点数步稳定。闭包恒为单点的图称为干旱图，极大干旱投影保持稠密连通性且幂等。

#theorem[极大干旱等价][
设 $G$ 为有限无环有向混合图，$p$ 为严格正的离散分布。则 $p$ 属于 $G$ 的嵌套马尔可夫模型当且仅当 $p$ 属于其极大干旱投影 $G^dagger$ 的嵌套马尔可夫模型。对不同的顶点 $v, w$，$G$ 对 $(v, w)$ 施加成对嵌套约束当且仅当 $v$ 与 $w$ 在 $G^dagger$ 中不相邻。纯有向图已是干旱且极大的图，去掉无环性后该等价失效。
]

#proof[
固定算子在干旱投影下与原图一致，正向由固定序列的逐点比较得到，反向把内在集上的核沿闭包分解重构为原图的核。
]

== 分类判别、精确置信区间与聚类

设 $sigma(z) = 1/(1 + e^{-z})$。对 $alpha in (0, infinity]$，用统一指数 $1 - alpha^{-1}$ 定义间隔 $alpha$-损失。

#definition[间隔 $alpha$-损失][
$ ell_alpha(z) = cases(1 - sigma(z) & "若" alpha = infinity, - log sigma(z) & "若" alpha = 1, frac(alpha, alpha - 1) (1 - sigma(z)^(1 - 1/alpha)) & "其他情形") $
]

指数损失与 $1 - sigma(z)$ 是其中两个特例，由极限衔接，$(alpha, z) -> ell_alpha(z)$ 在 $(0, infinity] times bb(R)$ 上联合连续。对每个 $alpha > 0$，$ell_alpha$ 在 $bb(R)$ 上光滑且严格递减；$alpha <= 1$ 时二阶导数恒正，$alpha > 1$ 时其符号在 $z = log(1 - 1/alpha)$ 处翻转，损失因而不凸。给定正类后验概率 $eta in (0,1)$，条件风险 $R_alpha(eta, z) = eta ell_alpha(z) + (1 - eta) ell_alpha(-z)$ 在有限 $alpha$ 时有唯一极小点 $alpha log(eta/(1 - eta))$。

#theorem[间隔 $alpha$-损失的分类校准][
对任意 $alpha in (0, infinity]$ 与 $eta in (0,1) without {1/2}$，条件风险在全体间隔上的下确界严格小于它在满足 $(2 eta - 1) z <= 0$ 的间隔上的下确界。
]
#proof[有限 $alpha$ 的情形由极小点的符号刻画得到；$alpha = infinity$ 时代入显式公式 $R_infinity(eta, z) = eta - (2 eta - 1) sigma(z)$，比较 $z = 0$ 与两侧的取值即可。]

更一般地，称间隔损失 $V$ 是 Fisher 一致的，若对每个 $p > 1/2$ 存在正间隔使其条件风险严格低于所有非正间隔上的风险；另一半情形由对称性得到。合页损失、截断的 $psi$-损失与指数损失均满足此性质，常值损失与线性损失则不满足。

给定观测标签与预测标签，四个计数 $"TP", "TN", "FP", "FN"$ 构成样本的一个四分拆，由此定义准确率、精确率、召回率与 Matthews 相关系数。

#theorem[二分类指标的取值范围][
对非负计数，准确率、精确率与召回率均属于 $[0,1]$，Matthews 相关系数属于 $[-1, 1]$；在分母非零时，后者等于 $1$ 当且仅当 $"FP" = "FN" = 0$，等于 $-1$ 当且仅当 $"TP" = "TN" = 0$。
]
#proof[关键恒等式是分母的平方与 $("tp" dot "tn" - "fp" dot "fn")^2$ 之差可分解为若干非负和之积，由此得到所需的界；取等情形再由分解式逐项为零读出。]

平衡准确率与 $F_1$ 分数等由同一组计数给出。观测一致率与偶然一致率之差被联合分布与其边缘乘积间的全变差距离控制，二元情形下该界取等，Youden 指数恰为条件 ROC 面积偏离 $1/2$ 的两倍。

设两类各有一族有限得分，阈值 $t$ 处的经验真阳性率与假阳性率是得分超过 $t$ 的样本比例，均随 $t$ 单调不增。

#theorem[ROC 面积定理][
沿严格递增的阈值网格对经验 ROC 折线作梯形积分，所得面积等于平局计半的 Mann–Whitney 统计量；把两族得分换成其经验分布后，该统计量正是分布型 AUC。
]
#proof[梯形面积按相邻阈值之间的得分对逐项展开，每一对正负样本恰好贡献一次比较指标；经验测度下的积分即对有限乘积求和。]

分布型 AUC 在交换两类分布时关于 $1/2$ 对称，并对严格递增的得分变换不变。在单位方差双正态模型下，ROC 曲线为 $u -> Phi(d + Phi^{-1}(u))$，$d = 0$ 时退化为对角线，AUC 有闭式 $Phi(d/sqrt(2))$；灵敏度与特异度的目标值由分位数唯一确定分离参数与阈值。

二项分布的 Clopper–Pearson 置信界由正则化不完全 Beta 函数的反函数给出：上界为 $I^{-1}_{1-alpha}(k+1, n-k)$，下界为 $I^{-1}_alpha(k, n-k+1)$，并在 $k = n$ 与 $k = 0$ 处分别取 $1$ 与 $0$。

#theorem[Clopper–Pearson 区间的精确覆盖率][
对任意试验次数、$p in [0,1]$ 与 $alpha_1, alpha_2 in (0,1)$，区间 $[L(k, n, alpha_1), U(k, n, alpha_2)]$ 包含 $p$ 的二项概率至少为 $1 - alpha_1 - alpha_2$；单侧非覆盖事件的概率严格小于相应水平。
]
#proof[置信界由尾概率方程刻画，于是非覆盖事件恰对应尾概率严格小于该水平的参数集合，两尾相加即得。]

转向聚类。特征标准化先减去样本均值再除以中心化向量的 $ell_2$ 范数，常值向量的结果约定为零。簇内平方和关于中心满足勾股型分解，故质心是唯一极小点。

#theorem[Lloyd 迭代的单调下降][
把每个点重新指派给最近的代表点，再把每个代表点换成所在簇的质心，划分的目标值不会增加；这一结论对以任意失配函数定义的广义 Voronoi 剖分同样成立。
]
#proof[两步各自是对固定另一半变量的逐块极小化，交替进行时目标值单调不增；有限样本上迭代至多经 $k^(abs(S))$ 步到达不动点。]

单链层次聚类在阈值 $delta$ 处取阈值图的连通分支，划分随 $delta$ 加密；与之对偶，极小极大路径超度量是原失配的最大次超度量，一点落在另一点的 $delta$-簇中当且仅当该超度量不超过 $delta$。划分目标与图论问题对应：冲突数为零的 $k$-划分即 $k$-染色，完全链接的直径目标对应团覆盖，图距离下的 $k$-中位数目标对应支配集；BIRCH 的聚类特征三元组足以算出最优中心下的平方和。对称二元 Bernoulli 乘积混合在至少三个坐标且各坐标错误率不等于 $1/2$ 时可辨识到整体标签翻转，其群体 EM 映射的不动点含真参数、翻转参数与 $1/2$ 点。线性判别的散布矩阵满足组内与组间之和等于总散布，Fisher–Rayleigh 商在 $S_b w = J(w) S_w w$ 处驻定。

在偏斜度 $s$ 的有向拟度量空间中，按距离加权抽样的 $k$-means++ 播种，其期望损失至多为最优值的 $2(1+s)(2+log k)$ 倍，接续 Lloyd 迭代后该界不变。

== 序贯预测、保形推断与依赖性度量

设 $a, b >= 0$，结果序列取值于 $[-a, b]$，允许的赌注比例为扩充实数区间 $[-1/b, 1/a]$，其中约定 $1/0 = infinity$；单轮财富因子是 $1 + alpha c$，$c = 0$ 时取 $1$。对二项结果作代换 $p = sin^2 theta$，Krichevsky–Trofimov 的 $"Beta"(1/2, 1/2)$ 混合预测器可化为正弦形式。

#theorem[混合预测器的遗憾界][对任意长度为 $T$ 的结果序列，Krichevsky–Trofimov 混合预测器相对于最优固定预测的遗憾不超过 $2 sqrt(T)$，且常数不可改进。]
#proof[混合权重由 Beta 先验给出，其财富过程是非负上鞅；作正弦代换后每轮因子写成 $1 + alpha cos(2 theta)$ 的形式，再对 $theta$ 逐轮积分，所得乘积由 $T$ 阶的指数和估计。]

在对称区间 $[-1/2, 1/2]$ 上，在线牛顿步赌注者按 $lambda_(t+1) = "clip"(lambda_t + eta z_t / a_t)$ 更新，其中 $z_t = v_t / (1 + v_t lambda_t)$，$a_t$ 是梯度平方的累积和，$eta = 2 / (2 - log 3)$。当 $T >= 2$ 时其对数财富至少为 $T/8 overline(v)^2 - 12 log T$。与之配套，Orabona–Jun 对数财富势 $Psi(z, mu) = sup_alpha T^(-1) sum_t log(1 + alpha (z_t - mu))$ 在 $[0,1]^T$ 上拟凸，在样本均值处取零，并以二元相对熵为下界，对 ${0,1}$ 值样本取等。二元相对熵 $"KL"(p, q)$ 关于 $q$ 在 $[0, p]$ 上严格递减，其水平集是闭区间 $["KL"^-(p, C), "KL"^+(p, C)]$，端点连续依赖于 $(p, C)$，并满足 Pinsker 型界 Pinsker 型界 $"KL"^+(p, C) <= p + sqrt(C/2)$、$"KL"^-(p, C) >= p - sqrt(C/2)$。先验混合给出 e-过程，由 Ville 不等式得到随时有效的置信带。

保形推断以分位数弹球损失为基础：水平 $alpha$、观测 $beta$、阈值 $tau$ 处的损失为 $alpha (beta - tau) - min(0, beta - tau)$，它关于 $tau$ 凸且 Lipschitz，常数为 $max(alpha, 1 - alpha)$。若分布支撑在 $[0,1]$ 内且密度有正下界 $p_min$，则其超额有二次下界 $(p_min/2)(tau - alpha^*)^2$。

#definition[保形分位数][设 $s_0, ..., s_(n-1)$ 为校准分数，$alpha in bb(R)$，令 $r = (1 - alpha)(n + 1)$。当 $r <= 0$ 时保形分位数取 $-infinity$，当 $r > n$ 时取 $infinity$，其余情形取分数的第 $ceil(r)$ 小顺序统计量。]

#theorem[分裂保形预测的覆盖界][设 $Z_0, ..., Z_n$ 可交换，分数 $s$ 联合可测，$alpha >= 0$。则检验点落入预测集 $lr(\{ y | s(X, y) <= hat(q)_alpha \})$ 的概率至少为 $1 - alpha$；若各分数几乎必然两两不同，则该概率至多为 $1 - alpha + 1/(n+1)$。]
#proof[可交换性使检验分数在 $n+1$ 个分数中的秩均匀分布，再用秩的计数；上界需排除并列情形。]

预测集关于 $alpha$ 单调递减，分数关于 $y$ 拟凸时预测集为凸集。在线情形用自适应保形推断：$alpha_(t+1) = alpha_t + gamma (alpha - "err"_t)$，水平始终落在 $[-gamma, 1 + gamma]$ 内，经验覆盖率收敛到 $1 - alpha$。动态调参的版本以多个步长的专家为臂，用带固定份额的指数权重与弹球损失聚合，期望失效率与动态遗憾都有有限时域界。

依赖性度量方面，二元 copula 是单位正方形上接地、二增且边缘均匀的函数。

#definition[二元 copula][函数 $C : [0,1]^2 -> bb(R)$ 称为二元 copula，若 $C(u, 0) = C(0, v) = 0$，$C(u, 1) = u$，$C(1, v) = v$，且对 $u_1 <= u_2$、$v_1 <= v_2$ 有 $C(u_2, v_2) - C(u_2, v_1) - C(u_1, v_2) + C(u_1, v_1) >= 0$。]

独立 copula 为 $u v$，上、下 Fréchet–Hoeffding 界分别为 $min(u, v)$ 与 $max(u + v - 1, 0)$，Farlie–Gumbel–Morgenstern 族为 $u v + theta u v (1 - u)(1 - v)$，其中 $theta in [-1, 1]$。每个 copula 关于 $l^1$ 度量是 $1$-Lipschitz 的；在相合序下构成有界格，转置与生存对偶是序自同构，单坐标反射是反序同构。

#theorem[Sklar 表示定理][设 $pi$ 是 $bb(R)^2$ 上的概率测度，其边缘无原子。则存在唯一的二元 copula $C$ 使 $F_pi(x, y) = C(F_1(x), F_2(y))$；生存函数也由唯一的生存 copula 表示。copula 在严格单调的坐标变换下不变。]
#proof[用边缘分布函数把 $pi$ 推前到等级空间；边缘无原子保证分布函数的值域在 $[0,1]$ 中稠密，唯一性随即由连续性得到，生存情形对生存函数重复同一论证。]

二阶矩理论给出协方差 Cauchy–Schwarz 不等式与 Pearson 相关系数 $rho(X, Y) = "cov"(X, Y) / (sqrt("Var" X) sqrt("Var" Y))$：$abs(rho) <= 1$，取到 $1$ 当且仅当 $Y$ 几乎处处是 $X$ 的正仿射函数。Chebyshev 单调协方差不等式与正关联定理表明，线性序空间上的独立乘积测度是正关联的。秩相关方面，Kendall $tau$ 是相合概率与不相合概率之差，$abs(tau) <= 1$，在严格单调变换下不变，独立时为零，并由 Sklar copula 决定，其有限样本 U 统计量无偏；带结的 $tau_b$ 以非并列对数作归一化，Spearman 秩相关是中间秩向量的 Pearson 相关，无结时化为秩差公式。copula 层面还有 Spearman $rho_S(C) = 12 integral C - 3$、Schweizer–Wolff 的 $sigma$、脚规、Blest 测度以及 Dette–Siburg–Stoimenov 系数 $r(C) = 6 integral_([0,1]^2) (frac(partial C, partial u))^2 dif u dif v - 2$，后者取值于 $[0,1]$，为零当且仅当独立，并与 Chatterjee 系数一致。

#theorem[Hoeffding 协方差恒等式][对平方可积的实随机变量 $X, Y$，协方差等于二元分布函数超出量 $F(x, y) - F_X(x) F_Y(y)$ 关于平面 Lebesgue 测度的积分。若 $(X, Y)$ 正象限相关，则协方差非负，且协方差为零当且仅当 $X$ 与 $Y$ 独立；负象限相关时结论相同。]
#proof[将 $X - Y$ 写成指示函数差的积分并用 Fubini 定理交换积分次序；象限相关使被积函数处处同号，故零协方差迫使超出量几乎处处为零，再由分布函数唯一性得到独立性。]

象限依赖与全正性给出层级：$"TP"_2$ 分布函数蕴含左角集递减、左尾递减与正象限相关；严格正的逐对 $"TP"_2$ 函数必为 $"MTP"_2$。四函数不等式的连续形式还给出边缘化下 $"MTP"_2$ 的封闭性。独立同分布样本的全体 $d$ 个次序统计量的联合密度在递增区域上为 $d! product_k f(x_k)$。距离协方差由距离矩阵的双中心化给出，满足 Cauchy–Schwarz 不等式，在实直线上非负且能分离非线性依赖。预测误差度量方面，平均绝对误差、均方根误差与最大绝对误差依次递增并满足 Hölder 型插值界，对数误差在非负数据上不超过均方根误差。

== 半空间深度与中心区域

设 $E$ 为实内积空间。对 $u in E$ 与 $c in bb(R)$，记
$ H(u, c) = lr(\{ y in E | lr(chevron.l y, u chevron.r) <= c \}) $。

#definition[闭半空间][集合 $H subset E$ 称为闭半空间，若存在非零向量 $u in E$ 及实数 $c$，使 $H = H(u, c)$。]

闭半空间在拓扑、测度与凸性方面都很规整：它是拓扑闭集，因而是 Borel 可测的；它对实线性组合封闭，即为凸集。当 $u != 0$ 时，$H(u,c)$ 的内部是由严格不等式 $lr(chevron.l y, u chevron.r) < c$ 给出的开半空间，其边界是非空的超平面。

固定一点 $x in E$，记
$ cal(H)_x = lr(\{ H | exists u in E, u != 0 and H = lr(\{ y in E | lr(chevron.l y - x, u chevron.r) <= 0 \}) \}) $，
即边界超平面经过 $x$ 的闭半空间全体。集合 $H$ 属于 $cal(H)_x$，当且仅当 $H$ 是闭半空间且 $x$ 位于 $H$ 的边界上。在非平凡的 $E$ 中，$cal(H)_x$ 非空，其中每个半空间都含有 $x$，并且都是 Borel 可测的。

#definition[接触半空间][设 $A subset E$。闭半空间 $H$ 称为 $A$ 的接触半空间，若 $H inter A != emptyset$，且 $A$ 与 $H$ 的内部不相交。]

若 $H$ 是 $A$ 的接触半空间，则 $A$ 必与 $H$ 的边界相交。这一概念刻画了闭凸集与其支撑半空间之间的接触：接触半空间只在边界上碰到 $A$，而不含 $A$ 的任何内点。

直观上，深度衡量点 $x$ 相对分布 $mu$ 的居中程度：过 $x$ 的每个方向都把空间分成两个闭半空间，深度就是这些半空间中测度最小者的测度。

设 $E$ 上给定可测结构，$mu$ 为 $E$ 上的测度，以 $mu(H)$ 记集合 $H$ 的实值测度。

#definition[半空间深度][点 $x$ 关于测度 $mu$ 的半空间深度定义为
$ D(mu, x) = op("inf") lr(\{ mu(H) | H in cal(H)_x \}) $。
]

#theorem[深度的界与下确界刻画][对任意 $x in E$，有 $0 <= D(mu, x) <= mu(E)$，且对每个 $H in cal(H)_x$ 有 $D(mu, x) <= mu(H)$。对任意实数 $alpha$，
$ alpha <= D(mu, x) <=> forall H in cal(H)_x, alpha <= mu(H) $；
若 $D(mu, x) < beta$，则存在 $H in cal(H)_x$ 使 $mu(H) < beta$。]

#proof[闭半空间的测度非负，而 $cal(H)_x$ 非空且其中每个半空间的测度不超过 $mu(E)$，故下确界落在该区间内；其余断言都是下确界的一般性质。]

深度在测度与几何变换下的行为如下。

#proposition[单调性与不变性][若测度 $nu$ 有限且 $mu <= nu$，则 $D(mu, x) <= D(nu, x)$。在点 $a$ 处添加权重为 $delta >= 0$ 的点质量，深度至多增加 $delta$。此外 $mu(lr(\{x\})) <= D(mu, x)$；把 $mu$ 沿平移 $y arrow.r y + v$ 推送，深度在 $x + v$ 处不变；把 $mu$ 沿线性等距同构 $T$ 推送，深度在 $T x$ 处不变。]

#proof[前两条由 $cal(H)_x$ 中半空间的测度逐点比较得到；点质量的断言与平移、等距不变性则来自这些变换把 $cal(H)_x$ 分别映为 $cal(H)_(x+v)$ 与 $cal(H)_(T x)$。]

若 $H in cal(H)_x$ 且 $mu(H) = D(mu, x)$，则称 $H$ 为 $mu$ 在 $x$ 处的极小半空间。极小半空间是使测度达到下确界的方向；下确界未必总能达到，但由上面的严格上界断言，只要 $D(mu, x) < beta$，就存在 $H in cal(H)_x$ 使 $mu(H) < beta$。

#definition[中心区域][对 $alpha in bb(R)$，水平 $alpha$ 的中心区域是深度的上水平集
$ C_alpha(mu) = lr(\{ x in E | alpha <= D(mu, x) \}) $；
严格中心区域相应地由严格不等式定义。]

#theorem[中心区域的几何性质][设 $alpha, beta in bb(R)$。若 $beta <= alpha$，则 $C_alpha(mu) subset.eq C_beta(mu)$，且严格中心区域包含于同水平的中心区域。每个 $C_alpha(mu)$ 是凸集；在非平凡空间中，严格中心区域也是凸集。若 $mu$ 是有限 Borel 测度，则 $C_alpha(mu)$ 是闭集。]

#proof[反单调性直接由定义得到。凸性只需注意：任取线段 $lr([x, y])$ 上一点 $z$ 与边界过 $z$ 的闭半空间 $H$，两个端点中至少有一个落在 $H$ 内；把 $H$ 沿法向平移使边界过该端点，所得半空间包含于 $H$，其测度不超过 $mu(H)$，而该端点属于 $C_alpha(mu)$ 又给出这个测度至少为 $alpha$。闭性依赖于测度的有限性。]

#example[平面上的点质量][取 $E = bb(R)^2$ 与原点处的点质量 $delta_0$。则 $D(delta_0, 0) = 1$，而对每个 $x != 0$ 有 $D(delta_0, x) = 0$，于是 $C_(1/2)(delta_0) = lr(\{0\})$。此外，由第一个标准基向量 $e_1$ 给出的闭半空间 $lr(\{ y | lr(chevron.l y, e_1 chevron.r) <= 0 \})$ 是 $delta_0$ 在 $0$ 处的极小半空间，并且接触 $C_(1/2)(delta_0)$。]

== 分位数损失与分位数平均的协调性

设 $tau in (0,1)$。水平为 $tau$ 的分位数损失（又称折线损失）定义为
$ rho_tau (x) = x (tau - bb(1)_(x <= 0)) = cases(tau x & "若" x >= 0, (tau - 1) x & "若" x < 0) $。
它逐点等于 $max(tau x, (tau - 1) x)$，因而是次可加的。记
$ c_tau = max(tau, 1 - tau) $ 与 $ C_tau = max((1 - tau) / tau, tau / (1 - tau)) $，则对一切实数 $x$ 有
$ (1 - c_tau) abs(x) <= rho_tau (x) <= c_tau abs(x) $，并且 $ rho_tau (-x) <= C_tau rho_tau (x) $。
对坐标求和得到向量分位数损失 $ rho_(tau, I) (x) = sum_(i in I) rho_tau (x_i) $，三角不等式与符号反转不等式逐坐标继承。两个常数都是最优的：在 $tau = 1/4$ 时 $c_tau = 3/4$、$C_tau = 3$，并在 $x = 4$ 处取到等号。

Knight 恒等式把平移后的损失之差分解为线性斜率项与两个非负的边界超额项：
$ rho_tau (z - theta.alt) - rho_tau (z - theta) = (theta.alt - theta)(bb(1)_(z <= theta) - tau) + R(z, theta, theta.alt) $，其中 $R >= 0$。
对概率空间上可积的随机变量 $Z$ 取期望即得期望形式的恒等式，这是分位数 $M$-估计论证的核心。

#theorem[总体分位数刻画][设 $Z$ 为概率测度 $mu$ 上的实随机变量。若
$ mu(Z < theta) <= tau <= mu(Z <= theta) $，则 $theta$ 使
$ theta.alt |-> integral rho_tau (Z - theta.alt) dif mu $ 在 $bb(R)$ 上取最小值。]

#proof[将 Knight 恒等式取期望：线性项的期望由两个尾概率之差控制，其符号与 $theta.alt - theta$ 相反，边界超额项非负，故目标函数在 $theta.alt = theta$ 处不增。]

特别地，下 $tau$-分位数是极小点，满足 $mu(Z <= theta) = tau$ 的精确水平点也是极小点。

设 $I$ 为有限指标集，$ L_I = lr(\{ x in bb(R)^I | x_i = 0 "对" i in.not I \}) $，并设 $P_I$ 为保留 $I$ 中坐标、将其余坐标置零的线性投影。

#theorem[坐标投影的分位数最优性][对 $tau in [0,1]$，$P_I x$ 在 $L_I$ 上极小化 $y |-> rho_(tau, I)(x - y)$；当 $tau in (0,1)$ 时极小点唯一，且该损失在 $L_I$ 上的下确界等于 $rho_(tau, I)(x - P_I x)$。]

#proof[损失按坐标相加，而 $L_I$ 中的 $y$ 在 $I$ 之外不贡献损失，故可逐坐标极小化；唯一性来自 $tau in (0,1)$ 时折线损失在每个坐标上的严格性。]

投影损失随支撑集 $I$ 单调变化，互补坐标投影满足对称差恒等式，并有柯西–施瓦茨型估计
$ rho_(tau, I)(P_I x) <= c_tau sqrt(abs(I)) sqrt(sum_(i in I) x_i^2) $。

下面转向分位数函数本身。记 $Q_mu (u)$ 与 $Q_mu^+ (u)$ 分别为概率测度 $mu$ 的下、上分位数。给定截断水平 $epsilon$ 与不对称权重 $gamma$，$gamma$-不对称分位数平均定义为
$ A_mu^gamma (epsilon) = (Q_mu (gamma epsilon) + Q_mu (1 - epsilon)) / 2 $。
当 $gamma = 1$ 时它就是对称的分位数间中点。它在正仿射变换下等变：若 $0 < b$、$0 < gamma$ 且 $epsilon in (0, 1/(1+gamma)]$，则把 $mu$ 沿 $x |-> a + b x$ 推送后，分位数平均沿同一映射变化。若 $mu$ 在 $(-infinity, 0)$ 上无质量，则 $A_mu^gamma (epsilon) >= 0$。

#definition[参数族的协调性][二元函数 $f(s, alpha)$ 在参数点 $alpha_0$ 处关于指标集 $S$ 具有一致的导数符号，是指对每个 $s in S$，函数 $alpha |-> f(s, alpha)$ 在 $alpha_0$ 处可微，且这些导数或者全非负、或者全非正。单参数测度族 $(mu_alpha)$ 称为在 $alpha_0$ 处 $gamma$-协调的，如果 $(epsilon, alpha) |-> A_(mu_alpha)^gamma (epsilon)$ 关于 $S = [0, 1/(1+gamma)]$ 具有一致的导数符号；$gamma = 1$ 时简称为协调的。在参数集 $A$ 的每一点处 $gamma$-协调，则称为在 $A$ 上 $gamma$-协调。]

再设 $bar(mu)^((k))$ 为 $k$ 重乘积测度在取平均映射 $x |-> (x_1 + dots + x_k)/k$ 下的推送，并令
$ H_mu^((k)) (epsilon, gamma) = A_(bar(mu)^((k)))^gamma (epsilon) $，即对称 $k$ 元 Hodges–Lehmann 分位数平均。若对一切 $k >= 1$ 与 $epsilon in [0, 1/(1+gamma)]$，函数 $alpha |-> H_(mu_alpha)^((k)) (epsilon, gamma)$ 在 $alpha_0$ 处的导数全非负或全非正，则称该族在 $alpha_0$ 处 $gamma$-$U$-协调。

#theorem[典型参数族的协调性][设 $(mu_alpha)$ 为实 Borel 概率测度族。
- 若 $mu_alpha$ 关于 $c(alpha)$ 反射对称且分布函数严格递增，则该族在每个参数点处既协调又 $U$-协调；
- 对任意概率测度 $nu$、$0 < s$ 与 $0 < gamma$，由 $nu$ 沿 $x |-> m + s x$ 推送得到的位置族在每个 $m_0$ 处 $gamma$-协调；
- 若 $nu$ 集中在 $[0, infinity)$ 上，固定 $m$ 与 $s_0 > 0$，则由 $nu$ 沿 $x |-> m + s x$ 推送得到的尺度族在 $s_0$ 处 $gamma$-协调且 $gamma$-$U$-协调；
- 高斯位置族对每个方差 $v >= 0$ 在每个 $m_0$ 处协调且 $U$-协调，高斯方差族对每个 $v_0 > 0$ 亦然；速率为 $1$ 的指数分布沿 $x |-> s x$ 推送所得的尺度族在每个 $s_0 > 0$ 处 $gamma$-协调。]

#proof[反射对称时，下、上分位数满足 $Q_mu (u) + Q_mu^+ (1 - u) = 2c$，对称分位数平均恒等于 $c$，而 $k$ 元平均律仍保持该对称性及分布函数的严格单调性。位置族与尺度族的情形由正仿射等变性给出，非负支撑保证尺度变化时两个分位数同向移动。]

#remark[非负支撑不可去][把速率为 $1$ 的指数分布沿 $x |-> s (x - 1)$ 推送所得的中心化尺度族在 $s = 1$ 处不是协调的，其对称分位数平均在该点不具有一致的导数符号。因此尺度协调性中的非负支撑假设是本质的。]

== 估计量、统计泛函与散度的若干结构

设 $iota$ 为有限指标集，$X$ 为可测空间。有限样本 $x : iota -> X$ 的经验测度是归一化的点质量之和
$ hat(mu)_x = (abs(iota))^{-1} sum_(i in iota) delta_(x_i) $。
它在可测集上取经验频率，对它的积分化为样本平均，并在可测映射下推移、对指标重排不变。同分布样本的经验频率与经验积分均无偏；两两独立时，二者的协方差与方差有精确的有限样本表达式。

#proposition[样本均值与样本方差][设 $E$ 为实内积空间，$bar(x) = (abs(iota))^{-1} sum_(i in iota) x_i$。则对任意 $c in E$ 有
$ sum_(i in iota) norm(x_i - c)^2 = sum_(i in iota) norm(x_i - bar(x))^2 + abs(iota) norm(bar(x) - c)^2 $，
故样本均值是平方距离和的唯一极小点。对两两独立同分布的平方可积样本，Bessel 修正的样本方差与样本协方差矩阵无偏；未修正的样本协方差矩阵半正定，其二次型等于样本在相应方向上投影的方差。]

对 $k >= 2$，Heffernan 的 $k$ 次中心矩核 $psi_k : bb(R)^k -> bb(R)$ 是对称的 $k$ 次 $U$-统计量核，且 $psi_2(x_0, x_1) = (x_0 - x_1)^2 / 2$。它在平移下不变、在伸缩下 $k$ 次齐次，并且处处连续可微，偏导数满足递推式
$ partial_(x_j) psi_(k+1)(x) = product_(m != j) (x_j - x_m) - psi_k(x_(-j)) $，
由此得到相应的 Euler 齐次恒等式。

#theorem[Heffernan 无偏性][若 $mu$ 为 $bb(R)$ 上的概率测度且 $k$ 次矩有限，则 $psi_k$ 关于乘积测度 $mu^(times.o k)$ 的期望等于 $mu$ 的 $k$ 阶中心矩；因而以它为核的经验 $U$-统计量是中心矩的无偏估计。]

在闭盒子 $lr([a, b])^k$ 上，$psi_k$ 有精确界
$ -binom(k, m_k)^{-1} (b - a)^k <= psi_k(x) <= (b - a)^k / k $，其中 $m_k = (3 + (-1)^k) / 2$。
两端在只取两个值的样本点上取到；在端点固定且严格递增的 $k$ 元组上（$k >= 3$），像集恰为相应的开区间。

设 $cal(F)$ 为实值概率密度族，$T$ 为集合值泛函。评分函数 $s$ 对 $T$ 严格一致，是指对每个 $f in cal(F)$，$t in T(f)$ 恰好使 $y mapsto s(t, y) f(y)$ 的积分最小；存在这样的 $s$ 时称 $T$ 可激发。类似地，严格识别函数 $v$ 满足 $integral v(x, y) f(y) dif y = 0$ 当且仅当 $x in T(f)$，存在时称 $T$ 可识别。

#proposition[Osband 原理][若 $v$ 严格识别 $T$，且 $f_1$、$f_2$ 与凸组合 $c f_1 + (1 - c) f_2$ 均属于 $cal(F)$，则 $T(f_1) inter T(f_2) subset T(c f_1 + (1 - c) f_2)$；对严格一致的评分函数有同样的包含关系，并且当 $0 < c < 1$、交集非空时取等号。]

只有一个局部极大点的函数称为严格单峰。连续严格单峰概率密度处处为正，众数集是单点，并在峰值点两侧分别严格递增与严格递减。

对 $beta >= 0$，标量密度幂散度在 $beta > 0$ 时由
$ d_beta(u, v) = v^(1 + beta) - (1 + 1 / beta) u v^beta + u^(1 + beta) / beta $
给出，在 $beta = 0$ 时取 $u log(u / v) - u + v$。它是由 $t mapsto t^(1 + beta) / beta$ 生成的 Bregman 散度，$beta = 1$ 时化为 $(u - v)^2$，并在 $beta arrow.b 0$ 时右连续地回到 Kullback–Leibler 散度的被积函数。

#theorem[密度幂散度的定性性质][在 $u >= 0$、$v > 0$ 上，$d_beta(u, v) >= 0$，且取零当且仅当 $u = v$；对固定的 $u > 0$，$v mapsto d_beta(u, v)$ 在 $(0, u]$ 上严格递减、在 $[u, infinity)$ 上严格递增。有限离散情形为逐坐标求和，在概率单纯形上 $beta = 0$ 时即 Kullback–Leibler 散度，并同样非负且严格定性。]

设参数族由关于控制测度 $nu$ 的密度 $p(theta, x)$ 给出，得分向量是 $log p(theta, x)$ 关于参数各坐标的方向导数。在相应的可微性与可积性假设下，得分向量均值为零，Fisher 信息矩阵由得分向量给出；由此得到无偏估计量协方差矩阵的 Cramér–Rao 型下界，以及带先验时 Bayes 风险的 van Trees 型下界。

设 $pi$ 为参数空间 $Theta$ 上的先验概率测度，$P$ 为取值于数据空间的 Markov 核。联合模型测度是 $pi times.o P$ 经坐标交换的像，数据边缘测度是 $P$ 对 $pi$ 的积分。沿两个坐标投影，可把参数侧与数据侧的平方可积函数等距嵌入联合的平方可积空间；取伴随便得到一对互为对偶的算子。

#theorem[无偏性与 Bayes 估计的对偶][无偏性算子 $E$ 把估计量 $U$ 映为参数函数 $theta mapsto integral U(x) dif P(theta)$，在非空的标准 Borel 参数空间上，Bayes 算子 $B$ 把被估量 $gamma$ 映为后验期望 $x mapsto integral gamma(theta) dif (P^dagger pi)(x)$，二者互为 Hilbert 伴随：
$ lr(chevron.l gamma, E U chevron.r) = lr(chevron.l B gamma, U chevron.r) $。
$E$ 的值域的闭包与 $B$ 的核互为正交补，反之亦然；因而两个空间分别沿值域闭包与对方的核有唯一正交分解，且一个算子的值域闭当且仅当另一个的值域闭。]

在联合空间中，二次 Bayes 风险围绕 $E U$ 满足勾股分解；从 $gamma$ 中去掉属于 $op("ker") B$ 的非零分量不改变 $B gamma$，却严格降低风险，风险为零当且仅当二者几乎处处相等。在支配模型中，两个算子都由密度公式给出，后验密度是 $p(theta, x) pi_d(theta)$ 与边缘密度 $integral p(theta, x) pi_d(theta) dif nu$ 之商。对 $n$ 个条件独立同分布样本，无偏估计量的平均仍无偏，Bayes 风险精确地按 $1/n$ 衰减；若被估量有平方可积无偏估计，则最优 Bayes 风险趋于零，样本平均与 $n$ 样本 Bayes 估计在平方可积意义下渐近一致。闭值域假设不可省：在 $bb(N) times bb(N)$ 上取几何先验与稀疏原子核，两个算子的值域都稠密而不闭。

最后，有限字典缩放量化器是形如 $Q x = alpha(x) beta(x)$ 的映射，其中 $beta$ 的值域含于某个有限集；若存在 $delta > 0$ 使 $norm(x - Q x) <= (1 - delta) norm(x)$，则称它是线性压缩的。$bb(R)^d$ 上按坐标取三值的量化器 $Q x = norm(x)_infinity sigma(x)$ 以 $lr(\{ -1, 0, 1 \})^d$ 为字典，并以 $delta = 1 - sqrt(1 - 1 / d)$ 线性压缩。自适应矩方法的调度取步长 $alpha_t = alpha / sqrt(t)$、二阶矩参数 $theta_t = 1 - theta / t$，比值 $alpha_t / sqrt(1 - theta_t)$ 与 $t$ 无关；设 $N$ 为使 $theta_j < theta'$ 成立的最大指标，则 $j > N$ 时 $theta_j >= theta'$，且乘积 $product_(j = i + 1)^t theta_j$ 有形如 $C_1 theta'^(t - i)$ 的下界。常数视界调度是同一框架的特例。

== 稳健估计：Fréchet 中位数、保序回归与 James–Stein 收缩

设 $(X, d)$ 为伪度量空间，$mu$ 为 $X$ 上的测度，$x_1, dots, x_n in X$ 为有限样本。

#definition[总体与经验 Fréchet 集][
对 $q in bb(R)$，总体 $q$-Fréchet 目标函数为 $F_(mu,q)(x) = integral_X d(x,y)^q dif mu(y)$，其全局极小点集称为总体 $q$-Fréchet 集；$q = 1$ 时称为 Fréchet 中位数集，$q = 2$ 时称为 Fréchet 均值集。经验目标函数为 $F_n(y) = frac(1, n) sum_(k=1)^n d(y, x_k)^q$，其极小点集称为经验 $q$-Fréchet 集。
]

取 $mu$ 为样本的经验分布，则在开集可测的伪度量空间上 $F_(mu,q) = F_n$，两种极小点集也重合。极小点集沿双可测等距同构等变；有限非空伪度量空间上总体极小点集非空。若单点集可测，则点质量 $delta_a$ 的中位数集为 $lr(\{a\})$。在 $bb(R)$ 上的 Rademacher 分布下，Fréchet 均值唯一且等于 $0$，中位数集则为整个闭区间 $[-1, 1]$；在带 Hamming 度量的二元立方体上，对径样本的经验中位数集可以充满全空间。

经验几何中位数在有限维实赋范空间中总存在。下面的引理给出它的崩溃点。

#lemma[Minsker 崩溃引理][
设 $E$ 为实内积空间，$mu in E$，$y^*$ 为样本 $x_1, dots, x_n$ 的经验几何中位数，$C_alpha = frac(1 - alpha, sqrt(1 - 2 alpha))$，其中 $0 < alpha < 1/2$。若 $C_alpha r < norm(y^* - mu)$，则满足 $r < norm(x_k - mu)$ 的样本点所占比例大于 $alpha$。
]

#proof[把极小性 $sum_k norm(y^* - x_k) <= sum_k norm(mu - x_k)$ 与三角不等式结合，并按到 $mu$ 的距离是否超过 $r$ 把样本分为两组，即得所需的比例界。]

因此不超过 $alpha$ 比例的离群点无法把中位数推离 $mu$ 超过 $C_alpha r$。把样本分成 $K$ 组、各组取均值后再取几何中位数，则在仅有逐组超出概率的假设下可得到关于 $r$ 的指数型尾界。

区间回归中，目标值与预测区间的偏离由逐点带损失度量。

#definition[区间带超出损失][
对目标值 $y$ 与端点 $l <= u$，上超出量为 $op("max")(y - u, 0)$，下超出量为 $op("max")(l - y, 0)$，总超出量为二者之和；到最近端点的距离为 $op("min")(abs(y - u), abs(y - l))$。
]

总超出量恰在 $l <= y <= u$ 时为零；当 $l <= u$ 时它等于 $op("max")(op("max")(y - u, l - y), 0)$，在带外则等于到最近端点的距离，并可由端点距离的平方控制。对有限指标集，严格越界率是满足 $u_k < y_k$ 或 $y_k < l_k$ 的指标所占比例，它不超过把等号计入的弱越界率；样本均方根误差 $sqrt(frac(1, abs(s)) sum_(k in s) e_k^2)$ 在非空样本上为零当且仅当每个 $e_k$ 都为零。

保序回归是到单调锥的欧氏投影。设
$ cal(C)_m = lr(\{ x in bb(R)^m | x_1 <= dots <= x_m \}), quad cal(C)_(m,c) = lr(\{ x in cal(C)_m | forall i, c <= x_i \}). $
二者皆为非空闭凸集，故度量投影存在唯一，分别记为 $hat(y)$ 与 $hat(y)^(c)$。

#theorem[保序回归的表示与截断][
记 $bar(y)_(u,v) = frac(1, v-u+1) sum_(j=u)^v y_j$。则 $hat(y)_k = max_(u <= k) min_(v >= k) bar(y)_(u,v) = min_(v >= k) max_(u <= k) bar(y)_(u,v)$，并且 $hat(y)^(c)_i = op("max")(hat(y)_i, c)$；特别地，非负单调锥上的投影就是 $hat(y)$ 的逐坐标正部。
]

#proof[第一个等式来自 PAVA 的块结构：$hat(y)$ 在每个块上取块平均，块边界由相邻块平均的大小决定；第二个等式是同一块结构的 max–min 对偶形式。截断结论由投影的变分刻画与逐坐标截断的保序性得到。]

投影保持总和 $sum_i hat(y)_i = sum_i y_i$，满足正交恒等式 $sum_i hat(y)_i y_i = sum_i hat(y)_i^2$，且对任意函数 $g$，残差 $y - hat(y)$ 与 $g(hat(y))$ 正交；它关于 $y$ 逐坐标单调。若真实均值 $mu$ 单调而观测为 $mu + delta$，则对任意 $v >= k$ 有 $hat(mu + delta)_k - mu_k <= (mu_v - mu_k) + max_(u <= k) bar(delta)_(u,v)$，下界由对称方式给出。

Hudson 恒等式把自然指数族的得分写成微分形式。Hudson 指数族由支集开区间、正权函数 $a$、典范统计量 $b$、参数域与对数配分函数 $Lambda$ 给出，密度在支集上形如 $f_theta(x) = c(x) exp(theta b(x) - Lambda(theta))$，支集外为零。

#theorem[Hudson 得分恒等式][
对支集内每个 $x$，$(a f_theta)'(x) = (theta - x) f_theta(x)$。此外 $b$ 在支集上严格递增，其每个水平集在 $P_theta$ 下为零测集。
]

#proof[对密度求导并使用指数族中权、载体与典范统计量之间的关系即得微分恒等式；严格单调性与水平集的零测性由同一恒等式推出。]

单位方差 Gaussian 位置族（权为 $1$、典范统计量为 $x$）与固定速率的 Gamma 族都是它的特例，后者在 $theta = r^(-1)$ 时退化为速率 $r$ 的指数分布。由此得到 Hudson–Stein 分部积分：在适当可积性与端点消失的条件下，$integral (x - theta) g(x) dif P_theta = integral a(x) g'(x) dif P_theta$，对有界函数以及独立乘积测度有相应版本。指数分布说明权函数不可省去：取 $g(x) = exp(-x)$ 时两端分别为 $-1/4$ 与 $-1/2$，取 $g(x) = x^2$ 时分别为 $4$ 与 $2$。

在独立指数尺度分布的乘积下，极大似然估计的二次风险为 $sum_i theta_i^2$，维数至少为 $2$ 时 $norm(x)^(-1)$ 可积并有 Jensen 下界。对协方差为 $V$ 的多元 Gaussian，$integral norm(y - mu)^2 dif P_(mu,V) = op("tr")(V)$，有协方差加权的分部积分恒等式，且在 $V$ 正定、维数至少为 $2$ 时有 $integral norm(y)^(-1) dif P_(mu,V) >= (norm(mu) + sqrt(op("tr")(V)))^(-1)$。对 Hudson 族的独立乘积测度，典范范数平方 $S(x) = sum_i b(x_i)^2$ 的平方根倒数同样可积，并由两坐标的 AM–GM 控制给出上界。Gamma 分布的对数满足 $integral op("log") x dif P = psi(a) - op("log") r$ 与 $op("Var")(op("log") X) = psi_1(a)$，其中 $psi$ 与 $psi_1$ 为 digamma 与 trigamma 函数。digamma 的余项满足 $frac(1, 2x) < op("log") x - psi(x) < frac(1, 2x) + frac(1, 12x^2)$，并且 $x (op("log") x - psi(x))$ 在 $(0, infinity)$ 上严格凸且严格递减。

最后考虑正态均值估计的收缩。设 $P_mu$ 为 $bb(R)^p$ 上均值 $mu$、协方差为单位阵的 Gaussian 分布，James–Stein 估计量为 $hat(y) = (1 - frac(p - 2, norm(y)^2)) y$。

#theorem[Stein 风险恒等式与严格占优][
若 $p >= 3$，则对每个 $mu$，
$ integral norm(y - hat(y))^2 dif P_mu = p - (p - 2)^2 integral frac(1, norm(y)^2) dif P_mu < p , $
而 $p$ 正是恒等估计（即极大似然估计）的均方误差。
]

#proof[逐坐标的 Gaussian 分部积分给出 Stein 恒等式；把展开式中的交叉项用该恒等式改写即得风险表达式。又因 $p >= 3$ 时 $norm(y)^(-2)$ 可积且几乎处处为正，严格不等式成立。]

该估计量是奇函数，沿线性等距同构等变且可测，并在 $p >= 3$ 时属于 $L^2(P_mu)$。当 $mu = 0$ 时其均方误差恒为 $2$，协方差矩阵为 $frac(2, p)$ 倍的单位阵，与观测坐标的交叉协方差也为 $frac(2, p)$。位置族在二次均值意义下可微，得分算子 $v mapsto chevron.l v, y - mu chevron.r$ 是 $L^2$ 中的等距算子，Fisher 信息矩阵为恒等阵。此外，二次型的二阶矩为 $op("tr")(S) + norm(mu)^2$，方差为 $2 op("tr")(S^2) + 4 chevron.l mu, S mu chevron.r$；在各向同性情形，$norm(x)^(-2)$ 的期望有 Laplace 积分表示，且 $integral chevron.l x, A x chevron.r / norm(x)^4 dif P_0 = op("tr")(A) / (p (p - 2))$。

== 分位数回归、凸极小点极限与成对比较估计

Koenker 的检查损失是分位数回归的出发点。

#definition[检查损失与经验分位数损失][
设 $p, u in bb(R)$，令 $f_p (u) = max(p u, (p - 1) u) = p max(u, 0) + (1 - p) max(-u, 0)$。给定基函数 $b_j$、样本点 $t_k$ 与响应 $x_k$，经验分位数损失为
$ J_p (beta) = sum_k f_p (x_k - sum_j beta_j b_j (t_k)) . $
]

函数 $f_p$ 对任意 $p$ 凸、连续、次可加且正齐次；它处处非负当且仅当 $p in [0, 1]$，此时它是 $max(p, 1 - p)$-Lipschitz 的并满足 $f_(1 - p)(-u) = f_p (u)$；$p in (0, 1)$ 时仅在 $u = 0$ 处取零，$p = 1/2$ 时退化为 $abs(u)/2$。经验损失继承这些性质且关于观测 Lipschitz；若 $b_1$ 的基函数在样本点上均属于 $b_2$ 的线性张成，则关于 $b_2$ 的下确界不超过关于 $b_1$ 的下确界。

#theorem[线性规划等价][
设 $p in [0, 1]$。把每个残差拆成非负松弛之差 $x_k - sum_j beta_j b_j (t_k) = u_k^+ - u_k^-$，得到凸多面体可行域与线性目标 $L_p = sum_k (p u_k^+ + (1 - p) u_k^-)$。每个 $beta$ 与其典范松弛 $u_k^+ (beta) = max(x_k - sum_j beta_j b_j (t_k), 0)$ 一起可行且 $L_p = J_p (beta)$；对任意可行三元组
$ J_p (beta) <= L_p (u^+, u^-), quad L_p (u^+, u^-) - J_p (beta) = sum_k min(u_k^+, u_k^-), $
等号当且仅当松弛对典范时成立。因此可行三元组全局极小当且仅当 $beta$ 在全空间上全局极小 $J_p$，两者下确界相等。
]
#proof[一般可行松弛只是在典范松弛上叠加公共的非负分量，它对目标的贡献恰为 $sum_k min(u_k^+, u_k^-)$，故不会更小；两侧极小点通过典范松弛互相转化。]

三点样本 $(0, 1, 3)$ 的常数回归在 $p = 1/2$ 时唯一极小于 $beta = 1$，在 $p = 1/4$ 时极小移到 $beta = 0$；四点样本 $(0, 1, 2, 5)$ 在 $p = 1/4$ 时的极小集是闭区间 $[0, 1]$，可见该损失一般不严格凸。

渐近理论依赖凸函数列的极小点极限。Rockafellar 定理断言：$bb(R)^p$ 上的凸函数列逐点收敛于连续函数时，在每个闭球上一致收敛；把这一有限网格论证与依概率收敛结合，即得 Pollard 凸性引理：凸随机函数列逐点依概率收敛于连续的确定性极限时，收敛在每个闭球上一致依概率成立。

#theorem[凸极小点极限表示][
设凸随机函数 $Z_n$ 在 $bb(R)^p$ 上逐点满足
$ Z_n (delta) = - chevron.l delta, W_n chevron.r + frac(1, 2) chevron.l delta, A delta chevron.r + o_P (1), $
其中 $W_n$ 依概率紧，$A$ 正定。若 $hat(delta)_n = O_P (1)$ 且 $Z_n (hat(delta)_n) <= inf_delta Z_n + o_P (1)$，则 $hat(delta)_n - A^(-1) W_n$ 依概率趋于零。
]
#proof[Pollard 引理把逐点展开提升为闭球上的一致展开；二次型的极小点为 $A^(-1) W_n$，极小点附近目标值之差经径向凸性估计控制参数之差。]

在线性中位数回归中，这一框架经由 Knight 恒等式实现：
$ frac(1, 2)(abs(u - t) - abs(u)) = - t (frac(1, 2) - bb(1)_(u <= 0)) + integral_0^t (bb(1)_(u <= s) - bb(1)_(u <= 0)) dif s . $
设误差独立同分布且中位数为零，$D_(0, n) = n^(-1) sum_(i < n) x_i x_i^T$。归一化得分向量 $W_n = n^(-1/2) sum_(i < n) (frac(1, 2) - bb(1)_(epsilon_i <= 0)) x_i$ 的期望为零，二次型的期望为 $frac(1, 4) op("tr")(A D_(0, n))$；若 $D_(0, n)$ 收敛且 $max_(i < n) norm(x_i)/sqrt(n) -> 0$，则 $W_n$ 依分布收敛于中心高斯极限，缩放目标在闭球上一致地展开为二次型，代入 $ell_1$-极小点即得 Bahadur–Kiefer 表示。

离散分布上的二阶结构可以精确计算：设独立同分布的 $bb(N)$-值观测的分布函数为 $F_0$，行权满足 $sum_(i < n) d_(n, i)^2 = 1$ 与 $max_(i < n) d_(n, i)^2 -> 0$，则加权经验分布偏差的期望为零、协方差为 $min(F_0 (j), F_0 (k)) - F_0 (j) F_0 (k)$，截断 Cramér–von Mises 统计量的期望为 $sum_(k <= m) F_0 (k)(1 - F_0 (k))$。稳健性由 Hampel 的污染 $P_nu = (1 - nu) P_0 + nu delta_z$ 描述：影响函数是 $(T(P_nu) - T(P_0))/nu$ 在 $nu arrow.r 0^+$ 时的右极限，仿射积分泛函的影响函数为 $alpha (g(z) - integral g dif P_0)$。

概率预测的评估依赖恰当评分规则。

#definition[恰当评分规则][
设 $cal(Y)$ 为有限结果空间，$ell : (cal(Y) -> bb(R)) -> cal(Y) -> bb(R)$。对分布 $p, q$ 令期望得分 $S(ell; p, q) = sum_y q(y) ell(p, y)$、广义熵 $G(ell; q) = S(ell; q, q)$、得分散度 $D_ell (p parallel q) = S(ell; p, q) - G(ell; q)$。若恒有 $G(ell; q) <= S(ell; p, q)$，称 $ell$ 恰当；若等号仅在 $p = q$ 时成立，称严格恰当。
]

概率单纯形是闭的、凸的、紧的标准 Borel 空间，两点情形与 $[0, 1]$ 同胚。多类 Brier 损失的得分散度为 $frac(1, 2) sum_j (p(j) - q(j))^2$，$[0, infinity]$-值对数损失按广义熵与 Kullback–Leibler 散度分解，二者皆严格恰当；约定 $log 0 = 0$ 的实值对数损失只在正开单纯形上严格恰当。预测规则 $mu$ 称为自校准的，如果 $mu(X)$ 是 $Y$ 关于 $sigma(mu(X))$ 的条件期望；此时有全局平衡 $integral mu(X) dif P = integral Y dif P$ 及预测分布与响应分布间的凸序与鞅耦合，有限值域时只需逐纤维验证条件均值。

设胜权 $W_(i j) >= 0$，正强度 $pi_i$ 的 Bradley–Terry 对数似然为 $sum_(i, j) W_(i j) log(pi_i/(pi_i + pi_j))$，它对强度乘以正常数不变；在对数强度坐标下，负对数似然连续、凸且在平移下不变。

#theorem[Bradley–Terry 极大似然估计的存在唯一性][
设 $W$ 非负，且由 $W_(i j) > 0$ 定义的胜图强连通。则负对数似然在中心子空间 $lr({ theta | sum_i theta_i = 0 })$ 上有唯一极小点，等价地，存在唯一的满足 $pi_(i_0) = 1$ 的正极大似然强度，由 Zermelo–Ford 条件
$ sum_j W_(k j) = sum_j (W_(k j) + W_(j k)) frac(pi_k, pi_k + pi_j) $
刻画；任意两个正极大似然点相差一个正的常数倍。
]
#proof[梯度为零即 Zermelo–Ford 条件；强连通性排除平移之外的平坦方向，使目标在中心子空间上严格凸，锚定一个强度即固定平移。]

权序列逐点收敛于强连通的极限时，中心化估计序列收敛；两项的传递竞赛说明强连通性不可省略。

相邻类别模型是同一指数族框架下的单参数模型：$P_y (z) = exp(alpha_y + delta_y z) / sum_l exp(alpha_l + delta_l z)$，类别间的对数几率比关于 $z$ 仿射。期望得分 $G(z) = sum_l delta_l P_l (z)$ 满足 $G'(z) = sum_l P_l (z) (delta_l - G(z))^2$，故 $delta$ 取两个不同值时严格递增，负对数似然严格凸；斜率为常数时方差恒为零。更一般地，岭正则化成对比较目标
$ F(theta) = sum_(i, j) w_(i j) ell_(i j)(theta_i - theta_j) + frac(gamma, 2) norm(theta)^2 $
在权非负且各 $ell_(i j)$ 凸时是 $gamma$-强凸的并具有显式梯度；当 $gamma > 0$ 且各导数全局 Lipschitz 时有唯一无约束极小点，而 $gamma = 0$ 时常向量方向不改变差值 $theta_i - theta_j$，唯一性失效。

== 指数族与高斯过程

设 $(cal(X), cal(F))$ 为可测空间，$mu$ 为其上的测度，$a : cal(X) -> bb(R)$ 为非负可测的载体密度，$T : cal(X) -> bb(R)^q$ 为可测的充分统计量。对自然参数 $eta in bb(R)^q$，令
$ h_eta (x) = a(x) exp( sum_(j=1)^q eta_j T_j (x) ) , quad Z(eta) = integral h_eta dif mu , quad A(eta) = log Z(eta) . $

#definition[正则指数族][ 自然参数域是使 $h_eta$ 可积且 $Z(eta) > 0$ 的参数全体：
$ Omega = lr(\{ eta in bb(R)^q | h_eta in L^1 (mu) and Z(eta) > 0 \}) . $
对 $eta in Omega$，
$ dif P_eta = a(x) exp( sum_j eta_j T_j (x) - A(eta) ) dif mu $
是概率测度。记其均值参数为 $m_j (eta) = integral T_j dif P_eta$，协方差矩阵为
$ Sigma_(i j) (eta) = integral (T_i - m_i (eta)) (T_j - m_j (eta)) dif P_eta . $
若对每个 $eta in Omega$，线性组合 $sum_j y_j T_j$ 几乎必然为常数蕴含 $y = 0$，则称该族在 $Omega$ 上极小。 ]

#theorem[矩、凸性与加权极大似然][ 自然参数域 $Omega$ 是凸集。设 $U subset Omega$ 为开集，则 $Z$ 与 $A$ 在 $U$ 上按 Fréchet 意义可微，$nabla A(eta) = m(eta)$，且 $partial_i m_j (eta) = Sigma_(i j) (eta)$；$A$ 在开凸子集上为凸函数。若该族在开集 $U$ 上极小，则 $Sigma(eta)$ 在 $U$ 上正定，且 $m$ 在 $U$ 上单射。对带权样本 $lr((x_i, w_i))_(i in s)$，记 $bar(T)_j = (sum_(i in s) w_i T_j (x_i)) / (sum_(i in s) w_i)$，则加权对数似然与 $eta |-> sum_j eta_j bar(T)_j - A(eta)$ 只差一个与 $eta$ 无关的常数；在开凸子集 $U$ 上，$eta_0 in U$ 是它的极大点当且仅当 $m(eta_0) = bar(T)$，且这样的 $eta_0$ 唯一。 ]

#proof[ 开集上 $h_eta$ 的各阶多项式矩可积，故可在积分号下求导；极小性排除了退化方向，从而给出协方差矩阵的正定性与均值参数的单射性。极大似然的刻画是驻点条件，其余由 $A$ 的凸性得到。 ]

#example[Weibull 族与正态位置族][ 在正象限上取 $a(x) = product_(j=1)^d k_j x_j^(k_j - 1)$，$T_j (x) = x_j^(k_j)$，其中形状参数满足 $k_j > 0$。则独立 Weibull 分布落入上述指数族，其自然参数为 $eta_j = - lambda_j^(-k_j)$，落在开负象限中；在该象限上均值参数为 $-1 / eta_j = lambda_j^(k_j)$，协方差矩阵为对角阵，对角元为 $1 / eta_j^2$，且该族极小。在非负权重、总权为正且观测为正的条件下，加权极大似然的尺度参数为
$ lambda_j = lr(( (sum_(i in s) w_i x_(i j)^(k_j)) / (sum_(i in s) w_i) ))^(1 / k_j) , $
并且唯一。对一维正态位置族，取 $a(x) = (2 pi)^(-1/2) exp(- x^2 / 2)$，$T(x) = x$，则自然参数域为整个 $bb(R)$，$A(eta) = eta^2 / 2$，$P_eta$ 为方差为 $1$、均值为 $eta$ 的正态分布，均值参数为 $eta$，协方差为 $1$，且该族极小。 ]

设 $X$ 为指标集，$k : X times X -> bb(R)$ 为核，$Z = (z_i)_(i in I)$ 为有限节点族，$Y = (y_i)_(i in I)$ 为观测值。

#definition[高斯过程后验预测][ 记 $K_(Z Z) = (k(z_i, z_j))_(i j)$，$k_Z (x) = (k(z_i, x))_i$，并令 $tilde(K)_(Z Z) = K_(Z Z) + lambda^2 I$。后验均值、后验协方差核与后验方差分别为
$ mu(x) = lr(chevron.l k_Z (x), tilde(K)_(Z Z)^(-1) Y chevron.r) , $
$ k_(Z, lambda) (x, x') = k(x, x') - lr(chevron.l k_Z (x), tilde(K)_(Z Z)^(-1) k_Z (x') chevron.r) , quad sigma^2_(Z, lambda) (x) = k_(Z, lambda) (x, x) . $
对另一节点族 $Z'$，批量预测的均值为 $K_(Z' Z) tilde(K)_(Z Z)^(-1) Y$，协方差矩阵为 $K_(Z' Z') - K_(Z' Z) tilde(K)_(Z Z)^(-1) K_(Z Z')$。 ]

#theorem[后验协方差核的正定性][ 设 $k$ 半正定且 $lambda != 0$。则 $tilde(K)_(Z Z)$ 正定，后验协方差核 $k_(Z, lambda)$ 仍是 $X$ 上的半正定核，并且 $0 <= sigma^2_(Z, lambda) (x) <= k(x, x)$。若 $cal(H)_k$ 为以 $k$ 为再生核的 Hilbert 空间，$w(x) = tilde(K)_(Z Z)^(-1) k_Z (x)$，$r(x) = k(·, x) - sum_i w_i (x) k(·, z_i)$，则
$ k_(Z, lambda) (x, x') = lr(chevron.l r(x), r(x') chevron.r)_(cal(H)_k) , quad sigma^2_(Z, lambda) (x) = norm(r(x))^2_(cal(H)_k) + lambda^2 norm(w(x))^2_2 . $ ]

#proof[ 对任意非零系数 $c$ 有 $sum_(i j) c_i k(z_i, z_j) c_j + lambda^2 norm(c)^2_2 > 0$，故正则化 Gram 矩阵正定。后验核是增广节点集上联合 Gram 矩阵的 Schur 补，因此半正定；残差分解由再生性质直接展开。 ]

典型的协方差核都满足上述条件。平方指数核 $k_(lambda, beta) (x, y) = lambda exp(- norm(x - y)^2 / (2 beta^2))$ 在任意实内积空间上半正定（$lambda >= 0$，$beta != 0$），当 $lambda > 0$ 时在两两互异的节点上严格正定。各向异性版本 $k_phi (x, y) = exp(- sum_j phi_j (x_j - y_j)^2)$ 在 $phi_j > 0$ 时严格正定；若 $0 < phi_(1, j) <= phi_(2, j)$，则 $lr(( product_j sqrt(phi_(2, j) / phi_(1, j)) )) k_(phi_2) - k_(phi_1)$ 半正定。有理二次核 $lambda (1 + norm(x - y)^2 / (2 alpha beta^2))^(- alpha)$ 是平方指数核按 Gamma 分布的尺度混合，故在 $lambda > 0$、$alpha > 0$、$beta != 0$ 时严格正定，并在 $alpha -> infinity$ 时逐点收敛到平方指数核；它在一维网格上的单元平均可写成误差函数的闭式。对中心化二元高斯输入，误差函数激活给出反正弦核
$ kappa_"erf" (u, v, c) = 2 / pi arcsin(2 c / (sqrt(1 + 2 u) sqrt(1 + 2 v))) , $
线性整流激活给出
$ kappa_"ReLU" (u, v, c) = sqrt(u v) / (2 pi) (sin theta + (pi - theta) cos theta) , quad theta = arccos(c / sqrt(u v)) , $
阶梯激活给出 $(pi - theta) / (2 pi)$。把这些闭式逐元素作用在半正定矩阵上仍得到半正定矩阵，因而与任意半正定核复合仍给出半正定核。

#theorem[信息增益与自归一化集中][ 对零均值高斯过程回归，记 $M_x = K_x + sigma^2 I$，则后验均值为 $lr(chevron.l k_x (z), M_x^(-1) y chevron.r)$，后验方差为 $k(z, z) - lr(chevron.l k_x (z), M_x^(-1) k_x (z) chevron.r)$，有限样本信息增益为 $gamma(x) = 1/2 log op("det")(I + sigma^(-2) K_x)$。$gamma(x)$ 随样本逐点加入满足望远镜恒等式，并等于带噪观测与整条样本路径之间的互信息；记 $gamma_t$ 为它对 $t$ 点设计的上确界，则后验方差之和与预测带宽之和均由 $gamma_t$ 控制。若观测噪声条件 $R$-次高斯，则核化的自归一化二次型 $norm(epsilon)^2_2 - sigma^2 lr(chevron.l epsilon, M_x^(-1) epsilon chevron.r)$ 给出对任意时刻同时成立的置信界，其半径由信息增益与对数项控制。 ]

#proof[ 逐步递推由分块矩阵的 Schur 补公式给出；集中不等式由高斯混合指数过程构成的超鞅与相应的极大不等式得到。 ]

== 拟合优度、概率评分与层次聚类

设 $iota$ 为有限指标集，$s subset iota$ 为有限样本。实值轨道 $y : iota -> bb(R)$ 的样本均值记为 $overline(y)$。

#definition[拟合优度与概率评分][
  对预测轨道 $hat(y)$ 与参考轨道 $y$，残差平方和与总平方和分别为
  $ "RSS"(hat(y), y) = sum_(t in iota) (hat(y)_t - y_t)^2, quad "TSS"(y) = sum_(t in iota) (y_t - overline(y))^2, $
  方差解释率定义为 $ "VAF"(hat(y), y) = 1 - "RSS"(hat(y), y) / "TSS"(y) $，向量值与矩阵值轨道的相应指标逐分量、逐元素取值。对样本 $s$ 上的结果 $y$ 与概率预报 $p$，Brier 分数为 $ "BS"_s(y, p) = frac(1, abs(s)) sum_(i in s) (y_i - p_i)^2 $；对实数集合 $u$ 与观测 $y$，集合 CRPS 为
  $ "CRPS"_s(u, y) = frac(1, abs(s)) sum_(i in s) abs(u_i - y) - frac(1, 2 abs(s)^2) sum_(i in s) sum_(j in s) abs(u_i - u_j), $
  赋范空间上的能量分数把其中的绝对值换成范数。
]

以非负权重对两个评分块加权并按 $ell_1$ 范数归一化，得到复合 VAF 目标；去掉权重的非负性后它可以严格超过 $1$。相对参数误差有直接形式 $abs(1 - hat(theta) / theta)$ 及其尺度归一化变体。

#theorem[Brier 分数的分解与严格恰当性][
  设 $q$ 为真实成功概率、$p$ 为预报概率，则 $ q (1 - p)^2 + (1 - q) p^2 = q (1 - q) + (p - q)^2 $。对带非负权重 $mu$ 的有限样本，加权期望分数分解为不可约的 Bernoulli 不确定度 $sum_(i in s) mu_i q_i (1 - q_i)$ 与加权校准惩罚 $sum_(i in s) mu_i (p_i - q_i)^2$ 之和；因此如实预报使期望分数最小，等号成立当且仅当在每个正权重点上有 $p_i = q_i$。
]
#proof[展开平方并逐项比较即得分解；各平方项非负给出极小性，等号情形由平方项为零读出。]

当结果与预报都取值于 $[0, 1]$ 时，样本 Brier 分数不超过 $1$，且为零当且仅当两者逐点一致；以 $1/2$ 为阈值的分类准确率满足 $1 - 4 "BS"_s(y, p) <= "Acc"$。成对比较中，正逆序选择的一致率为 $1$ 当且仅当逐对一致；顺序不变的选择恰有一半次序选中第一选项，若正逆序选择概率之和为 $1 + 2 delta$，则期望选择率为 $1/2 + delta$。

#theorem[CRPS 的积分表示与恰当性][
  对可积的概率测度 $mu$ 与实数 $y$，
  $ "CRPS"(mu, y) = integral_(bb(R)) (F_mu(x) - bb(1)_(x >= y))^2 dif x = bb(E)_mu [abs(X - y)] - frac(1, 2) bb(E)_(mu times.o mu) [abs(X_1 - X_2)], $
  且该值为零当且仅当 $mu = delta_y$。对两个可积概率测度 $mu, nu$，有
  $ bb(E)_nu ["CRPS"(mu, Y) - "CRPS"(nu, Y)] = integral_(bb(R)) (F_mu(x) - F_nu(x))^2 dif x, $
  故真实分布使平均分数最小，等号成立当且仅当 $mu = nu$。
]
#proof[积分表示由分布函数的分层积分恒等式在上下两尾分别展开得到；零点刻画与严格恰当性则由被积函数平方的非负性推出。]

集合 CRPS 不超过平均绝对误差，等号当且仅当成员全相同；它为零当且仅当所有成员都等于观测值。预测区间加宽时经验覆盖率单调不减，覆盖率与名义水平之差的均方误差正是以名义水平为结果的 Brier 分数。能量分数在一维实直线上与 CRPS 重合，在一般赋范空间上介于 $frac(1, abs(s)^2) sum_(i in s) norm(x - u_i)$ 与平均范数误差之间。经验平方能量距离等于两个集合平均能量分数之差的两倍；欧氏范数是条件负定的，故该距离非负，且为零当且仅当两者的经验分布相同。

#proposition[正交标架对齐与 Khmaladze 变换][
  设 $H$ 为实内积空间。等长向量 $u, v$ 所确定的、关于 $bb(R)(u - v)$ 的正交补的反射是线性等距同构并把 $u$ 送到 $v$；对相异单位向量有
  $ R_(u, v) x = x - frac(lr(chevron.l u - v, x chevron.r), 1 - lr(chevron.l u, v chevron.r)) (u - v). $
  递归复合反射得到的 $W_(b, c)$ 把一组标准正交 $p$ 元组 $c$ 逐项送到另一组 $b$，并保持与两者正交的向量不动，正交残差算子在它之下交织。若概率测度 $F$ 与 $G$ 互为绝对连续，则 $phi mapsto sqrt(frac(d F, d G)) phi$ 是 $L^2(F)$ 到 $L^2(G)$ 的线性等距同构；把它与互换根似然元和常数函数的反射复合，再接上标架对齐，即得 Khmaladze-2 变换，它在零均值子空间上诱导线性等距同构并可搬运任意 Hilbert 基。
]
#proof[反射把 $u - v$ 变为 $v - u$ 并在正交补上恒等；递归中每一步只改变当前方向而保持已对齐的向量。测度论部分由 Radon–Nikodym 导数平方根的等距性与反射的保范性得到。]

#theorem[完全连接层次聚类][
  设 $d$ 为对称相异度，$t$ 为良构的二元层次树，其每个合并节点的高度等于左右子树叶集之间的完全连接距离。则阈值 $h$ 处的切割给出叶集的一个聚类划分，切割随 $h$ 增大而加细，且当 $h >= 0$ 时每个切割簇的直径不超过 $h$。共形距离 $u_t(x, y)$，即分离 $x$ 与 $y$ 的最低合并节点的高度，满足超度量不等式
  $ u_t(x, z) <= max(u_t(x, y), u_t(y, z)), $
  且 $u_t(x, y) <= h$ 当且仅当 $x$ 与 $y$ 落在同一切割簇中。
]
#proof[切割的划分性质与加细性对树作归纳即可；直径界与超度量不等式由合并高度的单调性与完全连接距离的取大结构得到。]

完全连接距离满足递推 $D(A union B, C) = max(D(A, C), D(B, C))$，且不超过逐对距离之和；有限簇族中总存在使 $D$ 最小的不同簇对，故贪心合并总是可行的。

#theorem[岭惩罚逻辑回归][
  设 $E$ 为实内积空间，$sigma(t) = 1 / (1 + e^(-t))$。Bernoulli 负对数似然 $ell(y, eta) = -y eta + log(1 + e^eta)$ 关于 $eta$ 严格凸，其导数为 $sigma(eta) - y$，二阶导为 $sigma(eta)(1 - sigma(eta)) > 0$；当 $y in (0, 1)$ 时其唯一极小点为 $log(y / (1 - y))$。对有限样本与协变量 $a_i in E$，岭惩罚经验风险
  $ L(theta) = sum_(i in s) ell(y_i, lr(chevron.l a_i, theta chevron.r)) + frac(rho, 2) norm(theta)^2 $
  在 $rho > 0$ 时是 $rho$-强凸的，其梯度为 $sum_(i in s) (sigma(lr(chevron.l a_i, theta chevron.r)) - y_i) a_i + rho theta$，梯度映射是 $(frac(1, 4) sum_(i in s) norm(a_i)^2 + abs(rho))$-Lipschitz 的；故它在非空紧凸集上有唯一极小点，在 Hilbert 空间中无约束极小点唯一且由梯度为零刻画。
]
#proof[严格凸性由二阶导恒正得到，与仿射映射复合保持凸性，再加二次项即得强凸性；梯度公式直接求导，Lipschitz 界来自 $sigma$ 的 $1/4$-Lipschitz 性。条件 $rho > 0$ 是尖锐的，取零时在单位盒上即可出现多个极小点。]

配对二元预测中，两种不一致情形计数之差等于经验分类准确率之差乘以样本量。精确 McNemar 检验的双侧 $p$ 值为 $min(1, 2 bb(P)(X <= min(b, c)))$，其中 $X$ 服从参数为 $b + c$ 与 $1/2$ 的二项分布；它等于 $1$ 当且仅当 $abs(b - c) <= 1$。对观测计数 $N_i$、样本量 $n$ 与原假设概率 $p_i$，Pearson 统计量 $X^2 = sum_i frac((N_i - n p_i)^2, n p_i)$ 等于经验分类测度相对于原假设分布的卡方散度。

== 高维统计：限制等距性质、正则化估计与极小极大下界

设 $J$ 为有限指标集，$A$ 为 $m times n$ 实矩阵。向量 $v in bb(R)^J$ 称为 $s$-稀疏的，若它在一个基数不超过 $s$ 的子集之外为零；对 $T subset J$，记 $v_T$ 为 $v$ 在 $T$ 上的坐标限制。

#definition[限制等距性质与限制正交性质][称 $A$ 具有阶 $s$、常数 $delta >= 0$ 的限制等距性质，若对每个 $s$-稀疏向量 $v$ 都有 $ (1 - delta) norm(v)_2^2 <= norm(A v)_2^2 <= (1 + delta) norm(v)_2^2 $。称 $A$ 具有阶 $(s, s')$、常数 $theta >= 0$ 的限制正交性质，若对支集不相交、基数分别不超过 $s$ 与 $s'$ 的向量 $u, v$ 都有 $ abs((chevron.l A u, A v chevron.r)) <= theta norm(u)_2 norm(v)_2 $。]

两条性质对稀疏阶数与常数都单调，限制等距性质蕴含同常数的限制正交性质，实矩阵与复矩阵的情形可以统一表述。若 $A$ 具有阶 $s$、常数 $delta < 1$ 的限制等距性质，$T$ 的基数不超过 $s$ 且 $v$ 支于 $T$，则
$ norm((A^top A v)_T - v)_2 <= delta norm(v)_2 , $
列子矩阵 $A_T$ 满列秩，并且
$ norm((A_T^top A_T)^(-1))_2 <= 1 / (1 - delta) ; $
与限制正交性质合用，可得 Schur 补的强制性下界及其逆的谱范数界。列正交的矩阵是等距的，因而对任意阶数与常数满足限制等距性质。

#theorem[高斯矩阵的限制等距性质][存在普适常数 $C, c > 0$，使当 $1 <= s <= n$、$0 < delta < 1$ 且 $ C delta^(-2) s log(e n / s) <= d $ 时，元素独立同分布于标准正态分布的 $d times n$ 矩阵按 $1 / sqrt(d)$ 缩放后，以至少 $1 - 2 exp(- c delta^2 d)$ 的概率具有阶 $s$、常数 $delta$ 的限制等距性质。]

#proof[对每个 $s$ 维坐标子空间的单位球面取半径 $delta / 9$ 的网，用正态投影的尾部界控制固定方向上的二次型，再对网与全部 $s$ 元支集作并界。]

若 $d < s$，则任何 $d times n$ 矩阵都不具有阶 $s$、常数小于 $1$ 的限制等距性质，故维数条件不可再省。另一类例子来自伯努利设计：把独立同分布、参数为 $q$ 的伯努利元素中心化并按 $sqrt(|m| q (1 - q))$ 缩放，所得矩阵以高概率满足加性限制特征值条件，其交叉 Gram 残差由双侧 Bernstein 型尾部界控制。

覆盖与链式估计是上述结论的组合工具。体积论证给出有限维赋范空间闭球的内部 $epsilon$-网，其基数不超过 $ lr((1 + 2 R / epsilon))^d $；乘积网格给出 $ell^1$ 立方体的网；秩不超过 $k$ 的矩阵在 Frobenius 范数下的覆盖数由正交分解控制。有限分布上的 top-$s$ 经验半范数配合 Maurey 覆盖，可使 $sqrt(k) B_1^I$ 的网熵界为 $ (k / epsilon^2) log(3 m / s) log(2 abs(I) + 1) $，从而避免 $log m$ 的过采样因子；有界 Riesz 系统的二进壳多桶链式界给出同样的结论。矩阵情形有对应的低秩限制等距性质，它保证秩不超过 $r$ 的两个矩阵的像近似正交，误差为 $delta norm(M_1)_F norm(M_2)_F$。

#theorem[限制等距性质下的稀疏恢复][设 $A$ 具有阶 $2s$、常数 $delta < sqrt(2) - 1$ 的限制等距性质，$z$ 为 $s$-稀疏向量，$y$ 满足 $norm(y - A z)_2 <= eta$。若 $hat(z)$ 在所有与 $y$ 相容的向量中使 $ell^1$ 范数最小，则 $norm(hat(z) - z)_2$ 被 $eta$ 与最佳 $s$ 项逼近的 $ell^1$ 误差控制，常数只依赖于 $delta$。无噪声时，若存在对偶证书在支集上与 $op("sgn")(z)$ 一致且其上确界范数严格小于 $1$，则 $z$ 是基追踪的唯一极小点。]

#proof[第一个断言由支集限制的 Gram 扰动界与分壳能量不等式按标准论证得到；第二个断言是凸对偶的直接应用。]

最佳 $s$ 项逼近 $v_s$ 在 $ell^1$ 与 $ell^2$ 两种范数下都最优；若 $v$ 的绝对值按递减重排满足幂律衰减，则 $ norm(v - v_s)_1 <= R s^(1 - 1 / p) / (1 / p - 1) $。对一般感知矩阵，Gram 矩阵与恒等矩阵的谱距离小于 $1$ 时，$A^top A$ 可逆且其逆的算子范数不超过 $ (1 - r)^(-1) $；行欧氏范数或逐元素相干性给出的阈值条件保证硬阈值与正交匹配追踪每一步都选中真实支集。

#definition[惩罚函数与近端收缩算子][标量软阈值算子为 $ S_lambda(x) = max(x - lambda, 0) - max(-x - lambda, 0) $；弹性网惩罚为 $ P_gamma(w) = gamma abs(w) + (1 - gamma) w^2 / 2 $，其近端算子为 $ S_(gamma lambda)(h) / (hat(q) + lambda (1 - gamma)) $；加权组 lasso 范数为 $ Omega(x) = sum_(g in G) w_g norm(x_g) $，对偶范数为 $ Omega^*(z) = max_(g in G) norm(z_g) / w_g $；SCAD 惩罚的导数为 $ p'_(lambda, a)(abs(theta)) = min(lambda, max(a lambda - abs(theta), 0) / (a - 1)) $。]

#theorem[正则化估计的变分刻画与误差界][设 $lambda >= 0$。软阈值算子满足 $S_lambda(x) = 0$ 当且仅当 $abs(x) <= lambda$，且是 $theta |-> (x - theta)^2 / 2 + lambda abs(theta)$ 的唯一极小点，逐坐标的向量版本在 $ell^2$ 范数下同样成立。对加权组 lasso，逐块软阈值 $cal(T)_tau(v) = max(1 - tau / norm(v), 0) v$ 极小化 $u |-> sum_(g in G) norm(u_g - v_g)^2 / 2 + lambda Omega(u)$。若 Lasso 的极小点满足一阶最优性条件，且不可表条件以余量 $rho$ 成立，则在噪声相关性不超过适当阈值时，符号支撑被精确恢复；组 lasso 估计在限制强凸条件下满足由活跃组上的兼容常数给出的误差界。]

#proof[近端刻画由次梯度条件逐坐标或逐块验证；支撑恢复由一阶最优性给出的增量恒等式与不可表条件构造原始-对偶见证；误差界则在兼容锥上把 Bregman 余项与对偶范数控制结合起来。]

软阈值算子还是强非扩张的，并在 $abs(w) <= lambda$ 时给出逐点理想适应界 $abs(S_lambda(theta + w) - theta) <= min(abs(theta), 2 lambda)$。弹性网近端算子关于 $h$ 为奇函数，Lipschitz 常数为 $(hat(q) + lambda (1 - gamma))^(-1)$，且当 $lambda -> 0$ 时趋于 $h / hat(q)$。SCAD 惩罚在 $abs(theta) <= lambda$ 时等于 $lambda abs(theta)$，在 $abs(theta) >= a lambda$ 时等于 $(a + 1) lambda^2 / 2$，其局部二次近似在锚点处相切并全局优超原惩罚，故相应的优超-极小化算法单调下降；参数条件 $a > 2$ 是不可省的。矩阵回归方面，约束岭目标在非空闭凸集上存在唯一极小点，并由一阶变分条件刻画；无约束情形下 Moore–Penrose 最小二乘解是所有极小点中 Frobenius 范数最小者，Gram 矩阵强制时估计误差具有 $O(M^(-1/2))$ 与 $O(M^(-1))$ 型的非渐近速率，并在总体强制性下依概率相合。图形 lasso 的目标在正定锥上严格凸，其极小点由完整的 KKT 条件刻画，互不相干条件下的原始-对偶见证给出支撑恢复。

#theorem[信息论极小极大下界][记 $cal(R)(ell, P)$ 为损失 $ell$、观测核 $P$ 下取遍所有随机化估计的极小极大风险。若两个参数在损失下 $L$-分离，则
$ (L / 2) max(1 - sqrt(op("KL")(P_(theta_0), P_(theta_1)) / 2), 0) <= cal(R)(ell, P) ; $
若有限集合 $S$ 两两 $L$-分离，且各 $P_theta$ 相对锚定测度 $Q$ 的 KL 散度不超过 $beta$，则
$ L max(1 - (beta + log 2) / log abs(S), 0) <= cal(R)(ell, P) . $
对满足对称性与三角不等式的半度量损失，$alpha$-分离的中心给出 $alpha / 2$-分离的损失结构，故同样的界适用；超立方体结构给出形如 $ (m / 2^(s + 1)) alpha gamma $ 的 Assouad 型下界，似然比形式则给出错判概率与矩风险的界。]

#proof[多事件 KL 不等式的变分形式与二元熵形式给出 Fano 型界；两点情形归结为 Le Cam 的检验论证；超立方体情形按坐标翻转分解损失，并用 Pinsker 不等式控制相邻分布的总变差；似然比形式由测度变换直接得到。]

这些下界的分离集由显式构造给出：二元 Varshamov–Gilbert 填充保证存在基数至少为 $2^(M/8)$、两两 Hamming 距离大于 $M / 8$ 的码字集合，超立方体网格的中心两两相距至少 $2h$，而以这些中心为支集的 Hölder 尖峰组合给出两两 $L^2$ 分离的函数族。常数观测信道给出严格正的下界，无噪声恒等信道则给出零风险的反例，说明分离与信息量条件不可省。在 $d$ 维高斯序列模型中，硬稀疏 $ell^0$ 球上的平方误差极小极大风险被 $epsilon^2 s log(e d / s)$ 的常数倍上下夹住，弱稀疏球上则有相应的非渐近上界。

== 高维统计中的非渐近堆积、集中与稀疏估计

设 $d, s, N$ 为自然数且 $N >= 1$。在字母表 $\{0, 1, dots, N\}^d$ 上以 Hamming 距离为度量。

#definition[稀疏词与稀疏 Hamming 球][
记非零坐标恰有 $s$ 个的词所成的集合为
$ cal(S)_(d, s, N) = lr(\{ u in \{0, 1, dots, N\}^d | abs("supp"(u)) = s \}) $.
则 $abs(cal(S)_(d, s, N)) = binom(d, s) N^s$。以 $u$ 为心、半径为 $r$ 的稀疏球是 $cal(S)_(d, s, N)$ 中与 $u$ 相距不超过 $r$ 的词所成的集合；当 $r <= d$ 时，它的基数不超过 $binom(d, r) (N + 1)^r$。
]

一般地，在带有对称距离的有限集 $U$ 上，若每个半径为 $r$ 的闭球至多含 $B$ 个元素，则贪心选取给出基数至少为 $abs(U)/B$ 的 $r$-分离子集。把它用于上面的体积界，并注意对 $r <= s <= d$ 有
$ frac(binom(d, s), binom(d, r)) >= lr(( (d - s) / s ))^(s - r) $
以及 $frac(N^(s - r), 2^r) <= frac(N^s, (N + 1)^r)$，即得

#theorem[稀疏向量的指数堆积][
设 $1 <= s$，$2 s <= d$，$4 <= N$。则 $cal(S)_(d, s, N)$ 中存在非空子集 $A$，其元素两两 Hamming 距离严格大于 $s/2$，且
$ log abs(A) >= frac(s, 2) log frac(d, 2 s) + frac(s, 4) log N. $
]

#proof[
贪心地取词并删去以它为心、半径为 $s/2$ 的稀疏球，直到取尽；所得集合的基数至少为稀疏词总数与球体积上界之比。代入 $r = s/2$ 处的二项式比下界与字母表比下界后取对数即可。
]

把符号向量 $u |-> d^(-1/2) (plus.minus 1, dots, plus.minus 1)$ 映入单位球面，其距离平方为 $4 rho(u, v)/d$。以 $u_0$ 为参照的 Hamming 偏差和是参数为 $d/4$ 的次高斯变量，故半径为 $d/8$ 的 Hamming 球在均匀测度下的概率不超过 $exp(-frac(9, 32) d)$；在布尔立方体上作贪心堆积再经上述映射送入球面，得到

#corollary[单位球面上的指数堆积][
对每个 $d >= 1$，$bb(R)^d$ 的单位球面上存在 $M >= 2$ 个单位向量 $v_1, dots, v_M$，两两距离大于 $1/sqrt(2)$，且
$ log M >= frac(9, 32) d. $
]

下面转向随机向量的集中。设 $E$ 为实内积空间。随机向量 $Z : Omega -> E$ 称为参数为 $c >= 0$ 的次高斯随机向量，如果对每个 $u in E$ 与每个 $t in bb(R)$，
$ bb(E) exp(t lr((chevron.l u, Z chevron.r))) <= exp(frac(c norm(u)^2 t^2, 2)). $
该性质对参数单调，并对线性等距同构、数乘以及独立和封闭，独立和的参数为各参数之和。

#theorem[欧氏范数的集中][
设 $Z : Omega -> bb(R)^d$ 是概率空间上参数为 $c > 0$ 的次高斯随机向量。则对每个 $t >= 0$，
$ bb(P) lr(\{ norm(Z)_2 >= t \}) <= 5^d exp(-frac(t^2, 8 c)), $
并且 $bb(E) norm(Z)_2 <= 2 sqrt(2 c d log 5)$。
]

#proof[
取单位球面的 $1/2$-网，则任一向量的范数不超过 $2$ 乘以它在该网上的最大内积，而体积论证给出至多 $5^d$ 个网点的覆盖。对这些方向的内积应用单侧 Chernoff 界并取并界，再对尾部积分。
]

同一机制给出有限极大不等式：若 $X_1, dots, X_n$ 是参数为 $c$ 的次高斯随机变量，则 $bb(E) max_i X_i <= sqrt(2 c log n)$，且事件 $max_i abs(X_i) <= sqrt(2 c (log(2 n) + delta))$ 的概率至少为 $1 - exp(-delta)$。

在矩阵层面，接口是 Orlicz 范数。若 $norm(lr((chevron.l u, X chevron.r)))_(psi_2) <= K$ 对单位球面上一切 $u$ 成立，则 $X$ 平方可积且 $norm(bb(E)[X X^T])_op <= (log 2) K^2$；对独立样本 $X_1, dots, X_n in bb(R)^d$，以至少 $1 - 2 exp(-d)$ 的概率有
$ norm(frac(1, n) sum_(i = 1)^n X_i X_i^T)_op <= 288 K^2 lr(( 1 + sqrt(frac(d, n)) + frac(d, n) )). $
其证明用到 $psi_1$ 乘积不等式、次指数的 Bernstein 型尾界，以及由低秩二次型控制过渡到算子范数的极化。对称矩阵的算子范数可在单位球面的 $eta$-网上取值，并由逐坐标的二进逼近选出可测的最高单位特征向量。此外，若 $norm(A_0^(-1)) norm(A - A_0) <= 1/2$，则 $A$ 可逆且 $norm(A^(-1)) <= 2 norm(A_0^(-1))$。

最后考虑设计矩阵 $X in bb(R)^(M times J)$、真值 $theta^*$ 与观测 $y = X theta^* + w$。记
$ norm(X v)_n^2 = frac(1, abs(M)) sum_(i in M) (X v)_i^2, $
Lasso 目标为 $frac(1, 2 abs(M)) sum_(i in M) (y_i - (X theta)_i)^2 + lambda norm(theta)_1$。对支集 $S$ 与 $alpha > 0$，相容锥为
$ cal(C)(S, alpha) = lr(\{ Delta | norm(Delta_(S^c))_1 <= alpha norm(Delta_S)_1 \}) $；
称 $X$ 在 $(S, alpha)$ 上满足常数 $phi$ 的相容条件，如果对一切 $Delta in cal(C)(S, alpha)$ 有 $phi norm(Delta_S)_1^2 <= abs(S) norm(X Delta)_n^2$。限制特征值条件 $kappa norm(Delta)_2^2 <= norm(X Delta)_n^2$（$Delta in cal(C)(S, alpha)$）蕴含同一常数的相容条件。

#theorem[Lasso 的确定性预言不等式][
设 $theta^*$ 在 $S$ 外为零，$lambda > 0$，且对每个 $j in J$ 有
$ abs(frac(1, abs(M)) sum_(i in M) w_i X_(i, j)) <= frac(lambda, 2). $
若 $X$ 在 $(S, 3)$ 上满足常数 $phi > 0$ 的相容条件，则每个 Lasso 极小点 $hat(theta)$ 都满足
$ norm(X (hat(theta) - theta^*))_n^2 <= frac(9 abs(S) lambda^2, phi), $
并有相应量级的 $ell_1$ 误差界。
]

#proof[
将极小点处的目标值与真值处比较得基本不等式；对偶范数条件把噪声项控制为 $frac(lambda, 2) norm(hat(Delta))_1$，从而误差落在相容锥 $cal(C)(S, 3)$ 中，且 $norm(X hat(Delta))_n^2 + lambda norm(hat(Delta))_1 <= 4 lambda norm(hat(Delta)_S)_1$。在锥上用相容条件估计 $norm(hat(Delta)_S)_1$ 即得结论。
]

若噪声独立且为参数 $sigma^2$ 的次高斯变量、各列的平方范数不超过 $C^2$，取 $lambda = 2 C sqrt(2 sigma^2 (log(2 abs(J)) + delta) / abs(M))$，则上述假设以由 $delta$ 控制的高概率成立。

#remark[加权与复情形的变体][
以 $sum_(j in S) w_j^2 <= k$ 取代 $abs(S) <= s$ 得到加权限制等距性质；它对权重预算与畸变单调，并在单位权重时退化为通常的限制等距性质。有界正交系的蒙特卡洛采样矩阵在样本量满足相应下界时以高概率满足该性质，两点 Walsh 系上取 $m = 1$ 的反例说明样本量下界不可省略。在复数情形，稀疏单位球在行最大半范数下的覆盖数由体积论证与 Maurey 经验网给出，多尺度 Dudley 界控制行平方模长剖面的经验 Rademacher 复杂度，而复限制等距性质只需在可数稠密网（因而只需在有限网）上验证。加权 Lasso 在加性限制特征值条件 $kappa_2 norm(x)_2 - kappa_1 norm(x)_1 <= norm(A x)_2$ 下有相应的确定性预言界，而限制等距性质推出该条件。
]

== 稳健 M 估计的可微性、Stein 恒等式与高维渐近

设 $rho : bb(R) -> bb(R)$ 为凸函数，$G in bb(R)^(n times p)$ 为设计矩阵，$epsilon in bb(R)^n$ 为噪声向量。经验 M 估计的目标函数为
$ L(h) = frac(1, n) sum_(i=1)^n rho lr((epsilon_i - (G h)_i)) $
其岭正则化形式为 $L_mu(h) = L(h) + frac(mu, 2) norm(h)^2$。当 $mu > 0$ 且 $rho$ 可微时，$L_mu$ 有唯一全局极小点 $h_mu(epsilon, G)$，其一阶最优性条件为 $G^top psi(epsilon - G h_mu) = n mu h_mu$，其中 $psi = rho'$ 逐坐标作用；无正则化时右端为零。

#lemma[余强制性][若 $psi$ 单调且为 $L$-Lipschitz，则对任意 $u, v in bb(R)^n$ 有 $norm(psi(u) - psi(v))^2 <= L chevron.l psi(u) - psi(v), u - v chevron.r$，其中 $psi$ 按坐标作用。]

#proof[把一维的 Baillon–Haddad 不等式逐坐标相加即可。]

上述不等式是稳定性的基础：若 $rho'$ 为 $1$-Lipschitz，则 $epsilon mapsto psi(epsilon - G h_mu)$ 是 $1$-Lipschitz 映射；结合极小点的唯一性，还得到 $norm(h_0 - h_mu)^2 <= norm(h_0)^2 - norm(h_mu)^2$，其中 $h_0$ 为无正则化极小点。逐坐标的标量近端算子 $op("prox")_(kappa rho)(x)$ 是 $u mapsto frac((x-u)^2, 2) + kappa rho(u)$ 的唯一极小点，由次梯度条件 $x - op("prox")_(kappa rho)(x) in kappa partial rho(op("prox")_(kappa rho)(x))$ 刻画，并且关于 $x$ 非扩张；当 $rho$ 为 $L$-Lipschitz 时其残差绝对值不超过 $kappa L$。对 $kappa abs(u)$，近端算子即软阈值，其残差为截断函数；单位尺度的 Huber 损失给出处处可微的得分 $psi(x) = min(1, max(-1, x))$，其导数为 $1$-Lipschitz 且满足 $psi(x)^2 + psi'(x) >= 1$（$abs(x) != 1$）。

设 $mu_phi$ 为密度 $x mapsto op("exp")(-phi(x))$（关于 Lebesgue 测度）的概率测度，$mu_phi^(times n)$ 为其乘积测度。当 $phi$ 二阶连续可微且 $phi''$ 有界时，边界项在无穷远处消失，从而成立一阶分部积分公式
$ integral phi'(x) g(x) dif mu_phi(x) = integral g'(x) dif mu_phi(x) $
对有界 $C^1$ 函数与有界 Lipschitz 函数均适用；取 $g = phi'$ 得 Fisher 信息恒等式 $integral (phi')^2 dif mu_phi = integral phi'' dif mu_phi$，并推出得分零均值。逐坐标叠加并再作一次分部积分，得到乘积测度下的二阶 Stein 恒等式：光滑有界向量场的情形给出 $E[(chevron.l z, f(z) chevron.r - op("div") f(z))^2] = E[norm(f(z))^2 + norm(J f(z))_F^2]$，有界 Lipschitz 向量场的情形给出相应的显式 $O(n)$ 矩界。标准高斯矩阵 $G$ 满足算子范数二阶矩界 $E[norm(G)_op^2] <= 1 + 2(n + p)$。

#theorem[M 估计量的几乎处处可微性][设 $mu > 0$，$rho$ 凸且可微，$rho'$ 有界并为 $1$-Lipschitz。则 $(epsilon, G) mapsto h_mu(epsilon, G)$ 在几乎处处的 $(epsilon, G)$ 处 Fréchet 可微；在这些点上，$rho'$ 在每个残差坐标处可微。记 $D = op("diag")(rho''(epsilon - G h_mu))$，$A_mu = (G^top D G + n mu I)^(-1)$，则对 $epsilon$ 的导数为 $A_mu G^top D$，对 $G$ 的第 $(i, j)$ 个元素的方向导数为 $rho'(r_i) A_mu e_j - rho''(r_i) (h_mu)_j A_mu G^top e_i$，其中 $r = epsilon - G h_mu$。]

#proof[残差映射 $epsilon mapsto epsilon - G h_mu$ 有全局 Lipschitz 的左逆，故把 $rho'$ 的不可微点拉回为零测集；Rademacher 定理给出可微性，隐函数定理与链式法则给出显式公式。]

得分残差映射的导数为 $V_mu = D - D G A_mu G^top D$。当 $0 <= d_i <= 1$ 且正则化参数为正时，$V_mu$ 对称半正定，$0 <= op("tr") V_mu <= n$ 且 $norm(V_mu)_op <= 1$；对应的投影型矩阵满足 $op("tr") H_mu >= n - p$，由此得到确定性的迹下界。

#theorem[高斯卡方矩不等式][设 $f : bb(R)^(n times p) -> bb(R)^n$ 局部 Lipschitz，$norm(f) <= 1$，且各偏导平方可积。则成立 $L^2$-梯度形式的高斯卡方矩不等式：对标准高斯矩阵 $G$，$p norm(f(G))^2$ 与 $sum_j (chevron.l f(G), G_(dot, j) chevron.r - partial_j f_j(G))$ 的中心化平方差的期望有显式上界。]

#proof[先用径向截断与磨光把 $f$ 化为有界 $C^2$ 向量场，在该情形下对每个列方向应用二阶 Stein 恒等式并求和，再用控制收敛取极限。]

该不等式对一对局部 Lipschitz 映射还有无尺度的比值形式，光滑情形与局部 Lipschitz 情形分别给出。

现转向比例渐近的非线性 M 估计系统。设 $Z$ 为标准正态变量，$W$ 为与 $Z$ 独立的噪声，分布为 $F$，$gamma in (0, 1)$ 为纵横比。称 $(alpha, kappa)$ 为系统的正解，若 $alpha, kappa > 0$ 且
$ alpha^2 gamma = E[(alpha Z + W - op("prox")_(kappa rho)(alpha Z + W))^2], quad alpha gamma = E[(alpha Z + W - op("prox")_(kappa rho)(alpha Z + W)) rho'(alpha Z + W)] $
（在不可微点以次梯度距离代替）。系统的解由凸凹鞍点势
$ Psi(alpha, beta) = E[M_rho(alpha Z + W; alpha / beta) - rho(W)] - frac(alpha beta gamma, 2) $
的驻点刻画，其中 $M_rho$ 为标量 Moreau 包络；$beta$ 的最优值 $beta^*(alpha) = sup lr(\{ beta > 0 : alpha^2 gamma <= R(alpha, beta) \})$ 存在、唯一、连续且不超过 $1 \/ sqrt(gamma)$，$R$ 为近端残差平方的期望。约化剖面 $g(alpha) = Psi(alpha, beta^*(alpha))$ 在 $(0, infinity)$ 上凸，并在非退化条件下于小 $alpha$ 处取负值。

#theorem[系统的存在唯一性与定位][对任意 $gamma in (0, 1)$，在仅要求 $rho$ 凸、$1$-Lipschitz 且在 $0$ 处唯一取极小的条件下，非线性 M 估计系统存在唯一正解 $(alpha, kappa)$；并且存在只依赖于 $gamma$ 的常数 $c in (0, 1)$，使解被绝对尾分位数给出的显式界定位。对可微、有界得分且噪声无原子的损失，经透视缩放 $rho_lambda(x) = lambda^2 rho(x / lambda)$ 后有 $O(lambda^2 + 1)$ 型的风险界。]

#proof[由 $g$ 的凸性、$beta^*$ 的严格单调性与边界极限，先得到解的存在；凸性中的二次缺陷给出唯一性；定位界由鞍点势的线性下界与分位数强制性推出。]

两个假设均不可去：若 $W = 0$ 几乎必然，则系统无正解；若 $gamma = 1$，即使噪声为非退化高斯，系统也无正解。

#corollary[凸高斯极小极大定理的 M 估计形式][设 $p_n \/ n -> gamma in (0, 1)$，$mu_n -> 0$，$sigma_n -> 0$，设计矩阵与噪声独立，噪声为 $epsilon_i = delta_i + sigma_n z_i$。则岭正则化经验 M 估计量的极小值与极小点按适当尺度收敛到非线性系统唯一正解所给出的量。]

#proof[以中心化经验损失构造凸凹的 Moreau–Gordon 辅助核，用 Sion 极小极大定理给出原始与对偶两侧的界，再对乘积测度应用弱大数定律与高斯比较不等式，最后用系统解的严格全局极小性把两侧夹紧。]

最后考虑压缩感知一侧的受限正交性。称矩阵 $A$ 满足阶 $(s, t)$、常数 $theta >= 0$ 的受限正交性，若对支集不相交的 $s$-稀疏向量 $u$ 与 $t$-稀疏向量 $v$ 有 $abs((chevron.l A u, A v chevron.r)) <= theta norm(u)_2 norm(v)_2$。该性质关于 $(s, t)$ 对称，并对阶数与常数单调；列正交矩阵以常数 $0$ 满足它。若 $A$ 满足阶 $s + t$、常数 $delta$ 的受限等距性质，则它满足同常数的 $(s, t)$ 受限正交性，此即 Candès–Tao 极化。矩阵的 $ell_1$-相干函数 $mu_1(k)$ 定义为对 $i$ 与不含 $i$ 的 $k$ 元集合 $S$ 取 $sum_(j in S) abs((chevron.l A_(dot, i), A_(dot, j) chevron.r))$ 的上确界，它非负，且 $mu_1(0) = 0$。

== 受限等距常数、约束基追踪与 Vapnik–Chervonenkis 维数

设 $cal(F)$ 是论域 $alpha$ 上的集合族。对 $S subset alpha$，称 $cal(F)|_S = lr(\{ F inter S | F in cal(F) \})$ 为 $cal(F)$ 在 $S$ 上的迹；若它等于 $S$ 的幂集，则称 $S$ 被 $cal(F)$ 打散。实轴上的闭半射线族 $lr(\{ (-infinity, a] | a in bb(R) \})$ 提供了这类集合族的基本例子。

#definition[Vapnik–Chervonenkis 维数][集合族 $cal(F)$ 的 Vapnik–Chervonenkis 维数 $op("VC")(cal(F))$ 是被 $cal(F)$ 打散的有限集合的最大基数；若被 $cal(F)$ 打散的集合可以任意大，则记 $op("VC")(cal(F)) = infinity$。]

记 $Pi_cal(F)(n)$ 为 $cal(F)$ 在 $n$ 元集合上所取迹的最大基数，称为增长函数；它关于 $n$ 单调不减，且不超过 $2^n$。组合上的关键是 Pajor 引理：有限集合族中被打散的子集个数至少与族本身的基数同阶，即若 $cal(F)$ 是有限集合 $X$ 上的集合族，则 $cal(F)$ 打散的子集个数不少于 $abs(cal(F))$。

#theorem[Sauer–Shelah–Perles 定理][若 $op("VC")(cal(F)) = d < infinity$，则对每个 $n >= d$ 有
$ Pi_cal(F)(n) <= sum_(i=0)^d binom(n, i). $]

证明是对 $n$ 与 $d$ 的归纳：把 $cal(F)$ 分成不含 $x$ 的集合族与含 $x$ 的集合族删去 $x$ 后所得的集合族，后者的 Vapnik–Chervonenkis 维数至多为 $d-1$；两个迹的规模相加，再代入二项式系数的递推即得所述界。

设 $J$ 为非空有限指标集，$x in bb(R)^J$。除通常的 $norm(dot)_p$ 范数外，记 $M(x) = max_(j in J) abs(x_j)$ 与 $m(x) = min_(j in J) abs(x_j)$。由 Cauchy–Schwarz 不等式，$0 <= norm(x)_2 - norm(x)_1 \/ sqrt(abs(J))$，且等号当且仅当各坐标的绝对值相等。

#theorem[$norm(dot)_2$–$norm(dot)_1$ 离散度不等式][
$ norm(x)_2 - frac(norm(x)_1, sqrt(abs(J))) <= frac(sqrt(abs(J)), 4)(M(x) - m(x)), $
且等号情形可由各坐标绝对值的分布完全刻画。]

证明的要点是把坐标按绝对值排序，并把 $norm(x)_2^2$ 与 $norm(x)_1^2 \/ abs(J)$ 的差改写为坐标对之差的平方和，再以最大与最小绝对值之差控制；等号情形则要求坐标绝对值的分布取到相应的极端构型。

由 Hölder 对偶 $abs(lr(chevron.l u, v chevron.r)) <= norm(u)_infinity norm(v)_1$ 立得 $norm(x)_2 <= norm(x)_1 \/ sqrt(abs(J)) + sqrt(abs(J)) \/ 4 norm(x)_infinity$。对块 $B subset J$，若 $abs(B) = s$，则
$ norm(x_B)_2 <= frac(norm(x_B)_1, sqrt(s)) + frac(sqrt(s), 4)(max_(j in B) abs(x_j) - min_(j in B) abs(x_j)); $
若 $abs(B) < s$，把块补零到 $s$ 个坐标后得到 $norm(x_B)_2 <= frac(norm(x_B)_1, sqrt(s)) + frac(sqrt(s), 4) max_(j in B) abs(x_j)$。

设 $Phi in bb(R)^(m times n)$。

#definition[受限等距常数与受限正交常数][$k$-受限等距常数 $delta_k(Phi)$ 是使
$ (1 - delta) norm(c)_2^2 <= norm(Phi c)_2^2 <= (1 + delta) norm(c)_2^2 $
对一切 $k$-稀疏向量 $c in bb(R)^n$ 成立的最小 $delta >= 0$。$(k, k')$-受限正交常数 $theta_(k, k')(Phi)$ 是使
$ abs(lr(chevron.l Phi c, Phi c' chevron.r)) <= theta norm(c)_2 norm(c')_2 $
对一切支集不交的 $k$-稀疏 $c$ 与 $k'$-稀疏 $c'$ 成立的最小 $theta >= 0$；该下确界可以取到。]

于是对 $k$-稀疏 $c$ 有 $sqrt(1 - delta_k(Phi)) norm(c)_2 <= norm(Phi c)_2 <= sqrt(1 + delta_k(Phi)) norm(c)_2$。两个常数都非负，$theta_(k, k') = theta_(k', k)$，且各自关于稀疏阶单调；$Phi$ 的列标准正交时 $theta_(k, k')(Phi) = 0$。Candès–Tao 的基本关系是 $theta_(k, k') <= delta_(k + k')$ 与 $delta_(k + k') <= theta_(k, k') + max\{delta_k, delta_(k')\}$。

#theorem[受限正交常数的精细界][对正整数 $k, k' >= 1$，
$ delta_(k + k')(Phi) <= theta_(k, k')(Phi) + frac(k delta_k(Phi) + k' delta_(k')(Phi), k + k'), $
并有以几何平均权重 $2 sqrt(k k') \/ (k + k')$ 代替上述加权平均的变形。若 $1 <= k' <= s$，则平方根提升不等式 $theta_(k, s)(Phi) <= sqrt(frac(s, k')) theta_(k, k')(Phi)$ 成立。]

特别地 $delta_(4 k) <= 3 delta_(2 k)$，而对 $k >= 1$ 有 $delta_(3 k) <= frac(1, 3) delta_k + (sqrt(2) + frac(2, 3)) delta_(2 k)$。分块形式给出 $theta_(k, sum_(i in I) s(i)) <= sqrt(sum_(i in I) theta_(k, s(i))^2) <= sqrt(sum_(i in I) delta_(k + s(i))^2)$。

最后考虑约束极小化。设 $cal(B) subset bb(R)^m$，约束 $norm(dot)_1$ 极小化程序要求 $hat(beta)$ 满足 $y - Phi hat(beta) in cal(B)$，并对一切满足 $y - Phi gamma in cal(B)$ 的 $gamma$ 有 $norm(hat(beta))_1 <= norm(gamma)_1$。取 $cal(B) = \{0\}$ 得无噪基追踪；取 $cal(B) = lr(\{ z | norm(z)_2 <= epsilon \})$ 得基追踪去噪；取 $cal(B) = lr(\{ z | norm(Phi^top z)_infinity <= lambda \})$ 得 Dantzig 选择器。三者是同一程序的特例，$epsilon = 0$ 时去噪情形退化为无噪情形。

#theorem[极小元的存在性与零空间锥界][若 $cal(B)$ 是闭集且存在可行点，则约束 $norm(dot)_1$ 极小化程序有解。特别地，$y$ 属于 $Phi$ 的列空间时无噪基追踪有解，残差球或相关约束非空时去噪与 Dantzig 情形分别有解。若 $norm(hat(beta))_1 <= norm(beta)_1$ 且 $beta$ 在 $Omega$ 外为零，则 $h = hat(beta) - beta$ 满足 $norm(h_(Omega^c))_1 <= norm(h_Omega)_1$。]

证明的要点是取可行点 $beta_0$，可行集与 $norm(dot)_1 <= norm(beta_0)_1$ 的交是非空紧集，连续函数 $norm(dot)_1$ 在其上取到最小值。锥界则由 $norm(beta)_1 - norm(hat(beta))_1 <= norm(h_Omega)_1 - norm(h_(Omega^c))_1$ 得出。

若 $beta$ 是 $k$-稀疏的，$norm(hat(beta))_1 <= norm(beta)_1$，$k <= k_1$ 且 $8(k_1 - k) <= k_2$，则 $h$ 可分解为 $h = h_(S_0) + sum_(B in cal(L)) h_B$，其中 $abs(S_0) <= k_1$，每块 $abs(B) <= k_2$ 且与 $S_0$ 不交，尾部满足由零空间锥界给出的 $norm(dot)_1$ 控制；具体地，若 $Omega$ 是 $beta$ 的支集、$abs(Omega) <= k$，而 $T$ 是由 $abs(h_j)$ 最大的 $min(k, n)$ 个坐标组成的集合，则 $norm(h_(T^c))_1 <= norm(h_T)_1$。这一分解的代价是尾块上的离散度项，其系数为 $sqrt(k_2) \/ 4$；尾块全为单点时该项消失，常数改进为 $sqrt(k)$。若进一步 $sum_(B in cal(L)) norm(h_B)_2 <= c norm(h_(S_0))_2$，则 $norm(Phi h)_2$ 可由 $norm(h_(S_0))_2$ 乘以一个由受限等距常数、受限正交常数与 $c$ 表达的显式因子自下控制，从而把极小化误差的估计归结为头块上的 $norm(dot)_2$ 范数。

== 多决策假设检验与推断模型

设参数空间为 $Theta$，样本空间为 $Omega$，$(P_theta)_(theta in Theta)$ 为概率测度族。多决策检验程序 $delta : Omega -> D$ 对每个决策 $d in D$ 指派一个被拒绝的参数子集 $R_d subset.eq Theta$；拒绝 $R$ 即拒绝一切非空且包含于 $R$ 的假设，而 $R$ 的补集被隐含地接受。逐点扩大被拒绝的集合只会增大误拒概率；功效关于非空假设反单调，并随被拒绝集合的扩大而增大。

#definition[多决策检验的有效性与功效][
称 $delta$ 在水平 $alpha$ 下有效，若对每个 $theta in Theta$ 都有
$ P_theta(lr(\{ omega | theta in R_(delta(omega)) \})) <= alpha. $
对假设 $H subset.eq Theta$，程序在 $theta$ 处的功效是
$ P_theta(lr(\{ omega | H subset.eq R_(delta(omega)) \})). $
]

对实值概率测度，严格下尾概率与分布函数处处相等当且仅当该测度无原子。设 $mu_0$ 对称、无原子且分布函数严格递增，记其 $u$-分位数为 $q_u$。则 $F(-x) = 1 - F(x)$，$F(0) = 1/2$，且 $q_(1-u) = -q_u$；特别地中位数为 $0$。此时等尾双侧 $p$ 值为 $2(1 - F(abs(t)))$，它等于 $mu_0(lr(\{ x | abs(t) <= abs(x) \}))$。

#theorem[方向性三决策检验的有效性][
设 $T : Omega -> bb(R)$ 为检验统计量，$mu_0$ 为它在参考值 $theta_0$ 处的参考律，$0 < alpha < 1$。Kaiser 规则在 $T < q_(alpha/2)$ 时拒绝上假设 $theta >= theta_0$，在 $T > q_(1 - alpha/2)$ 时拒绝下假设 $theta <= theta_0$，其余情形不作拒绝。若 $mu_0$ 无原子，则该规则在 $theta_0$ 处的误拒概率恰为 $alpha$；若 $T$ 的分布随 $theta$ 随机单调，则它在所有参数值处有效。Jones–Tukey 规则由两个水平 $alpha$ 的单侧检验并列而成：当 $0 < alpha <= 1/2$ 时，它在 $theta != theta_0$ 处的误拒概率不超过 $alpha$，而在 $theta_0$ 处恰为 $2 alpha$，因而在整个参数空间上不具有水平 $alpha$ 的有效性。
]
#proof[
两个尾事件的概率给出误拒概率；随机单调性把偏离参考值一侧的尾概率压到 $alpha/2$（或 $alpha$）以下，参考值处的等式则由无原子性与分位数的定义得出。
]

#theorem[枢轴置信区间与检验的对偶][
设估计量为 $hat(theta)$，标准误 $"se" > 0$，枢轴量 $(hat(theta) - theta)/"se"$ 服从 $mu_0$。则等尾 $(1 - gamma)$ 枢轴置信区间
$ [hat(theta) - "se" q_(1 - gamma/2), hat(theta) + "se" q_(1 - gamma/2)] $
非空，并随 $gamma$ 增大而收缩；它覆盖真参数的概率恰为 $1 - gamma$。此外，$theta_0$ 落在该区间之外当且仅当水平 $alpha$ 的等尾双侧检验在 $(hat(theta) - theta_0)/"se"$ 处拒绝；$theta_0$ 严格位于区间右侧当且仅当 Kaiser 规则拒绝上假设。
]
#proof[
对称性使上下端点具有相同的形式；覆盖率由枢轴量的分布直接算出；对偶性只是把 $abs((hat(theta) - theta_0)/"se")$ 与 $q_(1 - alpha/2)$ 相比较。
]

中心与非中心的 Student $t$ 分布均无原子，关于非中心参数反射对称，其分布函数与内部分位数随非中心参数严格单调。单位方差正态位置模型给出典型例子：Kaiser 程序在参考值处误拒概率恰为 $alpha$ 且全局有效，Jones–Tukey 程序在参考值处误拒概率为 $2 alpha$，因而失效。

#definition[焦点映射与信念函数][
设辅助空间为 $U$。焦点映射 $Phi$ 对样本 $x$ 与辅助元 $u in U$ 给出参数焦点集 $Phi_x(u) subset.eq Theta$；断言 $A subset.eq Theta$ 的 $a$-事件为
$ U_A(x) = lr(\{ u in U | Phi_x(u) subset.eq A \}). $
预测随机集 $cal(S)(omega) subset.eq U$ 关于概率测度 $P_Omega$ 的信念函数与似然函数分别是
$ "bel"_x(A) = P_Omega(lr(\{ omega | cal(S)(omega) subset.eq U_A(x) \})), quad "pl"_x(A) = 1 - "bel"_x(A^c). $
]

预测随机集的可容许性要求其支撑集含空集与全集并构成包含链。此时信念函数满足普遍上界 $"bel"_x(A) <= P_U(U_A(x))$。由实值函数 $h$ 的次水平集生成的随机集 $cal(S)_h(u) = lr(\{ u' | h(u') <= h(u) \})$ 是可容许的典型例子，并且在无原子阈值处有闭式 $"bel"_x(A) = P_U(h < c)$。

#theorem[频率校准与后选择覆盖][
称推断模型 $(P_Omega, Phi, cal(S))$ 关于抽样族 $P_X$ 是频率校准的，若对任意断言 $A$、任意 $theta in.not A$ 与 $alpha in (0,1)$ 都有
$ P_X(theta)(lr(\{ x | 1 - alpha <= "bel"_x(A) \})) <= alpha. $
则对 $theta in A$ 有 $P_X(theta)(lr(\{ x | "pl"_x(A) < 1 - alpha \})) <= alpha$；特别地，单点似然区域 $Pi_x(alpha) = lr(\{ theta | alpha < "pl"_x(lr(\{ theta \})) \})$ 是 $(1 - alpha)$ 置信区域。对任意指标化的投影族与任意依赖数据的模型选择，投影后的参数值仍以不低于 $1 - alpha$ 的概率被相应的区域覆盖。
]
#proof[
把校准条件用于补集即得似然函数的对偶形式；置信区域是取 $A = lr(\{ theta \})$ 的特例；后选择情形只需对选择事件与投影纤维取并，再应用同一校准不等式。
]

可能性轮廓是取值于 $[0,1]$ 且上确界为 $1$ 的函数 $q$，其可能性测度 $overline(Pi)_q(H) = sup_(theta in H) q(theta)$ 对并取极大值，对偶的必然性测度 $underline(Pi)_q(H) = 1 - overline(Pi)_q(H^c)$ 对交取极小值。

#theorem[可能性信度集与 Choquet 积分][
设 $q$ 为可测的可能性轮廓，可能性信度集为
$ cal(C)(q) = lr(\{ Q | Q "为概率测度且" forall H, Q(H) <= overline(Pi)_q(H) \}). $
则 $cal(C)(q)$ 非空且凸，且在任意可测事件 $H$ 上其上概率恰好等于 $overline(Pi)_q(H)$。对非负可测函数 $g$，
$ sup_(Q in cal(C)(q)) integral g dif Q = integral_0^1 sup_(theta : q(theta) > s) g(theta) dif s, $
右端即可能性 Choquet 积分。
]
#proof[
上界由逐层表示与 $Q(lr(\{ theta | q(theta) > s \})) <= 1 - s$ 得到；反向不等式靠在截断重标度的轮廓上取点质量与尾部测度的凸组合逼近。
]

概率到可能性的变换 $pi_(P,f)(z) = P(lr(\{ w | f(w) <= f(z) \}))$ 总把 $P$ 包含进信度集，并在与 $f$ 共单调的轮廓中给出最小的信度集；Zadeh 扩张原理沿映射保持可能性测度、必然性测度与 Choquet 积分。

其余结论归入同一视角：若可容许随机集的支撑包含全部 $a$-事件，则它对相应断言最优；效率比较等价于信念分布的一阶随机占优。校准的下概率模型与协调轮廓模型不会产生错误置信，而精确概率模型在 $Q_x(lr(\{ theta \})) = 0$ 时必在 $theta$ 处对 $lr(\{ theta \})^c$ 产生错误置信。先验混合的 Bayes 因子在次概率密度族下是 e-变量。此外，广义 Neyman–Pearson 引理断言，当随机化检验类的矩像闭且凸、目标矩落在其内部时，最优检验存在并由未定乘子刻画；Stein 引理的逆给出简单二元检验中错误概率与 KL 散度的非渐近与渐近下界。

== 保序回归与线性模型的最小二乘理论

设 $iota$ 为有限指标集，$X$ 为带偏序的集合，$x : iota -> X$ 为指标映射。函数 $f : iota -> bb(R)$ 称为关于 $x$ 反序，若 $x_i <= x_j$ 蕴含 $f_j <= f_i$；保序函数则满足相反的不等式。

#definition[序锥与加权最小二乘估计][
给定严格正权重 $w : iota -> bb(R)$ 与响应 $z : iota -> bb(R)$，加权平方损失为 $cal(L)(w, z, f) = sum_j w_j (z_j - f_j)^2$。反序锥 $cal(A)_x$ 由全体反序函数组成。反序最小二乘估计 $hat(f)$ 是该损失在 $cal(A)_x$ 上的唯一极小元，等价地是 $z$ 在 $cal(A)_x$ 上的加权 $L^2$ 投影；保序最小二乘估计由 $z$ 与 $-z$ 的符号对偶给出。
]

记 $cal(U)_x(j)$ 为含 $j$ 的诱导上集族，$cal(L)_x(j)$ 为含 $j$ 的诱导下集族，$W(S) = sum_(i in S) w_i$，$bar(z)_S = (sum_(i in S) w_i z_i) / W(S)$，$L_xi = lr(\{ i | hat(f)_i = xi \})$。

#theorem[水平集校准与极小极大表示][
对每个水平 $xi$ 有 $bar(z)_(L_xi) = xi$，且对每个 $j$ 有
$ hat(f)_j = max_(U in cal(U)_x(j)) min_(L in cal(L)_x(j)) bar(z)_(U inter L) $ .
]
#proof[投影的变分不等式给出残差与锥的极锥的内积非正；把它限制在水平集上即得加权平均等于水平值，再对上集与下集取极值便得到极小极大公式。]

残差满足 $sum_j w_j (z_j - hat(f)_j) phi(hat(f)_j) = 0$，其中 $phi$ 为任意实函数；估计量关于 $z$ 逐点单调，并在 $L^infinity$ 范数下非扩张。在线性序 $iota = lr(\{0, dots, m - 1\})$ 上，极小极大公式具体化为相邻违背者池化算法：自左向右扫描单点块，一旦相邻块均值违反单调性便合并为以加权平均为均值的块。由此得到的分块唯一，即任何给出同一估计且块均值严格递减的连续分块都与它相同，其取值恰为反序最小二乘估计；若估计在某个有序区间分划的每一块上为常数，则它等于块均值的加权反序回归的展开。保序情形由符号对偶得到。

#theorem[Bregman 散度的最优性][
设 $s subset bb(R)$ 为凸集，$phi$ 在 $s$ 上凸且可微，且 $z_j in s$。对任意取值于 $s$ 的保序函数 $g$，
$ sum_j w_j lr(( phi(z_j) - phi(hat(f)_j) - phi'(hat(f)_j) (z_j - hat(f)_j) )) <= sum_j w_j lr(( phi(z_j) - phi(g_j) - phi'(g_j) (z_j - g_j) )) $ .
若 $phi$ 严格凸，则等号成立当且仅当 $g$ 就是保序最小二乘估计。
]
#proof[由极锥变分不等式，对每个 $j$ 取 $phi'(hat(f)_j)$ 方向的分量作比较，再按权重求和。]

取 $phi(u) = u^2$ 回到平方损失，取 $phi(u) = -log u$ 则得到 QLIKE 损失；凸性假设不可去掉。

线性模型部分在有限维内积空间中展开。

#definition[设计矩阵与最小二乘估计][
设 $X in bb(R)^(iota times kappa)$，$y in bb(R)^iota$。Gram 矩阵 $G(X) = X^top X$，残差平方和 $cal(L)(X, y; beta) = sum_i (y_i - (X beta)_i)^2$，估计量 $hat(beta) = G(X)^(-1) X^top y$，残差 $hat(e) = y - X hat(beta)$，帽子矩阵 $H(X) = X G(X)^(-1) X^top$。
]

#theorem[正规方程与投影结构][
若 $G(X)$ 可逆，则 $hat(beta)$ 是 $cal(L)(X, y; beta)$ 关于 $beta$ 的唯一全局极小元，且 $G(X) hat(beta) = X^top y$，$X^top hat(e) = 0$；对任意 $beta$ 有
$ cal(L)(X, y; beta) = cal(L)(X, y; hat(beta)) + norm(X(beta - hat(beta)))^2 $ .
矩阵 $H(X)$ 是到 $X$ 的列空间的正交投影，$norm(y)^2 = norm(X hat(beta))^2 + cal(L)(X, y; hat(beta))$。把 $top$ 换成共轭转置、把 $bb(R)$ 换成 $bb(C)$ 后结论不变。
]
#proof[把目标函数在 $hat(beta)$ 处展开，交叉项由正规方程消去；唯一性来自 $G(X)$ 的正定性。]

Gram 矩阵对称半正定，其核与 $X$ 的核相同，可逆当且仅当 $X$ 列满秩；最小残差能量等于 $norm((I - H(X)) y)^2$，并随列空间的扩大单调不增。

#theorem[分块回归的 Frisch--Waugh--Lovell 定理][
设 $lr([X_0, X_1])$ 列满秩，$M(X_1) = I - H(X_1)$。则
$ hat(beta)_0 = (X_0^top M(X_1) X_0)^(-1) X_0^top M(X_1) y $ ，
全模型残差等于 $M(X_1) y$ 对 $M(X_1) X_0$ 回归的残差，$G(lr([X_0, X_1]))^(-1)$ 的左上块为 $(X_0^top M(X_1) X_0)^(-1)$。
]
#proof[对分块正规方程左乘 $M(X_1)$，消去 $X_1$ 的系数即得；残差恒等式与 Schur 补恒等式由同一次消元给出。]

若两块正交，则加入 $X_1$ 不改变 $X_0$ 的系数，部分正交条件可推广到三块。固定截距的回归归结为对 $y - a$ 的普通最小二乘，但此时残差之和不必为零；一元回归给出斜率 $op("Cov")_n(x, y) / op("Var")_n(x)$ 与 $R^2 = rho^2$。部分 $R^2$ 对列的包含单调。

#proposition[广义 Mallows 准则的无偏性][
设 $Y$ 与 $tilde(Y)$ 独立，均值 $mu$、协方差 $sigma^2 I$。对任意权矩阵 $M$ 与线性估计矩阵 $B$，记 $norm(z)_M^2 = z^top M z$，则
$ C_p(M, B, hat(sigma)^2; Y) = norm(B Y - Y)_M^2 + hat(sigma)^2 op("tr")(M(B + B^top)) $
是样本外预测风险 $bb(E)[norm(tilde(Y) - B Y)_M^2]$ 的无偏估计，只要 $hat(sigma)^2$ 可积且无偏。
]

协方差为正定矩阵 $Omega$ 时，广义最小二乘估计无偏，并在一切线性无偏估计中协方差最小；线性约束 $R beta = r$ 下的解有闭式，其残差平方和超出无约束的部分恰为 Wald 统计量，相应的 $F$ 统计量在正态模型下服从 Fisher--Snedecor 分布。杠杆值 $h_i = H(X)_(i i)$ 满足 $0 <= h_i <= 1$ 且 $sum_i h_i = |kappa|$；异方差稳健的三明治协方差 $(X^top X)^(-1) M^((m)) (X^top X)^(-1)$，其中 $M^((m))_(a b) = sum_i (1 - h_i)^(-m) hat(e)_i^2 X_(i a) X_(i b)$，对称半正定，且对角元随 $m$ 不减。对簇抽样序列，经验 Gram 矩阵依元素收敛到可逆矩阵且扰动与设计正交时，合并最小二乘估计几乎必然并依概率收敛到真值；秩亏重参数化下可识别的线性泛函仍然一致。给定控制变量对 $d$ 与 $y$ 的决定系数上界，$d$ 的系数在一切控制变量子集上的取值落入一个由有理包络给出的闭区间，且端点可达。

在正态线性模型 $Y = mu + sigma U$ 中，嵌套子空间上的投影平方比服从 Fisher--Snedecor 分布，残差方向服从正交补上的均匀球面分布并与充分统计量独立，投影差的线性二次型有 Chernoff 型指数尾界。标准高斯向量夹角余弦的平方服从 Beta 分布，由此得到球冠概率的上下界与子空间能量比的尾界。学生 $t$ 临界值与正态临界值关于显著性水平严格递减，并随自由度趋于无穷收敛到正态临界值。有效自由度 $op("df")(g) = sigma^(-2) sum_i op("Cov")(Y_i, g_i(Y))$ 对最小二乘拟合算子等于预测变量的个数。

== 多重检验、协方差校准与低次似然比

设 $iota$ 为有限假设指标集，$cal(X)$ 为可测空间，$(H_i)_(i in iota)$ 为零假设族，其中每个 $H_i$ 是 $cal(X)$ 上概率测度的集合。给定测度 $mu$，真零假设集为 $H_0(mu) = lr(\{ i in iota | mu in H_i \})$，其补集为真备择集。对选择集 $S subset.eq iota$，错误发现数为 $abs(S inter H_0(mu))$，错误未发现数为 $abs(H_0(mu)^c without S)$；二者分别除以 $op("max")(abs(S), 1)$ 与 $op("max")(abs(H_0(mu)^c), 1)$ 得错误发现比例与错误未发现比例，它们关于 $mu$ 的积分即错误发现率与错误未发现率，二者之和为联合检验风险。

#definition[同时置信包络与相干性][
设 $V$ 为 $iota$ 的子集到 $bb(N)$ 的函数。若对每个 $mu in cal(F)$，事件
$ lr(\{ x | forall S subset.eq iota, V_x(S) >= abs(S inter H_0(mu)) \}) $
可测且其 $mu$-测度至少为 $1 - alpha$，则称 $x mapsto V_x$ 为族 $cal(F)$ 上水平 $alpha$ 的同时错误发现置信包络。称 $V$ 为相干包络，若它是次可加插值算子
$ S mapsto op("min")_(U subset.eq iota) lr(( V(U) + V(S without U) )) $
的不动点。
]

在归一化 $V(emptyset) = 0$ 下，相干性等价于单调性与次可加性，也等价于对不交的 $S_1, S_2$ 有 $V(S_1) <= V(S_1 union S_2) <= V(S_1) + V(S_2)$。插值算子逐点不增且不幂等，但迭代至多 $sum_S V(S)$ 次即稳定为 $V$ 的最大相干下界。由二值局部检验族经闭检验得到的包络——对每个 $A$ 先取局部检验在 $A$ 的所有超集上的最小值，再取使该最小值为零的 $A subset.eq S$ 的最大基数——总是相干的，并在真零假设集上的局部检验水平为 $alpha$ 时给出水平 $alpha$ 的同时覆盖。

图形化检验把局部水平与转移系数编码为活跃集上的有向加权图。

#theorem[图形化检验的正则性与加权子图不变性][
设检验图在活跃集 $A$ 上具有局部水平 $alpha_l >= 0$ 与转移系数 $g_(l k) >= 0$，满足 $sum_(l in A) alpha_l <= alpha$ 且每行转移系数之和不超过 $1$。拒绝活跃节点 $j$ 后，对 $l, k in A without \{j\}$，$l != k$，令
$ alpha_l' = alpha_l + alpha_j g_(j l), quad g_(l k)' = frac(g_(l k) + g_(l j) g_(j k), 1 - g_(l j) g_(j l)) $。
则更新后的图仍为同一水平 $alpha$ 的正则检验图。对非负权重 $w$ 与活跃集 $I$，取
$ alpha_l = frac(w_l, sum_(r in I) w_r) alpha, quad g_(l k) = frac(w_k, sum_(r in I without \{l\}) w_r) $
所得的加权 Bonferroni 图是正则的，且拒绝 $j in I$ 后恰为活跃集 $I without \{j\}$ 上的同一加权图。
]

参考族由指标集 $kappa$、区域 $R_k subset.eq iota$ 与阈值 $zeta_k in bb(N)$ 组成；与它相容的零配置是满足 $abs(A inter R_k) <= zeta_k$（对一切 $k in kappa$）的集合 $A$。相应的最优包络为 $V^*(S) = op("max")_A abs(S inter A)$，其中 $A$ 取遍相容零配置。数据依赖的参考族 $(R_x, zeta_x)$ 的联合错误率是事件“存在 $k$ 使 $R_x(k)$ 中的错误发现数超过 $zeta_x(k)$”的概率对 $mu in cal(F)$ 的上确界。

#theorem[参考族包络的对偶与森林等式][
对任意参考族与任意选择集 $S$，定义
$ V^star(S) = op("min")_(Q subset.eq kappa) lr(( sum_(k in Q) op("min")(zeta_k, abs(S inter R_k)) + abs(S without union.big_(k in Q) R_k) )) $。
则 $V^*(S) <= V^star(S)$，且最小值可在每个成员都满足 $zeta_k < abs(S inter R_k)$ 的子集 $Q$ 上取到，此时和式中的 $op("min")(zeta_k, abs(S inter R_k))$ 可换成 $zeta_k$。若参考族具有森林结构，即任意两个区域或不相交或相互包含，则对一切 $S$ 有 $V^*(S) = V^star(S)$。若数据依赖参考族的联合错误率不超过 $alpha$，则 $x mapsto V^*(R_x, zeta_x)$ 是水平 $alpha$ 的同时置信包络。
]

线性步进程序由非减阈值 $tau_k$ 与 $p$ 值向量给出：拒绝计数 $K$ 是满足 $abs(lr(\{ i | p_i <= tau_k \})) >= k$ 的最大 $k$，拒绝集 $lr(\{ i | p_i <= tau_K \})$ 的基数恰为 $K$。Benjamini–Hochberg 程序取 $tau_k = alpha k / abs(iota)$，单步 Bonferroni 程序取阈值 $alpha / abs(iota)$；后者在真零假设的 $p$ 值边际超均匀时控制族错误率，且其拒绝集总是包含于步进程序的拒绝集。Romano–Wolf 逐步下降程序依临界值映射逐步放宽阈值，用于控制至少 $k$ 个错误发现的概率。

#theorem[步进程序与 e 值的误差控制][
记 $m = abs(iota)$，$I_0 = H_0(mu)$，$alpha in lr([0, 1])$，$S$ 为 Benjamini–Hochberg 拒绝集。若 $I_0$ 中各 $p$ 值超均匀，且每个 $P_i$（$i in I_0$）与其余坐标独立，则
$ bb(E)[ abs(S inter I_0) / op("max")(abs(S), 1) ] <= frac(alpha abs(I_0), m) $，
当零假设边缘分布为 $lr([0, 1])$ 上均匀分布时取等号。若 $p$ 值族在 $I_0$ 上满足正回归依赖，则同一上界仍然成立。对任意依赖结构，若 $e_i >= 0$ 且 $bb(E)[e_i] <= 1$（$i in I_0$），则阈值取 $m / (alpha k)$ 的 e-BH 程序的错误发现率不超过 $alpha abs(I_0) / m$；闭 e-BH 拒绝集包含 e-BH 拒绝集并同样控制错误发现率，闭算术平均程序的拒绝集控制族错误率。
]

多元统计部分围绕协方差矩阵的估计与校准。线性收缩 $(1 - lambda) S + lambda T$ 保持对称性与半正定性，当目标 $T$ 正定时只要 $lambda > 0$ 即得正定矩阵；Ledoit–Wolf 方法通过极小化 Frobenius 风险给出收缩系数的非渐近界。对独立的矩阵正态观测 $X_i tilde.eq cal("MN")(M_i, U, V_i)$，合并散度矩阵为 $sum_i (X_i - M_i) V_i^(-1) (X_i - M_i)^top$，负对数似然 $N op("log") op("det") U + op("tr")(U^(-1) S)$ 由矩阵对数行列式不等式在正定锥上唯一地取到全局极小 $N^(-1) S$；散度矩阵奇异时似然在该锥上无界。

#theorem[Mahalanobis 形式与 Hotelling 统计量的精确校准][
设 $S$ 为 $p$ 阶正定矩阵，$mu in bb(R)^p$，$d_S^2(x, mu) = chevron.l x - mu, S^(-1)(x - mu) chevron.r$。它在可逆仿射变换下不变：同时令 $x mapsto L x + b$、$mu mapsto L mu + b$、$S mapsto L S L^top$，其值不变。若 $X$ 服从位置 $mu$、尺度 $S$、自由度 $nu > 2$ 的多元 $t$ 分布，则 $d_S^2(X, mu)$ 经只依赖于 $p$ 与 $nu$ 的线性缩放后服从 Fisher–Snedecor 分布；取 $S = frac(nu - 2, nu) V$ 时其协方差矩阵恰为 $V$。特别地，若 $Z tilde.eq cal(N)_p(0, S)$ 与 $W tilde.eq cal(W)_p(nu, S)$ 独立且 $1 <= p <= nu$，则 $frac(nu - p + 1, p) chevron.l Z, W^(-1) Z chevron.r$ 服从自由度为 $(p, nu - p + 1)$ 的 Fisher–Snedecor 分布。
]

固定设计的多元高斯线性回归中，最小二乘系数为 $hat(M) = Y X^top (X X^top)^(-1)$，残差协方差估计为 $frac(1, D) Y (I_D - X^top (X X^top)^(-1) X) Y^top$；在设计矩阵行满秩且 $d + p <= D$ 时，预测统计量精确服从自由度为 $(p, D - (d + p) + 1)$ 的 Fisher–Snedecor 分布。切片逆回归在条件期望为仿射的线性条件下，用各切片条件均值的张成空间恢复中心子空间。成分数据方面，开单纯形上的 Aitchison 扰动与数乘经中心化对数比变换分别化为逐坐标加法与数乘，加性对数比变换给出线性化坐标。双向二维主成分分析则用 Ky Fan 前缀和不等式同时控制左右两个方向上的投影散度。

低次方法把上述变分原理用于有限概率空间：设 $mu, nu$ 为有限空间 $Omega$ 上的概率测度，$L^2(mu)$ 内积为 $chevron.l f, g chevron.r_mu = bb(E)_mu[f g]$；对线性子空间 $V$，记 $L_V$ 为似然比 $dif nu / dif mu$ 在 $V$ 上的正交投影。

#theorem[低次似然比的变分刻画与噪声收缩][
若 $1 in V$ 且 $mu, nu$ 为概率测度，则
$ norm(L_V)_mu = op("max") lr(\{ bb(E)_nu[f] | f in V, norm(f)_mu = 1 \}) $，
且右端的最大值恰由归一化后的 $L_V$ 取得。对 Erdős–Rényi 零模型与度至多 $D$ 的边多项式子空间，Walsh 字符 $chi_S$ 给出
$ norm(L_(<= D))^2_(H_0) = sum_(abs(S) <= D) (bb(E)_(H_1)[chi_S])^2 >= 1 $。
若以概率 $delta$ 独立重采样每条边，则 $bb(E)_(T_delta nu)[chi_S] = (1 - delta)^(abs(S)) bb(E)_nu[chi_S]$，从而噪声后的低次似然比范数平方不增，低次硬度在重采样下保持。
]

Hopkins 的低次猜想断言：若度数为多项式阶的低次似然比范数一致有界，则零模型与备择之间不存在多项式时间的强检测器；其平稳情形，即备择取零模型本身时，范数恒为 $1$，这一结论无条件成立。

== 经验分布函数、保形预测与非参数估计

设 $kappa$ 为有限指标集，$x = (x_i)_(i in kappa)$ 为实值样本。把多重集 $(x_i)$ 按非增次序重排，其第 $tau$ 大元素记作 $Gamma_tau(x)$，$1 <= tau <= |kappa|$。降序顺序统计量由计数条件刻画：$c <= Gamma_tau(x)$ 当且仅当至少有 $tau$ 个指标 $i$ 满足 $c <= x_i$，严格不等式的版本类似。它关于 $tau$ 非增、关于样本逐点单调，并在重指标化下不变，$Gamma_1(x)$ 即样本最大值。按非降次序重排则得升序顺序统计量；有限样本 $r_1, dots, r_L$ 的经验 $alpha$-分位数是使至少 $ceil(L alpha)$ 个 $r_i <= z$ 的最小 $z$，因而恰为第 $ceil(L alpha)$ 阶升序顺序统计量。

#definition[经验分布函数与 Kolmogorov–Smirnov 距离][
有限样本 $x$ 的经验分布函数是阶梯函数
$ hat(F)_x (t) = |kappa|^{-1} lr(\{ i in kappa | x_i <= t \}) $。
对实直线上的两个 Borel 概率测度 $mu, nu$，令
$ D_"KS"(mu, nu) = sup_(t in bb(R)) abs(F_mu (t) - F_nu (t)) $；
由分布函数的右连续性，该上确界可在有理数上取，并且 $D_"KS"(mu, nu) = 0$ 当且仅当 $mu = nu$。
]

#theorem[Dvoretzky–Kiefer–Wolfowitz–Massart 不等式][
设 $Q$ 为实直线上的 Borel 概率测度，$(X_i)_(i in kappa)$ 相互独立且同分布于 $Q$，$n = |kappa| >= 1$。则对任意 $epsilon >= 0$，
$ bb(P)( D_"KS"(hat(P)_X, Q) > epsilon ) <= 2 exp(-2 n epsilon^2) $，
而两个单侧偏差 $sup_t (F_Q (t) - hat(F)_X (t))$ 与 $sup_t (hat(F)_X (t) - F_Q (t))$ 各自以至多 $exp(-2 n epsilon^2)$ 的概率超过 $epsilon$。
]
#proof[
把 $D_"KS"$ 写成两个单侧上确界的较大者，分别用停时乘积鞅或鞍点乘子法得到单侧界，再取并。常数 2 是最优的：$n = 1$、$Q$ 为 $[0, 1]$ 上均匀分布时，$epsilon in [1/2, 1]$ 的尾部概率恰为 $2(1 - epsilon)$。
]

由此得到置信半径 $sqrt(log(2 / delta) / (2 n))$。去掉同分布假设后，以平均边际分布替代 $Q$，在分位数网格上用 Hoeffding 不等式可得非独立同分布的窗口一致界；Glivenko–Cantelli 定理则断言两两独立同分布序列的 $D_"KS"$ 几乎必然趋于 0。只用独立性的版本给出中心化统计量的 McDiarmid 次高斯尾界。

#theorem[分裂保形预测的有限样本覆盖][
设 $Z_0, dots, Z_n$ 可交换，$s$ 为可测的非一致性得分，$hat(q)_n (alpha)$ 为校准得分 $s(Z_1), dots, s(Z_n)$ 的第 $ceil((n + 1)(1 - alpha))$ 阶升序顺序统计量，下标越界时取 $+infinity$。则预测集 $C_alpha (x) = lr(\{ y | s(x, y) <= hat(q)_n (alpha) \})$ 满足
$ bb(P)(Y_n in C_alpha (X_n)) >= 1 - alpha $；
若各得分几乎必然两两不同，则覆盖率至多为 $1 - alpha + 1/(n + 1)$。
]
#proof[
留一秩引理断言：$Z_n$ 的得分不超过校准阈值的位置至少有 $k_n (alpha)$ 个；可交换性使 $n + 1$ 个坐标对称，故检验点的秩均匀分布，由此得下界。无并列时秩恰为 $k_n (alpha)$，给出上界。
]

交换性可作多种放宽。以权 $w_i$（$0 <= w_i <= w_"test"$）构造加权经验得分测度并取其 $(1 - alpha)$-分位数，在独立得分下覆盖率至少为 $1 - alpha - 2 sum_i w_i d_"TV"(P_(S_i), P_(S_n))$，校准与检验坐标可交换时退化为 $1 - alpha$。按分组函数取组内分位数即得 Mondrian 保形预测，它在每个具有正概率的组内给出条件覆盖。多分类问题中常用自适应预测集得分 $s_"APS"(p, pi, y) = sum_(i <= pi^(-1)(y)) p_(pi(i))$，其中 $pi$ 把各类概率按非增次序排列；其在前 $k$ 个类别上的最大值等于相应前缀和，因而与并列的处理方式无关。

#theorem[Parzen–Rosenblatt 估计的偏差与逐点速率][
设 $K$ 为概率密度核，$hat(f)_(K, h)(t) = n^(-1) sum_(i=1)^n h^(-1) K((t - X_i) / h)$。若密度 $f$ 满足 $0 <= f <= M$ 且 $abs(f(y) - f(t)) <= L abs(y - t)^beta$，$0 < beta <= 1$，则偏差为 $O(h^beta)$；若 $f$ 可微、$K$ 为二阶核且导数满足 $alpha$-Hölder 条件，则偏差为 $O(h^(1 + alpha))$。在第一种情形取 $h = c n^(-1 / (2 beta + 1))$，逐点均方误差达到 $O(n^(-2 beta / (2 beta + 1)))$。
]
#proof[
作变量替换并用 Hölder 条件控制被积函数即得偏差界，二阶核消去一阶项。方差由有限样本的精确公式给出，偏差与方差平衡即得所述带宽与速率。
]

#theorem[两假设与多假设极小极大下界][
设 $P_0, P_1$ 为概率测度，目标 $theta_0, theta_1$ 满足 $2 s <= d(theta_0, theta_1)$。则任意估计量的最大错误概率至少为 $(1 - d_"TV"(P_0, P_1)) / 2$，因而不小于 $(1 - sqrt(op("KL")(P_1 | P_0) / 2)) / 2$ 与 $exp(-op("KL")(P_1 | P_0)) / 2$ 中的较大者。更一般地，若有 $N$ 个备择测度，其相对于 $P_0$ 的似然比 $Z_j$ 非负且 $integral (N^(-1) sum_j Z_j)^2 dif P_0 <= c$，则对任意 $r >= 1$ 的 $L^r$ 风险存在正的下界，其常数因子为 $eta(c) = (1 - sqrt((c - 1) / (c + 3))) / 2$。
]
#proof[
按估计量离哪个目标更近把样本空间分成两个可测事件，再用 Pinsker 与 Bretagnolle–Huber 不等式；多假设情形对平均似然比作二阶矩估计。KL 散度对有限乘积可加，故 $n$ 个独立同分布样本给出 $N^(-1/2)$ 量级的下界。
]

其余主题在同一框架下给出补充结果。局部多项式估计在等距设计与矩形核下具有一致偏差界，其权满足归一化、矩消去与 $l^1$ 界。中位数之均值估计在块均值独立的条件下具有指数集中不等式，在重尾块均值下仍可积。样本高阶中心矩满足 Pearson 型不等式 $gamma_1^2 - 2 <= gamma_2$。有界凹函数类在 $L_2([0, 1])$ 中的熵由内部 Lipschitz 界与二进帐篷量化控制。距离到测度与 $p$ 近邻半径在伪度量空间上给出 1-Lipschitz 的稳健距离。

== 非参数统计：次序统计量、秩检验、局部平滑与保形校准

设 $iota$ 为有限指标集，$n = abs(iota)$，$x = (x_i)_(i in iota)$ 为实值样本。将其递增重排记为 $x_((1)) <= dots <= x_((n))$，称为次序统计量。中心中位数取秩 $floor((n-1)/2)$ 与 $floor(n/2)$（从 $0$ 计）两个次序统计量的平均：样本量为奇数时它是中间次序统计量，为偶数时是中间两个的平均。它对坐标单调，关于平移与非负伸缩等变，关于取负反对称且可测；在所有 $c in bb(R)$ 中，它极小化绝对偏差和 $sum_i abs(x_i - c)$，在两点样本上与样本均值重合。

秩按结平均定义：$x_i$ 的秩 $r_i$ 是严格小于 $x_i$ 的分量个数加上与其相等的分量个数加 $1$ 后的一半。于是 $1 <= r_i <= n$，$sum_i r_i = n(n+1)/2$，常值样本的每个秩都是 $(n+1)/2$，严格单调变换与坐标置换都不改变秩。记 $rho_i$ 为绝对值样本 $(abs(x_j))$ 中第 $i$ 个分量的秩，定义符号秩统计量 $W(x) = frac(1,2) sum_i op("sgn")(x_i) rho_i$、正部秩和 $W^+(x) = sum_(x_i > 0) rho_i$ 与符号检验统计量 $S^+(x) = op("card")\{i : x_i > 0\}$。样本无零时 $W(x) + n(n+1)/4 = W^+(x)$，一般情形有计入零的半秩的转换恒等式。

#theorem[符号秩统计量的精确零分布][设随机向量 $X = (X_1, dots, X_n)$ 在概率测度 $P$ 下对任意确定性符号模式 $epsilon in lr(\{1, -1\})^n$ 保持分布不变，且几乎必然各分量非零、绝对值两两不同。则 $W(X)$ 的分布等于 $frac(1,2) sum_(k=1)^n k epsilon_k$ 的分布，其中 $epsilon_k$ 为独立 Rademacher 符号；该分布关于原点对称，均值为 $0$，方差为 $n(n+1)(2n+1)/24$。同时 $W^+(X)$ 的分布等于 $sum_(k=1)^n k b_k$ 的分布，其中 $b_k$ 独立且各以 $1/2$ 取 $1$。若各分量独立、关于原点对称且几乎必然非零，则 $S^+(X)$ 服从 $op("Bin")(n, 1/2)$。]

#proof[符号翻转不变性使 $(abs(X_i))$ 的秩向量与符号向量独立且符号向量均匀，条件于绝对值的排列即得结论；零与结只影响半秩的取值，不影响上述条件分布。]

对 $gamma, delta in (0,1)$，样本量阈值 $n_0(gamma, delta) = frac(log gamma, log(1 - delta))$ 严格为正，并满足 $n_0 < D <=> (1 - delta)^D < gamma$。记 $k(D, delta, gamma)$ 为二项分布 $op("Bin")(D, delta)$ 的 $gamma$-分位数取下整，则 $0 <= k <= D$，且 $k = 0 <=> gamma <= (1 - delta)^D$。

#theorem[分位数的有限样本上置信界][设 $Z_1, dots, Z_D$ 为来自实概率律 $mu$ 的独立同分布样本，$gamma, delta in (0,1)$，$n_0(gamma, delta) < D$，并令 $k = k(D, delta, gamma)$。则第 $k$ 个次序统计量满足
$ P(Z_((k)) > q_delta(mu)) < gamma, $
其中 $q_delta(mu)$ 是 $mu$ 的 $delta$-分位数；即 $Z_((k))$ 是 $q_delta(mu)$ 的置信水平超过 $1 - gamma$ 的上置信界。特别地，当 $(1 - delta)^D < gamma$ 时，$P(min_i Z_i <= q_delta(mu)) > 1 - gamma$。]

#proof[事件 $Z_((k)) > q_delta(mu)$ 等价于落在 $q_delta(mu)$ 左侧的样本不足 $k$ 个，其概率由二项分布的累积质量控制；分位数的定义给出严格不等式。]

界在边界上是精确的：$n_0(1/2, 1/2) = 1$，故 $D = 1$ 时条件失效而 $k = 0$；$D = 2$、$gamma = 7/8$ 时 $k = 2$，因为 $op("Bin")(2, 1/2)$ 在 $1$ 以下的累积质量只有 $3/4$。

#definition[局部加权平滑器][给定权向量 $w = (w_i)_(i in iota)$ 与响应 $y$，线性平滑器为 $hat(m)(w, y) = sum_i w_i y_i$。在伪度量空间 $(alpha, d)$ 上，给定核 $K : bb(R) -> bb(R)$、带宽 $h$ 与设计 $x$，Nadaraya–Watson 权为
$ W_i(z) = frac(K(d(z, x_i) / h), sum_j K(d(z, x_j) / h)), $
分母为零时约定为 $0$；相应估计量为 $sum_i W_i(z) y_i$。对查询点 $z$，记 $r_i$ 为到 $z$ 的距离不超过 $d(z, x_i)$ 的样本个数，$k$ 近邻指标集为 $N_k(z) = lr(\{ i : r_i <= k \})$，相应权有固定分母 $k^(-1) bold(1)_(i in N_k)$ 与自归一化 $abs(N_k(z))^(-1) bold(1)_(i in N_k))$ 两种。]

恒有 $abs(N_k(z)) <= k$；当距离两两不同且 $k <= n$ 时取等号，而结可能使 $N_k(z)$ 为空。两种权在 $abs(N_k(z)) = k$ 时重合，自归一化权在 $N_k(z)$ 非空时和为 $1$。线性平滑器与权的凸组合及有限族平均可交换，相应估计量保持常值响应并落在邻域响应值的区间内。

#theorem[局部回归估计的相合性][设 $alpha$ 为伪度量空间，$z in alpha$。若权序列满足 $w_(n,i) >= 0$、$sum_i w_(n,i) -> 1$，且对每个 $delta > 0$ 有 $sum_(d(z, x_(n,i)) >= delta) w_(n,i) -> 0$，则相应线性平滑器在 $z$ 处逐点 $L^2$ 相合。取开球示性核与半径 $r_k -> 0$ 的收缩球局部平均估计量，在有界、中心化、独立的观测噪声下，若球内样本数最终有确定性下界 $m_k$，且对每个 $gamma > 0$ 有 $sum_k n_k e^(-gamma m_k) < infinity$，则估计量在 $z$ 处几乎必然收敛于回归函数，并在紧集上对所有样本点一致成立。]

#proof[固定设计下线性平滑器的均方误差分解为偏差平方与方差之和，局部权条件使远处权消失而权质量趋于 $1$。收缩球情形用 Hoeffding 尾界与乘法 Chernoff 下尾界控制球内样本数，再由 Borel–Cantelli 引理得到几乎必然收敛；条件 $r_k -> 0$ 不可去，常半径时球内样本数发散而估计量仍可能不相合。]

按距离排序的 $m$ 近邻嵌入存在当且仅当 $m <= n$，并由距离的次序统计量刻画，距离两两不同时嵌入唯一；它等价于用 $[0, infinity)$ 上严格反单调的径向核作相似性选择，平方指数协方差核即是一例。若 $f$ 为 $L$-Lipschitz 且权非负、和为 $1$，则向量值加权平滑器 $sum_l w_l y_(sigma(l))$ 的误差不超过 $L sum_l w_l d(x_(sigma(l)), z)$，均匀权情形由所选距离的次序统计量控制。为消除结，按距离更小者在前、距离相同取小指标的全序排列样本；第 $k$ 近邻距离不超过 $r$ 当且仅当闭球 $overline(B)(z, r)$ 中至少有 $k$ 个样本点，且该排列可测。独立同分布数组按任意固定置换重排后仍独立同分布，因此由数据决定的排序也不改变噪声的联合分布。在 $d$ 维实内积空间中，$n$ 个点所实现的最近邻排序个数不超过 $sum_(j=0)^d 2^j binom(binom(n, 2), j)$，从而不超过 $(2 binom(n, 2) + 1)^d$，在 $2d <= n$ 时不超过 $(25/d)^d n^(2d)$。若 $P$ 绝对连续于体积测度，则分位数球半径 $zeta_h^P(x) = op("inf")\{ r > 0 : P(overline(B)(x, r)) >= h \}$ 满足 $P(overline(B)(x, zeta_h^P(x))) = h$；当 $k$ 不小于 $ceil(log n)$ 量级时，$k$ 近邻半径在所有查询点上以高概率被上下界夹住，噪声项由两侧次 gamma 尾的 Bernstein 型界控制。

记 $overline(X)$ 为样本均值，$S^2$ 为无偏样本方差。对独立同分布的四阶可积样本，$op("Var")(S^2) = frac(1, n)(mu_4 - frac(n - 3, n - 1) sigma^4)$，$op("Cov")(overline(X), S^2) = mu_3 / n$。以 $U + gamma V$ 作控制变量时，$gamma^* = -op("Cov")(U, V) / op("Var")(V)$ 唯一极小化方差，最小值为 $op("Var")(U) - op("Cov")(U, V)^2 / op("Var")(V)$，且严格降低方差当且仅当协方差非零。Samuelson 不等式给出 $abs(x_(i_0) - overline(x)) <= sqrt(n - 1) sigma(x)$，Bessel 修正形式为 $abs(x_(i_0) - overline(x)) <= frac(n - 1, sqrt(n)) s(x)$，两者对 $n >= 2$ 严格分离。配对差满足 $op("Var")(x - y) = op("Var")(x) + op("Var")(y) - 2 op("Cov")(x, y)$，故 $(sigma(x) - sigma(y))^2 <= op("Var")(x - y) <= (sigma(x) + sigma(y))^2$；高斯上尾概率 $P(X > tau) = Phi((mu - tau)/sigma)$ 关于标准化余量单调。

设 $R(alpha, b)$ 是关于阈值 $b$ 单调、右闭且取到 $top$ 的关系，$w$ 为非负权函数。对样本 $z_1, dots, z_m$ 与水平 $alpha_0$，校准阈值是满足加权经验覆盖 $sum_(j : R(z_j, b)) w(z_j) >= (1 - alpha_0) sum_j w(z_j)$ 的最小 $b$；它由 Galois 连接刻画，对样本置换不变，并在权与关系可测时可测。

#theorem[加权保形阈值的有限样本覆盖][设 $Z_1, dots, Z_(n+1)$ 在概率测度 $P$ 下关于权函数 $w$ 加权可交换，$R$ 可测、单调、右闭且取到 $top$，$alpha_0 in [0, 1]$。则对由前 $n$ 个样本与检验点权确定的分裂校准阈值 $hat(b)$，有 $P(R(Z_(n+1), hat(b))) >= 1 - alpha_0$。若把检验点的权也计入分子，得到完整的校准阈值，则它逐点不大于分裂阈值，并同样给出上述有限样本覆盖。]

#proof[加权可交换性使检验点与校准样本的加权秩均匀，阈值的 Galois 刻画把覆盖事件化为一个关于最小阈值的不等式；略去检验点的权只会抬高阈值，因此覆盖概率不减。]

自洽密度估计以经验特征函数 $C_n(t) = frac(1, n) sum_(j=1)^n e^(i t x_j)$ 为基础。在低通可接受集 $lr(\{ t : abs(t) <= T, 4(n - 1) <= abs(n C_n(t))^2 \})$ 上用最优均方积分误差的核乘子 $hat(kappa)_n(t)$ 修正 $C_n(t)$，再作 Fourier 反演 $hat(f)_n(z) = frac(1, 2 pi) op("Re") integral e^(-i t z) hat(kappa)_n(t) C_n(t) dif t$。在特征函数可积时，反演在密度的连续点成立，并在几乎处处成立。

#theorem[自洽密度估计的强相合性][设 $X_1, X_2, dots$ 为来自概率密度 $f$ 的独立同分布样本，$f$ 的特征函数可积，截断序列可接受。则对几乎处处的 $z$，$hat(f)_n(z) -> f(z)$ 几乎必然成立；在 $f$ 的连续点处逐点几乎必然成立；若 $f$ 在 $bb(R)$ 上连续，则 $op("sup")_z abs(hat(f)_n(z) - f(z)) -> 0$ 几乎必然成立。对独立同分布的标准高斯样本，存在显式的可接受截断序列使一致相合性成立。]

#proof[用 McDiarmid 有界差分不等式与经验特征函数的方差界控制核乘子与特征函数的一致偏差，再由 Borel–Cantelli 引理与 Fourier 反演定理得到结论。]

作为指数鞅方法的基础，对每个 $epsilon in (0, 1)$ 存在 $p in (0, 1)$，使对一切 $s in [0, 1)$ 有 $(s - epsilon) log(1 - p) + (1 - s + epsilon) log(1 + frac(p s, 1 - s)) >= 2 epsilon^2$。

== 边界自由 Gamma 核、Fejér 谱估计与次序统计量 L 估计

设 $g_(a,b)(y) = y^(a-1) e^(-y/b) / (b^a Gamma(a))$（$y>0$）为形状参数 $a>0$、尺度参数 $b>0$ 的 Gamma 密度。其各阶矩是精确的：$integral y^n g_(a,b)(y) dif y = Gamma(a+n)/Gamma(a) b^n$，从而均值为 $a b$、方差为 $a b^2$、三阶中心矩为 $2 a b^3$。

#definition[Chen 核与 $L^p$ 归一化][对设计点 $x >= 0$ 与带宽 $h > 0$，令 $K(x,h,y) = g_(x/h+1,h)(y)$；对 $p>0$ 令 $B(p,x,h) = p^(-(p x/h+1)) h^(1-p) Gamma(p x/h+1) / Gamma(x/h+1)^p$。]

在边界 $x=0$ 处 $K(0,h,y) = h^(-1) e^(-y/h)$，故核不受支撑边界影响；其均值为 $x+h$，围绕 $x$ 的一阶与二阶中心矩分别为 $h$ 与 $(x+2h)h$。逐点恒等式 $K(x,h,y)^p = B(p,x,h) g_(p x/h+1,h/p)(y)$ 把核的 $p$ 次幂化归为另一个 Gamma 密度，于是对可积的 $g$ 有 $integral g(y) K(x,h,y)^p dif y = B(p,x,h) integral g(y) g_(p x/h+1,h/p)(y) dif y$。

#theorem[Gamma 核的内点渐近][设 $p>0$、$x>0$，则 $lim_(h -> 0^+) h^((p-1)/2) B(p,x,h) = p^(-1/2) (2 pi x)^((1-p)/2)$。又 $K(x,h,dot)$ 在 $y=x$ 处取最大值，且对任意 $x_0>0$、$h_0>0$ 存在 $C>0$，使 $K(x,h,y) <= C / sqrt(x h)$ 对一切 $x >= x_0$、$0<h<=h_0$ 成立。]

#proof[记 $S(z) = sqrt(2 pi) e^(-z) z^(z+1/2) / Gamma(z+1)$，则 $abs(log S(z)) <= 2/z$ 且 $S(z) -> 1$。将 $h^((p-1)/2) B(p,x,h)$ 写成若干 $S$ 因子之积即得极限；峰值处 $K(x,h,x) = S(x/h)/sqrt(2 pi x h)$，包络由 $S$ 的有界性得到。]

在加法单位圆 $bb(T) = bb(R)/bb(Z)$ 上，Bartlett 滞后权与 Fejér 核定义如下。

#definition[Bartlett 权与 Fejér 核][对 $N in bb(N)$，令 $w_N(k) = (1-abs(k)/N)_+$，$F_N(t) = N^(-1) abs(sum_(m=0)^(N-1) e_m(t))^2$。对有限指标集 $d$ 与带宽组 $N : d -> bb(N)$，在环面 $bb(T)^d$ 上令 $cal(w)_N(k) = product_(i in d) w_(N_i)(k_i)$，$cal(F)_N(x) = product_(i in d) F_(N_i)(x_i)$。]

$w_N$ 的支撑为 $abs(k)<N$，且 $N w_N(k)$ 恰是滞后为 $k$ 的有序指标对的数目。$F_N$ 的 Fourier 系数恰为 $w_N$，它是前 $N$ 个 Dirichlet 核的算术平均，并在 $sin(pi t) != 0$ 时有闭式 $F_N(t) = (sin(N pi t)/sin(pi t))^2 / N$；其总质量为 $1$，满足 Jordan 界 $F_N(x) <= (4 N norm(x)^2)^(-1)$，且 $integral F_N(x) norm(x)^alpha dif x <= (3-2alpha)/(2(1-alpha)) N^(-alpha)$（$0<alpha<1$）。多维情形逐坐标相乘：$cal(F)_N$ 的 Fourier 系数为 $cal(w)_N$，各坐标带宽为正时它给出概率测度，否则该测度为零。欧氏情形中，连续 Bartlett 窗 $w_T(xi) = (1-abs(xi)/T)_+$ 是中心方波的自卷积，其 Fourier 变换为 $T "sinc"^2(pi T x)$；张量积版本满足 Bochner 反演且表示测度唯一，而矩形方波本身不是正定的。

#theorem[Fejér–Cesàro 逼近与谱估计][设 $E$ 为实 Banach 空间，$f : bb(T)^d -> E$ 连续，各坐标带宽均为正。则卷积 $cal(F)_N * f$ 保持非负与上确界范数，并在各 $N_i -> infinity$ 时一致收敛于 $f$；若 $f$ 满足坐标方向的 $alpha$-Hölder 条件，则偏差由 $L$、$sum_(i in d) N_i^(-alpha)$ 与仅依赖于 $alpha$ 的常数控制。对协方差为 $gamma$ 的二阶平稳随机场，若 $gamma$ 由 Haar 可积的谱密度 $f$ 表示，则周期图的期望等于 $cal(F)_N * f$，因而一致渐近无偏。]

#proof[一维分数阶矩界逐坐标相乘给出 Hölder 偏差界；一致收敛由 $L^1$ 尾部集中与连续性得到；周期图的期望公式则由经验自协方差的 Bartlett 期望公式与卷积的 Fourier 乘子恒等式给出。]

高斯白噪声模型为 $lr(chevron.l Y, phi chevron.r) = lr(chevron.l f, phi chevron.r) + sigma integral_0^1 phi(t) dif W_t$，$phi in L^2[0,1]$。对 $L^2[0,1]$ 的任一 Hilbert 基 $(psi_k)$，坐标 $lr(chevron.l Y, psi_k chevron.r)$ 相互独立且服从 $N(lr(chevron.l f, psi_k chevron.r), sigma^2)$，并可由前 $K$ 个坐标在均方意义下逼近，截断误差的平方期望有精确表达式。一般地，$G = m + sum_k sqrt(lambda_k) Z_k psi_k$ 是可分 Hilbert 空间上的 Karhunen–Loève 级数，其坐标相互独立，$bb(E) norm(G-m)^2 = sum_k lambda_k$，线性泛函间的协方差由迹类 Mercer 算子给出。

#theorem[Sobolev 椭球的零一律][设 $Theta(beta,R) = lr(\{ g : sum_k lr(chevron.l psi_k, g chevron.r)^2 (k+1)^(2 beta) <= R^2 \})$。若 $sum_k (k+1)^(2 beta) lambda_k = infinity$，则中心化过程 $G$ 赋给每个有限半径的 $Theta(beta,R)$ 零测度；特别地，当 $lambda_k$ 与 $(k+1)^(-1-2alpha)$ 同阶且 $alpha <= beta$ 时此结论成立。]

#proof[若该级数发散，则几乎处处的样本的加权系数平方和超过任意 $R^2$；亚 Gamma 集中不等式则给出有限模截断的尾界。]

相应的极小极大调和和 $sum_k (k+1)^(-1-2alpha) / (1+M (k+1)^(-1-2alpha))$ 与 $M^(-(2alpha)/(1+2alpha))$ 同阶。

设 $mu$ 为 $bb(R)$ 上的概率测度，$F_mu^(-1)$ 为其分位数函数。$m$ 次独立抽样中第 $j$ 个次序统计量的期望为 $T_(j,m)(mu) = integral_0^1 F_mu^(-1)(u) dif B_(j,m-j+1)(u)$，其中 $B_(j,m-j+1)$ 为 Beta 分布。样本量为 $n$ 时，权 $omega_(j,m,n)(i) = I_(j,m-j+1)((i+1)/n) - I_(j,m-j+1)(i/n)$（$I$ 为正则化不完全 Beta 函数）非负且和为 $1$，而 $hat(T)_(j,m)(x) = sum_(i<n) x_((i)) omega_(j,m,n)(i)$ 等于 $T_(j,m)$ 作用于经验测度。该估计量对正仿射变换等变、关于样本置换不变，并满足 $hat(T)_(j,m)(-x) = -hat(T)_(m+1-j,m)(x)$ 与 $hat(T)_(j,m)(x) <= hat(T)_(j+1,m)(x)$；$m=1$ 时它退化为样本均值，对 $j$ 取平均亦得样本均值。均匀分布给出 $j/(m+1)$，指数分布给出调和和 $sum_(k=m-j+1)^m 1/k$，对数逻辑斯蒂分布给出 $j/(m-j)$。

#theorem[L 估计量的强数定律][设 $X_1, X_2, dots$ 独立同分布，公共律为 $mu$，$1 <= j <= m$。若 $mu$ 的右尾与左尾满足有限均值或分数阶矩条件（后者可由属于 Fréchet 最大或最小吸引域导出），则 $T_(j,m)(mu)$ 有定义，且 $hat(T)_(j,m)(X_1, dots, X_n) -> T_(j,m)(mu)$ 几乎必然成立。]

#proof[分位数函数关于 Beta 测度的可积性把问题化为经验测度向 $T_(j,m)$ 的收敛，重尾情形由左右尾的分数阶矩估计控制。]

== 划分直方图估计量与秩和统计量

设 $E$ 为可测空间，$P$ 为 $E$ 的子集族。若 $P$ 的成员两两不交、其并为 $E$，且每个 $C in P$ 可测，则称 $P$ 为 $E$ 的一个#emph[可测划分]。对 $x in E$，含 $x$ 的胞腔定义为
$ C_P(x) = union.big lr(\{ C in P | x in C \}) . $
这个定义不依赖选择公理；当 $P$ 两两不交时，它正是包含 $x$ 的唯一胞腔。

#definition[划分网格与划分直方图估计量][
设 $(E, d)$ 为伪度量空间，$P$ 为其子集族。$P$ 的扩展网格与实值网格分别为
$ "emesh"(P) = sup_(C in P) op("ediam")(C) in [0, infinity] $
与
$ "mesh"(P) = sup_(C in P) op("diam")(C) in bb(R). $
又设 $nu$ 为 $E$ 上的测度，$S$ 为 $E$ 中的有限样本，记 $hat(nu)_S$ 为其经验测度，即对可测集 $B$ 有 $hat(nu)_S (B) = (1/n) sum_i 1_B(S_i)$。划分直方图估计量在 $x$ 处的取值为
$ f_S (x) = hat(nu)_S (C_P(x)) / nu (C_P(x)). $
]

网格的两种取值方式在有限情形下没有区别，但证明中常需要把两者分开：实值网格便于使用度量空间上的收敛结论，扩展网格则便于陈述仅假定直径有界的结论。

#proposition[网格消失与胞腔平均的微分性质][
设 $cal(F)$ 为滤子，$(P_k)$ 为子集族。若 $"emesh"(P_k)$ 沿 $cal(F)$ 最终有限，则沿 $cal(F)$ 有 $"emesh"(P_k) -> 0$ 当且仅当 $"mesh"(P_k) -> 0$。此时在 $x$ 的连续点处，沿胞腔的局部平均
$ (1 / nu(C_k)) integral_(C_k) f dif nu -> f(x) . $
此外，若 $E$ 的开集可测而 $nu$ 为有限无原子测度，则包含 $x$ 且扩展直径沿 $cal(F)$ 趋于零的胞腔满足 $nu(C_k) -> 0$。
]

#proof[前两条分别由两种网格的定义以及局部 Lebesgue 型微分定理得到；最后一条用无原子性把直径趋于零的胞腔压缩为测度可忽略的集合。]

#theorem[直方图估计量的单位归一化][
设 $P$ 为 $E$ 的可测划分，且每个胞腔的 $nu$-测度严格为正且有限，$S$ 为非空有限样本。则 $f_S$ 是 $E$ 上的可测函数，其支撑含于有限多个被样本占据的胞腔，并且
$ integral_E f_S dif nu = 1. $
]

经验测度对集合的取值等于示性函数在样本上的平均，故在每个被占据的胞腔上 $f_S$ 为常数，而所有胞腔的贡献之和为样本点数的归一化。

相互独立的随机变量族在互不相交的有限指标集上的部分和仍相互独立，单个部分和也与族中不属于该指标集的成员独立。记 $C_"Ros"(m) = (2m)^(2m)$，则 $C_"Ros"(0) = 1$，且对一切 $m$ 该常数为正。

#theorem[有限和的偶数阶 Rosenthal 不等式][
设 $(Omega, mu)$ 为概率空间，$(Z_i)_(i in ι)$ 为其上相互独立的实随机变量族，$m >= 1$ 为整数，$s subset ι$ 有限。若每个 $Z_i$ 中心化，且 $Z_i$ 与 $Z_i^(2m)$ 均可积，则
$ bb(E) lr([ (sum_(i in s) Z_i)^(2m) ]) <= C_"Ros"(m) lr(( sum_(i in s) bb(E)[Z_i^(2m)] + lr(( sum_(i in s) bb(E)[Z_i^2] ))^m )). $
]

#proof[将左端按词展开为 $(2m)$ 个因子的乘积之和。若某个指标在词中恰出现一次，则由独立性及中心化，该词之期望为零；余下的词按独立性分解并用各阶矩的可积性估计。]

转向非参数的两样本问题。设 $ι$ 为有限指标集，$x : ι -> bb(R)$。指标 $i$ 的二倍中秩与中秩分别为
$ r_2 (x, i) = 2 op("card") lr(\{ j in ι | x_j < x_i \}) + op("card") lr(\{ j in ι | x_j = x_i \}) + 1, quad r(x, i) = r_2 (x, i) / 2. $

#definition[秩和统计量][
对 $s subset ι$ 与 $z : ι -> bb(R)$，定义二倍子集秩和 $R_s (z) = sum_(i in s) r_2 (z, i)$。给定两个样本 $x : ι_1 -> bb(R)$ 与 $y : ι_2 -> bb(R)$，以 $z$ 记二者合并而成的样本，则二倍 Wilcoxon 秩和统计量为
$ W(x, y) = sum_(i in ι_1) r_2 (z, i). $
]

中秩满足取值范围界与按序关系的刻画；在同一平局块内它等于该块序号的算术平均；这些性质在保序变换下不变。零假设下秩和的各阶矩可由 Euler 多项式表示。

#proposition[结模式与无条件秩和分布][
将 $m$ 位二元模式按高位优先编码，得到双射 $lr(\{0, 1\})^m tilde.eq lr(\{0, dots, 2^m - 1\})$。每个样本 $x : lr(\{0, dots, N - 1\}) -> bb(R)$ 决定一个结模式，并对应一个单调的典范样本；$x$ 的有序二倍中秩向量恰为该典范样本的中秩向量，因而条件零分布下的秩和分布只依赖于结模式。若对各模式赋权 $p_k >= 0$，则无条件秩和概率
$ q(m) = sum_k p_k P_(k) lr([ R = m / 2 ]) $
非负；当 $sum_k p_k = 1$ 时，对 $m <= N (N + 1)$ 求和得 $1$；取 $p$ 为某点处的 Dirac 权即恢复该模式下的条件零概率。
]

#proof[编码与解码互为逆映射给出所述双射；典范样本的构造保证其相邻比较与给定结模式一致，故有序中秩向量相同，而秩和只依赖中秩向量。]

两个极端情形检验了典范构造：全平局模式给出中秩 $(N + 1)/2$，无平局模式给出中秩 $i + 1$。

== 最优试验设计与重抽样推断

设 $X$ 为设计空间，$f : X -> bb(R)^p$ 为回归向量映射。有限支撑的近似设计是指 $X$ 上有限支撑的概率测度 $xi$；单点设计 $delta_x$、凸组合 $(1 - t) xi_1 + t xi_2$（$0 <= t <= 1$）以及序列 $x_1, x_2, dots$ 的经验设计 $n^(-1) sum_(i=1)^n delta_(x_i)$ 仍是设计。

#definition[信息矩阵][设计 $xi$ 关于 $f$ 的 Fisher 信息矩阵为 $M(xi) = sum_(x in op("supp")(xi)) xi(x) f(x) f(x)^top$。当 $X$ 可测时，$xi$ 还确定概率测度 $sum_x xi(x) delta_x$，它对子集的质量就是支撑上的权重之和。]

#theorem[正定性与支撑点约化][$M(xi)$ 正定，当且仅当回归向量 $f(x)$（$x$ 取遍 $xi$ 的支撑）张成 $bb(R)^p$。此外，每个设计都能在其原支撑内换成一个信息矩阵相同、支撑点不超过 $p(p+1)/2 + 1$ 个的设计；局部 $D$-最优设计也可作同样的约化，二参数情形的界更精细。]

#proof[秩一矩阵 $f(x) f(x)^top$ 位于 $p(p+1)/2$ 维的对称矩阵空间中，对权重作 Carathéodory 约化即可。]

局部最优性由信息矩阵的泛函比较给出：$D$-最优使 $op("det") M(xi)$ 最大，$A$-最优使 $op("tr")(M(xi)^(-1))$ 最小，$K$-最优使欧氏条件数 $kappa_2(M) = lambda_("max")(M) / lambda_("min")(M)$ 最小。$A$-最优一侧的等价定理同样有设计平均形式与逐点形式，并由迹泛函在正定矩阵上的严格凸性得到最优信息矩阵的唯一性；在紧设计空间上，局部 $A$-最优设计与局部 $D$-最优设计都存在。

#theorem[Kiefer–Wolfowitz 等价定理][设 $M_* = M(xi_*)$ 正定。则 $xi_*$ 局部 $D$-最优，当且仅当对每个 $x in X$ 都有 $f(x)^top M_*^(-1) f(x) <= p$；此时最优信息矩阵唯一。]

#proof[沿设计方向计算行列式的导数，并使用秩一矩阵的行列式引理，即得该逐点条件与行列式最大性的等价。]

逐点序列的信息矩阵 $M_n = n^(-1) sum_(i=1)^n f(x_i) f(x_i)^top$ 满足 $log op("det") M_(n+1) - log op("det") M_n = - p log(1 + 1/n) + log(1 + d_n / n)$，其中 $d_n = f(x_(n+1))^top M_n^(-1) f(x_(n+1))$。Harman–Pronzato 的支撑点剔除准则用阈值 $h_p(epsilon) = p (1 + epsilon/2 - sqrt(epsilon (4 + epsilon - 4/p)) / 2)$ 刻画方向方差的最大超出量。

#proposition[条件数与 Rayleigh 商][设 $A$ 正定，$mu > 0$，且对一切 $v$ 有 $mu norm(v)^2 <= lr(chevron.l v, A v chevron.r) <= L norm(v)^2$。则 $kappa_2(A) <= L / mu$，且当上下界在两个单位向量上达到时取等号。$kappa_2(A) = 1$ 当且仅当 $A = c dot 1$（$c > 0$）。若设计满足相应的逐点 Rayleigh 商界，则任何局部 $K$-最优设计的支撑都落在严格不等式成立的集合内；沿正交等变作用作对称平均不增大条件数，并保持局部 $K$-最优性。]

#theorem[贝叶斯线性高斯设计][设 $c ~ cal(N)(m_0, Gamma_0)$，观测 $y = K c + epsilon$，噪声 $epsilon ~ cal(N)(0, Gamma_n)$ 与先验独立。若 $Gamma_0$ 与 $Gamma_n$ 正定，则后验协方差为 $Gamma_0 - Gamma_0 K^top (K Gamma_0 K^top + Gamma_n)^(-1) K Gamma_0 = (Gamma_0^(-1) + K^top Gamma_n^(-1) K)^(-1)$，后验均值为 $m_0 + Gamma_0 K^top (K Gamma_0 K^top + Gamma_n)^(-1) (y - K m_0)$。]

序贯多阶段同化与把各阶段观测堆叠后的批量同化给出同一后验。准则 $op("tr")(A P A^top)$ 给出期望加权平方误差的恒等式，$log op("det") P$ 给出期望信息增益恒等式；后验协方差在 $K$ 的符号翻转与信噪比缩放下不变。

#theorem[非参数自助法的条件律][给定非空有限样本，重抽样指标集 $iota$ 上的自助样本律是经验测度的 $abs(iota)$ 重独立乘积，统计量的自助律为其沿统计量的像。若选择映射在全部重抽映射上均匀，则重数向量服从参数为 $abs(iota)$ 与均匀点的多项分布。对任意可积 $g$，重抽样均值的条件期望等于样本均值，条件方差为 $(abs(iota) abs(kappa))^(-1) sum_(j in kappa) (g(x_j) - overline(g))^2$；若统计量的逐坐标振荡被 $c_i$ 控制，则有条件 McDiarmid 次高斯界与相应的右尾不等式。]

其余重抽样方法给出平行的有限样本保证。去一刀切以 Quenouille 偏差校正估计量与 Tukey 伪值表述，其方差估计量满足 Efron–Stein 不等式及刀切与 Efron–Stein 的恒等式。移动块自助法在 $n - l + 1$ 个长度为 $l$ 的重叠块上均匀抽取块起点，块和的梯形边缘权给出条件均值，中心化块和的条件四阶累积量为 $p (m_4 - 3 m_2^2)$。群不变的随机化检验以轨道计数定义 $p$ 值，带随机破平局的版本精确校准，Monte Carlo 版本加一修正后仍控制第一类错误。共形预测的全共形与分裂共形 $p$ 值在可交换性下给出分布自由的覆盖。秩检验取上顺序统计量截点 $k_alpha = ceil((1 - alpha) w) - 1$，有限样本拒绝概率不超过 $(w - 1 - k) / w$，并在弱收敛到无平局的可交换极限时保持渐近水平。数据稀释把高斯观测分成训练与检验两部分，二者在方差设定正确时独立，多折情形下各折相互独立，数据裂变则与折半稀释线性等价。

渐近方面，经验均值与经验协方差矩阵有强大数定律，自助法的条件中心极限定理在几乎处处的样本上成立；配合变中心 delta 方法可得自助百分位置信区间的一致性，而在零方差退化情形该一致性失效。

== 岭回归与稳健估计

设 $iota$ 与 $kappa$ 为有限指标集，$X$ 为实设计矩阵，$y$ 为响应向量，$lambda >= 0$ 为正则化参数，记 $G_lambda (X) = X^"T" X + lambda I_kappa$。

#definition[岭回归目标][罚平方损失为
$ J_lambda (beta) = sum_(i in iota) (y_i - (X beta)_i)^2 + lambda sum_(j in kappa) beta_j^2. $
当 $lambda > 0$ 时，岭估计定义为 $hat(beta)_lambda = G_lambda (X)^(-1) X^"T" y$，相应残差为 $hat(e)_lambda = y - X hat(beta)_lambda$。]

#theorem[岭估计的唯一最优性][若 $lambda > 0$，则 $G_lambda (X)$ 对称正定且可逆，$hat(beta)_lambda$ 是 $J_lambda$ 在 $bb(R)^kappa$ 上的唯一全局极小点，即对一切 $beta != hat(beta)_lambda$ 有 $J_lambda (hat(beta)_lambda) < J_lambda (beta)$。它满足正则化正规方程 $G_lambda (X) hat(beta)_lambda = X^"T" y$，从而 $X^"T" hat(e)_lambda = lambda hat(beta)_lambda$。]
#proof[二次型恒等式 $v^"T" G_lambda (X) v = norm(X v)^2 + lambda norm(v)^2$ 给出正定性与可逆性。在任一正规方程解 $beta_0$ 处展开目标函数，得超额恒等式 $J_lambda (beta) - J_lambda (beta_0) = (beta - beta_0)^"T" G_lambda (X) (beta - beta_0)$；取 $beta_0 = hat(beta)_lambda$ 即得结论。]

岭估计对响应向量线性，多输出时逐列作用于响应矩阵，并在 $lambda = 0$ 处退化为最小二乘估计；列亏格时罚项给出收缩界 $lambda norm(hat(beta)_lambda)^2 <= norm(y)^2$。

稳健性部分以污染模型为起点。

#definition[污染邻域与修剪集][设 $P_0$ 为概率测度，$alpha in [0, 1]$。Huber 污染邻域 $cal(V)_alpha (P_0)$ 由所有形如 $(1 - alpha) P_0 + alpha Q$ 的概率测度组成，其中 $Q$ 为任意概率测度。概率测度 $P$ 的 $alpha$-修剪集 $R_alpha (P)$ 由满足 $(1 - alpha) P' (B) <= P (B)$（对一切可测集 $B$）的概率测度 $P'$ 组成。]

#theorem[污染与修剪的对偶][设 $alpha in [0, 1)$，$P$、$P_0$ 为概率测度。则 $P in cal(V)_alpha (P_0)$ 当且仅当 $P_0 in R_alpha (P)$。又 $P' in R_alpha (P)$ 当且仅当 $P'$ 关于 $P$ 绝对连续且 $dif P' / dif P <= (1 - alpha)^(-1)$ 几乎处处成立，也当且仅当存在取值于 $[0, 1]$ 的可测权 $w$ 使 $P'(B) = (1 - alpha)^(-1) integral_B w dif P$ 对一切可测集 $B$ 成立。同一邻域中的两个概率测度的总变差距离不超过 $2 alpha$；反之，总变差距离不超过 $2 alpha$ 等价于 $R_alpha (P) inter R_alpha (Q) != emptyset$。]
#proof[三种刻画由 Radon–Nikodym 定理与测度分解相互转换，对偶性则是分解 $P = (1 - alpha) P_0 + alpha Q$ 的改写；总变差的断言归结为取两测度的公共部分。]

在实直线上，这些关系经分布函数传递：$P in cal(V)_alpha (P_0)$ 当且仅当 $P$ 的分布函数形如 $(1 - alpha) F_0 + alpha G$，其中 $G$ 为分布函数；而 $P_0 in R_alpha (P)$ 当且仅当对一切 $x <= y$ 有 $(1 - alpha)(F_0 (y) - F_0 (x)) <= F (y) - F (x)$。两者还关于凸组合封闭。

Huber 损失 $ell_gamma$ 在 $abs(u) <= gamma$ 时取 $u^2 / 2$，其外取 $gamma (abs(u) - gamma / 2)$；它处处可微，导数 $psi_gamma (u) = max(-gamma, min(gamma, u))$ 全局 $1$-Lipschitz，且 $ell_gamma (u) <= min(u^2 / 2, gamma abs(u))$。若 $bb(E)[abs(epsilon)^(1 + kappa)] <= v$ 且 $0 <= kappa <= 1$，则 $bb(E)[psi_gamma (epsilon)^2] <= 2 v gamma^(1 - kappa)$，条件矩的版本同样成立。在实内积空间上，罚 Huber 经验目标
$ abs(s)^(-1) sum_(i in s) ell_gamma (y_i - chevron.l X_i, f chevron.r) + lambda norm(f)^2 $
是 $2 lambda$-强凸的，故在完备 Hilbert 空间中当 $lambda > 0$ 时有唯一极小元 $hat(f)$，并满足 $abs(s)^(-1) sum_(i in s) psi_gamma (y_i - chevron.l X_i, hat(f) chevron.r) X_i = 2 lambda hat(f)$。

#definition[散布 M 估计][称 $rho : bb(R) -> bb(R)$ 为散布损失函数，若它在 $[0, infinity)$ 上连续、单调不减，且 $x mapsto rho (exp x)$ 在 $bb(R)$ 上凸。设 $Y$ 为复数据矩阵，$n$ 为观测数，$S$ 为正定 Hermite 矩阵，散布 M 估计目标为
$ L_(rho, b) (Y, S) = (b n)^(-1) sum_(ell) rho (upright("Re") (y_ell^"H" S^(-1) y_ell)) - log (upright("Re") op("det") S^(-1)). $]

高斯损失 $rho (t) = t$ 的权函数恒为 $1$；Huber 损失在阈值 $c^2$ 内取 $t$，其外取 $c^2 (log(t / c^2) + 1)$，权函数在阈值外为 $c^2 / t$；多元 $t$ 损失为 $frac(nu + 2 N, 2) log(nu + 2 t)$，权函数为 $(nu + 2 N) / (nu + 2 t)$。三者都属于上述损失类，其权函数单调不增且有界。Tyler 损失 $N log t$ 是极限情形：当 $nu -> 0^+$ 时多元 $t$ 损失趋于它（相差常数 $N log 2$），但它不能延拓为散布损失函数。
#theorem[高斯极小与 Tyler 尺度不变性][在高斯损失下，若样本协方差矩阵 $Sigma_Y$ 正定，则 $Sigma_Y$ 是 $L_(rho, 1) (Y, dot)$ 在正定矩阵中的唯一极小点。Tyler 目标在 $S mapsto alpha S$（$alpha > 0$）下不变，其一致性因子则按 $alpha$ 齐次。若 $rho$ 在各 Mahalanobis 距离处可微、导数为 $u$，则沿秩一 Hermite 扰动 $S_0 + t a a^"H"$ 的一阶方向导数给出 Jaffer 必要条件：$t = 0$ 为局部极小点时 $a^"H" S_0^(-1) a = a^"H" S_0^(-1) R_Y S_0^(-1) a$，其中 $R_Y$ 为以 $u$ 加权的样本协方差矩阵。]
#proof[高斯情形把目标化为加权平方损失与行列式项之差，由矩阵的算术—几何平均型不等式取等即得唯一性。Tyler 情形由 $y^"H" (alpha S)^(-1) y = alpha^(-1) y^"H" S^(-1) y$ 直接得到。必要条件由求逆与对数行列式的方向导数公式展开后令一阶项为零得到。]

Lugosi–Mendelson 截尾均值把样本分成两半，在前半样本上取经验分位数作截断区间，在后半样本上对截断后的观测取平均。独立指示变量之和的 Bernstein 上下尾界、Chebyshev 外分位数下界与二阶矩内分位数上界保证阈值以高概率落在内点区间内，并给出截断变量的偏差界与方差界。由此，在强对抗污染下存在显式可测的良性内点集，估计量在其上对任意污染不变，并满足非渐近的次高斯浓度不等式；在随机 Huber 污染下取自适应截断水平可得同样结论。去掉污染水平保护时结论失效。

一维几何中位数恰为两个中心次序统计量之间的闭区间。若至少 $(1 - alpha) N$ 个观测落在以 $mu$ 为中心、半径 $rho$ 的区间内，$alpha < 1 / 2$，则以样本中位数为锚点、取最近的 $k$ 个观测所得的截尾均值与内点均值之差不超过 $frac(4 alpha, 1 - alpha) rho$；逐坐标施行则给出欧氏空间中的相应 $L^2$ 界。

分位数损失 $abs(tau - bb(1)_(nu < 0)) abs(nu)$ 的期望风险以 $tau$ 分位数为极小点：$theta$ 极小当且仅当 $mu((-infinity, theta)) <= tau <= mu((-infinity, theta])$。乘以 Huber 损失得到的非对称光滑版本在 $kappa -> 0^+$ 时按比例 $kappa$ 收敛于分位数损失，其极小点由相应的积分方程刻画。以中点水平 $(2 i + 1) / (2 N)$ 构成的阶梯分位数函数在 $L^1 (0, 1)$ 误差下最优，这正是 $1$-Wasserstein 逼近的离散版本。

最后，在可数生成的可测空间上，Yatracos 选择规则由两两候选之间的近似总变差区分事件与样本频率的集中给出 $3$-稳健保证：样本量取 $ceil(9 (2 log m + log(2 / delta)) / (2 epsilon^2))$ 时，所选分布与目标的距离不超过 $3$ 倍最优候选距离加 $epsilon$，概率至少 $1 - delta$。把候选密度量化成胞腔并按经验胞腔频率作凸组合，则得到不必落在候选族内的 $2$-稳健选择，其样本量随网格数的 $m$ 次幂增长。估计量序列称为定性稳健，若 $theta mapsto P_theta$ 经估计量诱导的分布族在参数集上等度连续；渐近稳健与有限样本稳健分别要求对充分大的样本量一致成立，以及带显式模的一致性。

== 样本协方差的收缩估计与半参数几何

设 $kappa$ 为有限指标集，$X : kappa -> bb(R)^iota$ 为有限样本，记 $n = |kappa|$，$bar(X)$ 为其有限均值。样本协方差取 Bessel 修正的形式
$ S_X = (n-1)^(-1) sum_(i in kappa) (X_i - bar(X))(X_i - bar(X))^top $。
这一矩阵对称且半正定，其迹等于中心化观测的平方范数之和除以 $n-1$；样本量不超过 $1$ 时它恒为零。它对样本重排与整体平移不变，对观测作线性变换 $A$ 时变为 $A S_X A^top$，对数乘 $c$ 则变为 $c^2 S_X$。

#theorem[小样本奇异性][当 $n >= 1$ 时，$op("rank") S_X <= n - 1$；若维数 $p = |iota|$ 满足 $n <= p$，则 $S_X$ 奇异，因而不可能正定。]

证明要点是中心化观测之和为零，故它们张成的空间维数至多为 $n-1$，而 $S_X$ 的像包含于该空间。正定性的几何刻画是：$S_X$ 正定当且仅当没有非零向量与全部中心化观测正交。

为稳定奇异情形，引入对角岭正则化 $S + epsilon I$。它保持对称性与半正定性；当 $epsilon > 0$ 时把半正定矩阵变为严格正定矩阵，行列式严格为正。对厄米矩阵 $S$，每个特征值都平移 $epsilon$，故半正定时所有特征值至少为 $epsilon$。二维的例子表明，两个互异点的样本协方差非零但奇异，三个适当分布的点则已给出正定矩阵。

估计误差的度量取维数归一化的 Frobenius 内积
$ lr(chevron.l A, B chevron.r)_(F,p) = p^(-1) op("tr")(A^top B) $，
及其平方范数。它是对称双线性形式，满足 Cauchy–Schwarz 不等式与非负定性；迹中心化矩阵与任何标量矩阵正交，由此得到绕标量迹倍数的勾股分解，秩一外积也有显式的内积与范数公式。

#definition[Ledoit–Wolf 线性收缩][设 $Sigma$ 为总体协方差，$mu = p^(-1) op("tr") Sigma$ 为平均特征值，$alpha^2 = norm(Sigma - mu I)_(F,p)^2$，$beta^2 = bb(E) norm(S - Sigma)_(F,p)^2$，$delta^2 = bb(E) norm(S - mu I)_(F,p)^2$，其中 $S$ 为 $Sigma$ 的无偏估计。线性收缩估计形如 $rho_1 I + rho_2 S$。]

对无偏估计有精确的正交分解 $delta^2 = alpha^2 + beta^2$，并且均方误差可以精确分解为三项二次式。当 $delta^2 > 0$ 时，最优系数唯一，为 $rho_1^* = (beta^2 / delta^2) mu$ 与 $rho_2^* = alpha^2 / delta^2$，相应最小风险为 $alpha^2 beta^2 / delta^2$。

在有限样本中，用样本平均特征值 $m_n$、样本离差 $d_n^2 = norm(S_n - m_n I)_(F,p)^2$、截断的误差估计 $b_n^2 = min(bar(b)_n^2, d_n^2)$ 与信号离差 $a_n^2 = d_n^2 - b_n^2$ 构造权重 $w_n = b_n^2 / d_n^2$（$d_n^2 = 0$ 时取 $1$），得到估计量 $S_n^* = w_n m_n I + (1 - w_n) S_n$。二阶矩与四阶矩估计给出各统计量的非渐近误差界：涨落项的方差均有显式上界，经验二阶矩矩阵各元素在 $L^4$ 中。逐元素集中不等式在坐标次高斯尾部或标准化 $4m$ 阶矩有界两类假设下给出单元素与最大元素的尾部界。

#theorem[高维 $L^2$ 相合性][在 $p_n / k_n <= C$、总体谱范数一致有界及相应矩条件成立的成比例渐近体制下，$S_n^*$ 的期望二次损失收敛到总体线性收缩 oracle 的期望二次损失，各样本统计量均方收敛到其总体对应量。]

证明思路是把误差写成上述二次展开，逐项用涨落方差界控制，再由 $p_n / k_n$ 有界使各项趋于零。

以下转向半参数模型的几何。设 $P$ 为概率测度，$L_0^2(P)$ 为零均值平方可积函数构成的子空间，其上的正交投影即中心化 $f mapsto f - bb(E) f$。均方可微性由 Hellinger 型的平方余项定义：若 $t^(-2)$ 乘该余项在 $t -> 0$ 时趋于零，则称路径在 $P$ 处以 $g in L^2(P)$ 为得分均方可微。模型 $cal(M)$ 在 $P$ 处的切集是所有此类得分之集，半参数切空间 $cal(T)(cal(M), P)$ 是其线性张成的闭包。对全体概率测度构成的模型，有界倾斜路径实现每个零均值函数，故切空间恰为 $L_0^2(P)$；单点模型则给出严格更小的切空间。

在实 Hilbert 空间中，对具有正交投影的闭子空间 $T_1, T_2$，交替残差算子为 $((I - P_(T_2))(I - P_(T_1)))^m$。

#lemma[交替投影收敛][交替残差迭代依范数收敛到 $T_1^perp inter T_2^perp$ 上的正交投影，相应补近似收敛到闭和 $overline(T_1 + T_2)$ 上的投影；误差由 Friedrichs 对偶余弦给出几何收缩界。]

应用于 $L^2$ 空间时，残差投影就是减去条件期望。设 $m_1 <= m_2$ 为子 $sigma$-代数，则 $L_0^2(P)$ 分解为三个互相正交的部分：$m_1$-可测零均值部分、$m_2$-可测而与 $m_1$-可测部分正交的差分部分，以及与 $m_2$-可测部分正交的残差部分。

#definition[典则梯度与有效协方差][若泛函 $psi$ 沿模型内每条均方可微路径的导数都由切空间上的有界线性算子给出，则称其路径可微；其梯度若各坐标落在 $cal(T)(cal(M), P)$ 中，称为典则梯度 $D^*(P)$。有效协方差为 $V^* = "Cov"_P (D^*(P))$。]

相对于闭的滋扰子空间，有效得分为 $tilde(l)_i = dot(l)_i - Pi(dot(l)_i | T_"nuis")$，有效信息矩阵为其协方差，分块典则梯度为 $tilde(I)^(-1) tilde(l)$。有界可测函数 $f$ 的均值泛函在全模型上路径可微，其典则梯度就是 $f$ 在 $L_0^2(P)$ 上的投影。

最后考虑 $cal(W) times {0,1} times bb(R)$ 上的 AIPW 得分
$ A/(pi(W)) (Y - mu_1(W)) + mu_1(W) - theta $。
其二阶 von Mises 余项可精确写成倾向得分误差与结果回归误差的乘积型偏差：倾向模型或结果模型之一正确时余项为零，由 Cauchy–Schwarz 不等式得到乘积速率界；真得分与协变量—处理滤流的正交差分子空间正交。同时误设两者的具体例子给出非零余项，说明双重稳健性不可加强为无条件稳健。

== 序贯分析：停时、e 过程与变点检测

设 $Omega$ 为样本空间，$cal(F) = (cal(F)_n)_(n in bb(N))$ 为离散时间滤流，$P$ 为其上的概率测度。取值于 $bb(N) union \{infinity\}$ 的随机时间 $tau$ 称为停时，若对每个 $n$ 事件 $lr(\{ tau <= n \})$ 属于 $cal(F)_n$；过程 $X$ 在 $tau$ 处的取值记为 $X_tau$。

#definition[e 变量、检验超鞅与 e 过程][
可积随机变量 $E$ 称为 $P$ 下的 e 变量，若 $E >= 0$ 几乎处处成立且 $integral E dif P <= 1$。适应过程 $M$ 称为检验超鞅，若它是非负超鞅且 $integral M_0 dif P <= 1$；若 $M$ 同时是鞅，则称检验鞅。适应过程 $(E_n)$ 称为 e 过程，若它几乎处处非负，且对任意停时 $tau$，$tau < infinity$ 处的停止值 $E_tau$ 仍为 e 变量。
]

有界停时下的可选停止给出 $bb(E)[M_tau] <= bb(E)[M_0]$，对鞅则取等号；对无界停时，Fatou 型可选停止定理表明非负超鞅的停止值仍可积且期望不增。

#theorem[Ville 最大不等式][
设 $M$ 为非负超鞅且 $bb(E)[M_0] < infinity$，则对任意 $epsilon > 0$，
$ P lr(\{ omega : exists n in bb(N), M_n (omega) >= epsilon \}) <= bb(E)[M_0] / epsilon. $
特别地，若 $bb(E)[M_0] <= 1$，则对任意 $alpha > 0$，事件 $lr(\{ exists n, M_n >= 1 / alpha \})$ 的概率不超过 $alpha$。该界对全部时刻同时成立，因而在任意数据依赖的停时处仍然有效。
]

p 变量是几乎处处取值于 $[0, 1]$ 且对一切 $0 <= alpha <= 1$ 满足 $P(p <= alpha) <= alpha$ 的随机变量；任意统计量 $f$ 的分布函数值与上尾生存函数值都是 p 变量。$p$ 到 $e$ 的校准子是 $[0, 1]$ 上单调不增且 $integral_0^1 g(u) dif u <= 1$ 的函数 $g$；其倒数形式是单调不减且 $integral_0^1 gamma(u)^(-1) dif u <= 1$ 的轮廓校准子 $gamma$。

#theorem[p 到 e 的校准][
设 $p$ 为 $P$ 下的 p 变量。若 $g$ 为校准子，则 $integral g(p) dif P <= 1$，从而 $g(p)$ 是 e 变量；对轮廓校准子同样有 $integral gamma(p)^(-1) dif P <= 1$。若还要求 $g(0) = infinity$、在 $(0, 1]$ 上左连续且积分为 $1$，则称 $g$ 可容许，可容许性等价于在所有校准子中逐点极大。幂校准子 $g(u) = kappa u^(kappa - 1)$（$0 < kappa <= 1$）可容许，Shafer 的平方根校准子是其 $kappa = 1 / 2$ 的特例，Vovk–Wang 的不完全伽马校准子亦然；朴素倒数 $1 / u$ 则不是校准子。
]

随机参数集序列 $(C_n)$ 称为时间一致的 $(1 - alpha)$ 置信序列，若每个事件 $lr(\{ theta in C_n \})$ 关于 $cal(F)_n$ 可测，且对每个 $theta$ 有 $P_theta lr(\{ exists n, theta in.not C_n \}) <= alpha$。

#theorem[e 过程反演与随时有效置信序列][
设对每个 $theta in Theta$，$E^theta$ 是 $P_theta$ 下的 e 过程，$0 < alpha < 1$，并令 $C_n = lr(\{ theta : E^theta_n < 1 / alpha \})$。则 $(C_n)$ 是时间一致的 $(1 - alpha)$ 置信序列，且对任意停时 $tau$ 有 $P_theta lr(\{ tau < infinity, theta in.not C_tau \}) <= alpha$。两类典型的 e 过程由可预测下注财富过程 $K_(n+1) = K_n (1 + lambda_n (X_n - mu_0))$（初值 $K_0 = 1$）与次高斯指数倾斜过程 $M_n = op("exp")(lambda S_n - c lambda^2 n / 2)$ 给出；以 $inter.big_(k <= n) C_k$ 取代 $C_n$ 可得单调收紧的置信序列，而累计失效率不变。
]

设 $S_n = sum_(k < n) X_k$ 为增量序列的部分和。

#theorem[Wald 恒等式][
若 $bb(E)[X_k | cal(F)_k] = mu$、$bb(E)[abs(X_k) | cal(F)_k] <= C$ 且 $bb(E)[tau] < infinity$，则 $S_tau$ 可积，$bb(E)[S_tau] = mu bb(E)[tau]$ 且 $bb(E)[abs(S_tau)] <= C bb(E)[tau]$。若增量为零均值平方可积、$bb(E)[X_k^2 | cal(F)_k] = sigma^2$ 且 $bb(E)[tau] < infinity$，则 $bb(E)[S_tau^2] = sigma^2 bb(E)[tau]$；对独立同分布的一般均值情形，相应地有 $bb(E)[(S_tau - tau mu)^2] = bb(V)[X_0] bb(E)[tau]$。
]

变点检测中，设 $Z_n$ 为对数似然比增量，$L_n = op("exp")(Z_n)$。Page 的加性累积和过程由 $W_0 = 0$、$W_(n+1) = op("max")(W_n + Z_n, 0)$ 递推，告警时间为 $tau_"CUSUM"(h) = op("inf") lr(\{ n : W_n >= h \})$；乘性形式为 $C_(n+1) = op("max")(C_n L_n, 1)$，二者由 $op("exp")(W_n) = C_n$ 相联系。带初值的 Shiryaev–Roberts 过程为 $R_0(r) = r$、$R_(n+1)(r) = (1 + R_n(r)) L_n$，告警时间为 $tau_"SR"(r, B) = op("inf") lr(\{ n : R_n(r) >= B \})$。过程 $W_n$ 等于后缀和的最大值，也等于 $S_n - op("min")_(k <= n) S_k$；$C_n$ 与 $R_n(r)$ 有相应的后缀乘积展开式，且 $C_n <= 1 + R_n(0)$。

#theorem[变点检测的运行长度与延迟界][
若变化前 $bb(E)_0[L_n | cal(F)_n] <= 1$，则 $R_n(r) - (r + n)$ 是超鞅，故 $bb(E)_0[tau_"SR"(r, B)] >= B - r$，相应地 $bb(E)_0[tau_"CUSUM"(h)] >= op("exp")(h)$。若变化后 $bb(E)_1[Z_n | cal(F)_n] >= mu > 0$ 且 $Z_n <= M$，则 $bb(E)_1[tau_"CUSUM"(h)] <= (h + M) / mu$；对独立同分布增量，Lorden 的越界不等式给出 $bb(E)_1[tau_"CUSUM"^+(b)] / b -> 1 / mu$（$b -> infinity$）。Wald 的序贯概率比检验在阈值 $A < B$ 下满足 $P_0("拒绝") <= 1 / B$ 与 $P_1("接受") <= A$，并在非退化的独立同分布情形下几乎必然终止且各阶矩有限；二元 KL 散度的事件数据处理不等式则给出期望样本量的信息下界。
]

其余序贯模型在这一框架下展开。两阶段正态估计中，第一阶段的合并加权样本方差与样本均值独立且服从卡方分布，由此确定的置信区间同时有效，无差异区排序的保证成立，而固定样本量的不可能性结果说明两阶段是必要的。多臂老虎机中，样本均值的集中不等式给出 UCB1 的对数阶伪遗憾界与次优臂拉取次数界。线性模型中，岭精度矩阵 $V_t = eta I + sigma^(-2) sum_(s < t) x_s x_s^"T"$ 满足椭圆势引理 $sum_(t < T) op("min")(1, x_t^"T" V_t^(-1) x_t / sigma^2) <= 2 d op("log")(1 + T B^2 / (eta sigma^2 d))$。条件密度的极大似然估计在适应抽样与独立同分布抽样下均有 $O(op("log")(abs(cal(G)) / delta) / N)$ 阶的累积平方 Hellinger 误差与 $L^1$ 误差；逆二项抽样给出优势比与对数优势比的无偏估计量及其方差界，对称三元 Dirichlet 模型下的 Krichevsky–Trofimov 预测子则给出序贯预测概率。

== 充分性、空间周期图与抽样调查

设 $(Omega, m_0)$ 为可测空间，$(P_theta)_(theta in Theta)$ 为其上的一族概率测度。子 $sigma$-代数 $m subset m_0$ 称为对 $(P_theta)$ 充分，若每个 $m_0$-可测事件 $A$ 的条件概率 $P_theta[A | m]$ 都有与 $theta$ 无关的 $m$-可测版本；对有限测度族，把事件换成有界可测函数，所得条件期望版本同样不依赖于参数。

#definition[充分统计量与最小充分统计量][
可测映射 $T : Omega -> S$ 称为充分统计量，若 $sigma(T)$ 充分；等价地，存在不依赖于参数的马尔可夫核 $kappa : S -> Omega$，它把 $P_theta$ 沿 $T$ 的像测度还原为 $P_theta$。若 $T$ 充分，且对每个充分统计量 $U$ 都有可测映射 $f$ 使 $T = f(U)$ 在公共零测集之外成立，则称 $T$ 最小充分。
]

充分性对包含关系与后复合封闭：包含充分 $sigma$-代数的子 $sigma$-代数仍充分，充分统计量与可测映射复合后仍充分，只要复合映射有可测左逆。Halmos–Savage 控制引理表明，被 $sigma$-有限测度控制的概率测度族等价于一个可数凸组合 $Q = sum_n w_n P_(theta_n)$。

#theorem[Fisher–Neyman 分解定理][
设 $(P_theta)$ 被 $sigma$-有限测度 $mu$ 控制，密度为 $p_theta$。则子 $sigma$-代数 $m$ 充分当且仅当存在非负的 $m$-可测函数 $g_theta$ 与非负可测函数 $h$，使 $p_theta = g_theta h$ 在 $mu$-几乎处处成立；统计量 $T$ 充分当且仅当 $p_theta (x) = g_theta (T(x)) h(x)$ 在 $mu$-几乎处处成立。
]
#proof[充分性方向在控制测度 $Q$ 下取条件期望，$g_theta$ 即 $upright("d") P_theta / upright("d") Q$ 关于 $m$ 的条件期望，它给出不依赖于参数的版本；反方向由密度的分解直接构造可测版本。]

若对一切 $theta$ 有 $p_theta (x) = c p_theta (x')$，$c > 0$，则称两点处的似然成比例。Lehmann–Scheffé 判据表明，只要充分统计量 $T$ 在似然成比例时取相同值，$T$ 就最小充分；参数空间可数或可分且密度连续时在公共零测集之外成立，离散样本空间上无需可数性或连续性假设。两次独立 Bernoulli 试验之和充分且最小充分，常值统计量则不充分。

称族 $(Q_theta)$ 完全，若每个可积且对一切 $theta$ 期望为零的实统计量都几乎处处为零。满秩指数族完全：一维情形由矩母函数到特征函数的唯一性得到，多元情形逐坐标化归，正态–卡方三参数族为其特例；中心化正态尺度族则不完全，$g(x) = x$ 即反例。完全性给出 Lehmann–Scheffé 唯一性：期望相同的两个可测函数几乎处处相等，平方可积无偏估计 $g_0(T)$ 即一致最小方差无偏估计。

#theorem[Basu 定理][
若 $T$ 是完全充分统计量，$A$ 是辅助统计量，即其分布不依赖于参数，则 $T$ 与 $A$ 独立。
]
#proof[充分性给出 $A$ 的有界可测函数的条件期望的、与参数无关的版本；两个这样的版本之差期望恒为零，由完全性几乎处处为零，故条件期望等于无条件期望。]

两个测度的版本同样成立：若 $P_1$ 关于 $P_0$ 的密度形如 $g(T(omega))$，则 $T$ 对 $(P_0, P_1)$ 充分，反之亦然；与 $T$ 在 $P_0$ 下独立的统计量在 $P_1$ 下仍独立，并成为辅助统计量。Neyman–Pearson 引理则断言似然比超过阈值的检验在其自身的第一类错误水平下最有力。

#theorem[Cochran 定理][
设 $X_1, dots, X_n$ 相互独立且都服从 $N(mu, sigma^2)$，$sigma > 0$。则样本均值 $bar(X)$ 与残差平方和 $S = sum_i (X_i - bar(X))^2$ 独立，$bar(X)$ 服从 $N(mu, sigma^2/n)$，而 $S/sigma^2$ 服从 $chi^2_(n-1)$。
]
#proof[平行轴恒等式 $sum_i (x_i - c)^2 = S(x) + n (bar(x) - c)^2$ 把平方和分解为正交的两部分，正态密度在正交变换下不变，故两部分独立且分布如上。]

两样本情形是同一分解的特例：合并均值与归一化对比 $sqrt(frac(n_1 n_2, n_1 + n_2)) (bar(Y) - bar(X))$ 独立，分布分别为 $N(mu, sigma^2/(n_1 + n_2))$ 与 $N(0, sigma^2)$。

设 $D subset bb(Z)^d$ 为有限格点集，$h : D -> bb(C)$ 为锥化函数，$X$ 为 $D$ 上的复值场，$e_s$ 为格点 $s$ 的特征。记锥化能量 $H(D, h) = sum_(s in D) norm(h(s))^2$，则锥化离散傅里叶变换为 $J_(D,h)(X; x) = H(D, h)^(-1/2) sum_(s in D) h(s) X(s) e_s(x)$，锥化周期图为 $I_(D,h)(X; x) = H(D, h)^(-1) norm(sum_(s in D) h(s) X(s) e_s(x))^2$。相应地，滞后 $k$ 处的锥化经验自协方差为 $hat(gamma)_(D,h)(X; k) = H(D, h)^(-1) sum_(p_1 - p_2 = k) h(p_1) overline(h(p_2)) X(p_1) overline(X(p_2))$，周期图正是它在滞后差集 $D - D$ 上按特征展开的结果。矩形格点盒上成立离散的特征正交关系与 Parseval–Plancherel 恒等式；减去常数均值不改变非零频率处的周期图。

记 $L(I, g) = integral_(bb(T)^d) (op("log") g(x) + I(x)/g(x)) dif x$ 为环面上的 Whittle 伪似然泛函，$d_(upright("IS"))(a, b) = a/b - op("log")(a/b) - 1$ 为 Itakura–Saito 散度。

#theorem[Whittle 伪似然的可辨识性与强制性][
设 $f, g$ 为 $d$ 维环面上严格正的连续谱密度。则 $L(f, g) - L(f, f) = integral_(bb(T)^d) d_(upright("IS"))(f(x), g(x)) dif x$，且 $L(f, g) = L(f, f)$ 当且仅当 $g = f$；若 $0 < f(x), g(x) <= M$，则 $integral_(bb(T)^d) (f(x) - g(x))^2 dif x <= 2 M^2 (L(f, g) - L(f, f))$。
]
#proof[逐点估计 $frac((a - b)^2, 2 op("max")(a, b)^2) <= d_(upright("IS"))(a, b)$ 给出强制性，而散度为零当且仅当 $a = b$；对 $x$ 积分即得结论。]

该结论在傅里叶网格上逐点成立。经验风险可与期望周期图的风险交换积分次序，有限样本偏差由 $g$ 的正下界控制，由此得到有限候选族上近似 Whittle 估计的 $L^2$ 相合性。

设 $U$ 为有限总体，$S$ 为随机抽样设计，一阶与二阶入样概率分别为 $pi_ell = mu(lr(\{ omega : ell in S(omega) \}))$ 与 $pi_(ell ell') = mu(lr(\{ omega : ell, ell' in S(omega) \}))$。Horvitz–Thompson 估计量为 $hat(F) = sum_(ell in S(omega)) f(ell)/pi_ell$；Hájek 均值估计量则以样本权重自归一化，当权重为入样概率的倒数且其和等于总体容量时，它就是 $hat(F)/N$。

#theorem[Horvitz–Thompson 估计量的矩][
若入样事件可测且 $f$ 的支集上 $pi_ell > 0$，则 $integral hat(F) dif mu = sum_(ell in U) f(ell)$，且其设计协方差由一、二阶入样概率显式确定。均匀 $q$-子集抽样下 $pi_ell = q/N$，方差为 $frac(N - q, q (N - 1)) lr((N sum_ell f(ell)^2 - lr((sum_ell f(ell)))^2))$。
]
#proof[按每个总体单元的入样指示函数展开并逐项积分即得无偏性；方差由指示函数两两乘积的期望决定，故只依赖二阶入样概率。]

设计协方差估计量在一、二阶入样概率均为正时无偏。对强度为 $t$ 的区组设计，均匀抽取区组在不超过 $t$ 阶上与不放回简单随机抽样具有相同的联合入样概率，即下降阶乘之比 $n^((s))/N^((s))$；但低阶入样概率一般不足以决定高阶矩。

== 生存函数、风险函数与老化类

设 $mu$ 为实直线上的概率测度，$F_mu$ 为其分布函数。生存分析的基本对象是由它导出的生存函数、风险函数以及两个积分型寿命泛函。

#definition[生存函数与风险函数][
生存函数为 $S_mu(t) = 1 - F_mu(t)$，累积风险函数为 $Lambda_mu(t) = -log S_mu(t)$，当 $S_mu(t) = 0$ 时取值为 $0$。受限平均生存时间为 $integral_0^tau S_mu(t) dif t$；平均剩余寿命为
$ m_mu(t) = frac(integral_t^infinity S_mu(u) dif u, S_mu(t)) . $
若 $F_mu$ 在 $t$ 处可微且导数为 $f(t)$，则风险率为 $f(t)/S_mu(t)$。失败几率函数 $O_mu(t) = F_mu(t)/S_mu(t)$ 在 $S_mu(t) > 0$ 处等于 $exp(Lambda_mu(t)) - 1$，并且单调不减、右连续。
]

#definition[老化类][
称 $mu$ 具有递增失效率，若对 $0 <= s <= t$ 与 $delta >= 0$ 有 $S_mu(t + delta) S_mu(s) <= S_mu(s + delta) S_mu(t)$；将不等号反向即得递减失效率。若对一切 $s, t >= 0$ 有 $S_mu(s + t) <= S_mu(s) S_mu(t)$，则称 $mu$ 为新优于旧；反向不等式给出新劣于旧。递增平均失效率由 $S_mu(t)^alpha <= S_mu(alpha t)$（$0 < alpha <= 1$，$t >= 0$）定义；递增几率率指 $O_mu$ 在 $lr(\{ t >= 0 | S_mu(t) > 0 \})$ 上为凸函数；平均剩余寿命在正生存区上单调不减或单调不增，分别给出递增或递减平均剩余寿命类。
]

#theorem[老化类的刻画与层级][
设 $mu$ 为概率测度。则 $mu$ 具有递增失效率当且仅当 $Lambda_mu$ 在 $lr(\{ t >= 0 | S_mu(t) > 0 \})$ 上为凸函数；若此外 $S_mu$ 连续且 $F_mu$ 可微，则这又等价于风险率 $t |-> f(t)/S_mu(t)$ 单调不减。递减失效率相应地等价于 $Lambda_mu$ 的凹性与风险率的单调不增。层级方面，满足 $S_mu(0) = 1$ 的递增失效率测度是新优于旧的，递减失效率测度是新劣于旧的；可积的递增失效率测度具有递减的平均剩余寿命，可积的递减失效率测度具有递增的平均剩余寿命；递增失效率还推出递增几率率。
]

把定义中的交叉相乘不等式取对数，即得累积风险函数的凸性或凹性；层级蕴含由上述不等式在特殊点的取值直接得到。离散时间的情形平行成立：对非负单调不增的序列 $S(n)$，条件 $S(n+1) S(m) <= S(m+1) S(n)$（$m <= n$）等价于对数凹性 $S(n) S(n+2) <= S(n+1)^2$，并给出几何型上界 $S(H) <= S(n_0) (S(n_0+1)/S(n_0))^(H - n_0)$。

#definition[生存序][
对概率测度 $mu, nu$，通常随机序指 $S_mu(t) <= S_nu(t)$ 对一切 $t$ 成立；风险率序指对 $0 <= s <= t$ 有 $S_mu(t) S_nu(s) <= S_mu(s) S_nu(t)$；平均剩余寿命序指在 $S_mu(t) > 0$ 的地方有 $S_nu(t) > 0$ 且 $m_mu(t) <= m_nu(t)$。离散度序指对 $0 < p < q < 1$ 有 $Q_mu(q) - Q_mu(p) <= Q_nu(q) - Q_nu(p)$，其中 $Q$ 为分位数函数。凸变换序指 $x |-> Q_nu(F_mu(x))$ 在 $lr(\{ x | 0 < F_mu(x) < 1 \})$ 上为凸函数。
]

#theorem[序之间的桥接][
设 $f, g$ 为概率密度，且比值 $g/f$ 在正半轴上单调不减，则相应的概率测度 $mu, nu$ 满足风险率序，并在二者一阶矩有限且 $S_nu(0) > 0$ 时满足平均剩余寿命序，因而满足通常随机序。对连续分布，凸变换序自反且传递，而 $mu$ 与 $nu$ 互相满足凸变换序当且仅当二者相差一个正仿射变换。若 $mu$ 具有对数凹密度，则对任意概率测度 $nu$，卷积 $mu * nu$ 在离散度序下支配 $mu$；若 $mu$ 无原子且具有递减失效率，则风险率序还推出离散度序。
]

指数样本的次序统计量间距是这一理论的经典模型。设 $X_(1:n) <= dots <= X_(n:n)$ 为参数 $theta > 0$ 的指数分布独立样本的次序统计量，$D_i = X_(i:n) - X_(i-1:n)$。Sukhatme 定理断言各 $D_i$ 相互独立且 $D_i$ 服从参数为 $(n-i) theta$ 的指数分布；Rényi 表示进一步指出归一化间距 $W_i = (n-i) D_i$ 是独立同分布的指数变量。由此，II 型删失下的总试验时间统计量 $sum_(i=1)^m X_(i:n) + (n-m) X_(m:n)$ 服从形状参数为 $m$ 的伽马分布，删失前缀的联合密度按 Fisher–Neyman 准则分解，说明该统计量是充分统计量，其后的间距与它相互独立。

在比例风险模型 $S_mu(t) = S_(mu_0)(t)^theta$ 之下，设 $E$ 为实内积空间，$z_i in E$ 为协变量。风险集 $R_i = lr(\{ j | t_i <= t_j \})$ 上的权重
$ w_(i j)(beta) = frac(exp(lr(chevron.l beta, z_j chevron.r)), sum_(k in R_i) exp(lr(chevron.l beta, z_k chevron.r))) $
给出 Breslow–Cox 部分对数似然 $ell(beta) = sum_(delta_i = 1) (lr(chevron.l beta, z_i chevron.r) - log sum_(j in R_i) exp(lr(chevron.l beta, z_j chevron.r)))$。它在 $E$ 上全局凹，得分向量为零当且仅当该点是全局极大点；若风险集内的协变量差张成 $E$，则它严格凹，极大点至多一个。

#definition[Kaplan–Meier 估计][
设 $t_i$ 为观测时间，$delta_i$ 为未删失指示。记 $Y(u)$ 为满足 $u <= t_i$ 的指标个数，$d(u)$ 为满足 $t_i = u$ 且 $delta_i = 1$ 的指标个数。Nelson–Aalen 累积风险估计为 $hat(Lambda)(x) = sum_(u <= x) d(u)/Y(u)$，Kaplan–Meier 乘积极限估计为 $hat(S)(x) = product_(u <= x) (1 - d(u)/Y(u))$，Greenwood 方差估计为
$ hat(V)(x) = hat(S)(x)^2 sum_(u <= x) frac(d(u), Y(u)(Y(u) - d(u))) , $
其中求和与求积遍历所有不超过 $x$ 的观测事件时刻。
]

#theorem[乘积极限估计的性质][
$hat(S)$ 在 $bb(R)$ 上单调不增且右连续，并在每一点满足跳跃关系 $hat(S)(x) = hat(S)(x-) (1 - d(x)/Y(x))$；它严格为正当且仅当每个不超过 $x$ 的事件时刻都有 $d(u) < Y(u)$。Breslow 指数估计满足 Fleming–Harrington 不等式 $hat(S)(x) <= exp(-hat(Lambda)(x))$，两者之差由事件时刻上的二次项之和控制。在完全观测（允许结）时，$hat(S)$ 恒等于经验生存函数，Greenwood 估计化为二项插值方差，且 $hat(S)(x)$ 无偏。记 $hat(K)$ 为对删失时刻构造的乘积极限估计，则有 Gill 恒等式 $Y(x+)/n = hat(S)(x) hat(K)(x)$。
]

在独立右删失之下，观测时间 $Z = min(T, C)$ 的生存函数为 $S_T S_C$，未删失子分布函数的导数与删失的生存因子相消，因此由可观测分布可以唯一恢复 $S_T$；但删失与失效相依时不可识别。竞争风险的情形中，各因的累积发生函数之和等于失效时间边缘的分布函数。

对独立同分布且分布函数连续的序列，第 $k$ 个上记录值的生存函数为 $S_mu(x) sum_(s=0)^k (-log S_mu(x))^s / s!$，它关于 $mu$ 的密度为 $(-log S_mu(x))^k/k!$，指数分布时即为 Erlang 分布。Gini 平均差在指数分布下等于参数的倒数，在均匀分布下等于区间长度的三分之一；可积的新优于旧分布的 Gini 指数不超过 $1/2$，新劣于旧分布不小于 $1/2$。

== 平稳序列的二阶结构、相依度量与中心极限定理

设 $(Omega, cal(F), mu)$ 为概率空间，$X = (X_t)_(t in bb(Z))$ 为实值离散时间随机过程。若每个 $X_t in L^2 (mu)$，其期望不随 $t$ 改变，且协方差只依赖时间差，则称 $X$ 弱平稳；此时称 $gamma_X (h) = "Cov"_mu (X_h, X_0)$ 为滞后 $h$ 的自协方差，而 $sum_(h in bb(Z)) gamma_X (h)$ 称为长期方差。对有限样本 $x_1, dots, x_n$，取样本自协方差 $hat(gamma)_n (h) = n^(-1) sum_(i - j = h) x_i x_j$；带宽为 $b$ 的 Bartlett 核估计量 $hat(Omega)_(n, b) = sum_(abs(h) <= b) (1 - abs(h)/(b+1)) hat(gamma)_n (h)$ 可写成重标度的窗口平方和，因而对任何样本恒非负。复化后的自协方差序列在加法群 $bb(Z)$ 上正定，由此得到谱表示。

#theorem[Herglotz 谱表示与长期方差][若 $X$ 弱平稳，则存在单位圆上的有限正测度 $nu$，使 $gamma_X (h) = integral e^(i h theta) dif nu (theta)$ 对一切 $h in bb(Z)$ 成立。若还有 $sum_(h in bb(Z)) abs(gamma_X (h)) < infinity$，则 $n^(-1) "Var"_mu (sum_(t=0)^(n-1) X_t) -> sum_(h in bb(Z)) gamma_X (h)$。]

#proof[正定性由协方差的 Gram 形式给出，Herglotz 定理随即给出谱测度；长期方差的极限由 Fejér 部分和的精确方差恒等式取 Cesàro 极限得到。]

相依结构可以用混合系数刻画。记 $cal(F)^t_(-infinity)$ 为由 $sigma(X_s)$（$s <= t$）生成的子 $sigma$-代数，$cal(F)^infinity_t$ 为由 $sigma(X_s)$（$s >= t$）生成的子 $sigma$-代数。

#definition[混合系数][对同一概率空间上的两个子 $sigma$-代数 $cal(A), cal(B)$，令 $alpha(cal(A), cal(B)) = sup_(A in cal(A), B in cal(B)) abs(mu(A inter B) - mu(A) mu(B))$，$phi(cal(A), cal(B)) = sup_(A in cal(A), B in cal(B), mu(A) > 0) abs(mu(A inter B) / mu(A) - mu(B))$，以及 $beta(cal(A), cal(B)) = frac(1, 2) d_("TV")(Delta_* mu, mu_(cal(A)) times.o mu_(cal(B)))$，其中 $Delta$ 为对角嵌入，$mu_(cal(A))$、$mu_(cal(B))$ 为限制在相应子 $sigma$-代数上的边缘测度。沿过程令 $alpha_X (k) = sup_(t in bb(Z)) alpha(cal(F)^t_(-infinity), cal(F)^infinity_(t+k))$，$phi_X (k)$ 与 $beta_X (k)$ 同理。]

在概率空间上恒有 $2 alpha <= phi <= 1$、$alpha <= 1/4$ 与 $alpha <= beta <= 1$；三个系数都关于两个变元对称，并关于子 $sigma$-代数的粗化单调。系数为零当且仅当两个子 $sigma$-代数独立。有限状态可逆惰性 Markov 链的强混合系数可用谱隙或瓶颈导通率给出几何上界。另一类相依结构是周期为 $T$ 的广义循环平稳过程：其均值与自相关在时间平移 $T$ 下不变，最小周期唯一且整除一切周期；Gladyshev 的多相提升表明，周期为 $T$ 的循环平稳过程恰好对应于 $T$ 维向量值弱平稳过程。

#theorem[Ibragimov–Davydov 协方差不等式][设 $U$ 关于 $cal(A)$ 可测，$V$ 关于 $cal(B)$ 可测。若 $abs(U) <= M_U$、$abs(V) <= M_V$ 几乎处处，则 $abs("Cov"_mu (U, V)) <= 4 alpha(cal(A), cal(B)) M_U M_V$；若 $U in L^1 (mu)$ 且 $V in L^(infinity)(mu)$，则 $abs("Cov"_mu (U, V)) <= 2 phi(cal(A), cal(B)) norm(U)_1 norm(V)_(infinity)$；若 $p > 2$ 且 $U, V in L^p (mu)$，则 $abs("Cov"_mu (U, V)) <= 10 alpha(cal(A), cal(B))^(1 - 2/p) norm(U)_p norm(V)_p$。]

#proof[对 $U$ 与 $V$ 作水平集截断，再用条件期望把截断后的协方差分解为两个混合偏差之和，最后对各段用 Hölder 不等式；对称情形取 $p = q$。]

#definition[因果线性过程与 $M_p$-混合][设 $(epsilon_t)_(t in bb(Z))$ 为零均值弱白噪声。给定单侧滤波器 $(psi_j)_(j in bb(N))$，称 $X_t = sum_(j=0)^infinity psi_j epsilon_(t-j)$ 为因果线性过程。若存在过程族 $(Psi^(m)_t)$ 与趋于零的确定性序列 $(rho_m)$，使 $norm(X_t - Psi^(m)_t)_(L^p) <= rho_m$，且相隔足够远的两组坐标相互独立，则称 $X$ 为 $M_p$-混合，速率 $rho_m$。]

当滤波器绝对可和时，$gamma_X (h) = sigma^2 sum_(k=0)^infinity psi_k psi_(k + abs(h))$；若 $sum_j j abs(psi_j) < infinity$，则 Beveridge–Nelson 分解表明 $n^(-1/2) sum_(t=1)^n X_t$ 与 $(sum_j psi_j) n^(-1/2) sum_(t=1)^n epsilon_t$ 的 $L^2$ 距离一致有界，余项均方趋于零。有理传递级数 $D(X) / C(X)$ 在 $C$ 的根全部落在单位圆外时具有指数衰减且绝对可和的脉冲响应，相应的自协方差 Toeplitz 矩阵严格正定。函数相依度量与 $L^p$-$m$-可逼近性给出类似的部分和方差界与经验协方差速率。

当二阶结构随时间变化时，可把整数轴按严格递增的断点分成若干段，要求每一段上过程局部联合平稳；均值在断点处发生跳跃的结构突变过程即为其例，而滑动窗口样本自协方差矩阵总是半正定的，在远离断点处具有无偏性。趋势平稳过程 $X = m + epsilon$ 的简单指数平滑滤波 $S_(t+1) = (1 - alpha) S_t + alpha X_t$（$0 < alpha < 1$）满足偏差恒等式与 Lipschitz 界，其噪声方差收敛到由几何衰减自协方差给出的渐近平滑方差。另一类无需混合的激励条件是块鞅小球条件：若过程关于滤子适应且每个长度为 $k$ 的块在每个方向上以概率 $p$ 超过阈值，则其经验 Gram 矩阵以高概率具有 Loewner 下界。

#theorem[相依序列的中心极限定理][设 $X$ 为中心化严格平稳实过程。若 $X_0 in L^(12)(mu)$ 且 $alpha_X (n) = O(n^(-5))$，或者 $X$ 为 $M_p$-混合（$p > 2$）且速率 $rho_m = O(m^(-A))$（$A > 1$），则只要长期方差 $nu^2 > 0$，就有 $n^(-1/2) sum_(t=1)^n X_t$ 依分布收敛于 $cal(N)(0, nu^2)$。]

#proof[两种情形都采用 Bernstein 的大块—小块分解：小块部分由混合系数控制为可忽略，大块部分借助特征函数耦合化为独立和，再分别用四阶矩界与 Lyapunov 判据完成。]

例如因果 AR(1) 过程 $X_t = sum_(k=0)^infinity phi^k epsilon_(t-k)$（$abs(phi) < 1$）是严格平稳的 $M_p$-混合过程，其自协方差为 $gamma_X (h) = phi^(abs(h)) sigma^2 / (1 - phi^2)$，因而满足上述中心极限定理。

== 时间序列的混合性、极限定理与统计推断

设 $(Omega, cal(F), P)$ 为概率空间，$X = (X_t)_(t in bb(Z))$ 为实值双边随机过程。若每个坐标可测，且整数平移后的过程与原过程同分布，则称 $X$ 严格平稳。记 $cal(F)_k$ 为由 $X_i$（$i <= k$）生成的过去 $sigma$-代数，$cal(F)_(-infinity)$ 为其交，称为远过去尾 $sigma$-代数。若 $V$ 严格平稳、$V_0 in L^1(P)$，且 $bb(E)[V_0 | cal(F)_(-infinity)] = mu_V$ 几乎处处成立，则平移不变性给出 $bb(E)[V_k | cal(F)_(-infinity)] = mu_V$；沿递减滤子的条件期望在 $L^2$ 中收敛到尾条件期望，由此得到按过去 $sigma$-代数分层的加权平均依 $L^1$ 收敛于 $mu_V$ 的大数定律。

称 $epsilon = (epsilon_t)_(t in bb(Z))$ 为方差 $sigma^2$ 的弱白噪声，若每个坐标属于 $L^2(P)$、均值为零、方差恒为 $sigma^2$，且不同坐标的协方差为零。弱白噪声必为弱平稳，自协方差序列绝对可和，长程方差恰为 $sigma^2$，有限个带时滞的线性组合彼此正交。过差分过程 $X_t = epsilon_t - epsilon_(t-1)$ 弱平稳而长程方差为零，移动平均过程 $X_t = epsilon_t + epsilon_(t-1)$ 则不是弱白噪声。

#definition[最大相关系数与 $rho$-混合][设 $cal(A), cal(B)$ 为 $cal(F)$ 的子 $sigma$-代数，定义
  $ rho(cal(A), cal(B)) = sup lr(\{ abs(bb(E)[f g]) / (norm(f)_(L^2) norm(g)_(L^2)) | f in L^2(cal(A)), g in L^2(cal(B)), bb(E) f = bb(E) g = 0 \}) $.
  对过程 $X$，令 $rho_X(k) = sup_(t in bb(Z)) rho(cal(F)_t, cal(F)^(t+k))$，其中 $cal(F)^(t+k)$ 为由 $X_i$（$i >= t+k$）生成的未来 $sigma$-代数；$rho_X(k) -> 0$ 时称 $X$ 为 $rho$-混合的。]

最大相关系数介于 $0$ 与 $1$ 之间，关于两个 $sigma$-代数对称，并随它们的粗化或细化单调；它为零当且仅当二者独立，且以四倍控制强混合系数。系数 $rho_X(k)$ 关于滞后单调不增，在逐坐标可测变换下不增，并有协方差不等式：若 $f in L^2(cal(A))$，$g in L^2(cal(B))$，则 $abs("Cov"_P(f, g)) <= rho(cal(A), cal(B)) sqrt("Var"_P(f)) sqrt("Var"_P(g))$。

#theorem[方差慢变性与中心极限定理][设 $X$ 严格平稳、$X_0 in L^2(P)$，记 $S_n = sum_(i=1)^n X_i$，$sigma_n^2 = "Var"_P(S_n)$。若 $X$ 为 $rho$-混合且 $sigma_n^2 -> infinity$，则 $h(x) = sigma_(floor(x))^2 / x$ 在 $+infinity$ 处慢变；若进一步 $X$ 中心化且平方族一致可积，则 $S_n / sigma_n$ 依分布收敛于标准正态分布。]

#proof[把部分和切成 $k$ 段长为 $m$、间隙为 $p$ 的块。最大相关不等式给出分离块方差的近似 $abs("Var"_P(B_(k,m,p)) - k sigma_m^2) <= k(k-1) rho_X(p+1) sigma_m^2$，特征函数相应地分解为各块特征函数之积，误差同样由 $rho_X(p+1)$ 控制。再令块数与间隙趋于无穷，并用标准差的次可加性与方差的慢变性替换块长。]

二次型的大数定律依赖矩阵的 Schur 掩码分解：带宽为 $q$ 的 Fejér 型掩码 $M_q (i, j) = max(1 - abs(i - j) / q, 0)$ 与矩阵作 Hadamard 乘积是算子范数压缩，严格下三角掩码则满足对数型算子范数界。

#theorem[二次型的大数定律][设 $X$ 严格平稳且二阶矩有限，$bb(E)[X_0 | cal(F)_(-infinity)] = 0$ 几乎处处成立，且对一切 $k$ 有 $bb(E)[X_0 X_k | cal(F)_(-infinity)] = bb(E)[X_0 X_k]$ 几乎处处成立。若实矩阵列 $A_n$ 的算子范数满足 $norm(A_n) <= 1$，则中心化二次型 $frac(1, n)(sum_(i,j < n) A_n (i, j) X_i X_j - bb(E) sum_(i,j<n) A_n (i, j) X_i X_j)$ 依 $L^1(P)$、从而依概率收敛于 $0$。]

#proof[将 $A_n$ 分解为块对角部分与严格下三角部分：前者由掩码的压缩性与平稳性化为自协方差的有限和，后者由对数型算子范数界与偏移后的条件期望正交性控制交叉项。]

$S$-混合用一族可测的逼近块过程刻画：若 $X_t$ 为 $Upsilon_t^((m))$ 的 $L^2$ 极限，逼近误差由趋于零的 $gamma_m$ 控制，且相距足够远的两块逼近向量渐近独立，误差由 $delta_m$ 控制，则称 $X$ 为 $S$-混合的。对独立同分布的中心化 $L^2$ 新息与 $abs(phi) < 1$，因果一阶自回归过程 $X_t = sum_(k >= 0) phi^k epsilon_(t-k)$ 几乎处处绝对收敛并严格平稳，截断误差为 $bb(E)[(X_t - Upsilon_t^((m)))^2] = phi^(2(m+1)) "Var"(epsilon_0) / (1 - phi^2)$，因而满足 $S$-混合且尾速率超多项式衰减。时间上恒定的非退化随机变量则严格平稳而不满足 $S$-混合。

#theorem[经验分布函数的四阶矩界与紧性][设 $X$ 严格平稳且 $S$-混合，$X_0$ 的分布函数 $F$ 满足 $theta$-Hölder 条件，混合指数 $A > 4$。记 $F_n(x) = frac(1, n) sum_(t=1)^n 1_(X_t <= x)$ 与 $D_n = sup_(x in bb(R)) abs(F_n(x) - F(x))$，则存在与 $n$ 无关的 $M$ 使 $bb(E)[(sqrt(n) D_n)^4] <= M$，从而 $sqrt(n) D_n$ 依概率有界。]

#proof[先对概率质量至少为 $(4n)^(-1)$ 的竖直带建立一致的四阶矩界，非对角项由两块的渐近独立性与 Hölder 正则性吸收；再用左射线与二进分位数的链式分解把任意区间化为可数多个竖直带。]

对因果线性过程，设 $X_t = sum_(j=0)^infinity psi_j Z_(t-j)$，新息独立同分布、均值为零、四阶矩有限，且 $sum_(j >= 0) abs(psi_j) < infinity$。记 $hat(gamma)_N(h) = frac(1, N) sum_(t=1)^(N-h) (X_t - bar(X))(X_(t+h) - bar(X))$ 与 $hat(rho)_N(h) = hat(gamma)_N(h) / hat(gamma)_N(0)$，则 $hat(gamma)_N(h)$ 均方相合且依概率相合，$hat(rho)_N(h)$ 在 $gamma(0) > 0$ 时依概率相合。

#theorem[样本自协方差与样本自相关的中心极限定理][在上述假设下，对每个固定的 $K$，$sqrt(N)(hat(gamma)_N(h) - gamma(h))_(0 <= h <= K)$ 依分布收敛于正态向量，其协方差矩阵由 Bartlett 公式给出且半正定；若 $gamma(0) > 0$，则 $sqrt(N)(hat(rho)_N(h) - rho(h))_(1 <= h <= K)$ 依分布收敛于 $J W J^top$，其中 $W$ 为自协方差的极限协方差，$J$ 为自相关变换的 Jacobi 矩阵。]

#proof[用四阶矩的有限样本方差界与对截断阶数一致的 $L^2$ 尾界，把样本自协方差化为有限阶滑动平均的滞后乘积和，再计算特征函数；自相关的结论由 Jacobi 矩阵的合同恒等式得到。]

在系统辨识方面，设 $y_t = Theta_* x_t + w_t$，$norm(w_t)_infinity <= w_max$。集员不确定集 $cal(S)_T = inter.big_(t < T) lr(\{ Theta | norm(y_t - Theta x_t)_infinity <= w_max \})$ 包含真参数，是凸集，并随观测期数单调缩小。若回归元有界并满足块鞅小球的激励条件，扰动各坐标满足线性边界访问条件，即落入距边界 $ell$ 邻域的概率至少为 $c_w ell$，则其直径以至少 $1 - delta$ 的概率不超过 $C sqrt((log T) / T)$ 型的量，$C$ 与 $T$ 无关；均匀分布与截断高斯分布的扰动都满足该条件。

== 两样本检验：有限样本校准与置换渐近理论

设 $G$ 为有限群，作用在样本空间 $cal(X)$ 上，$T : cal(X) -> bb(R)$ 为检验统计量。对 $x in cal(X)$，群随机化 $p$ 值是
$ p_G(T; x) = frac(|lr(\{ g in G : T(x) <= T(g dot x) \})|, |G|) . $
沿任一轨道 $G dot x$，满足 $p_G(T; h dot x) <= alpha$ 的元素不超过 $alpha |G|$ 个，这就是下述校准结论的确定性来源。

#theorem[群随机化检验的有限样本校准][
  若零假设下 $X$ 的分布在 $G$ 的作用下不变，则对每个 $alpha in [0,1]$ 都有
  $ bb(P)(p_G(T; X) <= alpha) <= alpha . $
]
#proof[在每条轨道上逐点计数，再按 $G$-不变的分布对各轨道取平均。]

现取配对差向量 $d = (d_1, dots, d_n)$。对指标子集 $s$，把 $d_i$（$i in s$）换成 $-d_i$ 所得的向量记作 $d^s$。若对每个 $s$ 都有 $d^s tilde.eq d$，则称 $d$ 的分布坐标符号翻转不变；若 $-d tilde.eq d$，则称其全局符号翻转不变。前者蕴含后者，而后者等价于 $d$ 的分布对取负不变。

记非零坐标的个数为 $m$，其中正号的个数为 $s_+$。条件于非零差，符号检验的单侧精确 $p$ 值为
$ 2^(-m) sum_(k = s_+)^m binom(m, k) $，
双侧 $p$ 值取 $min(1, 2 min(p_+(d), p_+(-d)))$。符号秩检验则先舍去零差，对 $|d_i|$ 取中秩 $r_i$（零差处取 $0$），令
$ W^+(d) = sum_(d_i > 0) r_i $，
其单侧精确 $p$ 值为 $2^(-n) |lr(\{ s : W^+(d) <= W^+(d^s) \})|$，双侧 $p$ 值同样由两个方向取小者加倍并截断于 $1$。

#theorem[配对符号检验与符号秩检验的校准][
  在坐标符号翻转不变的零假设下（特别地，当各坐标独立且对称时），上述单侧 $p$ 值满足 $bb(P)(p <= alpha) <= alpha$，双侧 $p$ 值亦然。
]
#proof[零假设使符号翻转群的作用保持分布不变，故随机化 $p$ 值的轨道计数论证逐字适用。]

对两个独立样本 $x in bb(R)^m$、$y in bb(R)^n$，合并方差为
$ s_p^2 = frac(sum_i (x_i - bar(x))^2 + sum_j (y_j - bar(y))^2, m + n - 2) $，
相应的 Student 统计量为
$ t = frac(bar(x) - bar(y), s_p sqrt(1/m + 1/n)) $。
若两样本独立、同方差且服从正态分布、均值相等，则 $t$ 精确服从自由度 $m + n - 2$ 的 Student 分布，从而双侧 $p$ 值 $2(1 - F_(m+n-2)(|t|))$ 精确校准；两样本均值不必相等时，中心化后的差仍具有同一分布。等方差条件不可去掉：异方差的小样本反例与三样本的等方差传递性验证都已在具体数据上核对。

下面转向合并样本容量为 $N = m + n$ 的相似图置换检验。权重矩阵 $W$ 称为空心的，若其对角元全为零。常用的图不变量是
$ W_1(W) = sum_(i,j) W_(i j) $，$ W_2(W, W') = sum_(i,j) W_(i j) W'_(i j) $，$ W_3(W, W') = sum_(i,j,r) W_(i j) W'_(i r) $，
以及它们的中心化形式 $tilde(W)_2 = W_2 - W_1(W) W_1(W')/(N(N-1))$、$tilde(W)_3 = W_3 - W_1(W) W_1(W')/N$。记中心化行和为 $tilde(W)_(i dot) = W_(i dot) - W_1(W)/N$，双重中心化矩阵 $hat(W)$ 由
$ hat(W)_(i j) = W_(i j) - W_1(W)/(N(N-1)) - (tilde(W)_(i dot) + tilde(W)_(j dot))/(N-2) $（$i != j$）及零对角给出。对置换 $sigma$，记样本 $X$ 的下标集为 $S_X$，
$ U_x(W, sigma) = sum_(i,j in S_X) W_(sigma(i) sigma(j)) $，
并类似地定义 $U_y$；加权统计量为 $U_w = frac(n-1, N-2) U_x + frac(m-1, N-2) U_y$，差统计量为 $U_"diff" = U_x - U_y$。

#proposition[置换矩与逐点 Hoeffding 分解][
  在 $frak(S)_N$ 的均匀分布下，
  $ bb(E) U_x(W, sigma) = frac(m(m-1), N(N-1)) W_1(W) $，
  且
  $ op("Cov")(U_x(W), U_x(W')) = frac(2 m n (m-1), N(N-1)(N-2)(N-3)) lr(( (n-1) tilde(W)_2 + 2(m-2) tilde(W)_3 )) . $
  逐点地，$U_w(W, sigma) - mu_w(W) = U_x(hat(W), sigma)$，而 $U_"diff"(W, sigma) - mu_"diff"(W) = 2 sum_(i in S_X) tilde(W)_(sigma(i) dot)$。
]
#proof[按 $sigma(i)$ 是否落入 $S_X$ 展开并对均匀置换计数；两个分解则是对指标求和的直接整理。]

对 $S$ 个视图 $W^((1)), dots, W^((S))$，把各视图的中心化加权分量与差分量叠成向量 $v_S(sigma) in bb(R)^(2S)$，其块协方差矩阵记为 $Sigma_S$，则多视图 Mahalanobis 统计量为 $T_S(sigma) = v_S(sigma)^T Sigma_S^(-1) v_S(sigma)$。

#theorem[多视图统计量的正交分解与奇异刻画][
  设 $m + n = N >= 4$，且分量协方差矩阵 $Sigma_w$ 与 $Sigma_"diff"$ 均正定。则 $Sigma_S$ 正定，且
  $ T_S(sigma) = v_w^T Sigma_w^(-1) v_w + v_"diff"^T Sigma_"diff"^(-1) v_"diff" . $
  进一步，$Sigma_w$ 正定当且仅当各视图的双重中心化矩阵线性无关，$Sigma_"diff"$ 正定当且仅当各视图的中心化行和向量线性无关。
]
#proof[置换正交性使 $Sigma_S$ 成为两个块的直和，正定性由 Gram 矩阵刻画直接给出，分解则由分块求逆得到。]

正定条件在常见图上会失效：正则图的行和恒定，完全图、加性度数图（含星图）的双重中心化矩阵恒为零，两个成比例的视图则使对应协方差矩阵退化；$S = 0$ 时统计量恒为零。

渐近理论借助一个耦合概率空间：在 $lr(\{0,1\})^N times frak(S)_N$ 上构造联合测度，使其第一边缘为 $"Ber"(p)^(times.o N)$、第二边缘为置换的均匀分布；给定指示向量 $b$，支撑集由把 $sigma(S_X)$ 放入 $I_1(b)$ 或其补集的置换组成，差异集的大小恒为 $||I_1(b)| - m|$。此支撑集上线性与空心二次差异和的精确 $L^2$ 界避免了朴素 Cauchy–Schwarz 带来的因子 $N$。沿坐标前缀滤流，中心化指示量的线性加二次统计量可写成平方可积鞅差之和，其可料二次变差依概率收敛且 Lindeberg 条件无条件成立，由此得到 Bernoulli 侧的鞅中心极限定理；再经上述耦合作去 Poisson 化，即得置换侧的结论。

#theorem[Hoeffding 组合中心极限定理][
  设 $m_k/N_k -> p in (0,1)$，$g_k$ 为零和顶点向量，$W_k$ 为对称空心权重矩阵。若标准化后的线性加二次置换统计量的二阶矩收敛于 $v$，且行四阶矩、最大度比、绝对两路交互和与四圈和均趋于零，则该统计量依分布收敛于 $cal(N)(0, v)$；$v = 0$ 时极限退化为点质量。
]
#proof[耦合给出置换统计量与 Bernoulli 二次型之间的精确差异公式，矩条件保证差异依概率消失，再应用鞅中心极限定理与有限维 Cramér–Wold 装置。]

四圈和的衰减不可省去：取 $N_k = 2 M_k$、$m_k = n_k = M_k$，并令权重矩阵的非对角元为 $(2 M_k)^(-1) s_i s_j$，其中 $s$ 在前一半指标取 $+1$、后一半取 $-1$，则四圈和收敛于 $1$，而正态极限不再成立。单视图情形在同一框架下给出二元正态的置换极限。

== 白化变换与主成分压缩的最优性

设 $Sigma in bb(R)^(d times d)$ 为实对称正定协方差矩阵。记 $V = op("diag")(Sigma_11, dots, Sigma_(d d))$ 为方差对角矩阵，$V^(1/2)$ 为逐元取平方根得到的标准差对角矩阵。由连续函数演算可取 $Sigma$ 的对称半正定平方根 $Sigma^(1/2)$，并记 $Sigma^(-1/2) = (Sigma^(1/2))^(-1)$。方差与相关的分解由相关矩阵 $P = V^(-1/2) Sigma V^(-1/2)$ 给出，其对角元全为 $1$。在 $2 times 2$ 的情形可以显式写出满足以及不满足下述白化条件的矩阵，故这些概念均非空。

#definition[白化矩阵与交叉矩阵][若方阵 $W$ 满足 $W Sigma W^T = I$，则称 $W$ 为 $Sigma$ 的白化矩阵，亦称球化矩阵。对白化矩阵 $W$，称 $Phi = W Sigma$ 为白化变量 $z = W x$ 与原变量 $x$ 的交叉协方差矩阵，称 $Psi = W Sigma V^(-1/2)$ 为相应的交叉相关矩阵。]

白化矩阵一般不唯一。若 $W$ 白化 $Sigma$，则 $Q_1 = W Sigma^(1/2)$ 与 $Q_2 = W V^(1/2) P^(1/2)$ 都是正交矩阵；反之，任一正交矩阵 $Q_1$ 都给出白化矩阵 $Q_1 Sigma^(-1/2)$，故全体白化矩阵构成正交群作用下的一个轨道。两种标架由正交矩阵 $A = P^(-1/2) V^(-1/2) Sigma^(1/2) = P^(1/2) V^(1/2) Sigma^(-1/2)$ 相联系，满足 $Q_1 = Q_2 A$；正交旋转不改变奇异值因子。

#theorem[正定白化矩阵的唯一性][在 $Sigma$ 的全体白化矩阵中，$W$ 正定当且仅当 $W = Sigma^(-1/2)$；交叉相关矩阵 $Psi$ 正定当且仅当 $W = P^(-1/2) V^(-1/2)$。]

#proof[由 $W Sigma W^T = I$ 及 $W$ 的对称正定性得 $W^2 = Sigma^(-1)$，故 $W = Sigma^(-1/2)$。另一方面 $Psi = Q_2 P^(1/2)$，故 $Psi$ 正定当且仅当 $Q_2 = I$。]

#definition[五种规范白化过程][ZCA–Mahalanobis 白化取 $W^("ZCA") = Sigma^(-1/2)$。设 $Sigma = U Lambda U^T$ 为按特征值降序排列的正交特征分解，其中 $Lambda = op("diag")(lambda_1, dots, lambda_d)$，则 PCA 白化取 $W^("PCA") = Lambda^(-1/2) U^T$。Cholesky 白化取精度矩阵的唯一分解 $L L^T = Sigma^(-1)$，其中 $L$ 为对角元为正的下三角矩阵，并令 $W^("Chol") = L^T$。在相关标架上，ZCA-cor 白化取 $W^("ZCA-cor") = P^(-1/2) V^(-1/2)$；若 $P = G Theta G^T$ 为降序正交特征分解，则 PCA-cor 白化取 $W^("PCA-cor") = Theta^(-1/2) G^T V^(-1/2)$。]

这些过程由正交因子相互转换，例如 $W^("ZCA") = U W^("PCA")$。以 ZCA 白化为例，交叉协方差与交叉相关分别为 $Phi = Sigma^(1/2)$ 与 $Psi = Sigma^(1/2) V^(-1/2)$，而 PCA 白化的交叉协方差为 $Lambda^(1/2) U^T$；这些恒等式把各过程的正交因子直接读出。为比较它们，对正交矩阵 $Q_1$ 令 $h_1(Q_1) = op("diag")(Q_1 Sigma Q_1^T)$，即交叉协方差的逐行平方和；在相关标架上对正交矩阵 $Q_2$ 令 $h_2(Q_2) = op("diag")(Q_2 P Q_2^T)$。

#theorem[前缀和优超不等式][设 $Sigma = U Lambda U^T$ 为降序正交特征分解，$lambda_1 >= dots >= lambda_d$。则对任意正交矩阵 $Q_1$ 与任意 $k <= d$，有
$ sum_(i=1)^k h_1(Q_1)_i <= sum_(i=1)^k lambda_i . $
]

#proof[把 $Q_1$ 换成 $Q_1 U$，只需对 $Lambda$ 证明该不等式；这正是 Ky Fan 极大原理在特征值上的表述。]

#theorem[PCA 白化的压缩最优性][设 $Sigma$ 正定并具有降序正交特征分解 $Sigma = U Lambda U^T$。则 PCA 白化给出的压缩向量恰为 $(lambda_1, dots, lambda_d)$，单调递减，并在前缀和意义下优于任意其他白化矩阵。若 $P = G Theta G^T$ 为相关矩阵的降序正交特征分解，则 PCA-cor 白化给出压缩向量 $(theta_1, dots, theta_d)$，并在尺度不变的意义下达到同样的最优性。]

#proof[在上述不等式中取 $Q_1$ 为 PCA 白化的正交因子即得等号，相关情形把 $Sigma$ 换成 $P$ 后逐字重复。同一矩阵的两个降序正交特征分解给出相同的特征值向量；特征值严格递减时，等号条件迫使各行落在相应的特征方向上，因而只差符号。]

#corollary[压缩向量的唯一性][若 $lambda_1 > dots > lambda_d$，则正交矩阵 $Q_1$ 满足 $h_1(Q_1) = lambda$（等价地，达到全部前缀和等号）当且仅当 $Q_1 = op("diag")(s) U^T$，其中每个 $s_i in {1, -1}$。相关标架上的相应结论对 $Q_2$ 与 $G$ 同样成立。]
#context metadata(counter(page).get().first()) <pages>
