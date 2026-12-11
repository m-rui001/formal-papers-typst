== 伽马–贝塔稀疏化与仿射负二项链的平稳性

观测驱动的计数模型中，强度由形状过程给出，观测服从负二项分布。设 $0 < p < 1$，$0 < q < 1$，$lambda > 0$。率序列按 $beta_(t+1) = q beta_t + lambda$ 演化，极限为 $beta_infinity = lambda / (1 - q)$；形状过程满足仿射递推 $alpha_(t+1) = p q alpha_t + q (1 - p) beta_t + Y_(t+1)$，其中 $Y_(t+1)$ 在给定过去时服从由 $alpha_t$ 决定的负二项分布。分析从一条初等的压缩原理开始。

#lemma[收缩仿射递推][设 $0 <= rho < 1$。若 $v_(n+1) <= rho v_n + C$，则 $v_n <= max(v_0, C / (1 - rho))$；若 $v_(n+1) = rho v_n + c_n$ 且 $c_n -> c$，则 $v_n -> c / (1 - rho)$。]
#proof[迭代递推式得 $v_n <= rho^n v_0 + C sum_(i < n) rho^i$，取上界即得第一式。等式情形写成 $v_n = rho^n v_0 + sum_(i < n) rho^(n - 1 - i) c_i$，由 $c_i -> c$ 与几何级数求和得到第二式。]

特别地，$beta_t$ 恒落在由 $beta_0$ 与 $beta_infinity$ 确定的区间内，并在 $beta_0 > 0$、$lambda > 0$ 时严格为正。

为处理计数向量，使用复值母函数：对 $bb(N)^k$ 上的权重族 $p$ 与 $z in bb(C)^k$，令
$ G_k (p; z) = sum_(y in bb(N)^k) p (y) product_(j=1)^k z_j^(y_j) $。
该级数在闭单位多圆盘 $norm(z_j) <= 1$ 上绝对收敛，且 $norm(G_k (p; z)) <= sum_y p(y)$；在点质量上它退化为单项式，在 $(1, ..., 1)$ 处取总质量。真正有用的是：半径 $1/2$ 的环面已经足以决定分布。

#theorem[环面上的唯一性与收敛][设 $p_n$ 是 $bb(N)^k$ 上的一列概率质量函数，其复联合母函数在环面 $lr(\{ z in bb(C)^k | forall j, norm(z_j) = 1/2 \})$ 上逐点收敛。则每个坐标质量 $p_n (y)$ 构成柯西列，故 $p_n$ 逐点收敛；若再有一致的一阶矩界，则极限仍是概率质量函数，且收敛在全变差意义下成立。反之，环面上的复联合母函数唯一确定概率质量函数。]
#proof[环面上级数一致绝对收敛，用环面上的反演公式由母函数恢复系数即得逐点收敛；一致矩界保证极限质量可和，再由控制收敛得到全变差收敛。]

模型的概率基础是伽马分布与贝塔分布的乘积结构。为使恒等式能取到端点，把两者延拓到形状为零：$"Gamma"(a, r)$ 在 $a = 0$ 时取点质量 $delta_0$，否则为形状 $a$、率 $r$ 的伽马分布；$"Beta"(a, b)$ 在 $b = 0$ 时取 $delta_1$，在 $a = 0$ 时取 $delta_0$，否则为通常的贝塔分布。延拓后仍为概率测度，并保持矩的公式：伽马分布的均值为 $a / r$、二阶矩为 $a (a + 1) / r^2$，贝塔分布的均值为 $a / (a + b)$、方差为 $a b / ((a + b)^2 (a + b + 1))$；同率的伽马分布卷积使形状相加，左乘 $c > 0$ 使率变为 $r / c$。

#theorem[Lukacs 乘积恒等式][设 $a > 0$、$r > 0$、$q in (0, 1)$，且 $Theta$ 与 $B$ 独立，$Theta tilde.eq "Gamma"(a, r)$，$B tilde.eq "Beta"(q a, (1 - q) a)$。则 $Theta B tilde.eq "Gamma"(q a, r)$。该结论对延拓后的分布在 $a >= 0$、$q in [0, 1]$ 上依然成立。]
#proof[写出乘积密度并作代换 $x = theta b$，端点情形由点质量直接给出。]

由此得到乘性–加性的转移结构：取 $0 <= q^* <= q^(**) <= 1$ 且 $q^(**) > 0$，相应构造的马尔可夫核把 $"Gamma"(a, r)$ 推前为 $"Gamma"(q^* a + (q^(**) - q^*) r, q^(**) r)$。另一方面，以 $"Gamma"(a, r)$ 为先验、$Y | Theta = theta tilde.eq "Pois"(lambda theta)$ 为观测时，边际分布为 $"NB"(a, r / (r + lambda))$，后验为 $"Gamma"(a + k, r + lambda)$，二者由正则条件分布精确地互相还原。

链的关键在于条件 Laplace–PGF 的指数仿射结构。对 $beta > 0$ 与 $z in bb(C)$，令
$ Psi_(beta, z) (u) = p q (u + log (1 + lambda (1 - z e^(-u)) / (q beta))) $，
并令 $Phi_(beta, z) (u) = (1 - p) / p beta Psi_(beta, z) (u)$。映射 $Psi_(beta, z)$ 保持闭右半平面，在其上一致 Lipschitz，关于 $beta$ 的扰动有一致界；当 $beta_t -> beta_infinity$ 时，相应迭代最终一致收缩。沿率序列向后复合 $Psi$（最后一步代入 $u$）得到形状系数 $A_(t,k) (z)$，同时累加 $Phi$ 得到常数系数 $B_(t,k) (z, u)$；二者在闭单位多圆盘上一致有界，并随 $t$ 一致收敛。

#theorem[多步条件 Laplace–PGF 恒等式][设 $cal(F)_t$ 为过程生成的滤子。对任意 $k >= 1$、$norm(z_j) <= 1$ 与 $op("Re") u >= 0$，
$ bb(E) lr([ product_(j=1)^k z_j^(Y_(t+j)) e^(-u alpha_(t+k)) | cal(F)_t ]) = e^(- A_(t,k) (z) alpha_t - B_(t,k) (z, u)) $。]
#proof[一步情形由负二项分布的复母函数直接算出，形状更新中的确定性部分恰给出 $Phi$。对步数归纳并反复使用条件期望的塔性质，即得一般情形。]

令 $beta_t = beta_infinity$ 并取 $z = (1, ..., 1)$，上述系数给出平稳极限 $G_(infinity, k)$：它是 $A_(infinity, k)$ 在常值映射 $Psi_(beta_infinity, 1)$ 下的迭代轨道与 $Phi_(beta_infinity, 1)$ 的相应级数指数化后的结果。该函数在 $(1, ..., 1)$ 处取 $1$，在闭单位多圆盘上绝对值不超过 $1$，并且在变量前或后补 $1$ 时保持不变，分别对应边缘化与平移不变性。链本身可由 Ionescu–Tulcea 构造得到，其条件转移恰为上述负二项转移。

#theorem[平稳性与全变差收敛][设 $0 < p < 1$、$0 < q < 1$、$lambda > 0$。对每个 $k$ 存在 $(Y_(t+1), ..., Y_(t+k))$ 的唯一平稳联合分布，其联合母函数为 $G_(infinity, k)$，且这些分布关于投影相容。当 $t -> infinity$ 时，$k$ 步联合分布按全变差收敛到该平稳分布，无需对 $alpha_0$ 作任何矩假设；若 $alpha_0$ 可积，则 $bb(E)[alpha_t] -> lambda / (1 - q)$ 且 $bb(E)[Y_(t+1)] -> lambda$。对任意正概率事件 $A in cal(F)_t$，$Y_(t+h)$ 的条件分布按全变差收敛到一维平稳边缘分布，该分布在 $0$ 处的原子严格位于 $(0, 1)$ 内。]
#proof[多步条件 Laplace–PGF 恒等式与右半平面上的一致收缩使条件母函数对初值一致收敛到 $G_(infinity, k)$；再用复母函数在多圆盘上的决定性，由母函数收敛推出分布的全变差收敛。]
