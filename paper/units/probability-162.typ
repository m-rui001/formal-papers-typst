== 高斯乘法混沌、共形 KPZ 标度与平面界面的变分原理

设 $(Omega, P)$ 为概率空间，$G$ 为方差 $v$ 的中心化高斯随机变量。对耦合常数 $gamma$，其 Wick 重整化指数权重定义为 $W_(gamma, v)(G) = op("exp")(gamma G - frac(gamma^2 v, 2))$。该权重对任意 $gamma$ 可积，期望恒为 $1$，二阶矩为 $op("exp")(gamma^2 v)$。给定有限测度空间 $(D, nu)$ 上联合可测的高斯场 $X$ 与可测方差分布 $v$，集合 $A$ 的正则化乘法混沌质量为 $M_(gamma, X, v)(A) = integral_A W_(gamma, v(x))(X_x) dif nu(x)$，其期望仍为 $nu(A)$。若 $X_x + X_y$ 是方差 $u$ 的中心化高斯变量，记 $c = frac(u - v(x) - v(y), 2)$，则两点关联为 $op("exp")(gamma^2 c)$；沿独立增量高斯序列的部分和作 Wick 指数，得到一个鞅。一维径向对数核 $K_gamma(r) = op("exp")(gamma^2 op("log") r^(-1))$ 在 $(0, 1]$ 上可积当且仅当 $abs(gamma) < 1$，此时积分为 $frac(1, 1 - gamma^2)$。

#definition[Liouville 参数与共形 KPZ 映射][对 $gamma > 0$，定义背景荷 $Q(gamma) = frac(2, gamma) + frac(gamma, 2)$、中心荷 $c_"LQG"(gamma) = 1 + 6 Q(gamma)^2$，以及指数映射 $Phi_gamma(Delta) = (1 - frac(gamma^2, 4)) Delta + frac(gamma^2, 4) Delta^2$。称欧氏指数 $Delta_0$ 与量子指数 $Delta$ 满足共形 KPZ 关系，若 $Delta_0 = Phi_gamma(Delta)$。]

#theorem[共形 KPZ 标度关系][对每个 $gamma > 0$，$Phi_gamma$ 在 $bb(R)$ 上严格凸；在次临界区间 $0 < gamma < 2$ 上，它限制为 $[0, 1]$ 到 $[0, 1]$ 的双射。当 $0 < gamma <= 2$ 且 $Delta_0 >= 0$ 时，存在唯一的非负 $Delta$ 满足 $Delta_0 = Phi_gamma(Delta)$，即
$ Delta = frac(sqrt((1 - frac(gamma^2, 4))^2 + gamma^2 Delta_0) - (1 - frac(gamma^2, 4)), frac(gamma^2, 2)) $。
此外 $c_"LQG"(gamma) = 25$ 当且仅当 $gamma = 2$，并且有对偶恒等式 $Phi_(frac(4, gamma))(frac(gamma^2, 4) Delta + 1 - frac(gamma^2, 4)) = Phi_gamma(Delta)$。]

上半平面中，实驱动点 $u$ 处的弦 Loewner 向量场为 $V_u(z) = frac(2, z - u)$。若曲线 $gamma(t)$ 始终留在开上半平面并满足 $gamma'(t) = V_(U(t))(gamma(t))$，则称其为驱动 $U$ 的弦 Loewner 轨道；其虚部沿凸时间区间严格递减，零驱动时 $gamma(t)^2 - 4t$ 守恒，对应竖直裂缝 $z arrow.r sqrt(z^2 + 4t)$。向量场在无穷远处满足 $z V_u(z) -> 2$，这正是半平面容量的流体归一化；紧包 $K$ 的容量满足 $op("hcap")(r K) = r^2 op("hcap")(K)$。以 $sqrt(kappa) B_t$ 为驱动的包族给出弦 $"SLE"_kappa$，它在扩散标度与保角映射下不变，后者在带标记的 Jordan 区域上适定，且保角映射保持 Hausdorff 维数。

#theorem[弦 SLE 的中心荷与对偶性][设 $c_"SLE"(kappa) = frac((3 kappa - 8)(6 - kappa), 2 kappa)$，边界指数 $h_(1, 2)(kappa) = frac(6 - kappa, 2 kappa)$，Bessel 维数 $d(kappa) = 1 + frac(4, kappa)$。对 $kappa > 0$ 有对偶 $c_"SLE"(frac(16, kappa)) = c_"SLE"(kappa)$ 与普遍上界 $c_"SLE"(kappa) <= 1$；等号 $c_"SLE"(kappa) = 1$ 当且仅当 $kappa = 4$，而 $c_"SLE"(kappa) = 0$ 当且仅当 $kappa = frac(8, 3)$ 或 $kappa = 6$。把 $"SLE"_(gamma^2)$ 耦合到 $gamma$-Liouville 量子引力时，$c_"SLE"(gamma^2) + c_"LQG"(gamma) = 26$。又 $d(kappa) <= 2$ 当且仅当 $kappa >= 4$，这区分了简单曲线相与自触相、空间填充相。]

自旋玻璃一侧的解析工具是有限维高斯 Poincaré 不等式（适用于偏导有界且至多线性增长的 $C^1$ 函数）以及概率空间上的贪心 Turán 积分不等式：若 $S$ 中不存在 $(k+1)$ 个两两不相邻的顶点（零测度意义下），则 $integral_S (1 - w(x))^m dif nu(x) <= frac(k, m + 1)$，其中 $w(x)$ 为 $x$ 的归一化度。

#proposition[高斯比较与 Guerra 插值][设 $S$ 为非空有限集，$X, Y$ 为其上的中心化高斯场，协方差之差处处不超过 $Delta$，则
$ abs(bb(E) op("log") sum_(s in S) op("exp")(b_s + X_s) - bb(E) op("log") sum_(s in S) op("exp")(b_s + Y_s)) <= Delta $。
Guerra 插值场 $H_t = sqrt(t) U + sqrt(1 - t) V$ 的协方差沿 $t$ 线性过渡；对数配分函数的插值导数由高斯分部积分化为一个 softmax 方差，故非负。Parisi 分数对数矩算子 $Lambda_(mu, m)(X) = frac(1, m) op("log") integral op("exp")(m X) dif mu$ 对 $m > 0$ 保序、关于指数单调、关于 $X$ 凸，并由 Jensen 不等式不小于线性期望。]

#theorem[混合 p 自旋模型的自由能界][设 $H_N(sigma) = sum_(p >= 2) H_(N, p)(sigma)$ 为有限体积混合 p 自旋哈密顿量，其耦合为独立标准高斯变量。则 $H_N(sigma)$ 是中心化高斯变量，协方差为 $bb(E)[H_N(sigma) H_N(tau)] = N xi(R(sigma, tau))$，其中 $R$ 为归一化自旋重叠，$xi$ 由耦合系数决定；配分函数的期望为 $(2 op("cosh") h)^N op("exp")(frac(N xi(1), 2))$，故淬火自由能满足 $F_N(beta, h) <= op("log")(2 op("cosh") h) + frac(xi(1), 2)$。此外有 Parisi 上界 $F_N(beta, h) <= cal(P)_(beta, h)(delta_0)$、分数矩界 $F_N(beta, 0) <= frac(op("log") 2, t) + frac(t xi(1), 2)$（$0 < t <= 1$），以及基态能量的夹逼 $frac(1, gamma) F_N(gamma beta, 0) - frac(op("log") 2, gamma) <= bb(E)[M_N(beta)] <= frac(1, gamma) F_N(gamma beta, 0)$；腔多项式与 Ruelle 变分原理给出相应的下界。]

#theorem[六角 Voronoi 几何与 Cardy 交叉比][三角格点阵的六角 Voronoi 胞腔外接半径为 $frac(delta, sqrt(3))$，不相邻胞腔的间距至少为该值，两胞腔相交当且仅当其中心重合或相邻。对有界 Jordan 四边形 $(D; a, b, c, d)$，存在唯一的保角交叉比 $eta in (0, 1)$；Cardy 比 $F(eta) = I_eta(frac(1, 3), frac(1, 3))$ 在 $[0, 1]$ 上连续且严格递增，满足 $F(eta) + F(1 - eta) = 1$，因而 $p(D; a, b, c, d) + p(D; b, c, d, a) = 1$，保角对称的四边形取值为 $frac(1, 2)$。]

临界点渗流（$p_c = 1/2$）与平面 Ising 模型的界面理论在六角对偶格上展开：探索过程把四段弧的穿越事件对偶为第三臂事件，临界 Ising 逆温度由 $op("sinh")(2 beta_c) = 1$ 刻画。移位几何权重的有向最后通过渗流中，Johansson–Seppäläinen 形状函数为 $mu(epsilon, gamma) = frac(1 + 2 sqrt(epsilon gamma) + gamma, 1 - epsilon)$；离散 Burke 翻转在参数满足 $(1 - p_a)(1 - p_b) = 1 - p$ 时保持乘积测度，并给出形状之上的非渐近指数上尾界与严格正的速率函数。积分核 Fredholm 行列式、Painlevé II 的 Hastings–McLeod 解与 Airy 变换的 Plancherel 等距把该模型与 GUE Tracy–Widom 分布联系起来；KPZ 固定点则在次图空间 $"UC"$ 上以 $1 : 2 : 3$ 标度描述，其 Burgers 极限由 Kruzhkov 熵解（如稀疏扇 $rho(t, u) = op("min")(1, op("max")(0, frac(1 - u / t, 2)))$）给出。
