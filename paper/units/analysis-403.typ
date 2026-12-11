== 带权 Sobolev 空间与开立方体上的加权 Poincaré–Sobolev 不等式

设 $E$ 为有限维实内积空间，$Omega subset E$ 为开集。给定可测函数 $w : E -> bb(R)$，以 $w$ 为密度定义测度 $w dif x$。由 Cauchy–Schwarz 不等式，$L^2(Omega, w dif x)$ 连续嵌入 $L^1_"loc"(Omega)$，故带权平方可积函数局部可积，弱导数的定义因而有意义。

#definition[带权与局部一阶 Sobolev 空间][
称 $u$ 属于 $H^1(Omega, w dif x)$，若 $u in L^2(Omega, w dif x)$ 且存在 $g in L^2(Omega, w dif x; E)$，使得对每个方向 $v in E$，函数 $lr(chevron.l g(x), v chevron.r)$ 是 $u$ 沿 $v$ 的分布导数。更一般地，$u in W^(1,p)_"loc"(Omega)$ 是指 $u in L^p_"loc"(Omega)$ 且其弱梯度 $g$ 属于 $L^p_"loc"(Omega; E)$；这样的 $g$ 几乎处处唯一，记作 $nabla u$。有限个点可以挖去而不影响局部理论：在奇点附近满足相应可积性的局部弱可微函数，其弱梯度可延拓到整个 $Omega$。空间 $H^1(Omega, w dif x)$ 是带权一阶 Sobolev 射流空间的闭子空间，因而是完备的 Hilbert 空间；当 $w = 1$ 时它与通常的 $H^1(Omega)$ 等距同构。
]

#lemma[截断、截割与地面态桥接][
设 $w$ 可测且几乎处处为正，并设 $a <= 0 <= b$。则映射 $u mapsto max(a, min(b, u(x)))$ 保持 $H^1(bb(R)^n, w dif x)$，其弱梯度在 $lr(\{ x | a < u(x) < b \})$ 上等于 $nabla u$，在此集之外为零。乘以值与梯度均有界的光滑截割函数同样保持该空间。因此有界紧支函数在 $H^1(bb(R)^n, w dif x)$ 中按范数稠密，并由此得到局部带权 Hardy 型可积性。此外存在以 $sqrt(w)$ 为权的地面态桥接，把全空间上的 $H^1(bb(R)^n, w dif x)$ 连续地送入通常的 $W^(1,2)(bb(R)^n)$。
]

#proposition[非倍增的 Besicovitch 弱型不等式][
设 $nu$ 为 $bb(R)^n$ 上的 Radon 测度，$M_nu$ 为相应的中心极大函数。则存在只依赖维数的常数 $C$，使得对任意 $lambda > 0$ 与 $f in L^1(nu)$ 有
$ nu(lr(\{ x | M_nu f(x) > lambda \})) <= frac(C, lambda) integral abs(f) dif nu . $
同一估计对限制在任意可测集上的局部化版本成立，全程不需要倍增性假设。相反，非中心极大函数在一般非倍增测度下不满足弱 $(1,1)$ 型估计。
]

以下记 $nu$ 为 Lebesgue 测度。对中心 $c$ 与半边长 $R > 0$，开立方体
$ Q(c, R) = lr(\{ x | forall i, abs(x_i - c_i) < R \}) $
是凸集，体积为 $(2R)^n$，并且
$ B(c, R) subset Q(c, R) subset B(c, sqrt(n) R), quad op("diam") Q(c, R) <= 2 sqrt(n) R . $
对 $r >= 1$，权的 Muckenhoupt 特征量统一记作 $lr([w])_(A_r)$：$r = 1$ 时取 $A_1$ 特征量，$r > 1$ 时取通常的 $A_r$ 特征量。以立方体或以球定义的两种特征量彼此可比，且沿坐标等同拉回权保持 $A_r$ 条件。其关键推论是开立方体上的带权—无权 Hölder 比较：若 $1 <= r <= p$ 且 $w in A_r(bb(R)^n)$，则对任意可测函数 $f$ 有
$ frac(1, nu(Q)) integral_Q abs(f) dif x <= lr([w])_(A_r)^(frac(1, p)) lr(( frac(1, w(Q)) integral_Q abs(f)^p w(x) dif x ))^(frac(1, p)) . $

#theorem[Sobolev 次表示][
设 $1 <= p < infinity$，$Omega subset bb(R)^n$ 为有界凸开集，$S subset Omega$ 可测且 $nu(S) > 0$，$u in W^(1,p)(Omega)$。则对几乎处处的 $x in Omega$ 有
$ abs(u(x) - frac(1, nu(S)) integral_S u(y) dif y) <= frac((op("diam") Omega)^n, n nu(S)) integral_Omega frac(abs(nabla u(y)), abs(x - y)^(n - 1)) dif y . $
在开立方体上，经尺度变换后右端化为半边长与 $nabla u$ 的平均之积，常数只依赖维数。
]

#proof[
先用局部测试函数逼近把表示式推广到一般的 $W^(1,p)$ 函数，再取凸集的穷竭以去掉边界的光滑性限制；立方体情形由尺度变换直接得到。
]

同一部分还给出 Lorentz 泛函的层蛋糕恒等式：对 $0 < p, q < infinity$ 与非负可测函数 $f$，
$ integral f(x)^q dif x = q integral_0^infinity t^(q - 1) nu(lr(\{ x | f(x) > t \})) dif t . $

#theorem[开立方体上的加权弱型 Riesz 位势不等式][
设 $n >= 1$，$0 < alpha < n$，$1 <= p < frac(n, alpha)$，$1 <= r <= p$，$frac(1, p) - frac(1, q_r) = frac(alpha, n r)$，$w in A_r(bb(R)^n)$，$Q = Q(c, R)$ 为开立方体，$mu_w$ 为 $w dif x$ 在 $Q$ 上的归一化概率测度。则存在只依赖 $n$、$alpha$、$p$、$r$ 与 $lr([w])_(A_r)$ 的常数 $C$，使得对一切 $t > 0$ 与 $u in L^p(Q, mu_w)$ 有
$ mu_w(lr(\{ x in Q | I_alpha u(x) > t \})) <= C lr(( frac(1, t) integral_Q abs(u(y)) dif mu_w(y) ))^(q_r) , $
其中 $I_alpha u(x) = integral_Q frac(abs(u(y)), abs(x - y)^(n - alpha)) dif mu_w(y)$。
]

#proof[
用 Besicovitch 覆盖把水平集分解为互不相交的立方体，在每个立方体上用次表示与带权—无权 Hölder 比较控制位势的局部贡献，再对水平集作层蛋糕分解合并各项。
]

上述弱型估计借助二进分层截断升级为强型估计。对 $0 <= a <= b$，水平层截断 $(u - a)^+ - (u - b)^+$ 属于 $W^(1,p)$ 并保持零迹；把它与正部分解及层蛋糕恒等式结合，得到开立方体上 Lorentz 空间 $L^(q,p)$ 与强 $L^q$ 的两种截断升级。

#theorem[开立方体上的加权 Poincaré–Sobolev 不等式][
设 $n >= 1$，$1 <= p < n$，$1 <= r <= p$，$frac(1, p) - frac(1, q_r) = frac(1, n r)$，$w in A_r(bb(R)^n)$，$Q = Q(c, R)$，$mu_w$ 为 $w dif x$ 在 $Q$ 上的归一化概率测度。则存在只依赖 $n$、$p$、$r$ 与 $lr([w])_(A_r)$ 的常数 $C$，使得对一切 $u in W^(1,p)(Q)$ 有
$ norm(u - u_Q)_(L^(q_r)(Q, mu_w)) <= C R norm(nabla u)_(L^p(Q, mu_w)), $
其中 $u_Q$ 是 $u$ 关于 $mu_w$ 的平均；同一估计对 Lorentz 范数 $L^(q_r, p)(Q, mu_w)$ 也成立。
]

#proof[
对截断后的函数应用弱型 Riesz 位势估计与截断升级，再令截断层趋于无穷并取极限。
]

估计中减去平均值是必要的：在 $Q(0,1)$ 上，常值函数 $u = 1$ 的弱梯度为零而 $L^q$ 范数为正，故不存在控制 $norm(u)_(L^q)$ 的同类不等式。反之，坐标投影 $u(x) = x_0$ 在 $Q(0,1)$ 上的 $L^q$ 振荡与 $L^p$ 梯度平均都严格为正，说明所得估计非空。
