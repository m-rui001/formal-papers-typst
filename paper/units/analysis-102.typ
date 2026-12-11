== 椭圆边值系统的高阶正则性

设 $cal(A) : M_(I times J)(bb(R)) -> M_(I times J)(bb(R))$ 为线性映射，代表一个常系数二阶偏微分系统的主部。对空间余向量 $xi$ 与极化 $eta$，记 $xi times.o eta$ 为它们的秩一外积，$lr(chevron.l P, Q chevron.r)_"F"$ 为 Frobenius 内积；由 $norm(xi times.o eta)^2 = norm(xi)^2 norm(eta)^2$ 可知该外积的范数是分离的。$cal(A)$ 在 $xi$ 处的声学主象征 $L_(cal(A))(xi)$ 由恒等式

$ lr(chevron.l zeta, L_(cal(A))(xi) eta chevron.r) = lr(chevron.l xi times.o zeta, cal(A)(xi times.o eta) chevron.r)_"F" $

唯一确定。

#definition[椭圆性层级][称 $cal(A)$ 为 $kappa$-强椭圆的，若 $kappa > 0$ 且对一切 $P$ 有 $kappa norm(P)^2 <= lr(chevron.l P, cal(A) P chevron.r)_"F"$。称其为 $kappa$-Legendre–Hadamard 椭圆的，若对一切 $xi$、$eta$ 有 $kappa norm(xi)^2 norm(eta)^2 <= lr(chevron.l xi times.o eta, cal(A)(xi times.o eta) chevron.r)_"F"$。称其为 Petrovskii 椭圆的，若对每个 $xi != 0$ 矩阵 $L_(cal(A))(xi)$ 可逆。存在这样的 $kappa$ 时省略前缀。]

#theorem[椭圆性层级与各向同性 Lamé 阈值][$kappa$-强椭圆蕴含 $kappa$-Legendre–Hadamard 椭圆，后者又蕴含 Petrovskii 椭圆；在 Legendre–Hadamard 假设下还有 $norm(L_(cal(A))(xi)^(-1) eta) <= norm(eta) / (kappa norm(xi)^2)$（$xi != 0$）。设空间维数至少为二，$cal(D)_(lambda, mu)(P) = mu P + (lambda + mu) op("tr")(P) I$ 为梯度-散度型各向同性 Navier–Lamé 张量，$cal(C)_(lambda, mu)(P) = lambda op("tr")(P) I + mu (P + P^top)$ 为对称应变型张量。则二者为 Legendre–Hadamard 椭圆当且仅当 $mu > 0$ 且 $lambda + 2 mu > 0$，为 Petrovskii 椭圆当且仅当 $mu != 0$ 且 $lambda + 2 mu != 0$；$cal(D)_(lambda, mu)$ 强椭圆当且仅当 $mu > 0$ 且 $mu + |I|(lambda + mu) > 0$，而 $cal(C)_(lambda, mu)$ 从不强椭圆。]

#proof[前两个蕴含只需把 $P$ 取成秩一矩阵；逆象征的界由对偶的下界 $norm(L_(cal(A))(xi) eta) >= kappa norm(xi)^2 norm(eta)$ 得到。Lamé 情形的阈值来自主象征 $mu norm(xi)^2 I + (lambda + mu)(xi times.o xi)$ 的显式分解及其逆矩阵。]

边界上的定性由一阶常微分方程组 $partial_t w = A w$（$t >= 0$）决定。称有界算子 $A$ 谱双曲，若其特征多项式没有实部为零的复根；此时 $A$ 的稳定子空间与不稳定子空间都是 $A$-不变的，二者给出直和分解，沿该分解的典范 Riesz 投影满足向前与向后的指数二分估计。稳定子空间可等价地刻画为渐近衰减、向前轨道有界、投影的不动点以及在 $[0, infinity)$ 上的指数衰减。边界算子 $B$ 与 $A$ 满足 Shapiro–Lopatinskii 条件，若 $B$ 限制到稳定子空间上是双射；此时该限制给出 $G$ 与稳定子空间的连续线性同构，边值问题在稳定方向唯一可解。二阶方程 $w'' = R^2 w$ 通过伴随算子化为一阶形式，$R$ 的特征根全在右半平面时 $R$ 可逆。

#example[半平面 Dirac 符号][取切向符号 $A_D(xi)(u, v) = (-xi u, xi v)$ 与对角迹 $B_+(u, v) = u + v$。$A_D(xi)$ 的特征值为 $plus.minus xi$，故 $xi != 0$ 时它谱双曲，其稳定子空间由 $xi$ 的符号确定为一坐标轴，Shapiro–Lopatinskii 条件即化为迹算子在该坐标轴上不消失。]

非线性和乘积项由 Sobolev 代数控制。

#theorem[超临界 Sobolev 代数与 Moser 叠加][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域，$d < 2m$ 且 $k <= m$。则逐点乘法唯一地实现为有界双线性映射 $W^(m,2)(Omega) times W^(k,2)(Omega) -> W^(k,2)(Omega)$；特别地 $W^(m,2)(Omega)$ 是 Banach 代数，正整数次幂与逐分量乘法均封闭。若 $F in C^(m+1)(bb(R)^N, bb(R))$ 且 $F(0) = 0$，则 $u |-> F(u)$ 把 $W^(m,2)(Omega)^N$ 的每个有界球映入 $W^(m,2)(Omega)$，并在该球上 Lipschitz 连续。]

#proof[用线性等距同构把问题搬运到欧氏球上的光滑稠密逼近，再以临界与次临界的 Sobolev 嵌入配合多重线性 Hölder 指数分配完成归纳。]

常数乘法、有界光滑乘法、欧氏球上的乘积与叠加等基例，以及 $W_0^(m,2)(Omega)$ 上带显式常数的乘法估计均已单独建立。条件 $d < 2m$ 是尖锐的：一维、零阶时单位区间上的逐点乘法不封闭。

边界附近的几何由 Nitsche 的图上反射处理。设 $phi : E -> bb(R)$ 全局 $L$-Lipschitz，$G = lr(\{ (t, y) in bb(R) times E | t > phi(y) \})$ 为其上图。

#lemma[Nitsche 上图 Korn 不等式][存在只依赖于 $L$ 与 $phi$ 的常数 $C > 0$，使每个紧支 $C^1$ 向量场 $w$ 的梯度的 $L^2(G)$ 范数由其对称梯度的 $L^2(G)$ 范数控制。]

#proof[构造位于图像下方的 $C^2$ 正则化竖直距离函数，借其梯度把 $w$ 沿图像作保持应变的反射延拓到全空间，再对延拓场应用全空间的 Korn 不等式。]

对平直半空间，这一构造退化为两项反射算子 $N_(a, b)$（$a + b = 1$），它是 $W^(1,2)$ 上的连续线性延拓；$W^(k,2)$ 中有限正则 $C^k$ 乘法的唯一实现为其高阶版本。

变分基础同样齐备：部分 Dirichlet 子空间 $H^1(Omega, Gamma)$ 在 $W^(1,2)(Omega)$ 中闭且完备，嵌入 $W^(1,2)(Omega) arrow.r.hook L^2(Omega)$ 紧；当 $Gamma$ 的边界测度为正时，Dirichlet 能量在 $H^1(Omega, Gamma)$ 上强制，边界平均增强型能量在全空间上强制，而 $Gamma = emptyset$ 时两种强制性都失效。迹算子 $W^(1,2)(Omega) -> L^2(partial Omega)$ 紧，迹的 $q = 2 + 1/(2d)$ 次幂可积，零边界平均的 Neumann 弱解有全局 $L^infinity$ 界。

#theorem[混合边界的高阶正则性][设 $Omega subset bb(R)^d$（$d >= 2$）为有界 $C^(k+2,gamma)$ 区域，边界分为不相交的 Dirichlet 部分 $Gamma_D$ 与 Neumann 部分 $Gamma_N$。若 $u in H^1(Omega; bb(R)^d)$ 是混合边界 Navier–Lamé 系统的弱解，则 $u in H^(k+2)(Omega; bb(R)^d)$ 并满足 Agmon–Douglis–Nirenberg 型位移估计；对混合 Dirichlet–Neumann 的 Stokes 系统，速度与压力分别提升到 $H^(k+2)$ 与 $H^(k+1)$。]

#proof[先在平直化模型区域上用切向差商与法向导数恢复建立 $H^2$ 基例，并对阶数归纳得到 $W^(1,2) -> W^(m+2,2)$；再在局部图卡上用剪切微分同胚把解拉回半空间，结合截断交换子与 Sobolev 拼接得到整体估计。Stokes 情形另需半空间上因果 Fourier 乘子给出的 Bogovskii 右逆来控制压力。]

二维壳弹性张量的二次型在对称矩阵 $T$ 上有精确分解 $frac(4 lambda mu, lambda + 2 mu) op("tr")(I^(-1) T)^2 + 4 mu op("tr")((I^(-1) T)^2)$，故当 $lambda >= 0$、$mu > 0$ 时逐点非负，并在紧集上一致椭圆。
