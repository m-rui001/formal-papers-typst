== 向量值 Sobolev 空间、应变与紧性基础

设 $Omega subset.eq bb(R)^d$ 为开集。对每个非负整数 $k$，记 $H^k(Omega; bb(R)^d) = (W^{k,2}(Omega))^d$，其范数取欧氏 $ell^2$ 乘积范数；相应的零边值空间记作 $H_0^k(Omega; bb(R)^d)$，而 $H_0^1(Omega; bb(R)^d)$ 到 $H^1(Omega; bb(R)^d)$ 的典范包含是等距的。当 $k <= m$ 时，由各分量上的降阶嵌入可得到连续线性的嵌入 $H^m(Omega; bb(R)^d) -> H^k(Omega; bb(R)^d)$，它同时把 $H_0^m$ 送入 $H_0^k$。值映射 $H^1(Omega; bb(R)^d) -> L^2(Omega; bb(R)^d)$ 也是连续线性的。此外记 $L_0^2(Omega)$ 为积分消失的平方可积函数所成的子空间。

#definition[弱微分算子与对称应变][
对 $u in H^1(Omega; bb(R)^d)$，弱梯度 $nabla u in L^2(Omega; bb(R)^{d times d})$ 的分量为 $(nabla u)_(i j) = partial_j u_i$，弱散度为 $op("div") u = sum_i partial_i u_i in L^2(Omega)$，线性化对称应变 $epsilon.alt(u)$ 的分量为
$ epsilon.alt(u)_(i j) = frac(1, 2) (partial_j u_i + partial_i u_j) . $
这些算子都是连续线性的，并可限制到 $H_0^1(Omega; bb(R)^d)$ 上。
]

各向同性线弹性的 Hooke–Lamé 双线性形式定义为
$ a_(mu, lambda)(u, v) = 2 mu lr(chevron.l epsilon.alt(u), epsilon.alt(v) chevron.r) + lambda lr(chevron.l op("div") u, op("div") v chevron.r) , $
其中内积取 $L^2$ 内积。它是 $H^1(Omega; bb(R)^d)$ 上的连续双线性形式。在测度有限的区域上，常值向量场 $v in bb(R)^d$ 可看作 $H^1(Omega; bb(R)^d)$ 中的刚性平移场，其应变与散度均为零。

#theorem[Hooke–Lamé 形式的热力学强制性][
若 $mu > 0$ 且 $2 mu + d lambda > 0$，则对一切 $u in H^1(Omega; bb(R)^d)$ 有
$ op("min")(2 mu, 2 mu + d lambda) norm(epsilon.alt(u))^2 <= a_(mu, lambda)(u, u) . $
]
#proof[
把应变分解为球部与无迹部分，逐点比较 $norm(epsilon.alt(u))^2$ 与 $abs(op("div") u)^2$，再对 $Omega$ 积分即可。
]

#theorem[向量值 Poincaré 不等式与高阶紧性][
设 $Omega$ 有界。则存在 $C > 0$，使对一切 $u in H_0^1(Omega; bb(R)^d)$ 有 $C norm(u)^2 <= norm(nabla u)^2$。若此外 $Omega$ 在某个仿射等距下变为 Lipschitz 区域，则当 $k < m$ 时降阶嵌入 $H^m(Omega; bb(R)^d) -> H^k(Omega; bb(R)^d)$ 是紧算子；标量与零边值情形同样成立。
]
#proof[
Poincaré 不等式由各分量上的标量不等式相加得到。紧性则先在 Lipschitz 区域上对标量空间证明，再逐分量推广。
]

等阶的情形不可能紧：在任意正维数 $d$ 下，$L^2(B(0, 1))$ 上的恒等算子都不是紧算子。

在全空间上，对有限维实内积空间上的连续线性算子 $A$，记其对称部分为 $frac(1, 2)(A + A^*)$，并以对一组标准正交基求和的方式定义其 Hilbert–Schmidt 范数的平方；这一数量与标准正交基的选取无关。

#theorem[全空间 Korn 第一不等式][
若 $f : bb(R)^d -> bb(R)^d$ 是具有紧支集的全局 Lipschitz 向量场，且几乎处处有 Fréchet 导数 $D f$，则
$ integral_(bb(R)^d) norm(D f)_"HS"^2 dif x <= 2 integral_(bb(R)^d) norm(frac(1, 2)(D f + (D f)^*))_"HS"^2 dif x . $
]
#proof[
先对光滑的紧支集向量场逐点展开 Hilbert–Schmidt 范数并估计反对称部分，再用磨光逼近与弱下半连续性过渡到 Lipschitz 情形。
]

在展平的半空间上，可以对弱解作切向微分：与法向坐标无关的微分保持原方程，而沿切向的微分给出相应的切向方程。在局部化的 $C^{k+2}$ 边界坐标卡上，取嵌套的截断函数 $eta_1 prec eta_2$，则剪切黏性项与截断函数的梯度之间有精确的交换子公式，其系数由坐标卡的导数给出。

最后设 $Omega subset bb(R)^2$ 有界，$theta : V -> bb(R)^3$ 为 $C^3$ 浸入。记第一基本形式为 $I$、第二基本形式为 $II$，则混合分量为 $b^alpha_beta = sum_sigma I^(alpha sigma) II_(sigma beta)$，它与形算子的分量只差一个符号。对切向位移 $v in H_0^1(Omega; bb(R)^2)$，其协变曲面导数由
$ v_(alpha, beta) = partial_beta v_alpha - sum_sigma Gamma^sigma_(alpha beta) v_sigma $
给出；当 Christoffel 符号在 $Omega$ 的闭包上连续时，它是取值于 $L^2(Omega)$ 的连续线性算子。弱二阶导数则给出连续线性映射 $partial_alpha : W^{2,2}(Omega) -> W^{1,2}(Omega)$，并保持零边值子空间；曲面上的乘法由闭包上连续的有界函数给出。

#theorem[壳层系数的正则性][
在 $theta$ 为 $C^3$ 且正则的开集上，第二基本形式的系数 $b_(i j)$ 与第二类 Christoffel 符号 $Gamma^k_(i j)$ 都是 $C^1$ 函数。
]
#proof[
这些系数由 $theta$ 的一阶与二阶导数经有理运算得到，故由 $C^3$ 正则性损失一阶。
]
