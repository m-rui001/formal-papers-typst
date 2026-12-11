== 周期 Fourier 乘子与分数阶 Laplace 算子

记 $bb(T)$ 为 $bb(R)$ 对 $bb(Z)$ 的商群，赋以归一化的 Haar 概率测度。对实值函数 $f in L^2(bb(T))$，其复 Fourier 系数为
$ hat(f)(k) = integral_(bb(T)) e^(-2 pi i k x) f(x) dif x , quad k in bb(Z). $
对任意系数序列 $c : bb(Z) -> bb(C)$，记其对称部分和的实部为
$ S_N(c)(x) = op("Re") sum_(k=-N)^N c(k) e^(2 pi i k x). $
Fourier 乘子的基本问题是：给定符号 $m : bb(Z) -> bb(C)$，何时 $m(k) hat(f)(k)$ 仍是一组 Fourier 系数，从而给出 $bb(T)$ 上的一个实值函数，并在何种意义下它对 $f$ 可测地依赖。环面上的卷积与 Fourier 系数的逐项相乘相对应，这正是把谱侧的条件转化为函数侧结论的依据。

#definition[Fourier 乘子的定义域][设 $m : bb(Z) -> bb(C)$，$f in L^2(bb(T))$。若 $(m(k) hat(f)(k))_(k in bb(Z)) in ell^2(bb(Z))$，称 $f$ 属于 $m$ 的 $ell^2$ 域；若 $sum_(k in bb(Z)) norm(m(k) hat(f)(k)) < infinity$，称 $f$ 属于 $m$ 的 $ell^1$ 域。$ell^1$ 域包含于 $ell^2$ 域；在 $ell^1$ 域上，对称部分和绝对一致收敛，$T_m f$ 由逐点极限直接给出。]

为了在仅假定平方可和时仍得到确定的函数，需要一种不依赖任意选择的合成方式。对 $ell^2$ 序列 $c$，尾部能量
$ E_N(c) = sum_(abs(k) > N) norm(c(k))^2 in [0, infinity] $
随 $N$ 单调下降并趋于零，故自适应截断指标
$ N_j(c) = op("inf") lr(\{ N in bb(N) | E_N(c) <= 2^(-j) \}) $
对每个 $j$ 都有限，且当 $j -> infinity$ 时趋于无穷。实值 $L^2$ 合成定义为部分和沿该子列的上极限
$ L(c)(x) = op("limsup")_(j -> infinity) S_(N_j(c))(c)(x), $
其中上极限先在扩充实数中取，再截回实数。由于截断指标由 $c$ 唯一确定，$L$ 是 $c$ 的确定函数，而不涉及对收敛子列的任何选择；它也在 $L^2$ 意义下代表由 $c$ 决定的函数。于是，在 $m$ 的 $ell^2$ 域上令
$ T_m f = L(k |-> m(k) hat(f)(k)), $
在域外令 $T_m f = 0$，即得实值周期 Fourier 乘子。

#theorem[乘子的可测性][若符号 $m$ 与函数 $f$ 都随参数联合可测地变化，则上述逐片定义的 $T_m f$ 关于全部变量联合 Borel 可测。进一步，在乘积测度下，$T_m f$ 保持几乎处处强可测性。]

#proof[尾部能量关于 $c$ 可测，截断指标由可数次取下确界得到；部分和是有限和，上极限与截回实数都是可测运算，域外取零的延拓亦然。强可测性的保持则由乘积测度上的可测逼近给出。]

谱算子是取特殊符号的乘子。

#definition[分数阶 Laplace 算子与谱导数][对 $s in bb(R)$，周期分数阶 Laplace 算子 $Lambda_h^s$ 是符号 $m_s(k) = (2 pi abs(k))^s$ 的乘子；周期 Hilbert 变换 $cal(H)$ 是符号 $-i op("sgn")(k)$ 的乘子；谱意义下的水平导数 $partial_x$ 是符号 $2 pi i k$ 的乘子。三者都在各自的 $ell^2$ 域上按上述方式定义。]

分数阶符号与平方根 Laplace 算子相容：$m_s(k)$ 等于 $sqrt(-Delta)$ 的符号 $sqrt(lambda_k)$ 的 $s$ 次幂，其中 $lambda_k$ 为周期 Laplace 算子的特征值符号；而 $m_1(k)^2 = (2 pi abs(k))^2$ 恰为该 Laplace 符号的相反数。因此 $Lambda_h^1$ 是 $sqrt(-Delta)$ 在环面上的谱实现，$Lambda_h^2$ 是周期 Laplace 算子的相反数。实余弦模态
$ phi_n(x) = cos(2 pi n x), quad n in bb(Z), $
是检验这些算子的自然函数：$Lambda_h^s phi_n = (2 pi abs(n))^s phi_n$，而 $cal(H)$ 与 $partial_x$ 把 $phi_n$ 分别变为同频率的正弦模态 $op("sgn")(n) sin(2 pi n x)$ 与 $-2 pi n sin(2 pi n x)$。

#theorem[定义域的严格性][存在 $f in L^2(bb(T))$，使得 $f in.not cal(D)(Lambda_h^1)$，并且其 Fourier 系数序列不属于 $ell^1(bb(Z))$。]

#proof[取余弦模态的一个级数，使其系数平方可和，而绝对值之和与以 $(2 pi abs(n))^2$ 加权的平方和同时发散；前者表明 $f$ 不是绝对收敛的 Fourier 级数，后者表明加权系数不属于 $ell^2$。]

#remark[零延拓][乘子在定义域之外取零，因此对每个符号都是全 $L^2(bb(T))$ 上有定义的实值映射；逐片定义的联合可测性正是由这一延拓方式与定义域谓词本身的可测性共同保证的。]
