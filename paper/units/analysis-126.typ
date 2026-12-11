== 格点上的 Fourier 分析、谱集与指数系

设 $E$ 为有限维实内积空间，$L subset E$ 为满格，$Omega subset E$ 为 $L$ 的一个加法基本域，$L^∨$ 为对偶格。对 $kappa in L^∨$ 记特征标 $e_kappa (x) = "exp"(2 pi upright("i") lr(chevron.l kappa, x chevron.r))$。基本域上的函数按其 $L$-周期延拓理解；周期平移保持 $L^p$ 范数与基本域上的积分不变，因而周期平移与周期差分在 Fourier 系数上分别乘以因子 $e_kappa (h)$ 与 $e_kappa (h) - 1$。

#definition[基本域上的 Fourier 系数][以基本域上的归一化概率测度 $mu_Omega$ 积分，$f$ 的 $kappa$-次 Fourier 系数为
$ hat(f)(kappa) = integral_Omega overline(e_kappa (x)) f(x) dif mu_Omega (x) . $]

#theorem[基本域上的 Plancherel 定理][特征标族 $lr(\{e_kappa\}_(kappa in L^∨))$ 是 $L^2(Omega, mu_Omega)$ 的标准正交基，且对任意 $f in L^2(Omega, mu_Omega)$ 有
$ norm(f)_2^2 = sum_(kappa in L^∨) abs(hat(f)(kappa))^2 . $
于是由有界符号 $sigma : L^∨ -> bb(C)$ 定义的 Fourier 乘子 $f mapsto (sigma(kappa) hat(f)(kappa))_(kappa in L^∨)$ 是 $L^2(Omega, mu_Omega)$ 上的有界算子，其范数不超过 $norm(sigma)_infinity$。]

#proof[正交性来自特征标在基本域上的正交关系；完备性先在标准格上由周期折叠与环面上的 Fourier 唯一性得到，再经线性变换搬到一般格。乘子则是标准正交基下的对角算子。]

标准格 $bb(Z)^d$ 自对偶且余体积为 $1$；对可逆矩阵 $A$，格 $A bb(Z)^d$ 的对偶格为 $(A^(-1))^top bb(Z)^d$，余体积为 $abs(op("det") A)$。沿各坐标方向以步长向量 $h$ 作迭代差分时，Fourier 系数精确地乘以 $product_j (e_(kappa_j h_j) - 1)$。

#theorem[基本域上的 Hausdorff–Young 不等式][设 $1 < p <= 2$，$q = p/(p - 1)$，$f in L^p(Omega, mu_Omega)$，则
$ lr((sum_(kappa in L^∨) abs(hat(f)(kappa))^q))^(1/q) <= norm(f)_p . $]

#proof[在 $p = 2$ 时这是 Plancherel 等距，在 $p = 1$ 时是系数的逐点界，两者之间作 Riesz–Thorin 插值。]

一维情形中，序列 $f : bb(Z) -> bb(C)$ 在平移格 $a + h bb(Z)$ 上的 Fourier 变换是三角级数 $F(t) = sum_(k in bb(Z)) f(k) "exp"(upright("i") t (a + k h))$。提出相位因子后可见其模与偏移 $a$ 无关；当 $h > 0$ 且 $f$ 绝对可和时，$F$ 在 $bb(R)$ 上连续，$F$ 及其模以 $2 pi / h$ 为周期，并且在区间 $lr([ -pi/h, pi/h ])$ 上成立 Plancherel 恒等式
$ (h/(2 pi)) integral_(-pi/h)^(pi/h) abs(F(t))^2 dif t = sum_(k in bb(Z)) abs(f(k))^2 , $
以及相应的 Hausdorff–Young 不等式。这些结论经由计数测度下 $ell^p(bb(Z))$ 与 $L^p$ 的等同，以及 $ell^2(bb(Z))$ 与圆周 $L^2$ 之间的酉等距得到。

#definition[指数正交基与谱集][设 $Omega subset bb(R)^d$ 可测且体积有限为正。频率集 $Lambda subset bb(R)^d$ 称为在 $Omega$ 上指数正交，若对任意不同的 $l_1, l_2 in Lambda$ 有 $integral_Omega "exp"(2 pi upright("i") lr(chevron.l l_1 - l_2, x chevron.r)) dif x = 0$；若这些指数函数还在 $L^2(Omega)$ 中张成稠密子空间，则称 $Lambda$ 为 $Omega$ 的谱。]

正交性等价于示性函数的 Fourier 变换在 $Lambda - Lambda$ 的非零元上取零值；正交族满足 Bessel 不等式，而完备性等价于 Bessel 不等式对一切 $L^2(Omega)$ 中的函数取等号。更精确地，$Lambda$ 是 $Omega$ 的谱当且仅当 $abs(hat(1_Omega))^2$ 沿 $-Lambda$ 的平移铺满 $bb(R)^d$，且此时 $Lambda$ 的一致渐近密度等于 $Omega$ 的体积。

#theorem[Fuglede 格点定理][设 $A$ 为可逆实矩阵。集合 $Omega$ 沿格 $A bb(Z)^d$ 的平移几乎处处铺满 $bb(R)^d$ 且覆盖重数为 $1$，当且仅当对偶格 $(A^(-1))^top bb(Z)^d$ 是 $L^2(Omega)$ 的指数正交基。]

#proof[先由周期折叠与环面上的 Fourier 唯一性证明 $bb(Z)^d$ 的情形，再利用铺砌、指数正交性与谱性在连续线性自同构下的不变性，其中频率集按伴随变换作用。]

以单位球为例，$hat(1_(B(0,1)))(xi) = norm(xi)^(-d/2) J_(d/2)(2 pi norm(xi))$（$xi != 0$，$d >= 2$），其零点集恰为半径 $r_(d,n) = j_(d/2,n)/(2 pi)$ 的同心球面，且 $r_(d,n)$ 与某个等差数列相差 $o(1)$，相邻零点半径之差趋于 $1/2$。因此单位球上指数正交的频率集中，任意两个不同频率的距离恰为某个 $r_(d,n)$，特别地该频率集一致离散。

#theorem[Luxemburg–Korevaar 距离下界][设 $a < b$，正数列 $Lambda$ 一致分离并满足 $sum_k Lambda_k^(-1) < infinity$。记 $e_(Lambda_n)(t) = "exp"(Lambda_n t)$，并令 $V_n$ 为 $lr(\{e_(Lambda_k)\}_(k != n))$ 在 $L^2((a,b))$ 中张成的闭子空间。则对任意 $epsilon > 0$，存在与 $n$ 无关的 $m > 0$，使得对一切 $v in V_n$ 有
$ m "exp"((b - epsilon) Lambda_n) <= norm(e_(Lambda_n) - v)_2 . $]

#proof[关键是零指数型乘积 $G_n (w) = product_(k != n) (1 - w^2/Lambda_k^2)$：它局部一致收敛为整函数，在其余模态处取零，而在被排除的模态处有独立于 $n$ 的指数型下界，由此得到与 $V_n$ 正交的检验函数并估计距离。]

由此可构造双正交对偶族 $r_n$，其范数随 $Lambda_n$ 指数衰减；一个函数属于指数系的闭张成空间，当且仅当它几乎处处等于半平面 $lr(\{ z in bb(C) | "Re" z < b \})$ 上收敛的 Dirichlet 级数 $sum_n c_n "exp"(Lambda_n z)$。与零点乘积平行的另一类构造是 $"sinc"$ 幂乘积：借助对数平方包络 $psi_t (y) = sum_k "log"(1 + t_k^2 y^2)$ 的二进估计，可以得到任意小指数型的整函数乘子，它在实轴上不小于 $1$ 且具有垂直方向的阻尼估计。多维环面 $T^d$ 上的矩形部分和由各坐标的 Dirichlet 核给出；经正交象限的 $4^d$ 盒分解，可以证明调和变差类中的函数按 Pringsheim 意义逐点收敛并在紧集上一致收敛。
