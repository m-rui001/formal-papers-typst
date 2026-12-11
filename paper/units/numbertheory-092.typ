== 椭圆曲线的模性、Siegel 模形式与费马大定理

设 $E$ 为 $bb(Q)$ 上的 Weierstrass 曲线，$a_n(E)$ 为其 $L$-函数在 $n$ 处的 Dirichlet 系数，新形式 $f$ 的 Fourier 系数记为 $a_n(f)$。

#definition[模性][称 $bb(Q)$ 上的椭圆曲线 $E$ 是模的，若存在正整数 $N$ 以及权 $2$、级 $N$、特征标平凡的新形式 $f$，使得 $a_n(f) = a_n(E)$ 对一切 $n >= 1$ 成立。]

由于权 $2$ 的级 $1$ 尖点形式空间为零，不存在级 $1$ 的权 $2$ 新形式，故模级必满足 $N >= 2$，而此下界是锐的。判别式 $Delta$ 给出级 $1$、权 $12$ 的 Hecke 特征形式；奇权新形式不可能具有平凡特征标，因为特征标在 $-1$ 处的值为 $(-1)^k$。

#theorem[强重数一与系数域][设 $f$ 与 $g$ 是权 $2$、特征标平凡的新形式，其 Fourier 系数都与同一个 $bb(Q)$ 上椭圆曲线 $E$ 的 $a_n(E)$ 相等。则 $f = g$，且它们的系数域等于 $bb(Q)$。]

#proof[重数一由 Hecke 算子在几乎所有素数处作用相同推出；系数域的有理性则由 Hecke 递推与 $a_n(E)$ 的有理性得到。]

椭圆曲线的光滑性不可省略：尖点三次曲线 $Y^2 = X^3$ 的判别式为零，其局部 Euler 因子恒为 $1$，而 Hecke 递推 $a_(p^2) = a_p^2 - p^(k-1)$ 在素数 $p > N$ 处与之矛盾，因此任何级与权的新形式都不能与它匹配。

#theorem[Katz 奇偶判别][设 $W$ 为数域 $K$ 上的椭圆曲线。若 $W$ 有 $K$-有理的 $2$-挠点，则在每个不整除 $2$ 的良约化素位 $v$ 处，局部 Frobenius 迹 $a_v(W)$ 为偶数；若 $W$ 没有 $K$-有理的 $2$-挠点，则在任意给定的有限素位集之外存在 $v$ 使 $a_v(W)$ 为奇数。]

#proof[偶数情形由有理 $2$-挠点给出模 $2$ 表示的不动直线得到；奇数情形用 Chebotarev 密度定理取到迹为 $1$ 的 Frobenius。]

限制 $5 <= p$ 是锐的：对任意特征零域，曲线 $y^2 = x^3 - x$ 以 $(0, 0)$ 为有理 $2$-挠点，其模 $2$ 表示可约；在全实域上，$y^2 = x^3 - x$ 与 $y^2 = x^3 + 4x$ 构成一对 $2$-同源、良约化且各素位 Frobenius 迹相同的曲线。

一般理论方面，设 $bb(H)_g$ 为 $g$ 阶 Siegel 上半空间。给定表示 $rho : "GL"_g(bb(C)) -> "GL"(V)$ 与 $gamma in "Sp"_(2g)(bb(R))$，权 $rho$ 的 slash 算子为

$ (F mid_rho gamma)(tau) = rho(J(gamma, tau))^(-1) F(gamma tau) $

它满足右作用律 $(F mid_rho gamma_1) mid_rho gamma_2 = F mid_rho (gamma_1 gamma_2)$；标量权 $k$ 时取 $op("det")(C tau + D)^(-k)$。全纯且具有收敛 Fourier 展开的函数称为 Siegel 模形式，其展开支撑在半整正半定矩阵上；尖形式还要求在退化边界上消失。Siegel $Phi$-算子由 $(Phi F)(tau') = lim_(t -> infinity) F("diag"(tau', i t))$ 定义，它把 Fourier 系数 $a(T)$ 送到 $a("diag"(T', 0))$，与分块辛嵌入交换，并在尖形式上恒为零。亏格为 $1$ 时，$"Sp"_2(bb(R))$ 与 $"SL"_2(bb(R))$ 自然同构，权 $k$ 的 Siegel 模形式与尖形式分别线性同构于经典模形式与尖形式。

Jacobi 形式是 $bb(H) times bb(C)$ 上同时满足 Eichler–Zagier 的权 $k$、指数 $m$ slash 作用与 Heisenberg 平移作用的函数。平移的一般复合律带有相位因子 $e^(4 pi upright("i") m mu_1 nu_2)$，在整格上该相位消失。指数为零时，Jacobi 形式与 $z$ 无关并等同于经典模形式，而 Jacobi 尖形式只能为零。

设 $p >= 5$ 为素数，$K = bb(Q)(zeta_p)$，$K^+$ 为复共轭的不动域即最大实子域。则 $K^+$ 全实，$[K^+ : bb(Q)] = frac(p-1, 2)$，单位秩为 $frac(p-3, 2)$，挠子群阶为 $2$，且 $K^+ slash bb(Q)$ 阿贝尔。对 $a in (bb(Z)/p bb(Z))^times$，分圆单位 $xi_a = zeta_p^(e_a) (1 - zeta_p^a)/(1 - zeta_p)$ 属于 $cal(O)_(K^+)^times$。取 $(bb(Z)/p bb(Z))^times$ 的生成元 $g$，令 $v_k = product_(b) (sigma_b xi_g)^(n_b)$，其中 $n_b$ 是 $b^(p-1-k)$ 的标准代表，Kummer 单位定义为 $eta_k = v_k^(p-1)$；它落在分圆单位群中，并张成模 $p$ 次幂的 $omega_p^k$-特征空间。

#lemma[Kummer 同余][设 $p >= 5$ 为素数，$2 <= k <= p-3$ 为偶数。若 $p$ 整除 Bernoulli 数 $B_k$ 的分子，则在 $cal(O)_K$ 中有 $eta_k - 1 in (zeta_p - 1)^p cal(O)_K$。]

截断指数同态 $cal(O)_K -> (bb(Z)/p bb(Z))[X]/(X^(p-1))$ 与 Teichmüller 特征给出上述特征空间的下降；处处非分歧阿贝尔扩张的 Artin 映射 $op("Cl")(K) -> "Gal"(L/K)$ 为满射，并关于底域自同构的共轭等变。

称权 $2$ 的 Hilbert 新形式 $f$ 有匹配椭圆曲线，若存在全实域 $K$ 上的椭圆曲线，其局部 $L$-因子与 $f$ 的 Hecke 特征值处处相同；Eichler–Shimura 猜想断言 $K$ 上每个特征值域为 $bb(Q)$ 的权 $2$ Hilbert 新形式都有匹配椭圆曲线。系数域严格大于 $bb(Q)$ 的新形式不可能有匹配椭圆曲线，这是基例处的阻碍。

#theorem[Hilbert 模性][全实数域上的每条椭圆曲线都是 Hilbert 模的。全实域上每个特征值域为 $bb(Q)$ 的权 $2$ Hilbert 新形式都有匹配椭圆曲线；特别地，当次数为奇数时 Eichler–Shimura 猜想成立。]

#proof[模性提升定理给出模 $p$ 表示的提升；结合 Katz 的 $m = 2$ 奇偶判别排除缺少 $2$-挠点的匹配曲线，再由水平下降与模 $p$ 不可约性定理处理余下的级。]

回到 $bb(Q)$：每条椭圆曲线都有导子级模性，因而其 $L$-函数整延拓到 $bb(C)$。Gross–Zagier–Kolyvagin 定理进一步断言，解析秩为 $0$ 时有理点群与 Tate–Shafarevich 群均有限，解析秩为 $1$ 时有理点群的秩为 $1$ 且 Tate–Shafarevich 群有限；在 BSD 猜想下，秩为零当且仅当中心值不为零。

#corollary[费马大定理][对每个整数 $n >= 3$，方程 $x^n + y^n = z^n$ 没有非零整数解；等价地，若 $x^n + y^n = z^n$，则 $x y z = 0$。]

#proof[由有理数域上的模性定理、Frey 曲线模 $p$ 表示的不可约性以及 Hilbert 模形式的水平下降，得到模性提升所需的条件，从而排除非平凡解。]

下界 $n >= 3$ 是锐的：$(3, 4, 5)$ 是 $n = 2$ 的非零解，$(1, 1, 2)$ 是 $n = 1$ 的非零解；在 $bb(R)$ 上，对每个非零 $n$ 都有解 $(1, 1, 2^(1/n))$；在 $bb(Z)/5bb(Z)$ 中，$(1, 2, 4)$ 是 $n = 3$ 的非零解。
