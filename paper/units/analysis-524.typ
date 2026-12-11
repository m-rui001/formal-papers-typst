== Gabor 分析：Wiener 融合空间、位移不变空间与多维框架

设 $d >= 1$，并令 $Q_n = n + [0, 1)^d$（$n in bb(Z)^d$）为 $bb(R)^d$ 按整数格点的单位立方体分割。

#definition[Wiener 融合空间][函数 $g in L^infinity(bb(R)^d)$ 称为属于 $W(L^infinity, ell^1)(bb(R)^d)$，若
$ sum_(n in bb(Z)^d) norm(g)_(L^infinity (Q_n)) < infinity. $
在一维情形记 $W_0 = C(bb(R)) inter W(L^infinity, ell^1)$。该空间对数乘、逐点加法、共轭、反射与正伸缩封闭，其元素均属于 $L^1(bb(R)^d)$；单位立方体的示性函数属于其中，而非零常数函数不属于。]

给定 $g : bb(R) -> bb(C)$ 与序列 $c : bb(Z) -> bb(C)$，定义合成级数
$ (c * g)(x) = sum_(n in bb(Z)) c_n g(x - n). $
对 $1 <= p <= infinity$，$V^p(g)$ 是所有形如 $c * g$ 且 $c in ell^p(bb(Z))$ 的函数所成的空间，$V^infinity(g)$ 相应地允许有界系数。

#theorem[整数位移的稳定性][设 $g in W_0$，$1 <= p <= infinity$。映射 $c mapsto c * g$ 是 $ell^p(bb(Z))$ 到 $L^p(bb(R))$ 的拓扑嵌入，当且仅当周期化 Fourier 变换 $(hat(g)(xi + n))_(n in bb(Z))$ 在 $[0, 1)$ 上每一点处都不恒为零。特别地，稳定性与指数无关：若它在某个 $p_0$ 处成立，则对所有 $p$ 成立；步长为 $b$ 的伸缩位移有相应的变体。]

#proof[把 $c * g$ 的 Fourier 变换写成 $hat(g)(xi) sum_n c_n e^(-2 pi i n xi)$，在每个单位区间上以 Wiener 类的 $ell^1$ 控制逐点估计，再对周期函数使用 $L^p$ 的周期 Parseval 论证；反向则取使周期化消失的频率附近的局部化序列。]

若 $g_1, g_2 in W(L^infinity, ell^1)$，则离散互相关序列
$ r mapsto integral_(bb(R)) overline(g_1(x + r)) g_2(x) dif x $
属于 $ell^1(bb(Z))$，并与平移后的 Fourier 变换的内积满足 Parseval–Fubini 型恒等式。借助多窗双正交对偶窗，系数可由积分 $c_m = integral f(x) h(x - m) dif x$ 恢复，此时对所有 $1 <= p <= infinity$ 同时有 $norm(c)_(ell^p) <= C norm(f)_(L^p)$，常数 $C$ 与 $p$ 无关。

对任意子集 $Lambda, Gamma subset bb(R)$，一般 Gabor 系统定义为
$ cal(G)(g, Lambda times Gamma) = lr(\{ M_gamma T_lambda g : (lambda, gamma) in Lambda times Gamma \}), $
其中 $T_lambda g(x) = g(x - lambda)$，$M_gamma g(x) = e^(2 pi i gamma x) g(x)$。框架性质在非零数乘、伸缩（时间集与频率集同时伸缩）、反射下保持；当 $g in L^1(bb(R)) inter L^2(bb(R))$ 时，Fourier 对偶表明 $cal(G)(g, Lambda, Gamma)$ 为框架当且仅当 $cal(G)(hat(g), Gamma, -Lambda)$ 为框架。格点情形 $alpha bb(Z) times beta bb(Z)$ 及其归一化都是这一概念的特例。窗 $g in W(L^infinity, ell^1)$ 在由有限多个整数陪集之并组成的时间集上总给出 Bessel 族。

#theorem[非格点框架的唯一性集][设 $g in W_0$ 生成 Gabor 框架 $cal(G)(g, Lambda times bb(Z))$。则对每个 $x_0 in bb(R)$，反射平移集 $-Lambda + x_0$ 是 $V^infinity(g)$ 的唯一性集：若有界序列 $c in ell^infinity(bb(Z))$ 满足
$ sum_(n in bb(Z)) c_n g(-lambda + x_0 - n) = 0 quad (lambda in Lambda), $
则 $c = 0$。]

#proof[在平移的基本域上作纤维化，把 Gabor 系数按调制指标求和，得到 Parseval 型恒等式；下框架界随即给出 $-Lambda + x_0$ 上以 $c$ 为系数的 $ell^2$ 采样不等式，迫使 $c$ 消失。]

Bessel 上界本身还限制时间集的疏密：若 $g$ 连续、非零且属于 $L^2(bb(R))$，而 $cal(G)(g, Lambda times bb(Z))$ 满足上界 $B$，则存在 $N$ 使 $op("card")(Lambda inter [y, y + 1]) <= N$ 对所有 $y in bb(R)$ 成立。例子方面，$1_([0, 1))$ 在 $bb(Z) times bb(Z)$ 上生成框架而在 $2 bb(Z) times bb(Z)$ 上不能；连续帐篷窗 $x mapsto max(0, 1 - 4 abs(x - 1/8))$ 在 $(1/4) bb(Z) times bb(Z)$ 上生成一般 Gabor 框架，其 $V^infinity$ 以每个 $-(1/4) bb(Z) + x_0$ 为唯一性集。

在 $bb(R)^d$ 上，平移 $T_t$ 与调制 $M_s$ 是 $L^2(bb(R)^d)$ 的酉算子，满足 Weyl 交换关系
$ T_t M_s = e^(-2 pi i lr(chevron.l s, t chevron.r)) M_s T_t, $
并在 Fourier 变换下互换角色；它们在 $0$ 处强连续。记 $cal(G)(g, T times S) = lr(\{ M_s T_t g : (t, s) in T times S \})$。

#theorem[多维标准正交基][设 $T, S subset bb(R)^d$。$cal(G)(g, T times S)$ 是 $L^2(bb(R)^d)$ 的标准正交基，当且仅当 $cal(G)(hat(g), S times (-T))$ 是标准正交基。此时 $norm(g)_(L^2) = 1$，$T$ 非空且一致离散，$S$ 可数，并且每个单位立方体中 $T$ 的点数有统一上界。]

单位立方体示性函数在 $T = S = bb(Z)^d$ 时给出标准正交基，在 $T = 2 bb(Z)^d$ 时不再成立。平面情形还有非周期的剪切平移集，它与 $bb(Z)^2$ 一起给出标准正交基，其周期向量张成的子空间是 $bb(R)^2$ 的真子空间。

短时 Fourier 变换 $V_g f(x, omega) = lr(chevron.l M_omega T_x g, f chevron.r)$ 在相空间上连续，并可写成 $V_g f(x, omega) = hat(f overline(T_x g))(omega)$；它满足相空间协变性与窗–信号交换的共轭关系。

#theorem[Moyal 恒等式与不可约性][对 $f_1, f_2, g_1, g_2 in L^2(bb(R)^d)$，
$ integral_(bb(R)^d times bb(R)^d) V_(g_1) f_1(z) overline(V_(g_2) f_2(z)) dif z = lr(chevron.l f_2, f_1 chevron.r) lr(chevron.l g_1, g_2 chevron.r). $
特别地 $norm(V_g f)_(L^2(bb(R)^d times bb(R)^d)) = norm(f) norm(g)$。此外，与所有对称时频位移 $rho(x, omega) = e^(-pi i lr(chevron.l x, omega chevron.r)) M_omega T_x$ 交换的有界线性算子必为恒等算子的数乘，酉算子情形下该数乘的模为 $1$。]

对每个辛矩阵 $S in "Sp"_(2d)(bb(R))$，存在酉算子 $U_S$，由伸缩、Fourier 变换与 chirp 乘法构造性地生成，使 $U_S rho(z) = rho(S z) U_S$ 对所有 $z in bb(R)^d times bb(R)^d$ 成立；这样的 $U_S$ 在相差模为 $1$ 的复常数意义下唯一，并满足射影同态律与射影求逆律。由此得到短时 Fourier 变换的辛协变公式
$ V_g f(S z) = e^(pi i (lr(chevron.l x, omega chevron.r) - lr(chevron.l (S z)_1, (S z)_2 chevron.r))) V_(U_S^(-1) g) (U_S^(-1) f)(z), $
以及 Gabor 框架的辛不变性：$cal(G)(g, cal(L))$ 是界为 $A, B$ 的框架当且仅当 $cal(G)(U_S g, S cal(L))$ 是。$U_S$ 为恒等算子的数乘当且仅当 $S = 1$。

#theorem[Walnut 多维 Gabor 框架定理][设 $g in W(L^infinity, ell^1)(bb(R)^d)$，$alpha > 0$。若存在 $a > 0$ 使
$ sum_(k in bb(Z)^d) norm(g(x - alpha k))^2 >= a $
对几乎处处的 $x in bb(R)^d$ 成立，则对每个 $beta > 0$，Gabor 系统 $cal(G)(g, alpha bb(Z)^d times beta bb(Z)^d)$ 是 $L^2(bb(R)^d)$ 的框架。]

#proof[先由 Wiener 条件得到沿任意格点的平移和的一致 $ell^1$ 控制，从而得到无条件 Bessel 上界；下界则由周期化平方窗的正下界经 Walnut 的求和与分解论证推出。]

下界假设不可去：$1_([0, 1)^d)$ 虽属于 Wiener 空间，但当 $alpha > 1$ 时，无论 $beta$ 如何选取都不生成框架。
