== $Psi$-Hilfer 分数阶演算与缓变分数阶演算

设 $E$ 为实赋范空间，$a < b$。称 $Psi$ 为 $[a, b]$ 上的尺度函数，若 $Psi$ 在 $[a, b]$ 上属于 $C^1$、严格递增且 $Psi' > 0$。此时 $Psi$ 有 $C^1$ 逆 $Psi^{-1} : [Psi(a), Psi(b)] -> [a, b]$，它是把经典分数阶演算搬到一般尺度上的基本工具。

#definition[$Psi$-加权连续空间][
对 $gamma in bb(R)$，称 $h$ 属于 $C_(gamma; Psi)([a, b]; E)$，若存在 $[a, b]$ 上的连续函数 $g$，使得 $g(t) = (Psi(t) - Psi(a))^gamma h(t)$ 对一切 $t in (a, b]$ 成立。在该空间上取范数
$ norm(h)_(C_(gamma; Psi)[a, b]) = sup_(t in (a, b]) norm((Psi(t) - Psi(a))^gamma h(t)) . $
当 $E$ 为 Banach 空间时，这个空间是完备的。
]

对 $mu > 0$，左端 $Psi$-Riemann–Liouville 分数阶积分定义为
$ (I_(a^+)^(mu; Psi) h)(t) = frac(1, "Gamma"(mu)) integral_a^t (Psi(t) - Psi(eta))^(mu - 1) Psi'(eta) h(eta) dif eta , $
其中要求被积函数在 $(a, t)$ 上可积；并约定 $I_(a^+)^(0; Psi)$ 为恒等算子。

#theorem[$Psi$-Riemann–Liouville 积分的性质][
设 $E$ 为实 Banach 空间，$mu > 0$，$gamma < 1$。则 $I_(a^+)^(mu; Psi)$ 把 $C_(gamma; Psi)([a, b]; E)$ 映入自身，且
$ norm(I_(a^+)^(mu; Psi) h)_(C_(gamma; Psi)[a, b]) <= frac("Gamma"(1 - gamma), "Gamma"(1 - gamma + mu)) (Psi(b) - Psi(a))^mu norm(h)_(C_(gamma; Psi)[a, b]) . $
它还满足半群律 $I_(a^+)^(mu; Psi) I_(a^+)^(nu; Psi) = I_(a^+)^(mu + nu; Psi)$（$nu > 0$）；当 $gamma <= mu$ 时其值域落入 $C_(0; Psi)([a, b]; E)$，当 $gamma < mu$ 时 $I_(a^+)^(mu; Psi) h$ 在 $[a, b]$ 上连续。
]
#proof[
作变量替换 $s = Psi(eta)$，得到 $(I_(a^+)^(mu; Psi) h)(t) = (I_(Psi(a)^+)^mu (h compose Psi^(-1)))(Psi(t))$，于是各项结论化为经典 Riemann–Liouville 积分的相应结论；范数估计与半群律由经典的 Beta 函数计算给出。
]

设 $0 < mu < 1$，$0 <= nu <= 1$，并记 $rho = mu + nu(1 - mu)$。

#definition[$Psi$-Hilfer 分数阶导数][
令 $(cal(D)_Psi f)(t) = (Psi'(t))^(-1) f'(t)$。阶为 $mu$、型为 $nu$ 的左端 $Psi$-Hilfer 导数定义为
$ (D_(a^+)^(upright("H"); mu, nu; Psi) h)(t) = (I_(a^+)^(nu(1 - mu); Psi) (cal(D)_Psi (I_(a^+)^((1 - nu)(1 - mu); Psi) h)))(t) . $
]

相应的 Cauchy 问题要求在 $(a, b)$ 上导数等于 $f(t, y(t))$，并附带加权初值条件 $lim_(t -> a^+) (I_(a^+)^(1 - rho; Psi) y)(t) = y_a$；与之对应的 Volterra 方程为
$ y(t) = frac((Psi(t) - Psi(a))^(rho - 1), "Gamma"(rho)) y_a + (I_(a^+)^(mu; Psi) (t mapsto f(t, y(t))))(t), quad t in (a, b] . $
在加权 Hilfer 空间 $C_(1 - rho; Psi)^(mu, nu)([a, b]; E)$ 上，$I_(a^+)^(mu; Psi)$ 是该导数的左逆；对 $[a, b]$ 上的 $C^1$ 函数，它同时是右逆。

#theorem[Cauchy 问题与 Volterra 方程的等价性][
设 $y$ 属于加权 Hilfer 空间 $C_(1 - rho; Psi)^(mu, nu)([a, b]; E)$，函数 $t mapsto f(t, y(t))$ 属于 $C_(1 - rho; Psi)([a, b]; E)$，且 $I_(a^+)^(1 - rho; Psi) y$ 在 $(a, b)$ 上可微。则 $y$ 是上述 Cauchy 问题的解，当且仅当它满足上面的 Volterra 方程。
]
#proof[
对 $I_(a^+)^(1 - rho; Psi) y$ 求导，并利用 $rho = mu + nu(1 - mu)$ 把所得表达式写成初值项与 $I_(a^+)^(mu; Psi) f$ 之和；反向则由导数的定义与加权初值条件直接得到。
]

设 $Psi in C^n([a, b])$，$n >= 1$。记 $cal(D)_Psi^n$ 为 $cal(D)_Psi$ 的 $n$ 次迭代，并令 $D_(a^+)^(n, alpha; Psi) = cal(D)_Psi^n compose I_(a^+)^(n - alpha; Psi)$；一般阶 $nu > 0$ 的导数取 $n = floor(nu) + 1$。链式法则给出 $(cal(D)_Psi^n (g compose Psi))(t) = g^((n))(Psi(t))$，而变量替换把 $D_(a^+)^(n, alpha; Psi)$ 共轭到经典的高阶 Riemann–Liouville 导数。

#theorem[高阶导数的反演与核][
设 $n - 1 < alpha <= n$，$u$ 在 $[a, b]$ 上连续。则对 $t in (a, b)$ 有 $D_(a^+)^(n, alpha; Psi) (I_(a^+)^(alpha; Psi) u)(t) = u(t)$。方程 $D_(a^+)^(n, alpha; Psi) u = 0$ 在 $C_(n - alpha; Psi)([a, b]; E)$ 中的解恰为
$ u(t) = sum_(k=1)^n frac((Psi(t) - Psi(a))^(alpha - k), "Gamma"(alpha - k + 1)) v_k , quad v_k in E , $
而非齐次方程的解由同一组奇异核函数与 $I_(a^+)^(alpha; Psi) h$ 之和给出。
]
#proof[
前两条分别由经典 Riemann–Liouville 导数的反演公式，以及 $n$ 阶导数的核为次数小于 $n$ 的多项式这一事实经变量替换得到；非齐次情形再减去一个特解即可。
]

在右半直线上，阶为 $alpha > 0$ 的右侧广义积分由
$ (I_-^alpha f)(x) = frac(1, "Gamma"(alpha)) integral_x^infinity (t - x)^(alpha - 1) f(t) dif t $
给出，它与全直线上的左侧 Weyl 积分满足反射对偶 $(I_-^alpha (t mapsto f(-t)))(x) = (D_+^(-alpha) f)(-x)$。在 Banach 空间中，指数函数 $t mapsto e^(-c t) v$（$c > 0$）是这些算子的特征函数，例如 $(I_-^alpha (t mapsto e^(-c t) v))(x) = c^(-alpha) e^(-c x) v$；而非零常值函数不属于其可积性范围。缩放律表明：把 $f$ 换成 $t mapsto f(s t)$（$s > 0$）时，左侧积分与右侧广义积分都乘以 $s^(-alpha)$ 并把变元换成 $s x$，各阶导数则乘以相应的 $s^nu$ 或 $s^gamma$。

给定缓变参数 $lambda >= 0$，左端缓变积分定义为 $(I_(a^+)^(alpha, lambda) f)(x) = e^(-lambda x) (I_(a^+)^alpha (t mapsto e^(lambda t) f(t)))(x)$，右端积分、任意阶导数以及 Caputo 型导数按同样方式由指数函数共轭定义。

#theorem[缓变分数阶演算][
缓变算子与未缓变算子由指数共轭恒等式相联系。在 $[a, b]$ 上的连续函数类中，缓变积分满足半群律，且左侧反演对 $n - 1 < nu < n$ 的一切 $nu > 0$ 成立。在全直线上，当 $alpha > 0$、$lambda > 0$ 时，缓变 Weyl 积分在 $L^1(bb(R))$ 上是 Fourier 乘子算子，其乘子为 $(lambda + 2 pi upright("i") xi)^(-alpha)$；相应的缓变 Sobolev 范数与非齐次范数等价。
]
#proof[
指数共轭把缓变算子化归为未缓变算子，半群律与反演随之由经典结论得到；乘子公式由 $t^(alpha - 1) e^(-lambda t)$ 的积分算出，范数等价则是两个权函数相互控制的直接结果。
]
