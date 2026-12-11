== 完全单调函数与 Stieltjes–Bernstein 函数类

设 $f$ 是 $(0, infinity)$ 上的函数。若对每个非负整数 $n$ 有 $(-1)^n f^((n))(t) >= 0$（$t > 0$），则称 $f$ 完全单调。Bernstein 定理给出表示 $ f(t) = integral_0^infinity e^(-t x) dif mu(x) $，其中 $mu$ 是 $[0, infinity)$ 上的正 Borel 测度；反之每个这样的 Laplace 变换完全单调。完全单调函数自动光滑，且呈现严格正性二分：在一点取零值则恒为零，否则处处严格为正。闭半直线上的情形可由加性 Hankel 核 $H_f(t, u) = f(t + u)$ 的半正定性刻画，但须附加有界性与在 $0$ 处的右连续性。

#lemma[Turán–Fink 不等式][
若 $f$ 在 $(0, infinity)$ 上完全单调且不恒为零，则 $log f$ 在 $(0, infinity)$ 上为凸函数，并且对一切 $n >= 0$ 与 $t > 0$ 有
$ (f^((n+1))(t))^2 <= f^((n))(t) f^((n+2))(t). $
]
#proof[在 Bernstein 表示下，$f^((n))(t)$ 是 $x^n e^(-t x)$ 的积分，对 $x^(n/2) e^(-t x/2)$ 与 $x^((n+2)/2) e^(-t x/2)$ 应用 Cauchy–Schwarz 不等式即可；$n = 0$ 的情形即对数凸性。]

在完全单调函数中，Stieltjes 类由下述表示刻画。

#definition[$lambda$ 阶广义 Stieltjes 函数][
设 $lambda > 0$。若存在常数 $c >= 0$ 与 $[0, infinity)$ 上的 Borel 测度 $mu$，使 $x mapsto (1 + x)^(-lambda)$ 关于 $mu$ 可积，并且
$ f(t) = c + integral_0^infinity (t + x)^(-lambda) dif mu(x) quad (t > 0), $
则称 $f$ 属于 $cal(S)_lambda$。
]

$cal(S)_1$ 正是经典的 Stieltjes 函数类，其中 $mu$ 在 $0$ 处的原子对应奇异项 $a / t$。每个 $cal(S)_lambda$ 函数完全单调，并由同一积分全纯延拓到裂平面 $bb(C) without (-infinity, 0]$。类 $cal(S)_lambda$ 对正伸缩封闭，包含非负常数与移位幂核 $t mapsto (t + x)^(-lambda)$，并满足升阶包含 $cal(S)_lambda subset.eq cal(S)_(lambda+1)$：把表示测度换成以 $s mapsto lambda mu([0, s])$ 为密度的半直线 Lebesgue 测度即可。相应地，$t mapsto -f'(t) / lambda$ 属于 $cal(S)_(lambda+1)$，完全 Bernstein 函数的导数属于 $cal(S)_2$。包含 $cal(S) subset cal(S)_2$ 是严格的：$t mapsto (t + 1)^(-2)$ 属于 $cal(S)_2$，但其裂平面延拓在上半平面的点 $-2 + i / 10$ 处虚部为正，故不是 Stieltjes 函数。反过来，裂平面上全纯、沿正半轴取非负实值、在上半平面满足 Pick 条件 $0 <= op("Im")(z F(z))$ 且端点极限消失的函数是 Stieltjes 函数，其表示测度由沿负半轴的边界虚部恢复。

Thorin–Bernstein 函数是导数为 Stieltjes 函数的 Bernstein 函数。它们恰由表示 $ a + b t + integral_0^infinity log(1 + t/x) dif mu(x) $ 刻画，其中 $mu(\{0\}) = 0$ 且 $x mapsto log(1 + 1/x)$ 关于 $mu$ 可积；该表示唯一。此类对加法与非负数乘封闭，并严格包含于完全 Bernstein 函数类：$t mapsto t/(1+t)$ 是完全 Bernstein 函数却不是 Thorin–Bernstein 函数，而 $t mapsto 1 - e^(-t)$ 是 Bernstein 函数却不是完全 Bernstein 函数。Stieltjes 函数类与完全 Bernstein 函数类对非负线性组合、正伸缩、复合及逐点极限封闭；此外，对 $c >= 0$、$gamma, theta in [0, 1]$ 与 $epsilon in (0, 1]$，函数 $t mapsto (t + c)^gamma$、加权几何平均 $f^(1-theta) g^theta$ 以及 $s mapsto h(s^epsilon)$ 仍是完全 Bernstein 函数，而指数上界是尖锐的：$s mapsto s^2$ 不是完全 Bernstein 函数。

#theorem[Hausdorff 矩定理][
实数列 $(a_n)_(n>=0)$ 满足 $(-1)^k Delta^k a_n >= 0$（$k, n >= 0$）当且仅当存在 $[0, 1]$ 上的有限 Borel 测度 $nu$，使 $ a_n = integral_0^1 t^n dif nu(t) $ 对一切 $n$ 成立；这样的测度唯一且自动正则。
]
#proof[把单项式按 Bernstein 多项式基展开，可知完全单调性等价于矩泛函在 $[0, 1]$ 上的非负多项式上取非负值，再应用 Riesz–Markov 表示定理。]

完全单调函数限制到自然数得到完全单调序列，例如 $n mapsto (n + 1)^(-1)$ 由 Lebesgue 测度表示，而等差数列不是完全单调的。在单位区间上取核 $k_s(t) = (1 - t^s)/(1 - t)$，在 $t = 1$ 处取 $s$、在 $t = 0$ 处取 $1$。对 $[0, 1]$ 上的有限测度 $nu$，变换 $s mapsto integral_0^1 k_s(t) dif nu(t)$ 是 Bernstein 函数，其复变量版本在右半平面全纯。若 $nu != 0$，则存在 $[0, 1]$ 上的有限测度 $nu^*$，使 $ integral_0^1 t^s dif nu^*(t) = (integral_0^1 k_s(t) dif nu(t))^(-1) $ 对 $s >= 0$ 成立，两个变换互为倒数。特别地，若 $(a_n)$ 完全单调，则 $n mapsto (sum_(k=0)^n a_k)^(-1)$ 也完全单调。

称正的光滑函数 $f$ 对数完全单调，若 $-f' / f$ 完全单调；称 $[0, infinity)$ 上连续非负且光滑的函数 $g$ 为 Horn–Bernstein 函数，若 $g$ 为常数或 $g'$ 对数完全单调。对数完全单调函数本身完全单调，且该类对正数倍、逐点乘积、非负实幂以及严格正的逐点极限封闭，并包含一切非零 Stieltjes 函数；Horn–Bernstein 函数都是 Bernstein 函数，且包含所有完全 Bernstein 函数。

#theorem[Steutel–Kristiansen][
若 $f in cal(S)_2$ 在 $(0, infinity)$ 上不恒为零，则 $f$ 对数完全单调。
]
#proof[有限正混合 $sum_k p_k (t + a_k)^(-2)$（$p_k > 0$，$a_k > 0$ 两两不同）对数完全单调；每个非零的 $cal(S)_2$ 函数是这类混合的逐点极限，再应用极限封闭性。]

非零条件不可去：零函数属于 $cal(S)_2$ 却不取正值。阶数也不能换成 $3$：对数完全单调函数的全纯延拓在右半平面内无零点，而 $t mapsto (t + 1)^(-3) + 64 (t + 20)^(-3)$ 属于 $cal(S)_3$，其全纯延拓却有零点。

#theorem[Schoenberg 定理][
设 $V$ 为实内积空间。对称核 $K$ 条件负定当且仅当对每个 $t > 0$ 核 $e^(-t K)$ 半正定。特别地，$e^(-t norm(x - y)^beta)$ 对 $0 < beta <= 2$ 与 $t >= 0$ 半正定；而 $phi(norm(x - y)^2)$ 在所有维数上半正定当且仅当 $phi$ 完全单调。
]
#proof[把完全单调的 $phi$ 写成指数核的积分，并利用条件负定核在零和系数下的二次型非正。]

维数限制不可去：$t mapsto cos sqrt(t)$ 在一维上给出半正定核，却不是完全单调的。

设 $(S_t)_(t>=0)$ 是实 Banach 空间 $X$ 上的强连续压缩半群，$f$ 为 Bernstein 函数。由 $s mapsto e^(-t f(s))$ 的 Bernstein 测度 $eta_t$ 定义从属半群 $S_t^f x = integral_0^infinity S_u x dif eta_t(u)$。它仍为强连续压缩半群，且 $S^("id") = S$、$(S^f)^g = S^(g compose f)$。若 $f(s) = a + b s + integral_0^infinity (1 - e^(-s x)) dif nu(x)$，则生成元 $A$ 的定义域包含于 $A^f$ 的定义域，且
$ A^f x = - a x + b A x + integral_0^infinity (S_u x - x) dif nu(u). $

Laplace 变换的边界行为也由表示测度决定：$t -> infinity$ 时 $f(t) -> mu(\{0\})$，$t -> 0^+$ 时 $f(t) -> mu([0, infinity))$，且 $f$ 有界当且仅当 $mu$ 有限。$f$ 在闭半直线上光滑且完全单调，当且仅当表示测度的各阶矩有限，此时 $ integral_0^infinity x^n dif mu(x) = (-1)^n f^((n))(0) $。Widder–Feller 反演以
$ W_n(f, x) = sum_(k=0)^n (-1)^k / k! (n / x)^k f^((k))(n / x) $
逼近分布函数：在 $mu$ 的每个连续点 $x > 0$ 处，$W_n(f, x) -> mu([0, x])$。又如 $t mapsto e^(-sqrt(t))$ 完全单调且在 $[0, infinity)$ 上连续，但在 $0$ 处不可微。

最后，称 $f$ 双曲完全单调，若 $f >= 0$，且对每个 $u > 0$，$w mapsto f(u v(w)) f(u / v(w))$ 在 $w >= 2$ 上连续完全单调，其中 $v(w) = (w + sqrt(w^2 - 4))/2$。非负常数属于此类，而 $t mapsto 1 + (log t)^2$ 不属于此类。双曲 Bessel 核 $t^(-1) exp(-((a^2 + b^2)/(a b) t + a b/t))$（$a, b > 0$）给出有限测度，其 Laplace 变换在闭半直线上光滑且完全单调。
