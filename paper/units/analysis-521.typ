== 尖锐 Hausdorff–Young 不等式、Hardy 不确定性原理与 Bessel–Hankel 变换

设 $E$ 为 $d$ 维实内积空间，赋以 Lebesgue 测度，$cal(F)$ 表示酉频率约定的 Fourier 变换。对 $1 <= p <= 2$，记 $q$ 为其共轭指数，$1/p + 1/q = 1$。Babenko–Beckner 常数由
$ A_p = lr(( frac(p^(1/p), q^(1/q)) ))^(1/2) quad (1 < p <= 2), quad A_1 = A_2 = 1 $
给出；它为正，满足 $A_p A_q = 1$，并且当 $1 < p < 2$ 时严格小于 $1$。

#theorem[Beckner 尖锐 Hausdorff–Young 不等式][
对任意 $f in L^p(E)$，有
$ norm(cal(F) f)_(L^q(E)) <= A_p^d norm(f)_(L^p(E)) , $
且 $cal(F)$ 作为 $L^p(E) -> L^q(E)$ 的算子范数恰为 $A_p^d$。
]

#proof[一维情形先在多项式乘以 Gauss 函数的测试函数上验证。Fourier 变换把 $m$ 次 Hermite–Gauss 函数映为自身的常数倍，于是问题化为高斯测度下的 Hermite 对偶不等式；离散一侧用 Rademacher 和与 Walsh 对称多项式，经 Krawtchouk 多项式在紧区间上一致收敛到 Hermite 多项式，再由 De Moivre–Laplace 极限定理过渡到高斯测度，最后由稠密性延拓到整个 $L^p(bb(R))$。高维情形按坐标分解并用张量积得到。]

等号由中心实 Gauss 函数取得：对任意 $a > 0$，$g_a (x) = e^(-a norm(x)^2)$ 使上述不等式取等。特别地，自对偶 Gauss 函数 $g(x) = e^(-pi norm(x)^2)$ 满足 $cal(F) g = g$ 与 $norm(g)_(L^r(E)) = r^(-d/(2r))$。反之，带相位的复 Gauss 函数 $e^(-(a + i beta) norm(x)^2)$（$beta != 0$，$1 <= p < 2$）严格次极值。

#theorem[Hardy 不确定性原理][
设 $a, b > 0$ 且 $a b >= pi^2$。若 $h : E -> bb(C)$ 满足
$ integral_E e^(2 a norm(x)^2) abs(h(x))^2 dif x < infinity, quad integral_E e^(2 b norm(xi)^2) abs(cal(F) h (xi))^2 dif xi < infinity, $
则 $h = 0$ 几乎处处。
]

阈值是尖锐的：$a b = pi^2$ 时 $e^(-a norm(x)^2)$ 给出非零的临界例子，而 $a b < pi^2$ 时存在连续的非零反例。$L^infinity$ 形式断言，若 $abs(h(x)) <= C e^(-a norm(x)^2)$ 且 $abs(cal(F) h (xi)) <= C e^(-b norm(xi)^2)$，则 $a b > pi^2$ 时 $h$ 几乎处处为零，临界等号情形仍由 Gauss 函数给出非零例子。

现在转向正象限上的 Bessel 几何。设 $alpha_j > -1$，Bessel 测度 $nu_alpha$ 由 $nu_alpha (dif x) = product_(j=1)^N x_j^(alpha_j) dif x_j$ 给出，支在 $(0, infinity)^N$ 上；一维时 $x^alpha dif x$ 的球体积有显式表达，并与 $r (y + r)^alpha$ 两侧可比，高维时与 $product_(j=1)^N r (y_j + r)^(alpha_j)$ 两侧可比。因此 $nu_alpha$ 是全局倍增测度，并满足齐次维数 $d(alpha) = sum_(j=1)^N max(1, alpha_j + 1)$ 的多项式倍增条件；该指数最优，任何更小的指数都不成立。其热核为各坐标一维核的乘积，一维核是
$ p_t (x, y) = frac(1, 2t) (x y)^(-(alpha-1)/2) I_((alpha-1)/2) lr((frac(x y, 2t))) e^(-(x^2+y^2)/(4t)) . $

#definition[Hankel 核][
一维酉 Hankel 核为 $tilde(phi)_alpha (z) = z^(-(alpha-1)/2) J_((alpha-1)/2) (z)$，在 $z = 0$ 处按连续性取值 $lr((2^((alpha-1)/2) Gamma((alpha+1)/2)))^(-1)$。高维核为各坐标核的乘积，相应的积分变换为 $(cal(H)_alpha f)(xi) = integral_0^infinity f(x) tilde(phi)_alpha (x xi) x^alpha dif x$。
]

未归一化的核与酉核相差因子 $2^((alpha-1)/2) Gamma((alpha+1)/2)$；在 $alpha = 0$ 时它等于 $sqrt(pi/2)$，相应的余弦变换把 $e^(-x^2/2)$ 的 $L^2$ 范数平方放大 $pi/2$ 倍，故这一归一化不可省略。

#theorem[Laguerre–Bessel 基与 Plancherel 定理][
设 $alpha > -1$。函数
$ ell_n^(alpha) (x) = sqrt(frac(2, Gamma((alpha+1)/2))) Q_n (x^2) e^(-x^2/2) $
构成 $L^2((0, infinity), nu_alpha)$ 的完备标准正交基，其中 $Q_n$ 为参数 $((alpha+1)/2, 1)$ 的标准正交 Laguerre 多项式；并且
$ integral_0^infinity ell_n^(alpha) (x) tilde(phi)_alpha (x xi) x^alpha dif x = (-1)^n ell_n^(alpha) (xi) . $
于是存在 $L^2$ 上的酉算子 $cal(H)_alpha$，以 $ell_n^(alpha)$ 为特征向量、特征值为 $(-1)^n$；它自伴、是对合并保持 $L^2$ 范数。乘积函数 $product_j ell_(n_j)^(alpha_j) (x_j)$ 给出高维结论，特征值为 $(-1)^(sum_j n_j)$。
]

#proof[代换 $u = x^2$ 把 Gamma 测度下的 Laguerre 基酉地搬运到 Bessel 测度，完备性随之转移；再把符号对角算子沿基延拓为 $L^2$ 上的酉算子。唯一性桥断言：至多指数增长的函数若与每个 $ell_n^(alpha)$ 的积分都同某个 $L^2$ 函数一致，则两者几乎处处相等，由此得到该算子与积分变换在 $L^1 inter L^2$ 上几乎处处一致。]

#theorem[Hankel 积分的逐点反演][
设 $0 <= alpha$，$f in L^1(nu_alpha) inter L^2(nu_alpha)$。则 $cal(H)_alpha f$ 在 $[0, infinity)$ 上连续，且 $cal(H)_alpha (cal(H)_alpha f) = f$ 几乎处处；若 $f$ 连续，则等式对每个 $x > 0$ 逐点成立。
]

对经典尺度 2 的变换 $tilde(cal(H))_nu g (k) = integral_0^infinity g(r) r^(nu+1) J_nu (2 k r) dif r$，当 $-1/2 <= nu$ 时有反演公式
$ 4 integral_0^infinity k tilde(cal(H))_nu g (k) J_nu (2 k r) dif k = g(r) r^nu . $
当 $-1/2 < nu$ 时，Sonine–Poisson–Abel 积分
$ integral_0^(r/pi) (1 - (pi xi / r)^2)^(nu - 1/2) cos(2 pi k xi) dif xi = frac(sqrt(pi) Gamma(nu + 1/2), 2 pi k^nu r^(nu-1)) J_nu (2 k r) $
给出从偶余弦变换恢复 $g(r)$ 的投影切片公式；端点 $nu = -1/2$ 时 Abel 核不可积。复参数的高斯 Hankel 积分
$ integral_0^infinity k^(nu+1) J_nu (r k) e^(-a k^2) dif k = frac(r^nu, (2 a)^(nu+1)) e^(-r^2/(4a)) $
在 $nu$ 的实部大于 $-1$ 且 $a$ 的实部为正时成立，它由 Poisson 积分表示及局部一致的多项式增长界保证可积；指数权重的相应公式及其变体同样成立，而实部等于 $-1$ 时公式失效。
