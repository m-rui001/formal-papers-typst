== 复单位球上的全纯函数空间

设 $bb(B)_n = lr(\{ z in bb(C)^n | norm(z) < 1 \})$ 为 $bb(C)^n$ 中的开欧氏单位球。它是开、凸、连通且单连通的，因此其上处处不为零的全纯函数 $f$ 都有全纯对数 $g$，使 $exp(g(z)) = f(z)$；在原点处规定 $g(0) = log f(0)$ 之后，这样的 $g$ 唯一。对实数 $t$ 令 $f^t(z) = exp(t g(z))$，则 $norm(f^t(z)) = norm(f(z))^t$，且指数满足加法律。

对全纯函数 $f$ 定义径向导数 $R f(z) = D f(z)(z) = sum_j z_j partial_j f(z)$。它保持全纯性并满足 Leibniz 法则；迭代 $m$ 次后，单项式 $z^alpha$ 是特征函数，特征值为 $abs(alpha)^m$，故 $R^m$ 把第 $alpha$ 个 Taylor 系数乘以 $abs(alpha)^m$。

#definition[加权 Bergman 测度][
设 $s > -1$，$dif v$ 为 $bb(B)_n$ 上归一化的欧氏体积测度，其总质量为 $1$。称
$ dif v_s (z) = (1 - norm(z)^2)^s dif v(z) $
为 $bb(B)_n$ 上的加权 Bergman 测度。它是有限测度，并且每个非空开子集都有正测度，因而在 $bb(B)_n$ 上连续且几乎处处相等的两个函数必处处相等。
]

对多重指标 $alpha$ 记 $z^alpha = product_j z_j^(alpha_j)$，$abs(alpha) = sum_j alpha_j$。直接积分给出精确的单项式矩
$ integral_(bb(B)_n) norm(z^alpha)^2 dif v_s (z) = mu_alpha, quad mu_alpha = frac(n! product_j alpha_j!, Gamma(n + abs(alpha) + s + 1)) Gamma(s + 1), $
并且不同的单项式彼此正交；未归一化的欧氏体积为 $pi^n / n!$。

#theorem[加权 Parseval 恒等式][
设 $f$ 在 $bb(B)_n$ 上全纯，以 $c_alpha$ 记它在原点的多重 Taylor 系数，则
$ integral_(bb(B)_n) norm(f(z))^2 dif v_s (z) = sum_alpha mu_alpha abs(c_alpha)^2. $
特别地，$f$ 平方可积当且仅当右端有限；对平方可积的全纯函数 $f, g$（系数分别为 $c_alpha, d_alpha$）还有
$ integral_(bb(B)_n) f(z) overline(g(z)) dif v_s (z) = sum_alpha mu_alpha c_alpha overline(d_alpha). $
]
#proof[
按齐次次数展开 $f$ 的 Taylor 级数，它在 $bb(B)_n$ 上逐点收敛。由单项式矩公式，不同多重指标的单项式在 $L^2(v_s)$ 中正交，故各齐次部分和的平方范数恰为相应的有限和；令次数趋于无穷并用单调收敛定理即得。内积公式由极化得到。
]

#definition[加权 Bergman 空间与 Besov–Dirichlet 空间][
设 $s > -1$。加权 Bergman 空间 $L^2_a(bb(B)_n, v_s)$ 是 $L^2(v_s)$ 中具有全纯代表的等价类构成的闭子空间，其范数与内积由积分给出。给定 $m in bb(N)$，Besov–Dirichlet 空间 $cal(H)_(m,s)(bb(B)_n)$ 是 $bb(C) times L^2(v_s)$ 中由
$ lr(( h(0), R^m h )) $
（其中 $h$ 为 $bb(B)_n$ 上的全纯函数）构成的闭子空间，其范数为
$ norm(h)^2_(m,s) = abs(h(0))^2 + integral_(bb(B)_n) norm(R^m h(z))^2 dif v_s (z). $
]

由 Parseval 恒等式，$cal(H)_(m,s)$ 的范数也可写成 Taylor 系数的加权和，权重为 $1_(alpha = 0) + abs(alpha)^(2m) mu_alpha$。两个空间都是再生核 Hilbert 空间：$L^2_a$ 中的点值泛函满足 $abs(h(z)) <= K(z, z)^(1/2) norm(h)$，而 $cal(H)_(m,s)$ 中有 $abs(h(0)) <= norm(h)$ 与 $norm(R^m h)_(L^2) <= norm(h)$。若两个全纯函数在原点取值相同，且其 $m$ 阶径向导数关于 $v_s$ 几乎处处相等，则它们在 $bb(B)_n$ 上处处相等。

#theorem[乘子的范数控制][
设 $cal(H)$ 是 $X$ 上的复值再生核 Hilbert 空间，$f$ 是它的乘子，即对每个 $h in cal(H)$，逐点乘积 $f h$ 仍属于 $cal(H)$。若在每点 $w in X$ 处都存在 $cal(H)$ 中在该点不取零的函数，则乘法算子 $M_f$（$M_f h = f h$）是有界线性算子，并且
$ abs(f(w)) <= norm(M_f) quad (w in X). $
]
#proof[
在 $w$ 处的再生核向量是 $M_f$ 的伴随算子的特征向量，特征值为 $overline(f(w))$；它非零，故 $abs(f(w)) <= norm(M_f^*) = norm(M_f)$。
]

乘子在逐点运算下构成含单位元的复代数：常值函数以及乘子的和、差、数乘、积与自然数幂都是乘子；当常值函数 $1$ 属于 $cal(H)$ 时，每个乘子本身也属于 $cal(H)$。单项式（特别地，坐标函数）是 $cal(H)_(m,s)$ 的乘子。

#definition[Drury–Arveson 空间][
令 $omega_alpha = frac(product_j alpha_j!, abs(alpha)!)$。Drury–Arveson 空间 $H^2_n$ 由 $bb(B)_n$ 上可写成 $h(z) = sum_alpha c_alpha z^alpha$ 且
$ norm(h)^2_(H^2_n) = sum_alpha omega_alpha abs(c_alpha)^2 < infinity $
的全纯函数构成。其再生核为
$ K(z, w) = frac(1, 1 - chevron.l w thin z chevron.r), $
即级数 $sum_alpha omega_alpha^(-1) z^alpha overline(w^alpha)$ 在 $bb(B)_n times bb(B)_n$ 上绝对收敛于它。
]

#theorem[范数等价][
设 $m_0, k_0 in bb(N)$ 满足 $1 <= m_0$ 与 $2 m_0 = n + k_0$，并令 $mu_alpha$ 取 $s = k_0$。则 $H^2_n$ 与 $cal(H)_(m_0, k_0)(bb(B)_n)$ 是同一个函数空间，且
$ frac(1, sqrt(n! k_0!)) norm(h)_(m_0, k_0) <= norm(h)_(H^2_n) <= sqrt(frac((2 m_0 + 1)!, n! k_0!)) norm(h)_(m_0, k_0). $
因此恒等映射是这两个空间之间的连续线性同胚。
]
#proof[
由两个空间各自的 Parseval 恒等式，只需逐项比较权重。阶乘比 $frac(d^p d!, (d + p)!)$ 的上界 $1$ 与下界 $frac(1, (p + 1)!)$ 给出
$ frac(n! k_0!, (2 m_0 + 1)!) omega_alpha <= 1_(alpha = 0) + abs(alpha)^(2 m_0) mu_alpha <= n! k_0! omega_alpha, $
对 $alpha$ 求和即得。
]

作为推论，一个函数是 $H^2_n$ 的乘子当且仅当它是 $cal(H)_(m_0, k_0)$ 的乘子；坐标函数在 $H^2_n$ 上给出的乘子算子的范数恰为 $1$。对每个维数 $n$ 都存在满足 $1 <= m_0$ 与 $2 m_0 = n + k_0$ 的参数。零维情形须单独处理：此时权重恰为 $H^2_0$ 权重的两倍，相应常数为 $1 / sqrt(2)$ 与 $1$。
