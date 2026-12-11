== 圆上的 Sobolev 空间、周期 Hilbert 变换与离散格点算子

先交代离散一侧。设 $d$ 为正整数，以 $e_1, dots, e_d$ 记 $bb(Z)^d$ 的标准基。称格点 $x, y in bb(Z)^d$ 相邻，若 $sum_(i=1)^d abs(x_i - y_i) = 1$；这等价于存在 $i$ 使 $y = x + e_i$ 或 $y = x - e_i$。对格点上的函数 $u$ 与坐标 $i$，前向差分与后向差分分别为 $D_i^+ u(x) = u(x + e_i) - u(x)$ 与 $D_i^- u(x) = u(x) - u(x - e_i)$，而未归一化的离散 Laplace 算子
$ Delta u(x) = sum_(i=1)^d (u(x + e_i) + u(x - e_i)) - 2 d u(x) $
等于 $sum_(i=1)^d (D_i^+ u(x) - D_i^- u(x))$。

#definition[离散盒及其边界][设 $N$ 为自然数。盒的顶点集为 $B_N = lr(\{0, dots, N\}^d)$，内部为 $B_N^o = lr(\{1, dots, N - 1\}^d)$，边界顶点集为 $partial B_N = B_N without B_N^o$。边界上第 $i$ 个坐标等于 $0$ 或等于 $N$ 的顶点分别构成盒的两个面；两端点均落在 $partial B_N$ 的相邻格点对称为切向边，自 $partial B_N$ 指向 $B_N^o$ 的相邻格点对称为向内法向边。]

在有限集 $S$ 上，函数 $f$ 的离散 $L^p$ 范数定义为 $norm(f)_(L^p(S)) = (sum_(x in S) norm(f(x))^p)^(1/p)$（$p > 0$），$p = infinity$ 时取上确界。当 $p >= 1$ 时它满足 Minkowski 不等式，并与计数测度下的 $L^p$ 范数一致。

以下设 $T > 0$，$s in bb(R)$。周期为 $T$ 的圆 Sobolev 空间 $H^s$ 由 Fourier 系数 $a_n$ 构成，范数由 $norm(a)_(H^s)^2 = sum_(n in bb(Z)) (1 + abs(n))^(2 s) abs(a_n)^2$ 给出。实值情形取 $T = 2 pi$：系数满足共轭对称条件 $a_(-n) = overline(a_n)$ 的元素构成实 Sobolev 空间 $H^s(bb(R))$，它是 $H^s(bb(C))$ 的闭实子空间，而 $H^0(bb(R))$ 与圆上的实 $L^2$ 等距同构。

#proposition[实值圆 Sobolev 空间的基本性质][设 $r <= t <= s$。包含映射 $H^s(bb(R)) arrow.r.hook H^t(bb(R))$ 连续，当 $t < s$ 时它是紧算子（Rellich 定理）；对任意 $epsilon > 0$ 存在 $C >= 0$ 使 $norm(u)_(H^t) <= epsilon norm(u)_(H^s) + C norm(u)_(H^r)$（Ehrling 不等式）。当 $s > frac(1, 2)$ 时，$H^s(bb(R))$ 可连续嵌入圆上的连续实值函数空间，并在逐点乘法下成为 Banach 代数，且成立 Leibniz 法则 $(u v)' = u' v + u v'$。]
#proof[范数比较来自权重关于 $s$ 的单调性，紧性由一致有界的系数族的对角线抽取得到，乘法则归结为 Fourier 系数的离散卷积估计。]

微分算子把第 $n$ 个系数乘以 $i n$，给出连续映射 $H^t -> H^s$（$s + 1 <= t$），并关于包含映射是斜自伴的；反射与平移是等距同构，而平移后的包含映射在算子范数下是 $C^1$ 的，其导数 Lipschitz 连续，并带有二阶 Taylor 余项估计。符号满足共轭对称与权重增长条件的 Fourier 乘子给出 $H^t -> H^s$ 的连续算子。经典的 $C^1$ 周期函数若其导数属于 $H^s$（$s >= 0$），则可提升为 $H^(s+1)$ 的元素；连续函数或 Lipschitz 函数与 $H^theta$ 元素的乘积仍留在 $H^theta$ 中（$0 < theta < 1$）。

#lemma[余切核的恒等式与界][设 $n >= 1$ 且 $sin(frac(y, 2)) != 0$，则
$ sin(n y) cot(frac(y, 2)) = 1 + 2 sum_(k=1)^(n-1) cos(k y) + cos(n y) $。
对 $0 < abs(y) <= pi$ 有 Jordan 界 $abs(cot(frac(y, 2))) <= frac(pi, abs(y))$，因而对一切整数 $n$ 有 $abs(frac(e^(-i n y) - 1, tan(frac(y, 2)))) <= pi abs(n)$，并且
$ frac(1, 2 pi) integral_(-pi)^pi frac(e^(-i n y) - 1, tan(frac(y, 2))) dif y = -i op("sgn")(n) $。]
#proof[第一式是 $sin(n y) cot(frac(y, 2))$ 的三角展开；Jordan 界来自正弦在原点附近的估计，由此该核在 $[-pi, pi]$ 上可积，积分值由展开逐项算出。]

#theorem[周期 Hilbert 变换与分数阶 Laplace 算子][设 $T > 0$，$s in bb(R)$。令 $cal(H) = -i P_(n > 0) + i P_(n < 0)$，其中 $P_(n > 0)$、$P_(n < 0)$ 为正、负频率投影。则 $cal(H)$ 是 $H^s$ 上的压缩算子，$cal(H)^2 a = -a + a_0$，并且 $chevron.l cal(H) a, b chevron.r_(H^s) = - chevron.l a, cal(H) b chevron.r_(H^s)$。对 $0 < alpha$ 与 $s + alpha <= t$，周期分数阶 Laplace 算子 $Lambda_T^alpha : H^t -> H^s$ 把第 $n$ 个系数乘以 $frac(2 pi abs(n), T)^alpha$，满足 $norm(Lambda_T^alpha a)_(H^s) <= frac(2 pi, T)^alpha norm(a)_(H^t)$ 与 $Lambda_T^alpha Lambda_T^beta = Lambda_T^(alpha + beta)$；$alpha = 1$ 时它是 Hilbert 变换的导数，$alpha = 2$ 时它是二阶导数的相反数。若 $s > frac(1, 2)$ 且 $s + 1 <= t$，则 $(cal(H) u)' u'$ 分解为纯正频率部分与纯负频率部分之和，其零模恒为零。]
#proof[两个算子都是 Fourier 乘子，范数估计与半群律由系数逐项比较得到；二次型恒等式由正负频率的分离得到。]

当 $s > frac(1, 2)$ 时，连续代表在区间上满足 $integral_(-pi)^pi abs(u(x))^2 dif x = 2 pi sum_(n in bb(Z)) abs(u_n)^2$；若 $u$ 为奇函数，则正负频率配对成收敛的正弦级数，并有 $integral_(-pi)^pi abs(u(x))^2 dif x = 4 pi sum_(n >= 1) abs(u_n)^2$。

#theorem[余切主值表示][设 $s > frac(3, 2)$，$u in H^s$ 周期为 $2 pi$。则对每个 $x$，
$ frac(1, 2 pi) integral_(-pi)^pi frac(u(x - y) - u(x), tan(frac(y, 2))) dif y = (cal(H) u)(x) $，
等价地 $frac(1, 2 pi) integral_0^pi frac(u(x - y) - u(x + y), tan(frac(y, 2))) dif y = (cal(H) u)(x)$，并且挖去 $(-epsilon, epsilon)$ 的对称截断积分在 $epsilon -> 0^+$ 时逐点收敛到 $(cal(H) u)(x)$。]
#proof[在单个 Fourier 模上，积分由余切核的积分值给出乘子 $-i op("sgn")(n)$，与谱定义一致；一般情形由线性性与空间中的逼近得到。]

称 $a$ 为实型、奇型或偶型的，若其系数分别满足 $a_(-n) = overline(a_n)$、$a_(-n) = -a_n$ 或 $a_(-n) = a_n$。当 $s > frac(1, 2)$ 时，这些条件在连续代表上分别对应于虚部恒为零、关于 $x mapsto -x$ 为奇函数或偶函数，奇型元素由正弦级数 $sum_(n >= 0) 2 i a_n sin(n x)$ 表示。在三角模上，$cal(H) cos(n x) = sin(n x)$，$cal(H) sin(n x) = -cos(n x)$（$n > 0$），而 $Lambda_(2 pi)^alpha$ 把 $sin(n x)$ 与 $cos(n x)$ 分别映为 $n^alpha sin(n x)$ 与 $n^alpha cos(n x)$。主值表示的奇异核不可绝对可积：周期奇方波在 $x = 0$ 处的对称截断积分等于 $frac(2, pi) log(sin(frac(epsilon, 2)))$，当 $epsilon -> 0^+$ 时趋于 $-infinity$。

#theorem[Nemytskii 复合算子的正则性][设 $s > frac(1, 2)$，$g : bb(R) -> bb(R)$。若 $s >= 2$ 且 $g in C^(ceil(s) + 1)(bb(R), bb(R))$，则复合算子 $N_g : u mapsto g(u)$ 在 $H^s(bb(R))$ 上处处 Fréchet 可微，其导数为乘法算子 $v mapsto g'(u) v$，并成立链式法则 $(g(u))' = g'(u) u'$；若 $g in C^(ceil(s) + n)$，则 $N_g$ 是 $C^n$ 映射，特别地 $g$ 光滑时 $N_g$ 光滑。此外，$N_g$ 在闭球上有界且局部 Lipschitz 连续。]
#proof[逐点恒等式先在光滑函数上由 Leibniz 法则与链式法则得到，再借闭球上一致的范数估计过渡到一般元素；一阶导数的表达式由 Bochner 积分形式的微积分基本定理给出，高阶可微性由此归纳。]
