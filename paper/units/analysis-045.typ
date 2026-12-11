== 外微分代数、Gevrey 截断函数、全局反函数与模糊数

设 $E$ 为实半赋范空间。$E$ 上取值于 $bb(R)$ 的连续交错 $k$-形式全体记作 $Omega^k(E)$，其直和 $A(E) = plus.o.big_(k in bb(N)) Omega^k(E)$ 关于楔积成为 $bb(N)$-分次结合代数；偶次齐次部分构成交换子代数 $A_"ev"(E)$。元素由其各次齐次分量唯一确定，且对齐次形式有 $phi and psi = (-1)^(k l) psi and phi$，外微分满足分次 Leibniz 法则
$ upright("d")(phi and psi) = upright("d")phi and psi + (-1)^k phi and upright("d")psi. $
把各齐次分量截断到次数小于 $N$ 即得截断外微分，它在齐次形式上与外微分一致并满足同样的分次 Leibniz 法则，偶次左因子时符号为正；逐元素作用还使它与矩阵的迹及矩阵乘积相容。$bb(R)^2$ 上坐标一形式 $dif x$、$dif y$ 的反对易性说明 $A(bb(R)^2)$ 非交换。

几何实数域 $bb(R)(G) = (0, infinity)$ 以普通乘法为加法，乘法由对数共轭给出；几何复数域 $bb(C)(G)$ 是 $bb(C) without \{0\}$ 的指数覆盖。几何绝对值 $abs(x)^G = max(x, x^(-1))$ 满足三角不等式并对几何乘法可乘；几何范数等于 $1$ 当且仅当该数为零，故几何收敛等价于复坐标的通常收敛。交换群 $A$ 的序列上前向差分 $(Delta x)_k = x_k - x_(k+1)$ 的 $m$ 次迭代满足二项展开
$ (Delta^m x)_k = sum_(nu=0)^m (-1)^nu binom(m, nu) x_(k+nu), $
并有望远镜求和 $sum_(i=a)^(b-1) (Delta^(m+1) x)_i = Delta^m x_a - Delta^m x_b$；当 $d < m$ 时 $Delta^m (k |-> k^d) = 0$。

#definition[Gevrey 类][设 $s in bb(R)$。函数 $f : bb(R) -> bb(R)$ 属于一致 Gevrey 类 $s$，若 $f in C^infinity(bb(R))$ 且存在 $C > 0$，使
$ abs(f^(n)(x)) <= C^(n+1) (n!)^s $
对一切 $n$ 与 $x$ 成立。]

Gevrey 类对线性运算、平移与伸缩封闭；当 $s >= 1$ 时对逐点乘法封闭，当 $s >= 0$ 时对求导封闭。标准的指数拼接函数 $theta$ 属于 Gevrey 类 $2$，且 $abs(theta^(n)(x)) <= 9^(n+1) (n!)^2$；于是 $rho(x) = theta(x) theta(1-x)$ 是支集在 $[0,1]$ 内的 Gevrey-$2$ 截断函数，其全积分为正。将其累积积分归一化得到光滑台阶函数，两个台阶函数之差给出支集在 $[0,2]$ 内的单位分解生成元 $omega$，其整数平移满足
$ sum_(m in bb(Z)) omega(x - m) = 1, quad sum_(m in bb(Z)) omega^(k)(x - m) = 0 quad (k >= 1). $

#theorem[尺度恢复与四边缘核][设 $phi$ 是支集在 $[-1/2, 1/2]$ 内的奇 Gevrey-$2$ 三次函数，$phi'''(0) = -1$。则对一切 $t != 0$，
$ integral_0^infinity phi^(4)(t/a) / a^2 dif a = 1/t. $
由 $omega$ 与 $phi$ 构造的二元核 $W(X, S) = product_(j=0)^3 (partial_S - j partial_X) lr([ omega(X) phi(S) ])$ 光滑且紧支集于 $[0,2] times [-1/2, 1/2]$，沿四条斜线的边缘积分恒为零，整数平移和为 $sum_(m in bb(Z)) W(x - m, s) = phi^(4)(s)$，并且对一切 $x in bb(R)$、$t != 0$ 有
$ integral_0^infinity sum_(m in bb(Z)) W(x/a - m, t/a) / a^2 dif a = 1/t. $]

#proof[边缘积分的消失来自生成元导数平移和的恒等式与对 $S$ 的分部积分，整数平移和则由单位分解的望远镜求和得到；尺度恢复由变量代换 $a |-> t/a$ 推出。]

反复分部积分表明，紧支集 Gevrey-$2$ 函数的 Fourier 变换及其逆变换均次指数衰减，即存在 $C_1, c_1 > 0$ 使 $norm(hat(f)(xi)) <= C_1 exp(-c_1 sqrt(abs(xi)))$。伸缩与迭代自卷积可提高衰减指数；把归一化截断函数与频率侧平台的特征函数卷积再取逆变换，即得光滑可积的频率截断 $psi$，其 Fourier 变换在 $abs(xi) <= 1$ 上为 $1$、在 $abs(xi) > 2$ 上为 $0$，且 $norm(psi(x))$、$norm(psi'(x))$ 不超过 $C exp(-sqrt(abs(x)))$。中心偶截断函数的归一化自卷积是支集在 $[-1, 1]$ 内的非负偶函数 $eta$，其 Fourier 变换
$ hat(eta)(t) = frac(1, 2 pi) integral_(bb(R)) eta(u) cos(t u) dif u $
非负且满足同样的衰减，Fourier 反演成立。指数倾斜 $tilde(eta)(u) = exp(-u) eta(u)$ 给出筛常数 $c_"sieve" = integral_0^infinity tilde(eta)'(u)^2 dif u >= 1$ 与二元核
$ K(t, t') = frac((1 + i t)(1 + i t'), 2 + i(t + t')) hat(eta)(t) hat(eta)(t'), $
其实部处处非负，平移积分的模不超过 $c_"sieve"$。

设 $E$、$F$ 为非平凡赋范域 $bb(K)$ 上的赋范空间。映射 $f : E -> F$ 称为全局 $C^n$ 微分同胚，若它及其双侧逆都是 $C^n$ 的；此时若 $n >= 1$，则 $D f(x)$ 是连续线性同构，其逆为 $D(f^(-1))(f(x))$。

#theorem[全局反函数定理][设 $bb(K) in \{bb(R), bb(C)\}$，$E$ 完备，$n >= 1$。若 $f in C^n(E, F)$ 的 Fréchet 导数处处可逆，且其逆算子范数在 $E$ 上一致有界，则 $f$ 是全局 $C^n$ 微分同胚。]

#proof[局部反函数定理给出局部 $C^n$ 微分同胚；一致逆导数界保证像集既开又闭，并使路径可逐步提升，从而 $f$ 为双射，逆映射的正则性由局部到整体准则给出。]

若 $L$ 是连续线性同构，$g$ 是 $K$-Lipschitz 的且 $K norm(L^(-1)) < 1$，则 $x |-> L x + g(x)$ 是全局同胚；在 $E$ 完备且 $g in C^n$ 时它是全局 $C^n$ 微分同胚。特别地，若 $norm(D f(x) - L) <= c$ 且 $c norm(L^(-1)) < 1$，则 $f$ 是全局 $C^n$ 微分同胚。有限维时，$C^n$ 局部微分同胚为全局微分同胚、为紧原像映射、为有界集的原像有界，三者等价。

#definition[模糊数][实模糊数是隶属函数 $mu : bb(R) -> [0, 1]$，它归一化、模糊凸、上半连续，且零水平集为紧集。]

水平集 $[X]^alpha = lr(\{ t in bb(R) | mu(t) >= alpha \})$ 是闭集，随 $alpha$ 增大而缩小。下端点 $X^minus(alpha) = inf [X]^alpha$ 与上端点 $X^plus(alpha) = sup [X]^alpha$ 满足 $[X]^alpha = [X^minus(alpha), X^plus(alpha)]$，其中 $X^minus$ 单调递增、$X^plus$ 单调递减且左连续。隶属函数由水平集族按 $mu(t) = sup lr(\{ alpha in (0, 1] | t in [X]^alpha \})$ 恢复，故水平集族或两族端点函数唯一确定模糊数。

#theorem[Goetschel–Voxman 刻画][设 $u$ 在 $[0, 1]$ 上单调递增，$v$ 在其上单调递减，$u(1) <= v(1)$，$u$、$v$ 在 $(0, 1]$ 上左连续且 $u$ 在 $0$ 处右连续。则存在唯一的模糊数 $X$，使 $[X]^alpha = [u(alpha), v(alpha)]$ 对一切 $alpha in [0, 1]$ 成立。]

#proof[由端点函数直接定义隶属函数并验证归一化、模糊凸性与上半连续性；唯一性即水平集族的唯一性。]

加法、数乘、取负、减法与区间乘法都逐层由端点函数重建，清晰嵌入保持加法、取负与数乘。模糊数关于 Minkowski 加法构成交换幺半群但不是群，右分配律只在非负标量构成的凸锥上成立；三角模糊数在加法、取负、减法与数乘下仍为三角模糊数。

#proposition[上确界 Hausdorff 距离][在模糊数上令
$ d(X, Y) = sup_(alpha in [0, 1]) max(abs(X^minus(alpha) - Y^minus(alpha)), abs(X^plus(alpha) - Y^plus(alpha))). $
则 $d$ 是度量，且 $d(c X, c Y) = abs(c) d(X, Y)$；Minkowski 加法与减法在每个变元上都是 $1$-Lipschitz 的，清晰嵌入是等距嵌入。]

#proof[逐层距离即闭区间在 $bb(R)$ 中的 Hausdorff 距离，端点上的三角不等式与齐次性取上确界后保持；$1$-Lipschitz 性由端点的加法性得到。]
