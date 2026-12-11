== 特殊函数：双曲正割、sinc、Stirling 渐近与共形积分

设 $s(x) = sin x / x$，$s(0) = 1$。对每个 $n >= 1$ 与 $m in bb(N)$，函数 $x |-> abs(x)^m (cosh x)^(-n)$ 在 $bb(R)$ 上可积，故带权矩与 Fourier 积分都有定义。分部积分给出 $integral_(bb(R)) tanh x (cosh x)^(-n) e^(i k x) dif x$ 与 $integral_(bb(R)) (cosh x)^(-n) e^(i k x) dif x$ 之间的递推式，由此可逐次求出各次幂的闭式。

#theorem[双曲正割幂的 Fourier 变换与导数的平方范数][
  对一切 $k in bb(R)$，
  $ integral_(bb(R)) (cosh x)^(-1) e^(i k x) dif x = pi / cosh(pi k / 2) $；
  当 $k != 0$ 时，
  $ integral_(bb(R)) (cosh x)^(-2) e^(i k x) dif x = pi k / sinh(pi k / 2) $。
  对每个整数 $n >= 1$，
  $ integral_(bb(R)) lr([ (dif^(n-1))/(dif t^(n-1)) (cosh t)^(-2) ]^2) dif t = (-1)^(n-1) 2^(2n+1) B_(2n) $，
  其中 $B_(2n)$ 为 Bernoulli 数。特别地，$integral_(bb(R)) (cosh t)^(-4) dif t = 4/3$，$integral_(bb(R)) x^2 (cosh x)^(-1) dif x = pi^3/4$。
]

#proof[前两个积分由留数计算得到；后一个等式把 $(cosh t)^(-2)$ 的 Fourier 变换在原点的各阶导数与 Bernoulli 数的 Euler 公式相比较。]

半直线上的余弦反演恢复函数本身：$integral_0^infinity cos(q x) / cosh(pi q / 2) dif q = (cosh x)^(-1)$。

函数 $s$ 在 $[-pi, pi]$ 上非负，在 $[0, pi]$ 上严格递减，其导数在 $(0, pi)$ 上等于 $(x cos x - sin x)/x^2$ 且严格为负。于是若 $0 <= delta <= pi/2$ 且 $abs(x) <= pi - 2 delta$，则 $s(pi - 2 delta) <= s(x)$；在 $[-pi, pi]$ 上还有 $s(u) <= exp(-u^2/6 - u^4/180)$，而在 $abs(u) >= pi$ 时 $abs(s(u)) <= 1/4$。

#theorem[sinc 的 $L^p$ 估计][
  对每个 $p >= 2$，
  $ integral_(bb(R)) abs(sin u / u)^p dif u <= pi sqrt(2/p) $，
  且 $integral_(bb(R)) (sin u / u)^2 dif u = pi$。当 $p = 1$ 时积分发散，并且存在 $p in (1, 2)$ 使反向不等式成立。
]

#proof[把积分按 $pi$ 的整数倍分块，用上述锥形下界与指数包络逐块估计，再与 $L^2$ 恒等式比较。]

Euler 的余切级数 $1/x - pi cos(pi x)/sin(pi x) = sum_(k=0)^infinity 2 zeta(2k+2) x^(2k+1)$（$0 < abs(x) < 1$）逐项积分后给出 $ -log(sin x / x) = sum_(k=0)^infinity frac(zeta(2k+2), k+1) (x/pi)^(2k+2) $（$abs(x) < pi$）；在 $x = pi$ 处该级数与调和级数比较而发散，故收敛域不能放宽。

#definition[Binet 核与 Binet 积分][
  设 $K(t) = frac(1/2 - 1/t + 1/(e^t - 1), t)$（在 $t = 0$ 处取值 $0$），并对 $w > 0$ 定义
  $ mu(w) = integral_0^infinity K(t) e^(-w t) dif t $。
]

在 $t > 0$ 上有部分分式展开 $K(t) = sum_(n=0)^infinity 2/(t^2 + (2 pi (n+1))^2)$，因而 $0 < K(t) < 1/12$；其偶 Bernoulli 截断余项严格变号，且绝对值小于首个略去项。

#theorem[Binet 第一公式与 Robbins 界][
  对 $w > 0$，
  $ log Gamma(w) = (w - 1/2) log w - w + log(2 pi)/2 + mu(w) $，且 $0 < mu(w) < 1/(12 w)$。
  若 $n >= 1$ 为整数，则 $n! = sqrt(2 pi n) (n/e)^n e^(mu(n))$，并且
  $ 1/(12 n + 1) < mu(n) < 1/(12 n) $，
  $ abs(e^(mu(n)) - (1 + 1/(12 n))) <= 1/(72 n^2) $。
]

#proof[将部分分式展开代入 Laplace 积分并利用余项的变号性即得第一式；整点处的界由函数方程 $mu(w) - mu(w+1) = (w + 1/2) log((w+1)/w) - 1$ 归纳得到。]

由此得到 Gamma 函数在正半轴上的连续 Stirling 界 $sqrt(2 pi) t^(t-1/2) e^(-t) < Gamma(t) < sqrt(2 pi) t^(t-1/2) e^(-t) e^(1/(12 t))$。在复平面的扇形 $abs(op("arg") s) <= pi - delta$ 内，$log Gamma(s)$ 与其 Bernoulli 截断之差被 $C_(N, delta) norm(s)^(-N)$ 控制，$N$ 任意；带位移的 Appell 型展开在紧位移集上一致，而以 $log u$ 表达的位移乘法近似在上半平面有 $O(norm(u)^(-1))$ 的误差。

在 $bb(R)^D$ 上，Euclid 反演 $I(x) = norm(x)^(-2) x$ 是对合，其变量替换的 Jacobi 因子为 $norm(z)^(-2D)$。因此两点 Riesz–Schwinger 卷积积分在 $0 < a_1, a_2 < D/2$ 且 $a_1 + a_2 > D/2$ 时可积并可精确求值，而三点星三角积分在 $0 < a_i < D/2$ 且 $sum_i a_i = D$ 时可积并取闭式；例如三维且 $a_1 = a_2 = a_3 = 1$ 时其值为 $pi sqrt(pi) / (norm(x_1 - x_2) norm(x_1 - x_3) norm(x_2 - x_3))$。

#theorem[Selberg 积分与 Dixon 交错积分][
  设 $M in bb(N)$，$a, b > 0$，$c >= 0$。Selberg 被积函数在 $[0, 1]^M$ 上可积，其积分可表为 Gamma 函数值的乘积；特别地
  $ integral_([0,1]^2) abs(x_1 - x_0)^2 dif x = 1/6 $。
  对严格递增的结点 $a_0 < ... < a_n$ 与正参数 $s_0, ..., s_n$，Dixon 交错积分在开箱 $product_(i=0)^(n-1) (a_i, a_(i+1))$ 上可积并可精确求值。
]

#proof[两种积分都借助 Lagrange 插值与 Cauchy 行列式构造的微分同胚，化归为 Gamma 与 Beta 积分的乘积。]

其余特殊函数的结果可概括如下。实 Rogers 双重对数满足 Euler 反射公式、Landen 变换与五项函数方程，并取到 $L(1/2) = pi^2/12$ 与 $L((sqrt(5)-1)/2) = pi^2/10$。Hurwitz–Lerch 超越函数在割平面 $bb(C) without [1, infinity)$ 上有幂级数与 Laplace–Mellin 积分表示，关于 $s$ 整纯，并满足 $q$ 重分配恒等式。Steen 的 Mellin–Barnes 函数在水平带内全纯，其 Mellin 变换为 Gamma 乘积。缩放 Wright 函数有 Hankel 围道表示、关于 $s$ 的任意阶指数衰减以及 Laplace 变换。缩放余误差函数 $E(x) = (2/sqrt(pi)) e^(x^2) integral_x^infinity e^(-t^2) dif t$ 满足 $E'(x) = 2x E(x) - 2/sqrt(pi)$，严格递减且严格凸，并有 Komatsu 的两侧代数界。Bessel 函数的 Schläfli 积分表示与 van der Corput 振荡积分估计、sinh 型窗函数的 Bessel Fourier 变换及其指数尾衰减、softmax 的 Jacobi 界与 $1/2$-Lipschitz 性、三次 Hermite 阶梯函数与缩放 softplus 的逼近界、logistic 函数的 $1/4$-Lipschitz 性、双指数平滑 Heaviside 与平滑取整近似的逐点收敛、双曲正弦积分的 Taylor 余项界，也都属于同一类精确估计。
