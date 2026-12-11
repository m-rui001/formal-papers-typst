== 特殊函数选讲：连续性、渐近与椭圆函数

设 $f : bb(R) -> bb(R)$ 是 Thomae 函数：它在既约分数 $p/q$（$q>0$）处取 $f(p/q) = 1/q$，在无理点取 $0$。

#theorem[连续性与不可微性][函数 $f$ 满足 $0 <= f <= 1$；它在 $x$ 处连续当且仅当 $x$ 为无理数，并且它在 $bb(R)$ 上处处不可微。]

#proof[在无理点附近，分母不超过给定上界的有理数只有有限个，它们与该点的距离有正下界；在有理点，趋近它的无理数列使函数值恒为 $0$，而分母有界的既约分数却使函数值不趋于 $0$。不可微性则由有理点处无界的差商与无理点处的振动对比得到。]

与之相映的是 Weierstrass 余弦级数：对 $abs(a) < 1$ 与任意 $b$，
$ W_(a,b)(x) = sum_(n=0)^infinity a^n cos(b^n pi x) $
由 Weierstrass 判别法在 $bb(R)$ 上一致收敛，故处处连续且 $abs(W_(a,b)(x)) <= 1/(1-abs(a))$；若 $b$ 为奇自然数、$0<a<1$ 且 $a b > 1 + 3 pi / 2$，则它在每一点都不可微。

正弦与余弦的 Maclaurin 截断多项式给出交错界。例如当 $k$ 为偶数、$0 <= t$ 且 $t^2 <= (2k+2)(2k+3)$ 时，
$ sum_(i<k) (-1)^i t^(2i+1)/(2i+1)! <= sin t, $
奇数项截断给出反向的严格不等式，余弦的情形及其变体同理。正切的 Maclaurin 系数可写成
$ c_n = 2(2^(2n+2)-1)/pi^(2n+2) "zeta"(2n+2) = (-1)^n B_(2n+2) (16^(n+1)-4^(n+1))/(2n+2)!, $
它们恒为正并满足 $c_n <= 4/3 (2/pi)^(2n)$；正切级数的收敛半径恰为 $pi/2$，而余切与正弦平方倒数的有理部分在 $0<abs(x)<2pi$ 上有相应的 Bernoulli 展开。归一化的正切基数函数 $"tanc"(z) = tan z / z$ 在每个不含极点的分支区间上严格单调，并在每个非零分支上取遍全体实数，因而有连续的分支反函数。

另一类结果是带奇异性的积分。经典的 Dirichlet 积分给出
$ integral_0^infinity sin(k x)/k dif k = pi/2 op("sgn")(x), $
而绕 $k=K$（$K>0$）的 Cauchy 主值满足
$ op("pv") integral_0^infinity (k sin(k x))/(k^2-K^2) dif k = pi/2 cos(K x) op("sgn")(x), quad op("pv") integral_0^infinity cos(alpha k)/(k^2-K^2) dif k = -(pi sin(alpha K))/(2K) op("sgn")(alpha). $
证明的要点是把奇核的奇点 $k=K$ 平移到原点，使两支平移核在 $k=0$ 处的奇性相互抵消，从而归结为 Dirichlet 积分；偶次极点则没有主值。

对 $s, x in bb(R)$ 记上不完全 Gamma 函数为 $"Gamma"(s,x) = integral_(max(x,0))^infinity t^(s-1) e^(-t) dif t$，并在 $s>0$ 时令 $Q(s,x) = "Gamma"(s,x)/"Gamma"(s)$。

#theorem[互补关系、递推与导数][设 $s>0$，则对一切 $x in bb(R)$ 有 $gamma(s,x) + "Gamma"(s,x) = "Gamma"(s)$，从而 $P(s,x)+Q(s,x)=1$；当 $x>=0$ 时 $"Gamma"(s+1,x) = s "Gamma"(s,x) + x^s e^(-x)$。对任意实 $s$ 与 $x>0$，$x |-> "Gamma"(s,x)$ 可微，导数为 $-x^(s-1)e^(-x)$；且对 $c>0$、$a>=0$ 有 $integral_a^infinity t^(s-1)e^(-c t) dif t = c^(-s)"Gamma"(s, c a)$。]

#proof[对定义式分部积分即得递推与 Laplace 尾积分，导数公式由对积分下限求导得到。]

复 Gamma 函数在竖直线上的行为由精确恒等式 $abs(b) abs("Gamma"(b i))^2 = pi / sinh(pi abs(b))$（$b != 0$）控制；当 $abs(b) -> infinity$ 时，对每个实 $a$ 有
$ abs("Gamma"(a+b i)) / (sqrt(2 pi) abs(b)^(a-1/2) e^(-pi abs(b)/2)) -> 1, $
从而 Gamma 商满足 $abs("Gamma"(a_1+b i)/"Gamma"(a_2+b i)) / abs(b)^(a_1-a_2) -> 1$，并在任意紧竖直带上有统一的双边比较界。又当 $op("Re") a > 0$、$op("Re") b > 0$ 时，
$ integral_(-infinity)^infinity "Gamma"(a+x i)"Gamma"(b-x i) dif x = 2 pi "Gamma"(a+b)/2^(a+b). $
Watson 的 Gamma 比函数 $chi(p) = sqrt(pi) "Gamma"(p/2+1)/"Gamma"((p+1)/2)$ 在 $(-1,infinity)$ 上严格递增，并在 $p>0$ 时满足 $sqrt(pi/2 (p+1/2)) < chi(p) < sqrt(pi/2 (p+2/pi))$；结合 Euler 的三角 Beta 积分
$ integral_0^(pi/2) sin^alpha theta cos^beta theta dif theta = "Gamma"((alpha+1)/2)"Gamma"((beta+1)/2)/(2"Gamma"((alpha+beta+2)/2)) $
可得正弦幂积分的精确值 $q integral_0^(pi/2) sin^(q-1) alpha dif alpha = chi(q)$。

#definition[椭圆函数][设 $Lambda = bb(Z) omega_1 + bb(Z) omega_2$ 是复平面中的格。若 $f$ 在 $bb(C)$ 上亚纯且以 $Lambda$ 的每个元素为周期，则称 $f$ 为 $Lambda$-椭圆函数。]

#theorem[表示定理][整的椭圆函数必为常数。每个偶椭圆函数都是 $"wp"(z)$ 的有理函数，而任意椭圆函数可唯一地写成 $R_1("wp"(z)) + "wp"'(z) R_2("wp"(z))$，其中 $R_1, R_2$ 为有理函数。]

三个半周期 $omega_1/2$、$omega_2/2$、$(omega_1+omega_2)/2$ 是 $"wp"'$ 模格的全部零点，其像 $e_1,e_2,e_3$ 给出分解
$ 4X^3 - g_2 X - g_3 = 4(X-e_1)(X-e_2)(X-e_3), $
并满足 $e_1+e_2+e_3=0$ 与 $g_2^3-27g_3^2 = 16((e_1-e_2)(e_2-e_3)(e_3-e_1))^2$。在双纽线格 $bb(Z)+bb(Z)i$ 上有 $g_3=0$，其 $j$ 不变量为 $1728$。Weierstrass 的 $"sigma"$ 函数可写成半格上的标准乘积
$ "sigma"(z) = z product_(l in Lambda^+) (1 - z^2/l^2) exp(z^2/l^2) = z product_(l in Lambda without {0}) (1 - z/l) exp(z/l + z^2/(2l^2)); $
它是奇整函数，零点恰为格点，在格点之外满足 $"sigma"'(z) = "zeta"(z)"sigma"(z)$，沿格点平移时带有指数型拟周期性，并满足 Riemann 三项加法恒等式。相应地，$"zeta"$ 有加法定理与倍角公式，而 $"wp"$ 的差可用 $"sigma"$ 的商表示。

最后，零平衡的 Gauss 超几何函数在 $x -> 1^-$ 时以 $-log(1-x)$ 的速度发散，其余项为 $O((1-x)log(1-x))$。Whittaker 函数 $M_(kappa,mu)$ 与 $W_(kappa,mu)$ 满足 Whittaker 微分方程与 $W_(kappa,-mu)=W_(kappa,mu)$，且 $W_(kappa,mu)(x) ~ e^(-x/2)x^kappa$。Wright 函数 $W_(lambda,mu)(z)=sum_n z^n/(n!"Gamma"(lambda n+mu))$ 在 $op("Re") lambda > -1$ 时为整函数并满足 $W'_(lambda,mu) = W_(lambda,lambda+mu)$。Theodorsen 函数的值落在圆盘 $abs(C(s)-1/2)<1/2$ 内；当阶数之和为零且三个频率构成三角形时，三重 Bessel 积分可由三角形的角显式表出，例如 $integral_0^infinity r J_0(r)^3 dif r = 2/(pi sqrt(3))$。
