== 密度的本质上确界与密度型不等式

设 $lambda$ 为 $bb(R)$ 上的 Lebesgue 测度。以下先固定密度的本质上确界这一贯穿全节的不变量，再依次讨论顺序统计量的边际密度、次水平集指示函数的稳定性、卷积下的单调性，以及密度与方差的不等式。

#definition[密度的本质上确界][设 $mu$ 为 $bb(R)$ 上的 Borel 测度，$frac(d mu, d lambda)$ 为其 Radon–Nikodym 导数。定义
$ D(mu) = op("ess sup")_lambda frac(d mu, d lambda) in [0, infinity] $
并记 $M(mu)$ 为 $D(mu)$ 的实值化，即 $D(mu) < infinity$ 时取其值，否则取 $0$。]

#theorem[本质上确界的性质][导数几乎处处不超过 $D(mu)$，反之导数的任何几乎处处上界都是 $D(mu)$ 的上界；$D(mu) = 0$ 当且仅当导数几乎处处为零，从而与 $lambda$ 互相奇异的测度（特别地零测度与任意 Dirac 测度）的本质上确界为零。若 $mu <= c dot lambda$，则 $D(mu) <= c$；若 $mu$ 绝对连续于 $lambda$，则 $mu <= D(mu) dot lambda$，因而对任意集合 $s$ 有 $mu(s) <= D(mu) lambda(s)$，实值形式同样成立。平移不改变 $D(mu)$；以 $c$ 伸缩时，$D(mu)$ 变为 $abs(c)^(-1) D(mu)$，而 $c = 0$ 时两侧均为零。]

#proof[前两条由本质上确界的定义直接得到，互相奇异的情形用 Lebesgue 分解。绝对连续性与测度比较给出集合上的估计；平移与伸缩情形只需对密度作变量代换。]

对加权测度 $p dot lambda$，$D(p dot lambda)$ 就是 $p$ 的本质上确界。若非负密度 $p$ 在 $(0, infinity)$ 上连续而在 $(-infinity, 0]$ 上为零，则 $D(p dot lambda)$ 等于 $p$ 在 $(0, infinity)$ 上的逐点上确界，有界时其值有限；对 $bb(R)$ 上连续的非负密度亦然。特别地，$(a, b]$ 上均匀分布的 $M$ 等于 $(b - a)^(-1)$。若有限 Borel 测度 $mu$ 的特征函数可积，则 Fourier 反演给出密度，且 $D(mu)$ 等于该密度的逐点上确界、为有限值，并有
$ M(mu) <= frac(1, 2 pi) integral_bb(R) norm(hat(mu)(t)) dif t $

在概率空间上，若实随机变量 $X$ 的分布具有 Lebesgue 密度，则 $D(P_X) > 0$，从而 $X$ 的方差非零。

#definition[顺序统计量的边际密度][设 $F$ 为分布函数，$f$ 为密度。$n$ 个独立同分布样本的第 $k$ 个顺序统计量（从 $0$ 计）的边际密度为
$ g_(n,k)(x) = (k + 1) binom(n, k + 1) F(x)^k (1 - F(x))^(n - k - 1) f(x) $
而 $k >= n$ 时取 $0$。]

#theorem[顺序统计量的密度公式][设概率测度 $mu$ 由非负 Lebesgue 密度 $f$ 给出，$F$ 为其分布函数。则独立同分布样本的第 $k$ 个顺序统计量的分布以 $g_(n,k)$ 为 Lebesgue 密度；函数 $g_(n,k)$ 非负、可测、可积，且在 $bb(R)$ 上的积分为 $1$。]

#proof[将“恰有 $k$ 个样本不超过 $x$、一个样本落在 $x$ 附近”的事件分解为 $binom(n, k+1)$ 个互斥情形并积分；非负性与可测性由表达式读出，积分为 $1$ 则因为它是概率测度的密度。]

#theorem[Avikainen 的次水平集不等式][设 $p > 0$，$X$ 与 $Y$ 为同一概率空间上的实随机变量，$X$ 的分布具有有界的 Lebesgue 密度。则对任意阈值 $x in bb(R)$，存在只依赖于 $p$ 与密度上界的常数 $C$，使
$ norm(1_(X <= x) - 1_(Y <= x))_(L^p) <= C norm(X - Y)_(L^p)^(frac(p, p + 1)) $
对 $x$ 取上确界即得一致形式；$p = 2$ 时有 Bochner 积分与 $L^2$ 范数两种等价表述。]

#corollary[分布函数的稳定性][在同一假设下，逐点有 $abs(F_X(x) - F_Y(x)) <= C norm(X - Y)_(L^p)^(frac(p, p + 1))$，取上确界即得 Kolmogorov 距离的估计；$p = 2$ 时指数为 $2/3$。]

#proof[对指示函数之差积分并用有界密度控制 $X$ 落在阈值附近的概率，在偏差的 $L^p$ 范数与该概率之间作权衡；逐点估计由对指示函数积分得到。指数 $p/(p+1)$ 是精确的：在 $(0, 1)$ 上均匀测度与 $Y_delta$（在 $[0, delta]$ 上取 $0$、其余取恒等）的例子中可见，任何更大的指数都被破坏；特别地不存在形如 $abs(F_X(0) - F_Y(0)) <= C norm(X - Y)_(L^2)$ 的一致 Lipschitz 估计。]

#theorem[卷积下的密度与单调性][设 $f : bb(R) -> [0, infinity]$ 几乎处处可测，$nu$ 为 $sigma$-有限 Borel 测度。则卷积 $(f dot lambda) * nu$ 绝对连续于 $lambda$，其密度在 $z$ 处取值为 $integral_y f(z - y) dif nu(y)$。若 $mu$ 绝对连续于 $lambda$，则 $mu * nu$ 仍绝对连续；若 $mu$ 有限而 $nu$ 为概率测度，则 $D(mu * nu) <= D(mu)$，实值形式同样成立。]

#proof[密度公式由卷积的定义与 Fubini 定理得到，绝对连续性随之而来；单调性则因卷积密度是 $f$ 的平移族的积分平均，故其本质上确界不超过 $f$ 的本质上确界。]

在随机变量语言中，若 $X$ 与 $Y$ 独立、$X$ 具有 Lebesgue 密度，则 $X + Y$ 也具有 Lebesgue 密度，且 $D(P_(X+Y)) <= D(P_X)$。若两个可积非负密度 $p, q$ 在 $(-infinity, 0]$ 上几乎处处为零，则其卷积密度在 $x > 0$ 处为 $integral_0^x p(x - y) q(y) dif y$，在 $x <= 0$ 处为零。

#theorem[Statulyavichus 的密度–方差不等式][若实随机变量 $X$ 的分布具有 Lebesgue 密度，则
$ frac(1, 12) <= D(P_X)^2 "Var"(X) $
在扩充实数值意义下成立；若 $X$ 平方可积且 $D(P_X) < infinity$，则实值形式成立。]

#proof[将密度按水平集作层叠表示，并用方差对密度的集中程度的约束估计本质上确界与方差之积。]

常数是最优的：每个非退化区间上的均匀分布都取等。标准正态分布的 $M$ 等于 $frac(1, sqrt(2 pi))$，其平方严格大于 $frac(1, 12)$；而 $0$ 处的 Dirac 测度不满足密度假设，其密度–方差乘积为 $0$，说明密度假设不可去掉。

#definition[对数凹密度的卷积、缩放与条件均值][对两个实值密度 $f, g$，定义其卷积密度为 $(f * g)(z) = integral_y f(z - y) g(y) dif y$；对 $c in bb(R)$，定义缩放密度为 $f_c (y) = abs(c)^(-1) f(y / c)$。对独立随机变量 $U, V$ 的密度 $f_U, f_V$，定义条件均值函数
$ m(w) = frac(integral_v (w - v) f_U (w - v) f_V (v) dif v, integral_v f_U (w - v) f_V (v) dif v) $
即 $U$ 在 $U + V = w$ 条件下的条件均值。]

一维对数凹密度具有完整的解析理论：尾部衰减、单峰性与 $L^1$ 变差性质都由对数凹性推出，且对数凹性在卷积与缩放下保持。Efron 定理说明条件均值函数 $m$ 与卷积密度的导数同号。
