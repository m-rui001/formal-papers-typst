== 完全椭圆积分、余弦积分、库仑波函数与复域 Gamma 函数族

对模 $abs(k) < 1$，Legendre 三角形式的完全椭圆积分定义为
$ K(k) = integral_0^(pi/2) frac(upright("d") theta, sqrt(1 - k^2 sin^2 theta)), quad E(k) = integral_0^(pi/2) sqrt(1 - k^2 sin^2 theta) upright("d") theta. $
被积函数在积分区间上具有正上下界，由此得到全部基本估计。

#theorem[完全椭圆积分的估计][
  对 $abs(k) < 1$ 有
  $ frac(pi, 2) <= K(k) <= frac(pi / 2, sqrt(1 - k^2)), quad frac(pi, 2) sqrt(1 - k^2) <= E(k) <= frac(pi, 2), quad E(k) <= K(k), $
  且 $K(k) > 0$。当 $k != 0$ 时上述不等式均严格。此外 $K$ 在 $(-1, 1)$ 上连续，并在半径 $c < 1$ 的对称闭区间上 Lipschitz 连续。
]

半整数阶环面 Legendre 函数 $frak(Q)_(n - 1/2)(chi)$ 在 $(1, infinity)$ 上可由 $K$ 与 $E$ 显式表出。

#theorem[零模与一阶模的求值][
  对 $chi > 1$ 令 $m = sqrt(frac(2, 1 + chi))$，则
  $ frak(Q)_(-1/2)(chi) = m K(m), quad frak(Q)_(1/2)(chi) = chi m K(m) - (1 + chi) m E(m). $
  特别地 $frac(upright("d"), upright("d") chi) frak(Q)_(-1/2)(chi) = - frac(m E(m), 2 (chi - 1)) < 0$，故 $frak(Q)_(-1/2)$ 在 $(1, infinity)$ 上严格递减。
]

修正余弦积分与余弦积分由
$ "Cin"(x) = sum_(n=0)^infinity frac((-1)^n x^(2(n+1)), 2(n+1)(2(n+1))!), quad "Ci"(x) = gamma + log abs(x) - "Cin"(x) $
给出，后一式对 $x != 0$ 成立而在 $x = 0$ 处取 $0$。级数对一切实数收敛，并可改写为双阶乘形式；它与积分表示
$ "Cin"(x) = integral_0^x frac(1 - cos t, t) upright("d") t $
一致。因此 $"Ci"'(x) = frac(cos x, x)$，$"Ci"$ 在正半轴上连续，在 $x -> 0^+$ 时趋于 $-infinity$，在 $x -> +infinity$ 时趋于 $0$，且
$ "Ci"(x) = lim_(R -> +infinity) lr(( - integral_x^R frac(cos u, u) upright("d") u )). $
其导数为 $"Cin"'(x) = frac(1 - cos x, x)$（在 $x = 0$ 处取 $0$）。反复分部积分给出渐近展开，例如 $abs("Ci"(x) - frac(sin x, x)) <= frac(2, x^2)$，八阶展开的余项满足 $abs(R_9(x)) <= frac(9!, x^9)$。

#theorem[正零点的分布与渐近][
  对每个 $k in bb(N)$，$"Ci"$ 在 $(k pi, k pi + pi/2)$ 内恰有一个零点 $c_k$，在后半周期上无零点；于是正零点恰为严格递增并趋于 $+infinity$ 的序列 $(c_k)_(k in bb(N))$，且 $c_k$ 与 $k pi$ 渐近等价。令 $t = k pi$，则 MacLeod 的七阶展开
  $ c_k = t + frac(1, t) - frac(16, 3 t^3) + frac(1673, 15 t^5) - frac(507746, 105 t^7) + cal(O)(t^(-9)) $
  成立。相邻零点之差不是常数，而沿 $x = k pi$ 有 $lim_(k -> infinity) ("Cin"(k pi) - log(k pi)) = gamma$。零点分布的证明依赖于半周期上的符号结构：$(-1)^k "Ci"$ 在 $(k pi, k pi + pi / 2]$ 上严格递增，且 $(-1)^(k+1) "Ci"(k pi) > 0$。
]

对 $L >= 0$、Sommerfeld 参数 $eta in bb(R)$ 及 $z > 0$，记库仑相位 $sigma_L(eta) = op("arg") Gamma(L + 1 + i eta)$。出射库仑波函数由 Laplace 积分给出：
$ u_L^+(eta, z) = frac(2^(L+1) e^(-i (sigma_L(eta) + L pi / 2)), norm(Gamma(L + 1 + i eta))) z^(L+1) e^(i z) integral_0^infinity e^(-2 z t) t^(L + i eta) (1 + i t)^(L - i eta) upright("d") t, $
入射波为其复共轭，而 $u_L^+ = e^(-i sigma_L(eta)) (G_L + i F_L)$ 给出正则与不规则库仑函数；零电荷情形有 $u_0^+(0, z) = e^(i z)$。

#theorem[库仑微分方程与大自变量渐近][
  $u_L^+(eta, z)$ 在正半轴上二阶可微，满足
  $ -frac(upright("d")^2, upright("d") z^2) u_L^+(eta, z) + lr((frac(2 eta, z) + frac(L(L+1), z^2) - 1)) u_L^+(eta, z) = 0. $
  当 $z -> +infinity$ 时
  $ u_L^+(eta, z) = e^(i (z - eta ln(2 z) - L pi / 2)) + cal(O)(z^(-1)), quad frac(upright("d"), upright("d") z) u_L^+(eta, z) = i u_L^+(eta, z) + cal(O)(z^(-1)), $
  特别地 $u_L^+$ 有界且最终不为零，其对数导数趋于 $i$。沿 $z = P R$ 的重标度以及半整数阶 Riccati–Hankel 函数 $h_(k+3/2)^+(z) = u_(k+3/2)^+(0, z)$ 有相应的方程与渐近式。
]

#theorem[双伽马差与 Euler Beta 函数的有理界][
  对 $a, b > 0$，
  $ psi(b) - psi(a) = sum_(k=0)^infinity frac(b - a, (a + k)(b + k)). $
  当 $x > 0$ 且 $0 < s < 1$ 时 $frac(1 - s, x + s) < psi(x + 1) - psi(x + s)$，当 $s > 1$ 时不等号反向；以部分和加尾项迭代可改进此界。对 $x, y in (0, 1]$，
  $ frac(x + y - x y, x y) <= B(x, y) <= frac(x + y, x y (1 + x y)), $
  且下界取等当且仅当 $x = 1$ 或 $y = 1$；在开正方形上另有 Alzer 的严格有理上界。
]

多伽马函数方面，$lim_(x -> 0^+) x^(m+1) psi^((m))(x) = (-1)^(m+1) m!$，而 Turán 比
$ R_n(x) = frac((psi^((n+1))(x))^2, psi^((n))(x) psi^((n+2))(x)) $
在正半轴上严格递减，值域恰为 $(frac(n, n+1), frac(n+1, n+2))$；其依据是权重之比严格递增时 Laplace 变换之比严格递增。Yang 的对数逼近
$ cal(L)(x, a) = frac(1, 90 a^2 + 2) log lr((x^2 + x + frac(3 a + 1, 3))) + frac(45 a^2, 90 a^2 + 2) log lr((x^2 + x + frac(15 a - 1, 45 a))) $
对 $x$ 的一阶与二阶导数皆为有理函数，且关于参数 $a$ 严格递减。临界参数满足
$ frac(1, 15) < frac(2, 5) < a_3 < a_2 < a_1 < frac(4, 5), quad a_1 = frac(40 + 3 sqrt(205), 105), $
并且对 $x > 0$ 有
$ cal(L)_x(x, a_1) < psi^((1))(x + 1) < cal(L)_x(x, a_2); $
两端都是最佳可能的：左端不等式对所有 $x > 0$ 成立当且仅当 $a_1 <= a$，右端不等式对所有 $x > 0$ 成立当且仅当 $a <= a_2$。

复域指数对是满足 $a - a' in bb(Z)$ 的 $(a, a') in bb(C)^2$，其加法构成群 $Lambda subset.eq bb(C)^2$。记实权 $floor(bold(a)) = frac(op("Re")(a + a'), 2)$，幂函数
$ z^bold(a) = abs(z)^((a + a') / 2) lr((z / norm(z)))^(a - a') $
在 $z = 0$ 处取 $0$。它对底数的乘除与指数的加法均为同态，模为 $norm(z)^(2 floor(bold(a)))$，在穿孔平面上连续且可测；固定底数时它关于指数的复参数是全纯的，而乘以非零复数时 Lebesgue 积分具有伸缩不变性。相应的 Gamma 函数 $Gamma^bb(C)(bold(a))$ 亚纯，在四个整数象限上分段由经典 Gamma 商定义，使可去的 $infinity / infinity$ 型奇点得以消除；它满足移位恒等式与反射恒等式，对共轭不变，并在 $0 < floor(bold(a)) < 1$ 时等于 Gaussian 正则化积分当阻尼趋于零时的极限。

#theorem[复域 Beta 函数与 Dirichlet 积分][
  令 $bold(a), bold(b)$ 为复域指数对。Beta 被积函数在 $bb(C)$ 上可积当且仅当 $0 < floor(bold(a))$、$0 < floor(bold(b))$ 且 $floor(bold(a) + bold(b)) < 1$，此时
  $ B^bb(C)(bold(a), bold(b)) = frac(1, pi) integral_(bb(C)) z^(bold(a) - bold(1)) (1 - z)^(bold(b) - bold(1)) upright("d") z = frac(Gamma^bb(C)(bold(a)) Gamma^bb(C)(bold(b)), Gamma^bb(C)(bold(a) + bold(b))). $
  一般地，$n$ 维 Dirichlet 被积函数可积当且仅当每个坐标权为正且总权小于 $1$，此时
  $ integral_(bb(C)^n) product_(j=1)^n t_j^(bold(a)_j - bold(1)) lr((1 - sum_(j=1)^n t_j))^(bold(a)_(n+1) - bold(1)) upright("d") t = pi^n frac(product_(j=1)^(n+1) Gamma^bb(C)(bold(a)_j), Gamma^bb(C)(sum_(j=1)^(n+1) bold(a)_j)). $
  两者都在共轭下不变，并满足平移与伸缩下的卷积恒等式；实权情形下取值为正实数，而非整数自旋的例子给出与经典 Gamma 商一致的具体数值。
]

#proof[
  可积性条件的充分性由各坐标超平面附近的幂函数模的估计给出，必要性则由被积函数在这些超平面上的爆破得到；Gamma 商求值先在 Gaussian 阻尼下计算多项式–Gaussian 型积分，再令阻尼趋于零。
]
