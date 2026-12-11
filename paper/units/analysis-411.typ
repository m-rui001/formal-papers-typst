== 变形指数函数、朗伯 W 函数与分数阶核

设 $kappa in bb(R)$ 为变形参数。

#definition[Kaniadakis 变形指数与变形对数][
  变形指数与变形对数分别定义为
  $
    "exp"_kappa (y) = cases(exp y & "若" kappa = 0, lr(( sqrt(1 + kappa^2 y^2) + kappa y ))^(1 / kappa) & "若" kappa != 0),
  $
  $
    "ln"_kappa (x) = cases(ln x & "若" kappa = 0, (x^kappa - x^(-kappa)) / (2 kappa) & "若" kappa != 0).
  $
]

#theorem[变形指数函数的解析性质][
  对每个 $kappa$，$"exp"_kappa$ 是 $bb(R)$ 到 $(0, infinity)$ 的严格递增光滑双射，逆映射为 $"ln"_kappa$，且
  $"exp"_kappa (0) = 1$，$"exp"_kappa (-y) = ("exp"_kappa (y))^(-1)$，$"exp"_kappa (-kappa) = "exp"_kappa$。其导数为
  $ (upright("d") / upright("d") y) "exp"_kappa (y) = "exp"_kappa (y) / sqrt(1 + kappa^2 y^2) $，
  并满足幂律 $"exp"_kappa (y)^r = "exp"_(kappa / r) (r y)$（$r != 0$）。
]

#proof[
  把根式写成 $sqrt(1 + kappa^2 y^2) + kappa y = exp(op("arsinh")(kappa y))$，两族函数即化为双曲函数与普通指数的复合；单调性、求导公式以及 $kappa -> 0$ 时退化为 $exp$ 与 $ln$ 的极限随之得到。
]

变形指数函数在 $0$ 处的 $n$ 阶导数等于 $product_(j=1)^(n-1) (1 - (2 j - n) kappa)$，相应的 Taylor 级数在 $(kappa y)^2 < 1$ 时收敛。对数一侧满足乘法型加法律与对称积分表示，但该加法律在负数处失效。

朗伯 W 函数来自方程 $w e^w = x$。

#definition[朗伯 W 函数的两个实分支][
  主分支 $W_0$ 是映射 $w mapsto w e^w$ 在 $w >= -1$ 上的反函数，定义域为 $x >= -e^(-1)$；下分支 $W_(-1)$ 是同一映射在 $w <= -1$ 上的反函数，定义域为 $-e^(-1) <= x < 0$。
]

#theorem[朗伯 W 方程的实根分类][
  当 $c < -e^(-1)$ 时方程 $w e^w = c$ 无实根；当 $c = -e^(-1)$ 时唯一实根为 $-1$；当 $-e^(-1) < c < 0$ 时恰有两个实根 $W_(-1)(c) < W_0(c)$；当 $c >= 0$ 时唯一实根为 $W_0(c)$。两分支在各自内部严格可微，且
  $ W_0'(x) = e^(-W_0(x)) / (1 + W_0(x)), quad W_(-1)'(x) = e^(-W_(-1)(x)) / (1 + W_(-1)(x)) $。
]

#proof[
  映射 $w mapsto w e^w$ 在 $w <= -1$ 上严格递减、在 $w >= -1$ 上严格递增，值域分别为 $-e^(-1) <= x < 0$ 与 $x >= -e^(-1)$；对恒等式 $W(x) e^(W(x)) = x$ 求导即得导数公式。
]

两分支的渐近行为分别为 $W_0 (x) = ln x - ln ln x + o(1)$（$x -> infinity$）与 $W_(-1)(x) = ln(-x) - ln(-ln(-x)) + o(1)$（$x -> 0^-$），并有 Hoorfar–Hassani 型精细上界。幂级数方面，Lagrange–Bürmann 公式给出
$ (-W_0(-x))^r = sum_(s=r)^infinity (r s^(s - r - 1) / (s - r)!) x^s $（$r >= 1$，$abs(x) < e^(-1)$），$r = 1$ 的情形即 Cayley 树函数。朗伯 W 还给出若干超越方程的显式解：$a x + b ln x = c$ 的正根、幂塔方程 $(x / c)^x = a$ 的解，以及单位对数平均在 $x >= 1$ 上的反函数 $-y W_(-1)(-e^(-1 / y) / y)$。

#definition[Kilbas–Saigo 三参数函数][
  令
  $ E_(alpha, m, l)(z) = sum_(k=0)^infinity c_k z^k, quad c_k = product_(j=0)^(k-1) frac("Gamma"(alpha (j m + l) + 1), "Gamma"(alpha (j m + l + 1) + 1)) $。
  当 $op("Re") alpha > 0$ 且 $op("Re")(alpha m) > 0$ 时，该级数在 $bb(C)$ 上处处绝对收敛并定义整函数。
]

#theorem[Kilbas–Saigo 函数的完全单调性与有理界][
  设 $0 < alpha < 1$，$m > 0$，$l >= m - 1 / alpha$。则 $t mapsto E_(alpha, m, l)(-t)$ 在 $t >= 0$ 上完全单调，特别地 $0 < E_(alpha, m, l)(-t) <= 1$；当 $l > m - 1 / alpha$ 时存在仅依赖于参数的常数 $C > 0$ 使
  $ 1 / (1 + C t) <= E_(alpha, m, l)(-t) $，而在 $l >= 2 m - 1 / alpha$ 时可取 $C = "Gamma"(1 + alpha (l - m)) / "Gamma"(1 + alpha (l - m + 1))$。
]

#proof[
  以 Beta 积分改写系数可得参数平移恒等式，从而把 $E_(alpha, m, l)(-t)$ 写成非负测度的 Laplace 变换；由 Bernstein 定理得完全单调性，在 $t = 0$ 取值得上界，截取平移级数的首项即得有理下界。
]

当 $m = 1$ 时系数发生相消，函数化为双参数 Mittag-Leffler 函数；相应的齐次核是分数阶微分方程的解，由此得到初值问题的唯一性。分数阶积分一侧，Katugampola 积分在 $rho = 0$ 时退化为 Riemann–Liouville 积分，并在 $nu > 1$ 时把有界函数映为 Lipschitz 连续函数。

正交多项式部分给出两类精确恒等式。首一伴随 Laguerre 多项式 $P_k^(alpha)$ 关于权 $x^alpha e^(-x)$ 正交，其平方范数为 $k! "Gamma"(alpha + k + 1)$，相应的 Laguerre–Selberg 积分把 Vandermonde 平方的积分化为 Gamma 函数乘积。移位 Legendre 多项式的幂矩为
$ integral_0^1 x^p P_n (2 x - 1) dif x = "Gamma"(p + 1)^2 / ("Gamma"(p - n + 1) "Gamma"(p + n + 2)) $，
其对数加权矩由调和数给出；由能量恒等式还可得 $abs(P_ell (t)) < 1$（$t in (-1, 1)$）以及临界级数 $sum_ell ell^(-4) (2 ell + 1) (1 - P_ell (cos theta))$ 与 $theta^2 abs(ln theta)$ 同阶。

对数积分部分包含若干经典公式。余弦的 Weierstrass 乘积给出 $-ln cos y$ 在 $abs(y) < pi / 2$ 上的 Bernoulli 系数幂级数及定量余项估计；广义对数正弦积分满足拟周期递推，基本对数正弦积分在 $pi$ 处的指数生成函数为 $pi "Gamma"(1 + lambda) / "Gamma"(1 + lambda / 2)^2$。对 $ln "Gamma"$ 有 Malmsten 积分公式与 Kummer 的 Fourier 正弦积分
$ integral_0^1 sin(2 pi p alpha) ln "Gamma"(alpha) dif alpha = (gamma + ln(2 pi p)) / (2 pi p) $。
Glaisher–Kinkelin 常数 $A = exp(1 / 12 - op("Re") zeta'(-1))$ 满足相应的函数方程，而 $ln "Gamma"$ 与 Bernoulli 多项式的矩积分由 $zeta'$ 在负偶数处的值给出。Kölbig 的四分点多伽马恒等式则把 $psi^((2q - 1))(1 / 4) - psi^((2q - 1))(3 / 4)$ 表为 Dirichlet beta 函数值。

其余几族函数各有明确的解析刻画。Lerch 超越函数在 $s > 0$ 时由 Laplace 型积分给出，并可经分部积分延拓到 $-1 < s <= 0$；移位对数比 $Phi(z) = ln(1 + 2z) / ln(1 + z)$ 在 $z > 0$ 上严格凸且满足 $1 < Phi(z) < 2$；对数日式括号权 $(r / 2) ln(1 + norm(v)^2)$ 的各阶偏导有与维数无关的一致界；零阶 Kelvin 函数满足耦合微分方程与 Wronskian 能量恒等式；Barnes $G$ 函数在割平面上的规范化全纯对数满足 $ln G(z + 1) = ln G(z) + ln "Gamma"(z)$ 与 Schwarz 反射原理。
