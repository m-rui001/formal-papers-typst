== Marcum Q 函数与 Markov 分枝过程

一阶 Marcum $Q$-函数是非中心卡方分布的上尾概率，它既刻画复高斯检测问题中的尾部概率，又为带移民的 Markov 分枝过程提供极限分布的解析工具。

#definition[一阶 Marcum $Q$-函数][
设 $X$ 服从自由度为 $2$、非中心参数为 $a^2$ 的非中心卡方分布。对 $b >= 0$ 令
$ Q_1(a, b) = bb(P)\{ X > b^2 \} = 1 - F_(chi^2_2 (a^2))(b^2), $
并约定 $b < 0$ 时 $Q_1(a, b) = 1$。
]

该函数在 $b >= 0$ 上等于非中心卡方测度在区间 $(b^2, infinity)$ 上的质量。其 Poisson–Erlang 级数对一切 $a in bb(R)$ 与 $b >= 0$ 收敛到 $Q_1(a, b)$；当 $a >= 0$ 时它还可写成在 $(b, infinity)$ 上以修正 Bessel 函数 $I_0$ 为核的 Rice 积分表示，并在 $a = 0$ 处退化为 Rayleigh 尾概率。

#theorem[Marcum $Q$-函数的性质][
函数 $Q_1$ 处处满足 $0 <= Q_1(a, b) <= 1$，且关于 $(a, b)$ 联合 Borel 可测。对固定的 $a$，映射 $b mapsto Q_1(a, b)$ 在 $bb(R)$ 上连续并在 $[0, infinity)$ 上严格递减；对固定的 $b > 0$，映射 $a mapsto Q_1(a, b)$ 在 $[0, infinity)$ 上严格递增。此外 $Q_1(a, 0) = 1$，$Q_1(0, b) = e^(-b^2 / 2)$，且当 $a > 0$、$b > 0$ 时有严格下界 $e^(-b^2 / 2) < Q_1(a, b)$。
]

#proof[
取值范围与联合可测性直接由尾概率表示得到；连续性与严格单调性由 Poisson–Erlang 级数或 Rice 积分表示中被积函数对参数的依赖推出；严格下界则由级数的首项与其余正项比较得到。
]

沿对角线有 Brychkov 恒等式：对一切 $a >= 0$，
$ Q_1(a, a) = (e^(-a^2) I_0(a^2) + 1) / 2, $
而 $a < 0$ 时 $Q_1(a, a) = 1$，可见条件 $a >= 0$ 是精确的。广义 Marcum $Q$-函数在一阶情形与 $Q_1$ 完全一致，故同一恒等式对其成立；把 $a = sqrt(2u)$ 代入并作代换 $t = s^2 / 2$，还得到对角值与修正 Bessel 尾积分之间的 Laplace–Bessel 恒等式。特别地，零非中心情形的中位数由 $Q_1(0, sqrt(2 op("ln") 2)) = 1 / 2$ 给出。

#proposition[复高斯坐标的尾概率][
设 $Z$ 是均值为 $m$、协方差为 $C$ 的真复高斯随机向量，且第 $i$ 个坐标的方差满足 $op("Re")(C_(i i)) > 0$。则对一切 $t >= 0$ 与 $T > 0$，模的上尾概率 $bb(P)\{ norm(Z_i) > t \}$ 与模平方的上尾概率 $bb(P)\{ norm(Z_i)^2 > T \}$ 都可用 $Q_1$ 表示；当 $m_i = 0$ 时二者退化为零非中心情形的指数尾概率。固定 $T > 0$ 时，模平方的上尾概率关于 $norm(m_i)$ 严格递增。
]

例如均值为 $(1 + i, 0)$、协方差为 $2 I_2$ 的二维真复高斯向量，其第一坐标模平方超过 $1$ 的概率等于 $Q_1(sqrt(2), 1)$，并严格大于相应的中心化 Rayleigh 尾概率。

下面转向分枝过程。固定分枝速率 $mu > 0$ 与 $bb(N)$ 上的后代分布 $nu$。

#definition[连续时间 Markov 分枝树][
设 $U$ 为有限自然数序列构成的顶点集。Ulam–Harris 树的样本空间为
$ Omega = (U -> bb(R)) times (U -> bb(N)), $
两个坐标分别给出各顶点的寿命与后代数，其上赋予乘积测度
$ bb(P)_(mu, nu) = lr(( times.o.big_(u in U) op("Exp")(mu) )) times.o lr(( times.o.big_(u in U) nu )) . $
对 $omega in Omega$ 与 $t in bb(R)$，记 $Z_(<= N)(t, omega)$ 为深度不超过 $N$ 的存活个体数，并令 $Z(t, omega) = sup_(N in bb(N)) Z_(<= N)(t, omega)$ 为 $t$ 时刻的群体大小。
]

#theorem[非爆破、一阶矩与生成函数][
设 $mu > 0$，后代分布 $nu$ 的均值 $m(nu) = sum_(k in bb(N)) k nu(k)$ 有限，并记 $f(s) = sum_(k in bb(N)) nu(k) s^k$。则对每个 $t >= 0$，$Z(t) < infinity$ 几乎必然成立，$Z(t)$ 可积，且
$ bb(E)_(mu, nu)[Z(t)] = e^((m(nu) - 1) mu t) . $
单祖先概率生成函数 $F(t; s) = bb(E)_(mu, nu)[s^(Z(t))]$ 满足更新方程
$ F(t; s) = e^(-mu t) s + integral_0^t mu e^(-mu (t - v)) f(F(v; s)) dif v , $
并且是 Kolmogorov 后向方程
$ (partial F)/(partial t) (t; s) = mu lr(( f(F(t; s)) - F(t; s) )) $
在 $[0, infinity)$ 上取值于 $[0, 1]$ 的唯一解。
]

#proof[
按根分解，一棵树由根的寿命、根的后代数以及各棵相互独立的子树组成。对深度截断的 $Z_(<= N)$ 归纳取期望，再用单调收敛令 $N -> infinity$，即得一阶矩公式与非爆破性。更新方程来自对根寿命作条件化；将其对 $t$ 求导得到后向方程，其解在 $[0, 1]$ 中的唯一性由 Grönwall 不等式给出。
]

生成函数还满足初值 $F(0; s) = s$、归一化 $F(t; 1) = 1$、对 $s in [0, 1)$ 的严格次归一性以及半群性质 $F(t_1 + t_2; s) = F(t_1; F(t_2; s))$，并关于 $t$ 与 $s$ 连续。在临界情形 $m(nu) = 1$ 且 $nu(1) < 1$ 时，$s < f(s)$ 对一切 $s in [0, 1)$ 成立，因而不变测度生成函数
$ U(s) = integral_0^s (f(u) - u)^(-1) dif u $
在 $[0, 1)$ 上连续可微，并满足线性化恒等式 $U(F(t; s)) = U(s) + mu t$。令 $V(x) = U(1 - x^(-1))$，$W = V^(-1)$，则
$ (1 - F(t; s))^(-1) = W(mu t + V((1 - s)^(-1))) , $
特别地 $(1 - F(t; 0))^(-1) = W(mu t)$。若 $f(s) = s + (1 - s)^(gamma + 1) L((1 - s)^(-1))$，其中 $gamma in (0, 1]$，$L$ 缓变且正，则 $V(x) = integral_1^x v^(gamma - 1) L(v)^(-1) dif v$ 在无穷远处以指数 $gamma$ 正则变化，而 $W(y) -> infinity$。

带非齐次 Poisson 移民的分枝过程由带标 Poisson 随机测度构造：每个移民点记录到达时刻、批量大小以及相互独立的后代树，其响应之和给出 $t$ 时刻的群体大小 $Y(t)$；即使批量分布的均值无穷，该过程仍几乎必然不爆破。记 $g$ 为批量分布的生成函数，$r$ 为到达强度，$q(u; s) = 1 - g(F(u; s))$，则 Sevastyanov–Yanev 恒等式给出
$ bb(E)[s^(Y(t))] = Phi(t; s) = exp lr(( - integral_0^t r(t - u) q(u; s) dif u )) , $
从而非灭绝概率为 $1 - Phi(t; 0)$，条件生成函数为 $1 - (1 - Phi(t; s)) / (1 - Phi(t; 0))$，归一化的 Laplace 变换则由 $s = e^(-lambda / a)$ 代入得到。

#theorem[Karamata 卷积渐近][
设 $r$ 在 $[0, infinity)$ 上 Borel 可测且局部可积，$q >= 0$ 非增，二者分别以指数 $-theta$ 与 $-eta$（$theta, eta > 0$）正则变化，并记 $R(t) = integral_0^t r(u) dif u$、$Q(t) = integral_0^t q(u) dif u$。则当 $t -> infinity$ 时
$ integral_0^t r(t - u) q(u) dif u tilde.eq cases(
  R(t) q(t) + Q(t) r(t) & "若" theta >= 1, eta >= 1,
  R(t) q(t) & "若" theta >= 1, 0 < eta < 1,
  Q(t) r(t) & "若" 0 < theta < 1, eta >= 1,
  t r(t) q(t) op("B")(1 - eta, 1 - theta) & "若" 0 < theta < 1, 0 < eta < 1
) . $
]

#proof[
把积分按 $u$ 与 $t - u$ 的相对大小分割，用 Potter 界控制正则变化函数在有界区间上的比值，再对每一段应用 Karamata 原函数定理；四个区域分别对应两个原函数中哪一个发散，或二者由 Beta 积分给出主部。
]

当 $theta + eta = 1$ 时，Euler 反射公式 $op("B")(1 - theta, theta) = pi / sin(pi theta)$ 把最后一个区域化为 $pi t r(t) q(t) / sin(pi theta)$。同一套论证还给出原函数渐近 $integral_0^t r(u) dif u tilde.eq t r(t) / (1 - theta)$（$theta < 1$），以及 $theta >= 1$ 时原函数的缓变性；正则变化函数在正指数下的复合仍正则变化，指数相乘。

由此得到临界与无限方差情形下的若干显式极限分布：幂型 Mittag–Leffler 分布，其 Laplace 变换为 $lambda mapsto 1 - lambda^alpha (1 + lambda^gamma)^(-alpha / gamma)$（$alpha, gamma in (0, 1]$）；其零膨胀混合 $w delta_0 + (1 - w) D(alpha, gamma)$；Beta 幂尺度混合；强度为 $K op("B")(1 - theta, 1 - alpha / gamma)$ 的零截断复合 Poisson 分布；以及 Laplace 变换为 $lambda mapsto e^(-lambda^alpha)$ 的单侧稳定分布。在齐次移民的临界情形还构造出平稳分布 $pi$，条件 Laplace 变换的收敛通过连续性定理转化为依分布收敛与分布函数的逐点收敛。
