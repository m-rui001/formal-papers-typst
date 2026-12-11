== 广义回火稳定过程与各向同性稳定过程

回火稳定律在稳定律的 Lévy 密度上乘以指数衰减因子，使过程既保留无限活动性，又具有指数矩。设参数七元组 $(mu, beta_+, beta_-, alpha_+, alpha_-, lambda_+, lambda_-)$ 满足 $0 <= beta_+, beta_- <= 1$ 且 $alpha_+, alpha_-, lambda_+, lambda_- >= 0$，并记非对称回火函数为
$ q(x) = cases(e^(-lambda_+ x) & "若" x > 0, e^(-lambda_- abs(x)) & "若" x < 0, 0 & "若" x = 0) $.

#definition[广义回火稳定 Lévy 测度][
  设
  $ g(x) = cases(alpha_+ e^(-lambda_+ x) / x^(1 + beta_+) & "若" x > 0, alpha_- e^(-lambda_- abs(x)) / abs(x)^(1 + beta_-) & "若" x < 0) $.
  以 $g(x) dif x$ 为密度的测度 $nu$ 称为该参数的广义回火稳定 Lévy 测度。它等于未回火稳定密度与 $q$ 的乘积所给出的测度，并可分解为正跳从属子的 Lévy 测度与负跳从属子的 Lévy 测度（经反射）之和。
]

在参数七元组上取负把 $mu$ 换成 $-mu$，同时交换正负两侧的 $(alpha, beta, lambda)$；这一变换保持严格内部的参数范围。

#theorem[活动性与有限变差][
  若 $alpha_+ + alpha_- > 0$，则 $nu$ 的总质量为无穷；若 $alpha_+ = alpha_- = 0$，则 $nu$ 恒为零。在小跳一阶矩有限的参数范围内，若正侧满足 $alpha_+ = 0 or lambda_+ > 0 or beta_+ > 0$、负侧满足 $alpha_- = 0 or lambda_- > 0 or beta_- > 0$，则 $nu$ 是有限变差 Lévy 测度；反之，若 $beta_+ >= 1$、$alpha_+ > 0$ 且 $lambda_+ > 0$，则它不是有限变差的。
]

以 $nu$ 为 Lévy 测度、$mu$ 为漂移的过程可由两个独立的从属子实现。记
$ Psi(xi) = upright("i") mu xi + alpha_+ op("Gamma")(-beta_+) ((lambda_+ - upright("i") xi)^(beta_+) - lambda_+^(beta_+)) + alpha_- op("Gamma")(-beta_-) ((lambda_- + upright("i") xi)^(beta_-) - lambda_-^(beta_-)) $.

#theorem[特征函数与独立从属子分解][
  设 $0 < beta_+, beta_- < 1$，$alpha_+, alpha_- >= 0$ 且 $lambda_+, lambda_- > 0$。则存在独立的零漂移右连续从属子 $X^+$ 与 $X^-$，其 Lévy 测度分别为 $nu$ 的正跳部分与负跳部分，使 $Y_t = mu t + X_t^+ - X_t^-$ 构成广义回火稳定过程，并且 $Y_t$ 的特征函数等于 $e^(t Psi(xi))$。
]

这一族包含若干常见分布：取两侧指标相等即得 KoBoL 族；取 $mu = 0$、$alpha_+ = alpha_- = C$、$beta_+ = beta_- = Y$、$lambda_+ = M$、$lambda_- = G$ 时，$nu$ 与 $Psi$ 分别化为 CGMY 族的 Lévy 测度与特征指数；在 $beta_+ = beta_- = 0$ 的极限下，特征指数变为 $upright("i") mu xi - alpha_+ log(1 - upright("i") xi / lambda_+) - alpha_- log(1 + upright("i") xi / lambda_-)$，即双侧 Gamma 族。

#theorem[尾部估计与矩][
  设参数位于严格内部，即 $0 < beta_+, beta_- < 1$、$alpha_+ + alpha_- > 0$ 且 $lambda_+, lambda_- > 0$。则单位时刻的分布具有连续有界的概率密度，其分布函数 $F$ 连续且严格递增；其特征函数 $phi$ 满足 $norm(phi(xi)) <= e^(-c abs(xi)^beta)$（$abs(xi) >= R$）。对任意 $0 < theta < lambda_+$ 有 $1 - F(x) <= C e^(-theta x)$，而存在 $c > 0$ 与 $M$ 使 $c (x + 1)^(-(1 + beta_+)) e^(-lambda_+ x) <= 1 - F(x)$（$x >= M$）。若 $-lambda_- < theta < lambda_+$，则 $e^(theta y)$ 关于该分布可积，特别地一阶矩有限。
]

对参数取负时，单位时刻的分布变为交换正负参数并把漂移取负所得参数的分布；特别地，当两侧参数相同且漂移为零时，分布关于原点对称。参数取 $(0, 1/2, 1/2, 1, 1, 1, 1)$ 时位于严格内部；取 $(0, 1, 1/2, 1, 1, 1, 1)$ 时因 $beta_+ = 1$ 而不具有有限变差；取 $(0, 1/2, 1/2, 0, 0, 1, 1)$ 时 Lévy 测度为零。小跳一阶矩的有限性是上述有限变差判别的基础，它保证 $abs(x)$ 在原点邻域内关于 $nu$ 可积。

各向同性稳定过程是稳定过程的多维对应。设 $X$ 是 $bb(R)^d$ 上的右连续 Lévy 过程，若存在 $alpha in (0, 2]$ 与 $C > 0$ 使
$ bb(E) e^(upright("i") chevron.l xi, X_t chevron.r) = e^(-t C norm(xi)^alpha) $
对一切 $t >= 0$ 与 $xi in bb(R)^d$ 成立，则称 $X$ 为指标 $alpha$、尺度 $C$ 的各向同性稳定 Lévy 过程；$alpha$ 与 $C$ 由过程唯一确定。

#theorem[自相似性、对称性与典型实现][
  对任意 $c, t >= 0$，$X_(c t)$ 与 $c^(1 / alpha) X_t$ 同分布，且 $-X_t$ 与 $X_t$ 同分布。对 $t > 0$，$X_t$ 具有关于 Lebesgue 测度的转移密度。$alpha = 2$ 时该过程由 $d$ 个独立的标准 Brown 运动给出，尺度为 $C = 1 / 2$；一般情形可由 Brown 运动的从属化得到。
]

把映射 $(t, omega) |-> X_(max(t, 0))(omega)$ 视为乘积空间上的函数时，它关于乘积可测域可测，且对每个固定的 $omega$，轨道作为时间函数是 Borel 可测的。典型实现的构造给出真正的非 Brown 情形：当 $0 < alpha < 2$ 时，由从属化得到的过程对每个 $d >= 1$ 都非退化，而恒为零的过程从不满足上述定义。

#theorem[尾部衰减与立方体覆盖][
  单位时刻密度 $p_1$ 径向单峰，且存在 $K > 0$ 使 $p_1(x) <= K norm(x)^(-d - alpha)$（$x != 0$）；对 $0 <= beta < d$ 有 $integral_(bb(R)^d) p_1(x) norm(x)^(-beta) dif x < infinity$。此外存在只依赖于 $d$、$alpha$、$C$ 的常数，使对任意 $s_0 >= 0$ 与 $c > 0$，用边长 $c^(1 / alpha)$ 的二进网格立方体覆盖路径在 $[s_0, s_0 + c]$ 上的像所需立方体个数的期望一致有界。
]
