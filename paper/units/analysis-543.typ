== 相关布尔信源、层投影与输出散度

设 $I$ 为有限坐标集，记 $Omega_I = lr(\{ +1, -1 \}^I)$ 为布尔串空间，其上赋均匀分布。对 $S subset I$，Walsh 特征标定义为 $chi_S (x) = product_(i in S) x_i$。任意实值函数 $f : Omega_I -> bb(R)$ 有展开 $f = sum_S hat(f)(S) chi_S$，其中 $hat(f)(S) = 2^(-abs(I)) sum_(x in Omega_I) f(x) chi_S (x)$。记 $T_rho$ 为相关系数 $rho$ 的噪声算子。

#definition[相关布尔信源][
  设 $rho in [-1, 1]$。$rho$-相关均匀布尔信源是 $Omega_I times Omega_I$ 上的概率测度 $P_rho$，其点质量为
  $ P_rho (x, y) = 2^(-abs(I)) product_(i in I) frac(1 + rho x_i y_i, 2) . $
  等价地，先取 $X$ 均匀，再逐坐标独立地以概率 $(1 - rho)/2$ 翻转 $X$ 的坐标得到 $Y$。
]

#definition[齐次层与带符号独裁者][
  函数 $f$ 称为第 $k$ 层齐次的，若对所有满足 $abs(S) != k$ 的 $S subset I$ 均有 $hat(f)(S) = 0$。函数 $f$ 称为带符号独裁者，若存在坐标 $i in I$ 使 $f(x) = x_i$ 对一切 $x$ 成立，或 $f(x) = -x_i$ 对一切 $x$ 成立。
]

每个特征标 $chi_S$ 是第 $abs(S)$ 层齐次的，因此齐次层是特征标按次数的分级。

#theorem[噪声算子与噪声稳定性][
  设 $f$ 为第 $k$ 层齐次函数且 $k > 0$。则 $T_rho f = rho^k f$，并且
  $ "Stab"_rho (f) = rho^k W^k [f], quad W^k [f] = sum_(abs(S) = k) hat(f)(S)^2 . $
]

#proof[
  噪声算子在每个特征标上是对角的，其特征值为 $rho^(abs(S))$，故齐次函数被按层缩放；与自身的内积即给出稳定性恒等式。
]

#theorem[一层的分类][
  取值于 $lr(\{ +1, -1 \})$ 的函数 $f$ 是第一层齐次的，当且仅当它是带符号独裁者。
]

#proof[
  第一层齐次函数形如 $sum_i hat(f)(lr(\{ i \})) x_i$；取值为 $plus.minus 1$ 迫使展开中恰有一个系数非零且其绝对值为 $1$。反向显然。
]

这一分类不能推广到第二层。在四个坐标 $lr(\{ 0, 1, 2, 3 \})$ 上令
$ g = frac(1, 2) lr(( chi_(lr(\{0, 2\})) + chi_(lr(\{0, 3\})) + chi_(lr(\{1, 2\})) - chi_(lr(\{1, 3\})) )) , $
则 $g$ 取值于 $plus.minus 1$ 且为第二层齐次，但不等于任何 $plus.minus chi_S$。

给定 $f, g : Omega_I -> bb(R)$，记 $P_rho^((f, g))$ 为输出对 $(f(X), g(Y))$ 在 $bb(R)^2$ 上的联合分布；当参数取遍 $bb(R)$ 时，以截断 $max(-1, min(1, rho))$ 延拓为单参数族。边缘概率为 $"Pr"[f(X) = +1] = frac(1 + hat(f)(emptyset), 2)$，归一化协方差参数为
$ theta_rho (f, g) = frac(1, 4) lr(( lr(chevron.l f, T_rho g chevron.r) - hat(f)(emptyset) hat(g)(emptyset) )) . $

#theorem[输出散度与 Fisher 信息恒等式][
  设 $f, g$ 取值于 $lr(\{ +1, -1 \})$。则输出联合分布相对于边缘乘积分布的 Kullback–Leibler 散度有精确恒等式：当 $f, g$ 无偏时由 $theta_rho (f, g)$ 给出；当 $f, g$ 同为第 $k$ 层（$k > 0$）时亦有精确恒等式。又分布族 $rho |-> P_rho^((f, g))$ 在 $(-1, 1)$ 上的得分与 Fisher 信息可精确计算，并在无偏且 $abs(lr(chevron.l f, T_rho g chevron.r)) < 1$ 时以及同层情形下各有一显式公式。
]

#proof[
  布尔值性使输出分布只落在四个点上，其质量由两个边缘概率与 $theta_rho (f, g)$ 决定；对数比直接化为 $theta_rho$ 的函数。对参数求导并在四个点上求和即得得分与 Fisher 信息的表达式；同层情形中噪声算子化为乘子 $rho^k$。
]

相关布尔散度猜想断言：对任意 $n$、任意 $rho_0, rho_1 in (-1, 1)$ 以及取值于 $plus.minus 1$ 的 $f, g$ 定义在 $n$ 个坐标的布尔串空间上，两个相关系数下输出分布的散度满足一个由噪声算子内积给出的普适上界。Amari–Kobayashi 猜想断言：同一分布族在 $rho$ 处的 Fisher 信息不超过由各层的 $k^2 rho^(2 k - 2)$ 及其归一化因子组成的显式上界。二者在一般情形仍是未解决的问题。

#theorem[猜想的无条件验证][
  对任意有限坐标集 $I$ 及 $1 <= k <= abs(I)$，上述两个猜想对每一对第 $k$ 层布尔值函数成立。此外，两个猜想对所有 $n <= 1$ 成立。
]

#proof[
  同层情形中噪声算子在内积里化为乘子 $rho^k$，输出分布与 Fisher 信息于是可以显式写出，所得表达式与猜想中的界逐项比较即得。$n <= 1$ 时只有常数函数与带符号独裁者，直接验证即可。
]

界在坐标独裁者 $d(x) = x_0$ 以及任意非空特征标 $chi_S$ 上被精确达到。在两个坐标的立方体上取 $rho = 3/4$，全奇偶函数（$k = 2$）的 Fisher 信息严格大于独裁者（$k = 1$）的 Fisher 信息。四个坐标上的非特征标二层函数给出另一个基准例子。
