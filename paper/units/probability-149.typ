== 正则变化与重尾大偏差

#definition[正则变化尾][
  设 $mu$ 为 $bb(R)$ 上的 Borel 概率测度，$alpha > 0$，$p_+, p_- >= 0$ 且 $p_+ + p_- = 1$。称 $mu$ 具有指标为 $alpha$、尾部平衡为 $(p_+, p_-)$ 的正则变化尾，如果 $x |-> mu(\{ y : abs(y) > x \})$ 是指标为 $-alpha$ 的正则变化函数，并且当 $x -> infinity$ 时
  $ mu((x, infinity)) / mu(\{ y : abs(y) > x \}) -> p_+, quad mu((-infinity, -x)) / mu(\{ y : abs(y) > x \}) -> p_- . $
]

等价地，存在缓变函数 $L$ 使 $mu(\{ y : abs(y) > x \}) = L(x) x^(-alpha)$。若 $p_+ > 0$，则右尾 $x |-> mu((x, infinity))$ 是指标为 $-alpha$ 的正则变化函数。反射 $y |-> -y$ 保持指标而交换平衡权重，正数倍缩放保持指标与平衡，对支撑在 $(0, infinity)$ 上的律取 $q > 0$ 次幂则把指标变为 $alpha / q$、平衡变为 $(1, 0)$。Pareto 律是正则变化尾的例子，正速率的指数律对任何指标都不是。

#theorem[次指数性][
  设 $mu$ 是支撑在 $(0, infinity)$ 上、平衡为 $(1, 0)$ 的正则变化概率律，$F_mu$ 为其分布函数。则对每个 $n >= 1$，当 $x -> infinity$ 时
  $ (1 - F_(mu^(ast n))(x)) / (n (1 - F_mu(x))) -> 1, quad (1 - F_(mu^(ast n))(x)) / (1 - F_mu(x)^n) -> 1 . $
  特别地，$mu$ 是次指数分布。
]

#proof[对 $n$ 重卷积的尾作归纳：新增的一项要么由一个大于 $x$ 的分量造成，要么由若干中等大小的分量共同造成；后者的贡献相对于 $n (1 - F_mu(x))$ 可忽略。最大值与卷积尾的比值则由单一大跳占优得到。]

一维情形下，正则变化尾还决定矩的有限性以及截断二阶矩的阶。记 $Z_x^* = Z 1_(abs(Z) <= x)$。

#theorem[绝对矩与截断方差][
  设随机变量 $Z$ 的尾部被指标为 $-alpha$ 的正则变化函数 $h$ 控制，即最终有 $P(abs(Z) > z) <= h(z)$。则对每个 $0 <= r < alpha$ 有 $abs(Z)^r in L^1(P)$。若 $Z$ 具有指标为 $alpha$ 的正则变化尾，则当 $alpha > 2$ 时 $Z in L^2(P)$ 且 $op("Var")(Z_x^*) <= integral Z^2 dif P$；当 $0 < alpha <= 2$ 时 $x |-> op("Var")(Z_x^*)$ 是指标为 $2 - alpha$ 的正则变化函数。
]

#proof[由分层表示 $integral (Z_x^*)^2 dif P = integral_0^x 2 t P(abs(Z) > t) dif t - x^2 P(abs(Z) > x)$，代入尾部估计并应用缓变函数的 Karamata 积分定理即可；绝对矩的结论是同一表示在 $r$ 次幂下的直接推论。]

#theorem[乘积尾的对数因子][
  设 $X, Y$ 独立，$Y >= 0$，$alpha > 0$，且 $r^alpha P(X > r) -> c_1$、$r^alpha P(Y > r) -> c_2$，其中 $c_1, c_2 > 0$。则当 $r -> infinity$ 时
  $ P(X Y > r) tilde.equiv frac(c_1 c_2, alpha) frac(log r, r^alpha) . $
  特别地，若 $X, Y$ 独立且都服从单位 Pareto 律，则 $(r / log r) P(X Y > r) -> 1$。
]

#proof[对 $X$ 的取值分层积分并换元 $s = r / x$：$P(X Y > r) = integral P(Y > r / x) dif P_X(x)$。靠近 $x = 0$ 的一端给出 $r^(-alpha)$ 阶的贡献，而 $x$ 在 $[1, r]$ 上积分时两侧的幂律尾相乘，积分出一个 $log r$ 因子。对绝对值尾以及带符号的上下尾常数，同样的论证给出相应的变体。]

对数因子不可省略：单位 Pareto 律的乘积满足 $r P(X Y > r)$ 没有有限极限。

#definition[多元正则变化][
  记 $E = [-infinity, infinity]^d without \{0\}$。局部有限测度 $nu$ 称为 $(-alpha)$-齐次的，如果对一切 $c > 0$ 与 Borel 集 $Phi$ 有 $nu(c Phi) = c^(-alpha) nu(Phi)$。称 $bb(R)^d$-值随机向量 $Z$ 属于 $"RV"(nu, alpha)$，如果 $nu$ 是 $(-alpha)$-齐次的，且当 $u -> infinity$ 时 $u P(u^(-1) Z in Phi) -> nu(Phi)$ 对 $nu$-连续集 $Phi$ 成立。
]

由定义立得，范数尾 $u |-> P(norm(Z) > u)$ 是指标为 $-alpha$ 的正则变化函数，因而对 $0 <= r < alpha$ 有 $bb(E)[norm(Z)^r] < infinity$；齐次性还迫使 $nu$ 在含有无穷坐标的点上无质量。可逆连续线性变换 $cal(A)$ 保持多元正则变化，把尾测度变为 $nu compose cal(A)^(-1)$，并且对条件分布给出相应的弱收敛。对称 Pareto 向量 $omega abs(omega)^(-1/alpha - 1) e_0$ 在 $alpha > 0$ 时是多元正则变化的例子，当 $alpha > 1$ 时可积且均值为零；高斯向量与几乎处处有界的向量都不是。

独立中心化有界随机变量的有限和与可数级数满足 Prokhorov 的幂尾集中不等式，其右端由方差与 Bennett 率函数给出，并有相应的双侧形式；对重尾新息的加权级数，只要权重绝对可和，就几乎必然绝对收敛。

#theorem[单大跳原理][
  设 $Y_i$ 独立同分布、均值为零，$Y_i in "RV"(mu, alpha)$，$alpha > 1$，$S_n = sum_(i=0)^(n-1) Y_i$。若 $Psi$ 是远离原点的 Borel 集，且其边界对 $mu_(bb(R)^d)$ 的测度为零，则
  $ P(S_n in n Psi) / (n P(norm(Y_0) > n)) -> mu_(bb(R)^d)(Psi) . $
]

#proof[先由范数尾估计 $n P(norm(Z) > n c) -> 0$ 与 $n P(norm(Z) > n tau)^2 / P(norm(Z) > n) -> 0$ 说明，在线性增长的窗口内两个大跳同时发生的概率可以忽略，截断后的小跳之和依概率为 $o(n)$；于是事件 $S_n in n Psi$ 的概率渐近等于恰有一个 $Y_i$ 落在 $n Psi$ 中的概率，再由多元正则变化的连续集极限给出结论。]
