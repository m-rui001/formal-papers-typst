== Steinhaus 随机乘法函数的一阶矩与 Dirichlet Sidon 常数

设 $bb(T)^bb(N)$ 为可数重圆环面，即满足 $abs(z_k) = 1$ 的序列 $z = (z_k)_(k >= 0)$ 所成的紧交换群，赋以归一化 Haar 概率测度 $mu$。记 $p_0 = 2, p_1 = 3, dots$ 为素数的严格递增枚举，$v_(p_k)(n)$ 为 $n$ 的素因子指数，并约定 $0$ 与 $1$ 的指数向量为零；又记 $Omega(n) = sum_k v_(p_k)(n)$ 为计重数的素因子总数。

#definition[Steinhaus 特征、一阶矩与 Dirichlet Sidon 常数][
对正整数 $n$，令
$ chi_n(z) = product_(k >= 0) z_k^(v_(p_k)(n)) $，
则 $chi_n$ 是 $bb(T)^bb(N)$ 上的特征。对有限集 $J subset bb(N)_+$，定义其一阶绝对矩为
$ M_1(J) = integral_(bb(T)^bb(N)) norm(sum_(n in J) chi_n(z)) dif mu(z) $，
并记 $M_1(x) = M_1(lr(\{ n in bb(N)_+ mid n <= x \}))$。同一谱的 Sidon 常数记作
$ "Sid"_"Dir"(J) = sup lr(\{ sum_(n in J) abs(c_n) mid norm(sum_(n in J) c_n chi_n)_(L^infinity(mu)) <= 1 \}) $。
]

与 $Omega$ 有关的自然有限集是齐次素因子壳层
$ N_Omega(m, x) = lr(\{ n in bb(N)_+ mid n <= x and Omega(n) = m \}) $。
若 $J$ 中各数的素因子的指标均小于 $r$，则到前 $r$ 个素数坐标的投影把 $mu$ 推前为 $bb(T)^r$ 上的 Haar 概率测度，从而 $M_1(J)$ 与 $"Sid"_"Dir"(J)$ 都可在 $r$ 维多面环面上计算；这样的 $r$ 对任意有限集 $J$ 都存在，例如取 $r = pi(max J)$。

#lemma[Parseval 恒等式与初等界][
对任意非空有限集 $J subset bb(N)_+$，有
$ integral_(bb(T)^bb(N)) norm(sum_(n in J) chi_n(z))^2 dif mu(z) = abs(J) $，
因而 $1 <= M_1(J) <= sqrt(abs(J))$。若对每个 $n in J$ 都有 $Omega(n) <= m$，则
$ 2^(-m slash 2) sqrt(abs(J)) <= M_1(J) <= sqrt(abs(J)) $。
]

#proof[特征 $chi_n$ 两两正交，故平方矩等于系数的平方和之和，即 $abs(J)$；上界由 Cauchy–Schwarz 不等式得到，下界由 $J$ 中任一特征的模恒为 $1$ 得到。第二组界是圆周上 $L^1$ 范数的超收缩不等式对 $m$ 个坐标的乘积形式。]

例如 $M_1(lr(\{1, 2\})) = 4 slash pi$。壳层 $N_Omega(0, x)$ 恒为 $lr(\{1\})$，而 $N_Omega(1, x)$ 恰由不超过 $x$ 的素数组成。

#theorem[壳层的计数渐近][
对每个固定的整数 $m >= 1$，
$ abs(N_Omega(m, x)) tilde.eq frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) $。
更一般地，对任意 $delta in (0, 2)$，存在 $x_0 >= 16$ 与只依赖于 $delta$ 的常数 $0 < c_1 <= c_2$，使得当 $x >= x_0$ 且 $1 <= m <= (2 - delta) log log x$ 时，
$ c_1 frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) <= abs(N_Omega(m, x)) <= c_2 frac(x, log x) frac((log log x)^(m - 1), (m - 1)!) $。
]

#proof[固定 $m$ 的情形是 Landau 定理，其证明用到无平方因子数的比较以及非平方因子均被某个 $p^2$ 整除这一事实所给出的上界。一致界是 Selberg 的 Sathe–Selberg 估计：一方面由素数定理得到 $m = 1$ 的两侧 Chebyshev 界，另一方面在 $m <= 2 L$ 的范围内 Poisson 权 $L^m slash m!$ 支配 $sqrt(L)$，再作归纳。]

#theorem[齐次壳层上的一阶矩下界][
存在绝对常数 $c > 0$，使得对一切实数 $x >= 16$ 与整数 $1 <= m <= frac(log log x, 2 e)$，有
$ c sqrt(abs(N_Omega(m, x))) <= M_1(N_Omega(m, x)) <= sqrt(abs(N_Omega(m, x))) $。
特别地，在同一范围内 $M_1(N_Omega(m, x))$ 与 $sqrt(frac(x, log x) frac((log log x)^(m - 1), (m - 1)!))$ 同阶，常数与 $m, x$ 无关。
]

#proof[下界是 Bondarenko–Seip 的估计。把素数坐标按 $sqrt(x)$ 分为光滑部分与粗糙部分，在粗糙坐标上用超收缩不等式，在光滑坐标上用 Parseval 正交性与四阶矩的乘积正交性；关键的算术输入是倒数和的上界 $sum_(b in N_Omega(k, x)) 1 slash b <= C (log log x)^k slash k!$（及其 Abel 求和得到的下界），粗糙壳层的 Rankin–Mertens Euler 乘积上界，以及成对能量 $sum_(v, w) 1 slash max(v, w)^2$ 的一致有界性。上界仍由 Cauchy–Schwarz 不等式给出，计数部分则用上一条定理。]

#theorem[整区间一阶矩的阶][
存在绝对常数 $0 < c <= C$，使得对一切实数 $x >= 16$，
$ c frac(sqrt(x), (log log x)^(1 slash 4)) <= M_1(x) <= C frac(sqrt(x), (log log x)^(1 slash 4)) $。
因此 $lim_(x -> infinity) M_1(x) slash sqrt(x) = 0$，即随机乘法函数在整区间上具有优于平方根的抵消。
]

#proof[这是 Harper 的结果。小 $x$ 时把分母换成 $"max"(1, log log x)$ 即可使两端对一切 $x >= 2$ 成立；上界所需的素因子分解与超收缩估计和齐次情形同源，下界则由各壳层的贡献叠加得到。]

#theorem[Dirichlet Sidon 常数的阶][
对任意非空有限集 $J subset bb(N)_+$，有 $1 <= "Sid"_"Dir"(J) <= sqrt(abs(J))$，且 $"Sid"_"Dir"(N_Omega(1, x)) = 1$。对整区间，对任意 $epsilon > 0$，当 $x$ 充分大时
$ frac(sqrt(x), exp((1 slash sqrt(2) + epsilon) sqrt(log x log log x))) <= "Sid"_"Dir"(lr(\{1, dots, floor(x)\})) <= frac(sqrt(x), exp((1 slash sqrt(2) - epsilon) sqrt(log x log log x))) $，
等价地，该 Sidon 常数等于 $sqrt(x) exp(-(1 slash sqrt(2) + o(1)) sqrt(log x log log x))$。对每个固定的 $m >= 1$，存在只依赖于 $m$ 的常数 $0 < c_m <= C_m$ 与 $x_0 >= 3$，使得当 $x >= x_0$ 时
$ c_m frac(x^((m - 1) slash (2 m)), (log x)^((m - 1) slash 2)) <= "Sid"_"Dir"(N_Omega(m, x)) <= C_m frac(x^((m - 1) slash (2 m)), (log x)^((m - 1) slash 2)) $。
]

#proof[整区间的上界把指数向量按前 $r_0 = pi(floor(sqrt(x)))$ 个素数坐标与其余坐标分裂，对低素数坐标作 Haar 平均以提取切片，再把 $k$ 次齐次切片支集嵌入 $k$ 重粗糙壳层，并用 Bohnenblust–Hille 不等式与 Parseval 估计控制系数和；下界是在光滑壳层上应用 Kahane–Salem–Zygmund 构造。固定 $m$ 的两端估计是 Balasubramanian–Calado–Queffélec 的齐次结果，其下界归结为按坐标分块的 Fourier 投影与拼接的 Weissler–Sidon 切片估计。]
