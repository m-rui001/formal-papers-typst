== 贝塞尔函数的相位界、六次径向积分与 Cantor 阶梯函数

设 $0 < beta < 1$，并记 $t = frac(1 - beta, 2)$。对 $x in [0, 1]$，以 $rho_k (x) in lr(\{0, 1\})$ 表示 $x$ 的第 $k$ 个二进数字，在 $x = 1$ 处约定其全为 $1$；于是 $x = sum_(k >= 1) rho_k (x) 2^(-k)$，且在 $[0, 1)$ 上有移位关系 $rho_(k+1) (x) = rho_k (lr(\{ 2 x \}))$。当 $abs(t) < 1$ 时令 $C_t (x) = sum_(k >= 1) rho_k (x) t^k$，其前 $P$ 项部分和记作 $C_(P, t) (x)$。级数满足 $C_t (x) = rho_1 (x) t + t C_t (lr(\{ 2 x \}))$，并且当 $0 < t < 1/2$ 时 $C_t$ 在 $[0, 1]$ 上严格递增。

由 $[0, 1]$ 出发，反复施加两个相似压缩 $S_0 (x) = t x$ 与 $S_1 (x) = t x + frac(1 + beta, 2)$，得到预近似 $K_n (beta)$，并令 $Omega_beta = inter.big_(n >= 0) K_n (beta)$。二进制序列 $s$ 的编码为 $pi_beta (s) = sum_(n >= 0) frac(1 + beta, 2) s_n t^n$。阶梯函数 $f_beta$ 定义为满足 $pi_beta (s) <= x$ 的序列 $s$ 所对应二进值 $sum_(n >= 0) s_n 2^(-(n+1))$ 的上确界。

#theorem[$beta$-Cantor 阶梯与分形维数][
设 $0 < beta < 1$，$t = frac(1 - beta, 2)$。集合 $Omega_beta$ 的 Lebesgue 测度为零；函数 $f_beta$ 在每个余隙上取常数二进值，在编码点 $pi_beta (s)$ 处取 $sum_(n >= 0) s_n 2^(-(n+1))$，并且对每个 $y in [0, 1]$ 有
$ f_beta lr(( frac(1 - t, t) C_t (y) )) = y . $
此外 $f_beta$ 在 $bb(R)$ 上几乎处处可微且导数为零。两分支相似系满足开集条件，其极限集恰为 $Omega_beta$，且 $Omega_beta$ 的 Hausdorff 维数与上、下盒计数维数均等于
$ frac(log 2, log (frac(2, 1 - beta))) . $
]
#proof[编码映射与二进展开一一对应，阶梯函数在余隙上为常数，故逆恒等式由两级展开的逐项比较得到；维数公式则由相似系的开集条件给出。]

记 $J_n$ 为整数阶第一类 Bessel 函数。Liouville 变换 $u (r) = sqrt(r) J_n (r)$ 把 Bessel 方程化为正规形 $u''(r) = -(1 - frac(n^2 - 1/4, r^2)) u (r)$。以 $t_n (z) = (1 - frac(n^2 - 1/4, z^2))^(1/4)$ 为振幅尺度，并取二阶权
$ P_n (z) = 1 + frac((n^2 - 1/4)(6 z^2 - n^2 + 1/4), 4 (z^2 - n^2 + 1/4)^3) $
以及辅助变量 $w_n (z) = t_n (z)^(-1) (P_n (z) u (z) + u'(z))$，则在 $z > sqrt(n^2 - 1/4)$ 上有 $(t_n u)' = t_n^2 w_n$ 与 $w_n' = -t_n^2 P_n (t_n u)$。

#theorem[Sonin–Pólya 能量不等式与 WKB 界][
设 $n >= 1$，$r > 0$ 且 $n^2 - 1/4 < r^2$，$u (r) = sqrt(r) J_n (r)$。则
$ lr((1 - frac(n^2 - 1/4, r^2))) u (r)^2 + u'(r)^2 <= frac(2, pi) , quad frac(2, pi) <= u (r)^2 + frac(u'(r)^2, 1 - frac(n^2 - 1/4, r^2)) , $
并且 $(t_n (r) u (r))^2 + frac(w_n (r)^2, P_n (r)) <= frac(2, pi)$，从而
$ J_n (r)^2 <= frac(2, pi) (r^2 - n^2 + 1/4)^(-1/2) . $
特别地，对任意自然数阶 $m$ 及 $r > m$ 有 $J_m (r)^2 <= frac(2, pi) (r^2 - m^2)^(-1/2)$；零阶情形对一切 $r > 0$ 有 $J_0 (r)^2 <= frac(2, pi r)$。
]
#proof[对正规形应用 Sonin–Pólya 的单调能量论证；转折点以上将方程改写为关于 $t_n u$ 与 $w_n$ 的一阶方程组，其 Lyapunov 能量沿 $z$ 单调，由此得到 WKB 界及其变体。]

#theorem[转折点衰减、一致振幅界与 Weber–Schafheitlin 积分][
设 $n >= 1$。则 $J_n$ 在 $(0, n]$ 上为正，且当 $0 < r <= n$ 时
$ J_n (r) <= J_n (n) exp lr(( -frac(2, 3 sqrt(n)) (n - r)^(3/2) )) . $
若 $p, q > 0$ 且 $p^2 + q^2 = 1$，则 $J_n (p n) <= J_n (n) ((p/(1+q)) e^q)^n$。当 $n >= 20$ 时对一切实数 $r$ 有 $abs(J_n (r)) <= 0.85 n^(-1/3)$，并且
$ integral_0^infinity frac(J_n (r)^2, r) dif r = frac(1, 2 n) . $
]
#proof[转折点以下对数导数满足 Riccati 下界 $sqrt(n^2 - r^2) <= r J_n'(r) / J_n (r)$，积分即得指数衰减与 Carlini–Meissel 型界；过渡层用 Poisson 积分表示，大参数处的界由渐近式给出；末式由递推关系与分部积分得到。]

对实阶 $nu >= 0$，Olver 转折点相位在振荡区 $x >= nu$ 上由 $theta_nu (x) = integral_nu^x frac(sqrt(s^2 - nu^2), s) dif s$ 给出，在 $x < nu$ 时取零。它在 $bb(R)$ 上连续，在 $[nu, infinity)$ 上严格递增，满足 $theta_nu (nu) = 0$、$theta_nu'(x) = frac(sqrt(x^2 - nu^2), x)$（$nu < x$）与 $theta_nu (x) <= (x^2 - nu^2)^(3/2) / (3 nu^2)$（$0 < nu <= x$），且 $theta_nu (x) - (x - nu pi / 2) -> 0$（$x -> infinity$）。以 $j_(nu, k)$ 记 $J_nu$ 的第 $k$ 个正零点，以 $j'_(nu, k)$（$k >= 1$）记 $J_nu'$ 的第 $k$ 个正零点。

#theorem[零点与驻点的相位界及计数][
设 $nu >= 0$。对每个 $k >= 1$ 有
$ (k - 1/4) pi < theta_nu (j_(nu, k)) , quad theta_nu (j'_(nu, k)) < cases((k - 3/4) pi & "若" nu > 0, (k + 1/4) pi & "若" nu = 0) , $
且两处的差在 $k -> infinity$ 时均趋于零。又 $nu < j'_(nu, k)$；当 $nu >= 1$ 时 $sqrt(nu^2 + nu^(4/3)) < j_(nu, 1)$；当 $nu > 1/2$ 时 $pi < j_(nu, k+1) - j_(nu, k)$ 且 $j_(nu, k) < (k + nu/2 - 1/4) pi$，而 $j_(nu, k) - (k + nu/2 - 1/4) pi -> 0$。若 $x_k$、$y_k$ 分别由 $theta_nu (x_k) = (k - 1/4) pi$ 与 $theta_nu (y_k) = (k - 3/4) pi$ 唯一确定，则 $x_k < j_(nu, k)$、$j'_(nu, k) < y_k$，且两个差均趋于零；不超过 $x$ 的 $x_k$ 的个数为 $floor(theta_nu (x) / pi + 1/4)$，正零点个数不超过该数，而不超过 $x$ 的 $y_k$ 的个数为 $floor(theta_nu (x) / pi + 3/4)$，驻点个数不少于该数。
]
#proof[相位函数的严格单调性给出比较序列的存在唯一性；相位缺陷的单调性把零点与驻点分别夹在比较序列两侧，极限常数由大参数渐近确定。半整数阶处的反例说明常数 $1/4$ 不可改进。]

以 $j_(nu, 1)$ 为锚点的 Dirichlet–Liouville–Olver Prüfer 相位 $Phi_nu$ 满足 $Phi_nu (j_(nu, k)) = (k - 1) pi$，其与 $theta_nu$ 之差严格递增并趋于 $-3 pi / 4$；以 $j'_(nu, 1)$ 为锚点的 Neumann 相位 $Psi_nu$ 满足 $Psi_nu (j'_(nu, k)) = (k - 1) pi$，其与 $theta_nu$ 之差严格递减并趋于 $-pi / 4$。

最后考虑六次径向积分。对整数阶 $n_1, dots, n_6$ 与 $a, b, c$ 令
$ I (n_1, dots, n_6) = integral_0^infinity product_(i=1)^6 J_(n_i) (r) r dif r , quad I (a, b, c) = integral_0^infinity J_a (r)^2 J_b (r)^2 J_c (r)^2 r dif r . $

#theorem[六次径向积分的不等式与恒等式][
上述积分均收敛，对角型积分严格为正，且
$ abs(I (n_1, dots, n_6)) <= sqrt(I (n_1, n_2, n_3)) sqrt(I (n_4, n_5, n_6)) , quad I (a, b, c) <= root(3, I (a, a, a) I (b, b, b) I (c, c, c)) . $
此外 $I (0, 0, 0) = 5 I (1, 0, 0)$，且对任意整数 $n$ 有 $I (n, n, n - 1) = I (n, n, n + 1)$。
]
#proof[前两式分别由 Cauchy–Schwarz 与三路 Hölder 不等式给出；后两式由 Bessel 方程的分部积分得到。]

#theorem[六次径向积分的显式界][
当 $n >= 20$ 时 $I (n, n, n) <= 0.29 n^(-2/3)$；当 $n >= 1$ 时 $I (n, 0, 0) <= frac(2, pi^2 n)$；当 $n >= 20$ 时
$ I (n, n, 0) <= frac(4, pi^3 n) log (1 + 4 n^(2/3)) + frac(1, 3 n) ; $
当 $n >= 8$ 且 $2 m <= n$、$2 k <= n$ 时 $I (n, m, k) <= frac(0.45, n)$。
]
#proof[对角型界结合转折点以下的幂积分估计、过渡层界与 WKB 方程组上的六次多项式 Virial 恒等式；其余情形把大阶与被分离的低阶因子分别用 WKB 界与 Sonin–Pólya 界控制。]
