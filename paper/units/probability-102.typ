== 小步长马尔可夫链与谱隙 Bernstein 不等式

设 $E$ 为可分实希尔伯特空间，$I subset E$ 为非空闭凸集，$Pi_I$ 为到 $I$ 的最近点投影。对步长 $theta > 0$ 与 $E$ 上的转移核 $kappa$，记 $H_theta (x, y) = theta^(-1) (y - x)$，并对 $u in E$ 记 $P_u$ 为秩一算子 $z |-> chevron.l u, z chevron.r u$。

#definition[重标度矩][
称 $w (x, theta) = integral H_theta (x, y) dif kappa_x$ 为重标度漂移，$S (x, theta) = integral P_(H_theta (x, y)) dif kappa_x$ 为重标度二阶矩算子，$s (x, theta) = S (x, theta) - P_(w (x, theta))$ 为重标度协方差算子，$r (x, theta) = integral norm(H_theta (x, y))^3 dif kappa_x$ 为重标度三阶绝对矩。对从 $x$ 出发的齐次链 $(X_n)$，记 $mu_n (x) = bb(E)_x [X_n]$，$omega_n (x) = bb(E)_x [norm(X_n - mu_n (x))^2]$。
]

三阶矩控制其余各阶：若 $r (x, theta) <= R$，则 $norm(w (x, theta)) <= R^(1/3)$，二阶矩积分不超过 $R^(2/3)$，从而 $norm(s (x, theta)) <= 2 R^(2/3)$。方差还具有变分性质：对任意常向量 $c in E$ 有 $omega_n (x) <= bb(E)_x [norm(X_n - c)^2]$，并且常向量与重标度中心化增量的平方矩可作勾股型分解。

若向量场 $w$ 在 $I$ 上 Lipschitz，则场 $x |-> w (Pi_I (x))$ 在整个 $E$ 上以同一常数 Lipschitz，因而生成全局流 $phi (t, x)$。它满足半群律，在 $I$ 内满足 $partial_t phi (t, x) = w (phi (t, x))$，并有积分差公式 $phi (b, x) - phi (a, x) = integral_a^b w (Pi_I (phi (tau, x))) dif tau$；停留在 $I$ 内的积分曲线由它唯一确定。若对 $y in I$ 与小 $h > 0$ 有 $"dist" (y + h w (y), I) <= C_0 h^2$，则把区间 $[0, t]$ 等分为 $N$ 步并逐段比较欧拉步，可得 $I$ 在该流下正不变。

#theorem[一致可达与无穷多次访问][
设马尔可夫核 $kappa$ 保持可测集 $S_"sub"$，且存在 $n_0$ 与 $eta > 0$，使从 $S_"sub"$ 中任一点出发、$n_0$ 步内到达可测集 $U$ 的概率至少为 $eta$。则从 $x_0 in S_"sub"$ 出发的链几乎必然无穷多次访问 $U$。
]

#proof[
把时间轴分成长度为 $n_0$ 的块。由保持性，链几乎必然始终留在 $S_"sub"$ 中；于是在每个块的起点，条件概率至少为 $eta$ 的事件“该块内击中 $U$”构成一列下方有界的独立试验，结论由 Borel–Cantelli 型论证得到。
]

#theorem[小步长链的均值、方差与协方差逼近][
设转移核族 $kappa_theta$（$theta in J$）保持可测集 $I_theta subset I$，其重标度漂移一致逼近 $I$ 上的向量场 $w$，三阶矩在 $I_theta$ 上一致有界，且 $w$ 在 $I$ 上 Lipschitz。则存在常数 $C$，使对 $x in I_theta$ 一致地有 $omega_n (x) <= C theta$ 与 $norm(mu_n (x) - phi (n theta, x)) <= C theta$；当 $theta -> 0$ 且 $n theta -> T$ 时，$X_n$ 依概率一致收敛到 $phi (T, x)$。若重标度协方差算子还有 Lipschitz 的极限场 $s$，则 $s (x, theta)$ 在 $I$ 上局部一致地逼近 $s$。
]

#proof[
先由三阶矩界与勾股分解得到方差的 $O(theta)$ 估计，再用投影流的积分差公式把 $mu_n (x)$ 与格点上的欧拉逼近逐段比较。流的正不变性由离散链的不变集取极限得到，协方差算子的逼近则直接由局部一致收敛推出。
]

现转向一般可测空间 $(X, cal(B)_X)$ 上的离散时间链。设 $P$ 为转移核，$pi$ 为其不变概率测度。对实希尔伯特空间 $H$，核 $P$ 给出 $L^2 (pi; H)$ 上的马尔可夫算子 $P f (x) = integral f (y) dif P_x$；它是非扩张的，并与核的复合及迭代相容。记 $L_0^2 (pi; H) = lr(\{ f in L^2 (pi; H) | integral f dif pi = 0 \})$，并令 $rho$ 为 $P$ 在标量空间 $L_0^2 (pi)$ 上的算子范数。

#theorem[谱隙的向量值转移][
对任意非平凡的完备实希尔伯特空间 $H$，$P$ 在 $L_0^2 (pi; H)$ 上的算子范数恰等于 $rho$；一般地前者不超过后者。当 $rho < 1$ 时，$P$ 在 $L^2 (pi)$ 上的不动点恰为几乎处处常值函数，松弛时间为 $(1 - rho)^(-1)$。此外，$P$ 关于 $pi$ 时间可逆当且仅当它在 $L^2 (pi)$ 上自伴。
]

#proof[
取 $H$ 中一个单位向量，把标量函数嵌入 $L_0^2 (pi; H)$ 给出下界；反方向利用不变性把向量值函数沿 $H$ 的正交方向分解，逐坐标应用标量压缩性。不动点与可逆性的刻画由不变测度下的正交分解得到。
]

对加性泛函 $S_T = sum_(t=0)^(T-1) f_t (X_t)$，设每个 $f_t$ 在 $pi$ 下中心化且 $abs(f_t) <= c$，并记其方差代理为 $sigma_T^2$。令 $alpha_1 (eta) = (1 + eta) / (1 - eta)$，$alpha_2 (eta) = cases(1/3 & "若" eta = 0, 5/(1 - eta) & "否则")$。

#theorem[Jiang–Sun–Fan 型 Bernstein 不等式][
设 $rho < 1$。则对满足 $alpha_2 (rho) c s < 1$ 的 $s >= 0$ 有
$ bb(E)_pi [exp(s S_T)] <= exp(T alpha_1 (rho) sigma_T^2 s^2 / (2 (1 - alpha_2 (rho) c s))) $，
从而对 $delta in (0, 1)$，$S_T$ 超过 $sqrt(2 T alpha_1 (rho) sigma_T^2 log(1/delta)) + 2 alpha_2 (rho) c log(1/delta)$ 的概率不超过 $delta$。若初值分布 $nu$ 绝对连续于 $pi$，且对某个 $1 < p <= infinity$ 有 $norm(d nu / d pi)_(L^p (pi)) < infinity$，则同一结论带因子 $norm(d nu / d pi)_(L^p (pi))$ 与共轭指数成立；经 $t_0$ 步预热后，该因子换成预热后分布的相应范数，且不超过原值。
]

#proof[
把时间区间分成若干块，利用 $P$ 在 $L_0^2 (pi)$ 上以 $rho$ 压缩，把指数矩分解为块内条件期望之积；块内用有界性与中心化作二阶展开，块间累积由 $alpha_1$ 与 $alpha_2$ 控制。非平稳情形先以 Radon–Nikodym 导数的 $L^p$ 范数控制初值分布与 $pi$ 的偏差，再重复同一论证。
]

#example[非可逆与临界情形][
惰性的有向三圈链以均匀分布为平稳分布，从单点出发时它严格非时间可逆，但仍有 $rho < 1$。两点空间上的恒等核以均匀分布为平稳分布，此时 $rho = 1$，且对取值 $1$ 与 $-1$ 的中心化观测量，上述形式的指数矩界不再成立，说明 $rho < 1$ 的假设不可去除。
]
