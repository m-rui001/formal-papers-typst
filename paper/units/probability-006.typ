== 分支过程的 Ulam–Harris 树、乘积测度与增长渐近

设 $cal(U) = bb(N)^*$ 为有限自然数序列全体，空字记作 $o$，字 $v$ 是字 $u$ 的前缀记作 $v prec.eq u$。一个繁殖配置是映射 $omega : cal(U) -> bb(N)$，$omega(u)$ 表示顶点 $u$ 的子代数。配置在顶点 $v$ 处的子树平移定义为 $theta_v omega (u) = omega(v u)$，其中 $v u$ 表示两字的拼接。存活谓词递归给出：空字总是存活的，而 $i u$ 存活当且仅当 $i < omega(o)$ 且 $u$ 在 $theta_i omega$ 下存活，这里 $i$ 视为单字母字。记 $cal(T)(omega)$ 为存活字全体。

#definition[根子树与截断][
称 $S subset cal(U)$ 是 $S'$ 的根子树，如果 $o in S$、$S subset S'$，且 $S$ 对前缀封闭。给定 $t in bb(N)$，示性截断配置定义为 $omega^(<= t)(u) = omega(u) bold(1)_(omega(u) <= t)$，度数平移配置定义为 $omega^(+m)(u) = omega(u) + m$。
]

在 $cal(U)$ 上取环境简单图 $G_cal(U)$：两字相邻当且仅当其中一个是另一个的子字。将其邻接关系限制到 $cal(T)(omega)$ 上，得到诱导树 $T(omega)$，其根为 $o$。若逐坐标地有 $omega_1 <= omega_2$，则 $cal(T)(omega_1) subset cal(T)(omega_2)$，从而得到保持根的诱导图嵌入 $T(omega_1) arrow.r.hook T(omega_2)$；对任意存活字 $v$，平移子树 $T(theta_v omega)$ 也典范地嵌入 $T(omega)$。这些嵌入与平移、截断及度平移相容，相应的顶点集单调性与前缀封闭性合并为一条原则：存活集随配置逐坐标增大而扩大，随子树平移而自相似。

#definition[免疫存活集][
给定 $t in bb(N)$，令 $V_"imm"(omega, t) = lr(\{ u in cal(T)(omega) | omega(v) <= t " 对所有" v prec.eq u \})$，并在 $V_"imm"(omega, t)$ 上取 $G_cal(U)$ 的诱导子图，记作 $T_"imm"(omega, t)$。
]

由于免疫条件保证沿途每个顶点都未被截断，$V_"imm"(omega, t)$ 落在截断配置的存活集内，因此有典范诱导嵌入 $T_"imm"(omega, t) arrow.r.hook T(omega^(<= t))$，与 $T(omega^(<= t)) arrow.r.hook T(omega)$ 复合即得 $T_"imm"(omega, t) arrow.r.hook T(omega)$。

设 $mu$ 是 $bb(N)$ 上的概率测度。齐次 Galton–Watson 乘积测度是配置空间 $cal(U) -> bb(N)$ 上的乘积测度 $bb(P)_mu = product.co_(u in cal(U)) mu$；两阶段版本则在根处取 $mu_0$、在其余顶点取 $mu$。在 $bb(P)_mu$ 下，各坐标取值相互独立，测度在子树平移下不变；截断映射的像仍是同类型的乘积测度。两阶段测度满足根与子树的分解：根的子代数与各棵平移子树独立，前者服从 $mu_0$，后者独立同分布于 $bb(P)_mu$。由此，第 $n$ 代规模的分布与通常的 Galton–Watson 后代分布一致，无限射线存活概率的两种表述也随之吻合，两阶段情形给出 $1 - G_(mu_0)(q_"ext"(mu))$。

#theorem[二阶矩存活下界][
设 $mu$ 是 $bb(N)$ 上的概率测度，均值 $m > 1$，二阶矩有限，方差为 $sigma^2$。则存活概率满足
$ frac(m(m - 1), sigma^2 + m(m - 1)) <= p_"surv"(mu). $
]

#proof[
对第 $n$ 代规模应用 Paley–Zygmund 不等式 $m(nu)^2 <= lr((integral k^2 dif nu(k))) nu(bb(N)_(>= 1))$，再利用后代分布的一步方差递推控制二阶矩与均值的比值，令 $n -> infinity$ 取极限即得。
]

若繁殖数有界，即 $mu((M, infinity)) = 0$ 且均值不超过 $m >= 1$，则矩母函数方法给出第 $n$ 代规模的上尾指数型 Chernoff 界：对于 $1 <= n$、$k <= n$ 以及 $0 <= s <= (4 n M m^n)^(-1)$，$bb(E) e^(s Z_n)$ 有显式上界，从而 $bb(P)(Z_n >= k)$ 随偏离均值而指数衰减；该界对转移测度与树上的第 $n$ 代规模同时成立。

#theorem[增长渐近与子树可观测量的强律][
设 $mu$ 的均值 $m > 1$ 并满足 $L log L$ 条件。则几乎必然有
$ Z_n / m^n -> W_infinity, quad abs(B_R) / m^R -> W_infinity dot m / (m - 1), $
其中 $B_R$ 是根的测地球。进一步，对任意可测且可积的配置观测量 $g$，在事件 ${W_infinity > 0}$ 上，$g$ 沿第 $n$ 代球面以及沿半径 $R$ 的测地球所取的子树平均均几乎必然收敛。
]

#proof[
第一式是鞅极限的 $L log L$ 收敛性；测地球的体积是各代球面大小的加权和，由确定性的加权 Cesàro 比值引理得出第二式：若 $Z_n / m^n -> W > 0$ 且 $A_n / Z_n -> L$，则 $lr((sum_(n <= R) A_n)) / lr((sum_(n <= R) Z_n)) -> L$。子树平均的收敛则把这一引理逐轨道地应用于由 $g$ 诱导的加权量。
]

#example[非退化性][
取二元繁殖分布，$mu({0}) = 0$ 且 $mu({1}) = mu({2}) = 1 / 2$，则 $m = 3 / 2$；此时根的子代平均几乎必然收敛到 $m$，上述增长渐近与子树强律均非空。
]
