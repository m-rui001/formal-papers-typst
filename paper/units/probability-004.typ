== Borel–Cantelli 引理的精细化

设 $(Omega, mu)$ 为测度空间，$(E_n)_(n in bb(N))$ 为 $Omega$ 的子集列，并记
$ op("limsup") E_n = inter.big_(m) union.big_(n >= m) E_n $。
经典的第一 Borel–Cantelli 引理用 $sum_n mu(E_n) < infinity$ 保证 $mu(op("limsup") E_n) = 0$。下面把这一条件换成相邻事件之差的级数，并给出定量的加强。

#definition[相邻差与窗口差][
对 $m, n in bb(N)$，令
$ D_n^+ = E_(n+1) without E_n, quad D_n^- = E_n without E_(n+1) $，
分别称为前向与后向相邻差。更一般地，$m$ 阶前向窗口差与后向窗口差为
$ F_n^(m) = E_(n+m) inter inter.big_(j < m) E_(n+j)^c, quad B_n^(m) = E_n inter inter.big_(1 <= j <= m) E_(n+j)^c $。
前者由那些落入 $E_(n+m)$ 而避开了此前 $m$ 个事件的点组成，后者由属于 $E_n$ 而避开其后 $m$ 个事件的点组成。有限时域 $[n, N]$ 上的最后出现事件为 $E_i inter inter.big_(i < j <= N) E_j^c$。
]

把尾并按首次进入分解：
$ union.big_(k >= n) E_k = union.big_(j < m) E_(n+j) union union.big_(k >= n) F_k^(m) $。
对 $m = 1$，这就是相邻差分解，也是下面定理的最常用情形。

#theorem[m 阶窗口差 Borel–Cantelli 定理][
若
$ op("liminf")_(n -> infinity) sum_(j < m) mu(E_(n+j)) = 0 $
且 $sum_n mu(F_n^(m)) < infinity$，则 $mu(op("limsup") E_n) = 0$，即几乎每个点只属于有限多个 $E_n$。在测度空间上，若 $mu(E_n) -> 0$ 且 $sum_n mu(B_n^(m)) < infinity$，则同一结论成立；并且 $m$ 增大时后向窗口差级数单调不增。
]
#proof[将尾并分解为前 $m$ 项与各窗口差之并，用外测度的次可加性得到尾并上界，再令起点趋于无穷。]

取 $m = 1$ 得相邻差形式：若 $op("liminf")_n mu(E_n) = 0$，且前向级数 $sum_n mu(D_n^+)$ 或后向级数 $sum_n mu(D_n^-)$ 收敛，则 $mu(op("limsup") E_n) = 0$。两个级数都收敛时还有 Barndorff–Nielsen 不等式
$ mu(op("limsup") E_n) <= op("liminf")_n mu(E_n) $。
对有限个事件，Hunter–Worsley 的生成树界给出
$ mu(union.big_(k <= n) E_k) <= sum_(k <= n) mu(E_k) - sum_(1 <= k <= n) mu(E_k inter E_(pi(k))) $，
其中 $pi(k) < k$；Kounias 的锚点相减界是其特例，对嵌套链等号成立。

#lemma[集合型 Fatou–Borel–Cantelli 不等式][
对任意子集列 $(A_n)$，
$ mu(op("liminf") A_n) <= op("liminf")_n mu(A_n) $；
若 $mu$ 为有限测度，则反向不等式
$ op("limsup")_n mu(A_n) <= mu(op("limsup") A_n) $
也成立。特别地，若 $mu(A_n) >= c$ 对无穷多个 $n$ 成立，则 $mu(op("limsup") A_n) >= c$。
]
#proof[头交 $inter.big_(n >= m) A_n$ 递增而尾并递减，分别用测度沿单调列的连续性。]

同类的反向估计给出下尾界。在概率空间上，若 $H$ 可积且 $H <= B$ 几乎处处，$a < B$，则
$ (integral H dif mu - a) / (B - a) <= mu(lr(\{ H >= a \})) $；
若 $Z >= 0$ 且 $Z$、$Z^2$ 可积，则对任意 $t >= 0$，
$ max(0, integral Z dif mu - t)^2 <= mu(lr(\{ Z >= t \})) integral Z^2 dif mu $。

记前缀计数 $N_n = sum_(k < n) 1_(E_k)$，以及相关比
$ R_n = (sum_(k < n) mu(E_k))^2 / (sum_(i < n) sum_(j < n) mu(E_i inter E_j)) $。

#theorem[Kochen–Stone 不等式][
在有限测度空间上，若 $sum_n mu(E_n) = infinity$，则
$ op("limsup")_(n -> infinity) R_n <= mu(op("limsup") E_n) $。
]
#proof[对 $N_n$ 与确定性权 $sum_(k < n) mu(E_k)$ 的乘积用 Cauchy–Schwarz 不等式，再除以二阶矩并取极限。]

#theorem[Philipp 定量 Borel–Cantelli 律][
设 $S_n = sum_(k < n) mu(E_k)$ 发散，且事件列满足单侧混合条件，其混合系数序列 $(c_k)$ 可和。则对每个 $epsilon > 0$，几乎处处有
$ N_n - S_n = O(S_n^(1/2) (log S_n)^(3/2 + epsilon)) $。
]
#proof[先由混合条件得到窗口计数的二阶矩界
$ integral (N_(a,b) - (S_b - S_a))^2 dif mu <= (1 + 2 sum_k c_k) (S_b - S_a) $，
再把 $[0, n)$ 分成二进块并沿链逐块估计。]

若事件列两两拟独立，即 $mu(E_i inter E_j) <= mu(E_i) mu(E_j)$，则二阶矩估计给出 Erdős–Rényi 强律 $N_n / S_n -> 1$ 几乎处处；对两两独立的实随机变量列，相应的上尾可和条件给出极值上极限定律。同一思路还可用于多参数二进格点：若可数参数集上 $integral norm(Phi(omega, p)) dif mu <= Psi(p)$，且权 $p_0^(-epsilon)$ 在该参数集上可和，则在同一个与 $epsilon$ 无关的全测度集上同时得到一致的定量界。

#theorem[Lévy 条件 Borel–Cantelli 二分律][
设 $(cal(F)_n)$ 为流，$E_n in cal(F)_n$，且 $mu$ 有限。令
$ p_k = mu(E_(k+1) mid cal(F)_k), quad A_n = sum_(k < n) p_k $。
则几乎处处
$ omega in op("limsup") E_n quad <=> quad sum_k p_k(omega) = infinity $；
并且在补偿子发散的事件上，Dubins–Freedman 比率律给出 $N_n / A_n -> 1$ 几乎处处。
]
#proof[对补偿序列 $1_(E_(k+1)) - p_k$ 用鞅收敛定理与 Kronecker 引理；加权补偿鞅有一致的平方可积界，因而几乎处处收敛。]

对单个子 $sigma$-代数 $cal(F)$，条件概率 $mu(A mid cal(F))$ 满足条件第一 Borel–Cantelli 引理、条件 $m$ 阶 Barndorff–Nielsen 定理与条件 Kochen–Stone 定理；条件独立事件族对这些运算封闭。

上述条件不可减弱。在 $[0, 1]$ 上取 $E_n = (0, 1 / (n+1)]$，则 $sum_n mu(E_n) = infinity$，但前向相邻差级数为 $0$、后向相邻差级数为 $1$，而 $mu(op("limsup") E_n) = 0$；周期性的 $m$ 阶谐波区间族表明，$m$ 阶窗口差级数的收敛性严格强于任何低阶。Kochen–Stone 的二阶矩条件在二进打字机区间上达到尖锐，Philipp 定理中混合系数的可和性与概率级数的发散性也都不能去掉。
