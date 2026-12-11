== 集中不等式：希尔伯特空间、无放回抽样与自归一化

指数矩方法是贯穿本节的主线。设 $psi : bb(R) -> bb(R)$，其逆勒让德变换是
#definition[逆勒让德变换][
  $(cal(T) psi)(x) = inf_(t > 0) t^(-1) (psi(t) + x)$。
]
当 $psi$ 在 $(0, infinity)$ 上非负且 $x >= 0$ 时，该值非负、对 $psi$ 单调，并且不超过 $s^(-1) (psi(s) + x)$；若两个剖面 $psi_1, psi_2$ 都使 $t^(-1) psi_i(t)$ 在 $(0, infinity)$ 上单调且下有界，则变换对剖面次可加。变换对 $(psi, x)$ 正齐次，把 $psi(t)$ 换成 $psi(b t)$ 相当于把结果乘以 $b$。二次剖面 $psi(t) = v t^2 / 2$ 的变换恰为 $sqrt(2 v x)$；对有理障碍 $psi(t) = v t^2 / (2(1 - c t))$，相应的下确界为 $c x + sqrt(2 x v)$，因而它既给出上界，也在剖面取等时给出精确值。与之配套的标量工具是阶乘尾界：对 $q > 2$ 与 $x >= 0$ 有 $sum_(k >= q) x^k / k! <= min(1/q, 1/5) x exp(x)$。

把它与双曲余弦不等式结合，就得到希尔伯特空间中与维数无关的指数界。
#theorem[希尔伯特空间中的 Pinelis–Hoeffding 不等式][
  设 $H$ 为可分实希尔伯特空间，$(Y_i)_(i in s)$ 为 $H$ 中相互独立、零均值的随机向量，且几乎必然有 $norm(Y_i) <= d_i$。则对 $t >= 0$，
  $ P( norm(sum_(i in s) Y_i) >= t ) <= 2 exp( - t^2 / (2 sum_(i in s) d_i^2) ). $
]
#proof[
  先对和的双曲余弦矩建立由各分量界 $d_i$ 控制的乘积型上界，再结合 $cosh u >= exp(u) / 2$ 与 Markov 不等式优化参数。
]
若进一步有 $norm(Y_i) <= M$ 且 $integral norm(Y_i)^2 dif P <= sigma^2$，则 Pinelis–Bennett 的累计量形式给出更精细的指数界，其经验平均版本即 Smale–Zhou 的置信界；对数型 Bernstein 不等式把偏差写成 $log(2/eta)$ 的函数，并可直接用于乘积网格上的两样本 U 统计量。

抽样不放回时，偏差可以进一步改进。Hoeffding 的凸序控制断言：对有限总体上的得分 $v$、样本量不超过总体大小 $n$ 的无放回样本以及凸函数 $phi$，无放回样本和的 $phi$ 的平均不超过有放回独立样本和的相应平均；因此超几何分布的尾概率被二项分布控制，由此得到加性下尾界与半均值下尾界。
#theorem[无放回抽样的浓度][
  设 $A$ 为实内积空间 $H$ 的有限子集，$f : A -> H$ 满足 $norm(f(u)) <= gamma$，记 $mu = abs(A)^(-1) sum_(u in A) f(u)$，并设 $1 <= s <= abs(A)$。对均匀随机的大小为 $s$ 的子集 $Q subset A$，
  $ integral cosh( h norm( sum_(u in Q) f(u) - s mu ) ) dif P <= exp( 2 h^2 gamma^2 s (1 - (s - 1) / abs(A)) ). $
  特别地，相应的尾概率指数界比有放回情形多出有限总体修正因子 $1 - (s - 1) / abs(A)$。
]
#proof[
  沿前向 Serfling 鞅逐个揭示样本并条件化，每一步用 Pinelis 的双曲余弦不等式控制条件矩，累乘后即得所述矩母函数界。
]

伯努利变量的最优次高斯常数由对数赔率决定。
#lemma[中心化伯努利变量的 Kearns–Saul 界][
  设 $X$ 为参数 $p in (0, 1)$ 的伯努利变量，$beta_p = log((1 - p) / p)$，并令 $K(p) = (1 - 2 p) / (4 beta_p)$，在 $p = 1/2$ 时取 $K(p) = 1/8$。则对一切 $t in bb(R)$ 有
  $ E exp(t (X - p)) <= exp(K(p) t^2), $
  且常数最优：若 $E exp(t (X - p)) <= exp(A t^2)$ 对所有 $t$ 成立，则 $K(p) <= A$。
]
#proof[
  令 $psi_p(s) = - p s + log(1 - p + p exp(s))$。比值 $psi_p(s) / s^2$ 的严格单峰性表明：当 $p < 1/2$ 时它在 $(0, 2 beta_p]$ 上严格递增，当 $p = 1/2$ 时它在 $(0, infinity)$ 上严格递减且恒小于 $1/8$；其峰值正是 $K(p)$。
]

卡方尾界给出线性降维的保证。
#theorem[Johnson–Lindenstrauss 引理][
  设 $M >= 2$，$0 < eta < 1$，且 $k >= 4 log M / (eta^2 / 2 - eta^3 / 3)$。则 $bb(R)^n$ 中任意 $M$ 个点可经线性映射映入 $bb(R)^k$，使任意两点距离保持在 $(1 - eta)$ 与 $(1 + eta)$ 之间。内积保持版本把 $M$ 换成 $N^2 + 1$。
]
#proof[
  先证卡方变量的上尾界 $P(chi^2_k >= (1 + eta) k) <= exp(- k (eta^2 / 2 - eta^3 / 3) / 2)$ 以及 $eta < 1$ 时的下尾界 $exp(- k eta^2 / 4)$，再对高斯投影的平方范数应用双侧偏差的联合界。
]

最后考虑自归一化情形。称可积的零均值随机变量 $X$ 为重左的，若对每个 $a > 0$ 都有 $integral T_a(X) dif P <= 0$，其中 $T_a(x) = min(abs(x), a) op("sgn")(x)$；对称分布的变量必重左。单步不等式 $integral exp(t X - t^2 X^2 / 2) dif P <= 1$（$t >= 0$）使相应的指数过程成为上鞅。
#theorem[Bercu–Touati 自归一化不等式][
  设 $(xi_n)$ 为关于滤子条件重左的鞅差序列，$M_n$ 为其部分和，$V_n$ 为其二次变差。则对 $x > 0$、$a >= 0$、$b > 0$ 与 $y in bb(R)$，
  $ P( x <= M_n / (a + b V_n) and y <= V_n ) <= exp( - x^2 (a b + b^2 y / 2) ). $
]
取 $a = 0$、$b = 1$ 即得平方根型自归一化不等式及其截断形式；条件对称的情形给出高斯混合型尾界，$L^p$ 正则化形式则给出更尖锐的指数。

同一工具箱还覆盖若干相邻方向：几何随机变量之和的 Janson 上尾不等式及其序贯等待时间递推；$k$ 元独立下 $[0, 1]$ 值随机变量和的 Schmidt–Siegel–Srinivasan 界，其证明把偶数阶矩转移到独立乘积空间；高斯二次型的集中、多探针 Hutchinson 迹估计的无偏性，以及由高斯对数 Sobolev 不等式得到的无维 Lipschitz 集中；非齐次随机图邻接矩阵算子范数的非渐近集中；有限群稀疏平均算子的谱逼近；以及重对数律与经验过程的强耦合，后者的偏差阶为 $O(log n / sqrt(n))$，Kolmogorov–Smirnov 统计量的相应阶为 $O(log n / n)$。
