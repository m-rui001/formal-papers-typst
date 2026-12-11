== 相交形式、凝聚层与模曲线

设 $iota$ 为指标集，$R$ 为严格全序交换环。对矩阵 $A = (A_(i j))_(i, j in iota)$，以 $e_i$ 记第 $i$ 个标准基向量。

#definition[相交配对与负定性][
有限支撑向量 $x = (x_i)$、$y = (y_i)$ 的相交配对为
$ lr(chevron.l x, y chevron.r)_A = sum_(i in op("supp")(x)) sum_(j in op("supp")(y)) x_i A_(i j) y_j. $
若 $i != j$ 时 $A_(i j) >= 0$，称 $A$ 非对角非负；若 $A$ 在子集 $S$ 上对称，且对每个支撑落在 $S$ 内的非零 $x$ 有 $lr(chevron.l x, x chevron.r)_A < 0$，称 $A$ 在 $S$ 上负定。若 $i, j in S$ 可由 $S$ 中一串两两相交（$A_(u v) > 0$）的指标相连，称 $i$ 与 $j$ 在 $S$ 中相交连通。
]

#theorem[负性引理][
设 $A$ 非对角非负且在 $S$ 上负定。若 $D$ 在 $S$ 外非负，而对每个 $i in S$ 有 $lr(chevron.l D, e_i chevron.r)_A <= 0$，则 $D_i <= 0$ 对所有 $i in S$ 成立。对偶地，若 $D$ 在 $S$ 外非正，且对每个满足 $D_i > 0$ 的 $i in S$ 有 $lr(chevron.l D, e_i chevron.r)_A >= 0$，则 $D$ 处处非正。
]
#proof[
把 $D$ 拆成支撑不交的正部与负部。非对角非负性使两部之间的交叉配对非负，而负部支撑在 $S$ 内且与每个 $e_i$ 的配对非正，故负部的自配对非正；$S$ 上的负定性迫使负部为零。对偶情形取相反的不等式同理。
]

零值沿正相交传播：$D$ 非负且与每个 $e_k$（$k in S$）的配对非正时，$D_i = 0$ 蕴涵与 $i$ 相交连通的每个 $j$ 亦有 $D_j = 0$；若 $S$ 两两相交连通，则 $D$ 在 $S$ 上或全为零，或处处为正。在全序域上且指标集有限时，全局负定的 $A$ 可逆，其逆矩阵元素非正，而相交连通的两指标对应的元素严格为负。爆破射影平面的双曲矩阵 $mat(delim: "(", 1, 0; 0, -1)$ 说明负定性假设不可省去。

#definition[凝聚层][
设 $X$ 为概形。$cal(O)_X$-模 $M$ 称为凝聚的，若 $M$ 为有限型，且对每个开浸入 $j : U arrow.r.hook X$ 与每个有限指标集 $I$，从有限自由模 $cal(O)_U^I$ 到 $M|_U$ 的任意态射的核仍为有限型。结构层凝聚的概形称为 Oka 凝聚概形。
]

#theorem[凝聚层的仿射刻画][
$X$ 上的 $cal(O)_X$-模 $M$ 凝聚，当且仅当 $M$ 拟凝聚，且对每个仿射开集 $U subset X$，截面模 $Gamma(M, U)$ 是 $Gamma(X, U)$ 上的凝聚模。特别地，在 $"Spec" R$ 上，相伴层 $tilde(M)$ 凝聚当且仅当 $M$ 是凝聚 $R$-模。
]
#proof[
凝聚性是 Zariski 局部的，可在一族仿射开集上逐个验证；在仿射情形它归结为环模的凝聚性。
]

凝聚层对同构、有限直和、张量积与内 Hom 封闭，并构成弱 Serre 类，故凝聚层范畴是 Abel 范畴，并给出相应的导出子范畴。局部 Noetherian 概形是 Oka 凝聚的，此时凝聚恰好等价于拟凝聚且有限型；Oka 凝聚概形上的拉回与沿有限态射的直接像保持凝聚性。Oka 凝聚性严格弱于局部 Noetherian 性：无限元多项式环的谱是 Oka 凝聚的却非局部 Noetherian。

设 $x in X$，以 $cal(O)_(X, x)$ 与 $kappa(x)$ 记茎环与剩余域。对态射 $phi : M -> N$，记 $phi_x$ 为茎上的线性映射，并定义点 $x$ 处的剩余纤维 $M(x)$ 为 $M_x$ 沿 $cal(O)_(X, x) -> kappa(x)$ 的基变换（即 $kappa(x)$ 与 $M_x$ 的张量积），以及诱导的 $kappa(x)$-线性映射 $phi(x)$。

#theorem[Nakayama 茎纤维判别][
设 $M$ 为拟凝聚有限型 $cal(O)_X$-模。则 $M(x) = 0$、$M_x = 0$ 以及 $M$ 在 $x$ 的某个开邻域上为零三者等价；零轨迹是开集，支撑是闭集。若 $M$、$N$ 拟凝聚且 $N$ 有限型，则 $phi(x)$ 满射、$phi_x$ 满射以及 $phi$ 在 $x$ 的某个开邻域上为满态射三者等价。
]
#proof[
茎环是局部环，对有限生成模应用 Nakayama 引理即得纤维与茎的等价；有限生成性把茎上的消失与满射延拓到某个开邻域。
]

若有限个截面的剩余类张成纤维 $N(x)$，它们便在 $x$ 的邻域上生成 $N$。

对数几何一侧，素幺半群理想是交换幺半群中吸收乘法、不含单位元并满足素性条件的子集。Kato 谱是素幺半群理想之集，以面局部化开集 $D(m) = lr(\{ frak(p) | m in.not frak(p) \})$ 为拓扑基。给定整体预对数图 $M -> Gamma(X, cal(O)_X)$，有连续的特征映射 $X -> op("Spec")_"Kato"(M)$；对幺半群代数 $R[P]$ 的谱，该映射是满射。空心对数幺半群 $bb(N)^r times R^times$ 携带 Kato 对数结构，其特征映射是常值。

最后考虑同余子群塔 $Gamma(N) subset.eq Gamma_1(N) subset.eq Gamma_0(N) <= op("SL")_2(bb(Z))$，前两个包含正规。Dedekind 函数 $psi(N)$ 定义为 $Gamma_0(N)$ 的指数，它在互素整数上乘性，且 $psi(p^k) = p^(k-1)(p+1)$。模 $N$ 约化给出 $Gamma_0(N) / Gamma_1(N) tilde.equiv (bb(Z) / N bb(Z))^times$ 与 $Gamma_1(N) / Gamma(N) tilde.equiv bb(Z) / N bb(Z)$，故相对指数分别为 $phi(N)$ 与 $N$，$Gamma_1(N)$ 的指数为 $phi(N) psi(N)$，而 $|op("SL")_2(bb(Z) / N bb(Z))| = N phi(N) psi(N)$。这些指数即紧化模曲线间覆盖的解析次数，在 $N >= 3$ 时含 $Gamma_1(N)$ 的覆盖需再除以二。

#theorem[模曲线的亏格公式][
设 $H$ 为 $op("SL")_2(bb(Z))$ 的有限指数子群，$X(H)$ 为其紧化模曲线。以 $epsilon_2(H)$、$epsilon_3(H)$ 记有效稳定子阶为 $2$、$3$ 的椭圆点轨道数，以 $epsilon_infinity(H)$ 记尖点轨道数。则
$ 12 (g(X(H)) - 1) = [op("SL")_2(bb(Z)) : plus.minus H] - 3 epsilon_2(H) - 4 epsilon_3(H) - 6 epsilon_infinity(H). $
]
#proof[
用 Morse 理论把作用的基本域切成有限个胞腔，Euler 示性数由各类轨道计数给出；再由 $chi = 2 - b_1$ 与 $b_1 = 2g$ 换算。
]

亏格对子群包含单调。由此得到 $X_1(N)$（$N >= 5$）的公式 $24(g_1(N) - 1) = phi(N) psi(N) - 6 sum_(d divides N) phi(d) phi(N / d)$，素数 $p >= 5$ 时 $24 g_1(p) = (p-5)(p-7)$；$X(N)$ 在 $N >= 3$ 时满足 $24(g(N) - 1) = (N-6) phi(N) psi(N)$；而 $g_0(p) = 0$ 恰在 $p in lr(\{ 2, 3, 5, 7, 13 \})$ 时成立。$Gamma_1(N)$ 在 $gamma infinity$ 处的尖点宽度为 $N / op("gcd")(N, abs(gamma_(1 0)))$。在 $N = 3$ 时，$X_1(3)$ 亏格为零，恰有两个尖点与唯一的三阶椭圆点，覆盖 $X_1(3) -> X(1)$ 在两尖点处的分歧指数为 $1$ 与 $3$，故由 Riemann–Hurwitz 公式 $X_1(3) tilde.equiv hat(bb(C))$。

尖点群是零次尖点除子模去模单位的主除子所得的群，它典范地单射到 $op("Pic")^0(X(H))$。若模单位的尖点阶矩阵 $M$ 非退化，则尖点群的阶整除 $abs(op("det") M)$。Takagi–Yu 公式断言，对素数 $p >= 5$，
$ abs(cal(C)(Gamma_1(p))) = lr(( p product_(chi) frac(1, 4) B_(2, chi) ))^2, $
其中乘积遍历模 $p$ 的非平凡偶 Dirichlet 特征；特别地该尖点群有限。在 $p = 3$ 时尖点群平凡而公式右端等于 $9$，说明 $p >= 5$ 的假设是精确的。
