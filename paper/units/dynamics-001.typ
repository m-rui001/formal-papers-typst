== 平均性、Banach 密度与平均拓扑维数

#definition[Følner 不变性与 Banach 密度][
设 $G$ 为离散群，$Y$ 为带 $G$ 作用的集合。有限集 $S subset.eq G$ 称为 $(F, epsilon)$-不变，若 $S != emptyset$，且当有限集 $F subset.eq G$ 非空时
$ abs(inter.big_(g in F) g dot S) > (1 - epsilon) abs(S). $
对非空有限集 $F subset.eq G$ 与 $y in Y$，令轨道密度为
$ d_F(A,y) = frac(abs(\{g in F | g dot y in A\}), abs(F)). $
相应地，$A subset.eq Y$ 的上、下 Banach 密度为
$ beta^+(A) = op("sup")_F op("inf")_(y in Y) d_F(A,y), quad beta^-(A) = op("inf")_F op("sup")_(y in Y) d_F(A,y). $
有限非空集 $Phi_n subset.eq G$ 构成 Følner 序列，若对每个 $g in G$，对称差 $(g Phi_n) without Phi_n union Phi_n without (g Phi_n)$ 的基数与 $abs(Phi_n)$ 之比趋于 $0$；沿该序列取相应上密度。
]

#theorem[可平均性、稳定性与 Bohr 差集][
离散群 $G$ 可平均当且仅当对每个有限 $F subset.eq G$ 与 $epsilon>0$，存在 $(F,epsilon)$-不变的有限集。Kerr–Szabó 稳定性断言，小比例子集仍保持这种不变性；大基数强制则表明，扩大测试集后不变集可以任意大。对可数离散可平均群，所有 Følner 序列的序列上密度上确界等于 $beta^+$，并在每个子集上由某条 Følner 序列达到。对可数阿贝尔群，若 $A$ 有正上密度，Bogoliuboff–Følner 差集定理给出 $0$ 的 Bohr 邻域 $B$ 与零上密度集 $Z$，使 $B without Z subset.eq (A-A)$；因此 $(A-A)-(A-A)$ 是 $0$ 的 Bohr 邻域。分片 Bohr 集必为分片 syndetic 集，故有正上密度；偶数集是分片 Bohr 集，而 $lr(\{0\})$ 不是。
]

#theorem[变分描述、紧性间隙与 Ornstein–Weiss 覆盖][
设紧可度量空间 $X$ 上有可数离散群 $G$ 的连续作用。对闭集 $A subset.eq X$，$beta^+(A)$ 等于所有 $G$-不变 Borel 概率测度 $mu$ 的 $mu(A)$ 之上确界，并在某个测度处达到；对开集 $U$，$beta^-(U)$ 等于相应下确界，也达到。若闭集 $A$ 与开集 $B$ 满足对每个不变概率测度都有 $mu(A)<mu(B)$，则 Kerr 紧性间隙引理给出正间隙与统一的 Følner 轨道计数估计。可测情形中，本质自由的保概率作用容许任意小余测度的 Ornstein–Weiss 可测 Følner 城堡覆盖，因而具有 $(c,epsilon)$-性质。
]

#definition[平均拓扑维数与 Gromov 宽度维数][
有限开覆盖 $cal(U)$ 的交叠阶为
$ op("ord")(cal(U)) = op("sup")_(x in X) abs(\{U in cal(U) | x in U\}), $
其覆盖维数是所有细分开覆盖的阶之下确界。对有限集 $S subset.eq G$，群连接由
$ cal(U)_S = lr(\{ inter.big_(g in S) g^(-1) U_g | U_g in cal(U) \}). $
平均拓扑维数 $op("mdim")(G arrow.r X)$ 是使充分 Følner 窗口上 $op("ord")$ 与覆盖维数增长率可任意小的最小非负数，无界时取 $infinity$。等价地，Gromov 宽度维数 $op("widim")_epsilon(X,rho)$ 是紧可度量目标空间覆盖维数的最小值，使得存在连续映射且每条纤维的 $rho$-直径小于 $epsilon$；它关于 $epsilon$ 单调，满足
$ op("sup")_(epsilon>0) op("widim")_epsilon(X,rho) = op("dim")(X), $
并随 $epsilon -> 0^+$ 收敛到覆盖维数。以动力度量取 Fekete 极限所得度量平均维数与 $op("mdim")$ 一致。
]

#theorem[满移位与 Sturmian 子移位的平均维数][
群连接的覆盖维数在紧 Hausdorff 空间上满足次可加性。结合立方覆盖阶下界与 Brouwer 不动点定理，可得 $[0,1]^M$ 的覆盖维数至多 $M$。由此，对具有计数测度 Følner 集的无限可数可平均群 $G$，
$ op("mdim")(G arrow.r ([0,1]^d)^G) = d, quad op("mdim")(G arrow.r ([0,1]^bb(N))^G) = infinity. $
对路径连通紧可度量字母表 $K$，二侧满移位 $(K^bb(Z), sigma)$ 具有完全正平均维数与完全无限拓扑熵，且这些性质传给所有非平凡紧可度量因子。另一方面，Beatty–Sturmian 支撑构造在 $([0,1]^d)^bb(Z)$ 中给出闭移位不变子移位，使每个 $rho in [0,d]$ 恰为某个子移位的平均维数。
]

#proposition[Laurent 多项式的 Mahler 测度][
令 $R_d = bb(Z)[u_1, u_1^(-1), dots, u_d, u_d^(-1)]$。它是整环、Noether 环与唯一分解环，其单位恰为带符号单项式。对 $c in (bb(C)^times)^d$ 取值，并令
$ M(f) = op("exp")( integral_([0,1]^d) op("log") abs(f(e^(2 pi i theta))) dif theta ), quad M(0)=0. $
对每个非零 $f in R_d$，被积函数可积，且
$ 1 <= M(f) <= sum_m abs(f_m). $
因此 $abs(op("log") M(f)) = op("log") M(f)$。
]
