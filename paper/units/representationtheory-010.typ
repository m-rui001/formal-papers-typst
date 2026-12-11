== 霍尔代数、箭图表示与赫克代数

设 $cal(F)$ 为多项式玻色福克空间，即有限支撑的多重指标 $alpha : bb(N) -> bb(N)$ 上的 $bb(Q)$-值函数所成的向量空间。对每个模 $m in bb(N)$，定义线性算子
$ (partial_m f)(alpha) = (alpha_m + 1) f(alpha + e_m) $
与
$ (xi_m f)(alpha) = f(alpha - e_m) quad (alpha_m > 0) $，
其中 $e_m$ 为第 $m$ 个标准基多重指标。赋予多重指标加权次数 $"wt"(alpha) = sum_i i alpha_i$；称 $cal(F)$ 的自同态 $T$ 的次数移动为 $delta in bb(Z)$，若 $(T f)(alpha)$ 只依赖于 $f$ 在满足 $"wt"(beta) + delta = "wt"(alpha)$ 的 $beta$ 处的值。

#definition[除幂指数与正规序顶点模][
设 $A$ 为含幺结合 $bb(Q)$-代数，$X = (X_m)_(m >= 1)$ 为 $A$ 中的序列。递归定义除幂指数系数
$ E_0(X) = 1, quad E_d(X) = frac(1, d) sum_(m=1)^d X_m E_(d-m)(X) quad (d >= 1) $。
给定 $cal(F)$ 的两个算子序列 $E^+, E^-$ 与整数 $k$，正规序顶点模定义为截断和
$ V_k(E^+, E^-) = sum_(d >= k) E_d^+ E_(d-k)^- $，
其中只保留 $d <= "wt"(alpha)$ 的项。
]

#theorem[Weyl–Heisenberg 关系与玻色交换恒等式][
降算子两两交换，且对任意 $m, m' in bb(N)$ 有
$ [partial_m, xi_(m')] = cases("id" & "若" m = m', 0 & "否则") $。
若 $X, Y$ 为 $A$ 中两两交换的序列，则
$ E_n(X + Y) = sum_(u=0)^n E_u(X) E_(n-u)(Y) $；
若 $Y$ 两两交换且 $[Y_m, X_j] = delta_(j m) m gamma_m$，则
$ E_e(Y) E_d(X) = sum_(r=0)^d bold(1)_(r <= e) E_r(gamma) E_(d-r)(X) E_(e-r)(Y) $。
若 $y$ 的次数移动为 $+m$、与所有 $E_d^+$ 交换，且当 $m <= e$ 时 $[E_e^-, y] = s E_(e-m)^-$（否则为 $0$），则
$ [V_k(E^+, E^-), y] = s V_(k+m)(E^+, E^-) $。
]
#proof[交换恒等式由对次数的归纳得到，顶点模的换位关系则由截断和逐项重排得到。]

箭图一侧，设 $k$ 为环，$Q$ 为有限箭图，$W = (W_i)_(i in Q)$ 为顶点处的框模。$Q$ 的带框（并带余框）表示由一个 $Q$-表示 $V$ 与框映射 $W_i -> V_i$、$V_i -> W_i$ 组成；把 $Q$ 换成加倍箭图 $overline(Q)$（每条箭 $e : a -> b$ 添一条反向箭 $e^* : b -> a$）即得 Nakajima 的加倍带框表示。记 $v_i = dim_k V_i$、$w_i = dim_k W_i$，配对 $v dot w = sum_i v_i w_i$，并记 $n_(a b)$ 为从 $a$ 到 $b$ 的箭数。

#theorem[Nakajima 箭图簇的期望维数][
设 $q_Q$ 为 $Q$ 的 Tits 二次型，$(dot, dot)_Q$ 为其极化形式。则
$ q_Q(v) = dim op("GL")(v) - dim op("Rep")(Q, v) $，
其中 $dim op("GL")(v) = sum_i v_i^2$，$dim op("Rep")(Q, v) = sum_(a, b in Q) n_(a b) v_a v_b$。因此余切加倍带框表示空间 $bold(M)(v, w)$ 的复维数为 $2 (dim op("Rep")(Q, v) + v dot w)$，而箭图簇 $frak(M)_theta (v, w)$ 的期望复维数为
$ 2 op("def")_Q(v, w) = 2 (v dot w - q_Q(v)) = dim bold(M)(v, w) - 2 dim op("GL")(v) = 2 (v dot w) - (v, v)_Q $，
其期望实维数为 $4 op("def")_Q(v, w)$。
]
#proof[前两个等式是辛约化的维数计算，最后一个等式用极化形式展开 $q_Q(v)$。]

加倍箭图的表示空间维数是原箭图的两倍；反转全部箭保持表示空间维数、Tits 型与缺陷不变。缺陷对框维数是线性的，$op("def")_Q(v, w_1 + w_2) = op("def")_Q(v, w_1) + v dot w_2$，而对规范维数有二次展开 $op("def")_Q(v_1 + v_2, w) = op("def")_Q(v_1, w) + op("def")_Q(v_2, w) - (v_1, v_2)_Q$。

#definition[赫克代数族][
设 $M$ 为指标集 $B$ 上的 Coxeter 矩阵，$R$ 为交换半环。Iwahori–Hecke 代数 $cal(H)_R(M, c)$ 由 $T_i$ 生成，满足 $T_i^2 = c T_i + 1$ 与 $M$ 的齐次辫关系；双参数赫克代数 $cal(H)_(mu, nu)(M, R)$ 由 $u_i$ 生成，满足 $u_i^2 = mu u_i + nu$ 与辫关系；零赫克代数 $cal(H)_0(M, R)$ 由幂等元 $pi_i$ 生成，满足 $pi_i^2 = pi_i$ 与辫关系。型 $"GL"_n$ 的有限赫克代数（$t$-约定，$t in R^times$）由 $T_0, dots, T_(n-2)$ 生成，满足 $T_i^2 = (t - 1) T_i + t$、相邻辫关系与远距交换关系；其仿射扩张再添两两交换的可逆 Laurent 生成元 $X_0^(plus.minus 1), dots, X_(n-1)^(plus.minus 1)$ 及交叉关系。
]

#theorem[基定理][
设 $(W, S)$ 为 $M$ 的 Coxeter 系统。对 $w in W$ 取任一约化字 $s_(i_1) dots s_(i_l)$，令 $T_w = T_(i_1) dots T_(i_l)$，双参数与零赫克情形分别记作 $u_w$ 与 $pi_w$。则 $\{T_w : w in W\}$、$\{u_w : w in W\}$、$\{pi_w : w in W\}$ 分别是相应代数的自由 $R$-基，且 $pi_u pi_v = pi_(u star v)$，其中 $u star v$ 为 Demazure 乘积。型 $"GL"_n$ 的有限赫克代数的秩为 $n!$，而其仿射扩张以
$ { X^mu T_w : mu in bb(Z)^n, w in S_n } $
为自由 $R$-基。
]
#proof[约化字上乘积的良定义性来自辫关系；张成性由对长度的归纳给出，线性无关性则由在群代数 $R[W]$ 上的左乘作用读出。]

参数退化把各族代数联系起来：$(mu, nu) = (0, 1)$ 时得到群代数 $R[W]$，$nu = 1$ 时得到 Iwahori–Hecke 代数，$(mu, nu) = (1, 0)$ 时得到零赫克代数；型 $A$ 且 $t = q^2$ 时与标准型 $A$ 赫克代数同构。在有限赫克代数中，抛物子代数 $H_J$ 以 $\{T_w : w in W_J\}$ 为基，整个代数是 $H_J$ 上的自由右模，其基由极小左陪集代表索引；元素 $(T_(w^(-1)))^(-1)$ 关于 Bruhat 序是三角的。

在 Laurent 多项式代数 $R[bb(Z)^n]$ 上，$s_i$ 交换第 $i$ 与第 $i+1$ 个指数坐标，$alpha_i$ 为第 $i$ 个单根，无除法的 Lusztig 除差算子 $Delta_i$ 由
$ (1 - X^(alpha_i)) Delta_i(f) = f - s_i(f) $
刻画。它满足扭曲 Leibniz 法则 $Delta_i(f g) = Delta_i(f) g + s_i(f) Delta_i(g)$ 与辫关系，并且
$ T_i f - s_i(f) T_i = (t - 1) Delta_i(f) $。
于是仿射赫克代数是有限赫克代数上的自由右模，基为 $\{X^mu : mu in bb(Z)^n\}$。多项式一侧，相邻交换除差算子 $partial_r$ 满足 $(X_r - X_(r+1)) partial_r(f) = f - s_r(f)$ 与型 $A$ 的全部辫关系，故 $partial_w$ 良定义；$partial_u partial_v$ 在长度可加时为 $partial_(u v)$，在长度不增时为 $0$。以阶梯单项式 $delta_n = product_i X_i^(n-1-i)$ 定义的 Schubert–Demazure 多项式 $frak(S)_w = partial_(w^(-1) w_0)(delta_n)$ 满足：当 $ell(w) <= ell(u)$ 时，$partial_u(frak(S)_w)$ 在 $u = w$ 时等于 $1$，否则为 $0$。

#theorem[Bernstein 中心与 Satake 同构][
设 $cal(H)$ 为型 $"GL"_n$ 的仿射赫克代数，$bold(1)_0 = sum_(w in S_n) T_w$。则 $f |-> f bold(1)_0$ 给出线性同构 $R[bb(Z)^n] tilde.eq cal(H) bold(1)_0$，其中心由对称 Laurent 多项式给出：
$ Z(cal(H)) tilde.eq R[bb(Z)^n]^(S_n) $。
若 Poincaré 多项式 $P_(S_n)(t)$ 在 $R$ 中可逆，则球面赫克代数 $bold(1)_0 cal(H) bold(1)_0$ 与 $R[bb(Z)^n]^(S_n)$ 作为 $R$-代数同构。
]
#proof[投影 $X^mu T_w |-> t^(ell(w)) X^mu$ 把 $cal(H) bold(1)_0$ 映到 Laurent 多项式上，中心刻画则由 PBW 基与 Lusztig 换位关系推出。]

球面侧的基元由 Hall–Littlewood 多项式给出：对反序权 $mu$，有 $P_(W_mu)(t) P_mu(X; t) bold(1)_0 = bold(1)_0 X^mu bold(1)_0$，其中 $P_(W_mu)$ 是 $mu$ 的稳定子抛物子群的 Poincaré 多项式；$P_mu(X; t)$ 是对称 Laurent 多项式，当 $mu$ 的分量均为非负整数时与标准 Hall–Littlewood 多项式一致。关于 Poincaré 多项式本身，$S_n$ 的是量子阶乘 $product_(k<n) [k+1]_q$，秩二的二面体 Coxeter 群（参数 $m$）的是 $(1 + q)[m]_q$；在特征零整环上，$S_n$ 的 Poincaré 多项式的每个根都是某个 $k <= n$ 的非平凡 $k$ 次单位根，型 $B_2$ 时恰好是四次单位根。

零赫克一侧，互补基 $hat(pi)_w$ 与负基 $bar(pi)_w = (-1)^(ell(w)) hat(pi)_w$ 同 Demazure 基一样是自由基。对有限 Coxeter 系统，右下降类 $D_R^(-1)(I)$ 恰为左弱序区间 $[alpha_I, beta_I]_L$，其中 $alpha_I = w_(0, I)$、$beta_I = w_0 w_(0, I^c)$；Norton 元 $eta_w = pi_w hat(pi)_(w_(0, J_w))$（$J_w$ 为 $w$ 的右下降集的补集）关于 Demazure 基是长度幺三角的，因而构成一组自由基。由 $eta_(alpha_I)$ 生成的左理想以 $D_R^(-1)(I)$ 为基的指标集，并且零赫克代数分解为这些左理想的直和，相应地存在完备正交幂等元。在型 $A$ 中下降类与 $n$ 的合成一一对应，故共有 $2^(n-1)$ 个。零赫克幺半群本身是 $J$-平凡的，其右弱序等同于 Demazure 整除关系。
