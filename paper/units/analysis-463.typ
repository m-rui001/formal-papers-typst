== Walsh–Fourier 级数、二进鞅与 Hardy 空间

设 $G = (bb(Z)/2bb(Z))^bb(N)$ 为 Cantor 二进群，运算为逐坐标模 $2$ 的加法，赋乘积离散拓扑，记 $e_n$ 为第 $n$ 个坐标单位向量。每个坐标上的均匀概率测度作可数无穷乘积，得到 $G$ 上的归一化 Haar 概率测度 $mu$，它在左平移下不变。固定前 $n$ 个坐标的集合是 $n$ 阶二进柱集 $I_n(x)$，并记 $I_n = I_n(0)$；有 $mu(I_n(x)) = 2^(-n)$，而 $I_M$ 的补集可按前一个或前两个非零坐标分解为互不相交的柱集。第 $k$ 个 Rademacher 函数 $r_k(x) = (-1)^(x_k)$ 是群特征，族 $(r_k)$ 在 $mu$ 下相互独立且均值为零。若 $n = sum_k n_k 2^k$ 为二进制展开，则 $n$ 阶 Walsh–Paley 函数为 $w_n(x) = product_k r_k(x)^(n_k)$。乘法规则表明 $w_m w_n$ 是下标为 $m$ 与 $n$ 按位异或的 Walsh 函数；$(w_n)_(n in bb(N))$ 是 $L^2(G, mu)$ 的完备标准正交基。在 $[0,1)$ 上由二进制数字给出同一组函数，此时 Walsh 多项式在 $L^1([0,1))$ 中稠密，并成立 Parseval 恒等式与 $L^2$ 收敛性。

Walsh–Dirichlet 核为 $D_n = sum_(k<n) w_k$，Fejér 核为 $K_n = n^(-1) sum_(k=1)^n D_k$。Yano 的估计给出 $integral_G abs(K_n) dif mu <= 2$，并且 $n K_n$ 可按 $n$ 的二进制块逐段展开。二进制变差 $V(n) = n_0 + sum_(k>=1) abs(n_k - n_(k-1))$ 等于 $n$ 的分离二进制段数的两倍，且 $lim_(n -> infinity) (n log n)^(-1) sum_(k=1)^n V(k) = 1/(2 log 2)$。

#proposition[Dirichlet 核的闭式][对每个 $n$ 有
$ D_(2^n)(x) = cases(2^n & "若" x in I_n, 0 & "否则") $，
且当 $j <= 2^m$ 时 $D_(j+2^m) = D_(2^m) + w_(2^m) D_j$。于是对 $f in L^1(G)$，部分和 $S_n f = f * D_n$ 满足 $(S_(2^n) f)(x) = 2^n integral_(I_n(x)) f dif mu$。]

#proof[按二进制数字把 $k < 2^n$ 分组，用乘法规则与正交性求和即得闭式与递推式；$2^n$ 阶部分和的积分表示就是 $D_(2^n)$ 的闭式代入卷积公式。]

以 $cal(F)_n$ 记由前 $n$ 个坐标生成的 $sigma$-代数，则 $(cal(F)_n)$ 构成二进滤子，而 $E_n f = S_(2^n) f$ 正是 $f$ 关于 $cal(F)_n$ 的条件期望。Doob 的弱型 $(2,2)$ 不等式把截断极大函数的分布与 $integral_G F_N^2 dif mu$ 联系起来；极大函数与平方变差之间成立停时型 good-$lambda$ 分布不等式。

#definition[二进 Hardy 空间][设 $F = (F_n)$ 为二进鞅，其差分为 $d_0 F = F_0$、$d_(n+1) F = F_(n+1) - F_n$。令 $F^*(x) = sup_n abs(F_n(x))$，$S(F)(x) = (sum_(n=0)^infinity (d_n F(x))^2)^(1/2)$。对 $0 < p < infinity$ 置 $norm(F)_(H_p) = norm(F^*)_(L^p)$，满足它有限的二进鞅组成 $H_p(G)$。对 $t in G$，共轭变换定义为 $tilde(F)^((t))_N = sum_(n=0)^N r_n(t) d_n F$。]

#theorem[Burkholder–Gundy 平方函数等价][对每个 $0 < p < infinity$ 存在只依赖 $p$ 的常数 $alpha_p, beta_p > 0$，使任意二进鞅 $F$ 满足
$ alpha_p norm(S(F))_p <= norm(F)_(H_p) <= beta_p norm(S(F))_p $。
特别地，$F in H_p(G)$ 当且仅当 $S(F) in L^p(G)$；共轭变换的 $H_p$ 拟范数与 $F$ 的拟范数一致地可比，并对有限步变换成立
$ A_p^p norm(S(F))_p^p <= sup_N integral_G norm(tilde(F)^((t))_N)_p^p dif mu(t) <= B_p^p norm(S(F))_p^p $。]

#proof[对截断的极大函数与平方变差用 good-$lambda$ 不等式作层蛋糕吸收，再令截断水平趋于无穷。共轭变换的情形由 Rademacher–Khintchine 不等式对参数 $t$ 积分得到。]

零均值二进 $p$-原子是支撑在某个柱集 $I_m(x_0)$ 上、均值为零且绝对值不超过 $2^(m/p)$ 的可测函数，常值函数 $1$ 也算作原子。标准原子 $a_(p,m) = 2^(m(1/p-1))(D_(2^(m+1)) - D_(2^m))$ 支撑在 $I_m$ 上，且满足 $norm(a_(p,m))_(H_p) = 1$。

#theorem[Weisz 原子分解][设 $0 < p <= 1$。每个 $F in H_p(G)$ 可表为 $F_n = sum_(k=0)^infinity mu_k S_(2^n) a_k$，其中 $a_k$ 为简单二进 $p$-原子且 $sum_k abs(mu_k)^p < infinity$；反之任何这样的表示给出 $H_p(G)$ 中的鞅，并满足 $norm(F)_(H_p)^p <= sum_(k=0)^infinity abs(mu_k)^p$。相应的原子下确界拟范数与 $H_p$ 拟范数等价，上界常数为 $1$。]

#proof[取可预测停时为 $|F_(n+1)|$ 首次超过 $2^k$ 的时刻，把差分按停时分解为零均值柱集原子与常值原子；$ell^p$ 可和性保证级数逐点收敛，原子的极大函数被 $2^(m/p)$ 乘以所在柱集的示性函数控制。]

#corollary[Weisz 次线性算子准则][设 $0 < p <= 1$，$T$ 为把二进鞅映为 $G$ 上可测函数的次线性算子。若对常值原子有 $norm(T a)_p <= A$，对每个零均值原子有 $norm(T a)_p <= B$，则存在只依赖 $p, A, B$ 的常数 $C$ 使 $norm(T F)_p <= C norm(F)_(H_p)$。]

回到 $[0,1)$，强 Cesàro 极大算子定义为 $sigma^* f(x) = sup_(n>=1) n^(-1) sum_(k=1)^n abs(S_k f(x))$。它可测且次可加；其平方平均由 Cauchy–Schwarz 不等式化为 $2$ 的幂次块上的均方部分和，后者又由二进 Walsh–Littlewood–Paley 平方函数控制。偏移二进极大算子族 $M_p$ 各自满足弱型 $(1,1)$ 不等式，其加权和的常数为 $24$。

#theorem[Rodin 弱型不等式][对 $[0,1)$ 上可积的 $f$ 与 $t > 0$ 有
$ t abs(lr(\{ x in [0,1) : sigma^* f(x) > t \})) <= 1024 integral_0^1 abs(f(x)) dif x $。]

#proof[在高度 $t_0$ 处作二进 Calderón–Zygmund 分解 $f = g + sum_q b_q$。好部由 $L^2$ 估计与平方函数控制；坏部利用二进异或配对与低频系数相消，逐块求和后得到与 $integral abs(f)$ 成比例的界。]
