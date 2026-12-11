== Haar 分解、Grothendieck 不等式与次椭圆扩散

设 $bb(F)$ 为 $bb(R)$ 或 $bb(C)$。对非零向量 $v in bb(F)^(m+1)$，Householder 反射 $H(v)$ 是把 $v$ 送到 $norm(v)_2 e_0$ 的酉矩阵；更一般地，$H_k(v) = "diag"(I_k, H(v[k:]))$ 固定前 $k$ 个坐标，只在后缀上作反射。逐坐标消零投影 $Z_k = I - e_k e_k^top$ 给出矩阵行、列替换的分解 $R_k(A, w) = e_k w^top + Z_k A$ 与 $C_k(A, u) = u e_k^top + A Z_k$，而块对角嵌入把 $U(n-r)$ 提升为 $U(n)$ 的子群。这些代数恒等式是下述 Haar 分解的基础。

#theorem[Stewart–Mezzadri 单步分解][
设 $mu_g$ 是 $bb(F)^(m+1)$ 上 $U(m+1)$-不变的概率测度，且 $mu_g(lr(\{ 0 \})) = 0$。则存在酉矩阵 $V in U(m+1)$，使映射
$ (g, Q) |-> V "blk"_1(Q) H(g) $
把 $mu_g times "Haar"(U(m))$ 推前为 $U(m+1)$ 上的 Haar 概率测度。
]

#proof[反射把 $g$ 的方向化为标准基向量，于是 $U(m+1)$ 的作用分解为正交补上的 $U(m)$ 作用与一个反射，再由 Haar 测度的右不变性及 $mu_g$ 的不变性即得结论。]

把同一构造限制在后缀上并配合块尾嵌入，可得第 $r$ 步的条件分解，其中右酉矩阵可以依赖于外加的随机元。与之相配，独立同分布的高斯矩阵在把某一行或某一列替换为独立的同分布行或列之后分布不变，实、复两种情形分别给出 Ginibre 系综的相应结论。

#definition[割值与半正定松弛值][
对实矩阵 $A = (A_(i j))$，令
$ "cut"(A) = sup_(x_i, y_j in lr(\{ plus.minus 1 \})) sum_i sum_j A_(i j) x_i y_j $，
$ "sdp"(A) = sup_(d, norm(u_i) = norm(v_j) = 1) sum_i sum_j A_(i j) lr(chevron.l u_i, v_j chevron.r) $，
其中第二个上确界取遍 $bb(R)^d$ 中的单位向量族。实 Grothendieck 常数定义为 $K_G = sup_n sup_("cut"(A) > 0) "sdp"(A) / "cut"(A)$。
]

由多线性性，$"cut"(A)$ 控制一切满足 $abs(x_i) <= 1$、$abs(y_j) <= 1$ 的双线性型，且 $1 <= K_G <= 8$。

#theorem[算子 Grothendieck 不等式][
设 $(Omega, mu)$ 为测度空间，$A : L^infinity(mu) -> L^1(mu)$ 为有界线性算子。令 $"cut"(A)$ 为 $integral (A f) g dif mu$ 对可测符号函数 $f, g$ 的上确界，$"sdp"(A)$ 为同一表达式对取值于某个实 Hilbert 空间单位球的可测映射按坐标展开后的上确界。则
$ "sdp"(A) <= K_G "cut"(A) $，
且常数是最优的。
]

#proof[先在有限计数空间上把矩阵不等式用于 Gram 矩阵的坐标展开，再用可测逼近过渡到一般测度空间；最优性由有限维矩阵情形取上确界得到。]

标准高斯空间 $L^2(gamma_n)$ 上的多重指标 Hermite 基给出正交分解：记 $cal(H)_k$ 为由总次数为 $k$ 的 Hermite 多项式张成的有限维子空间，$Pi_k$ 为到它的正交投影，则 $sum_k norm(Pi_k f)^2 = norm(f)^2$，且每个 $Pi_k$ 与正交矩阵的复合交换。对有界系数序列 $(c_k)$，算子 $A = sum_k c_k Pi_k$ 给出从 $L^infinity(gamma_n)$ 到 $L^1(gamma_n)$ 的 Hermite 投影博弈；其半正定松弛值可由谱范数控制，并在维数增大时收敛到由系数序列决定的极限。若函数只依赖第零个坐标，则其三阶 Hermite 投影的范数由一维高斯积分显式给出；特别地，支集落在条带 $abs(x_0) < C$（$C <= 1$）内的函数，其三阶投影的 $L^2$ 范数被该条带的一维高斯概率控制。

#definition[抛物型 Hörmander 条件][
设 $V_0$ 与 $(V_k)_(k in kappa)$ 是实赋范空间 $E$ 上的光滑向量场。归纳地令 $cal(B)_0 = lr(\{ V_k | k in kappa \})$，并由 $cal(B)_r$ 加上 $V_0$、$V_k$ 与其中元素的一次李括号生成 $cal(B)_(r+1)$。若对每个 $x in E$ 存在 $r in bb(N)$，使 $lr(\{ W(x) | W in cal(B)_r \})$ 张成 $E$，则称该向量场族满足抛物型 Hörmander 条件。
]

向量场沿方向的作用记作 $V F$，二阶 Stratonovich 生成元为 $L F = V_0 F + (1/2) sum_k V_k (V_k F)$，李括号满足 $[V, W] F = V(W F) - W(V F)$。Kolmogorov 的例子 $V_0(q, p) = (p, 0)$、$V_k = (0, 1)$ 满足上述条件。在有限维坐标空间 $bb(R)^iota$ 上，取两个不同坐标 $i_- != i_+$ 作为边界并分别接温度 $T_-, T_+ > 0$ 的 Ornstein–Uhlenbeck 热浴，体相由保守线性场与斜对称场给出，在 $i_+$ 处施加时变强迫，由此得到边界驱动的 Langevin–Hamiltonian 扩散。其生成元与二阶 Stratonovich 算子逐点一致，并把光滑且具有多项式增长的可观测量类映入自身。由两个边界基向量出发、经线性漂移矩阵的转置与噪声矩阵反复作用生成的可控子空间，在抛物型 Hörmander 条件下于 $abs(iota)$ 步内张成全空间。

#theorem[Malliavin Gram 矩阵的严格正定性][
考虑线性矩阵方程 $dif Phi_t = (M + (1/2) sum_k N_k^2) Phi_t dif t + sum_k N_k Phi_t dif W_t^((k))$，$Phi_0 = I$，并令 $Psi_t = Phi_t^(-1)$、$K_t = integral_0^t Psi_s Q Psi_s^top dif s$。若相应向量场族满足抛物型 Hörmander 条件，则对每个 $t > 0$，$K_t$ 几乎必然正定，其最小特征值的小球概率以超多项式速度衰减，从而 $K_t$ 的逆具有任意有限阶的负矩。
]

#proof[单步 Norris 估计给出可控词过程在嵌套中点区间上的定量小偏差界，沿可控词层级迭代得到固定方向的小球估计，再用单位球面上的有限网格把方向一致化。]

条件高斯律的均值为 $Phi_t (x + integral_0^t Psi_s b(s) dif s)$，协方差为 $Phi_t K_t Phi_t^top$，二者给出转移核的高斯密度。演化的密度关于空间与时间光滑，具有高斯下界与有限的 Fisher 信息，并满足生成元与其形式伴随的对偶 $integral (L_s F) rho_s = integral F (L_s^* rho_s)$。

#theorem[等温无强迫演化的 H 定理][
设 $T_- = T_+$ 且边界强迫恒为零。沿光滑 Fokker–Planck 密度演化 $(mu_t, f_t)$，相对熵 $H_(nu_(T_+))(f_t) = integral f_t log f_t dif nu_(T_+)$ 关于 $t$ 单调不增，并且
$ integral cal(Q) dif mu_t <= T_+ abs(iota) log 2 + 2 T_+ H_(nu_(T_+))(f_t) $。
]

#proof[把 Dynkin 恒等式与 Kipnis–Landim 变分不等式沿时间积分，并利用总耗散的非负性。]

平稳态给出生成元平稳测度；等温时恒等于一的密度是平衡态；两浴模型在恒定强迫 $tau_0$ 下的平稳态是偏移高斯乘积测度，其熵产生为 $2 tau_0^2 / T$。

最后，令 $a_alpha = (alpha integral_0^infinity (1 - cos x) x^(-(alpha + 1)) dif x)^(-1 / alpha)$。当 $0 < alpha < 2$ 时该积分收敛且严格为正，并可由分部积分化为振荡积分 $lim_(R -> infinity) integral_0^R x^(-alpha) sin x dif x$。结合对称的 log-Pareto 采样密度、满足 $bb(E)[abs("Re" g)^alpha] = 1$ 的各向同性复高斯，以及高斯、指数与 Bernoulli 部分和的几乎必然增长界和偶数矩估计，这些常数给出调和化 $alpha$-稳定 LePage 级数表示的构造要素。
