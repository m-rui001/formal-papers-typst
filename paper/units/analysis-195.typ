== 低维紧凸族的 Lipschitz 选择与紧量子群的 Haar 理论

设 $X$ 为实赋范向量空间，$M$ 为扩张伪度量空间。对自然数 $m$，记 $cal(K)_m(X)$ 为 $X$ 中所有非空紧凸子集 $K$ 所成的族，其中 $K$ 的仿射包的方向空间的实维数不超过 $m$。零维成员恰为单点集，一维成员恰为闭线段；若 $X$ 有限维且维数不超过 $m$，则一切非空紧凸集都属于 $cal(K)_m(X)$。有限性指数 $ell(m, X) = min(m+1, "dim"_(bb(R)) X)$ 与有限性数 $N(m, X) = 2^(ell(m, X))$ 分别控制平衡加细的深度与有限性原理所需的点数。

#definition[平衡加细与核][设 $F$ 为从 $M$ 到 $X$ 的子集族的映射，$lambda > 0$。对每个 $x in M$ 令
$ cal(B)_l a m b d a b d a(F)(x) = inter.big_(z in M) (F(z) + overline(B)(0, lambda d(x, z))) $，
其中 $overline(B)(0, r)$ 为闭球。若对一切 $x in M$ 有 $G(x) subset.eq F(x)$ 与 $G(x) in cal(K)_m(X)$，且对一切 $x, y in M$ 有 $d_H(G(x), G(y)) <= gamma d(x, y)$，则称 $G$ 为 $F$ 的 $gamma$-核。]

每个 $lambda$-Lipschitz 选择都取值于 $cal(B)_l a m b d a b d a(F)$，所以 $cal(B)_l a m b d a b d a$ 的不动点恰好是 $lambda$-Hausdorff-Lipschitz 映射，而 $G$ 是 $gamma$-核当且仅当 $cal(B)_gamma(G) = G$。沿参数序列反复加细所得的映射在逐点非空且再加一步不再变化时即为核。两个猜想彼此等价；$m = 0$ 时二者无条件成立，此时两点上的 $1$-Lipschitz 选择已给出全局的 $1$-Lipschitz 选择。

#theorem[有限性原理][设 $F$ 的值均在 $cal(K)_m(X)$ 中。若 $F$ 在每个基数不超过 $N(m, X)$ 的有限集上都容许 $1$-Lipschitz 选择，则存在依赖于 $M$、$X$ 与 $m$ 的常数 $gamma > 0$，使 $F$ 有全局的 $gamma$-Lipschitz 选择。]

#proof[反复作平衡加细，深度取为有限性指数；有限选择条件保证每一步逐点非空，于是加细稳定为一个核，再对核取选择子即得所需映射。]

该原理是尖锐的：$N(1, bb(R)^2) = 4$ 不能换成 3，即使限制在四个点的伪度量空间上也不存在一致的常数。

#theorem[Steiner 型选择子][在任意实赋范空间中，$cal(K)_1(X)$ 上的线段中点选择子关于 Hausdorff 距离是 $1$-Lipschitz 的。在 $d$ 维欧氏空间中，由单位球面上支撑函数的积分给出的 Steiner 点属于 $K$，且关于 Hausdorff 距离是 $d$-Lipschitz 的。于是维数不超过 $d$ 的有限维实赋范空间上存在常数 $max(d^3, 1)$ 的选择子，而在维数不超过 2 的实内积空间中常数可取 2。]

#proof[中点选择子与线段端点的次序无关，其 Lipschitz 性归结为赋范空间中点的不等式；Steiner 点的常数来自支撑函数之差在球面上的积分估计。有限维情形通过 Auerbach 基同构搬到欧氏空间。]

记 $e(M, X)$ 为 $X$ 相对于 $M$ 的 Lipschitz 延拓常数，即把任意子集上具有有限 Lipschitz 半范数的映射延拓到全空间所需放大因子的下确界。

#theorem[延拓常数的界][恒有 $e(M, bb(R)) = 1$，只要 $M$ 含两个距离有限且为正的点。实内积空间的子集到实 Hilbert 空间的延拓常数不超过 1，在非平凡情形等于 1。有限维实赋范空间满足 $e(M, X) <= sqrt("dim"_(bb(R)) X)$；维数不超过 2 时有 $e(M, X) <= 4/3$，且此界可达。]

#proof[实直线与坐标空间的情形由 McShane–Whitney 的上确界构造给出，Hilbert 空间的情形是 Kirszbraun 定理；一般有限维情形由投影常数控制，二维的界则由 Chalmers–Lewicki–Rieffel 的构造得到。]

现在转向代数紧量子群。设 $A$ 为复 Hopf $*$-代数，$Delta$、$S$、$epsilon$ 分别为余乘、对极与余单位。线性泛函 $h$ 称为左不变积分，若对一切 $a in A$ 有 $(id times.o h) Delta(a) = h(a) 1$；右不变积分类似地定义。Haar 态是满足 $phi(1) = 1$ 的代数正泛函，其底层线性映射为双侧不变积分。

#theorem[Haar 态的存在性与唯一性][设 $h_L$、$h_R$ 分别为复 Hopf $*$-代数 $A$ 上的左、右不变积分，则对一切 $a in A$ 有 $h_R(1) h_L(a) = h_L(1) h_R(a)$。因此归一化的右不变积分自动双侧不变，Haar 态若存在则唯一。若 $A$ 为有限维复 $C^*$-Hopf 代数，则存在唯一的双侧不变态 $pi$，它是忠实的；并且对 Haar 态而言，$pi$ 为迹、$S^2 = id$ 与 $S(a^*) = S(a)^*$ 三者彼此等价。]

#proof[卷积刚性由余乘的余结合性直接推出。有限维情形的存在性归结为忠实态的 Markov 切片 $T_omega$ 的遍历核定理，其不动点空间为 $bb(C) 1$；迹性与对极的对合性则由 Haar 态在卷积下的不变性互相转换。]

群代数 $bb(C)[G]$ 上取单位元系数的泛函是迹 Haar 态，其对极对合；函数代数 $C(G)$ 上的 Haar 态是群上的平均。Sweedler 的四维 Hopf 代数则满足 $S(S(x)) = -x$，且无归一化右不变积分。

#theorem[幂等态与群状投影][设 $A$ 为有限维复 $C^*$-Hopf 代数。非零 $*$-投影 $p$ 称为群状投影，若 $Delta(p)(1 times.o p) = p times.o p$。对应 $phi |-> p_phi$ 与 $p |-> pi(p)^(-1) pi(a p)$ 给出幂等态与群状投影之间的双射；$p$ 位于中心当且仅当相应的态双侧不变。任一状态的卷积幂的 Cesàro 平均收敛到一个幂等态。]

每个泛函唯一地写作 $phi(a) = pi(a f_phi)$，正性对应 $f_phi >= 0$，且全变差满足 $norm(phi)_("TV") = norm(f_phi)_1 / 2$。代数 $A$ 作为余代数线性约化，是各不可约余模的矩阵系数空间的内直和，故 $sum_alpha d_alpha^2 = "dim"_(bb(C)) A$；矩阵系数满足 Schur 正交关系。Fourier 变换把卷积变为矩阵乘法，并给出 Plancherel 公式。

分析一侧的工具是完备 Hilbert 张量积 $hat(E times.o F)$，即 $E times.o F$ 关于 $ell^2$ 范数的完备化；纯张量在其中稠密，故连续线性映射由纯张量上的值唯一确定，伴随满足 $(S hat(times.o) T)^* = S^* hat(times.o) T^*$。对 $sigma$-有限测度 $mu$、$nu$，有典范的 Fubini 酉算子 $L^2(mu) hat(times.o) L^2(nu) equiv L^2(mu times.o nu)$，它把纯张量送到逐点乘积。向量泛函切片 $(omega_(xi, eta) times.o id)(T)$ 满足范数界 $norm((omega_(xi, eta) times.o id)(T)) <= norm(T) norm(xi) norm(eta)$，而全体切片分离有界算子。
