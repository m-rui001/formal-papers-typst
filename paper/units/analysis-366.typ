== 强连续半群的增长界、逼近与谱的稳定性

设 $X$ 为赋范空间，$S = (S(t))_(t >= 0)$ 为 $X$ 上的强连续半群，其无穷小生成元记为 $A$，定义域记为 $D(A)$。称实数 $omega$ 为 $S$ 的增长指数，如果存在 $M > 0$ 使 $norm(S(t)) <= M e^(omega t)$ 对一切 $t >= 0$ 成立。

#definition[增长横坐标与一致指数稳定性][
增长横坐标定义为
$ omega_0(S) = inf lr(\{ omega in bb(R) mid exists M > 0, forall t >= 0, norm(S(t)) <= M e^(omega t) \}) , $
其值取于扩充实数。若存在 $epsilon > 0$ 使 $-epsilon$ 为 $S$ 的增长指数，则称 $S$ 一致指数稳定。
]

增长横坐标在指数平移下减少相应的量，并在相似变换下保持不变；压缩半群满足 $omega_0(S) <= 0$，由有界算子生成的一致连续半群满足 $omega_0(S) <= norm(A)$，而在完备空间上总有 $omega_0(S) < infinity$。若 $S(t_0) = 0$ 在某个 $t_0 > 0$ 成立，则 $S$ 在 $[t_0, infinity)$ 上恒为零。

#theorem[一致指数稳定的刻画与谱界][
设 $X$ 为完备赋范空间。则以下四条等价：$S$ 一致指数稳定；$omega_0(S) < 0$；当 $t -> infinity$ 时 $norm(S(t)) -> 0$；存在 $t_0 > 0$ 使 $norm(S(t_0)) < 1$。若 $X$ 为复空间，则生成元的谱界满足
$ s(A) = sup lr(\{ op("Re") z mid z in sigma(A) \}) <= omega_0(S) . $
]

#proof[
单时刻的算子范数估计经半群律即延拓为全局增长界，故只需在某个 $t_0 > 0$ 处比较 $norm(S(t_0))$ 与 $1$；谱界不等式由预解式在右半平面上的 Laplace 表示得到。
]

给定增长指数 $omega$，Feller 范数 $norm(x)_F = sup_(t >= 0) e^(-omega t) norm(S(t) x)$ 是 $X$ 上的等价范数，在该范数下 $S$ 成为压缩半群。

#theorem[半群轨道的 Taylor 展开][
设 $X$ 为实 Banach 空间，$n in bb(N)$，$x in D(A^(n+1))$，$t >= 0$。则
$ S(t) x = sum_(k=0)^n frac(t^k, k!) A^k x + frac(1, n!) integral_0^t (t - s)^n S(s) A^(n+1) x dif s . $
特别地，若 $x in D(A^2)$ 且 $ell$ 为连续线性泛函，则存在 $tau in (0, t)$ 使
$ ell (S(t) x - x - t A x) = frac(t^2, 2) ell (S(tau) A^2 x) . $
]

展开式由对轨道函数在生成元的各次幂上求导并在 $[0, t]$ 上积分得到，后一公式则由积分中值定理推出。

设 $(ell_w)_(w in W)$ 是 $X$ 上的一族连续线性泛函。若由 $ell_w x >= 0$（对一切 $w$）可推出 $ell_w (T x) >= 0$（对一切 $w$），则称 $T$ 为正的；每个 $S(t)$ 均为正时称 $S$ 为正半群。设 $q : W -> bb(R)$，若对 $x in D(A)$ 且 $ell_w x >= 0$ 恒有 $q(z) ell_z x <= ell_z (A x)$，则称生成元被 $q$ 从下控制。此时对任意满足 $ell_w x >= 0$ 的 $x in X$ 及 $0 <= t_0 <= t_1$，有
$ e^((t_1 - t_0) q(z)) ell_z (S(t_0) x) <= ell_z (S(t_1) x) . $

这一比较还可提升到锥上确界延拓。设 $cal(S) subset W -> bb(R)$ 为锥，$cal(D)$ 为定义域，延拓值定义为 $sup lr(\{ cal(A) g (x) mid g in cal(D) inter cal(S), g <= f \})$，取于扩充实数；使该上确界对每个 $x$ 都有限的函数构成有效域。若 $cal(D) inter cal(S)$ 含有一切有界非负函数且含于有界函数类，则积分表示 $cal(A) g (x) = integral g dif mu$ 可延拓到有效域上的非负可测函数，且上述指数比较在延拓后仍成立。

作为具体的例子，取 $1 <= p < infinity$ 与 $g in bb(R)$。在 $L^p(bb(R))$ 上，右移 $S_0(t) f(x) = f(x - g t)$ 构成等距的强连续群，每个算子的范数恰为 $1$；当 $g != 0$ 时其生成元为 $-g f'$，定义域恰由局部绝对连续且导数属于 $L^p(bb(R))$ 的函数组成。对 $alpha > 0$，伸缩算子 $cal(H) f(x) = c f(alpha x)$ 在 $L^p(bb(R))$ 上的范数恰为 $abs(c) alpha^(-1/p)$，在有界一致连续函数空间 $C_"ub"(bb(R))$ 上范数恰为 $abs(c)$，而相应平移群的生成元定义域为 $C_"ub"^1(bb(R))$。在这两个空间上，非负函数构成闭凸锥，在 $(-infinity, 0]$ 上为零的函数构成闭子空间。

设 $X$ 为复 Hilbert 空间，$A$ 为无界自伴算子，$U(t) = e^(i t A)$。设观测算子 $C$ 在图 $cal(G)(A) subset X times X$ 上有界。称 $C$ 可容许，如果存在 $T_0 > 0$ 与 $K >= 0$ 使 $integral_0^(T_0) norm(C (U(t) x, A U(t) x))^2 dif t <= K^2 norm(x)^2$ 对一切 $x in D(A)$ 成立；此时观测轨道定义从 $X$ 到 $L^2(0, T_0; Y)$ 的有界算子；若某个时刻 $T > 0$ 有反向的下界，则称系统在该时刻精确可观。Hautus 预解式估计是指存在 $M, m > 0$ 使
$ norm(x)^2 <= M norm(A x - lambda x)^2 + m norm(C x)^2 $
对一切 $x in D(A)$ 与 $lambda in bb(R)$ 成立。例如在 $bb(C)^2$ 上取 $A = op("diag")(0, 1)$，观测 $C_0 x = x_1 + x_2$ 满足该估计，而 $C_1 x = x_1$ 因不可见的特征向量 $(0, 1)$ 而不满足，相应系统在 $T = 1$ 时也不精确可观。

#definition[变空间逼近序列][
设 $Z$ 为赋范空间，$Z_n$ 为一列赋范空间，$P_n : Z -> Z_n$ 与 $E_n : Z_n -> Z$ 为连续线性算子。称 $(Z_n, P_n, E_n)$ 为 $Z$ 的逼近序列，如果 $P_n E_n = "id"_(Z_n)$，对每个 $z in Z$ 有 $norm(P_n z) -> norm(z)$，且存在常数 $mu_p, mu_e > 0$ 使 $norm(P_n) <= mu_p$ 与 $norm(E_n) <= mu_e$ 成立。若 $norm(P_n x - x_n) -> 0$，则记为 $x_n -> x$。
]

#theorem[变空间 Trotter–Kato 定理][
设 $Z$ 为完备空间，$(Z_n, P_n, E_n)$ 为其逼近序列，$S_n$ 与 $S$ 分别为 $Z_n$ 与 $Z$ 上的强连续半群，并具有统一的增长界 $(omega, M)$。则以下两条等价：对每个 $t >= 0$ 与 $x_n -> x$ 有 $E_n S_n(t) x_n -> S(t) x$；存在 $mu_0 > omega$，使对每个 $x in Z$ 有 $E_n R(mu_0, A_n) P_n x -> R(mu_0, A) x$。
]

#proof[
充分性由预解式的 Laplace 表示与稠密性论证得到，必要性由生成元的预解式表示得到；若预解式收敛只在生成元定义域的一个核上验证，结论同样成立。
]

在逐点强收敛 $E_n B_n u -> B u$ 下有 $norm(B) <= mu_e op("limsup") norm(B_n)$，而定义域完备时 $B_n$ 的范数一致有界。增长界也沿逼近转移：若 $norm(S_n(t)) <= M_n e^(omega_n t)$ 且 $M_n -> M$、$omega_n -> omega$，则 $S$ 以 $omega$ 为增长指数，常数可取 $mu_p mu_e M$。在 $ell^2(bb(N))$ 上以截断空间 $bb(R)^n$ 逼近时，对角衰减半群 $e^(-t(k+1)) x_k$ 的截断满足核相容性；但仅有 $P_n E_n = "id"$ 与 $norm(P_n z) -> norm(z)$ 并不能保证 $E_n P_n z -> z$。结论还可限制在闭子空间 $Y <= X$ 上：预解式在 $Y$ 上沿任意滤子的收敛推出半群在 $Y$ 上逐点强收敛，而极限预解式的值域可刻画 $Y$。

#theorem[Vishik 谱持久性][
设 $(S_nu)_(nu >= 0)$ 是复 Banach 空间 $X$ 上的一族复线性强连续半群，具有统一增长界 $(omega, M)$，并在 $nu = 0$ 处强右连续，$C$ 为紧算子。若 $mu_0$ 是 $A_0 + C$ 的特征值，相应特征向量 $w_0 != 0$，则对每个 $delta > 0$ 与 $nu_0 > 0$，存在 $0 < nu <= nu_0$ 及 $A_nu + C$ 的特征对 $(z, w)$，使 $norm(z - mu_0) < delta$ 且 $op("Re") z > omega$。
]

#proof[
Birman–Schwinger 原理指出，对 $z in rho(A)$，$z$ 是 $A + C$ 的特征值当且仅当 $1$ 是 $R(z, A) C$ 的特征值。强右连续性结合 $C$ 的紧性给出 $R(z, A_nu) C$ 在右半平面紧集上按算子范数一致收敛，再由紧算子谱的稳定性得到结论。
]

特征向量非零这一条件不可省略：恒等半群配以 $C = 0$ 满足其余假设，却没有特征值。收缩半群的情形取 $omega = 0$ 与 $M = 1$。
