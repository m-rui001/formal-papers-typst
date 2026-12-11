== Haagerup 张量积与离散 Schur 乘子

设 $iota$、$kappa$ 为任意指标集，记 $ell^2(iota)$、$ell^2(kappa)$ 为复值平方可和函数构成的 Hilbert 空间，$e_i$ 为其标准基向量。有界线性算子 $T : ell^2(kappa) -> ell^2(iota)$ 由矩阵元 $a_T(i, j) = lr(chevron.l e_i, T e_j chevron.r)$ 完全决定，且 $abs(a_T(i, j)) <= norm(T)$。有限矩阵按零延拓为算子时，其算子范数与原矩阵的算子范数相等，而把 $T$ 压缩到任意有限行、列子集不会增大范数。

#definition[离散 Schur 乘子][
称核 $Phi : iota -> kappa -> bb(C)$ 为离散 Schur 乘子，如果对每个有界算子 $T : ell^2(kappa) -> ell^2(iota)$，逐项乘积核 $Phi(i, j) a_T(i, j)$ 仍是某个有界算子 $S$ 的矩阵元。由闭图像定理，逐项乘法给出算子空间上的有界线性算子 $M_Phi$；定义
$ norm_("Schur")(Phi) = op("sup") lr(\{ norm(S) | norm(T) <= 1, a_S(i, j) = Phi(i, j) a_T(i, j) \}) $,
它与 $norm(M_Phi)$ 相等。
]

离散 Schur 乘子对加法、数乘、取负与逐项乘法封闭，相应范数满足齐次性、三角不等式与次乘性，并在转置与逐项共轭下不变，因而构成一个 Banach 代数。对任意指标映射 $f : iota' -> iota$、$g : kappa' -> kappa$（不必单射），拉回核 $(i', j') |-> Phi(f(i'), g(j'))$ 仍是离散 Schur 乘子，且范数不增。在有限测度空间上，若可测核族的 Schur 乘子范数一致不超过 $C$，则逐项取 Bochner 积分所得的平均核仍是离散 Schur 乘子，范数不超过 $mu(Omega) C$；范数可积时则有
$ norm_("Schur")(integral K_x dif mu(x)) <= integral norm_("Schur")(K_x) dif mu(x) $。
沿滤子逐点收敛且范数最终不超过 $C$ 的乘子族，其极限仍是离散 Schur 乘子，范数不超过 $C$。此外，$Phi$ 的 Schur 乘子范数不超过 $C$，当且仅当它在每个有限子矩阵上的 Schur 乘子范数都不超过 $C$。

#theorem[Pisier 分解定理][
设 $C >= 0$。核 $Phi : iota -> kappa -> bb(C)$ 是范数不超过 $C$ 的离散 Schur 乘子，当且仅当存在复 Hilbert 空间 $H$ 及向量族 $u_i, v_j in H$，使得
$ Phi(i, j) = lr(chevron.l u_i, v_j chevron.r), quad norm(u_i)^2 <= C, quad norm(v_j)^2 <= C quad (i in iota, j in kappa) $。
]
#proof[
若核有内积表示 $Phi(i, j) = lr(chevron.l u_i, v_j chevron.r)$ 且 $norm(u_i) <= r$、$norm(v_j) <= c$，则 Grothendieck 恒等式把逐项乘积实现为向量值平方可和空间之间的压缩算子，故范数不超过 $r c$。反之，先对有限子矩阵构造范数受控的正半定分块核，再用 Kolmogorov–Aronszajn 构造把正半定核实现为某个 Hilbert 空间中的 Gram 核，最后取完备化并作范数归一化。
]

最简单的例子是外积核 $Phi(i, j) = a_i b_j$：若 $abs(a_i) <= r$、$abs(b_j) <= c$，则它是离散 Schur 乘子，范数不超过 $r c$。恒等核 $delta_(i j)$ 也是离散 Schur 乘子，在非空指标集上范数恰为 $1$；当指标集无限时，它不能经由任何有限维内积空间分解，说明分解所需的 Hilbert 空间一般不能取成有限维的。

#example[Livshits 分离例][
取 $2 times 2$ 矩阵 $L = mat(delim: "(", 1, 0; 1, 1)$，其 $m$ 次 Kronecker 幂的 Schur 乘子范数至少为 $(2 / sqrt(3))^m$。把这些幂依次放在 $bb(N) times bb(N)$ 的互不相交的对角块上，得到一个 $0$-$1$ 值核；它逐项有界，却不是离散 Schur 乘子，因而也不具有一致有界的内积表示。
]

在函数空间的情形，还需把分解与连续性结合起来。取值于 Hilbert 空间的映射弱连续，当且仅当它与每个固定向量的内积是连续函数；对范数有界的映射，只需在稠密线性张成集上验证。若向量族沿滤子范数最终有界，且其内积在稠密张成集上收敛，则它有弱极限。

#theorem[弱连续实现与可数展开][
设 $alpha$、$beta$ 为拓扑空间，分别连续的核 $Phi : alpha -> beta -> bb(C)$ 可表为 $Phi(x, y) = lr(chevron.l u(x), v(y) chevron.r)$，其中 $u : alpha -> H$、$v : beta -> H$ 一致范数有界。则 $u$、$v$ 可换成弱连续的向量族而保持同一表示。若 $H$ 可分，取可数标准正交基 $e_n$ 并令 $phi_n(x) = lr(chevron.l u(x), e_n chevron.r)$、$psi_n(y) = lr(chevron.l e_n, v(y) chevron.r)$，则
$ Phi(x, y) = sum_(n=0)^infinity phi_n(x) psi_n(y) $,
且行平方和 $sum_n abs(phi_n(x))^2$ 与列平方和 $sum_n abs(psi_n(y))^2$ 分别一致有界。若 $X$、$Y$ 对一致收敛封闭，且所有函数 $x |-> lr(chevron.l u(x), v(y) chevron.r)$ 属于 $X$、所有函数 $y |-> lr(chevron.l u(x), v(y) chevron.r)$ 属于 $Y$，则可取 $phi_n in X$、$psi_n in Y$。
]
#proof[
先由内积判据把弱连续性延拓到整个空间；当 $alpha$ 可分且 $u$ 的像线性张成稠密时，$H$ 必可分，于是可数标准正交基存在，展开由 Parseval 恒等式给出。闭子空间的保持由提升引理保证，其关键是范数有界性以及一致收敛下的封闭性。
]

上述条件都是必要的：去掉分别连续性时，有界核可能没有任何弱连续实现；去掉一致范数界时，弱极限可能不存在，闭子空间的提升也会失败；在不可分的 Hilbert 空间中，不存在对所有向量成立的 $bb(N)$ 指标展开。

#definition[Haagerup 张量积][
设 $X$、$Y$ 分别为 $alpha -> bb(C)$ 与 $beta -> bb(C)$ 的线性子空间。$X times.o_h Y$ 由形如 $sum_(n=0)^infinity phi_n(x) psi_n(y)$ 的核组成，其中 $phi_n in X$、$psi_n in Y$，并且存在常数 $M$、$N$，使对所有 $x$、$y$ 有 $sum_n abs(phi_n(x))^2 <= M^2$、$sum_n abs(psi_n(y))^2 <= N^2$；其范数是 $M N$ 对所有这类表示取的下确界。
]

#theorem[与离散 Schur 乘子的等距对应][
对由分解得到的行空间与列空间 $X$、$Y$，Haagerup 张量积 $X times.o_h Y$ 与相应的离散 Schur 乘子等距同构：核 $Phi$ 属于 $X times.o_h Y$ 当且仅当它是离散 Schur 乘子，并且两种范数相等。
]
#proof[
由 Pisier 分解定理与可数展开，把一致有界的内积表示转成行、列平方和一致有界的级数，反向则由内积表示给出的范数估计得到。
]
