== 一阶算子的有界变差与算子 Sobolev 空间

设 $E$、$V$、$W$ 为有限维实内积空间，$Omega subset E$ 为开集，$mu$ 为 $E$ 上的测度，$A : E -> cal(L)(V, W)$ 为常系数一阶齐次符号，它把频率 $xi$ 送到线性映射 $A xi : V -> W$。记 $A^dagger$ 为形式伴随符号 $xi |-> (A xi)^*$。对局部可积的 $u : E -> V$，变差由光滑紧支测试场来定义。

#definition[$A$-全变差与 $"BV"^A$][
定义
$ |A u|(Omega) = op("sup")_phi integral_Omega chevron.l u(x), A^dagger(D) phi(x) chevron.r dif mu(x), $
其中上确界取遍 $cal(D)^1(Omega, W)$ 中处处满足 $norm(phi) <= 1$ 的测试场。若 $u in L^1(Omega; V)$ 且 $|A u|(Omega) < infinity$，则称 $u in "BV"^A(Omega)$，并赋予范数 $norm(u)_(L^1(Omega)) + |A u|(Omega)$。
]

若 $g in L^1_"loc"(Omega; W)$ 对每个测试场 $phi$ 满足
$ integral_Omega chevron.l u, A^dagger(D) phi chevron.r dif mu = - integral_Omega chevron.l g, phi chevron.r dif mu, $
则称 $g$ 为 $u$ 的弱 $A$-导数，记作 $A(D)u = g$。当 $mu$ 是加性 Haar 测度时，变差有显式公式 $|A u|(Omega) = integral_Omega norm(g) dif mu$，它与弱 Fréchet 导数的概念相容。

#lemma[下半连续性与核不变性][
若 $u_n -> u$ 在 $L^1_"loc"(Omega)$ 中收敛，则 $|A u|(Omega) <= op("liminf")_n |A u_n|(Omega)$。若 $P$ 是 $A(D)P = 0$ 的 $C^1$ 解，则对任意局部可积的 $u$ 有 $|A(u+P)|(Omega) = |A u|(Omega)$；特别地 $|A P|(Omega) = 0$。磨光不增加变差，全空间上的磨光按变差意义收敛。
]
#proof[下半连续性由测试场集合的固定性与积分的连续性直接得到；核不变性是 $A^dagger(D)$ 与 $A(D)$ 形式对偶的直接后果。]

#theorem[导数测度的存在性与全变差恒等式][
设 $u in "BV"^A(Omega)$。则存在取值于 $W$ 的有限变差向量测度 $m$，使
$ integral_Omega chevron.l u, A^dagger(D) phi chevron.r dif mu = - integral_Omega chevron.l phi, dif m chevron.r $
对每个测试场 $phi$ 成立，且这样的 $m$ 唯一。对任意开集 $U subset Omega$ 有 $abs(m)(U) = |A u|(U)$，因此 $m = 0$ 当且仅当 $|A u|(Omega) = 0$。
]
#proof[把 $phi |-> - integral chevron.l u, A^dagger(D) phi chevron.r dif mu$ 看作连续紧支函数空间上范数不超过 $|A u|(Omega)$ 的线性泛函，应用 Riesz–Markov–Kakutani 定理得到 $m$；唯一性来自测试场的稠密性，恒等式由用范数不超过一的测试场逼近开集的特征函数得到。]

#theorem[$\bb(C)$-椭圆性的刻画][
把 $A$ 复线性延拓到复化空间，得到复符号 $A_(bb(C))$。称 $A$ 为 $\bb(C)$-椭圆的，若对每个非零复频率 $xi$，映射 $A_(bb(C))(xi)$ 为单射。记 $N(A)$ 为 $A(D)$ 在全空间上的分布核，$P(A)$ 为满足 $A(D)P = 0$ 的多项式映射空间。则以下三条等价：$A$ 为 $\bb(C)$-椭圆的；$N(A)$ 有限维；存在与区域无关的次数上界 $l$，使 $N(A)$ 中每个分布在任意非空连通开集上都是次数不超过 $l$ 的多项式。特别地，$P(A)$ 与 $N(A)$ 在非空连通开集上线性同构。
]
#proof[若 $A$ 为 $\bb(C)$-椭圆的，则分布解的 Fourier 变换支集只能是原点，因而解为多项式，次数上界由符号在单位球面上的下界估计给出；反向由非零频率处的平面波与光滑截断构造出无限维核。]

满梯度符号在任意维数上都是 $\bb(C)$-椭圆的，无迹对称梯度符号在维数 $>= 3$ 时是 $\bb(C)$-椭圆的，而在维数 $2$ 时不是；二维 Cauchy–Riemann 型符号是实椭圆的，但既非 $\bb(C)$-椭圆也不消去。维数 $>= 2$ 时，$\bb(C)$-椭圆符号自动是消去符号。

#theorem[紧嵌入、迹与算子 Sobolev 空间][
设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。
+ 若 $A$ 为 $\bb(C)$-椭圆的，则包含映射 $"BV"^A(Omega) arrow.r.hook L^1(Omega)$ 是紧算子。
+ 存在有界线性迹算子 $"BV"^A(Omega) -> L^1(partial Omega; V)$，它在连续函数上与边界值一致，并对严格收敛连续。对 $u in "BV"^A(Omega)$，零延拓满足
$ |A(1_Omega u)|(bb(R)^d) = |A u|(Omega) + integral_(partial Omega) norm(A[nu](tr u)) dif sigma. $
+ 对 $1 < p < infinity$ 有 $W^{A,p}(Omega) arrow.r.hook W^{1,p}(Omega)$，且 $W^{A,p}(Omega) arrow.r.hook L^p(Omega)$ 紧；$d = 1$ 时对任意椭圆符号结论同样成立。
]
#proof[紧性由全变差的一致有界、$L^1$ 弱紧性与 $\bb(C)$-椭圆性带来的磨光逼近得到；迹算子先在光滑函数上定义，再用严格稠密性延拓；Korn 型嵌入由坐标提升与 Rellich–Kondrachov 紧性给出。]

#remark[极限 Sobolev 不等式与尖锐性][
若 $A$ 实椭圆且消去、$d >= 2$，则对光滑紧支函数有 $norm(u)_(L^(d/(d-1))) <= C norm(A(D)u)_(L^1)$；对 $\bb(C)$-椭圆符号，该估计在任意 $d >= 1$ 上成立。椭圆性不可去：零符号虽消去却给不出任何此类界；消去性也不可去：二维 Cauchy–Riemann 符号实椭圆但不满足 $L^1$ 估计。
]
