== Burnside 环、双集与 Green 双集函子

设 $T$、$S$ 为群。集合 $U$ 称为 $(T, S)$-双集，如果它带有相互交换的左 $T$-作用与右 $S$-作用；等价地，$U$ 是左 $T times S$-集合，其中 $(t, s) dot u = t dot u dot s^(-1)$。把左右作用对调即得对偶双集，它是一个 $(S, T)$-双集。若 $t dot u = u$ 蕴含 $t = 1$，称 $U$ 左自由；右自由类似，两者兼得时称 $U$ 双自由。若 $U$ 非空且作用传递，则称 $U$ 传递。对右 $S$-集合 $U$ 与左 $S$-集合 $V$，商去关系 $(u, v) tilde (u dot s, s^(-1) dot v)$ 得到融合积 $U times_S V$，其构造结合。

#definition[标准传递双集][设 $P <= S$ 为子群，$phi : P -> T$ 为群同态。在 $T times S$ 上令 $(t, s) tilde (t phi(u), u^(-1) s)$（$u in P$），所得商集记作 $T times_((P, phi)) S$。它是一个传递双自由 $(T, S)$-双集，其任一点的稳定子是扭曲对角子群
$ Delta(P, phi) = lr(\{ (phi(u), u) | u in P \}) <= T times S, $
并且 $P tilde.eq Delta(P, phi)$。]

#theorem[Bouc 的分类定理][每个传递双自由 $(T, S)$-双集 $U$ 在取定基点 $u_0 in U$ 后同构于某个 $T times_((P, phi)) S$：这里 $P <= S$ 是 $u_0$ 的稳定子在 $S$ 上的投影，$phi : P -> T$ 由 $u_0 dot s = phi(s) dot u_0$ 唯一确定，且必为单射。两个标准传递双集作为双集同构，当且仅当它们的扭曲对角子群在 $T times S$ 中共轭。]

#proof[左自由性使 $phi$ 良定，映射 $[t, s] mapsto t dot u_0 dot s$ 给出所需的双集同构；反向取点稳定子即恢复 $P$ 与 $phi$。若 $(a, b)$ 把 $Delta(P, phi)$ 共轭到 $Delta(Q, psi)$，则 $[t, s] mapsto [t a, b s]$ 是双集同构。]

现在固定一个群 $G$。子群按共轭分类所得的集合记作 $Phi(G)$，其元素称为轨道型；$H$ 的 Weyl 群为 $W(H) = N_G(H) slash H$，而 $Phi_0(G)$ 是 Weyl 群有限的轨道型所成的子集。对 $G$-集合 $X$，记 $X^L$ 为 $L$-不动点集，$X_H$ 为稳定子恰为 $H$ 的点集；平移给出 $X_H$ 与 $X_(g H g^(-1))$ 的双射，且 $W(H) tilde.eq (G slash H)_H$。数 $Phi_H(X) = |X^H|$ 称为 Burnside 标记，它对等变同构、不相交并、乘积及子群共轭均相容。

对子群 $L, H <= G$，令 $n(L, H)$ 为共轭类 $(H)$ 中包含 $L$ 的子群个数。按稳定子分解 $(G slash H)^L$，得到 $|(G slash H)^L| = n(L, H) |W(H)|$。若 $n_((M))(X)$ 是 $X$ 中型为 $(M)$ 的轨道数，则
$ |X^L| = sum_((M) in Phi(G)) n_((M))(X) n(L, M) |W(M)|. $

#definition[Burnside 模][$A(G)$ 是以轨道型为基的有限支撑形式 $bb(Z)$-线性组合，其元素写作 $a = sum_o c_o dot o$；支撑在 $Phi_0(G)$ 中的元素构成一个子模。]

标记同态 $Phi_L : A(G) -> bb(Z)$ 由 $Phi_L(a) = sum_((K)) c_((K)) n(L, K) |W(K)|$ 给出。

#theorem[标记的三角性与单射性][在子群包含给出的偏序下，$Phi_L(a)$ 等于对角项 $c_((L)) |W(L)|$ 与严格高于 $(L)$ 的诸项之和。因此当 $G$ 有限时，$a$ 的系数可由诸 $Phi_L(a)$ 自上而下递推唯一确定；总标记同态 $Phi : A(G) -> product_(o in Phi(G)) bb(Z)$ 是单射，其像恰由满足 Burnside 标记同余式的函数组成。]

#proof[将 $a$ 按轨道型展开，并对每个轨道使用 $|(G slash K)^L| = n(L, K) |W(K)|$；对严格高于 $(L)$ 的轨道型作归纳即可读出系数。以标记函数作同样的递推即给出逆构造。]

当 $G$ 有限时，直积使 $A(G)$ 成为交换环，单位元为 $(G)$：有限 $G$-集合 $X$ 的类满足 $[X] dot [Y] = [X times Y]$，故 $(H) dot (K) = [(G slash H) times (G slash K)]$。结构常数服从同样的下行递推；特别地 $(H)^2 = |W(H)| dot (H) + c$，其中 $c$ 支撑在严格低于 $(H)$ 的轨道型上。每个 $Phi_L$ 都是环同态。平凡子群处标记同态的核是增广理想 $I(G)$，对非平凡有限群非零；$I(G)$-进完备化 $overline(A(G))_(I(G)) = lim_n A(G) slash I(G)^n$ 由相容序列实现，典范映射的核是 $inter.big_n I(G)^n$。

对有限群 $H, G$，双集 Grothendieck 群为 $B(H, G) = A(H times G)$，其双线性复合由融合积给出。群同态 $alpha : K -> G$ 给出左右两种同态双集，由此得到限制、诱导、膨胀、收缩与同构五种初等双集。

#theorem[Bouc 的分解引理][设 $L <= H times G$，令 $D$ 与 $B$ 分别为 $L$ 在两个坐标上的投影，$C$、$A$ 分别为相应的 Goursat 核，$f : B slash A tilde.eq D slash C$ 为诱导同构。则在 $B(H, G)$ 中
$ (L) = op("Ind")_D^H circle.small op("Inf")_(D slash C)^D circle.small op("Iso")(f) circle.small op("Def")_(B slash A)^B circle.small op("Res")_B^G. $]

#proof[对子直积 $L$ 应用 Goursat 引理，再逐轨道比较五种初等双集的复合与 $(L)$。]

设 $A$ 为群。$A$-子特征（单项式对）是一个子群 $H <= G$ 连同同态 $phi : H -> A$；$G$ 以共轭作用于其上，其稳定子记作 $N_G(H, phi)$，图子群为 $Gamma_phi(H) = lr(\{ (h, phi(h)) | h in H \}) <= G times A$。$A$-纤维化 $G$-集合是具有有限多个 $(G times A)$-轨道且 $A$-纤维自由的作用。每个点 $x$ 给出点子群 $H_x = lr(\{ g in G | exists a in A, (g, a) dot x = x \})$ 与唯一的同态 $phi_x : H_x -> A$，并给出子特征，其共轭轨道只依赖于 $x$ 的轨道。以子特征共轭轨道为基、系数在 $R$ 中的有限支撑组合构成纤维化 Burnside 代数 $B_R^A(G)$，基元记作 $[H, phi]_G$；纤维化 $G$-集合的类以各型轨道数为系数，不相交并对应加法，两个基元的乘积由双陪集公式给出：对双陪集代表元 $g$ 求和，各项是 $phi$ 与 $psi$ 的共轭限制在 $H inter g K g^(-1)$ 上所得子特征的轨道。

最后设 $R$ 为交换环。双集函子为每个有限群 $G$ 指派 $R$-模 $F(G)$，并为每个双集类 $u in B(H, G)$ 指派 $R$-线性映射 $F(u) : F(G) -> F(H)$，与复合及恒等相容；初等双集给出相应的限制、诱导、膨胀、收缩与同构映射。Green 双集函子是带有外积 $F(G) times F(H) -> F(G times H)$ 的双集函子，该外积结合、含单位并与双集作用相容。Romero 的内蕴刻画则要求每个 $F(G)$ 自带相容的 $R$-代数结构，使乘法沿右同态双集相容、Frobenius 互反沿左同态双集成立。

#theorem[两种刻画的等价][Bouc 的 Green 双集函子与 Romero 的 Green 双集函子相互对应：两个方向的构造互为逆，并保持态射、外积与单位。]

#proof[外积可由内部乘法与对角同态恢复，Frobenius 互反与乘法相容性在两种表述间互相翻译，逐项验证即得互逆性。]

对在同构、子群、正规商与直积下封闭的群类，上述构造可限制到该类。作为对照，$bb(Z)[p^(-1)]$ 可数而 $p$-进整数环不可数，故可数阿贝尔群扩张的商群不同构于可数个 $bb(Z)_p$ 的直和。
