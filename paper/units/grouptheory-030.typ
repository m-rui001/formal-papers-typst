== 右直角 Artin 群、Davis 复形与快速衰减性质

设 $Gamma$ 为顶点集 $V$ 上的简单图。把相邻顶点送到可交换元素的映射唯一地延拓为群同态，这条泛性质给出两个群。

#definition[右直角 Artin 群与右直角 Coxeter 群][
右直角 Artin 群 $A(Gamma)$ 由顶点 $v in V$ 生成，关系为 $s_u s_v = s_v s_u$（$u,v$ 在 $Gamma$ 中相邻）。右直角 Coxeter 群 $W(Gamma)$ 是再附加关系 $s_v^2 = 1$ 所得的商群。$A(Gamma)$ 的阿贝尔化是 $V$ 上的自由阿贝尔群，$W(Gamma)$ 的阿贝尔化是 $(bb(Z)/2bb(Z))^V$。诱导子图给出典范同态与收缩 $A(Gamma[U]) arrow.r.hook A(Gamma) arrow.r.twohead A(Gamma[U])$，其复合为恒等；于是每个 $k$-团给出同构于 $bb(Z)^k$ 的收缩子群，每个 $k$-独立集给出自由群 $F_k$。
]

#theorem[Davis–Januszkiewicz 嵌入][
设 $Gamma$ 有限。在两份 $V$ 上构造图 $Omega_Gamma$：两个左半顶点相邻当且仅当它们在 $Gamma$ 中相邻，其余任何一对不同顶点都相邻。则 $W(Omega_Gamma)$ 同构于 $A(Gamma)$ 与 $(bb(Z)/2bb(Z))^V$ 的半直积，其中后者按坐标逐个反转 $A(Gamma)$ 的标准生成元。特别地，把 $v$ 送到 $s_v t_v$ 的同态 $A(Gamma) -> W(Omega_Gamma)$ 是单射，其像为指数 $2^(abs(V))$ 的正规子群。
]

在 $Omega_Gamma$ 中，左半顶点的单反射两两可交换，左半与右半顶点的单反射的乘积给出 $A(Gamma)$ 的生成元，右半顶点的单反射给出逐个反转的自同构；这两组生成元生成整个 $W(Omega_Gamma)$，由此得到半直积分解。

在自由阿贝尔群 $bb(Z)^((V))$ 上取对称双线性型 $B$，使 $B(b_u, b_u) = 1$、$u,v$ 相邻时为 $0$、其余情形为 $-1$，并令 $sigma_u (z) = z - 2 B(b_u, z) b_u$。这些 $sigma_u$ 给出整反射表示 $W(Gamma) -> op("GL")(bb(Z)^((V)))$，它对任意图都是忠实的。有限图时复合上述嵌入即得 $A(Gamma)$ 在 $op("GL")_(2 abs(V))(bb(Z))$ 中的忠实矩阵表示；特别地，有限顶点集上的右直角 Coxeter 群是残有限的。

Davis 复形 $D_Gamma$ 以 $W(Gamma)$ 为顶点集，以左陪集 $w W_S$（$S$ 为 $Gamma$ 的团）为立方体。其 $1$-骨架是关于单反射的右 Cayley 图，顶点链环与团复形 $Sigma$ 典范同构，几何实现可缩。若 $Sigma$ 无方形，即 $Gamma$ 的每个四圈都有弦，则 $D_Gamma$ 是 $5$-大的；若每个团补 $Gamma without S$ 都连通，则没有立方体分离其 $1$-骨架，且该 $1$-骨架只有一个端。取无挠有限指数正规子群 $Lambda <= W(Gamma)$，使其中非平凡元素的字长都超过 $2 abs(V)$，则投影 $|D_Gamma| -> |D_Gamma / Lambda|$ 是商覆盖，其顶点链环仍同构于 $Sigma$；由可缩性有 $H_c^i(|D_Gamma|; R) tilde.eq H^i(Lambda; R[Lambda])$ 与 $H^i(|D_Gamma / Lambda|; M) tilde.eq H^i(Lambda, M)$。

#theorem[Davis 虚拟上同调维数公式][
设 $Gamma$ 有限，$n >= 1$。若团复形 $Sigma$ 及所有非空面的补的整上同调维数均不超过 $n$，且 $H^n(|Sigma|; bb(Z)) != 0$，则 $W(Gamma)$ 的虚拟整上同调维数等于 $n + 1$；并且每个避开短元素的无挠有限指数正规子群 $Lambda$ 满足 $op("cd")_(bb(Z))(Lambda) = n + 1$。
]

#proof[
沿立方体的 Mayer–Vietoris 归纳给出 $|D_Gamma|$ 的紧支撑上同调在 $n + 1$ 次以上消失，再由维数移位得到上界；下界取保奇偶性的 $Lambda$，由 $Sigma$ 的 $n$ 次上同调非零经商复形的上同调转移得到。
]

例如，$W(C_5)$ 的虚拟整上同调维数为 $2$，而两点无边图的右直角 Coxeter 群同构于 $bb(Z)/2bb(Z) * bb(Z)/2bb(Z)$，其虚拟上同调维数不是 $2$。左逆演坐标还把 $W(Gamma)$ 单射地嵌入为反射集上布尔函数空间中的中位立方集。

#theorem[Moussong 双曲性定理][
若有限图 $Gamma$ 的每个四圈都有弦，则 $W(Gamma)$ 关于单反射的字度量是 Gromov 双曲的，双曲常数可取 $2 abs(V)$。反之，四圈 $C_4$ 的右直角 Coxeter 群含有与 $bb(Z) times bb(Z)$ 拟等距的子群，因而不双曲。
]

#proof[
基点处的 Gromov 积等于公共左逆演反射的个数；四圈带弦排除了两族两两可交换而不互相可交换的反射，由此得到四点条件。
]

另一方向涉及纤维化。称群虚拟代数纤维化，若它有有限指数子群 $H$ 及满同态 $phi : H -> bb(Z)$，使 $op("ker") phi$ 有限生成。若图上每个顶点 $v$ 都配有一个只在 $v$ 取 $1$、在其邻点取 $0$ 的移动，且这些移动生成的子群中每个状态平移后仍使两个取值各自诱导的子图连通，则 $W(Gamma)$ 虚拟代数纤维化。

最后考虑快速衰减。设 $S$ 为群 $G$ 的子集，$abs(g)_S$ 为相应的字长。对 $f in bb(C)[G]$ 定义 Sobolev 范数
$ norm(f)_(2, s, S) = lr(( sum_(g in G) abs(f(g))^2 (1 + abs(g)_S)^(2 s) ))^(1/2) $。
称 $(G, S)$ 具有快速衰减性质，若存在 $C > 0$ 与 $s >= 0$，使 $norm(lambda(f))_(C_r^*(G)) <= C norm(f)_(2, s, S)$ 对所有 $f$ 成立；有限生成群具有性质 RD，指它对某个（等价地，对每个）有限对称生成集如此。

#theorem[自由群的快速衰减、Sobolev 子代数与 Kesten 范数][
任意字母表上的自由群，对由自由生成元及其逆组成的对称生成集具有快速衰减性质，常数可取 $(C, s) = (2, 2)$。对两个生成元的自由群，元素 $m = frac(1, 4)(a + a^(-1) + b + b^(-1))$ 满足 $norm(lambda(m))_(C_r^*(F_2)) = sqrt(3) / 2$。一般地，若 $(G, S)$ 具有快速衰减，则对 $s >= s_0$，$H^s(G, S) subset C_r^*(G)$ 是 Banach $*$-子代数，且
$ norm(x y)_(2, s, S) <= 2^(s + 1) C norm(x)_(2, s, S) norm(y)_(2, s, S) $。
]

#proof[
把 $ell^2$ 分解为各字长球面的正交直和，Haagerup 的球面卷积不等式给出自由群上的快速衰减估计；Kesten 的范数由对称随机游走的谱半径计算得到。Sobolev 空间中的乘法封闭性来自字长的三角不等式与球截断的尾估计，其交集 $H^infinity(G, S)$ 对求逆与全纯函数演算封闭。群的单射同态诱导约化群 $C^*$-代数的等距 $*$-嵌入，故子群代数上的约化范数与母群中的一致。
]
