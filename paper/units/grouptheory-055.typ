== 滤过拓扑、profinite 群与群的推出

设 $G$ 为群。$G$ 的一个主滤过是正规子群的递减序列 $F_0 supset.eq F_1 supset.eq dots$，其中 $F_0 = G$；若 $inter.big_(n in bb(N)) F_n$ 为平凡子群，则称它是分离的。

#definition[强中心滤过][
主滤过 $(F_n)_(n in bb(N))$ 称为强中心的，如果对任意 $m, n in bb(N)$ 都有 $[F_m, F_n] subset F_(m+n+1)$。
]

强中心性对逐项取交与沿同态取原像封闭。下中心列是强中心滤过，因而任何强中心滤过都逐项包含下中心列。以 $(F_n)$ 为单位元的邻域基，可以在 $G$ 上定义滤过-adic 拓扑；这样的拓扑由它的单位元邻域基唯一确定。

#theorem[滤过-adic 拓扑][
设 $(F_n)$ 为 $G$ 的正规子群的递减序列。则以 $(F_n)$ 为单位元邻域基的拓扑使 $G$ 成为非阿基米德拓扑群，且子群 $U$ 是开子群当且仅当存在 $n$ 使 $F_n subset U$。该拓扑是 Hausdorff 的当且仅当 $(F_n)$ 分离，是离散的当且仅当存在 $n$ 使 $F_n$ 为平凡子群。由于每个 $F_n$ 都正规，拓扑群的右一致结构与左一致结构相同。
]
#proof[
滤过的递减性保证邻域基在乘法与取逆下封闭，故得到非阿基米德拓扑群；Hausdorff 性等价于单位元为闭点，离散性等价于某个 $F_n$ 本身是开邻域，其余断言由邻域基的余终性得到。
]

特别地，群同态 $f : G -> H$ 关于两个滤过-adic 拓扑连续，当且仅当对每个 $m$ 存在 $n$ 使 $F_n subset f^(-1)(F'_m)$。

#definition[pro-$cal(C)$ 群][
设 $cal(C)$ 是有限群的一个类，对群同构、子群、商群与扩张封闭。profinite 群 $G$ 称为 pro-$cal(C)$ 群，如果对 $G$ 的每个开正规子群 $N$，$G$ 模 $N$ 的商群都属于 $cal(C)$。
]

#theorem[pro-$cal(C)$ 群的封闭性][
pro-$cal(C)$ 群对闭子群、连续满射像与任意直积封闭，并且对扩张封闭：若 $f : E -> Q$ 是 profinite 群的连续满同态，$op("ker") f$ 与 $Q$ 都是 pro-$cal(C)$ 群，则 $E$ 也是。若有限群 $A$ 属于 $cal(C)$ 而 $H$ 是 pro-$cal(C)$ 群，则 $H$ 与 $A$ 的正则花环积仍是 pro-$cal(C)$ 群。
]
#proof[
前三种情形只需把开正规子群沿相应的同态拉回或推出。扩张情形取 $E$ 的开正规子群 $N$：$N inter op("ker") f$ 是 $op("ker") f$ 的开正规子群，$f(N)$ 是 $Q$ 的开正规子群，于是 $E$ 的相应有限商是 $cal(C)$ 中两个群的扩张。花环积的情形归结为它到 $A$ 的投射，其核是 $H$ 的 $A$ 重直积。
]

在 profinite 群中，共轭类有限的元素构成 FC-中心。若 FC-中心的闭包生成整个群，则称该 profinite 群是 FC-生成的。设群词 $w$ 在 profinite 群 $G$ 中的取值少于 $frak(c) = 2^(aleph_0)$ 个，则这些取值全落在 FC-中心内；若 $G$ 是 FC-生成的，则它们生成的闭 verbal 子群有限。对一般的 profinite 群，同样的假设保证二次闭 verbal 子群有限。

对离散群 $G$、有限子集 $S subset G$ 与正数 $epsilon$，若每个酉表示 $rho$ 与向量 $v$ 都满足 $epsilon^2 norm(v)^2 <= sum_(s in S) norm(rho(s) v - v)^2$，则称 $(S, epsilon)$ 为 $G$ 的一个 $(tau)$-对；具有这种对的群称为具有 Lubotzky 性质 $(tau)$。

#theorem[性质 $(tau)$ 的谱隙][
设 $(S, epsilon)$ 是 $G$ 的一个 $(tau)$-对，且 $phi : G -> "Sym"(alpha)$ 传递地作用在非空有限集 $alpha$ 上。则对每个实值函数 $f$ 有
$ epsilon^2 sum_(i in alpha) (f(i) - overline(f))^2 <= sum_(s in S) sum_(i in alpha) (f(phi(s)(i)) - f(i))^2 $
其中 $overline(f)$ 是 $f$ 的平均值。特别地，对任意子集 $A subset alpha$ 得到边界扩张不等式。性质 $(tau)$ 在满同态的像下保持，并由 Kazhdan 性质 $(T)$ 推出。
]
#proof[
把 $G$ 在 $alpha$ 上的置换表示等同于实值函数空间上的酉表示；函数减去平均值后与常值函数正交，再应用 $(tau)$-对的定义。
]

例如有限群都具有性质 $(tau)$，而无限循环群不具有，其反例由有限循环商上的酉特征标给出。

四个群同态 $i_1 : G_0 -> G_1$、$i_2 : G_0 -> G_2$、$j_1 : G_1 -> G$、$j_2 : G_2 -> G$ 构成一个泛推出方块，如果 $j_1 compose i_1 = j_2 compose i_2$，并且对任意群 $K$ 及满足 $f_1 compose i_1 = f_2 compose i_2$ 的同态 $f_1, f_2$，存在唯一的同态 $Phi : G -> K$ 使 $Phi compose j_1 = f_1$ 且 $Phi compose j_2 = f_2$。

#theorem[泛推出方块][
设 $R(i_1, i_2)$ 是自由积 $G_1 * G_2$ 中由元素 $i_1(x) i_2(x)^(-1)$（$x in G_0$）生成的正规子群。则 $G_1 * G_2$ 对 $R(i_1, i_2)$ 的商连同两个典范嵌入构成一个泛推出方块；反之，任何以 $G$ 为顶点的泛推出方块都诱导该商与 $G$ 的同构。若 $i_1$ 与 $i_2$ 都是单射，则 $j_1$ 与 $j_2$ 也是单射，且 $j_1(G_1) inter j_2(G_2) = j_1(i_1(G_0))$。
]
#proof[
自由积的泛性质给出满同态 $G_1 * G_2 -> G$，其核由上述关系生成；单射性与交的计算是 Schreier 关于 amalgam 的定理。
]

在单射的情形，该商中的元素有唯一的交错约化表示；给定各因子的左陪集代表元系即得 Serre 右基正规形。若 $z$ 属于 $i_2(G_0)$ 在 $G_2$ 中的中心化子，则存在唯一的自同构 $tau_z$ 逐点固定 $j_1(G_1)$ 并把 $j_2(y)$ 送到 $j_2(z) j_2(y) j_2(z)^(-1)$，即 Dehn 扭转。若二阶自同构 $psi$ 交换 $j_1(G_1)$ 与 $j_2(G_2)$，则 $psi$ 的不动点全部落在 $j_1(i_1(G_0))$ 中。沿平方同态粘合两个无限循环群所得的 $bb(Z) *_(2bb(Z)) bb(Z)$ 非交换，说明这些结论并非空谈。

在 profinite 范围内，二元自由 pro-$cal(C)$ 积是 pro-$cal(C)$ 群 $G$ 连同嵌入 $A -> G$、$B -> G$，使得到任意 pro-$cal(C)$ 群的态射对都唯一地延拓。Ribes–Zalesskii 的共轭交定理断言，在二元自由 profinite 积 $G = A product.co B$ 中，$A$ 的每个共轭与 $B$ 平凡相交，从而 $A$ 在 $G$ 中是 malnormal 的。可数逆向序列的逆向极限给出 profinite 群的典型来源：若各层是紧 Hausdorff 群且粘合同态连续，则极限仍紧，而各坐标投影的核构成一个分离的递减滤过。
