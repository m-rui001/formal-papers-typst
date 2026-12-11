== 闭包算子、构造性集合与理想拓扑

设 $X$ 为集合，$gamma : cal(P)(X) -> cal(P)(X)$ 为集合算子。若 $gamma(emptyset) = emptyset$、$A subset.eq gamma(A)$ 且 $gamma(A union B) = gamma(A) union gamma(B)$，则称 $gamma$ 为 Čech 闭包算子；再满足幂等性 $gamma(gamma(A)) = gamma(A)$ 时称为 Kuratowski 闭包算子。Čech 闭包算子的不动点对任意交与有限并封闭，故可作为闭集族生成一个拓扑。

#definition[由闭包算子生成的拓扑][设 $gamma$ 为 Čech 闭包算子。由 $gamma$ 生成的拓扑以 $lr(\{ s | gamma(s) = s \})$ 为闭集族；一般地，$gamma(A)$ 总包含于 $A$ 在该拓扑中的闭包。]

#theorem[Kuratowski 闭包–拓扑对应][若 $gamma$ 为 Kuratowski 闭包算子，则在它生成的拓扑中拓扑闭包恰为 $gamma$；任意拓扑空间的拓扑闭包都是 Kuratowski 闭包算子，且由它重构出的拓扑等于原拓扑。因此 $X$ 上的 Kuratowski 闭包算子按逐点包含排序与 $X$ 上的拓扑保序同构。]

#proof[只需注意 $gamma(A)$ 是包含 $A$ 的最小不动点，而拓扑闭包是包含 $A$ 的最小闭集；反向则由拓扑闭包的基本性质直接验证。]

与闭包对偶，Kuratowski 内部算子 $iota$ 满足 $iota(X) = X$、$iota(P) subset.eq P$、幂等性及 $iota(P inter Q) = iota(P) inter iota(Q)$。取补对偶 $f^\#(s) = (f(s^c))^c$ 给出内部算子与闭包算子之间的反序对应，内部算子的不动点拓扑与对偶闭包算子生成的拓扑相同。

回到拓扑空间。$A$ 的口部为 $overline(A) without A$，$A$ 局部闭当且仅当其口部是闭集。嵌套差由 $D_0 = emptyset$ 与 $D_(n+1)(O_0, O_1, dots) = O_0 without D_n(O_1, dots)$ 递归给出；$s$ 称为 $n$-开集，若存在递降的开集族使 $s = D_n(O)$，其补为 $n$-开集者称为 $n$-闭集。$1$-闭集恰为闭集，$2$-开集恰为局部闭集，也恰为两个闭集之差。层级随 $n$ 递增，每个 $n$-开集都是拓扑构造性的，且连续原像保持这一性质。

由全体开集生成的布尔子代数称为构造性布尔子代数，其元素是拓扑构造性集合。开集与局部闭集都构造性，由二者生成的是同一个子代数；构造性在连续原像下封闭，同胚同时保持并反映它。构造性集合的边界无处稠密，故非空空间中既稠密又余稠密的集合不是构造性的。

#theorem[构造性集合与局部闭划分][在任意拓扑空间中，$Z$ 是拓扑构造性的当且仅当它是某个有限局部闭划分的若干层之并；任意有限族构造性集合都有同时适配它们的有限局部闭划分。在 Noetherian 空间中，同样的刻画对逆紧构造性集合成立。]

若进一步要求分层局部有限并满足相对边界条件，即 $overline(S(alpha)) inter S(gamma) != emptyset$ 时有 $S(gamma) subset.eq overline(S(alpha))$，则得到分层。紧空间上分层的可构造并是拓扑构造性的，且对补封闭。正则闭集是满足 $overline(op("int")(s)) = s$ 的子集，它们构成完备布尔代数：并为集合并，交为 $overline(op("int")(U inter V))$，补为 $overline(U^c)$。

$U$ 称为 $theta$-开集，若每个 $x in U$ 都有开邻域 $V$ 满足 $overline(V) subset.eq U$；补集 $theta$-开者称为 $theta$-闭集。$theta$-开集对任意并与有限交封闭，因而构成一个比原拓扑粗的拓扑，在正则空间中它与原拓扑相同。$theta$-闭包 $op("Cl")_theta(A)$ 由"$x$ 的每个开邻域都与 $A$ 相交"定义，它总是闭集，$F$ 为 $theta$-闭集当且仅当它是自己的 $theta$-闭包。

#theorem[Janković 定理][拓扑空间是 Hausdorff 的，当且仅当它的每个紧子集都是 $theta$-闭集。]

设 $cal(I)$ 是 $X$ 上的理想。$A$ 关于 $(tau, cal(I))$ 的局部函数为 $A^* = lr(\{ x | forall U in tau, x in U => A inter U in.not cal(I) \})$。它对 $A$ 单调、对理想反单调，总是闭集且有限并可加；局部闭包 $op("Cl")^*(A) = A union A^*$ 是 Kuratowski 闭包算子，它生成的拓扑记作 $tau^*(cal(I))$。

#theorem[理想拓扑的基本性质][$tau^*(cal(I))$ 比 $tau$ 细，其闭集恰为满足 $F^* subset.eq F$ 的集合，并以 $lr(\{ V without K | V in tau, K in cal(I) \})$ 为基；若 $cal(I)$ 与 $tau$ 相容，则其开集恰为形如 $V without K$ 的集合。理想越大，所得拓扑越粗；底理想给出原拓扑，顶理想给出离散拓扑。]

#theorem[Janković–Hamlett 正则开不变性][若理想 $cal(I)$ 与 $tau$ 余稠密，即 $cal(I)$ 中的开集只有空集，则每个 $tau$-开集在两个拓扑中的闭包相同，每个 $tau$-闭集在两个拓扑中的内部相同；特别地，$U$ 在 $tau^*(cal(I))$ 中正则开当且仅当它在 $tau$ 中正则开。]

#proof[余稠密等价于 $X^* = X$，由此局部函数在开集上退化为普通闭包；两种拓扑的开集族之间的包含关系再给出正则开集的不变性。]

欧氏直线配可数理想时，$tau^*(cal(I))$ 严格变细，无理数集成为开集。取无处稠密集构成的理想时，局部函数为 $overline(op("int")(overline(A)))$，所得拓扑正是 Njåstad 的 $alpha$-拓扑。

点 $x$ 特化于 $y$ 指 $x in overline(\{y\})$。$s$ 的特殊化闭包是 $union.big_(x in s) overline(\{x\})$，它是包含 $s$ 的最小稳定于特殊化的集合，有限子集的两种闭包一致。偏序上的上集拓扑是 $T_0$ 的，其中局部闭集恰为序凸集；在 Alexandrov 离散的 $T_0$ 空间上，由特殊化序重构的上集拓扑就是原拓扑。Thomason 子集是补集拟紧的闭集之并，它稳定于特殊化、在构造拓扑中开；在 Noetherian 空间中它恰为稳定于特殊化的子集。

下幂空间以闭集与开集相交所得的菱形集为子基，并保持准 Polish 性；可数投射塔的 lax 余极限森林以上锥为拓扑基，各层为 $T_0$ 时森林也是 $T_0$。
