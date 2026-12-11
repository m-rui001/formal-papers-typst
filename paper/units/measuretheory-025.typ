== 预测度的度量完备化与饱和超空间

设 $X$ 为集合，$Omega subset cal(P)(X)$ 为集合代数，即对补集和有限并封闭的子集族。$Omega$ 上的可加内容是映射 $m : Omega -> [0, infinity]$，满足 $m(emptyset) = 0$，并且对不交的 $A, B in Omega$ 有 $m(A union B) = m(A) + m(B)$。

#definition[可数可加与有限内容][称 $m$ 可数可加，若对 $Omega$ 中两两不交且并仍属于 $Omega$ 的序列 $(A_n)$，有 $m(union.big_n A_n) = sum_n m(A_n)$。若 $m(X) != infinity$，则称 $m$ 有限。]

#theorem[可数可加性的刻画][集合代数上的可加内容可数可加，当且仅当它是 $sigma$-次可加的。]
#proof[可数可加性直接给出 $sigma$-次可加性。反之，把可数并中的重叠部分逐层剥离成不交并，再用有限可加性与单调性逼近。]

由 $m$ 可诱导 $X$ 上的 Carathéodory 外测度 $m^*$，即对 $Omega$ 的可数覆盖取和的下确界。若 $m$ 是 $sigma$-次可加的，则 $m^*$ 在 $Omega$ 上与 $m$ 一致；此时 Carathéodory 可测集构成 $sigma$-代数，$m^*$ 在其上给出测度 $\hat m$，且仍与 $m$ 在 $Omega$ 上一致。

当 $m$ 有限时，可以在 $Omega$ 上取实值对称差伪度量。

#theorem[Fréchet–Nikodym 伪度量][设 $m$ 有限。对 $A, B in Omega$ 令 $d_m(A, B) = m(A triangle B)$，取其实数值。则 $d_m$ 是 $Omega$ 上的伪度量，$Omega$ 按包含关系成为布尔代数；取补是等距映射，二元并是 $2$-Lipschitz 的，质量映射 $A mapsto m(A)$ 是 $1$-Lipschitz 的。]
#proof[对称差满足三角不等式，其余性质由 $m$ 的有限可加性直接得到。二元并的界由联合估计 $d_m(A_1 union A_2, A_3 union A_4) <= d_m(A_1, A_3) + d_m(A_2, A_4)$ 给出。]

记 $overline(Omega)$ 为 $Omega$ 关于 $d_m$ 的 Hausdorff 完备化。布尔运算与序关系由连续延拓提升到 $overline(Omega)$ 上，使其仍为布尔代数；取补仍是等距映射，二元并与对称差都是 $2$-Lipschitz 的。

#theorem[延拓赋值][实值质量映射一致连续，故唯一延拓为 $overline(m) : overline(Omega) -> bb(R)$，并由此给出 $[0, infinity]$-值赋值。它是 $1$-Lipschitz 的，等于到零元的距离，并满足 $overline(m)(E) = 0 <=> E = bot$、模律 $overline(m)(E union F) + overline(m)(E inter F) = overline(m)(E) + overline(m)(F)$，以及对有限不交并的有限可加性；距离与赋值满足 $bar(d)(E, F) = overline(m)(E triangle F)$。]

完备化还有一种由集合直接给出的描述。

#definition[Cauchy 逼近闭包][设 $m$ 有限。定义 $tilde(S)$ 为所有满足如下条件的子集 $S subset X$ 构成的族：存在 $Omega$ 中的 Cauchy 序列 $(B_n)$，使 $m^*(B_n triangle S) -> 0$。]

#theorem[Carathéodory 等价][设 $m$ 有限且 $sigma$-次可加。则 $tilde(S)$ 是集合代数；子集 $S$ 属于 $tilde(S)$ 当且仅当 $S$ 是 Carathéodory 可测的，并且此时 $m(B_n) -> m^*(S)$。]

#theorem[与测度代数的等距同构][设 $m$ 为集合代数 $Omega$ 上有限且 $sigma$-次可加的可加内容，$\hat m$ 为相应的 Carathéodory 测度。则存在等距等价 $Phi : overline(Omega) -> cal(M)(hat m)$，它同时是布尔代数的序同构，并保持赋值，即 $\hat m(Phi(E)) = overline(m)(E)$。特别地，$overline(Omega)$ 是完备布尔代数，$overline(m)$ 对可数不交族可数可加，任意上确界被 $Phi$ 保持。]
#proof[把 $overline(Omega)$ 的元素用 Cauchy 序列表示，并将序列的极限集送入测度代数；外测度为零的对称差给出同一类，故映射良定义。等距性与赋值保持性来自 $bar(d)(E, F) = overline(m)(E triangle F)$ 以及 $m^*$ 在 $Omega$ 上与 $m$ 一致；满射性来自每个可测集都可由 $Omega$ 的 Cauchy 序列逼近。]

将 Cauchy 逼近闭包模去 $m^*$-零对称差所得的商，与 $overline(Omega)$ 等距且序同构，因此也与测度代数同构；可数并可由对角 Cauchy 序列显式构造。以限制在 $[0, 1]$ 上的 Lebesgue 测度为例，相应的完备化正是其测度代数。

另一条线索是测度取值的几何实现。设 $X$ 为拓扑空间。

#definition[饱和超空间][非空紧集 $A subset X times [0, 1]$ 称为饱和的，若 $A$ 与 $X times \{1\}$ 相交、包含 $X times \{0\}$，并且沿每条竖直纤维向下封闭。全体饱和非空紧集记为 $bar(M)(X)$，赋予 Vietoris 子空间拓扑与 Hausdorff 距离。]

#theorem[饱和超空间的性质][若 $X$ 为 Hausdorff 空间，则饱和非空紧集在 Vietoris 拓扑中闭；若 $X$ 紧且 Hausdorff，则 $bar(M)(X)$ 紧。其度量即 $X times [0, 1]$ 上的 Hausdorff 距离，当 $X$ 为完备度量空间时 $bar(M)(X)$ 完备。]
#proof[两个端点条件与向下封闭性都是闭条件，故取极限仍保持。紧性由非空紧集空间在 $X times [0, 1]$ 紧时紧得到。]

连续映射 $f : X -> Y$（$Y$ 紧）诱导推前 $bar(M)(f)$，由此得到紧 Hausdorff 空间范畴上的自函子。连续 $T$-范数给出作用 $r ast A = lr(\{ (x, T(r, t)) | (x, t) in A \})$；它保持饱和性，关于 $(r, A)$ 联合连续，并使有限加权上确界连续依赖于各族。

#theorem[Hausdorff 投影界][设 $X$ 有界，$A, B subset X times Y$ 为非空紧集，且二者到 $Y$ 的投影相同。则在 $X times Y$ 的上确界度量下，它们的 Hausdorff 距离不超过 $op("diam")(X)$。特别地，$bar(M)(X)$ 中任意两个元素的距离不超过 $op("diam")(X)$。]

支撑在单点 $x_0$ 上的饱和集 $({x_0} times [0, 1]) union (X times {0})$ 对应 Dirac 型的星测度。饱和性中的三个条件缺一不可：两点集 ${(0, 0), (0, 1)}$ 不是饱和的，而满足两个端点条件的紧集仍可能因缺少某个中间点而失败。
