== 邻近正则集与邻近凸泛函

设 $H$ 为实内积空间。对 $S subset H$ 与 $x in H$，引入邻近法锥如下。

#definition[邻近法锥][
当 $x in S$ 时，定义
$ cal(N)^P(S; x) = lr(\{ v in H | exists sigma >= 0, forall y in S, chevron.l v, y - x chevron.r <= sigma norm(y-x)^2 \}) . $
当 $x in.not S$ 时，规定 $cal(N)^P(S; x) = emptyset$。
]

$v in cal(N)^P(S; x)$ 等价于存在 $tau > 0$，使得 $x$ 是 $x + tau v$ 到 $S$ 的最近点。邻近法锥对非负数乘与向量加法封闭，因而是凸锥；对任意度规投影点 $p$，总有 $x-p in cal(N)^P(S; p)$。它含于 Fréchet 法锥与极限法锥，并在 $S$ 凸时与通常的凸法锥重合。若闭球紧致，则局部闭点处的极限法锥等于沿 $S$ 中收敛序列的邻近法锥极限；特别地，该点为内点当且仅当极限法锥为 $\{0\}$。例如两条正交直线之并的原点，其邻近法锥为 $\{0\}$，而极限法锥严格更大。

#definition[一致邻近正则性][
设 $S subset H$ 闭且 $0 < rho <= infinity$。称 $S$ 为一致 $rho$-邻近正则，若对任意 $x,y in S$ 与 $zeta in cal(N)^P(S; x)$，有
$ chevron.l zeta, y - x chevron.r <= frac(rho^(-1), 2) norm(zeta) norm(y-x)^2 . $
]

记 $cal(N)^P_1(S; x) = cal(N)^P(S; x) inter overline(B)(0,1)$ 为截断邻近法映射。对 $x,y in S$，$u in cal(N)^P_1(S; x)$ 与 $v in cal(N)^P_1(S; y)$，称该映射为 $lambda$-次单调，若
$ chevron.l u-v, x-y chevron.r >= -lambda norm(x-y)^2 . $
下述等价刻画把几何正则性化归为单调性。

#theorem[截断邻近法映射等价][
设 $H$ 完备，$S subset H$ 闭且 $0 < rho <= infinity$。则 $S$ 一致 $rho$-邻近正则，当且仅当 $cal(N)^P_1(S;dot.op)$ 为 $rho^(-1)$-次单调。
]

#proof[
必要性由一致邻近正则不等式分别作用于 $x,y$ 并相减得到。充分性先沿截断法向量的射线传播，得到集合沿法向的二次支撑估计，再令截断半径放大，即还原定义中的不等式。
]

相应结论对闭凸集与截断半径给出完整分类：每个闭凸集对任意 $0<rho<=infinity$ 都一致 $rho$-邻近正则，而在完备空间中，一致 $infinity$-邻近正则恰与凸性等价。平面中闭球外部的临界半径为 $r$，而 $2r$ 已不再成立；平面尖角集则对任何 $rho$ 都不一致邻近正则。

#theorem[管状唯一投影][
设 $H$ 完备，$S subset H$ 非空闭且 $0 < rho <= infinity$，并假定 $cal(N)^P_1(S;dot.op)$ 为 $rho^(-1)$-次单调。若 $"dist"(w,S) < rho$，则 $w$ 在 $S$ 中有唯一最近点 $p$，且 $w-p in cal(N)^P(S; p)$。此外，$S$ 的最近点投影在管状邻域 $\{w | "dist"(w,S) <= theta\}$（$theta < rho$）上 Lipschitz，且 $w |-> "dist"(w,S)^2$ 在该管状邻域内 Fréchet 可微。上述结论特别适用于非空一致 $rho$-邻近正则集。
]

#proof[
存在性来自 Borwein--Preiss 二次变分原理所给出的近似临界点，再利用截断法映射的次单调性控制法向增长。唯一性、Lipschitz 估计及剩余向量属于邻近法锥，均由两点余强制性估计与最近点最优性得到。
]

下面转向扩展实值泛函。对 $beta > 0$，记约束 Moreau--Yosida 预解集
$ J_beta(h+delta_K)(z) = op("argmin")_(y in K) lr(\{ h(y) + frac(norm(y-z)^2, 2 beta) \}) . $

#definition[邻近凸性][
设 $h$ 为 $H$ 上的扩展实值函数，$K,S subset H$。若存在 $alpha > 0$，使得对每个 $z in S$ 预解集非空，且对任意 $p in J_beta(h+delta_K)(z)$ 与 $x in K$，有
$ h(p) <= h(x) + frac(alpha, beta) chevron.l z-p, p-x chevron.r , $
则称 $h$ 在步长 $beta$ 下关于锚集 $S$ 邻近凸。若此性质对 $S=K$ 成立，并且 $K$ 闭、$h$ 为真正泛函且 $K inter op("dom") h$ 非空，则称 $h$ 在 $K$ 上步长 $beta$ 邻近凸。
]

#theorem[预解算子与三点下降][
若 $h$ 以模数 $alpha$ 关于 $S$ 邻近凸，则对 $z in S$，预解集为单点，记为 $p=op("prox")_(beta h)(z)$。该算子满足
$ norm(p_1-p_2)^2 <= chevron.l p_1-p_2, z_1-z_2 chevron.r , quad z_1,z_2 in S , $
即在其锚集上 firm nonexpansive；并有次微分包含
$ frac(alpha, beta)(z-p) in partial lr(h+delta_K)(p) . $
若 $x in K$ 且 $h(x) != infinity$，则三点下降不等式成立：
$ h(p)-h(x) <= frac(alpha, 2 beta) lr(norm(z-x)^2 - norm(p-x)^2 - norm(z-p)^2) . $
]

#proof[
约束预解集的最优性条件给出 Moreau--Yosida 次微分关系，结合邻近凸不等式得到所述包含。对 $z_1,z_2$ 的邻近凸不等式交换次序并相加，交叉项消去即得 firm nonexpansiveness。将 $x$ 直接代入邻近凸不等式并用内积恒等式展开，即化为三点下降。
]

在闭球紧致的实赋范空间中，若 $h$ 在闭集 $K$ 上下半连续，具有非空有效域，且沿线段满足带正模数 $gamma$ 的强拟凸估计，则 $h$ 二次超强制并唯一达到全局极小值。更一般地，在闭球紧致空间中，二次弱强制、下半连续且真正值的泛函，其每个约束 Moreau--Yosida 预解集均非空。二次超强制、范数强制与二次弱强制构成逐级减弱的增长条件。

邻近凸性具有广泛的判定准则：完备内积空间中，闭凸集上的下半连续凸泛函对每个 $beta > 0$ 都邻近凸；闭环上的非负二次函数即使环非凸也邻近凸。在一维闭区间 $[0,r]$ 上，二次函数 $-a x^2 - b x$（$a>0$，$b>=0$）邻近凸的尖锐阈值是 $r/(a r+b) <= beta$。最后，在可分 $ell^2$ 乘积上，各分量以同一模数 $alpha$ 邻近凸时，其和函数仍邻近凸。
