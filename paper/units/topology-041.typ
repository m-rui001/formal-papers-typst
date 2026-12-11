== 度量空间中的扩张、凸性与维数

设 $X$、$Y$ 为伪度量空间，$d$ 为其距离。若存在 $L >= 0$ 使 $d(f(x), f(y)) <= L d(x, y)$ 对一切 $x, y in X$ 成立，则称 $f : X -> Y$ 为 Lipschitz 映射。

#definition[Lipschitz 半范数与 McShane–Whitney 扩张][$f$ 的最优 Lipschitz 半范数定义为 $norm(f)_"Lip" = op("inf") lr(\{ L >= 0 | forall x, y in X, d(f(x), f(y)) <= L d(x, y) \})$。设 $S subset.eq X$ 非空，$phi_0 : S -> bb(R)$ 为 $K$-Lipschitz 映射，则 McShane 下扩张与 Whitney 上扩张分别为 $F^M(x) = op("sup")_(u in S) (phi_0(u) - K d(x, u))$ 与 $F^W(x) = op("inf")_(u in S) (phi_0(u) + K d(x, u))$，其凸组合 $F_alpha = (1 - alpha) F^M + alpha F^W$（$0 <= alpha <= 1$）也是扩张。]

Lipschitz 映射的半范数总能达到；常值映射的半范数为 $0$，到度量空间的映射半范数为 $0$ 当且仅当它是常值。半范数对复合次乘、对加法次可加、对数乘绝对齐次，取绝对值、取逐点最大值与限制到子集都不增大。三个扩张都在 $S$ 上与 $phi_0$ 重合且是 $K$-Lipschitz 的，任何 $K$-Lipschitz 扩张 $F$ 都满足 $F^M <= F <= F^W$。

#theorem[Hölder 扩张][设 $0 < alpha <= 1$，$f : X -> bb(R)$ 在 $S$ 上是 $(H, alpha)$-Hölder 的。则存在 $X$ 上与 $f$ 在 $S$ 上重合的 $(H, alpha)$-Hölder 映射，并保持 $f$ 在 $S$ 上的一切单侧上下界；结论可逐坐标地推广到有限维上确界空间、欧氏空间、任意指标集的上确界空间与离散指标集上的有界连续函数空间，并均有带闭球支集控制的版本。]

其思路是先作雪化变换把 Hölder 条件化为 Lipschitz 条件，再逐坐标应用上述构造。指数限制是本质的：对 $alpha > 1$，恒等映射在两点集上是 $(1, alpha)$-Hölder 的，却没有任何全局 Hölder 扩张。

函数 $g : X -> bb(R)$ 称为极值的，若 $d(x, y) <= g(x) + g(y)$ 恒成立且每个值都不能再严格降低。极值函数非负、$1$-Lipschitz、连续，任意两个极值函数之差一致有界，故全体极值函数上有一致距离，所得空间即 $X$ 的 Isbell 超凸包。

把 $x$ 送到距离函数 $y |-> d(x, y)$ 的典型嵌入是等距的，而该包是超凸的。因此，若 $Y$ 是超凸度量空间，则任意伪度量空间 $Z$ 的子集 $s$ 上的 $K$-Lipschitz 映射都能扩张为 $Z -> Y$ 的 $K$-Lipschitz 映射。紧度量空间的超凸包仍紧。

#definition[Hausdorff 型距离][对 $X$ 的子集 $C$、$D$，有向 Hausdorff 距离为 $h(C, D) = op("sup")_(x in C) op("inf")_(y in D) d(x, y)$，$ell^r$-Hausdorff 距离为 $h_r(C, D) = norm((h(C, D), h(D, C)))_r$；以 $z in Z$ 为基点的点 Hausdorff 距离，是使两集合在闭球 $overline(B)(z, 1/epsilon)$ 内互相 $epsilon$-逼近的最小 $epsilon in (0, 1/2)$。]

有向距离对闭包不变，在非空紧集上达到，其值为零当且仅当 $C subset.eq D$。在非空紧集上，两个有向距离的最大值是通常的 Pompeiu–Hausdorff 距离，$h_infinity$、$h_1$、$h_2$ 分别给出该距离、两有向距离之和与平方和的平方根。点 Hausdorff 距离对称且满足三角不等式，取值为零当且仅当两闭包相同；完备度量空间中的闭子集按此距离构成完备度量空间。非空紧连通集的 Hausdorff 极限仍连通。

曲线长度给出内在距离：它是所有连续路径长度的下确界，支配原距离并满足三角不等式，局部相等的两个伪度量给出相同的内在距离。

#theorem[Menger 度量凸性基本定理][完备的 Menger 凸度量空间是测地空间，即任意两个不同点都可由一条度量线段连接。]

Menger 凸性只要求任意两个不同点之间存在与两端点都不同的第三点；测地空间与实赋范空间的实凸子集都是 Menger 凸的，有理数直线是 Menger 凸的却不是测地的，说明完备性不可省略。

#proof[取定两点后递归地取中点，得到一列 Cauchy 点列；完备性保证其极限存在，并由此拼出连接两端点的等距线段。]

Lifschitz 特征是使闭球相交性质成立的常数的上确界：实直线的特征为 $2$，欧氏平面的特征为 $sqrt(2)$，而 $ell^1$、$ell^infinity$ 的特征为 $1$。度量倍增引理断言，若 $M$ 在 $D$ 的紧子集上有界且 $2k < M(y) op("infdist")(y, S without D)$，则存在 $x in D$ 使闭球 $overline(B)(x, k / M(x)) subset.eq D$。紧度量空间上的等距自映射必为双射，其一致等距群按一致收敛拓扑是紧的。完备正则的正规半度量空间上的 $phi$-压缩自映射有唯一不动点。

孔隙度度量集合在每个小尺度上留下多大的空球：孔隙半径是包含于 $B(x, epsilon) without E$ 的开球半径的上确界，孔隙度是它与 $epsilon$ 之比的上极限的两倍，并与到 $E$ 的距离函数的大 Lipschitz 导数互相夹逼；单点集是孔隙的而闭单位区间不是。下孔隙集无处稠密，$sigma$-下孔隙集是第一纲集，故在 Baire 空间中余 $sigma$-下孔隙集包含稠密的 $G_delta$ 子集。

#theorem[维数的比较][记 $op("dim")_"B"^-$、$op("dim")_"B"^+$ 为下、上盒维数，$op("dim")_"MB"$ 为修正上盒维数，$op("dim")_"L"^theta$ 为参数 $theta$ 的下谱。对任意子集 $A$ 与 $0 < theta < 1$，有 $op("dim")_"H"(A) <= op("dim")_"MB"(A) <= op("dim")_"B"^+(A)$ 以及 $op("dim")_"L"(A) <= op("dim")_"L"^theta(A) <= op("dim")_"B"^-(A) <= op("dim")_"B"^+(A)$；这些维数对闭包与双 Lipschitz 映射不变，并在 $[0, 1]^d$ 与 $bb(R)^d$ 上都等于 $d$。]

修正上盒维数是所有可数覆盖上各片上盒维数上确界的下确界，因而对可数并稳定。欧氏空间中闭 $delta$-网格立方体的覆盖数与内部覆盖数相差至多只依赖维数的常数。乘积的上盒维数介于两因子维数的最大值与和之间，且区间内任一中间值都可由紧度量空间实现。开球的局部度量熵积分有限当且仅当该球全有界。
