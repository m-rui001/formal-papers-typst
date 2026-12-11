== 法向迹为零的向量场空间 $H_0(op("div"); Omega)$

设 $E$ 为有限维实内积空间，$mu$ 为 $E$ 上的加性 Haar 测度，$Omega subset E$ 为开集。记 $L^2(Omega; E)$ 与 $L^2(Omega; bb(R))$ 为关于 $mu$ 在 $Omega$ 上的限制的平方可积函数空间，并令 $J = L^2(Omega; E) times L^2(Omega; bb(R))$ 为它们的乘积 Hilbert 空间，赋以欧氏乘积内积。对 $phi in W^(1,2)(Omega)$，以 $phi$ 表示其函数值，以 $nabla phi in L^2(Omega; E)$ 表示其梯度，二者均视为 $J$ 中相应分量空间里的元素。以下用 $chevron.l dot, dot chevron.r$ 表示相应 $L^2$ 空间的内积，它们都是 $Omega$ 上按 $mu$ 的积分。

#definition[Green 泛函与空间 $H_0(op("div"); Omega)$][对每个 $phi in W^(1,2)(Omega)$，定义 $J$ 上的线性泛函 $ell_phi$ 为 $ ell_phi (v, g) = chevron.l v, nabla phi chevron.r + chevron.l g, phi chevron.r, quad (v, g) in J, $ 其中两个内积分别取自 $L^2(Omega; E)$ 与 $L^2(Omega; bb(R))$；由 Cauchy–Schwarz 不等式，它是连续线性泛函，其范数不超过 $norm(nabla phi)_(L^2(Omega; E)) + norm(phi)_(L^2(Omega; bb(R)))$。定义 $ H_0(op("div"); Omega) = inter.big_(phi in W^(1,2)(Omega)) op("ker") ell_phi subset J. $ 这是 $J$ 中一族连续线性泛函的核的交，因而是闭子空间，关于诱导内积成为 Hilbert 空间。其元素写作 $u = (v, g)$，其中 $v in L^2(Omega; E)$ 称为向量场分量，$g in L^2(Omega; bb(R))$ 称为 $u$ 的弱散度，记作 $g = op("div") u$；取坐标的两个投影都是连续线性映射。反之，若 $v$ 与 $g$ 满足对一切 $phi in W^(1,2)(Omega)$ 都有 $ell_phi (v, g) = 0$，则 $(v, g)$ 确定该空间的一个元素。]

上述条件正是说向量场的弱法向迹对所有 $W^(1,2)(Omega)$ 检验函数为零，因此该空间是经典空间 $H_0(op("div"); Omega)$ 在一般开集上的定义，不要求 $Omega$ 有界或具有光滑边界。把向量场与候选散度一并放进乘积空间 $J$，使散度成为元素自身的一部分而不必预先由向量场决定；闭性则保证了极限过程下这一结构不被破坏，所得空间上的内积与范数也直接继承自 $J$。

#theorem[弱 Green 恒等式][对任意 $u = (v, g) in H_0(op("div"); Omega)$ 与任意 $phi in W^(1,2)(Omega)$，有 $ chevron.l v, nabla phi chevron.r + chevron.l g, phi chevron.r = 0. $ 等价地，$ integral_Omega (chevron.l v(x), nabla phi(x) chevron.r + g(x) phi(x)) dif mu(x) = 0. $]

#proof[按定义，$u$ 落在每个 $ell_phi$ 的核中，代入即得第一式；第二式由 $L^2$ 内积的积分表示给出。] 这表明 $u$ 的两个分量在每个检验函数处互相匹配：向量场与梯度的配对恰好抵消弱散度与函数值的配对。

#theorem[图内积与图范数][对 $u = (v, g)$ 与 $u' = (v', g')$，有 $ chevron.l u, u' chevron.r = chevron.l v, v' chevron.r + chevron.l g, g' chevron.r, $ 且右端可写成 $Omega$ 上的积分。特别地，$ norm(u)^2 = norm(v)_(L^2(Omega; E))^2 + norm(g)_(L^2(Omega; bb(R)))^2, $ 从而向量场分量与弱散度各自的 $L^2$ 范数都被图范数控制。]

这是乘积空间 $J$ 的内积限制到闭子空间上的结果，于是 $H_0(op("div"); Omega)$ 作为 $J$ 的闭子空间完备，其拓扑由两个分量的 $L^2$ 范数共同决定。

#proposition[向量场分量的单射性][若 $u = (v, g) in H_0(op("div"); Omega)$ 的向量场分量 $v = 0$，则 $g = 0$。因此两个元素相等当且仅当它们的向量场分量相等，弱散度由向量场唯一确定，映射 $u arrow.r v$ 是单射。]

#proof[由弱 Green 恒等式，$g$ 与所有 $phi in W^(1,2)(Omega)$ 在 $L^2(Omega; bb(R))$ 中正交，故 $g = 0$；对两个元素作差即得其余结论。弱散度对向量场的这种唯一性正是把散度并入元素定义的合理性所在。]

#example[光滑紧支向量场与非平凡性][设 $Phi in cal(D)(Omega; E)$ 为光滑紧支向量场。则 $Phi$ 连同其经典散度给出 $H_0(op("div"); Omega)$ 中的元素，其弱散度由经典散度的 $L^2$ 类表示；对应 $Phi arrow.r (Phi, op("div") Phi)$ 是线性映射，并且是单射。特别地，若 $E$ 非平凡且 $Omega$ 非空，则存在 $u in H_0(op("div"); Omega)$ 同时满足 $u != 0$ 与 $op("div") u != 0$，从而该 Hilbert 空间不为零。]

#remark[周期检验函数的拉回][设 $Omega subset bb(R)^d$ 有界。环面上的光滑周期标量检验函数可以沿周期映射拉回为 $W^(1,2)(Omega)$ 中的检验函数；把 Green 泛函作用于这样的检验函数时，向量场分量与拉回后的周期梯度配对，从而把环面上的周期结构代入弱 Green 恒等式，为在有界区域上使用周期检验函数提供了具体的检验函数来源。]
