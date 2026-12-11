== 线性逻辑的基扩张语义、相空间与图形证明

设 $A$ 为原子命题集合。
#definition[直觉主义乘法—加法线性逻辑与基扩张语义][
公式由原子 $p$、线性蕴含 $phi ⊸ psi$、乘法合取 $phi ⊗ psi$、加法析取 $phi ⊕ psi$、加法合取 $op("with")(phi,psi)$ 及常量 $1,0$ 生成；上下文是公式的有限多重集，判断 $Gamma tack.r phi$ 由恒等规则及各联结词与单位的引入、消去规则生成，切割规则可由推导归纳得到。原子规则采用分组自然演绎格式：一个规则给出结论原子及若干前提组，每组记录各前提原子及其被解除的资源多重集；线性原子基 $B$ 是这类规则的集合，$S tack.r_B p$ 表示从原子资源多重集 $S$ 线性推出原子 $p$。

支持关系 $B;S models phi$ 按公式递归定义：原子情形为 $S tack.r_B p$；张量情形要求把 $S$ 分成分别支持两个因子的资源；加法析取与合取分别取支持的析取与合取；乘法单位 $1$ 仅由空资源支持；线性蕴含与加法零分别满足
$ B;S models phi ⊸ psi <=> forall C, B subset.eq C => forall U, (C;U models phi => C;S+U models psi) $
与
$ B;S models 0 <=> forall C, B subset.eq C => forall U, forall p in A, (S+U) tack.r_C p $
上下文支持 $B;S models Gamma$ 是把 $S$ 分配给 $Gamma$ 中各公式所得的支持关系，语义推论定义为
$ Gamma models_B^S phi <=> forall C, B subset.eq C => forall U, (C;U models Gamma => C;S+U models phi) $
而 $Gamma models phi$ 表示对每个原子基 $B$ 都有 $Gamma models_B^0 phi$。原子可导性、公式支持与上下文支持均对基扩张单调。
]

#theorem[基扩张语义的可靠性与完备性][
对任意原子集合 $A$，若 $Gamma tack.r phi$，则 $Gamma models phi$；若 $A$ 为无限集，则逆命题也成立，因而此时自然演绎可导性与基扩张语义有效性等价。
]
#proof[
可靠性对推导树归纳：原子情形使用基扩张单调性，张量情形拆分资源，蕴含与加法零情形使用定义中的扩张量化与周围资源量化。完备性在原子集无限时，为非可导序列构造相应的原子基，再用切割规则逐层消去联结词。零子句中的周围资源量化是必要的：若省去它，可导的“加法零与原子 $0$ 推出原子 $1$”将在语义中失效。
]

#definition[直觉主义相空间][
设 $M$ 为交换幺半群。对 $X,Y subset M$，令 $X dot Y=lr(\{x dot y | x in X, y in Y\})$，$X ⊸ Y=lr(\{y in M | forall x in X, x dot y in Y\})$，则 $X dot Z subset.eq Y$ 当且仅当 $Z subset.eq X ⊸ Y$。直觉主义相空间由一族对任意交封闭、并且当 $Y in cal(D)$ 时对任意 $X subset M$ 都有 $X ⊸ Y in cal(D)$ 的子集 $cal(D)$ 给出，其闭包为
$ "cl"_P(X)=inter.big lr(\{Y in cal(D)_P | X subset.eq Y\}) $
]

#proposition[相位闭包][
闭包算子具有扩张性、单调性和幂等性，其像恰为闭集，闭集也恰为闭包的不动点；它与乘法相容：
$ "cl"_P(X) dot Y subset.eq "cl"_P(X dot Y), quad "cl"_P(X) dot "cl"_P(Y) subset.eq "cl"_P(X dot Y) $
并且 $"cl"_P("cl"_P(X) dot "cl"_P(Y))="cl"_P(X dot Y)$；若 $Y$ 闭，则 $"cl"_P(X) ⊸ Y=X ⊸ Y$。
]

#theorem[余图公式的 ACU 表示定理][
设 $L$ 为标签集合。有限顶点标记简单图在模组合下封闭：给定 $n$ 个顶点上的简单图 $Q$ 及图族 $G_1,dots,G_n$，取各因子的不交顶点集，并在不同因子之间按照 $Q$ 的边添加边；$Q$ 为无边图时得到 $n$ 元并 $op("par")$，为完全图时得到 $n$ 元张量 $op("tens")$，单点图记为 $op("sng")(l)$。给定标签映射 $iota:L -> L$，图对偶 $G^iota$ 同时对标签施行 $iota$ 并对边取补，线性蕴含定义为 $G ⊸ H=G^iota op("par") H$。余图公式由单位、标签原子、$op("par")$ 与 $op("tens")$ 生成，相对于 $iota$ 的 De Morgan 否定固定单位并交换并与张量；ACU 结构等价 $phi approx psi$ 由自反、对称、传递、同余以及并与张量的结合律、交换律、单位律生成。图解释 $op("Gr")(phi)$ 把单位解释为空图、原子解释为单点图，并分别以图的不交并和完全连接解释 $op("par")$ 与 $op("tens")$。则对任意余图公式 $phi,psi$，
$ phi approx psi <=> op("Gr")(phi) equiv op("Gr")(psi) $
其中 $equiv$ 表示保持标签的图同构；进一步，有限顶点标记图 $G$ 同构于某个 $op("Gr")(phi)$，当且仅当其底层简单图不含四点路径 $P_4$；若 $iota$ 为对合，则 De Morgan 否定与图对偶严格对应：
$ op("Gr")(op("Neg")_iota(phi)) equiv op("Gr")(phi)^iota $
]

在图层面，规则是图之间的二元关系，规则的对偶反转前提与结论并对二者取图对偶；开放演绎由恒等、标记图同构、规则实例、顺序复合与任意模组合生成，长度计算规则步数，规则可导指其每个实例都有开放演绎，规则可容许指它保持从空图出发的可证性。当 $iota$ 为对合时，$n$ 元并与 $n$ 元张量在图对偶下互换，线性蕴含的对偶为 $G op("tens") H^iota$，规则对偶也是对合；开放演绎的对偶反转方向并保持长度。

表示定理的正向对公式结构归纳，结合律、交换律与单位律分别对应不交并与完全连接的典范同构；反向先消去单位，再利用无 $P_4$ 图的递归分解构造公式，顶点标签只决定原子标签，不改变底层图是否可表示。
