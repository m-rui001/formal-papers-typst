== 邻域模态逻辑的语义、完备性与积框架

#definition[多模态语法、邻域语义与局部核][
设 $I$ 为模态指标集，$P$ 为命题变元集。公式由 $⊥$、原子、否定、合取及 $□_i$ 归纳生成，其余联结词按通常方式定义。基本公理为 $K_i,T_i,D_i,4_i$，交互公理包括
$ op("sub")_(i_0,i_1,i_2)(phi):=□_(i_0)phi arrow.r (□_(i_1)phi and □_(i_2)phi), quad op("mix")_(i_0,i_1,i_2)(phi):=□_(i_0)phi arrow.r (□_(i_1)□_(i_2)phi and □_(i_2)□_(i_1)phi), $
以及交换公理与 Church–Rosser 公理。正规多模态逻辑包含全部经典重言式与各 $K_i$，并对分离规则、必然化及同时代入封闭；最小的正规闭包给出 $op("K")_I$、公理扩张与融合。

Scott–Montague 邻域框架是 $(W,□)$，其中 $□:cal(P)(W) arrow.r cal(P)(W)$，它等价于局部邻域函数 $N_F(w)=lr(\{X in cal(P)(W) | w in □X\})$。给定赋值 $V$，真集递归定义为 $norm(p)_(F,V)=V(p)$，$norm(⊥)=emptyset$，$norm(phi and psi)=norm(phi) inter norm(psi)$，$norm(not phi)=W without norm(phi)$，$norm(□phi)=□(norm(phi))$，$norm(◇phi)=(□(W without norm(phi)))^c$；点态满足、模型有效与框架有效分别由真集成员关系、全体世界及所有赋值定义。反身、正则、单调与传递分别由 $□X subset.eq X$、$□X inter □Y subset.eq □(X inter Y)$、$X subset.eq Y arrow.r.double.long □X subset.eq □Y$、$□X subset.eq □□X$ 刻画。局部核为 $c_F(w)=inter.big N_F(w)$；框架含核指 $c_F(w) in N_F(w)$，增广框架是单调且含核的框架。滤邻域框架令每个 $tau_i(w)$ 为 $W$ 上的滤子并以真集属于 $tau_i(w)$ 解释 $□_i$；Kripke 框架则以关系 $R_i$ 的全体后继解释 $□_i$。
]

#proposition[公理比较与框架对应][
在 $T_(i_1),T_(i_2)$ 下 $op("mix")_(i_0,i_1,i_2)$ 推出 $op("sub")_(i_0,i_1,i_2)$；在 $4_(i_0)$ 与 $op("sub")_(i_0,i_1,i_2)$ 下反向推出 $op("mix")_(i_0,i_1,i_2)$。对不同变元 $p,q$，一般邻域框架满足
$ F models □p arrow.r p <=> F "反身", quad F models (□p and □q) arrow.r □(p and q) <=> F "正则", $
$ F models □(p and q) arrow.r (□p and □q) <=> F "单调", quad F models □p arrow.r □□p <=> F "传递". $
滤邻域语义中 $T_i,D_i,4_i$ 分别对应每个邻域含其世界、空集不属于邻域族以及邻域的后继集仍为邻域；$op("sub")$ 对应 $tau_(i_0)(w) subset.eq tau_(i_1)(w) inter tau_(i_2)(w)$，$op("mix")$ 对应两个方向的复合邻域条件；Kripke 语义中它们分别对应反身、序列、传递、关系包含以及复合关系包含于 $R_(i_0)$。
]

#theorem[关系表示与有界态射][
把 Kripke 关系 $R_i$ 在世界 $w$ 的后继集换成其主滤子，得到滤邻域框架；该嵌入逐公式保持真集，因而保持框架逻辑，主滤子解释恰好把“对所有后继成立”改写为“后继集属于主滤子”。增广邻域框架与二元关系之间有典范双射，其关系由 $w R_F v <=> v in c_F(w)$ 给出，并在该关系上逐公式保持邻域真集与 Kripke 真集，这是由 $w in □X <=> c_F(w) subset.eq X$ 直接得到的。有限框架和增广框架均核心完备；框架含核时非单调核退化为只含局部核的单点集。Kripke 与滤邻域有界态射均保持满足关系，满射有界态射保持框架逻辑的包含关系，且 Kripke 嵌入把两种有界态射相互对应。
]

单模态经典模态逻辑包含经典重言式，并对分离规则、同时代入及等价置换封闭；局部语法后果 $Gamma tack.r_L phi$ 指存在来自 $Gamma$ 的有限公式表，其合取蕴含 $phi$ 属于 $L$。若 $W_L$ 为极大一致集族，则 $abs(phi)_L=lr(\{Gamma in W_L | phi in Gamma\})$，典范框架满足 $□abs(phi)_L=abs(□phi)_L$，而最小典范框架为
$ □^-_L X=cases(abs(□phi)_L & "若" exists phi, X=abs(phi)_L, emptyset & "否则"). $
对正规多模态逻辑 $Lambda$，典范关系定义为 $Gamma R_i^Lambda Delta <=> forall phi, □_i phi in Gamma arrow.r.double.long phi in Delta$。滤子先按有限公式集 $S$ 中的真值一致关系取商：邻域滤子要求商框架上的必然算子与原真集像相容，Kripke 滤子满足赋值、前向与回溯条件，有限 $S$ 的商至多有 $2^(abs(S))$ 个世界。

#theorem[典范完备性与有限模型性质][
每个一致的经典模态逻辑都可用 Lindenbaum 扩张得到极大一致集；典范模型满足真值引理，故每个一致的典范经典逻辑相对于验证其全部定理的邻域框架类强完备。最小典范框架在逻辑包含 $op("E4"),op("EC"),op("ET")$ 时分别为传递、正则、反身框架；包含 $op("EM")$ 时其补充闭包仍为典范框架；$op("EMC4")$ 证明 $K$，而 $op("EK4")$ 严格包含于 $op("EMC4")$。对一致的正规多模态逻辑，典范 Kripke 模型满足存在引理与真值引理并给出典范完备性；$T_i,D_i$ 与 $op("mix")$ 的全部实例分别保证典范关系反身、序列及满足相应复合包含。借助子公式闭包及 $op("mix")$ 闭包，单模态 $op("T"),op("D")$，以及三模态 $op("K")$、$op("D")⊗op("D")⊗op("D")$、$op("T")⊗op("T")⊗op("T")$ 各自加入 $op("mix")$ 后均具有有限反模型性质：Lindenbaum 引理与极大一致集的存在引理给出典范世界，真值引理由公式结构归纳证明，而滤子中公式真值只依赖有限集合，故商世界有限，滤子基本定理再把反模型压缩为有限反模型。
]

给定两个单模态框架，其双模态积含水平与垂直两个关系：水平只改变第一坐标，垂直只改变第二坐标；全积再加入两个坐标同步移动的乘积关系。邻域版本以相应滤子的直积定义，并得到乘积逻辑 $L_1 ×_n L_2$ 与全积逻辑 $L_1 ×_n^+ L_2$。

#proposition[积框架的逻辑][
邻域积与 Kripke 积同主滤子嵌入相容，积映射保持两类有界态射。两种邻域乘积逻辑均为正规逻辑，并包含相应单模态逻辑的融合。每个全邻域积都验证 $op("mix")$；因子验证 $T$ 或 $D$ 时全积分别保持这些公理，而两个 $T$-因子的全积还验证 $op("sub")$。特别地，
$ (op("T")⊗op("T")⊗op("T"))⊕op("mix") subset.eq op("T")×_n^+op("T"), quad (op("D")⊗op("D")⊗op("D"))⊕op("mix") subset.eq op("D")×_n^+op("D"). $
在 $bb(N)$ 上令每个 $n$ 的邻域为所有包含 $n$ 的余有限集，可得非 Kripke 的 $T$-框架，其自全积非平凡且仍非 Kripke。相反，两个二周期 Kripke 框架均验证 $D$，但其全积及诱导的全邻域积均反驳 $op("sub")$，故 $op("sub")$ 不属于 $op("D")×_n^+op("D")$。
]
