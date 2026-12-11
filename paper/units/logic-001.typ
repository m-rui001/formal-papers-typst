== 答案集语义、算术可证性与互模拟

设 $A$ 为命题原子集合。析取规则由有限头部 $H$、正体 $B^+$ 和默认否定体 $B^-$ 组成，解释 $M subset.eq A$ 满足它当且仅当 $B^+ subset.eq M and B^- inter M = emptyset arrow.r.double.long H inter M != emptyset$。程序 $P$ 是规则集合，满足其全部规则的解释称为经典模型。相对 $M$ 的 Gelfond–Lifschitz 约简为
$ P^M = lr(\{(H,B^+,emptyset) | (H,B^+,B^-) in P and B^- inter M = emptyset\}), $
而 $M$ 是答案集当且仅当它是 $P^M$ 的包含极小模型；约简是正程序且幂等，$M$ 是 $P$ 的模型当且仅当它是 $P^M$ 的模型。若规则以 $a$ 为头原子、$b$ 为正体原子，则在正依赖图中记边 $a arrow.r^+ b$；同一规则的两个头原子从不落在同一强连通分量时程序无头圈，该性质在约简下保持。

#definition[算术语言、编码与公式层级][
固定含零、后继、加法、乘法及次序的一阶算术语言，公式由等式、$x <= y$、假命题、蕴含及全称量词构成，语义取标准模型 $bb(N)$，并以显式配对函数为语法对象定义哥德尔码；量词均受某项约束的公式称为 $Delta_0$ 公式，$Sigma_1$ 公式由 $Delta_0$ 公式经合取、析取和存在量词生成。
]

记 $Q$ 为 Robinson 算术。$Sigma_1$ 公式强数字表示谓词，是指以标准数字项代入后其真值与该谓词一致，且理论证明其正实例及其否定；功能表示则要求公式定义函数图且理论证明输出唯一。记 $op("Pr")_T(phi)=op("pr")_T(op("code")(phi))$；称 $op("pr")_T$ 满足 Hilbert–Bernays–Löb 条件，如果 $T tack.r phi$ 蕴含 $T tack.r op("Pr")_T(phi)$，且 $T$ 可证 $op("Pr")_T(phi -> psi) -> (op("Pr")_T(phi) -> op("Pr")_T(psi))$ 与 $op("Pr")_T(phi) -> op("Pr")_T(op("Pr")_T(phi))$。

#theorem[可检验证明、可表示性与不完全性][
证明树检验原始递归，故存在原始递归检验器，使 $T tack.r phi$ 当且仅当某证明树代码通过检验、结论解码为 $phi$ 且所列公理属于 $T$；于是 $T$ 可递归枚举时 $lr(\{op("code")(phi) | T tack.r phi\})$ 也可递归枚举，公理全真时 $T$ 一致。$Q$ 的公理在 $bb(N)$ 中全真；对任意 $T supset.eq Q$，若 $phi$ 是 $Delta_0$ 公式并以标准数字项代入赋值 $a$，则 $bb(N) models phi[a] arrow.r.double.long T tack.r phi[a]$，为假时 $T$ 证明其否定，每个真的 $Sigma_1$ 公式也可由 $T$ 证明。结合通用部分递归求值关系的 $Delta_0$ 迹矩阵，可递归枚举谓词在 $T$ 中有正面的 $Sigma_1$ 表示，可计算谓词有强数字 $Sigma_1$ 表示，可计算函数可功能表示。

若 $T supset.eq Q$，则对每个一元公式 $psi$ 存在闭句 $gamma$ 使 $T tack.r gamma arrow.l.r.double psi(op("code")(gamma))$；不存在一元公式定义闭句哥德尔码上的真谓词，故算术真集不可递归枚举。对任意一致且可递归枚举的 $T$，存在闭句 $gamma$ 使 $bb(N) models gamma$ 而 $not(T tack.r gamma)$；若 $T$ 可靠且 $op("pr")_T$ 定义 $T$ 的可证性，则满足 $T tack.r gamma arrow.l.r.double op("neg")op("pr")_T(op("code")(gamma))$ 的对角句为真但不可由 $T$ 证明。若 $op("pr")_T$ 满足上述条件，则由 $T tack.r op("Pr")_T(phi) -> phi$ 可推出 $T tack.r phi$。
]
#proof[
原始递归性由结构递归得到；$Q$ 的可靠性及 $Delta_0$、$Sigma_1$ 完全性由项求值、量词归纳和数字界限上的归纳得到，再结合 Kleene 正规形与 Rosser 技巧即得表示定理。对角代入给出不动点句，由此得 Tarski 不可定义性与 Gödel 不完全性；Löb 定理对“可证 $phi$ 蕴含 $phi$”实施对角化。
]

#definition[标记转移系统、互模拟与可达博弈][
设 $T_alpha subset.eq X times X$ 为以 $alpha in A$ 标记的转移关系；每个状态在每个标记下只有有限多个后继时称系统像有限。固定静默标记 $tau$，其可达关系为转移的自反传递闭包，可选的 $alpha$ 步在 $alpha=tau$ 时允许原地不动。强互模拟是对称关系，要求每步转移都有保持该关系的匹配；分支互模拟允许匹配方先作若干 $tau$ 步再作一个可选的 $alpha$ 步；弱互模拟以“若干 $tau$ 步、一个可选动作、若干 $tau$ 步”组成的弱转移匹配；按有限动作词递归插入静默步得到词饱和转移。强、分支、弱分离关系对称并对相应的归纳分离规则封闭。转向可达博弈使用不交位置集 $S$ 与 $D$，由 Spoiler、Duplicator 交替行动；有限极大对局终止于 $D$ 时 Spoiler 胜，否则 Duplicator 胜。$op("Dia")_R W$ 表示存在 $R$ 后继落入 $W$ 的状态，$op("Box")_R W$ 表示所有 $R$ 后继均落入 $W$ 的状态。
]

#theorem[互模拟的对偶性、博弈刻画与有界性][
记强、分支、弱互模拟关系为 $B_s,B_b,B_w$，分离关系为 $A_s,A_b,A_w$。它们分别是相应的最大互模拟与最小分离关系，且
$ A_s=(X times X) without B_s, quad A_b=(X times X) without B_b, quad A_w=(X times X) without B_w; $
此外 $B_s subset.eq B_b subset.eq B_w$。在 Stirling 强互模拟博弈中双方轮流作匹配转移，双方的获胜区域分别恰为强分离关系与强互模拟关系，故该博弈有互补决定性。一般可达博弈的双方获胜区域由相应算子的最小与最大不动点刻画：若交替移动关系为 $R_S subset.eq S times D$ 与 $R_D subset.eq D times S$，则
$ W_S = mu W. op("Dia")_(R_S)(op("Box")_(R_D)W), quad W_D = nu W. op("Box")_(R_S)(op("Dia")_(R_D)W). $
像有限时 Spoiler 的获胜区域是各有限深度获胜区域之并，在有限状态空间上深度统一界为 $op("card")(X times X)$；弱互模拟、弱分离及其获胜区域等同于词饱和系统上的强互模拟、强分离及相应获胜区域。
]
#proof[
最大与最小关系及其互补性由闭包算子的不动点理论和分离关系的归纳刻画得到；策略与匹配条件可相互转换，给出获胜区域与两类关系的对应；像有限情形由 König 引理分层，有限状态情形利用获胜策略不重复 Spoiler 状态；饱和化后归约为强情形。
]
