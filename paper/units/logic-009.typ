== 一阶条件逻辑与 σ-模态代数

#definition[条件公式、选择语义与演算 CQ][
设个体变量为 $bb(N)$，每个元数 $n$ 配有可数多个谓词符号 $P_n^i$。公式由原子公式以及否定、实质蕴含、条件联结词和全称量词归纳生成，真、假、析取、合取、双条件与存在量词按通常方式定义，并令
$ □phi := (not phi) > ⊥, quad ◇phi := not(phi > ⊥). $
记 $phi[x:=y]$ 为以 $y$ 同时替换 $x$ 的全部自由出现；称 $y$ 对 $x$ 在 $phi$ 中自由，是指 $x$ 的自由出现均不落在 $forall y$ 的作用域内。

选择框架由世界集 $W$、个体域 $D$、每个世界的局部论域 $D_w subset.eq D$ 以及选择函数 $f(A,w)$ 组成，选择结构再给出解释 $I_n^i(w) subset.eq D^n$。其余联结词按通常的 Tarski 递归解释，关键情形为
$ M,w,g tack.r phi > psi <=> f([phi]^g_M,w) subset.eq [psi]^g_M, $
$ M,w,g tack.r forall x phi <=> forall a in D_w, M,w,g_x^a tack.r phi. $
Stalnaker 框架满足成功性、弱居中性、极限假设、均匀性和唯一性，去掉极限假设所得的类称为弱 Stalnaker 框架。若公式在所有基于框架 $F$ 的选择结构、世界和赋值下均成立，记为 $F tack.r phi$；框架类 $cal(C)$ 的逻辑为
$ op("Log")(cal(C))=lr(\{phi | forall F in cal(C), F tack.r phi\}). $

演算 $"CQ"$ 的经典命题部分由
$phi -> (psi -> phi)$、
$(phi -> (psi -> chi)) -> ((phi -> psi) -> (phi -> chi))$、
$(not phi -> not psi) -> (psi -> phi)$
组成；量词部分由
$(forall x(phi -> psi)) -> ((forall x phi) -> (forall x psi))$、
$phi -> forall x phi$、
$forall y((forall x phi) -> phi[x:=y])$、
$(forall x forall y phi) -> (forall y forall x phi)$
组成，其中第三组要求 $x$ 不自由出现于 $phi$，第四组要求 $y$ 对 $x$ 在 $phi$ 中自由；条件部分为
$(phi > (psi -> chi)) -> ((phi > psi) -> (phi > chi))$、
$phi > phi$、
$(phi > psi) -> (phi -> psi)$、
$(phi and psi) -> (phi > psi)$、
$(phi > psi) or (phi > not psi)$、
$((phi > psi) and (psi > phi)) -> ((phi > chi) -> (psi > chi))$、
$((not phi) > phi) -> (psi > phi)$。
推导规则为肯定前件、全称概括、必然化、右条件单调性以及前件等价替换，所得定理集记为 $op("Thm")("CQ")$。

利用 Cantor 配对和构造子标签可定义公式的单射编码 $c(phi)$，其解码、语法运算与自由性判定均为原始递归的，且严格子公式的码小于母公式的码。因此对公式集 $L$，$L$ 递归可枚举当且仅当
$ C_L=lr(\{c(phi) | phi in L\}) $
作为自然数谓词递归可枚举。
]

#theorem[CQ 的框架对应、可枚举性与不完全性归约][
选择框架验证 $"CQ"$ 的全部定理，当且仅当它是弱 Stalnaker 框架：其中 $phi > phi$ 恰好对应成功性，$(phi > psi) -> (phi -> psi)$ 恰好对应弱居中性，双向条件化模式对应均匀性，条件排中律模式对应唯一性。此外公理识别和推导检验均为原始递归过程，故 $"CQ"$ 的定理码集递归可枚举。

设 $L$ 是递归可枚举的公式集，其有效框架恰为弱 Stalnaker 框架。若弱 Stalnaker 框架类的逻辑不是递归可枚举的，则 $L$ 框架不完全。
]
#proof[
将各条件公理在选择语义下展开即得相应的框架条件，量词公理由包含式局部论域保证，五个推导规则保持框架有效性，从而得到可靠性与精确的框架刻画；原始递归的证明检验器给出定理码的递归枚举。若 $L$ 是某个框架类 $cal(C)$ 的逻辑，则 $cal(C)$ 包含于弱 Stalnaker 框架类且两类框架给出同一逻辑，这会使后者的逻辑递归可枚举。
]

#definition[σ-模态代数、模态 σ-域与模态空间][
σ-模态代数是 σ-Boolean 代数上的正规模态代数，其可能算子对可数并分配：
$ ◇ op("sup")_(n in bb(N)) b_n = op("sup")_(n in bb(N)) ◇ b_n, $
于是必然算子对可数交分配。可测 σ-模态代数还满足无限降链条件：若
$ op("inf")_(n in bb(N)) ◇ op("inf")_(k <= n) b_k != ⊥, $
则 $op("inf")_(n in bb(N)) b_n != ⊥$。模态 σ-理想是封闭于 $◇$ 的 σ-理想；由
$ (◇a) Delta (◇b) <= ◇(a Delta b) $
可知按对称差模去这样的理想所得的商仍是 σ-模态代数。

在 Kripke 框架 $(W,R)$ 上令 $◇_R A = lr(\{w in W | exists v in A, R(w,v)\})$，并以对偶方式定义 $□_R$。模态 σ-域是对 $◇_R$ 封闭的集合 σ-代数，其集合运算给出复 σ-模态代数。模态空间是带有点闭可达关系的 Stone 空间，且 $◇_R$ 把闭开集映为闭开集；σ-模态空间进一步要求
$ ◇_R (overline(union.big_(n in bb(N)) a_n)) = overline(◇_R (union.big_(n in bb(N)) a_n)) $
对闭开集的可数族成立，可测 σ-模态空间还要求 $◇_R$ 把 Baire 零集映为 Baire 零集。
]

#theorem[受限 Jónsson–Tarski 对偶与模态 Loomis–Sikorski 表示][
任意模态代数的超滤子谱，配备通常的超滤子可达关系后，是模态空间。σ-模态代数的对偶空间是 σ-模态空间，反之亦然；可测 σ-模态代数与可测 σ-模态空间之间也有相同的对应。在可测 σ-模态空间中，模态 Baire 零集构成由闭开集生成的模态 Baire σ-域的模态 σ-理想，每个模态 Baire 集模去该理想后等价于唯一的闭开集，所得商 σ-模态代数同构于由闭开集及可达关系组成的复 σ-模态代数。
]
#proof[
一般情形由布尔代数的 Stone 表示及超滤子关系给出。σ-可数分配性在对偶中转化为可数并的闭包与可达算子之间的等式，可测性则对应于 Baire 零集理想对可达算子封闭；闭开代表的存在性来自紧 Hausdorff 分离性质，唯一性来自闭开集在零集理想中的交为空。
]
