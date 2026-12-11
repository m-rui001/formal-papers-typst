== 直觉主义模态逻辑与一阶逻辑

#definition[模态公式与双关系框架][
设 $P$ 为命题变元集。公式由原子变元、$bot$、二元联结词 $and$、$or$、$arrow.r$ 以及模态词 $◇$、$□$ 归纳生成；记 $◇^n phi$、$□^n phi$ 为 $n$ 次模态迭代。模态深度在原子公式上取 $0$，二元联结词处取子式深度的最大值，模态词处加 $1$；重命名、代入等结构运算均按语法树归纳定义。

Fischer–Servi 框架由非空偏序集 $W$、单调的非空集合族 $D_w subset.eq Delta$ 以及随 $w$ 单调的 $R_w subset.eq D_w times D_w$ 组成；若恒有 $R_w = D_w times D_w$ 则称其为 $"MIPC"$ 框架。持久赋值 $V$ 给出 $V(w,p) subset.eq D_w$ 并沿世界序保持包含关系。对 $x in D_w$，强迫关系递归定义如下：原子公式按 $V$ 解释，$bot$ 永不成立，合取与析取逐项解释；其余联结词满足
$ (w,x) tack.r (phi arrow.r psi) <=> forall v, w <= v => ((v,x) tack.r phi => (v,x) tack.r psi) $
$ (w,x) tack.r ◇phi <=> exists y, R_w(x,y) and (w,y) tack.r phi $
$ (w,x) tack.r □phi <=> forall v, w <= v => forall y, R_v(x,y) => (v,y) tack.r phi. $
所有 Fischer–Servi 框架上的有效公式构成 $cal(L)_"FS"$，所有 $"MIPC"$ 框架上的有效公式构成 $cal(L)_"MIPC"$。
]

#theorem[Fischer–Servi 语义与无菱形保守性][
强迫关系沿世界序持久，只依赖未来世界上的赋值及公式中出现的变元；重命名与代入由预复合赋值和代入拉回赋值解释，$n$ 次模态迭代恰对应 $R_w$ 的 $n$ 次复合。每个 Fischer–Servi 框架均验证
$ □(phi arrow.r psi) arrow.r (□phi arrow.r □psi), quad □(phi arrow.r psi) arrow.r (◇phi arrow.r ◇psi), $
$ ◇(phi arrow.r psi) arrow.r (□phi arrow.r ◇psi), quad (◇phi arrow.r □psi) arrow.r □(phi arrow.r psi), $
每个 $"MIPC"$ 框架还验证 $◇top$、$□phi arrow.r phi$、$phi arrow.r ◇phi$、$◇phi arrow.r □◇phi$ 与 $◇□phi arrow.r □phi$；严格包含 $cal(L)_"FS" subset cal(L)_"MIPC"$ 由 $◇top$ 见证，排中律 $p or not p$ 在 $"MIPC"$ 中失效。

构造性模态演算 $"CK"$ 以直觉主义命题公理、$□$ 的分配公理和 $◇$ 的单调性公理为基础，其无菱形对应物记为 $"CK"_square$。擦除映射 $E$ 把每个形如 $◇chi$ 的子公式整体替换为 $bot$，是典范嵌入 $I$ 的左逆，并把无附加公理的 $"CK"$ 证明翻译为 $"CK"_square$ 证明，因而 $"CK"$ 在无菱形片段上保守；保守性等价于其无菱形片段与 $"CK"_square$ 重合。若 $Gamma$ 与 $Delta$ 不可成对导出，则存在包含 $Gamma$ 且与 $Delta$ 不交的素理论。
]

#proof[持久性、赋值依赖性及代入规律由对公式结构的归纳得到，模态迭代的刻画由关系复合归纳得到，各项公理的有效性直接展开强迫条件即可。嵌入、擦除及证明翻译均对语法或推导作结构归纳；片段判据利用演绎—分离定理和证明的有限性；素理论扩张则把有限析取目标纳入 Lindenbaum 构造。]

设 $L$ 为一阶语言，$alpha$ 为自由变元集。具有 $n$ 个束缚变元槽的有界公式由 $bot$、关系原子、二元联结词及量词生成，束缚变元采用 de Bruijn 指标；$n=0$ 时称为公式，自由变元集为空时称为句子。结构运算包括重命名、束缚层提升、代入，以及最外层束缚变元的打开与自由变元的抽象；打开后抽象在新鲜变元条件下恢复原式，抽象后打开则恢复原式。对公理集 $cal(A)$，直觉主义一阶 Hilbert 可导性在每个束缚层上定义，满足切割、单调性、有限性、闭公式演绎定理以及全称闭包与原公式可导性等价。定义
$ D(phi,psi) := (phi arrow.r psi) or (psi arrow.r phi), $
$ C(phi,psi) := (forall x, phi or psi(x)) arrow.r (phi or forall x, psi(x)), $
$ N(phi) := not(not phi) arrow.r phi, $
其中不依赖 $x$ 的公式在进入量词时作必要的束缚层提升；对所有量词深度取全称闭包，分别得到线性、常量域与双重否定消去模式。记纯直觉主义演算、线性扩张、线性加常量域扩张及经典扩张为 $"INT"$、$"INT"+"LIN"$、$"INT"+"LIN"+"CD"$ 与 $"INT"+"DNE"$。

#definition[一阶 Kripke 模型][
一阶 Kripke 载体由预序集 $W$、各世界上的非空域 $D_w$、一阶结构 $M_w$ 以及对每个 $w <= u$ 给出的转移映射 $T_(w,u) : D_w -> D_u$ 组成；扩张域模型要求这些映射关于恒等与复合函子化并保持解释，常量域模型还要求每个转移映射满射。强迫关系在 $bot$ 上为假，在关系原子处按 $M_w$ 解释，合取与析取逐项定义；蕴涵要求对所有未来世界成立，并将赋值沿转移映射推送；全称量词量化未来世界域中的所有元素，存在量词量化当前世界域中的元素。公式在模型中全局有效，是指它对所有世界及所有赋值均成立。
]

#theorem[一阶 Kripke 可靠性与分离][
强迫关系具有持久性，并与束缚层提升、重命名、代入、打开和抽象交换。Hilbert 可导性对所有扩张域模型可靠；线性模式在向上线性的框架上有效，常量域模式在常量域模型中有效，因此 $"INT"+"LIN"$ 对向上线性模型可靠，$"INT"+"LIN"+"CD"$ 对向上线性的常量域模型可靠，而 $"INT"+"DNE"$ 对对称框架可靠。取仅含零元关系 $p$ 与一元关系 $Q$ 的最小语言，两世界线性扩张域模型反驳常量域公式，叉形常量域模型反驳线性公式，两世界线性常量域模型反驳双重否定消去。由此得到严格链
$ "INT" subset "INT"+"LIN" subset "INT"+"LIN"+"CD" subset "INT"+"DNE", $
且常量域公理不能推出线性原则。
]

#proof[持久性及代入规律由对项和公式的结构归纳得到，可靠性再对 Hilbert 推导归纳；各模式的有效性分别由向上线性、常量域和对称性直接验证。三个反例模型使相应模式失效，而对应扩张中又可导出该模式，故得到严格分离。]
