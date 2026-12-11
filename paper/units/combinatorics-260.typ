== Edelman–Greene 插入与超 Robinson–Schensted 对应

设字母表为自然数集。严格递增 tableau 是由非空严格递增行自上而下排成的表，并且每个数严格小于其正下方的数；这样的表同时是半标准 tableau。Edelman–Greene 行碰撞把数 $x$ 插入严格递增行 $r$：若 $r$ 中没有大于 $x$ 的数，就把 $x$ 添到行尾；否则设 $y$ 是 $r$ 中第一个大于 $x$ 的数，当 $y = x + 1$ 且 $x in r$ 时，以 $x + 1$ 替换 $x$ 而行不变，其余情形以 $x$ 替换 $y$ 并把 $y$ 挤出。逆向碰撞取 $r$ 中最右的小于 $y$ 的数 $x$，当 $y = x + 1$ 且 $y in r$ 时取出 $x$ 而行不变，否则以 $y$ 替换 $x$ 并挤出 $x$。两者在严格递增行上互为逆过程，并保持行的严格递增性。

#lemma[单行 Coxeter 不变性][
设 $r$ 是严格递增行，把 $x$ 碰撞入 $r$ 时挤出 $y$ 并得到新行 $r'$。若 $r$ 后接 $x$ 是既约字，则 $y$ 后接 $r'$ 与 $r$ 后接 $x$ 表示同一置换。
]
#proof[
碰撞规则正是相邻换位在字上的重写，每一步都不改变字的置换乘积；既约性保证被挤出的字母不会在行内重复出现。
]

把碰撞逐行递归便得到 Edelman–Greene 行插入：把 $x$ 碰撞入首行，若有字母被挤出则插入下一行，如此继续，并记下新增格所在的行。插入保持严格递增 tableau 的结构，形状只在被记录的那一行加长一个格子。逆向插入从第 $k$ 行行尾取走一个字母并向上递推，在行长严格变短的角点处与正向插入互为逆过程。$n$ 阶 Edelman–Greene tableau 是字母取自 $0$ 到 $n - 2$ 的严格递增 tableau；其行读字自下而上逐行读出，按相邻换位相乘给出 $S_n$ 中的一个置换。对字逐字母插入，同时得到插入表与记录各行指标的格路字。

#theorem[Edelman–Greene 对应][
对任意 $sigma in S_n$，$sigma$ 的既约字与对偶 $(P, Q)$ 一一对应，其中 $P$ 是置换乘积为 $sigma$ 的 $n$ 阶 Edelman–Greene tableau，$Q$ 是与 $P$ 同形状的标准 Young tableau。特别地，$sigma$ 的既约字个数等于所有这样的 $P$ 的形状的标准 Young tableau 个数之和。
]
#proof[
插入把既约字映为这样的对偶；逆向插入在形状的外角处逐格还原字母，故每个对偶恰来自一个既约字。插入又保持行的严格递增性与字乘积，因此记录字正是该形状的格路字。
]

#definition[逆序图与 vexillary 置换][
置换 $sigma$ 的左逆序码 $r_i(sigma)$ 是满足 $j < i$ 且 $sigma(j) > sigma(i)$ 的指标 $j$ 的个数。把左逆序码按弱递减重排得到左逆序图 $lambda(sigma)$，把右逆序码同样重排得到右逆序图 $mu(sigma)$。不含模式 $2143$ 的置换称为 vexillary 置换。
]

Lascoux–Schützenberger 判别：$lambda(sigma)$ 等于 $mu(sigma)$ 的转置，当且仅当 $sigma$ 避开 $2143$；避开 $132$ 的置换（称为 dominant 置换）都是 vexillary 的。

#theorem[vexillary 唯一性与既约字计数][
设 $sigma$ 为 vexillary 置换。则置换乘积为 $sigma$ 的 Edelman–Greene tableau 唯一，其形状为 $lambda(sigma)$，其首行由右逆序码取正值的那些位置组成；因而 $sigma$ 的既约字个数等于形状 $lambda(sigma)$ 的标准 Young tableau 个数，亦即 $abs(lambda(sigma))!$ 除以 $lambda(sigma)$ 的钩长积。
]
#proof[
逐行剥离：首行被右逆序码取正值的位置唯一确定，剥离后对剩余的 vexillary 置换归纳，即得唯一性与形状。计数则由 Edelman–Greene 对应给出。
]

对 dominant 置换，上述唯一 tableau 的第 $(i, j)$ 格中的数恰为 $i + j$。模式 $2143$ 本身不满足 $lambda(sigma) = mu(sigma)^t$，并有两个不同的 Edelman–Greene tableau。

#definition[带符号字母表与超杨表][
设 $alpha$ 为全序集，$epsilon : alpha -> bb(Z)/2bb(Z)$ 为奇偶映射。行容许关系指 $x < y$，或 $x = y$ 且 $epsilon(x) = 0$；列容许关系指 $x < y$，或 $x = y$ 且 $epsilon(x) = 1$。超杨表由自上而下的非空行组成，每行满足行容许关系，相邻两行中上行不短于下行，且在每个公共列上满足列容许关系；各行长度给出它的形状。
]

翻转奇偶互换行、列规则，因此转置给出超杨表之间的对合；纯偶的情形即通常的半标准 Young tableau；字母表取前 $m + n$ 个自然数并配以标准 $(m | n)$ 钩奇偶时，即得超 Young tableau。超行碰撞把 $x$ 插入一行时，以 $x$ 替换该行中最左的满足列容许关系的字母 $y$ 并把 $y$ 挤出；逆向碰撞由对偶字母表上的正向碰撞给出。逐行递归即得超行插入，它保持超杨表。

#lemma[超行碰撞引理][
依次插入 $x$ 与 $y$：$y$ 的新格不在 $x$ 的新格之下，且严格位于其右侧，当且仅当 $x$ 与 $y$ 满足行容许关系。
]

逆向超插入从第 $k$ 行行尾取走字母并向上递推，由此得到超杨表连同一个字母，与带标记外角的超杨表之间的双射。

#theorem[超 Robinson–Schensted 对应][
在带符号字母表上，字与同形状的对偶 $(T, Q)$ 一一对应，其中 $T$ 是超杨表，$Q$ 是标准 Young tableau；限制到长度 $k$ 的字时，形状遍历 $k$ 的分拆。
]
#proof[
逐字母插入给出映射并保持内容，记录的格路字决定 $Q$；逆向插入在外角处还原字母，故为双射。
]

把字按带符号的字典序标准化后，插入表与记录字均不变；把一个超杨表按列读出的字重新插入即还原该表。斜超杨表及其拼接、列读字与内容的理论平行成立。
