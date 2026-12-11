== 两行 Specht 模：标准基、Specht 级数与合成因子

设 $R$ 为交换环，$m$ 为正整数，$Sigma_m$ 为 $m$ 个字母上的对称群。对 $2 i <= m$，两行分拆 $(m - i, i)$ 的 Young 图恰有 $m$ 个格子，第一行与第二行分别长 $m - i$ 与 $i$，前 $i$ 列的列长为 $2$，其后各列的列长为 $1$。形状为 $(m - i, i)$ 的 tabloid 由第二行的 $i$ 个字母决定，因此与 $m$ 个字母集合中的 $i$ 元子集一一对应，而且这个对应与 $Sigma_m$ 的作用相容。

#definition[两行 Young 置换模与前缀多表子][
设 $2 i <= m$。以 $M^{(m - i, i)}$ 记 $R$ 上由形状 $(m - i, i)$ 的 tabloid 张成的置换模。则 $M^{(m - i, i)}$ 与 $R$ 上 $i$ 元子集构成的置换表示自然同构，故当 $R$ 非平凡时 $op("dim")_R M^{(m - i, i)} = binom(m, i)$。对形状为 $mu$ 的 tableau $t$ 与 $j in bb(N)$，令 $C_t^j$ 为保持 $t$ 的前 $j$ 列各列、且固定其余字母的置换所成的子群，并置 $b_t^j = sum_(q in C_t^j) op("sgn")(q) q$。称 $e_t^j = b_t^j dot t$ 为 $j$-多表子，以 $S^{(mu, j)}$ 记 $M^mu$ 中由全体 $j$-多表子张成的子表示。当 $mu$ 只有两行时，$b_t^(j + 1) = (1 - (t(0, j) t(1, j))) b_t^j$，因而 $b_t^j$ 是这些两两交换的因子的乘积。
]

两行形状的特殊之处在于其 Garnir 关系只涉及三个元素，因而可以在任意交换环上直接验证，无需除法。

#theorem[两行情形的标准基][
设 $mu$ 为两行 Young 图，$R$ 为任意交换环。形状为 $mu$ 的标准多表子在 $R$ 上线性无关，并且每个多表子都是标准多表子的 $R$-线性组合。因此标准多表子构成 Specht 子表示 $S^mu$ 的一组 $R$-基。形状 $(m - j, j)$ 的标准 Young 表的个数为
$ f^{(m - j, j)} = binom(m, j) - binom(m, j - 1) quad (j = 0 "时第二项取" 0) $
特别地，对任意域 $F$，$op("dim")_F S^{(m - j, j)} = f^{(m - j, j)}$。
]

#proof[
关键步骤是三元素 Garnir 关系：若 $a$ 与 $b$ 同列而 $c$ 在另一列，则 $e_t$ 等于把 $a$、$b$ 分别与 $c$ 交换所得的两个多表子之差。反复用这一关系作直化，即可把任意多表子化为标准多表子的线性组合；线性无关性则由对形状的行归纳得到。
]

对 $j <= k$，有下降包含映射 $psi_(k, j) : M^{(m - k, k)} -> M^{(m - j, j)}$，它把一个 $k$ 元子集对应的 tabloid 送到其所有 $j$ 元子集对应的 tabloid 之和；方向相反的上升包含映射 $psi_(j, k)^(arrow.t)$ 同样由对子集求和给出。把一个 $(m - k, k)$-tableau 截断到前 $j$ 列，即得一个 $(m - j, j)$-tableau，且每个 $(m - j, j)$-tableau 都如此产生。

#theorem[两行置换模的 Specht 级数][
设 $F$ 为域，$j < k$ 且 $2 k <= m$。在 $M^{(m - k, k)}$ 中有滤链
$ M^{(m - k, k)} = S^{(m - k, 0)} supset.eq S^{(m - k, 1)} supset.eq dots.c supset.eq S^{(m - k, k)} $
其中末项即 Specht 模 $S^{(m - k, k)}$。映射 $psi_(k, j)$ 把 $j$-多表子送到截断所得的完整多表子，并把 $(j + 1)$-多表子送到零；因此它把 $S^{(m - k, j)}$ 满射地映到 $S^{(m - j, j)}$，其核与 $S^{(m - k, j)}$ 的交恰为 $S^{(m - k, j + 1)}$。于是 $psi_(k, j)$ 诱导同构 $S^{(m - k, j) / S^{(m - k, j + 1)} tilde.equiv S^{(m - j, j)}$，从而上述滤链是 Specht 级数，并且
$ op("dim")_F S^{(m - k, j)} = sum_(r = j)^k (binom(m, r) - binom(m, r - 1)) $
]

#remark[伴随性与正交补][
在 tabloid 的双线性形式下，$psi_(k, j)$ 与 $psi_(j, k)^(arrow.t)$ 互为伴随。利用这一点可以显式写出 $(S^{(m - 2, 2)})^perp$（区分 $2$ 在 $F$ 中为零与不为零两种情形），并由此刻画 $S^{(m - 2, 2)}$ 在包含映射之下的核。
]

令 $bold(1)$ 为所有 tabloid 之和，它张成 $M^{(m - k, k)}$ 中的一维不变子表示 $chevron.l bold(1) chevron.r$。对最小的非平凡形状，这一向量已足以完全决定子模结构。

#theorem[置换模 $M^{(m - 1, 1)}$ 的子模结构][
设 $F$ 为域，$m >= 3$。则 $bold(1) in S^{(m - 1, 1)}$ 当且仅当 $m$ 在 $F$ 中为零；并且每个子表示或包含于 $chevron.l bold(1) chevron.r$，或包含 $S^{(m - 1, 1)}$。若 $m$ 在 $F$ 中非零，则 $S^{(m - 1, 1)}$ 不可约，且 $M^{(m - 1, 1)}$ 是 $chevron.l bold(1) chevron.r$ 与 $S^{(m - 1, 1)}$ 的直和。若 $m$ 在 $F$ 中为零，则 $M^{(m - 1, 1)}$ 是单链的，其唯一的合成列为
$ 0 < chevron.l bold(1) chevron.r < S^{(m - 1, 1)} < M^{(m - 1, 1)} $
且 $D^{(m - 1, 1)} = S^{(m - 1, 1)} / chevron.l bold(1) chevron.r$ 不可约，维数为 $m - 2$。
]

#theorem[James 子模定理与两行单首][
设 $F$ 为域，$2 i < m$。由 James 子模定理，两行 Specht 模 $S^{(m - i, i)}$ 的根为 $S^{(m - i, i)} inter (S^{(m - i, i)})^perp$，因而 $S^{(m - i, i)}$ 有唯一单首 $D^{(m - i, i)}$。这些单模两两不同构，并且 $D^{(m)} tilde.equiv S^{(m)}$。两行情形下各 Specht 模的 Jordan–Hölder 重数由 James 的定理给出；对 $i <= 2$，$S^{(m - 2, 2)}$ 的根可显式确定（同样区分 $2$ 在 $F$ 中为零与不为零），其合成因子也随之明确。
]
