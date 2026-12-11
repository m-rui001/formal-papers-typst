== 关键多项式与 Kohnert 定理

设 $n$ 为正整数。弱合成是指映射 $alpha : {0, dots, n-1} -> bb(N)$，其对应的单项式记作 $x^alpha = product_i x_i^(alpha_i)$。若对每个 $k$ 都有 $sum_(i <= k) beta_i <= sum_(i <= k) alpha_i$，则称 $alpha$ 支配 $beta$；这是一个偏序，并蕴含两者总和之间的相应不等式。当 $i < j$ 而 $alpha_i < alpha_j$ 时，交换这两项使支配序严格上升，并使逆序数减少；由有限次这样的交换得到的合成称为 $alpha$ 的左交换，其全体记作 $"lswap"(alpha)$。删去 $alpha$ 的零项并保持原有顺序所得的序列称为它的平坦化；左交换中平坦化相同而支配最小的成员称为拟左交换，$alpha$ 本身总是其中之一。

#definition[Kohnert 图与 Kohnert 多项式][
弱合成 $alpha$ 的天际线图是格点集合 $D(alpha) = lr(\{ (r, c) | c < alpha_r \})$，行自下而上编号。一次 Kohnert 移动把某行最右的一个格点沿所在列下落到其下方最靠上的空格；由 $D(alpha)$ 经有限次 Kohnert 移动得到的图称为 $alpha$ 的 Kohnert 图，其全体记作 $"KD"(alpha)$。设 $R$ 为交换半环，Kohnert 多项式定义为 $cal(K)_alpha = sum_(D in "KD"(alpha)) x^(op("wt")(D))$，其中 $op("wt")(D)$ 记录 $D$ 在各行的格点数。
]

#lemma[等压 Demazure 算子][
设 $R$ 为交换环，$0 <= r < n-1$。等压 Demazure 算子 $pi_r$ 由 $pi_r(f) = partial_r (x_r f)$ 给出，它是 $R$-线性的，并满足 $(x_r - x_(r+1)) pi_r(f) = x_r f - x_(r+1) s_r(f)$，其中 $s_r$ 交换 $x_r$ 与 $x_(r+1)$。算子 $pi_r$ 幂等，其像中的多项式关于 $x_r$ 与 $x_(r+1)$ 对称；相隔至少两位的算子可交换，相邻的算子满足辫关系 $pi_r pi_s pi_r = pi_s pi_r pi_s$。
]

#theorem[关键多项式][
对每个弱合成 $alpha$ 定义 $kappa_alpha$：若 $alpha$ 弱递减，则 $kappa_alpha = x^alpha$；否则取任一相邻上升 $alpha_r < alpha_(r+1)$，令 $kappa_alpha = pi_r(kappa_(s_r alpha))$。该定义与上升的选取无关，并且是满足上述两条性质的唯一族。若 $alpha_r <= alpha_(r+1)$，则 $pi_r$ 固定 $kappa_alpha$；若 $alpha_(r+1) < alpha_r$，则 $pi_r(kappa_alpha) = kappa_(s_r alpha)$。
]

#proof[幂等性与辫关系保证递推的结果与所选上升无关；唯一性由对逆序数的归纳得到。关键多项式与系数环的任意环同态相容，因而总可由整数环上的情形经基变换得到。]

#theorem[Kohnert 定理][
设 $R$ 为交换环。对任意弱合成 $alpha$，关键多项式等于 Kohnert 多项式，即 $kappa_alpha = cal(K)_alpha$。
]

#proof[在相邻两行上对列作括号配对：只被上面一行占据的列视为开括号，只被下面一行占据的列视为闭括号，由此得到互为逆的升、降算子，并把图分解成弦。Kohnert 图集在升算子下封闭，弦头仍是 Kohnert 图；$pi_r$ 作用于弦头的单项式时恰给出整条弦上各图的单项式之和，故 Kohnert 多项式满足与关键多项式相同的上升递推，而两者在弱递减的合成上都是单项式 $x^alpha$。]

#corollary[系数与无重性][
$kappa_alpha$ 中 $x^beta$ 的系数等于行权为 $beta$ 的 Kohnert 图的个数。在特征零的交换环上，$kappa_alpha$ 无重当且仅当行权在 $"KD"(alpha)$ 上单射。把 $alpha$ 的每一项同时增加 $k$，关键多项式乘以 $product_i x_i^k$，且无重性保持不变。
]

#example[合成 $(0, 1, 2)$][
在 $bb(Z)[x_0, x_1, x_2]$ 中，
$ kappa_((0,1,2)) = x_0^2 x_1 + x_0 x_1^2 + x_0^2 x_2 + 2 x_0 x_1 x_2 + x_1^2 x_2 + x_0 x_2^2 + x_1 x_2^2 $
其中 $x_0 x_1 x_2$ 的系数为 $2$，故该多项式并非无重；模 $2$ 约化后这一系数消失，多项式变为无重，说明特征零的条件不可去除。
]

Kohnert 定理的组合机制还给出若干等价的表述。天际线图的填充若满足 Assaf–Searles 的四条公理则称为拟键 tableaux，其按权求和得到拟键多项式；该多项式的支集中的每个指数都支配形状，总次数等于形状的格子数。Kohnert 图与 Kohnert tableaux 之间由自右向左、自下而上的贪心标号给出双射，其逆映射把每个格点下移到其标号所在的行。贪心匹配在 Gale 后缀计数条件下进行，逐层的线长算子把 Kohnert 型的下落保持为左交换，因而把 Kohnert 图送入 $alpha$ 的左交换。允许留下幽灵格的图对给出带权 $beta$ 的 $K$-Kohnert 生成多项式，取 $beta = 0$ 时回到 Kohnert 多项式；另一方向上，Willis 的左键列运算与贪心匹配一致，由此得到关键多项式与 Lascoux 多项式的 tableau 生成公式。
