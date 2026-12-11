== 自由多项式模的 Gröbner 理论与 Pommaret 基

设 $R$ 为交换环，$sigma$ 与 $iota$ 分别是变量和自由基的指标集，记
$ F=plus.big_(u in iota) R[X_sigma]e_u $。每个元素具有有限模支集；对 $p=(alpha,u)$，相应模单项式为 $X^alpha e_u$。模单项式序由到线性序集的双射 $mu$ 给出，并满足
$ mu(alpha,u)<=mu(alpha+gamma,u) $
以及
$ mu(alpha,u)<=mu(beta,v) => mu(alpha+gamma,u)<=mu(beta+gamma,v) $。
由通常的单项式序和基指标次序可构造位置优先与项优先两种典范模序。非零向量的次数是其支集上序值的上确界，由此定义首单项式、首项系数和首项；零向量取约定值。若 $f,g$ 的首项位置相同，以首项指数的逐坐标最大值 $gamma$ 消去首项，得到
$ op("S")(f,g)=b X^(gamma-alpha)f-a X^(gamma-beta)g $，
其中 $a,b$ 为相应首项系数；位置不同则取零。此时
$ op("deg")_mu(op("S")(f,g))<mu(gamma,u) $。

#definition[模余式与模 Gröbner 基][模单项式 $X^alpha e_u$ 整除 $X^beta e_v$，是指 $u=v$ 且 $beta-alpha$ 的各坐标均非负。称 $r$ 是 $f$ 关于除数集 $B$ 的余式，若 $f-r$ 属于 $B$ 生成的子模，且 $r$ 的每个模单项式均不被任何 $b in B$ 的首单项式整除。称 $G$ 是子模 $M$ 的模 Gröbner 基，若 $G subset M$ 且
$ op("span")_R(op("LT")_mu(M))=op("span")_R(op("LT")_mu(G)) $。]

#theorem[模除法与 Buchberger 判据][设 $mu$ 为良基模单项式序，除数集有限且其首项系数均为单位。则模除法算法终止并给出余式。若 $G$ 是 $M$ 的模 Gröbner 基，则每个非零 $h in M$ 的首单项式被某个 $g in G$ 的首单项式整除；任意两向量的余式相同，当且仅当其差属于 $M$，特别地，余式为零当且仅当原向量属于 $M$。此外，$G$ 是其所生成子模的模 Gröbner 基，当且仅当由 $G$ 中元素两两形成的所有模 S-向量关于 $G$ 的余式均为零。]

#proof[每次用适当的倍数消去一个首项都会严格降低次数，良基性保证过程终止。对 Gröbner 基，首项子模的相等性给出上述整除性质，从而得到成员判别和余式唯一性。S-向量属于生成子模，故必要性成立；充分性则由对最小次数的反例作约化，并以其 S-向量消去剩余首项得到。]

以下单项式理想部分允许系数取自交换半环。固定变量 $X_0,dots,X_(n-1)$，升序分次反字典序先比较总次数；次数相同时，在最小相异指标处指数较小者较大，因而
$ X_0<X_1<dots<X_(n-1) $。
对非零指数 $alpha$，令 $op("cls")(alpha)$ 为其支集中的最小指标。对单项式理想 $I$，记
$ U(I)=lr(\{alpha | X^alpha in I\}) $。
称 $I$ 准稳定，若对每个非零 $alpha in U(I)$ 及 $i>op("cls")(alpha)$，存在 $s in bb(N)$ 使
$ X^(alpha-e_(op("cls")(alpha))+s e_i) in I $。
若在 $i<j$ 且 $alpha_i>0$ 时总有 $alpha-e_i+e_j in U(I)$，则称 $I$ 强稳定；强稳定单项式理想必为准稳定理想。

#definition[Pommaret 除法与 Pommaret 基][称 $alpha$ Pommaret 整除 $beta$，若
$ beta=alpha+gamma, quad op("supp")(gamma) subset.eq lr(\{0,dots,op("cls")(alpha)\}) $；
等价地，$alpha<=beta$，且二者在所有大于 $op("cls")(alpha)$ 的指标处相等。有限集 $H$ 称为指数集 $U$ 的单项式 Pommaret 基，若 $H subset U$，且每个 $beta in U$ 恰有一个来自 $H$ 的 Pommaret 约数。对多项式理想 $I$ 和单项式序 $m$，有限集 $H$ 称为 $I$ 的 Pommaret 基，若每个 $h in H$ 均非零且属于 $I$，其首项指数互不相同，并且这些指数构成 $I$ 的首项理想的单项式 Pommaret 基。]

#theorem[Pommaret 基的判据、存在性与维数][设 $I$ 为真单项式理想。Seiler 判据断言：$I$ 准稳定，当且仅当 $U(I)$ 具有有限单项式 Pommaret 基；这样的基若存在则唯一，并且 $alpha in H$ 当且仅当 $alpha in U(I)$、$alpha!=0$ 且
$ alpha-e_(op("cls")(alpha)) in.not U(I) $。
在域 $K$ 上，每个多项式 Pommaret 基都是 Gröbner 基；若齐次理想 $I$ 的首项理想准稳定，则 $I$ 具有齐次 Pommaret 基。若单项式 Pommaret 基 $H$ 含 $alpha$ 且 $op("cls")(alpha)<j$，则存在 $beta in H$ 使 $op("cls")(beta)=j$。最后，令 $D$ 为最小指标，使每个 $j>=D$ 均有 $a_j e_j in H$；则 $K[X_0,dots,X_(n-1)]/I$ 的 Krull 维数为 $D$。]

#proof[准稳定性保证 Pommaret 约化所需的指数替换留在 $U(I)$ 中，结合指数集的有限生成性质得到有限代表元；上述候选指数的刻画随即给出唯一性。齐次情形通过逐次提升首项并作 Pommaret 约化得到基，而首项指数的整除性质说明所得基也是 Gröbner 基。向上类性质与纯幂指数分别控制各类变量的出现范围，由此可读出商环中素理想链的最大长度。]
