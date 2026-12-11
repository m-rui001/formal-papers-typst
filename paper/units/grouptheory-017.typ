== 群分解、Zappa–Szép 积与非交换外幂

设 $G$ 为群，$A,B$ 为其子群。若逐元素乘积 $A B$ 覆盖 $G$，称 $A,B$ 构成 $G$ 的全局分解；若 $A,B subset.eq S$ 且 $S=A B$，则称它们是 $S$ 的局部分解。分解有多种等价刻画：乘积覆盖、关于两因子对称、典范映射 $A/(A inter B) -> G/B$ 为满射或双射、以及 $A$ 在 $G/B$ 上的传递作用。分解并不要求两因子相交平凡：$bb(Z)=2bb(Z)+3bb(Z)$ 而交为 $6bb(Z)$；八阶二面体群中旋转子群与反射生成的 Klein 四元群给出非交换分解，$S_3$ 中两个由换位生成的二元子群则不可交换。

#definition[匹配对与 Zappa–Szép 积][
设 $H,K$ 为群。匹配对由一个左作用 $k triangle.r h$ 与一个右作用 $k triangle.l h$ 组成，二者满足互相相容的 Zappa–Szép 条件。沿匹配对可在 $H times K$ 上定义群结构，乘法为
$ (h_1,k_1)(h_2,k_2)=(h_1(k_1 triangle.r h_2),(k_1 triangle.l h_2)k_2), $
称为外部 Zappa–Szép 积。两个嵌入 $h mapsto (h,1)$ 与 $k mapsto (1,k)$ 的像互为精确补；左因子的像正规当且仅当右作用平凡，两个像都正规当且仅当匹配对平凡。由同态 $K -> "Aut"(H)$ 诱导的匹配对给出半直积，平凡匹配对给出直积；反之，$G$ 中互补的子群 $H,K$ 诱导匹配对，其 Zappa–Szép 积典范同构于 $G$。自 Zappa–Szép 积出发的同态由它与两个嵌入的复合唯一确定，并与满足交叉交换律
$ f_2(k) f_1(h)=f_1(k triangle.r h) f_2(k triangle.l h) $
的同态对 $(f_1,f_2)$ 一一对应。例如 $S_4$ 可分解为点 $3$ 的稳定子与四轮换生成的循环群之积，两个因子都不正规。
]

#proposition[分解的乘法纤维与内中心积][
若 $G=A B$，则对任意 $a_0 in A$、$b_0 in B$，纤维 $lr(\{p in A times B | p_1 p_2=a_0 b_0\})$ 与 $A inter B$ 等势，且 $G times (A inter B) tilde.eq A times B$；满同态推出分解，同构保持并反映分解。若进一步 $[A,B]=1$，则称 $A,B$ 构成内中心积：此时 $A$ 在 $G$ 中正规，$A inter B subset.eq Z(G)$，$Z(G)$ 由两因子的中心生成，并且在基数意义下（不假设有限）
$ abs(G) dot abs(A inter B)=abs(A) dot abs(B). $
每个内中心积典范同构于相应的外中心积。
]
#proof[纤维上的分解在相差 $A inter B$ 的意义下唯一，故由纤维与交集的配对给出等势；中心积的结论由逐元素交换与乘积覆盖直接得到。]

#definition[非交换张量积、张量平方与外平方][
设群 $H$ 与 $K$ 通过自同构互相作用，且两个作用相容。非交换张量积 $H times.o K$ 由生成元 $h times.o k$ 及交叉双线性关系生成，其泛性质为：群同态 $H times.o K -> Q$ 与关于这两个作用的张量映射 $H times K -> Q$ 一一对应。取 $H=K=G$ 并令 $G$ 以共轭作用于自身，得张量平方 $G times.o G$；换位子映射 $kappa_G:g times.o h mapsto [g,h]$ 是同态，其核 $J_2(G)$ 落在中心。模去对角子群 $nabla(G)=chevron.l g times.o g | g in G chevron.r$ 得非交换外平方 $G and G$，其同态与交叉交替映射一一对应；$G$ 交换时 $G and G$ 是交换群，而 $G times.o G$ 化为加法群张量积的乘法形式。
]

#theorem[Miller 表示定理][
设 $pi:F arrow.r.twohead G$ 是群 $G$ 的自由表示，$R$ 为其核。则
$ G and G tilde.eq [F,F]/[F,R]. $
特别地，对自由群 $F$，换位子同态 $F and F -> [F,F]$ 是同构。进一步，$ker kappa_G$ 典范同构于 $G$ 的 Schur 乘子 $M(G)$，且
$ abs(G and G)=abs(M(G)) dot abs([G,G]); $
当 $G$ 完美时，$kappa_G$ 是 $G$ 的泛中心扩张。
]
#proof[先对自由群证明换位子映射单射，再把关系子群换成 $[F,R]$ 并用泛性质下降；核的识别由 Hopf 公式给出。]

#theorem[交换群的外平方与 Schur 乘子][
设 $A$ 为交换群。乘法第二外幂 $Lambda^2 A$ 由纯外积 $u and v$ 生成，加法同态 $Lambda^2 A -> M$ 与交替的双线性映射 $A times A -> M$ 一一对应；它典范同构于 $bb(Z)$-模的外幂 $Lambda^2_(bb(Z)) A_("add")$，且满同态诱导满射。Miller 同构断言 $M(A) tilde.eq Lambda^2 A$，从而循环群的 Schur 乘子平凡，并且
$ Lambda^2(A times B) tilde.eq (Lambda^2 A times Lambda^2 B) times (A_("add") times.o_(bb(Z)) B_("add")). $
对阶为 $p^n$、秩为 $d$ 的有限交换 $p$-群有 $abs(M(G)) <= p^((d-1)n/2)$；若其不变因子指数为 $alpha$，则 $abs(M(G))=p^(sum_i i alpha(i))$，初等阿贝尔情形给出 $p^(d(d-1)/2)$。
]
#proof[交替链 $[a|b]-[b|a]$ 给出 $Lambda^2 A$ 到 $M(A)$ 的同态，其双射性由自由表示上的链复形计算得到；直积分解与 $p$-群的阶数公式随之为初等计数。]

#proposition[模 $q$ 的外平方与外中心][
对 $q in bb(N)$，$G times.o^q G$ 由 $g times.o^q h$ 与对角元 $\{g\}$ 生成并满足相应的交叉关系；模去 $nabla^q(G)$ 得 $G and^q G$。边界同态 $eta$ 把 $g and^q h$ 送到 $[g,h]$、把 $\{g\}$ 送到 $g^q$，其核 $M^q(G)$ 落在中心；$q=0$ 时回到 $G and G$。外中心
$ Z^and(G)=lr(\{g in G | forall h in G, g and h=1\}) $
含于 $Z(G)$，并与 Beyl–Tappe 意义下的 epicenter 重合；$G$ 可扩张当且仅当 $Z^and(G)=1$，循环群的外中心是整个群，而 $S_3$ 与八阶二面体群的外中心平凡。对正规子群 $H,K$，张量中心化子 $C_K^times.o(h)=lr(\{k in K | h times.o k=1\})$ 是 $K$ 的子群，整体中心化子 $C_K^times.o(H)$ 在 $K$ 中正规，并沿 $K$-共轭等变。
]
#proof[模 $q$ 的构造是张量平方的表示的商，边界同态由泛性质给出；外中心与可扩张性的等价由中心扩张的核的刻画得到。]
