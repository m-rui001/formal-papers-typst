== 广义逆与 Gorenstein 对偶

#definition[广义逆][
设 $M$ 为含幺半群。若 $a y a=a$，称 $y$ 为 $a$ 的内逆；若 $a x=x a$、$x a x=x$、$a^k x a=a^k$，称 $x$ 为 $a$ 的指数 $k$ 的 Drazin 逆，$k=1$ 时称群逆。左 Drazin 逆满足 $a x a=x a^2$、$x^2 a=x$、$x a^(j+1)=a^j$，右 Drazin 逆满足 $a y a=a^2 y$、$a y^2=y$、$a^(j+1)y=a^j$。若存在 $x,y,p,q$ 使 $x a^(p+1)=a^p$ 且 $a^(q+1)y=a^q$，称 $a$ 强 $pi$-正则。给定 $v,w,b,c$，若存在 $s,t$ 使 $y=b s w y$、$y=y v t c$、$y v a w b=b$、$c v a w y=c$，称 $y$ 为 $a$ 的 $(v,w)$-加权 $(b,c)$-逆。在含幺环 $R$ 中，若 $z$ 与所有和 $a$ 交换的元素交换，且 $z a z=z$、$a-a^2z in sqrt(J(R))$，称 $z$ 为伪 Drazin 逆。
]

内逆存在当且仅当 $a$ 为 von Neumann 正则元，也当且仅当它有半群逆；此时 $y a y$ 是半群逆，正则性也可由主左、右理想由幂等元生成或有补来刻画。加权逆若存在则唯一；在半环中，它由 $y v a w y=y$、$y v R=b R$ 与 $R w y=R c$ 刻画。取 $v=w=1$、$b=c=a^k$ 正好得到指数 $k$ 的 Drazin 逆，$k=1$ 时得到群逆；零化子型与混合型变体给出相应的放宽。Hartwig–Jiang 判据为 $a in a^2 R inter R a^2$。

#theorem[Drazin 逆与谱幂等元][
设 $R$ 为含幺环，$a in R$。以下等价：$a$ Drazin 可逆；$a$ 强 $pi$-正则；$a$ 同时左、右 Drazin 可逆；存在与 $a$ 交换的幂等元 $p$，使 $a p$ 幂零且 $a+p$ 为单位。Drazin 逆 $a^d$ 唯一；对 $k>=1$，$x$ 是指数 $k$ 的逆当且仅当 $a x=x a$、$x a x=x$ 且 $(a-a^2x)^k=0$。谱幂等元 $p_D(a)=1-a a^d$ 是上述唯一的 $p$，并且 $p_D(a)=0$ 当且仅当 $a$ 为单位；对 $l>=1$，$(a p_D(a))^l=0$ 当且仅当 $op("ind")(a)<=l$。
]

#proof[
左右幂吸收分别给出单侧逆的显式幂公式，双交换子性质则给出跨指标唯一性。缺陷 $a-a^2x$ 的幂零性刻画幂稳定；令 $p=1-a x$，在角环 $(1-p)R(1-p)$ 中压缩后的 $a$ 为单位，由此得到 $a+p$ 可逆。反向由幂零有限展开恢复 $x$。
]

在含零幺半群中，Cline 公式为 $(a b)^d=a((b a)^d)^2b$；若 $a b$ Drazin 可逆，则 $b a$ 也可逆，且 $abs(op("ind")(a b)-op("ind")(b a))<=1$。若 $X^k g(X)$ 零化 $a$ 且 $g(0)$ 为单位，写 $g(X)=g(0)+X h(X)$、$u=-g(0)^(-1)h(a)$，则 $op("ind")(a)<=k$ 且 $a^d=a^k u^(k+1)$。对域上的整元，Drazin 指标等于 $0$ 在 $op("minpoly")_K(a)$ 中的根重数；特别地，域上的方阵均 Drazin 可逆。若 $U$ 为单位矩阵且 $N^k=0$，则
$ mat(delim: "(", U, B; 0, N)^d = mat(delim: "(", U^(-1), sum_(j=0)^(k-1) (U^(-1))^(j+2) B N^j; 0, 0) $。
单位共轭保持指标与逆，置换相似保持可逆性和最小多项式。将幂零缺陷换成 $sqrt(J(R))$ 后，伪 Drazin 逆仍唯一；其存在等价于存在双交换子中的幂等元 $p$，使 $a+p$ 为单位且 $a p in sqrt(J(R))$。Drazin 可逆蕴含伪 Drazin 可逆，而交换局部环上的上三角矩阵环是伪极性环。

#definition[Gorenstein 对象][
设 $R$ 为交换环，$A$ 为含幺 $R$-代数。相对对偶双模为 $omega_(A/R)=op("Hom")_R(A,R)$，其左作用在 $x$ 处取 $f(x a)$，右作用取 $f(b x)$。若 $A$ 作为 $R$-模有限生成投射，并分别有左、右模同构 $A tilde.eq omega_(A/R)$，称 $A$ 为 Gorenstein $R$-代数。对局部环，有限生成模 $M$ 满足 $op("depth")_R M>=op("dim") R$ 时称为极大 Cohen–Macaulay 模。交换 Noetherian 环若具有有限自内射维数，则称为 Iwanaga–Gorenstein 环。对 Artin 局部环，令 $D_omega(M)=op("Hom")_R(M,omega)$；若 $D_omega$ 保持短正合列，且对有限生成模有 $M tilde.eq D_omega(D_omega(M))$，同态乘法给出 $R tilde.eq op("End")_R(omega)$，则称 $omega$ 为零维 canonical module。
]

有限生成投射时，对偶双模的标量扩张给出同构；投射代数上的余诱导保持内射维数上界。对理想记 $(G:J)=lr(\{r in R | r J subset.eq G\})$；若 $G subset.eq J$、$G subset.eq K$、$K=(G:J)$、$J=(G:K)$，称 $J,K$ 模 $G$ 链接。

#theorem[Gorenstein 对偶与同调刻画][
设 $(R,m)$ 为交换局部环，$k=R/m$。若 $R$ 为 Artin 环，则 $k$ 的任一内射包络 $E_0$ 是零维 canonical module；对任一 canonical module $omega$，有限生成模的 Matlis 双对偶及同态乘法同构均成立，且 canonical module 在线性同构意义下唯一。$R$ 为 Artin Gorenstein 环当且仅当极大理想的 socle 为单模，当且仅当 $R$ 自内射，当且仅当 $R$ 为 Iwanaga–Gorenstein 环；此时对任意理想 $I$ 有 $op("ann")(op("ann")(I))=I$ 及 $op("length")_R(op("ann")(I))=op("length")_R(R/I)$。若 $R/G$ 为 Artin Gorenstein 局部环且 $J,K$ 模 $G$ 链接，则 $op("length")_R(R/J)+op("length")_R(R/K)=op("length")_R(R/G)$。若 $R$ Noetherian、$E$ 有限生成，则 $op("injdim")_R E<=n$ 当且仅当对所有 $j>n$ 有 $op("Ext")_R^j(k,E)=0$；若 $op("injdim")_R E=n$、$op("depth")_R M=t$，则 $t<=n$，$op("Ext")_R^i(M,E)=0$ 对 $i>n-t$ 成立，而 $op("Ext")_R^(n-t)(M,E)$ 非零。若 $R$ 为 Iwanaga–Gorenstein 局部环，则 $op("injdim")_R R=op("depth")_R R=op("dim") R$；有限生成模 $M$ 为极大 Cohen–Macaulay 模，当且仅当对所有 $i>0$ 有 $op("Ext")_R^i(M,R)=0$，也当且仅当它 Gorenstein-投射或全自反。极大 Cohen–Macaulay 模对扩张封闭，并可嵌入有限自由模且余核仍为极大 Cohen–Macaulay；Gorenstein-投射模的稳定范畴与奇点范畴三角等价，正则局部超曲面上的矩阵分解范畴与商的奇点范畴三角等价。
]

#proof[
零维情形由 Baer 准则、长度归纳和 Matlis 双对偶得到，内射包络的本质 socle 给出 canonical 性质。Artin Gorenstein 商中的 colon 短正合列与双零化子给出长度恒等式和链接对偶。Bass 判据与 Ischebeck 公式由维数移位、正则元约化和剩余域检测推出。完全解消给出极大 Cohen–Macaulay 模的等价刻画，将有界导出范畴模去完美复形则给出奇点范畴的三角等价。
]

若交换有限生成投射代数上的线性泛函 $tau$ 使由 $(a,b)$ 取值 $tau(a b)$ 的乘法配对为双射，则 $tau$ 是 Gorenstein trace，并在有限维情形诱导子空间正交对偶。有限变量多项式环对分次 Macaulay socle 理想的商是 Gorenstein 代数；光滑三次型分解为线性式与二次式之积时，相应 socle 理想由这些因子生成，Gram 矩阵秩为 $2$。正则局部环对正则序列的 Artin 商是 Artin Gorenstein 环；Wiebe 判据进一步以行列式条件保证矩阵变换后的商为 Artin 完全交 Gorenstein 环。一维解析约化局部整环的 almost Gorenstein 性可由正规化中的 canonical 分式理想刻画。例如，$bb(Z)/4bb(Z)$ 与对偶数代数均为 Artin Gorenstein；$3 times 3$ Jordan 位移矩阵的 Drazin 指标为 $3$，而无限维单侧右移不是 Drazin 可逆。
