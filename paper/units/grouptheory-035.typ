== 群作用：平衡积、双轨道、交叉模与树枝群

设 $G$ 为群，$E$、$A$ 为左 $G$-集。平衡积 $E times_G A$ 是 $E times A$ 对关系 $(g dot e, a) tilde.eq (e, g dot a)$ 所取的商，元素记作 $[e,a]_G$。等变映射诱导平衡积之间的映射，群同构与等变双射诱导双射。

#definition[双轨道与单传递作用][
设群 $G$、$H$ 的左作用在 $X$ 上交换。则 $H$ 在 $X/G$ 上按 $h dot [x]_G = [h dot x]_G$ 作用；$X$ 上的双轨道关系为：$x$ 与 $y$ 相关当且仅当存在 $g in G$、$h in H$ 使 $g dot h dot y = x$，其商记作 $X/(G times H)$。若 $G$ 在 $X$ 上的作用传递且自由，则称它单传递；此时对任意 $x, y in X$ 存在唯一的 $g in G$ 使 $g dot x = y$。
]

#proposition[平衡积与双轨道的典范同构][
对任意左 $G$-集有对合双射 $E times_G A tilde.eq A times_G E$，$[e,a]_G arrow.r.bar [a,e]_G$，以及 $G times_G A tilde.eq A$，$[g,a]_G arrow.r.bar g^(-1) dot a$。若 $G$、$H$ 在 $Y$ 上的左作用交换，则 $(E times_G Y) times_H Z tilde.eq E times_G (Y times_H Z)$。对子群 $P <= G$ 与 $G$-集 $X$，有 $G times_P X tilde.eq (G/P) times X$。当 $G$、$H$ 在 $X$ 上作用交换时，
$ (X/G)/H tilde.eq X/(G times H) tilde.eq (X/H)/G $。
$Gamma$ 上取 $H$ 的左乘作用与 $K$ 的右逆平移作用，则双轨道商同构于双陪集空间 $H backslash Gamma / K$。上述双射在商拓扑下皆为同胚，无需作用连续。
]

#proof[
映射的良定义性与互逆性直接在代表元上验证；迭代轨道商与双轨道商之间的双射由同一代表元对应，同胚性由商映射的泛性质得到。
]

单传递作用与 Schreier 上链密切相关。对每个 $G$-轨道选定代表元，并固定 $t_G(x) in G$ 使它把 $x$ 的代表元送到 $x$。则
$ kappa_G(g, x) = t_G(g dot x)^(-1) g t_G(x) $
落在该代表元的稳定子中，并满足扭曲关系 $g t_G(x) = t_G(g dot x) kappa_G(g, x)$ 与上链律
$ kappa_G(g_1 g_2, x) = kappa_G(g_1, g_2 dot x) kappa_G(g_2, x) $；
点稳定子是代表元稳定子经 $t_G(x)$ 共轭所得。群在自身上的左乘作用单传递，平凡作用则既不传递也不自由。

#definition[交叉模][
设 $T$、$G$ 为群，$partial: T -> G$ 为同态，且 $G$ 以群自同构作用在 $T$ 上。若对一切 $g in G$、$t in T$ 有 $partial(g dot t) = g partial(t) g^(-1)$，则称 $partial$ 为预交叉模；若还满足 Peiffer 恒等式 $partial(t) dot t' = t t' t^(-1)$，则称为交叉模。
]

对交叉模，$pi_2(partial) = op("ker") partial$ 含于 $Z(T)$，并带有阿贝尔群结构以及 $pi_1(partial) = G / op("im")(partial)$ 的模结构；态射与同构分别诱导这两个同伦群上的同态与同构。典型例子有正规子群的包含 $H arrow.r.hook G$、恒等同态、交换群的平凡同态、满的中心扩张与换位子同态。

转而考虑置换基。设有限群 $G$ 作用在有限集 $Omega$ 上，$chi$ 为相应的置换特征标，$phi: G -> lr(\{ 1, -1 \})$ 为同态，$K = op("ker") phi$。若对每个 $l$ 与每个 $l$-元组 $cal(A)$，$cal(A)$ 为正则元组当且仅当其逐点稳定子含于 $K$，则称 $phi$ 为基控制的。

#theorem[基控制同态与正则轨道、基大小][
设有限群 $G$ 作用在有限集 $Omega$ 上，$chi$ 为置换特征标，$phi: G -> lr(\{ 1, -1 \})$ 为基控制同态，$K = op("ker") phi$。则 $G$ 在 $Omega^l$ 上的正则轨道数等于
$ lr(chevron.l phi, chi^l chevron.r) = o_K(l) - o(l) $，
其中 $o(l)$、$o_K(l)$ 分别为 $G$ 与 $K$ 在 $Omega^l$ 上的轨道数。若作用忠实，则基大小是使 $lr(chevron.l phi, chi^l chevron.r) != 0$ 的最小 $l$。
]

#proof[
把 $phi$ 视为一维表示的特征标，对 $chi^l$ 作轨道计数并按 $G$ 与 $K$ 的不动点展开，内积的反对称部分恰好分离出稳定子落在 $K$ 中的元组。
]

内积按 $abs(G)^(-1) sum_(g in G) phi(g) overline(chi(g)^l)$ 计算；$phi$ 在任意域上给出一维不可约表示。平凡群在单点集上的作用表明非平凡性假设不可省。设 $G$ 忠实作用在非平凡有限集 $Omega$ 上，$P <= op("Sym")(iota)$，则圈积 $G op("wr") P$ 在 $iota -> Omega$ 上的乘积作用的基大小，是使 $P$ 的区分数 $D(P)$ 不超过 $G$ 在 $Omega^l$ 上正则轨道数的最小 $l$；若 $G$ 有基控制同态，这又等于使 $D(P) <= lr(chevron.l phi, chi^l chevron.r)$ 的最小 $l$。而 $D(op("Sym")(iota)) = abs(iota)$。

最后设 $X$ 为字母表。

#definition[树枝群][
设 $X$ 为字母表，$G <= op("Aut")(X^*)$。对字 $v in X^*$，顶点稳定子 $op("St")_G(v)$ 由 $G$ 中固定 $v$ 的自同构组成，刚性顶点稳定子 $op("Rist")_G(v)$ 由逐点固定所有不以 $v$ 为前缀的字的自同构组成；第 $n$ 层稳定子为 $op("St")_G(n) = G inter op("ker")(op("res")_n)$，第 $n$ 层刚性稳定子为 $op("Rist")_G(n) = product.co_(v in X^n) op("Rist")_G(v)$。若 $G$ 在每层 $X^n$ 上传递且每个 $lr([ G : op("Rist")_G(n) ])$ 有限，则称 $G$ 为树枝群；若 $G$ 自相似且每个顶点处的截面子群都等于 $G$，则称 $G$ 为分形群。
]

两类稳定子都对共轭等变。典范刚性提升给出单射同态，其像恰为整棵树的刚性顶点稳定子，因此 $op("Rist")_G(v)$ 同构于 $G$ 在 $v$ 处的截面子群；前缀不可比的两棵子树上的刚性稳定子彼此交换。自相似群若存在有限子集，使每个元素的所有充分深的截面都落入其中，则称为收缩的；有限自相似群必收缩。反之，若无限阶元 $g$ 固定某个非空字且在该字处的截面仍等于 $g$，则 $G$ 不收缩。

#theorem[同余商与指数增长][
设 $X$ 有限，$G <= op("Aut")(X^*)$。同余商 $G_n = G / op("St")_G(n)$ 典范同构于截断作用下的像；对 $k <= n$，过渡映射 $G_n -> G_k$ 满射，且 $G_n / op("St")_(G_n)(k) tilde.eq G_k$。若 $G$ 自相似，则
$ op("exp")(G_(n+k)) <= op("exp")(G_n) op("exp")(G_k) $，
并且当 $n -> infinity$ 时，$G_n$ 的指数在 $bb(N)$ 添上 $infinity$ 所得的序拓扑中趋于 $G$ 的指数。
]

#proof[
截面同态把 $op("St")_(G_n)(k)$ 单射地映入 $G_(n-k)$ 的 $abs(X)^k$ 重直积，故指数被两侧控制；有限字母表下指数随 $n$ 单调，于是有界情形稳定、无界情形趋于无穷。
]

二元字母表上的自相似群或有限或逐层传递。第一 Grigorchuk 群由一个五状态自动机的四个状态生成：$a^2 = 1$、$b c = d$、$a$ 与 $b$ 不交换，且该群自相似、无限、残余有限，每个元素的阶都是 $2$ 的幂。二叉树上的里程表自同构生成的循环群收缩且分形，并逐层传递，却不是弱树枝群；它的深度 $n$ 同余商的指数恰为 $2^n$。
