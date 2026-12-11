== 双线性形式的相似变换与部分半群的 Stone–Čech 扩张

设 $R$ 为交换环，$M$ 为 $R$-模，$B$ 为 $M$ 上的双线性形式。称线性自同态 $f : M -> M$ 是 $B$ 的乘子为 $c in R$ 的相似变换，如果对一切 $x, y in M$ 有 $B(f(x), f(y)) = c B(x, y)$；等价地，用 $f$ 同时预复合 $B$ 的两个变元得到 $c B$。乘子为 $1$ 的相似变换正是 $B$ 的等距变换，相似变换在复合下封闭且乘子相乘。

#definition[相似群与乘子特征][把相似自同构与它的乘子配成对，得到 $M tilde.eq_R M times R^times$ 的子群 $op("GAut")_R(M, B)$。向两个因子的投影分别给出遗忘同态与乘子特征 $mu_B : op("GAut")_R(M, B) -> R^times$。]

乘子特征的核与 $B$ 的等距群典范同构。若 $B$ 至少取到一个非零因子值，则向自同构的投影是从相似群到具有单位乘子的相似自同构所成子群的同构。

#theorem[相似变换与正交补][设 $N$ 为 $M$ 的子模，$N^perp$ 为其右正交补。若 $f$ 是乘子为 $c$ 的相似变换，则 $f(N^perp) subset (f(N))^perp$；若 $f$ 是乘子为单位元 $u in R^times$ 的线性等价，则 $f(N^perp) = (f(N))^perp$。特别地，单位乘子的相似变换保持各向同性 $N subset N^perp$ 与自正交性 $N = N^perp$。]

#proof[把定义代入，并注意单位元在 $R$ 中可逆。]

设群 $G$ 以 $R$-线性自同构作用于 $M$，并给定特征标 $chi : G -> R^times$。若对一切 $g in G$ 与 $x, y in M$ 有 $B(g x, g y) = chi(g) B(x, y)$，则称该作用关于 $B$ 是 $chi$-扭曲等变的。此时每个 $g$ 是乘子为 $chi(g)$ 的相似变换，于是得到群同态 $G -> op("GAut")_R(M, B)$，限制到 $op("ker") chi$ 则给出到等距群的同态。扭曲等变性可沿 $G$-等变的线性等价搬运。

#example[整数辛平面][在 $bb(Z) times bb(Z)$ 上取交错形式 $omega((x_1, x_2), (y_1, y_2)) = x_2 y_1 - x_1 y_2$。映射 $(x_1, x_2) mapsto (k x_1, x_2)$ 是乘子为 $k$ 的相似变换，$k = 2$ 时它不是等距；第一坐标投影对任何非零乘子都不是相似变换。$bb(Z)^times$ 的作用 $(u, (x_1, x_2)) mapsto (u x_1, x_2)$ 是扭曲等变的。]

以下设 $S$ 为部分半群，即带有部分二元运算、且有定义的乘积满足结合律的集合。记 $phi(s)$ 为 $s$ 的右域，$sigma(H)$ 为有限集 $H$ 的公共右域，$s^(-1) A$ 为部分左平移的原像。若每个有限集的公共右域非空，则称 $S$ 充分；此时每个元素有非空右域，且 $phi(s t) = t^(-1) phi(s)$。全半群是充分的部分半群，添附单位元后仍充分；反之，$m times n$ 矩阵按矩阵乘法构成的部分半群不充分。

设 $S$ 非空，记 $beta S$ 为 $S$ 上超滤子全体所成的空间，其拓扑由基本集 $lr(\{ p | A in p \})$ 生成；每个基本集既开又闭，而子集 $A$ 的主超滤子像的闭包正是 $lr(\{ p | A in p \})$。具有有限交性质的集族总包含于某个超滤子。集族 $cal(F)$ 的网格 $cal(F)^* = lr(\{ A | A^c in.not cal(F) \})$ 是对合，保持向上封闭，并与滤子的 Choquet grill 一致。滤子 $F$ 的闭包 $op("cl")(F) = lr(\{ p | F subset p \})$ 是闭集，在 $F$ 为真滤子时非空；反之每个闭集都是某个滤子的闭包，余有限滤子的闭包是自由超滤子全体。

在乘法载体 $S$ 上，两个集族的乘积 $cal(F) star cal(G)$ 由 $A in cal(F) star cal(G) arrow.l.r.double lr(\{ x in S | lr(\{ t | x t in A \}) in cal(G) \}) in cal(F)$ 定义，它对任意集族结合。两个滤子的乘积由沿左平移取像再作滤子复合给出，它保持真滤子、单调且结合。于是 $beta S$ 上的乘积使它成为右拓扑半群：$p * q$ 的集合族正是上述集族乘积，主超滤子的乘积延拓了 $S$ 的乘法。若真滤子 $F$ 的闭包对乘法封闭，则它是子半群，有唯一极小双边理想且其中含幂等元；在正整数乘法半群中，自由超滤子构成封闭的子半群，而单点主滤子的闭包不封闭。

对部分半群 $S$，令 $delta S = lr(\{ p in beta S | forall x in S, phi(x) in p \})$，它是 $beta S$ 的闭子集，在 $S$ 充分时非空。

#theorem[部分乘法的唯一延拓][存在唯一的映射 $Phi$，定义在 $(union.big_(x in S) lr(\{ op("pure")(x) \}) times lr(\{ q in beta S | phi(x) in q \})) union (beta S times delta S)$ 上而取值于 $beta S$，使得当 $y in phi(x)$ 时 $Phi(op("pure")(x), op("pure")(y)) = op("pure")(x y)$，并且对每个 $x$ 映射 $q mapsto Phi(op("pure")(x), q)$ 在 $lr(\{ q | phi(x) in q \})$ 上连续，而对每个 $q in delta S$ 映射 $p mapsto Phi(p, q)$ 在 $beta S$ 上连续。]

#proof[延拓在基本集上逐点决定：对第一类点取 $q$ 沿左平移的像，对第二类点取唯一可能的连续延拓；连续性由基本集既开又闭得到。]

特别地，当 $S$ 为全半群时 $delta S = beta S$，上述延拓就是通常的超滤子乘积。子集 $A subset S$ 称为中心的，如果存在 $delta S$ 中的极小幂等元 $p$ 使 $A in p$；称为 $caron(c)$-辛迪克的，如果存在非空有限集 $H$ 使 $sigma(H) subset union.big_(t in H) t^(-1) A$；称为辛迪克的，如果 $delta S$ 的每个左理想都与 $lr(\{ p | A in p \})$ 相交。充分时每个辛迪克集都是 $caron(c)$-辛迪克的，全半群情形下二者化为通常概念；但存在充分的部分半群及其子集，它是 $caron(c)$-辛迪克的却不是辛迪克的。

最后考虑超滤子极限。设 $X$ 为拓扑空间，$p$ 为 $D$ 上的超滤子。称 $y in X$ 是族 $x : D -> X$ 的 $p$-极限，如果对 $y$ 的每个邻域 $U$ 都有 $lr(\{ d in D | x(d) in U \}) in p$；这等价于 $x$ 沿滤子 $p$ 收敛于 $y$。这样的极限在 Hausdorff 空间中唯一，在紧空间中总存在；在紧 Hausdorff 空间中可以选定 $op("pLim")(p, x)$，它连续依赖于 $p$ 并与 Stone–Čech 延拓一致。

#theorem[迭代超极限公式][设 $X$ 为紧 Hausdorff 空间，$S$ 为半群，$p, q in beta S$，$x : S -> X$。则 $ op("pLim")(p * q, x) = op("pLim")(p, (s mapsto op("pLim")(q, (t mapsto x(s t))))) $。]

#proof[先对关系式极限验证：若对 $p$-几乎所有 $s$ 有 $op("pLim")(q, (t mapsto x(s t))) = y(s)$ 且 $op("pLim")(p, y) = z$，则 $z$ 是 $x$ 沿 $p * q$ 的极限；紧性给出存在性，Hausdorff 性给出唯一性。]

例如把正整数到 $bb(Z) slash k bb(Z)$ 的模约化映射代入该公式，便得到 $op("pLim")(p * q, f) = op("pLim")(p, f) + op("pLim")(q, f)$。
