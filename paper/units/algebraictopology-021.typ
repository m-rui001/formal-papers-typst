== 斯廷罗德代数与环面拓扑

设 $p >= 2$。有限正整数列 $I = (i_1, dots, i_k)$ 称为 $p$-容许的，若相邻项满足 $i_r >= p i_(r+1)$；记 $|I| = sum_r i_r$，其超出量定义为 $e_p(I) = p i_1 - (p-1)|I|$。在分次 Steenrod 代数中，超出量控制 Steenrod 字的作用：若 $e_2(I) > r$，则该字零化每个次数为 $r$ 的类。由 $"Sq"^(2^k)$（$0 <= k <= n$）生成的子代数是有限维子 Hopf 代数；Milnor 原始元 $Q_0 = "Sq"^1$、$Q_1 = "Sq"^1 "Sq"^2 + "Sq"^2 "Sq"^1$ 生成的外代数含于其中，且 $Q_0^2 = 0$、$Q_0 Q_1 = Q_1 Q_0$。

#theorem[Serre–Cartan 基][模 $2$ 的 Steenrod 代数 $cal(A)$ 以全部容许字 $"Sq"^I$ 为 $bb(F)_2$-基，并分解为各齐次次数子空间的直和。]

#proof[Adem 关系把任意字归约为容许字的线性组合，给出生成性；线性无关性是 Serre–Cartan 的标准论证。齐次分解由该基的坐标刻画得到。]

共轭运算由 Thom 递推给出：在满足 $s_0 = 1$ 的序列 $s$ 上令 $chi_s(0) = 1$、$chi_s(a+1) = sum_(i=0)^a s_(a+1-i) chi_s(i)$，则 $sum_(i=0)^(a+1) s_(a+1-i) chi_s(i) = 0$。线性对偶把 Adem 关系变为反 Adem 关系；若 $H$ 是域 $K$ 上具有一维顶次 socle 的有限维连通分次 Hopf 代数，则顶次泛函给出同构 $H tilde.equiv "Hom"_K(H, K)$，且该泛函是 Frobenius 泛函。借助这一同构可以把 $H$ 的作用搬运到线性对偶上。

在多项式代数 $bb(F)_2[x_i : i in sigma]$ 上，Steenrod 平方满足 Adem 关系、不稳定性与顶次平方律：$n$ 次齐次多项式 $f$ 满足 $"Sq"^a f = 0$（$a > n$）与 $"Sq"^n f = f^2$。由所有 $"Sq"^a f$（$a > 0$）生成的子模是命中子模，其商为不可分解元；不可分解元按齐次次数分解，并按“至少一个变量指数为零”与“所有变量指数为正”分裂为两个直和项。

#theorem[Nishida 关系][设 $M$ 为对偶 Steenrod 模，即带有线性下降运算 $P_j$ 且 $P_0 = "id"$ 的模，$Q^k : M -> N$ 为一族线性算子。若 $x in M$ 满足 $P_i x = 0$（$i > 0$），则当 $r <= s$ 时 Nishida 和退化为 $binom(s-r, r) Q^(s-r)(x)$，当 $s < r$ 时该和恒为零。]

#proof[和式中 $i > 0$ 的各项都含有 $P_i x$，故为零；$i = 0$ 的项的指标与系数由模 $2$ 的广义二项式系数给出。]

在自由模与多项式环上，这些运算由 $P_j(beta_n) = binom(n-j, j) beta_(n-j)$、$P_j(X^n) = binom(n-j, j) X^(n-j)$ 确定。在外部代数与多项式代数的张量积上，由 Milnor 余作用的系数可提取 Steenrod–Milnor 运算 $"St"^(S, R)$；它们满足带 Koszul 符号的 Cartan 公式，$S = emptyset$ 时退化为无符号形式，并在 $|S|$ 超过外部次数或多项式总次数低于 $sum_(i >= 1) R(i)$ 时为零。这些运算与 $"GL"_n(bb(F)_p)$ 的线性代入交换，因而保持不变子代数。

#definition[广义 Bott 塔][$h$ 级广义 Bott 塔是射影丛的迭代 $B_h -> B_(h-1) -> dots -> B_0 = "pt"$，其中 $B_i = P(bb(C) plus xi_i)$ 的纤维复维数为 $n_i > 0$，而 $xi_i$ 的第 $r$ 个线丛直和项的扭转指数 $a^i_(r,k)$ 在 $k >= i$ 时为零。]

#theorem[Borel–Hirzebruch 上同调环][对任意交换环 $R$，有
$ H^*(B_h; R) = R[X_0, dots, X_(h-1)] / lr(( X_i product_(r=0)^(n_i-1) (X_i + sum_(k=0)^(h-1) a^i_(r,k) X_k) quad (0 <= i < h) )) $
其中第 $i$ 级的 Chern 类由这些线性根的基本对称多项式表示。]

#proof[逐级应用射影丛的 Borel–Hirzebruch 关系即可。]

几何上，$M(B_h) = (product_i S^(2n_i+1)) / (S^1)^h$ 带有标准全纯图册；所有指数为零的平凡塔给出 $product_i bb(C)P^(n_i)$，保持严格上三角性的级置换给出等变双全纯。若上同调环与平凡塔的分次环同构，则称该塔为 $R$-平凡。

设 $P subset bb(R)^n$ 为紧简单面 $H$-多胞形，面集为 $F$，面松弛为 $"slack"_P(x)_f = b_f - chevron.l v_f, x chevron.r$。

#definition[二次矩角空间][复二次矩角空间为 $cal(Z)_P = lr(\{ z in bb(C)^F | exists x in P, forall f in F, norm(z_f)^2 = "slack"_P(x)_f \})$；将 $bb(C)$ 换成 $bb(R)$ 得到其实形式 $bb(R)cal(Z)_P$。]

松弛映射是闭嵌入，故每个 $z$ 唯一确定 $x in P$，由此得到轨道同胚 $cal(Z)_P / (S^1)^F tilde.equiv P$；实空间在逐坐标变号作用下的轨道同样同胚于 $P$。两个空间分别是以 $bb(R)^(|F|+n)$ 与 $bb(R)^n$ 为模型的 $C^infinity$ 流形，$P$ 本身则带有以活跃面松弛或其平方根为坐标的两种带角流形结构。

#theorem[Bosio–Meersseman 定理][设 $P$、$Q$ 是同维数的紧简单面 $H$-多胞形。若存在面双射 $sigma : F_1 tilde.equiv F_2$ 使两者的面神经组合等价，则 $cal(Z)_P$ 与 $cal(Z)_Q$ 之间存在弱等变 $C^infinity$ 微分同胚。]

正的面重标度与可逆仿射变换总给出无条件的等变微分同胚，而组合等价假设不可省略。

最后，设 $K$ 为顶点集上的单纯复形。Stanley–Reisner 理想由极小非面生成，在约化交换环上是根理想；$K$ 为旗复形当且仅当该理想由二元非面的单项式生成。连接运算对应面环的张量积。拓扑多面体连接中，按指标的嵌套连接同胚于按指标对求和的连接，有限复形的几何实现同胚于其空对多面体连接。
