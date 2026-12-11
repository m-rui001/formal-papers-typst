== 函数域的整体理论：Adele、Idele 特征与类域论

设 $K$ 为有限域 $bb(F)_q$ 上的单变量代数函数域，$Omega_K$ 为其全体位点的集合。对每个位点 $P$，记 $K_P$ 为 $K$ 在 $P$ 处的完备化，$cal(O)_P$ 为其整数环，$v_P$ 为规范化赋值，$"deg" P$ 为 $P$ 的次数。

#definition[Adele 环与 Idele 群][
Adele 环 $bb(A)_K$ 是各 $K_P$ 关于 $cal(O)_P$ 的限制乘积，Idele 群为其单位群 $bb(I)_K = bb(A)_K^times$。对角嵌入给出 $K arrow.r.hook bb(A)_K$ 与 $K^times arrow.r.hook bb(I)_K$，后者的像称为主 Idele。
]

Idele $z$ 的次数为 $"deg" z = sum_P "deg" P dot v_P(z_P) in bb(Z)$。乘积公式说明主 Idele 的次数为零，故次数下降为 Idele 类群 $C_K = bb(I)_K / K^times$ 上的同态 $C_K -> bb(Z)$。其余的全局工具——$S$-Idele、$S$-单位、移动引理、弱逼近以及有限扩张 $L/K$ 的相对范数——均按位点逐项定义，范数满足塔性质。

#definition[Idelic Hecke 特征][
记 $bb(T)$ 为单位圆群。Idelic Hecke 特征是连续同态 $xi : bb(I)_K -> bb(T)$，它在 $K^times$ 上恒为 $1$。
]

记 $xi_P$ 为 $xi$ 与单点嵌入 $K_P^times arrow.r.hook bb(I)_K$ 的复合，即局部分量，$U_P^((m))$ 为局部单位群的第 $m$ 层。导数指数为 $c_P(xi) = op("inf") lr(\{ m in bb(N) | U_P^((m)) subset.eq "ker" xi_P \})$，而导数除子 $frak(m)(xi) = sum_P c_P(xi) dot P$ 的支集有限。给定 $K$ 的仿射 Dedekind 模型 $cal(O)$ 及其无穷位点集 $S_infinity$，令 $I(frak(f))$ 与 $P(frak(f))$ 分别为与 $frak(f)$ 互素的分式理想群及其主理想子群，则 $I(frak(f)) / P(frak(f))$ 有限。

Idelic 特征与理想特征一一对应：给定 $I(frak(f))$ 上的特征、模 $frak(f)$ 的 Dirichlet 特征与无穷位点处的局部特征，弱逼近保证存在唯一的 Idelic 特征与之相容；反之，Idelic 特征在 $I(frak(f))$ 上诱导理想特征，其有限分歧因子是模 $frak(f)$ 的 Dirichlet 特征。每个 $P(frak(f))$ 上的特征恰有 $op("Cl")(cal(O))$ 的阶那么多个到 $I(frak(f))$ 的延拓。形如 $x mapsto exp(-upright("i") t log q dot "deg" x)$（$t in bb(R)$）的特征称为范数扭曲；每个 Idelic Hecke 特征都可分解为有限阶特征与范数扭曲之积。

对有效除子 $D$ 令 $xi(D) = product_(P in "supp" D) xi(P)^(D(P))$，其中非分歧时 $xi(P) = xi_P(pi.alt_P)$，分歧时取 $0$；又令 $a_n(xi) = sum_(D >= 0, "deg" D = n) xi(D)$，于是有完全 L-级数 $Lambda_"ser"(u, xi) = sum_(n >= 0) a_n(xi) u^n$。

#theorem[Hecke L-多项式与 Weil 黎曼猜想][
设 $K$ 为几何函数域，$xi$ 为非范数扭曲的 Idelic Hecke 特征，并令 $N = 2g - 2 + "deg" frak(m)(xi) >= 0$。则完全 L-级数是多项式 $Lambda_"poly"(u, xi) = sum_(n=0)^N a_n(xi) u^n$，其次数恰为 $N$，且 $norm(a_N(xi)) = q^(N/2)$。若 $alpha$ 为其倒数根，即 $Lambda_"poly"(u, xi) = product_alpha (1 - alpha u)$，则 $norm(alpha) = sqrt(q)$，从而 $Lambda(s, xi) = Lambda_"poly"(q^(-s), xi)$ 的全部零点位于 $"Re"(s) = 1/2$；此外 $Lambda_"poly"(u, xi^(-1))$ 的系数与 $Lambda_"poly"(u, xi)$ 的系数互为共轭，并成立多项式函数方程。
]

#proof[
将 $xi$ 约化为有限阶特征后，局部 Gauss 和的正交性与除子上的 Riemann–Roch 型估计给出 $a_n(xi) = 0$（$n > N$）以及最高次系数的精确范数；倒数根的绝对值由 Hasse–Weil 定理经 Galois 扭曲化归到曲线情形得到。
]

Idele 类群的上同调给出整体类域构造。对 $K$ 的可分闭包与绝对 Galois 群 $G_K$，每个开子群对应一个水平，而下述互反律是整个构造的核心。

#theorem[整体 Artin 互反律][
设 $L/K$ 为有限阿贝尔 Galois 扩张，$H$ 为 $bb(I)_K$ 的开子群。则存在满同态 $theta : bb(I)_K -> "Gal"(L/K)$，其核恰为 $H$，且在每个在 $L$ 中非分歧的位点 $P$ 处，$theta$ 把单点嵌入的素元送到 $P$ 的 Frobenius 元。因此 $bb(I)_K / H tilde.eq "Gal"(L/K)$。
]

反之，对每个包含 $K^times$ 的开子群都存在相应的阿贝尔扩张，其中 Kummer 情形与 Artin–Schreier 情形分别处理。

#theorem[有效 Chebotarev 定理][
设 $L/K$ 为有限 Galois 扩张，$C$ 为 $"Gal"(L/K)$ 的共轭类，$S$ 为有限位点集。则 $K$ 的次数为 $n$、在 $L$ 中非分歧且 Frobenius 共轭类为 $C$ 的位点个数，其主项为共轭类在 $"Gal"(L/K)$ 中所占比例乘以 $q^n / n$，误差为 $O(q^(n/2))$ 量级。
]

#proof[
在常数域扩张中作纤维积 Galois 下降，把计数化归为 Hasse–Weil 定理对扭曲曲线的应用，再对次数小于 $n$ 的位点作归纳。
]

#corollary[Hecke 特征的素数定理][
设 $q >= 3$，$K$ 为几何函数域，$xi$ 为非范数扭曲的 Idelic Hecke 特征。则对每个 $N >= 1$，
$ norm(sum_("deg" P = N) xi(P)) <= (10g + 1 + "deg" frak(m)(xi)) q^(N/2) / N $。
]

最基本的情形是 $bb(F)_q(T)$：次数整除 $n$ 的首一不可约多项式的次数之和恰为 $q^n$，由此得到不可约多项式个数的定量估计。
