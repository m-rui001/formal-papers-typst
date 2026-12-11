== 皮卡群、δ-环与射影丛的数值几何

设 $R$ 为交换环。伴随拟凝聚层函子 $M mapsto tilde(M)$ 把可逆 $R$-模与 $"Spec" R$ 上的可逆层一一对应，拟逆为整体截面函子。

#theorem[仿射皮卡同构][映射 $[M] mapsto [tilde(M)]$ 给出群同构 $"Pic"(R) tilde.equiv "Pic"("Spec" R)$，其逆为 $[cal(L)] mapsto [Gamma("Spec" R, cal(L))]$；该同构与基变换相容：沿 $"Spec" S -> "Spec" R$ 的拉回对应于标量扩张 $S times.o_R -$。]

#proof[可逆性在局部化与取整体截面下保持，余单位 $tilde(Gamma("Spec" R, cal(L))) tilde.equiv cal(L)$ 为同构。]

设 $X$ 为概形，$cal(L)$ 为 $X$ 上的可逆层。开集 $U$ 上的截面 $s$ 称为在 $U$ 上处处非零，如果其非零轨迹 $X_s$ 等于 $U$。处处非零的整体截面与同构 $cal(O)_X tilde.equiv cal(L)$ 一一对应，故 $[cal(L)]$ 在 $"Pic"(X)$ 中平凡当且仅当 $cal(L)$ 有处处非零的整体截面。非零轨迹沿态射的拉回是原像，张量截面的非零轨迹是两者之交；于是 $X mapsto "Pic"(X)$ 是反变函子。若仿射概形的整体函数环是局部环、半局部环或具有可正规化最大公因子的整环，则其皮卡群平凡；$"Pic"("Spec" bb(Z))$ 平凡，而 $bb(Z)[sqrt(-5)]$ 中可逆的非主理想 $(2, 1 + sqrt(-5))$ 给出非平凡类，整环 $R$ 的类群即 $"Pic"("Spec" R)$。

#definition[丰沛类][设 $X$ 为概形。称 $a in "Pic"(X)$ 是丰沛的，如果 $X$ 拟紧，且可被形如 $X_s$ 的仿射开集覆盖，其中 $s$ 是某个类为 $a^n$（$n > 0$）的可逆层的整体截面。]

丰沛类对正幂与张量积封闭，与整体生成的可逆层类相乘仍丰沛，沿仿射态射以及自拟紧概形的开浸入的拉回仍丰沛。若 $a$ 丰沛，则 $X$ 拟分离，形如 $X_s$ 的仿射开集构成拓扑基，且类为 $a^n dot [cal(F)]$ 的代表在 $n$ 充分大时整体生成。域 $K$ 上的射影直线 $bb(P)_K^1$ 不是拟仿射的，因为其整体正则函数只有常数；$cal(O)(d)$ 丰沛当且仅当 $d > 0$。

若 $pi : P -> B$ 有截面 $sigma : B -> P$，则 $pi^* : "Pic"(B) -> "Pic"(P)$ 单射且 $sigma^* pi^* = id$；分解经过皮卡群平凡的概形的态射，其迭代拉回平凡。乘积直纹概形 $bb(F)_(0,R) = bb(P)_R^1 times_("Spec" R) bb(P)_R^1$ 的第一投影有对角截面及由 $bb(P)_R^1$ 的截面诱导的水平截面；原点截面 $[1 : 0]$ 与无穷远截面 $[0 : 1]$ 的像不相交，故相应直纹纤维不相交。当 $"Pic"("Spec" R)$ 平凡时，外皮卡乘积 $"Pic"(bb(P)_R^1) times "Pic"(bb(P)_R^1) -> "Pic"(bb(F)_(0,R))$ 单射。

在数值方面，设 $b : L times M -> P$ 为双线性配对，其左根记为 $op("rad")(b)$。若 $L$ 上的双线性型在任一变量落入左根时取零，则唯一下降到左数值商上；特别地，对称非退化型 $B$ 的自配对在商上与 $B$ 等距同构。满足 $B(xi, xi) = d$、$B(xi, F) = 1$、$B(F, F) = 0$ 的 $(xi, F)$ 称为次数 $d$ 的相对超平面—纤维对，其正交补与 $R times R$ 的直和给出 $M$ 的正交直和分解；在 Leray–Hirsch 情形，这给出 $M_B times R tilde.equiv M$。

秩二直纹数值模 $R times R$ 中取 $C_0 = (1, 0)$、$F = (0, 1)$、$C_+ = C_0 + e F$，交形式为 $I_e((a_1, b_1), (a_2, b_2)) = -e a_1 a_2 + a_1 b_2 + b_1 a_2$。纤维平移 $(a, b) mapsto (a, b + c a)$ 在 $m - n = 2c$ 时给出等距同构，故整数情形中 $I_n$ 与 $I_m$ 等距同构当且仅当 $n - m$ 为偶数。$bb(P)^1(k) times bb(P)^1(k)$ 中的竖直直纹纤维与 $bb(P)^1(k)$ 自然双射。

设 $N$ 是 $R$-模 $V$ 的幂零自同态，$w in bb(Z)$。以核—像公式定义
$ M_k(N, w) = union.big_(p - q <= k - w) lr((op("ker") N^(p + 1) inter op("im") N^q)) ， $
其中 $p, q$ 遍历自然数。

#theorem[单值化权滤过][若 $N$ 幂零，则上述滤过递增、分离、穷尽，满足 $N(M_k) subset M_(k - 2)$，且对每个 $r in bb(N)$，$N^r$ 诱导 Hard Lefschetz 同构 $op("Gr")_(w + r)^M V tilde.equiv op("Gr")_(w - r)^M V$。反之，任何以 $w$ 为中心并满足这些条件的滤过都等于它。]

#proof[核—像公式对任意环成立；Jordan 链基给出分次上的线性等价，链长有界时即得全部公理，再与任一满足公理的滤过逐项比较得到唯一性。]

该滤过与平坦代数的基变换相容。若 $N$ 是非退化型 $B$ 的无穷小等距，则 $k + l < 2w$ 时 $M_k$ 与 $M_l$ 正交，且 $M_k^perp = M_(2w - 1 - k)$。设 $Q$ 对该滤过权正交，即 $k + l < 2w$ 时 $Q(W_k, W_l) = 0$，且 $N$ 是 $Q$ 的无穷小等距，则 $Q_r([x], [y]) = Q(x, N^r y)$ 定义 $op("Gr")_(w + r)$ 上的扭曲分次 Weil 型：其权对称符号由 $(-1)^w$ 变为 $(-1)^(w + r)$，不同的 Lefschetz 本原幂彼此正交，自反非退化时 $Q_r$ 非退化。

固定素数 $p$。$delta$-环是带有 $p$-导子 $delta : A -> A$ 的交换环，使得 $phi(x) = x^p + p delta(x)$ 是环自同态；$delta$ 与 $phi$ 交换，在 $p$-无挠环上 $delta$-结构由 $phi$ 唯一确定。元素 $d$ 称为特出的，若 $delta(d)$ 是单位；在 $(p, d)$ 含于 Jacobson 根时，$d$ 特出当且仅当 $p in (d, phi(d))$。Joyal 的截面定理断言，$delta$-环结构与第一坐标投射的环截面 $A -> W_2(A)$ 一一对应。

#theorem[余自由 $delta$-环][对任意 $delta$-环 $A$ 与交换环 $R$，与第零坐标投射复合给出自然双射 $"Hom"_delta(A, W(R)) tilde.equiv "Hom"("ring")(A, R)$；对应于 $f$ 的 $delta$-提升的第 $n$ 个 ghost 坐标为 $f(phi^[n] a)$，而 Witt 向量对环同态的函子性是 $delta$-同态。]

Witt 向量满足 $F([r]) = [r]^p$、$V(x) V(y) = V(p x y)$ 与 $(V u)^p = p^(p - 1) V(u^p)$；当 $(p)$ 含于 Jacobson 根或 $p$ 幂零时，Witt 向量是单位当且仅当第零坐标是单位。$W(R)$ 上的 $delta$-结构满足 $F(x) = x^p + p delta(x)$，$delta(x)$ 的第零坐标为 $x_1$。

广义 Cartier 除子是 $W(R)$ 上的可逆模连同到 $W(R)$ 的线性映射，其商环由像生成的理想给出；基变换由标量扩张给出，并在同构与商环上函子化。若对每个 $x$ 有 $(D(x))_0$ 在 $R$ 中幂零，且 $(D(x))_1$ 生成整个 $R$，则称 $D$ 为 Cartier–Witt 除子。

#theorem[Bhatt–Lurie $p$-幂零定理][若 $p$ 在 $R$ 中幂零，则对每个 Cartier–Witt 除子 $D$，$p$ 在商环 $W(R) slash D$ 中幂零。]

若对所有 $x$ 有 $(D(x))_0 = 0$，则称 $D$ 位于 Hodge–Tate 轨迹；此时第零坐标诱导满射 $W(R) slash D arrow.r.twohead R$。特征 $p$ 的完美环上，由 $p$ 生成的 de Rham 除子的商环同构于 $R$，自同构群同构于 Frobenius 不变的单位群。

最后，设 $G$ 为拓扑群，$Gamma$ 为其子群。若 $Gamma$ 离散且 $G slash Gamma$ 紧，则称 $Gamma$ 为余紧格；若 $Gamma$ 离散、可数并具有余体积正且有限的基本域，则称 $Gamma$ 为测度格。两者在共轭下不变。$bb(Z)$ 是 $bb(R)$ 的余紧格，Lebesgue 余体积为 $1$；$n bb(Z)$（$n != 0$）亦然，而 $lr(\{ 0 \})$ 两者皆非。