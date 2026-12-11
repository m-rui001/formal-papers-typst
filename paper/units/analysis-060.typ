== 圆盘上的边界极限、边界 Schwarz 不等式与解析函数空间

记 $bb(D)$ 为开单位圆盘，$partial bb(D)$ 为单位圆周，$hat(bb(C))$ 为扩充复平面。对曲线 $gamma : [0,1) -> hat(bb(C))$，$t -> 1^(-)$ 时 $gamma(t)$ 的聚点集称为它的着陆集。

#definition[着陆集与可达边界点][曲线 $gamma$ 的着陆集为 $L(gamma) = lr(\{ v in hat(bb(C)) | exists t_n arrow.r 1^(-), gamma(t_n) -> v \})$；若 $L(gamma) = lr(\{v\})$，则称 $gamma$ 着陆于 $v$。集合 $U$ 的边界点 $v$ 称为可达的，若存在连续曲线 $gamma : [0,1) -> U$ 着陆于 $v$。]

着陆集总是闭且非空；当 $gamma$ 在 $[0,1)$ 上连续时它还连通。对 $xi in partial bb(D)$、$0 < alpha < pi/2$、$rho > 0$，Stolz 角是 $S(alpha,rho,xi) = lr(\{ z in bb(D) | abs(op("arg")(1 - z/xi)) < alpha and 1 - rho < norm(z) \})$，与内切圆盘相交不改变它所确定的趋近滤子；上半平面的对应物由条件 $0 < op("Im") w < rho$ 与 $abs(op("Re") w - x) < tan(alpha) op("Im") w$ 给出。以闭圆盘中的点 $p$ 为基点，用 Möbius 对合 $phi_p (z) = (p - z)/(1 - bar(p) z)$（当 $norm(p) < 1$）或把 $p$ 送到无穷远的 Cayley 变换（当 $norm(p) = 1$）取原像，即得广义径向线段与广义 Stolz 角。它们是道路连通的，并且有相交引理：存在 $xi_0$ 的边界邻域，使其中每个边界点 $xi != p$ 的广义径向线段都与 $xi_0$ 处的广义 Stolz 角相交。

设 $h : bb(D) -> hat(bb(C))$。若 $r -> 1^(-)$ 时 $h(r xi) -> v$，称 $h$ 在 $xi$ 有径向极限 $v$；若 $h$ 沿任一 Stolz 角趋于 $v$，称 $h$ 在 $xi$ 有角极限 $v$。角极限蕴含径向极限，且以任意基点定义的广义 Stolz 角给出同一个概念；极限函数与极限存在点集都是 Borel 可测的。

#theorem[Lindelöf 边界定理][设 $f$ 在 $bb(D)$ 上全纯且有界，$gamma : [0,1) -> bb(D)$ 为连续曲线并着陆于 $xi in partial bb(D)$。若 $f$ 沿 $gamma$ 收敛于 $v$，则 $f$ 在 $xi$ 有角极限 $v$，特别地有径向极限 $v$。]

#proof[相交引理把曲线的末端段与 $xi$ 处的径向线段同时置于一个广义 Stolz 角内，再由有界全纯函数的增长控制推出沿该角的收敛。]

设 $f$ 为 $bb(D)$ 的全纯自映射且 $f(0) = 0$。经典 Schwarz 引理给出 $norm(f'(0)) <= 1$，等号当且仅当 $f$ 是旋转 $z arrow.r.bar e^{i alpha} z$。若 $g$ 把 $bb(D)$ 全纯地映入闭圆盘，则 $norm(g(z)) <= (norm(z) + norm(g(0)))/(1 + norm(g(0)) norm(z))$，并有相应的下界；对保持原点的 $f$，Osserman 的锐化形式为 $norm(f(z)) <= norm(z) (norm(z) + norm(f'(0)))/(1 + norm(f'(0)) norm(z))$。线性分式自映射 $G_a (z) = (z + a)/(1 + a z)$ 把同心圆盘 $B(0,r)$ 映成圆心为 $a(1 - r^2)/(1 - a^2 r^2)$、半径为 $r(1 - a^2)/(1 - a^2 r^2)$ 的 Apollonius 圆盘。

#theorem[Osserman 边界 Schwarz 引理][设 $f$ 为保持原点的全纯自映射，$b in partial bb(D)$，$norm(f(b)) = 1$，且 $f$ 在 $b$ 处沿圆盘有复导数。则 $norm(f'(b)) >= 2/(1 + norm(f'(0)))$；若 $f$ 不是旋转，则 $norm(f'(b)) > 1$，而 $norm(f'(b)) = 1$ 当且仅当 $f$ 是旋转。]

#proof[对差商 $f(z)/z$ 在 $b$ 处应用 Schwarz–Pick 型估计，并结合角导数的实性恒等式 $b h'(b)/h(b) = norm(h'(b))$。]

不等式是锐的：极值映射 $f_a (z) = z (z + a)/(1 + a z)$ 在正实轴上取等，指定边界点与目标点的变体亦然。若 $f$ 的 Taylor 系数 $a_0, dots, a_(k-1)$ 全为零，则 $f(z) = z^k g_k (z)$，$norm(a_k) <= 1$，且 $norm(a_k) = 1$ 当且仅当 $f(z) = e^{i alpha} z^k$，否则 $norm(f(z)) < norm(z)^k$；锐化的内部不等式为 $norm(f(z)) <= norm(z)^k (norm(z) + norm(a_k))/(1 + norm(a_k) norm(z))$，边界点处有相应的高阶锐化下界，等号 $norm(f'(b)) = k$ 只在单项式情形出现；特别地 $f'(0) = 0$ 时 $norm(f'(b)) >= 2$。

若全纯自映射 $f$ 连续延拓到半角为 $alpha$ 的圆弧 $A_alpha$，并把它映入半角为 $beta$ 的圆弧 $A_beta$，其中 $0 < alpha, beta < pi$，则 $norm(f'(1)) <= tan(alpha/2)/tan(beta/2)$；恒等映射在 $alpha = beta$ 时取等。若保持原点的 $f$ 在 $1$ 处的角导数为 $c$ 且 $f(1) = 1$，则 $norm(f'(0) - c^(-1)) <= 1 - norm(c)^(-1)$，极值族 $g_a (z) = z (1 - bar(a))/(1 - a) (z - a)/(1 - bar(a) z)$ 取等。Mercer 的二阶估计为 $norm(f''(0)/2) <= 1 - norm(f'(0))^2$，Dubinin–Mercer 的二阶边界不等式则用原点处的导数给出边界导数的下界。

设 $S subset bb(C)$。系数取自 $S$、常数项非零的幂级数在 $bb(D)$ 内的零点集记作 $Sigma_S$，常数项为 $1$ 时记作 $Sigma_S^1$，只取有限多项式时记作 $Sigma_S^(op("fin"))$。当 $S$ 有界时，这类级数在 $bb(D)$ 内绝对收敛并定义全纯函数，且若 $norm(p_j) <= M$、$norm(z) <= R < 1$，则余项的模不超过 $M R^(n+1)/(1 - R)$。零点集 $Sigma_S$ 在非零数乘下不变；若 $-S = S$ 则它关于取负不变，若 $S$ 中元素全为实数则它关于共轭不变。当 $S$ 紧且不含 $0$ 时，$Sigma_S$ 与每个闭子圆盘的交是紧集；对有限字母表，Hurwitz 定理给出 $Sigma_S = bb(D) inter op("cl")(Sigma_S^(op("fin")))$。

#theorem[Bousch 外环定理][对每个满足 $1/sqrt(2) <= norm(z) < 1$ 的 $z$，存在系数取自 $lr(\{-1, 0, 1\})$、常数项为 $1$ 的幂级数，它在 $z$ 处收敛并取零值。]

设 $S$ 有限且 $1 in S$。在顶点集 $S$ 上定义 Nakajima 图：相异的两点 $a, b$ 相邻，当且仅当对所有 $s in S$ 有 $(a - b) s in Delta S$。沿图中的边可构造逐块递归的系数序列，使两个幂级数之差分解出公因子；结合前缀柱集上的单色性原理，得到下面的判别。

#theorem[Nakajima 连通性判别][若 $S$ 有限、$1 in S$ 且 Nakajima 图连通，则 $Sigma_S^1$ 局部连通；若此外 $Sigma_S^1$ 含有某个外环 $lr(\{ z | L < norm(z) < 1 \})$，则 $Sigma_S^1$ 连通。]

#proof[由 Hurwitz 定理，多项式零点可逼近幂级数零点；沿图的边作系数替换可在保持零点的前提下把一个前缀柱集变到相邻柱集，于是既开又闭的集合只能是空集或整个柱集。]

设 $mu$ 为 $bb(R)$ 上的有限 Borel 测度，$mu_n = integral_(t in [0,1)) t^n dif mu(t)$。矩序列非负、递减且不超过 $mu([0,1))$；对 Lebesgue 测度有 $mu_n = 1/(n+1)$。

#proposition[广义 Cesàro 型算子的展开][对有限测度 $mu$ 与全纯函数 $f(z) = sum_(k >= 0) a_k z^k$，算子 $(C_mu f)(z) = integral_(t in [0,1)) f(t z)/(1 - t z) dif mu(t)$ 在 $bb(D)$ 上全纯且线性，并满足 $(C_mu f)(z) = sum_(n >= 0) mu_n (sum_(k=0)^n a_k) z^n$。]

#proof[在积分号下求导，或把被积函数展开为几何级数后逐项积分。]

最后，设 $X$ 是由 $bb(D)$ 上全纯函数组成的复 Banach 空间，且逐点求值 $f arrow.r.bar f(z)$ 连续；Bloch、Dirichlet、加权 Bergman 与解析 Besov 空间都是这样的圆盘解析 Banach 空间。若 $Z$ 为复 Banach 空间，$L : Z -> X$ 为线性映射，其图在逐点收敛意义下闭，则 $L$ 自动连续；两个这样的空间若包含同一批函数，则拓扑同构。有界族在紧子集上一致有界，有界序列可抽取局部一致收敛的子列。由此得到紧性判别：若 $T : Y -> X$ 为有界线性算子，把范数有界且逐点收敛于零的序列映为范数零列，则 $T$ 是紧算子；局部一致收敛的版本亦然。
