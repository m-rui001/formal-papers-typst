== 无界算子：伴随、闭值域与自伴扩张

设 $E$、$F$ 为赋范空间。定义在子空间 $D(T) subset E$ 上、取值于 $F$ 的线性映射称为偏线性映射，即无界算子；其图为 $G(T) = lr(\{ (x, T x) | x in D(T) \}) subset E times F$。若 $G(T)$ 在乘积拓扑中是闭集，则称 $T$ 闭；若 $D(T)$ 在 $E$ 中稠密，则称 $T$ 稠定。若 $G(T) subset G(S)$，称 $S$ 是 $T$ 的扩张，记作 $T <= S$。当 $G(T)$ 的闭包仍是一张图时，称 $T$ 可闭，该闭包给出闭化 $overline(T)$。

#definition[伴随算子][设 $T$ 稠定。对 $psi in F'$，若 $x mapsto psi(T x)$ 在 $D(T)$ 上连续，则由稠密性它唯一地延拓为 $E$ 上的连续线性泛函，记作 $T' psi$；这样的 $psi$ 全体构成 $D(T')$。当 $E$、$F$ 为 Hilbert 空间时，$T'$ 与 Riesz 表示一致，得到 Hilbert 伴随 $T^dagger$，由恒等式 $chevron.l T x, y chevron.r = chevron.l x, T^dagger y chevron.r$ 刻画。$T subset T^dagger$ 时称 $T$ 对称，$T = T^dagger$ 时称 $T$ 自伴。]

对偶伴随满足配对恒等式 $(T' psi)(x) = psi(T x)$，并且总是闭的；扩张关系反向：$T <= S$ 时 $S' <= T'$；其核恰为 $T$ 的值域的连续零化子；对有界算子它退化为预复合伴随。闭稠定算子的 $D(T')$ 分离 $F$ 的点；若 $F$ 自反，则由 Kato 范数稠密性定理，$D(T')$ 在 $F'$ 中范数稠密。自反性不可去：闭稠定的二进权算子 $x mapsto (2^n x_n)_n$ 从 $ell^2(bb(N))$ 到 $ell^1(bb(N))$，其对偶伴随的定义域并不范数稠密。

#lemma[Hille 定理][设 $A$ 是 Banach 空间之间的闭偏线性映射，$mu$ 为测度。若 $g$、$h$ 关于 $mu$ Bochner 可积，且对几乎处处的 $a$ 有 $(g(a), h(a)) in G(A)$，则
$ (integral g(a) dif mu, integral h(a) dif mu) in G(A) $
即 $integral g(a) dif mu in D(A)$ 且 $A(integral g(a) dif mu) = integral h(a) dif mu$。]
#proof[先对可积简单函数用线性性，再取简单函数逼近，并利用 $A$ 的闭性。]

闭性与像的可积性都不可去。闭算子的核是闭子空间；对稠定算子有 $op("ker") T^dagger = (op("ran") T)^perp$ 与 $overline(op("ran") T) = (op("ker") T^dagger)^perp$，闭稠定时还有 $op("ker") T = (op("ran") T^dagger)^perp$，而限制到核不改变伴随。Kato 闭值域定理断言：Banach 空间上的闭算子 $A$，若某个位移 $c dot I - A$ 的余核有限维，则 $A$ 的值域是闭的。

#theorem[闭值域的伴随判别][设 $T$ 是 Hilbert 空间之间的闭稠定算子，$V$ 是包含 $T$ 的值域的闭子空间。则 $T$ 的值域等于 $V$，当且仅当存在常数 $C >= 0$，使对所有 $g in V inter D(T^dagger)$ 有
$ norm(g) <= C norm(T^dagger g) $。]
#proof[必要性由开映射定理应用于 $T$ 到其闭值域上的限制得到；充分性则用核与伴随值域的正交关系把 $V$ 分解为值域与其正交补，再由稠密性消去正交补上的分量。]

对称算子的闭化仍对称，稠定可闭算子与其闭化有相同的伴随，闭稠定时 $T^(dagger dagger) = T$。自伴算子在对称算子中极大：若 $A <= B$ 且二者皆自伴，则 $A = B$。

#theorem[自伴扩张][设 $T$ 是 Hilbert 空间上的稠定对称算子。若 $T$ 有下界 $gamma$，则存在自伴扩张 $T_F$（Friedrichs 扩张），它保持下界 $gamma$ 且 $T_F subset T^dagger$；$T$ 本质自伴当且仅当 $T_F = overline(T)$。若 $H$ 为复 Hilbert 空间且 $T$ 闭，则
$ D(T^dagger) = D(T) plus.o K_+(T) plus.o K_-(T), quad K_+(T) = op("ker")(T^dagger - i I), quad K_-(T) = op("ker")(T^dagger + i I), $
该分解在图内积下正交且唯一；$T$ 自伴当且仅当两个亏子空间均为零。两个亏指数相等当且仅当 $K_+(T)$ 与 $K_-(T)$ 酉同构。]
#proof[Friedrichs 扩张由能量内积下的完备化给出，其自伴性归结为实位移 $T_F - (gamma - 1) I$ 的满射性；von Neumann 公式则是图内积 $chevron.l u, v chevron.r_T = chevron.l u, v chevron.r + chevron.l T^dagger u, T^dagger v chevron.r$ 下对 $D(T^dagger)$ 的正交分解。]

对半有界对称算子，$T$ 本质自伴当且仅当对某个实数 $mu < gamma$，位移 $T - mu I$ 的值域稠密，也当且仅当 $T^dagger$ 没有特征值 $mu$ 的非零特征向量；本质自伴算子的自伴扩张唯一，即其闭化。亏指数为 $(1,1)$ 时，全部自伴扩张由单位圆上的参数给出。

#corollary[典型算子][在 $L^2(mu)$ 上取极大定义域的乘法算子 $M_phi f = phi f$ 稠定且闭，其伴随为 $M_(overline(phi))$；当 $phi$ 几乎处处为实值时自伴，此时其谱为 $phi$ 的闭本质值域，预解式为乘以 $(z - phi)^(-1)$。序列空间上的对角算子有相应的结论。]

例：一维谐振子 $H = -dif^2/dif x^2 + x^2$ 在 Hermite 基下对角化，特征值为 $2j + 1$，故自伴，四分之一周期演化等于空间反射乘一个相位。欧氏 Laplace 算子由 Fourier 变换化为乘以 $-4 pi^2 norm(xi)^2$，自伴、谱为 $(-infinity, 0]$ 且纯绝对连续。径向 Bessel 算子 $h_0(sigma) = -dif^2/dif r^2 - r^(-1) dif/dif r + sigma r^(-2)$ 在 $L^2((0, infinity), r dif r)$ 上本质自伴当且仅当 $sigma >= 1$，否则亏指数为 $(1,1)$，自伴扩张由一个相位参数给出。闭稠定算子的 Moore–Penrose 伪逆给出最小二乘解中范数最小者，且两次取伪逆回到自身；Weyl 定理断言，两个自伴算子在某公共预解点的预解式之差为紧算子时，它们的非离散谱相同。
