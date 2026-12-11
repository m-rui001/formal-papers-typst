== 非阿基米德 Monge–Ampère 变分原理与分层 Lefschetz 理论

设 $R$ 为交换环，$E$ 与 $F$ 为 $R$-模，$B : E^(n+1) -> R$ 为对称的 $(n+1)$ 重线性配对，$iota : F -> E$ 为线性嵌入。将 $iota f$ 视为竖直方向的类，对 $L_1, dots, L_n in E$ 令 $"MA"_(B, iota)(L_1, dots, L_n)(f) = B(iota f, L_1, dots, L_n)$。固定基类 $L_0$ 并记 $L_phi = L_0 + iota phi$，则 $f |-> B(iota f, L_phi, dots, L_phi)$ 是 $phi$ 的纯 Monge–Ampère 算子。布尔立方体极化公式表明，当 $R$ 为 $bb(Q)$-代数时，对角算子 $x |-> B(x, dots, x)$ 决定整个混合算子。把两个竖直类放入配对得到竖直 Dirichlet 形式 $cal(D)(f, g) = -B(iota f, iota g, D_1, dots, D_m)$；在线性有序域上它若半正定，则满足 $cal(D)(f, g)^2 <= cal(D)(f, f) cal(D)(g, g)$。

#definition[Monge–Ampère 能量与 Aubin–Mabuchi 泛函][设 $R = bb(R)$。令
$ cal(E)(phi) = frac(1, n+1) sum_(j=0)^n B(iota phi, L_phi, dots, L_phi, L_0, dots, L_0), $
其中后 $n$ 个槽位恰有 $j$ 个取 $L_phi$；并令
$ I(phi, psi) = "MA"(psi)(phi - psi) - "MA"(phi)(phi - psi), quad J(psi, phi) = I(phi, psi) - (cal(E)(phi) - cal(E)(psi)). $
称 $C subset.eq F$ 竖直半正定，若把 $L_(phi_1), dots, L_(phi_n)$（$phi_i in C$）的任一槽位换成任意竖直类时配对仍非负。]

#theorem[变分原理][在凸的竖直半正定集 $C$ 上，能量 $cal(E)$ 是凹函数，且对 $phi, psi in C$ 有
$ frac(1, n+1) I(phi, psi) <= J(psi, phi) <= frac(n, n+1) I(phi, psi). $
若 $F$ 本身竖直半正定，则对线性泛函 $nu : F -> bb(R)$，方程 $"MA"(phi) = nu$ 等价于 $phi$ 使 $cal(E) - nu$ 取最大值。]
#proof[先由齐次恒等式 $(n+1) cal(E)(phi) = B(L_phi, dots, L_phi) - B(L_0, dots, L_0)$ 与余圈公式 $cal(E)(phi) - cal(E)(psi) = cal(E)_(L_psi)(phi - psi)$ 算出沿 $phi + t v$ 的方向导数，再对 $t$ 积分得到两侧估计。$n >= 1$ 时 Aubin–Mabuchi 能量为零推出 $phi$ 唯一，即 Calabi 唯一性。]

在拓扑一侧，设 $E$ 为 $n$ 维实赋范空间。紧集 $K subset.eq E$ 有基本类 $[K] in H_n(E, E without K; bb(Q))$，它沿开嵌入的切除同构拉回，并对包含关系相容。$bb(Q)$-系数下相对 Kronecker 映射是双射，因此开嵌入于 $E$ 的空间在高于 $n$ 的次数上紧支上同调与奇异同调皆为零。

#theorem[开集上的 Poincaré 对偶][设 $j : X arrow.r.hook E$ 为开嵌入，$p + q = n$。以基本类作帽积再对紧集 $K subset.eq X$ 取直极限，得到的映射 $H_c^p(X; bb(Q)) -> H_q(X; bb(Q))$ 是同构，并且对开嵌入的零延拓自然。]
#proof[当像为凸集时，由相对 Kronecker 映射与上述消灭即得。一般开集取凸开覆盖，用紧支上同调的 Mayer–Vietoris 长正合列和邻域上同调的五引理粘合。]

把 $E$ 紧化为球面 $S(E) = lr(\{ (v, t) in E times bb(R) | norm(v)^2 + t^2 = 1 \})$，其上 $infinity = (0, 1)$ 是无穷远点，$Z subset.eq E$ 的单点紧化记作 $overline(Z)$。对开集 $U subset.eq E$，当 $p + 2 <= n$ 时邻域上同调 $cal(H)^p(S(E); overline(U^c), {infinity})$ 与 $H_c^(p+1)(U; bb(Q))$ 同构，这就是 Alexander 对偶；它把相对同调的消灭翻译成邻域上同调的消灭。

#theorem[光滑避让与相对同调消灭][若闭集 $Z subset.eq E$ 可被可数多个 $bb(R)^m$ 的子集在可微映射下的像覆盖，则当 $m + q < n$ 时，对任意开集 $O subset.eq E$ 与任意系数环 $R$ 有 $H_q(O, O without Z; R) = 0$；当 $m + 2 <= n$ 时 $E without Z$ 道路连通。]
#proof[这样的像的 Lebesgue 测度为零，故一般位置的锥可以避开 $Z$。先对凸开集证明，再对有限个凸开集之并用 Mayer–Vietoris 序列，最后过渡到任意开集。]

#proposition[紧半代数集的三角剖分][紧半代数集 $S subset.eq bb(R)^n$ 连同有限多个闭半代数子集 $T_j$ 有有限单纯三角剖分，使每个 $T_j$ 恰为某个子复形的实现。特别地，复射影空间连同有限多个射影代数零点集可以同时三角剖分。]
#proof[对环境维数归纳。取适应的柱状代数分解，用拟单项线性切变使多项式首项非退化，再逐胞腔提升底部的三角剖分：截面胞腔用闭单纯形上的径向锥映射，扇形胞腔用两条连续根函数之间的夹带上的锥映射，并沿边界子复形作单锥粘接。]

最后，Lefschetz 型结论由两条性质刻画。设 $N$、$d$ 为自然数。真映射 $j : X -> Y$ 满足补 Lefschetz 性质，若 $k + 1 < N$ 时 $j^* : H_c^k(Y; bb(Z)) -> H_c^k(X; bb(Z))$ 为双射；连续映射 $f : X -> Y$ 满足截面维数 $d$ 的截面 Lefschetz 性质，若 $d <= N$ 且 $k < d$ 时 $f_* : H_k(X; bb(Z)) -> H_k(Y; bb(Z))$ 为双射。

#theorem[Lefschetz 性质的后果与中维尖锐性][若 $j$ 满足补 Lefschetz 性质且 $H_c^k(Y; bb(Z)) = 0$（$k + 1 < N$），则 $H_c^k(X; bb(Z)) = 0$。若 $f$ 满足截面 Lefschetz 性质，则 $k < d$ 时 $op("ker")(f_*) = 0$，$2r < d$ 时偶次同调类由其像决定，相应拓扑对的相对同调在 $k < d$ 时为零。对闭浸入 $i : T arrow.r.hook Y$，解析化给出正合列
$ H_(k+1)(Y^("an"), T^("an"); bb(Z)) -> H_k(T^("an"); bb(Z)) -> H_k(Y^("an"); bb(Z)), $
故当前一个相对同调为零时，$H_k(T^("an"); bb(Z))$ 的任一基的像线性无关。]
#proof[前三条由长正合列与双射性直接读出；相对丰沛性在爆破与射影丛上的统一扭转保证解析化保持所需的分离性。光滑二次曲面 $bb(C)bb(P)^1 times bb(C)bb(P)^1 arrow.r.hook bb(C)bb(P)^3$ 同时满足两种性质，但二次同调的推前为 $(a, b) |-> a + b$ 而非单射，说明中维情形不能改进。]
