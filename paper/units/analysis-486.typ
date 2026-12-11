== Hilbert C\*-模上的可伴随算子、闭值域与分解

设 $A$ 为 C\*-代数，$E$、$F$ 为 $A$ 上的完备 Hilbert C\*-模，其取值于 $A$ 的内积记为 $chevron.l x, y chevron.r_A$。复线性映射 $T: E -> F$ 称为可伴随的，如果存在复线性映射 $T^*: F -> E$ 使
$ chevron.l T x, y chevron.r_A = chevron.l x, T^* y chevron.r_A quad (x in E, y in F) $。
此时 $T^*$ 唯一，称为 $T$ 的伴随。$E$ 上的可伴随自同态构成 C\*-代数，记作 $"End"_A(E)$；取 $A = bb(C)$ 即回到 Hilbert 空间上的有界算子。

#definition[谱序][在 $"End"_A(E)$ 中，$T >= 0$ 指存在 $S$ 使 $T = S^* S$，由此生成的偏序称为谱序。代数 $A$ 本身带有 C\*-代数的谱序。]

谱序可以完全由内积读出，因而序的论证可以逐点进行。

#proposition[序的内积判别][对 $S, T in "End"_A(E)$，有 $S <= T$ 当且仅当 $chevron.l x, S x chevron.r_A <= chevron.l x, T x chevron.r_A$ 对一切 $x in E$ 成立。特别地，$T >= 0$ 当且仅当每个 $chevron.l x, T x chevron.r_A$ 为正；标量界有同样的形式，$r <= T$ 当且仅当 $r chevron.l x, x chevron.r_A <= chevron.l x, T x chevron.r_A$ 对一切 $x$ 成立，上界 $T <= r$ 同理。两个可交换正算子的乘积仍为正；与 $C$、$C'$ 都可交换的算子也与 $(C C')^(1/2)$ 可交换，正可逆元与其平方根之积可逆。在 $A$ 中，共轭保持正性，且若 $0 <= u$、$0 <= v$、$0 <= mu$ 并对所有 $a in A$ 有 $norm(a u a^*) <= mu norm(a v a^*)$，则 $u <= mu v$。]

#proof[正向由正元的平方根表示与内积的 C\*-等式得到；反向对 $T - S$ 作连续函数演算。共轭情形先用平方根表示证明 $a u a^*$ 为正，再把范数控制化为序控制。]

对子集 $S subset E$，$S^perp$ 是与 $S$ 中每个向量都正交的向量所成的闭子模。子模 $M$ 称为正交可补的，如果每个 $x in E$ 都能写成 $x = m + n$，其中 $m in M$、$n in M^perp$。这一分解是下面判据的基础。

#theorem[Arambašić 满射性判据][设 $T: E -> F$ 可伴随。则 $T$ 满射当且仅当存在 $c > 0$ 使 $norm(T^* y) >= c norm(y)$ 对一切 $y in F$ 成立，也当且仅当存在 $m > 0$ 使 $chevron.l y, T T^* y chevron.r_A >= m chevron.l y, y chevron.r_A$ 对一切 $y$ 成立。把 $T$ 换成 $T^*$，得到 $T^*$ 满射与 $T$ 的双侧范数界、双侧内积界等价；自伴情形因此也由这两组双侧界刻画。]

#proof[满射时 $T^*$ 的下界由开映射定理给出；反之，$T^*$ 的下界迫使 $T$ 的值域闭且正交补为零。]

作为直接推论：若 $T$ 有下界，即存在 $c > 0$ 使 $norm(T x) >= c norm(x)$，则 $T^* T$ 在 $"End"_A(E)$ 中可逆，并且
$ norm((T^* T)^(-1))^(-1) <= T^* T <= norm(T)^2 $；
单射且值域闭时同样如此。$T$ 满射则 $T T^*$ 可逆。自同态 $U in "End"_A(E)$ 可逆当且仅当 $U$ 为双射；若 $U$ 与 $U^*$ 都单射且 $U$ 的值域闭，则 $U$ 可逆。值域稠密的可伴随映射，其伴随必为单射。

#theorem[闭值域与 Douglas 分解][设 $S: E -> F$ 可伴随且值域闭。则存在正交投影 $P in "End"_A(F)$，$P^2 = P = P^*$，使 $"ran" P = "ran" S$，并且 $"ran" S^*$ 在 $E$ 中闭且正交可补。对任意可伴随的 $T: G -> F$，以下条件等价：$"ran" T subset.eq "ran" S$；存在可伴随的 $D: G -> E$ 使 $T = S D$；存在 $lambda > 0$ 使 $T T^* <= lambda S S^*$；存在 $mu > 0$ 使 $norm(T^* y) <= mu norm(S^* y)$ 对一切 $y$ 成立。]

#proof[值域闭时 $S S^*$ 在 $"ran" S$ 上可逆，用连续函数演算构造支撑在该子模上的投影；分解先由算子控制构造压缩的 $D$，再验证它可伴随。]

#definition[ℓ² 直和与 L² 模][设 $I$ 为任意指标集。$ell^2(I, E)$ 由使 $i mapsto chevron.l x_i, x_i chevron.r_A$ 在 $A$ 中无条件可和的族 $(x_i)_(i in I)$ 组成，内积逐项相加，$chevron.l x, y chevron.r_A = sum_(i in I) chevron.l x_i, y_i chevron.r_A$；所得模完备，且每个元素按坐标展开为无条件收敛级数。对测度空间 $(Omega, mu)$，在平方可积函数空间上以内积 $integral chevron.l f(omega), g(omega) chevron.r_A dif mu(omega)$ 得到预 Hilbert C\*-模，其完备化记作 $L^2_A(Omega, E, mu)$；当 $A = bb(C)$ 时它与通常的 $L^2$ 空间等距同构。]

若可伴随算子族 $(R_i)_(i in I)$ 满足 Bessel 型条件 $sum_(i in I) chevron.l R_i x, R_i x chevron.r_A <= C chevron.l x, x chevron.r_A$，则分析算子 $R: E -> ell^2(I, F)$，$R x = (R_i x)_i$ 可伴随，其伴随与框架算子由无条件级数给出：
$ R^* y = sum_(i in I) R_i^* y_i, quad R^* R x = sum_(i in I) R_i^* R_i x $。
可测算子族在测度空间上有平行的叙述，把求和换成积分即可。

#example[判据的尖锐性][取 $A = bb(C)$，$E = bb(C)$，$F = bb(C)^2$。等距嵌入 $z mapsto (z, 0)$ 满足 $m = M = 1$ 的双侧范数界与内积界，却不满射；坐标投影 $(z_1, z_2) mapsto z_1$ 满射，却不满足任何下界。因此满射性不能只靠双侧界判定，必须区分 $T$ 与 $T^*$。在非标量的 $A$ 上，$L^2$ 模的范数可以严格小于 Bochner 意义下的 $L^2$ 范数。]
