== 内积空间中的投影、算子分解与正则化

设 $H$ 为实或复 Hilbert 空间，$E$ 为有限维内积空间，$P_U$ 记子空间 $U$ 上的正交投影。对一列有界自同态 $(T_k)$，定义左累积乘积 $Q_0 = 1$ 与 $Q_(n+1) = T_n Q_n$；它们满足平移拼接律 $Q_(n+m) = Q_m (T_(n+k))_(k>=0) Q_n$。

#definition[旁压缩与松弛投影][连续线性自同态 $T$ 称为旁压缩，如果对每个 $x$ 有 $norm(T x) <= norm(x)$，并且 $norm(T x) = norm(x)$ 当且仅当 $T x = x$。对子空间 $U$ 与 $omega in (0, 2)$，称 $T_(U, omega) = (1 - omega) 1 + omega P_U$ 为 $U$ 上的松弛投影。]

旁压缩的不动点集是闭子空间；两个旁压缩的复合仍是旁压缩，其不动点子空间是二者不动点子空间之交。正交投影以及 $0 < omega < 2$ 时的松弛投影都是旁压缩，而对称算子若逐点固定子空间 $M$，则保持 $M^perp$ 不变。

#theorem[有限维 Amemiya–Ando 收敛定理][设 $(T_k)$ 是 $E$ 上的对称旁压缩序列，其值域有限，且每个 $T_k$ 都出现无穷多次。则 $Q_n$ 在算子范数下收敛于到公共不动点子空间 $inter.big_k op("Fix")(T_k)$ 上的正交投影。特别地，若 $(U_k)$ 是取值有限且每个子空间出现无穷多次的子空间序列，则乘积 $P_(U_(n-1)) dots P_(U_0)$ 在算子范数下收敛于 $P_(inter.big_k U_k)$。]

#proof[轨道范数 $norm(Q_n x)$ 单调下降，其极限只能在公共不动点上达到；有限维空间中算子范数收敛等价于在一组标准正交基上逐点收敛，故逐点极限可提升为算子范数极限。]

取两个子空间即得 von Neumann 交替投影定理：$(P_A P_B)^n x -> P_(A inter B) x$。若 $E$ 有限维且 $A inter B = {0}$，则 $norm(P_A P_B) < 1$，从而 $sum_(k=0)^infinity (P_A P_B)^k$ 无条件收敛于 $(1 - P_A P_B)^(-1)$，相应的交替正交补级数也在 $A$ 上无条件收敛。两个不交换的平面上的投影仍可收敛到一条直线上的秩一投影；但若去掉每个子空间出现无穷多次这一条件，或把旁压缩换成仅满足 $norm(T x) <= norm(x)$ 的对称算子，则结论不再成立。

#lemma[Douglas 分解][设 $A : E -> F$ 与 $B : E -> G$ 是完备 Hilbert 空间之间的有界算子，$c >= 0$。则以下条件等价：$norm(A x) <= c norm(B x)$ 对所有 $x$ 成立；$A^* A <= c^2 B^* B$；存在 $C : G -> F$ 使 $A = C B$ 且 $norm(C) <= c$。]

#proof[在 $op("ran") B$ 上按 $B x |-> A x$ 定义的映射是压缩的，延拓到其闭包并在 $(op("ran") B)^perp$ 上取零即得 $C$；反向蕴含由取范数直接得到。]

若只假定 $op("ran") A subset.eq op("ran") B$，右分解仍然存在，且取值于 $(op("ker") B)^perp$ 的那个分解逐点具有最小范数；值域包含关系也等价于 $norm(A^* z) <= c norm(B^* z)$ 对某个 $c$ 成立。

#corollary[块算子正性与 Schur 补][设 $mat(delim: "(", A, B^*; B, D)$ 是 $E_1 plus E_2$ 上的自伴块算子。若 $A$ 可逆，则它严格正定当且仅当 $A$ 与 Schur 补 $D - B A^(-1) B^*$ 严格正定。一般地，若 $0 <= A$ 且 $0 <= D$，则它半正定当且仅当对所有 $x, y$ 有 $norm(lr(chevron.l B x, y chevron.r))^2 <= op("Re") lr(chevron.l A x, x chevron.r) op("Re") lr(chevron.l D y, y chevron.r)$，也当且仅当 $B = sqrt(D) K sqrt(A)$ 且 $norm(K) <= 1$。]

#proposition[Morozov 偏差原则][对有界算子 $T : H -> K$、$lambda > 0$ 与 $y in K$，令 $R_lambda = (T^* T + lambda 1)^(-1) T^*$，并记残差范数 $r(lambda) = norm(T R_lambda y - y)$。则 $r$ 在 $(0, infinity)$ 上连续且单调不减，当 $lambda -> 0^+$ 时趋于 $norm(P_((op("ran") T)^perp) y)$。因此，只要 $norm(P_((op("ran") T)^perp) y) < r < norm(y)$，就存在唯一的 $lambda > 0$ 使 $r(lambda) = r$。]

#proof[残差可写成 $-lambda (T T^* + lambda 1)^(-1) y$，故其范数由预解式的单调性得到单调性；两端极限给出值域的连续性，严格单调当且仅当 $T^* y != 0$，于是由介值性得唯一解。]

其余结果沿同一思路展开：正交基之间的过渡矩阵是酉矩阵，两组基的互相干度给出展开支集的乘法与加法不确定性原理；Bessel 族的综合算子由有限和不等式刻画，紧自伴算子的有界谱函数演算在特征值上逐点作用；主角度的交错、Gårding 型变分理论与连续融合框架的可测性则分别给出子空间几何、变分问题与框架的相应版本。
