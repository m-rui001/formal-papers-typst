== 幂等三角多项式的集中性与平面调和映射

设 $bb(T) = bb(R) / bb(Z)$ 为加法圆群，$e_n(x) = e^(2 pi i n x)$ 为其特征标，$hat(f)(n)$ 记可积函数 $f$ 的第 $n$ 个 Fourier 系数。称 $g$ 是 $f$ 的 Fourier 优函数，若二者都可积，且对每个 $n in bb(Z)$，$hat(g)(n)$ 为实数并满足 $norm(hat(f)(n)) <= hat(g)(n)$。这一关系对逐点共轭封闭；$f$ 是自身的优函数，当且仅当它可积且全部 Fourier 系数为非负实数。在连续函数类中优关系对乘积与正整数次幂封闭，在平方可积类中对乘积封闭。

#definition[幂等三角多项式与频率间隙][对有限集 $S subset bb(Z)$，令 $E_S(x) = sum_(n in S) e_n(x)$，称为频率集为 $S$ 的幂等三角多项式。若有限集 $H subset bb(N)$ 满足 $k, k' in H$ 且 $k < k'$ 时恒有 $k + N < k'$，则称 $H$ 的频率间隙严格大于 $N$。]

$E_S$ 的 Fourier 系数恰为 $S$ 的特征函数，故 $integral_(bb(T)) norm(E_S(x))^2 dif x = |S|$。间隙条件等价于对任意相异的 $k, k' in H$ 有 $N < norm(k - k')$；当 $N < nu$ 时，伸缩 $h |-> nu h$ 把任意有限集变为间隙严格大于 $N$ 的频率集。单侧 Taylor 幂等式 $T_H(x) = sum_(h in H) e_h(x)$ 具有同样的系数与 Parseval 恒等式。

#theorem[McGehee–Pigno–Smith 下界][设 $n_0 < ... < n_(N-1)$ 为严格递增的整数，$c_0, ..., c_(N-1) in bb(C)$，则
$ frac(1, 80) sum_(j=0)^(N-1) norm(c_j) / (j + 1) <= integral_(bb(T)) norm(sum_(j=0)^(N-1) c_j e_(n_j)(x)) dif x. $]

#proof[把指数和按频率次序分层，并配以只含有限个频率的辅助三角多项式作对偶配对；分部求和使第 $j$ 个系数以权重 $1/(j+1)$ 出现，其余项由频率的严格递增性控制。]

记 $H_(12) = lr(\{ h_1 + q h_2 | h_1 in H_1, h_2 in H_2 \})$。

#theorem[Taylor 间隙幂等式的乘积伸缩][设 $H_1, H_2 subset bb(N)$ 有限，$H_1$ 的元素均小于 $M$，$H_2$ 的频率间隙严格大于 $N$，且 $M <= q (N + 1)$。则 $T_(H_1)(x) T_(H_2)(q x) = T_(H_(12))(x)$，且 $|H_(12)| = |H_1| |H_2|$；若 $H_1$ 的间隙严格大于 $G$ 且 $M + G <= q (N + 1)$，则 $H_(12)$ 的间隙也严格大于 $G$。]

#proof[展开乘积得到频率集 $H_(12)$；间隙条件保证 $(h_1, h_2) |-> h_1 + q h_2$ 单射，故无频率抵消，基数与间隙的结论随之而来。]

转向平面调和映射。开圆盘上的复值调和映射可唯一写成 $f = h + overline(g)$，其中 $h, g$ 解析且 $g$ 在圆心取零。记 $partial_z f$ 与 $partial_(overline(z)) f$ 为 Wirtinger 导数，$J_f$ 为复 Jacobi 行列式。

#definition[伸长模量与保向性][称 $Lambda_f(z) = norm(partial_z f(z)) + norm(partial_(overline(z)) f(z))$ 为 $f$ 在 $z$ 处的最大方向伸长模量。称 $f$ 在 $U$ 上保向，若对每个 $z in U$ 有 $norm(partial_(overline(z)) f(z)) < norm(partial_z f(z))$。]

保向性等价于 $J_f(z) > 0$；在分解 $f = h + overline(g)$ 下等价于 $norm(g'(z)) < norm(h'(z))$。

#theorem[Lewy 定理与调和双射的光滑性][设 $f$ 在 $z_0$ 处调和，则 $f$ 在 $z_0$ 处局部单叶当且仅当 $J_f(z_0) != 0$。若调和映射把开集 $U$ 双射到开集 $V$，则 $J_f$ 在 $U$ 上处处非零，且 $f$ 与其逆都是光滑的。]

#proof[正向由反函数定理给出；反向即 Lewy 定理：$J_f$ 在一点为零时两个 Wirtinger 导数的模相等，映射沿某个方向局部退化。]

若在半径 $R$ 的圆盘上 $abs(norm(h'(0)) - norm(g'(0))) >= lambda$ 且 $norm(h''(z)) + norm(g''(z)) <= L$，则径向微积分基本定理给出弦距下界：当 $L s < lambda$ 时 $f$ 在半径 $s$ 的圆盘上单叶；当 $2 L s <= lambda$ 时更有 $(lambda / 2) norm(z_1 - z_2) <= norm(f(z_1) - f(z_2))$。

#theorem[Colonna 调和 Schwarz–Pick 不等式][设 $h, g$ 在单位圆盘上解析，且对 $norm(w) < 1$ 有 $norm(h(w) + overline(g(w))) <= C$，则对每个 $norm(z) < 1$，
$ (1 - norm(z)^2) (norm(h'(z)) + norm(g'(z))) <= 4 C / pi. $]

#proof[先对实部有界的全纯函数建立带状域的 Schwarz–Pick 不等式，再与圆盘自同构复合并取极限即得。]

同心圆盘的 Cauchy 二阶导估计与上述判据相结合，给出经典 Bloch 定理：单位圆盘上满足 $norm(f'(0)) >= 1$ 的全纯函数含有半径 $3/128$ 的单叶圆盘。Landau 定理给出精确半径：若 $f(0) = 0$、$f'(0) = 1$ 且 $norm(f(z)) < M$，则 $f$ 在半径 $r_0(M) = 1 / (M + sqrt(M^2 - 1))$ 的圆盘上单叶，其像包含半径 $M r_0(M)^2$ 的圆盘，极值函数为 $E_M(z) = M z (1 - M z) / (M - z)$。

其余方向的结果概括如下。Clunie–Sheil-Small 剪切定理把保向调和映射的单叶性与方向凸性化归为解析组合 $h + lambda g$（$norm(lambda) = 1$）的相应性质。保向调和映射的第二复膨胀系数 $omega_f = overline(partial_(overline(z)) f) / partial_z f$ 是全纯的，若 $partial_(overline(z)) f(0) = 0$，则 $norm(omega_f(z)) <= norm(z)$。Radó 覆盖定理断言开圆盘上的单叶调和映射必遗漏一个复值。以调和球面导数 $Lambda_f(z) / (1 + norm(f(z))^2)$ 的局部一致有界为判据，可得调和映射的 Montel 型选择定理与保向的 Hurwitz 定理。局部单叶调和映射的预 Schwarz 导数 $partial_z J_f / J_f$ 与 Schwarz 导数在非退化实线性后置复合下不变。稳定调和单叶映射满足系数界 $norm(a_n) + norm(b_n) <= n$ 与增长界 $norm(z) / (1 + norm(z))^2 <= norm(f(z)) <= norm(z) / (1 - norm(z))^2$。$K$-拟共形调和自映射的边界映射是双 Lipschitz 的，而 $(K, K')$-椭圆映射由 $norm(D f)^2 <= K J_f + K'$ 刻画。
