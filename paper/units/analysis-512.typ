== 无界自伴算子的谱、函数演算与自伴扩张

设 $H$ 为复希尔伯特空间。$H$ 上的线性算子 $T$ 由定义域 $cal(D)(T)$ 及其上的作用给出，伴随记为 $T^dagger$，谱记为 $sigma(T)$。

#definition[点谱、连续谱与 Weyl 谱][设 $T$ 为 $H$ 上的线性算子。复数 $z$ 属于点谱 $sigma_p(T)$，若存在非零的 $x in cal(D)(T)$ 使 $T x = z x$；属于连续谱 $sigma_c(T)$，若 $z in sigma(T)$、$z in.not sigma_p(T)$ 且 $z I - T$ 的值域在 $H$ 中稠密；属于 Weyl 谱 $sigma_W(T)$，若存在标准正交序列 $(u_n) subset cal(D)(T)$ 使 $norm(T u_n - z u_n) -> 0$。三者在实轴上的截口称为实点谱、实连续谱与实 Weyl 谱。]

三者都含于 $sigma(T)$。对称算子的不同实特征值对应的特征向量两两正交，可分空间上其实点谱至多可数；自伴时 $sigma_c(T) = sigma(T) without sigma_p(T)$，有下界 $c$ 时实谱点都不小于 $c$。$ell^2(bb(N), bb(C))$ 上的对角算子 $x_n mapsto (n+1)^(-1) x_n$ 说明三者互不相同：$1$ 是孤立单特征值而不在 Weyl 谱中，$0$ 属于 Weyl 谱。

#theorem[实 Weyl 谱中的区间][设 $T$ 为可分希尔伯特空间上的自伴算子，$a < b$，且开区间 $(a, b)$ 含于实 Weyl 谱。则 $(a, b)$ 与实连续谱的交非空且不可数；若实连续谱有下界，则其下确界不超过 $a$。对下半有界的自伴算子，实 Weyl 谱的下确界同样不超过 $a$。]

#proof[实点谱至多可数，而自伴算子的实谱点若非特征值即为连续谱点，故区间中除可数多个点外都属于实连续谱；下确界的结论由区间左端可任意逼近得到。]

#theorem[无界谱定理][设 $A$ 为 $H$ 上的自伴算子。则存在 $bb(R)$ 上的投影值测度 $P_A$，使对每个非实数 $z$ 有 $ (z I - A)^(-1) = integral_(lambda in bb(R)) (z - lambda)^(-1) dif P_A(lambda) $。记对角测度为 $mu_x(E) = lr(chevron.l x, P_A(E) x chevron.r)$，则 $x in cal(D)(A)$ 当且仅当 $lambda mapsto lambda^2$ 关于 $mu_x$ 可积，此时 $ norm(A x)^2 = integral_(bb(R)) lambda^2 dif mu_x(lambda) $。]

#proof[取 Cayley 变换 $U = (A - i)(A + i)^(-1)$，把 $U$ 的谱测度沿逆 Cayley 映射推前到实轴上即得 $P_A$，再对有界函数演算的积分表示取截断极限。]

此外，$lambda in sigma(A)$ 当且仅当 $(lambda - i)/(lambda + i) in sigma(U)$，有界算子与 $A$ 交换当且仅当它与所有谱投影交换，而 $t mapsto integral e^(i t lambda) dif P_A(lambda)$ 是以 $i A$ 为生成元的强连续酉群；两个自伴算子强交换，当且仅当其 Cayley 变换、谱投影、酉群或非实预解式两两交换。

借助 $P_A$，对实 Borel 可测函数 $f$ 定义无界函数演算 $f(A)$：定义域由使 $f(lambda)^2$ 关于 $mu_x$ 可积的向量组成，其上取截断谱积分的强极限。$f(A)$ 自伴且 $norm(f(A) x)^2 = integral f(lambda)^2 dif mu_x$；恒等符号给出 $A$，几乎处处相等的符号给出同一算子，谱测度为 $P_A$ 沿 $f$ 的推前，故 $g(f(A)) = (g compose f)(A)$。

取 $f(lambda) = op("max")(lambda, 0)^p$ 得非负自伴算子 $B$ 的分数幂 $B^p$。它自伴非负，$B^1 = B$，$B^0 = I$；$p > 0$ 时 $(B^p)^q = B^(p q)$，$0 <= q <= p$ 时定义域递减。平方可迭代：$u in cal(D)(B^2)$ 当且仅当 $u$ 与 $B u$ 都在 $cal(D)(B)$ 中。若 $B$ 有正谱隙 $c$，则 $B^p$ 有谱隙 $c^p$，非正幂处处有定义，且 $norm(B^q x) <= c^(q-p) norm(B^p x)$。

#theorem[Lions 插值不等式][设 $B$ 为非负自伴算子，$alpha < beta < gamma$，$x in cal(D)(B^gamma)$。若 $B$ 有正谱隙，则 $ norm(B^beta x) <= norm(B^alpha x)^((gamma-beta)/(gamma-alpha)) norm(B^gamma x)^((beta-alpha)/(gamma-alpha)) $；没有谱隙时，同一不等式对 $0 <= alpha < beta < gamma$ 成立。]

#proof[把 $lambda^beta$ 写成 $lambda^alpha$ 与 $lambda^gamma$ 的几何插值，再对 $mu_x$ 应用 Hölder 不等式。]

$B$ 的支撑投影 $P_B((0, infinity))$ 是到 $op("ker")(B)^perp$ 上的正交投影。谱截断 $B_N = op("min")(B, N I)$ 是范数不超过 $N$ 的有界正自伴算子，关于 $N$ 单调，且 $N -> infinity$ 时 $(B_N)^p x -> B^p x$ 对每个 $x in cal(D)(B^p)$ 成立。加上有界自伴算子保持自伴性；若 $0 <= A$ 有界而 $S = B^alpha + A$，则 $norm(B^(alpha/2) h) <= norm(S^(1/2) h)$。

自伴扩张由 Cayley 变换刻画：若 $U$ 为酉算子且 $op("ker")(I - U) = 0$，则 $i (I + U)(I - U)^(-1)$ 自伴，且每个自伴算子都如此由其 Cayley 变换恢复；$T$ 被它扩张，当且仅当 $U(-i y - T y) = i y - T y$ 对所有 $y in cal(D)(T)$ 成立。正亏子空间非零的稠定算子若有自伴扩张，则有无穷多个。

#theorem[亏指数为 $(1,1)$ 时的自伴扩张][设 $T$ 为稠定闭对称算子，亏指数为 $(1,1)$，并取单位向量 $v_+ in K_+ (T)$、$v_- in K_- (T)$。对每个 $zeta in S^1$，$T^dagger$ 在 $cal(D)(T) + bb(C)(v_+ + zeta v_-)$ 上的限制是 $T$ 的自伴扩张；反之，$T$ 的每个自伴扩张都以这种方式由唯一的 $zeta$ 给出。]

#proof[由 von Neumann 分解，$cal(D)(T^dagger)$ 是 $cal(D)(T)$、$K_+ (T)$ 与 $K_- (T)$ 的直和；伴随域上的辛边界恒等式表明该限制对称当且仅当两个亏向量系数之比的模为 $1$，此时它已是自伴的。]

与自伴性相邻的是增生算子与扇形算子。$T$ 增生，指 $op("Re") lr(chevron.l x, T x chevron.r) >= 0$ 对所有 $x in cal(D)(T)$ 成立；以半角 $beta in (0, pi/2)$ 扇形，指 $op("cot")(beta) abs(op("Im") lr(chevron.l x, T x chevron.r)) <= op("Re") lr(chevron.l x, T x chevron.r)$。扇形算子增生且关于半角单调，增生而非扇形者称为极端增生；精确半角由比值 $abs(op("Im") lr(chevron.l x, T x chevron.r)) / op("Re") lr(chevron.l x, T x chevron.r)$ 的上确界的反正切给出。对稠定非负对称算子，Krein–von Neumann 扩张是预解式序极大且唯一的非负自伴扩张，它与预解式序极小的 Friedrichs 扩张重合。

强预解收敛在有界连续函数演算、截断分数幂的有界扰动及其平方根下保持；记 $U_i(t)$ 为 $T_i$ 的谱测度生成的酉群。

#theorem[紧集上的 Trotter–Kato 定理][设自伴算子族 $(T_i)$ 在某个公共预解点处强预解收敛于自伴算子 $T_0$。则对任意紧集 $K subset bb(R)$ 与紧集 $S subset H$，$norm(U_i(t) x - U_0(t) x)$ 在 $K times S$ 上一致趋于零；对 $[0, b]$ 上的连续强迫项，相应的推迟 Duhamel 卷积误差也在该区间上一致趋于零。]

#proof[定义域向量的轨道满足 $norm(U(t) u - U(s) u) <= abs(t-s) norm(T u)$，强预解收敛使定义域向量在有限时间内被一致逼近，再对紧集作有限覆盖。]

范数意义下的相应结论不成立：存在 $ell^2(bb(N), bb(C))$ 上的无界自伴算子列按范数预解收敛，而生成的酉群不按算子范数收敛。最后，若 $A$ 稠定对称、$A >= m I$ 且正亏指数不超过 $k$，则其任意自伴扩张在 $(-infinity, m)$ 上的谱投影值域维数至多 $k$，$m$ 以下没有非离散谱点。
