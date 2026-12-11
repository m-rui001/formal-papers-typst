== 多复变函数论中的若干专题

设 $E$、$F$ 为有限维复赋范空间，$D subset E$ 为开集。

#theorem[Radó 定理][若 $f : E -> F$ 在 $D$ 上连续，并在 $D without f^(-1)(lr(\{0\}))$ 上复可微，则 $f$ 在 $D$ 上处处复可微，因而全纯。]

#proof[零点集之外的微分信息通过局部估计传到零点：一元情形用积分表示，一般情形沿过零点的复直线切片并用有限维性拼接。]

若 $D$ 连通且 $f$ 在某个非空开子集上恒为零，则 $f$ 恒为零。连续性不可省去：在原点补零的 $z |-> z^(-1)$ 在非零点集上全纯却不连续。

设 $iota$ 为有限指标集。$bb(C)^iota$ 的子集称为 Reinhardt 集，若成员关系只依赖各坐标的模；称为完全 Reinhardt 集，若减小任一坐标的模仍留在集合中；称为对数凸的，若其对数轮廓 $cal(L)(S) = lr(\{ x in bb(R)^iota | (e^(x_i))_i in S \})$ 为凸集。

#definition[对数凸包][开集 $U$ 的开完全对数凸 Reinhardt 包是 $hat(U) = lr(\{ z | exists x in op("conv")(cal(L)(U)), forall i, norm(z_i) < e^(x_i) \})$。]

当 $U$ 开且为完全 Reinhardt 集时，$cal(L)(hat(U)) = op("conv")(cal(L)(U))$，且 $U subset W$ 当且仅当 $hat(U) subset W$，其中 $W$ 为完全 Reinhardt 且对数凸的集合。开单位球等于自身的对数凸包，而 Hartogs 的 L 形域 $lr(\{ z | norm(z_0) < R and norm(z_1) < r \}) union lr(\{ z | norm(z_0) < r and norm(z_1) < R \})$（$0 < r < R$）不是对数凸的。

紧集 $K subset X$ 称为 $X$ 的解析边界，若每个在 $X$ 的邻域上全纯的函数都在 $K$ 上达到它在 $X$ 上的最大模；$X$ 的 Shilov 边界是所有解析边界的交。当 $X$ 紧时，其 Shilov 边界仍是解析边界，并包含于每个解析边界，故全纯函数在 Shilov 边界上与在 $X$ 上的最大模相同。闭单位圆盘的 Shilov 边界是单位圆周，闭单位多圆盘的是单位多环面。

设 $B_n$ 与 $S_n$ 分别为 $bb(C)^n$ 的开单位球与单位球面。$B_n$ 上的归一化体积测度与 $S_n$ 上旋转不变的归一化面积测度都是概率测度，都在复线性等距下不变；球面矩可精确求出：$ integral_(S_n) norm(xi_0)^(2 k) dif sigma = k! (n-1)! / (k+n-1)! $。

对 $a in B_n$，球自同构 $phi_a$ 是对合且是 $B_n$ 的双全纯自映射，满足 $ 1 - norm(phi_a(z))^2 = (1 - norm(a)^2)(1 - norm(z)^2) / norm(1 - lr(chevron.l a, z chevron.r))^2 $；有限维时，$B_n$ 的全纯自同构都是酉变换与某个 $phi_a$ 的复合。全纯自映射压缩伪双曲距离 $norm(phi_w(z))$，固定原点时满足 $norm(psi(z)) <= norm(z)$，Hardy 均值 $r |-> integral_(S_n) norm(h(r xi))^p dif sigma$ 对 $p > 0$ 单调不减。

全纯函数 $f$ 的球面导数是 $norm(upright(D) f(z)) / (1 + norm(f(z))^2)$；当 $f$ 为 $C^2$ 时，它等于 $log(1 + norm(f)^2)$ 的 Levi 形式在单位切向量上取平方根后的上确界。设 $E$ 完备，$U subset E$ 开。全纯函数列称为 $U$ 上的正规族，若每个子列都含有局部一致收敛于全纯函数或局部一致趋于无穷的子列；由 Marty 判别法，当 $U$ 预连通时，函数列正规当且仅当其球面导数在每个紧子集上一致有界。

#theorem[Zalcman 引理][设 $f_k$ 在 $U$ 上全纯，$w_k -> zeta_0 in U$，且 $f_k$ 在 $w_k$ 处的球面导数趋于无穷。则存在子列、点 $zeta_k -> zeta_0$ 与半径 $rho_k -> 0$，使 $f_k(zeta_k + rho_k zeta)$ 局部一致收敛于一个非常值整函数。]

单位圆盘的 Bergman 核为 $ 1 / (pi (1 - z overline(w))^2) $，多圆盘的核是各坐标核的乘积，去掉若干坐标超平面后核不变。加权 Bergman 测度在 $beta -> -1^+$ 时弱收敛于球面测度，并对 $beta > -1$ 给出再生公式 $ h(z) = integral_(B_n) h(w) / (1 - lr(chevron.l w, z chevron.r))^(n+1+beta) dif v_beta (w) $。

设 $V$ 为有限维复内积空间。连续函数 $u$ 称为连续 $q$-次调和的，若它在每个 $q$ 维复仿射切片上的限制是次调和函数；对 $C^2$ 函数，这等价于 Levi 形式沿任意标准正交 $q$ 元组的特征值之和非负。

#theorem[性质 $(P_q)$][集合 $X subset V$ 满足 Catlin–Sibony 性质 $(P_q)$，若对每个 $M > 0$ 存在 $X$ 的开邻域 $U$ 与其上的 $C^2$ 函数 $phi$，使 $0 <= phi <= 1$ 且 $phi$ 的 Levi 形式在每点的最小 $q$ 个特征值之和至少为 $M$。]

任何欧氏球面都满足 $(P_q)$；若 $X$ 含有正半径的闭复仿射圆盘，则 $X$ 不满足 $(P_1)$，特别地双圆盘的边界不满足 $(P_1)$。

若 $F : bb(C)^d -> E$ 处处复可微，且在一个正外测度的实子集上几乎处处为零，则 $F$ 恒为零；这是因为限制到实子空间后 $F$ 是实解析函数，其实零点集要么为零测集，要么包含开集。因此非零的 $F$ 的实零点集 Lebesgue 测度为零，欧氏振荡特征函数在正测度集上线性无关。

在 $bb(C)$ 上，连续函数多从调和当且仅当它是次调和函数，对 $C^2$ 函数这又等价于 $Delta u >= 0$。由此得到沿 $C^2$ 边界的拼接判据：若 $f$ 在边界面两侧都多从调和、整体连续，且在边界上两个外法向导数之和不超过 $0$，则 $f$ 多从调和。可数族穿孔引理则给出整体多从调和的 $v$，它在圆盘外等于 $u$，在每个圆心处取 $-infinity$，并在缩小的圆盘内比 $u$ 的上确界低一个由 $Delta u$ 的下界与半径控制的量。

#theorem[Hörmander 型 $L^2$ 可解性][设 $D subset bb(C)^n$ 为有界伪凸开集。则对每个次数 $q$ 存在只依赖 $D$ 的常数 $C > 0$，使每个弱 $bar(partial)$-闭的 $L^2$ $(0, q+1)$-形式 $v$ 都有解 $u$，满足 $bar(partial) u = v$ 且 $norm(u) <= C norm(v)$。]
