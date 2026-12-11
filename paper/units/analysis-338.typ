== 多面体区域上的边界迹与 Steklov 谱

设 $E$ 为 $n$ 维实内积空间，$n >= 1$，并记 $X = bb(R) times E$，其元素写作 $z = (z_0, z')$，其中 $z_0$ 为法向坐标。记 $H_+ = lr(\{ z in X | z_0 > 0 \})$ 为半空间，其边界自然等同于 $E$。对 $u in H^1(H_+)$，以 $gamma_(H_+) u in L^2(E)$ 表示它在边界超平面上的迹；对一般区域 $Omega subset X$，相应地记其边界迹为 $gamma_Omega$。

#lemma[半空间上的乘法迹不等式][
  对任意 $epsilon > 0$ 与 $u in H^1(H_+)$，
  $ norm(gamma_(H_+) u)_(L^2(E))^2 <= epsilon norm(nabla u)_(L^2(H_+))^2 + epsilon^(-1) norm(u)_(L^2(H_+))^2. $
  适当选取 $epsilon$ 得尺度不变形式
  $ norm(gamma_(H_+) u)_(L^2(E))^2 <= 2 norm(u)_(L^2(H_+)) norm(nabla u)_(L^2(H_+)), $
  等价地 $norm(gamma_(H_+) u)_(L^2(E)) <= sqrt(2) norm(u)_(L^2(H_+))^(1/2) norm(u)_(H^1(H_+))^(1/2)$。若 $Omega_phi$ 为 $K$-Lipschitz 上图区域，则相应估计的常数为 $sqrt(2(1 + K))$。
]
#proof[沿法向坐标作一维 Sobolev 估计，再用带参数的 Young 不等式；上图情形经双 Lipschitz 坐标变换化归半空间。]

迹与切向微分可以交换：若 $u, d in W^(1,2)(H_+)$，$d$ 是 $u$ 的切向导数且 $gamma_(H_+) u = 0$，则 $gamma_(H_+) d = 0$。这一点使内部椭圆方程足以恢复法向二阶导数。

#proposition[法向二阶导数的恢复][
  设 $U in W^(1,2)(Omega)$ 对任意紧支检验函数 $v$ 满足
  $ integral_Omega a nabla U dot nabla v dif x = integral_Omega f v dif x, $
  且 $U$ 的全部切向二阶导数属于 $L^2(Omega)$。则 $U in W^(2,2)(Omega)$。
]
#proof[在以边界超平面为底的柱体上取检验函数并对迹作切向分部积分；切向导数的迹消失后，方程把 $frac(partial^2 U, partial z_0^2)$ 表示为切向二阶导数与低阶项的 $L^2$ 组合。]

多面体区域的棱与角点处的奇性由平面角域刻画。以 $r$、$theta$ 表示极坐标，对 $omega in (0, 2 pi)$ 令 $S_omega$ 为两条射线 $theta = plus.minus omega / 2$ 夹成的开角域，$S_(omega, R) = S_omega inter lr(\{ r < R \})$，并记 $Gamma_+(omega)$ 为上边界射线。

#definition[极坐标调和模态][
  对 $mu, alpha in bb(R)$，置 $u_(mu, alpha) = r^mu cos(mu theta + alpha)$，并有相应的对数幂模态；对 $m in bb(N)$，置 $lambda_m(omega) = m pi / omega$ 与 $U_(m, omega) = u_(lambda_m(omega), m pi / 2)$。这些函数在除去负实轴的平面上调和，且每个 $U_(m, omega)$ 沿 $Gamma_+(omega)$ 的外法向通量为零。
]

#theorem[角域模态的正则性阈值][
  逐点有
  $ abs(nabla u_(mu, alpha))^2 = mu^2 r^(2 mu - 2), quad abs(D^2 u_(mu, alpha))_F^2 = 2 mu^2 (mu - 1)^2 r^(2 mu - 4), $
  且对 $mu > 0$ 有 $integral_(S_(omega, R)) abs(nabla u_(mu, alpha))^2 dif x = frac(omega mu, 2) R^(2 mu)$。对 $p >= 1$ 与 $mu != 0, 1$，$abs(D^2 u_(mu, alpha))_F^p$ 在 $S_(omega, R)$ 上可积当且仅当 $mu > 2 - 2/p$。特别地，$abs(D^2 U_(1, omega))_F^2$ 可积当且仅当 $omega <= pi$；在 L 形角 $omega = 3 pi / 2$ 处，梯度平方可积，而 $abs(D^2 U_(1, 3 pi / 2))_F in L^p$ 当且仅当 $p < 3/2$。带径向权 $r^(2 gamma)$ 的 Kondratiev 型加权可积性同样具有精确阈值。
]
#proof[将逐点恒等式代入极坐标积分，角度方向积分为 $omega$，径向积分的收敛性给出各阈值。]

#theorem[有界 Lipschitz 区域上的迹算子][
  设 $Omega subset X$ 为非空有界 Lipschitz 区域，$mu_(partial Omega)$ 为限制在 $partial Omega$ 上的 $n$ 维 Hausdorff 测度。则 $mu_(partial Omega)(partial Omega)$ 有限且严格为正，$L^2(partial Omega, mu_(partial Omega))$ 无穷维；存在常数 $C$ 使
  $ norm(gamma_Omega u)_(L^2(partial Omega)) <= C norm(u)_(L^2(Omega))^(1/2) norm(u)_(H^1(Omega))^(1/2), $
  且 $gamma_Omega : H^1(Omega) -> L^2(partial Omega)$ 为紧算子。进一步，对每个满足相应次临界 Sobolev 迹条件的 $q > 2$，迹落在 $L^q(partial Omega)$ 中，并有 $H^1(Omega) -> L^q(partial Omega)$ 的范数估计。
]
#proof[用有限个 Lipschitz 上图图卡覆盖边界，逐片应用上图区域的乘法估计并作单位分解；紧性来自有界 Lipschitz 区域上 $H^1$ 的局部紧嵌入，超临界指数则由边界 Sobolev 嵌入给出。]

多面体区域指闭包为有限个紧凸多面体之并的连通有界 Lipschitz 区域；单位正方形与非凸的 L 形多边形都属于这一类，整个空间则不属于。在这类区域上可定义分数阶 Hilbert 尺度：$0 < sigma < 1$ 时，$H^sigma(partial Omega)$ 由边界上 Gagliardo–Slobodeckij 能量有限来刻画；$0 <= s <= 1$ 时，$H^(1+s)(Omega)$ 要求 $nabla u$ 的 Slobodeckij 能量有限，$s = 1$ 时归结为 $W^(2,2)(Omega)$。范数满足 $norm(u)_(H^1(Omega)) <= norm(u)_(H^(1+s)(Omega))$，常数函数属于全部这些空间且其分数阶范数等于 $H^1$ 范数；这些尺度是严格的，例如半平面边界上的示性函数 $1_([0, 1])$ 属于 $L^2$ 却不属于 $H^(1/2)$，而 $t |-> max(0, t - 1/2)$ 属于 $H^1(0, 1)$ 却不属于 $H^2(0, 1)$。

现在设 $Omega subset X$ 为非空有界 Lipschitz 区域。对 $u, v in H^1(Omega)$ 置 $cal(E)_Omega(u, v) = integral_Omega nabla u dot nabla v dif x$；称 $u$ 弱调和，若它与 $H_0^1(Omega)$ 中所有函数的梯度 $L^2$-正交。给定 $beta in bb(R)$，Robin–Steklov 形式为 $B_(Omega, beta)(u, v) = cal(E)_Omega(u, v) + beta integral_(partial Omega) gamma_Omega u gamma_Omega v dif mu$。非零函数 $u$ 称为变分 Steklov 特征函数、$sigma$ 称为相应特征值，若对所有 $v in H^1(Omega)$ 有 $cal(E)_Omega(u, v) = sigma integral_(partial Omega) gamma_Omega u gamma_Omega v dif mu$。当 $Omega$ 预连通时，Friedrichs–Maz'ya 估计给出：对每个 $beta > 0$，$B_(Omega, beta)$ 在 $H^1(Omega)$ 上强制。由此每个 $u in H^1(Omega)$ 唯一分解为 $u = u_0 + u_"harm"$，其中 $u_0 in H_0^1(Omega)$，$u_"harm"$ 弱调和且在具有相同迹的函数中使 Dirichlet 能量最小。特征函数必弱调和，特征值非负，且谱在移位下不变：$sigma$ 是 Steklov 特征值当且仅当 $sigma + beta$ 是 $B_(Omega, beta)$ 与迹配对的特征值。

#theorem[离散 Steklov 特征基与边界 Poincaré–Wirtinger 不等式][
  设 $Omega subset X$ 为非空有界预连通 Lipschitz 区域，$n >= 1$。则存在由 Steklov 特征函数组成的 $L^2(partial Omega, mu_(partial Omega))$ 的正交规范 Hilbert 基；$sigma_0 = 0$ 是特征值，其特征函数恰为常数。进一步成立尖锐的边界 Poincaré–Wirtinger 不等式：迹与其边界平均之差的 $L^2$ 范数由 Dirichlet 能量控制。此外，每个 Steklov 特征函数在边界上的迹与在区域内部的值都本质有界。
]
#proof[由 Robin 形式的强制性与迹算子的紧性，$gamma_Omega$ 把商空间 $H^1(Omega) / H_0^1(Omega)$ 上的 Dirichlet 型同胚地映到 $L^2(partial Omega)$，于是结论由紧自伴算子的谱定理得到。]

以平面单位圆盘为例，$0$ 是 Steklov 特征值，存在严格正的特征值，而负数（例如 $-1$）不是特征值。
