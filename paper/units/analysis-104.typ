== 椭圆方程解的临界集

设 $U subset.eq bb(R)^d$ 为开集。矩阵值函数 $A : U -> bb(R)^(d times d)$ 称为在 $U$ 上一致椭圆，如果它逐点对称，并且存在 $lambda_0 in (0, 1]$，使
$ lambda_0 norm(xi)^2 <= sum_(i,j) A_(i j)(x) xi_i xi_j <= lambda_0^(-1) norm(xi)^2 $
对一切 $x in U$ 与 $xi in bb(R)^d$ 成立。若进一步 $alpha in (0, 1]$，且每个矩阵元 $x |-> A_(i j)(x)$ 在 $U$ 上是常数 $M$ 的 $alpha$-Hölder 连续函数，则称 $A$ 满足 Hölder 界 $(alpha, M)$；逐元 Lipschitz 的系数对应 $alpha = 1$。两类条件在平移与正伸缩 $z |-> x_0 + r_0 z$ 下保持，Hölder 常数按 $M |-> M r_0^alpha$ 缩放。

#definition[弱解、临界集与奇异集][设 $U subset bb(R)^d$ 为开集。称 $u in C^1(U)$ 是散度型方程 $op("div")(A nabla u) = 0$ 在 $U$ 上的弱解，如果对每个紧支于 $U$ 的光滑检验函数 $psi$ 都有
$ integral_U sum_(i,j) A_(i j)(x) partial_i psi(x) partial_j u(x) dif x = 0 . $
其临界集定义为 $cal(C)(u, U) = lr(\{ x in U | nabla u(x) = 0 \})$，奇异集定义为 $cal(S)(u, U) = lr(\{ x in U | u(x) = 0, nabla u(x) = 0 \})$。]

经典解自然满足弱形式，而任意仿射函数都是常系数方程的弱解。临界集关于区域包含关系单调；非零斜率的仿射函数临界集为空，常值函数的临界集则是整个定义域。

倍增性是控制临界集的关键定量假设。设 $u$ 在 $B_(4 r_0)(x_0)$ 上连续，$N_0 >= 0$。若对一切 $x in B_(2 r_0)(x_0)$ 与 $0 < r < r_0$ 均有
$ integral_(B_(2 r)(x)) (u(y) - u(x))^2 dif y <= 2^(d + 2 N_0) integral_(B_r(x)) (u(y) - u(x))^2 dif y , $
则称 $u$ 在 $(x_0, r_0)$ 具有频率参数 $N_0$ 的归一化 $L^2$ 振荡倍增性。另一种常用形式只要求在 $B_(2 r)(x) subset U$ 时把上式的倍数换成常数 $D_0$，二者通过 $N(D_0) = log(max(1, D_0)) / (2 log 2)$ 相互转换。在倍增性下，某个子球上恒为零的 $L^2$ 振荡迫使函数在整个连通开集上为常数。

#lemma[调和函数在临界点处的刚性][设 $d >= 2$，$h$ 在 $B_5(0) subset bb(R)^d$ 上调和，并在 $overline(B_1(0))$ 中有临界点。则不存在这样的非常数 $h$，使得对某 $d - 1$ 个两两正交的单位方向 $v_1, dots, v_(d - 1)$ 及实数 $a_j, b_j$，恒有 $lr(chevron.l v_j, nabla h(z) chevron.r) + a_j h(z) = b_j$。]

#proof[对 $h$ 在同心球上的 $L^2$ 振荡作球谐展开并使用 Parseval 恒等式，得到倍增量 $cal(H)_h(2 r)^2 <= cal(H)_h(r) cal(H)_h(4 r)$ 的精确单调性以及 $4 cal(H)_h(r) <= cal(H)_h(2 r)$ 的下界；沿正交方向积分所得的常微分方程组再结合临界点条件，迫使各阶球谐分量消失。]

#theorem[Huang–Jiang 临界集界][设 $d >= 2$，$lambda_0 in (0, 1]$，$alpha in (0, 1)$，$M >= 0$，$N_0 >= 0$。则存在仅依赖于 $(d, lambda_0, alpha, M, N_0)$ 的常数 $C > 0$，使对 $B_4(0) subset bb(R)^d$ 上任意一致椭圆且满足 Hölder 界 $(alpha, M)$ 的系数 $A$，以及任意非常数弱解 $u$：若 $u$ 在 $(0, 1)$ 具有频率参数 $N_0$ 的归一化 $L^2$ 振荡倍增性，则
$ cal(H)^(d - 2) lr((cal(C)(u, B_4(0)) inter B_1(0))) <= C . $]

#proof[用 $A(x_0)^(1/2)$ 适配坐标定义适配频率，冻结系数并作 $C^1$ 调和逼近，再以频率的二进单调性把一般情形约化为归一化调和函数。调和情形由球谐展开、齐次性的频率夹逼与 Jones $beta_(d - 2)$ 数估计控制临界集所含球的平面倾角；多尺度 Reifenberg 映射链与离散堆积定理随即给出所需覆盖。]

#corollary[无条件界][对一切 $d >= 2$、$alpha in (0, 1]$、$M >= 0$ 与 $N_0 >= 0$，上述单位球界均成立。特别地，$alpha = 1$ 给出逐元 Lipschitz 系数的临界集界，$A equiv I_d$ 给出经典调和函数的临界集界，而奇异集满足 $cal(H)^(d - 2) lr((cal(S)(u, B_4(0)) inter B_1(0))) <= C$。当 $d = 2$ 时，$cal(C)(u, B_4(0)) inter B_1(0)$ 是有限集，其基数不超过 $floor(C)$。]

由伸缩不变性可把单位球界搬到任意球 $B_(4 r_0)(x_0)$，并在半径有界时保持对未缩放 Hölder 常数的依赖；结合有限球覆盖以及 $C^1$ 微分同胚与 Lipschitz 边界领口映射下的临界集前推估计，得到任意连通开集中紧子集上的余维二 Hausdorff 测度有限性。一维时非非常数弱解的临界集为空。

余维二的指数是尖锐的，临界集也不能换成奇异集。

#example[Simon 的三维反例][令 $g(t) = 1 + frac(1, 16) sin t$，$a(t) = frac(1, 16) sin t - frac(1, 256) (cos^2 t - sin^2 t)$，并置
$ u_g(x_0, x_1, x_2) = x_0 x_1 + g(x_2)^2 , quad A_a(x) = mat(delim: "(", 1, a(x_2), 0; a(x_2), 1, 0; 0, 0, 1) . $
则 $A_a$ 在 $bb(R)^3$ 上一致椭圆且逐元 Lipschitz，$u_g in C^infinity(bb(R)^3)$ 是 $op("div")(A_a nabla u_g) = 0$ 在每个开集上的非常数弱解。其临界集为 $lr(\{ x in bb(R)^3 | x_0 = x_1 = 0, g(x_2) g'(x_2) = 0 \})$，奇异集为空，故临界集无限且与奇异集严格分离。]
