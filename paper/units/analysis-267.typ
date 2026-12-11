== 微分不等式、比较原理与稳定性

微分不等式的比较原理是本节诸多估计的共同来源。设 $u$ 在 $[t_0, t_1]$ 上连续、在 $(t_0, t_1)$ 上可微，并且

$ u'(t) <= a(t) u(t) + b(t) $ ，

其中 $a, b$ 在 $(t_0, t_1)$ 上连续并在 $[t_0, t_1]$ 上可积。

#theorem[变系数非齐次 Grönwall 不等式][对一切 $t in [t_0, t_1]$，

$ u(t) <= u(t_0) exp(integral_(t_0)^t a(s) dif s) + integral_(t_0)^t exp(integral_s^t a(r) dif r) b(s) dif s $ . ]

#proof[对 $exp(-integral_(t_0)^t a(s) dif s) u(t)$ 求导后积分即得。]

同一结论在 $u$ 绝对连续、导数不等式几乎处处成立时仍然成立，此时既不要求 $u'$ 可积，也不要求 $a, b$ 连续；常系数、齐次以及右端点形式都是它的特例。取 $a(t) = -2t$、$b(t) = 2t e^(-t^2)$ 可见系数、强迫项与解都可以变号，而 $u = sinh t$ 说明积分核的取法不可随意更换。

#theorem[端点爆破比较原理][设 $y$ 在 $[t_0, T)$ 上连续、在 $(t_0, T)$ 上可微，$Phi$ 在 $(t_0, T)$ 上连续可微且 $Phi(t) -> +infinity$ 当 $t arrow.b t_0$。若只要 $y(t) >= Phi(t)$ 就有 $y'(t) <= Phi'(t)$，则对一切 $t in (t_0, T)$ 有 $y(t) <= Phi(t)$。]

#proof[若 $y - Phi$ 在某处为正，则其正集有左端点；该点处的导数不等式与 $Phi$ 在 $t_0$ 处的爆破相矛盾。]

右端点爆破与下障碍爆破的版本分别由时间反演与符号对偶得到。作为推论，Riccati 型阻尼不等式 $y' + p y^2 <= q$（$p > 0$，$q >= 0$）的解满足与初值无关的奇异上界

$ y(t) <= 1/(p (t - t_0)) + sqrt(q/p) $ ；

$p = 0$ 时的常数解说明二次阻尼不可去。任意 $alpha > 1$ 的超线性阻尼给出相应的幂律界，Moser 迭代的指数序列 $gamma_0 = 1$、$gamma_(k+1) = 2 gamma_k + n/2$ 有闭式 $gamma_k = (1 + n/2) 2^k - n/2$。

核带弱奇性时，相应的估计由 Volterra–Grönwall 不等式给出。设 $sigma < 1$，$b >= 0$，$u$ 非负有界，若 $u(t) <= a + b integral_0^t (t-s)^(-sigma) u(s) dif s$，则 $u$ 被一个只依赖于 $a, b, sigma$ 的 Mittag–Leffler 型函数控制，齐次情形 $a = 0$ 给出唯一性。

#lemma[弱奇异预解式][函数 $v(t) = E_(1-sigma)(b Gamma(1-sigma) t^(1-sigma))$ 精确地满足

$ v(t) = 1 + b integral_0^t (t-s)^(-sigma) v(s) dif s $ . ]

#proof[核 $(t-s)^(-sigma) s^gamma$ 在 $(0, t)$ 上可积并满足欧拉 Beta 卷积恒等式，逐次迭代该卷积即得。]

Schwarzian 导数把二阶线性方程与一阶 Riccati 方程联系起来。

#definition[Schwarzian 导数][在 $g'(x) != 0$ 处，

$ S(g)(x) = g'''(x)/g'(x) - 3/2 (g''(x)/g'(x))^2 $ . ]

它对 Möbius 后复合不变并满足上链法则；若 $w = g''/g'$，则 $w' = S(g) + w^2/2$。Hille 的定理断言：$G_1, G_2$ 解 $G'' + K G = 0$ 且 Wronskian 非零时，$g = G_1/G_2$ 满足 $S(g) = 2K$；反之由 $S(g) = 2K$ 出发，取 $s^2 = g'$ 即得 Wronskian 为 $-1$ 的基解 $s^(-1)$ 与 $g/s$。在开连通区间上，$S(g) = 0$ 的解恰为 Möbius 变换，常负值 $-a^2/2$ 的解为其与指数函数的复合。

Sturm–Liouville 方程 $(p u')' + q u = 0$ 可写成拟导数形式 $u' = u_1/p$、$u_1' = -q u$，其拟 Wronskian 在区间上为常数，Cauchy 问题唯一，非零解的零点都是单零点。

#theorem[Sturm–Picone 比较定理][设 $a < b$，$p_1, q_1, p_2, q_2$ 在 $[a, b]$ 上连续，且 $0 < p_2 <= p_1$、$q_1 <= q_2$。若 $u$ 与 $v$ 分别为相应方程的解，而 $u$ 在 $(a, b)$ 内有两个相邻零点，则 $v$ 在这两个零点之间至少有一个零点。]

#proof[在 $v$ 不为零的区间上对 Picone 商 $u u_1 - u^2 v_1/v$ 求导，其导数在上述系数比较下非负；结合 $u$ 在零点处的行为即得。]

Prüfer 变换 $u = r sin theta$、$u_1 = r cos theta$ 给出相位方程 $theta' = cos^2(theta)/p + q sin^2(theta)$，零点恰对应 $theta in pi bb(Z)$，并直接给出相位比较。

二阶阻尼方程 $x'' + a x' + b x = f$ 在系数局部可积时由积分恒等式定义温和解，Cauchy 问题整体唯一。以原点归一化的基本解对的 Wronskian 满足 Abel–Liouville 公式 $W(s) = exp(-integral_0^s a)$，故恒不为零；双参数基本函数

$ X(t, s) = (u_1(s) u_2(t) - u_2(s) u_1(t))/W(s) $

满足 $X(s, s) = 0$ 与 $partial_t X(s, s) = 1$，并给出常数变易表示。

#theorem[阻尼二阶方程的一致指数稳定性][若 $alpha <= a(t) <= A$、$beta <= b(t) <= B$ 且 $4B <= alpha^2$，则存在 $K, lambda > 0$ 使 $0 < X(t, s) <= K exp(-lambda (t - s))$（$s < t$），从而齐次方程的每个 Cauchy 解及其导数一致指数衰减。]

#proof[阻尼条件使每时刻的瞬时特征根都落在左半平面，对基本函数作能量估计并对系数取一致常数即可。]

条件 $4B <= alpha^2$ 不可去：$a = 0$、$b = 1$ 时解不衰减。

对自治方程 $x' = v(x)$，$alpha$ 极限集是 $omega$ 极限集在时间反演下的像。若轨道尾部相对紧，则极限集非空、连通，轨道到极限集的距离趋于零；紧集内正向轨道的每个极限点处都有一条完全的两侧解。

#theorem[LaSalle 零耗散判据][设轨道 $gamma$ 留在紧集 $K$ 内并满足 $gamma' = v(gamma)$，$V, W$ 在 $K$ 上连续，$W >= 0$，且沿轨线有 $V(gamma)' <= -W(gamma)$。则 $omega$ 极限集含于 $lr(\{ y in K | W(y) = 0 \})$，且其中每一点都落在一条始终停留在该零点集内的两侧解上；若该零点集全不连通，则 $gamma(t)$ 收敛到其中一点。]

#proof[极限集的不变性由 Arzelà–Ascoli 抽取完全解得到，$V$ 沿任何完全解单调且有下界，故 $W$ 在其上恒为零；连通性迫使全不连通情形的极限集为单点。]

对紧的不变目标集，同样的论证给出集合目标的全局一致渐近稳定性。

线性化稳定性由谱条件控制。Hurwitz 稳定实多项式的系数全为正，$k$ 阶主子式之和满足 $(-1)^k sigma_k > 0$，这些条件必要而不充分，Gershgorin 行和条件则给出充分判据。若 $P$ 为幂等矩阵，$A P = P A = 0$ 且 $P$ 固定 $op("ker") A$，则

$ exp(t A) = P + exp(t (A - P)) - e^(-t) P $ ，

且当 $A - P$ 的非零特征值都在开左半平面时，$exp(t A) -> P$，解一致指数收敛到 $P x(0)$；这等价于 $op("ker")(A^2) = op("ker") A$ 加上非零特征值实部为负的条件。反之，若线性化有正实部特征值，则平衡点不稳定；Jordan 块与 $op("diag")(0, 1)$ 说明半单性与谱条件均不可去。

其余主题与上述工具相衔接：Walter 的上下解定理在右端仅连续时给出夹在 $v <= w$ 之间的解，Kamke 的 K 型条件与 Metzler 雅可比保证合作系统的保序与序区间俘获；斜自伴路径的 Dyson 级数取酉值并满足时间平移与网格分解；Airy 型 Stokes 连接矩阵满足 $M_+ M_- M_+ = -T$，$N$ 势阱链的传递矩阵行列式为 1。
