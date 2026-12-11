== 强连续半群：生成、正则性与稳定性

设 $(E, tau)$ 为完备 Hausdorff 局部凸空间，其拓扑由连续半范数族 $Gamma$ 生成，$A$ 为定义域稠密的无界线性算子。称 $A$ 关于 $Gamma$ 耗散，若对任意 $lambda > 0$、$p in Gamma$ 与 $x in D(A)$ 都有 $lambda p(x) <= p(lambda x - A x)$。闭的耗散算子使 $lambda I - A$ 的值域闭，而稠定的耗散算子可闭；$mu I - A$ 的值域稠密当且仅当 $mu$ 不是对偶算子 $A'$ 的特征值。

#theorem[局部凸 Lumer–Phillips 定理][若稠定的 $A$ 关于 $Gamma$ 耗散，且存在 $lambda_0 > 0$ 使 $lambda_0 I - A$ 的值域在 $E$ 中稠密，则 $A$ 的闭包生成 $E$ 上一个局部等度连续的强连续半群；若 $A$ 已闭，则生成元就是 $A$ 本身。]
#proof[用 Yosida 逼近构造等度连续的近似半群并取极限；耗散性给出压缩估计，值域稠密保证预解式存在。]

同一框架还给出对偶与弱紧性假设下的生成判据，以及准等度连续半群的 Laplace 预解表示。在实 Hilbert 空间上，这一理论化为极大单调算子的生成定理：$A$ 极大单调当且仅当 $-A$ 极大耗散，此时 $-A$ 生成唯一的压缩半群，其轨道是 $u' = -A u$ 的温和解。对有界算子 $B$，其对数范数恰为一致连续半群 $t mapsto op("exp")(t B)$ 的最优拟压缩增长指数，在 Hilbert 空间上等于厄米部分实谱的上确界。

在复 Hilbert 空间上，沿虚轴的预解范数控制半群的衰减。设 $A$ 为无界复线性算子，若 $i bb(R) subset rho(A)$ 且虚轴上的预解范数有界，则定义 $A$ 的伪谱横坐标为 $Psi(A) = (op("sup")_(omega in bb(R)) norm(R(i omega, A)))^(-1)$，否则令 $Psi(A) = 0$。总有 $Psi(A) >= 0$，且无需任何假设即有强制性不等式 $Psi(A) norm(x) <= norm(i omega x - A x)$。

#theorem[定量衰减定理][设 $S$ 是复 Hilbert 空间上的复线性压缩半群，$A$ 为其生成元，则对一切 $t >= 0$ 有 $ norm(S(t)) <= op("exp")(-t Psi(A) + pi / 2) . $]
#proof[强制性不等式给出虚轴预解范数的一致上界，再由半群的反演公式沿虚轴积分并估计振荡积分。]

在 $bb(C)$ 上，$S_alpha(t) = op("exp")(-alpha t)$ 的伪谱横坐标恰为 $alpha$，且衰减率 $-Psi(A)$ 最优。更一般地，压缩半群一致指数稳定当且仅当其生成元满足虚轴上的一致强制性下界；对任意复线性半群，一致增长界等于生成元的伪谱界。

稳定性不必一致。多项式衰减的半群满足 $i bb(R) subset rho(A)$ 与 $norm(R(i omega, A)) <= K (1 + abs(omega))^(1/alpha)$；对数衰减则对应指数型预解界 $norm(R(i omega, A)) <= C op("exp")(c abs(omega)^(1/alpha))$，且此界在阶数上最优。反过来，一致有界的复线性半群只要 $i bb(R) subset rho(A)$ 就强稳定，矩形围道估计给出定量的 Korevaar–Newman 型界。左可逆性则等价于某个时刻 $t_0 > 0$ 上 $S(t_0)$ 有界下方，也等价于指数型下界 $c op("exp")(-alpha t) norm(x) <= norm(S(t) x)$；对一致指数稳定的半群，这又等价于轨道的一致 $L^2(0, infinity)$ 下界。

正则性方面，设 $delta > 0$。称 $S$ 属于 Gevrey 类 $delta$，若对一切 $t > 0$ 与 $n$ 有 $S(t) X subset D(A^n)$，且在每个紧子区间上 $norm(A^n S(t))$ 受 Gevrey 型阶乘幂估计控制。

#theorem[Gevrey 预解判据][设 $S$ 是复 Banach 空间上的复线性强连续半群，$A$ 为其生成元。若 $0 < mu < 1$，虚轴含于预解集，且 $abs(omega)^mu norm(R(i omega, A))$ 在 $abs(omega) -> infinity$ 时有界，则 $S$ 属于 Gevrey 类 $delta$，其中 $delta > 1/mu$ 任意。]
#proof[在抛物扇形区域中解析延拓预解式，沿分数次幂轮廓作 Hankel 型围道积分并同伦变形到虚轴，用多项式乘以伸长指数的衰减界控制尾部。]

该条件还等价于 $t mapsto S(t)$ 在算子范数下无穷次可微并满足相应的导数估计。有界生成元的半群属于一切 $delta >= 1$ 的 Gevrey 类，而 $L^1(0, infinity)$ 上的右移压缩半群不属于任何 Gevrey 类；在 $ell^2$ 上，特征值为 $-(n+1)^mu + i(n+1)$ 的对角压缩半群给出无穷维的非平凡例子。

扰动理论同样由预解式控制。若 $D(A) subset D(C)$ 且 $norm(C R(mu, A)) < 1$，则 $mu$ 属于 $A + C$ 的预解集，且 $R(mu, A + C) = R(mu, A)(I - C R(mu, A))^(-1)$；这一 Neumann 级数给出无界预解有界扰动下的生成定理。Yosida 距离 $d_Y(A, B) = op("limsup")_(mu -> infinity) mu^2 norm(R(mu, A) - R(mu, B))$ 满足三角不等式并控制两个半群算子范数之差；Kurtz 定理则断言快尺度预解式收敛蕴含快尺度半群的强收敛。

半线性方程 $u' = A u + F(u)$ 的整体温和解由截断与 Grönwall 估计得到：$F$ 全局 Lipschitz 时解唯一且连续依赖初值，并给出连续动力半流；$F$ 仅局部 Lipschitz 而截断轨道有一致先验界时仍有整体半流，Yosida 逼近在紧区间上一致收敛到温和解。在 Banach 格上，正半群、非负强迫与单调比较原理给出解的序比较，其核心是正部的 Lipschitz 界与积分型 Grönwall 不等式。非自治情形下，Kato 的常定义域双曲定理保证在生成元按 $L^1$ 强 Lipschitz 变化的条件下存在唯一的发展族。

最后考虑 Hilbert 空间上的有界算子 $B$。称 $B$ 半耗散，若其厄米部分 $B_H$ 满足 $B_H <= 0$，此时 $op("exp")(-t B)$ 构成压缩半群。以 $G_m = sum_(j=0)^m (B^*)^j B_H B^j$ 定义超强制性 Gram 算子，使 $G_m >= kappa I$ 成立的最小 $m$ 称为 $B$ 的超强制性指标。

#proposition[短时渐近与超强制性][若 $B$ 的超强制性指标 $m$ 有限，则存在 $c > 0$ 使 $ norm(op("exp")(-t B)) = 1 - c t^(2m+1) + o(t^(2m+1)) quad (t -> 0^+) . $ 反之，若 $-B$ 半耗散且存在 $a, c > 0$ 使 $norm(op("exp")(-t B)) = 1 - c t^a + o(t^a)$，则 $B$ 超强制且 $a = 2m+1$。]
#proof[把 $op("exp")(-t B)$ 的 Taylor 展开代入能量耗散恒等式，用 Gram 算子的强制性控制最低阶非零项。]

具体的例子还包括 $L^1(0, infinity)$ 上生成元为 $-phi'$ 的右移压缩半群，以及由有限维 $C^1$ 向量场的流构造的 Perron–Frobenius 转移算子半群；向量场完备时这些算子构成 $L^1$ 上的等距强连续群。
