== 分数阶 Sobolev 空间与分数阶 Laplace 算子

设 $E$ 为 $N$ 维实内积空间，赋以 Lebesgue 测度，以 $hat(f)$ 记 Fourier 变换。

#definition[光滑开集][开集 $U subset E$ 称为光滑开集，如果对每个边界点 $x_0 in partial U$ 都存在 $x_0$ 的开邻域 $V$ 与光滑函数 $phi$，使 $phi(x_0) = 0$、$nabla phi (x_0) != 0$，且 $V inter U = V inter lr(\{ x in E | phi(x) < 0 \})$。]

开球、闭球的外部、半空间，以及闭包不交的两个光滑开集之并都是光滑开集；反之，去掉一点的 $E$ 是开集却不是光滑开集，可见梯度非零这一条件不可省去。

#definition[实分数阶 Sobolev 空间][对 $s in bb(R)$，$H^s(E; bb(R))$ 是由实值 $L^2$ 函数 $v$ 组成的 Hilbert 空间，其复化属于复 Bessel 势空间 $H^(s,2)$；等价地，$xi mapsto (1 + norm(xi)^2)^(s/2) hat(v)(xi)$ 属于 $L^2$。当 $s >= 0$ 时，这又等价于 $xi mapsto (2 pi norm(xi))^s hat(v)(xi)$ 属于 $L^2$，并定义齐次半范数
$ [v]_(H^s)^2 = integral_E (2 pi norm(xi))^(2 s) abs(hat(v)(xi))^2 dif xi . $]

这一空间是完备的，并连续嵌入 $L^2$；每个非空开集上都支撑着非零的光滑紧支函数。$s > 0$ 时其中的弱收敛序列在任意球上按 $L^2$ 强收敛，并可取几乎处处逐点收敛的子列。对 $0 <= s <= 1$，$H^1(E)$ 等距同构于一阶空间并连续嵌入 $H^s(E)$，故可在 $H^1(E)$ 上定义混合型 Dirichlet 型
$ cal(B)_alpha (u,v) = lr(chevron.l nabla u, nabla v chevron.r) + alpha cal(B)_s (u,v) . $
记 $C_(s,t) = s^(-s) (1-s)^(s-1) t^(1-s)$。

#theorem[混合型插值不等式][设 $0 < s < 1$，$t > 0$。对任意 $u in H^1(E)$，
$ C_(s,t) [u]_(H^s)^2 <= norm(nabla u)_2^2 + t norm(u)_2^2 . $]
#proof[在频率空间中逐点比较权重 $(2 pi norm(xi))^(2 s)$ 与 $(2 pi norm(xi))^2 + t$，取二者之比关于频率的下确界，再积分。]

于是当 $alpha > -C_(s,t)$ 时，$cal(B)_alpha (u,u) + t norm(u)_2^2$ 以显式正常数控制 $H^1$ 范数；相应的能量泛函严格凸、弱下半连续且 Fréchet 可微，其导数为 $v mapsto cal(B)_alpha (u,v) + t lr(chevron.l u, v chevron.r)$。该型在正交变换下不变。

设 $0 < s < 1$。由 Bernstein 函数 $r mapsto r^s$ 生成的 $s$-稳定从属测度 $mu_(s,t)$ 是 $[0, infinity)$ 上的概率测度，其 Laplace 变换为 $exp(-t r^s)$，尾部满足 $mu_(s,t)(lr(\{ u | R < u \})) <= c t R^(-s)$。以它对热核 $p(u,x)$ 从属，得到分数阶热核
$ p_s(t,x) = integral_0^infinity p(u,x) dif mu_(s,t)(u), quad hat(p_s(t, dot))(xi) = exp(-t (2 pi norm(xi))^(2 s)) . $

#theorem[分数阶预解核][设 $0 < s < 1$，$eta > 0$，并令
$ G_(s,eta)(x) = integral_0^infinity e^(-eta t) p_s(t,x) dif t . $
则 $G_(s,eta)$ 非负、偶且在 $x != 0$ 处严格正，
$ hat(G_(s,eta))(xi) = ((2 pi norm(xi))^(2 s) + eta)^(-1), quad integral_E G_(s,eta)(x) dif x = eta^(-1) . $
此外存在 $K_1, K_2 > 0$，使 $G_(s,eta)(x) <= K_1 norm(x)^(-N-2 s)$ 处处成立，且当 $2 s < N$ 时 $G_(s,eta)(x) <= K_2 norm(x)^(2 s - N)$（$x != 0$）。]
#proof[由热核的对角估计与离对角多项式尾估计积分而得；局部奇性由 $t$ 趋于零时从属测度的负矩恒等式给出。]

卷积算子 $f mapsto G_(s,eta) * f$ 是 $L^p$ 上的有界算子（$1 <= p <= infinity$，界为 $eta^(-1)$），而 $u = G_(s,eta) * f$ 是弱问题 $cal(B)_s(u,v) + eta lr(chevron.l u, v chevron.r) = lr(chevron.l f, v chevron.r)$（$v in H^s$）的唯一解。由此得到 $L^p$ 弱下解的比较原理、紧支源项下解在无穷远处的 $O(norm(x)^(-N-2 s))$ 衰减，以及由 Young 卷积不等式给出的亚临界 $L^r$ 正则性、连续性与无穷远处消失。

截断与延拓是两种基本操作。对 $0 <= c$，$(u-c)_+$ 属于 $H^s$ 并压缩范数，且 $[(u-c)_+]_(H^s)^2 + [u-(u-c)_+]_(H^s)^2 <= [u]_(H^s)^2$。另一方面，对满足 $x mapsto g(x)/(1+norm(x)^(N+2 s)) in L^1$ 的函数 $g$，分数阶 Poisson 核 $P_y^s$ 的质量恒为 $1$，卷积 $P_y^s * g$ 在 $y -> 0^+$ 时按局部 $L^1$ 收敛到 $g$，且延拓恒为零时 $g$ 必几乎处处为零。

给定非负势 $V$ 与 $lambda > 0$，加权空间 $H^s_(V,lambda)$ 以 $cal(B)_s(u,v) + lambda integral_E V u v dif x$ 为内积；若 $V$ 的某个下水平集测度有限，则它完备，并连续嵌入 $H^s$ 与 $L^q$（$2 <= q <= 2N/(N-2s)$，$2 s < N$）。若更有 $V(x) -> infinity$，则这些嵌入对严格次临界的 $q$ 以及 $2 s >= N$ 时的一切有限 $q >= 2$ 是紧的。向量值空间 $H^s(E; bb(R)^m)$ 是 $m$ 个标量空间的 $l^2$ 直积，其零外子空间到 $L^2(Omega; bb(R)^m)$ 的嵌入与对偶嵌入构成 Gelfand 三元组；$Omega$ 有界时该嵌入对一切 $s > 0$ 紧，并有无条件 Poincaré 不等式 $norm(u)_2^2 <= C [u]_(H^s)^2$。谱分数阶 Laplace 算子由偶的径向 Fourier 乘子给出，并与分布意义下的分数阶 Laplace 算子相容；超临界时（$2 s > N$）$H^s$ 连续嵌入 $C_0(E)$，并对逐点乘法封闭而成为 Banach 代数。

#theorem[Hardy–Littlewood–Sobolev 不等式][设 $E$ 为 $N$ 维实赋范空间，$mu$ 为 Haar 测度，$0 < alpha < N$。则存在只依赖于 $mu$ 与 $alpha$ 的常数 $C > 0$，使对一切 $g,h in L^(2N/(N+alpha))(E; mu)$，
$ abs(integral_E integral_E frac(g(x) h(y), norm(x-y)^(N-alpha)) dif y dif x) <= C norm(g)_(2N/(N+alpha)) norm(h)_(2N/(N+alpha)) . $]

相应的 Choquard 二次型在该空间上光滑，其导数即上述双线性型。同一框架还给出 Nemytskii 估计：若 $abs(f(s)) <= C (abs(s)^(a-1) + abs(s)^(b-1))$（$a,b>1$），则原函数 $F$ 满足 $norm(F(u))_(L^r) <= C (norm(u)_(r a)^a + norm(u)_(r b)^b)$。

#theorem[唯一延拓原理][设 $0 < s < 1$，$g$ 满足上述加权可积条件并在非空开集 $V$ 上几乎处处为零，又 $(-Delta)^s g = 0$ 在 $V$ 上按分布意义成立，则 $g = 0$ 几乎处处。对 $L^p$ 函数与 $H^s$ 中的元素同样成立。]
#proof[经分数阶 Poisson 延拓把方程化归为局部椭圆方程，再应用后者的唯一延拓。]

最后考虑有界开集 $Omega$ 上的分数阶 Schrödinger 算子 $(-Delta)^s + q$，其中 $q$ 本性有界且非负。零迹子空间上相应双线性型是强制的，故对每个外部数据 $psi in H^s(E)$，存在唯一的 $v_psi$ 使 $v_psi - psi$ 在 $Omega$ 外为零且 $cal(B)_q (v_psi, w) = 0$ 对一切零迹的 $w$ 成立；由此得到对称半正定的 Dirichlet–Neumann 算子。若 $W subset (overline(Omega))^c$ 是非空开集，则 $v_psi$（$psi$ 支于 $W$）在 $Omega$ 上的限制在 $L^2(Omega)$ 中稠密；$W = emptyset$ 时该集合退化为零空间，说明非空性不可去。
