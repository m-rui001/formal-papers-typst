== 周期 Sobolev 空间、分片链式法则与平面各向异性嵌入

设 $L > 0$。连续的 $L$-周期实函数可以提升为圆周 $bb(R) slash L bb(Z)$ 上的连续函数，并进而视为圆周上的 $L^2$ 函数；提升后的内积与范数平方分别等于 $integral_0^L f(x) g(x) dif x$ 与 $integral_0^L f(x)^2 dif x$。圆周上的实 $L^2$ 空间实线性等距地嵌入共轭对称的复 Fourier 系数空间，取实部的收缩是它的逆。

#definition[实周期 Sobolev 空间][设 $u$ 为圆周上的实 $L^2$ 函数，$hat(u)(n)$ 为其第 $n$ 个复 Fourier 系数。称 $u$ 属于 $H^m_"per"([0, L])$，若
$ sum_(n in bb(Z)) lr((frac(2 pi n, L)))^(2 m) abs(hat(u)(n))^2 < infinity $,
并赋予由该级数给出的 Hilbert 范数。]

对 $j <= m$，$j$ 阶周期分布导数是从 $H^m_"per"([0, L])$ 到圆周上 $L^2$ 的连续线性映射；阶数下降的包含 $H^(m_2)_"per" arrow.r.hook H^(m_1)_"per"$（$m_1 <= m_2$）连续，且 $H^0_"per"$ 与 $L^2$ 等距同构。

#theorem[周期嵌入、紧性与椭圆正则性][若 $m >= 1$，则 $H^m_"per"([0, L])$ 的每个元素有唯一的连续 $L$-周期代表。包含映射 $H^1_"per"([0, L]) arrow.r.hook C$ 与 $H^1_"per"([0, L]) arrow.r.hook L^2$ 都是紧算子；有界序列有子列在 $H^1_"per"$ 中弱收敛、在连续函数中一致收敛、在 $L^2$ 中强收敛。若连续周期函数 $Q$ 与 $f$ 给定，则 $-u'' + Q u = f$ 的每个弱解 $u in H^2_"per"([0, L])$ 有 $C^2$ 周期代表，逐点满足该方程。]

#proof[把函数展开成 Fourier 级数，连续代表与紧性由一维 Sobolev 嵌入和 Rellich–Kondrachov 定理给出；$H^2_"per"$ 中的弱解化为常微分方程的弱解，再由经典正则性得到 $C^2$ 代表。]

此外，取模 $u |-> abs(u)$ 是 $H^1_"per"$ 上的压缩，且不增大导数的 $L^2$ 范数；区间 $lr([a, b])$（$b - a <= L$）上两端为零的 $C^1$ 函数可以延拓为 $H^1_"per"$ 的元素。

再看有限维实赋范空间 $E$ 的开集 $Omega$ 上的 Lipschitz 映射。若 $u$ 的 Lipschitz 常数为 $K$，则它的 Fréchet 导数就是弱导数，且 $norm(D u(x)) <= K$。当 $Omega$ 有界时，$u$ 在每个 $W^(1,p)(Omega)$（$1 <= p <= infinity$）中有唯一的代表，其弱梯度几乎处处等于 $D u$ 的 Riesz 对偶，范数几乎处处不超过 $K$；欧氏空间值映射按坐标分解后，各分量满足同样结论。

#theorem[Murat–Trombetti 分片 $C^1$ 链式法则][设 $u : E -> F$ 在开集 $Omega$ 上 Lipschitz，$G$ 在 $u(Omega)$ 上 Lipschitz，且 $G$ 在 $P subset W$ 上与开集 $W$ 上的 $C^1$ 函数 $tilde(G)$ 一致。则复合 $G compose u$ 的弱导数在 $u^(-1)(P)$ 上几乎处处等于 $D tilde(G)(u(x)) compose D u(x)$。若 $(P_i)$ 是覆盖 $u(Omega)$ 的有限两两不交族，则梯度等于各片上公式之和；特别地 $norm(nabla (G compose u)) <= L_G K_u$ 几乎处处。]

#proof[在 $u^(-1)(P)$ 上用 Rademacher 定理与可微点处的经典链式法则，再用 Lipschitz 函数的弱导数刻画把逐点等式搬到 $W^(1,p)$ 中；有限分片情形把各片公式相加即可。]

取 $u(x) = x_0$、$G(t) = max(t, 0)$，得单位圆盘上铰链函数的梯度为 $1_(x_0 > 0) e_0$ 几乎处处；二维接缝映射 $x |-> (x_0, x_0 + max(x_1, 0))$ 与 $y |-> max(y_0, y_1)$ 的复合给出向量值见证。反之，$1_(x_0 >= 0)$ 在任何 $W^(1,p)$ 中都没有代表，$sqrt(abs(x_0))$ 既不属于 $W^(1,2)$ 也不属于 $W^(1,infinity)$。

在柱体 $(a, b) times Omega$ 上，若 $partial_t u = v$ 且 $nabla v_s = g_s$ 几乎处处，则 Fubini 型交换给出 $nabla u_t (x) = nabla u_a (x) + integral_a^t g(s, x) dif s$，且曲线 $t |-> u_t$ 在 $W^(1,infinity)(Omega)$ 中 Lipschitz；逐点可微加导数切片一致 Lipschitz 则给出 $C^1(lr([a, b]), C(X, F))$ 正则性。

现在转向平面。设 $cal(E)$ 为使 $u$、$u_x$、$D_x^(-1) u_y$ 均属于 $L^2(bb(R)^2)$ 的函数构成的 Hilbert 空间，并记齐次能量 $E_0(u) = norm(u_x)_2^2 + norm(D_x^(-1) u_y)_2^2$，则 $norm(u)^2 = norm(u)_2^2 + E_0(u)$。每个 $u in cal(E)$ 复化后属于 $H^(1/2)(bb(R)^2)$，其 Bessel 势范数不超过 $sqrt(2) norm(u)$。

#theorem[各向异性嵌入与 $L^q$ 估计][设 $D(xi) = 1 + (2 pi xi_0)^2 + (xi_1 / xi_0)^2$，并令 $m_0 = D^(-1)$、$m_1 = (-2 pi upright(i) xi_0)/D$、$m_2 = (xi_1 / xi_0)/D$。则 $m_0$ 对 $0 <= beta <= 2/3$ 满足 Lizorkin 符号界，因而对 $1 < r <= s$ 且 $1/r - 1/s <= 2/3$ 是有界 $(L^r, L^s)$ Fourier 乘子；特别地 $m_0, m_1, m_2$ 是有界 $(L^2, L^6)$ 乘子。于是 $cal(E)$ 连续嵌入每个 $L^q(bb(R)^2)$（$2 <= q <= 6$），并且存在 $S > 0$ 使 $norm(u)_(L^6) <= S sqrt(E_0(u))$。]

#proof[符号 $m_0$ 在 $xi_0 != 0$ 处光滑且一致有界，按各向异性伸缩分解区域后逐片估计即可得到 Lizorkin 界；乘子有界性给出 $L^6$ 嵌入，插值给出 $2 <= q <= 6$ 的全部指数，齐次情形由伸缩与极限取得。]

各向异性伸缩把 $u$ 变为 $e^t u(e^(2/3 t) x, e^(4/3 t) y)$，并使 $E_0$ 乘以 $e^(4/3 t)$；结合插值得到 Gagliardo–Nirenberg 型不等式，其指数为 $beta = 3/2 - 3/q$。分数阶 Lions 消失引理说明：在 $L^2$、$L^p$（$p > 2$）与 $H^s$（$s > 0$）中一致有界且局部 $L^2$ 质量一致消失的序列强收敛于零，而平移紧支光滑函数表明消失假设不可去。局部紧性给出 $cal(E)$ 中有界序列在有界可测集上 $L^r$ 强收敛的子列（$1 <= r < 4$）；若再 $L^6$ 有界，则可提升到 $1 <= r < 6$，并得到几乎处处收敛的对角子列。

设 $f$ 连续且 $abs(f(t)) <= C(abs(t)^(q-1) + abs(t)^(p-1))$，$2 < q <= p < 6$。则 $f(u) v$ 可积，泛函 $v |-> integral f(u) v$ 连续；右端 $g = (1 + lambda) u + f(u)$ 的低幅部分属于 $L^2$、高幅部分属于 $L^(6/5)$，弱解满足 $u = T_(m_0)(g_2) + T_(m_0)(g_"high")$ 几乎处处，进而自举得到 $u in W^((2,1))_2(bb(R)^2) inter C_0(bb(R)^2) inter L^infinity(bb(R)^2)$，并逐点满足 $-u_(x x) + D_x^(-2) u_(y y) - lambda u = f(u)$。

对 $c_1, c_2 in bb(R)$，令 $J(u) = 1/2 E_0(u) - integral (c_1/q abs(u)^q + c_2/p abs(u)^p)$。$J$ 在 $cal(E)$ 上 $C^1$ 且平移不变，逃逸平移下函数弱收敛于零；有界 Palais–Smale 序列模平移有 profile 分解，Brezis–Lieb 分裂给出能量与导数的分解。

#theorem[Pohozaev 恒等式与不存在性][设 $u$ 为 $-u_(x x) + D_x^(-2) u_(y y) - lambda u = f(u)$ 的弱解，其中 $f(t) = c abs(t)^(p-2) t$，$2 < p < 6$。则
$ frac(2, 3) E_0(u) = c frac(p - 2, p) integral_(bb(R)^2) abs(u)^p dif z $,
且 $(p - 6) E_0(u) = 3(p - 2) lambda norm(u)_2^2$。因此当 $c > 0$ 且 $lambda >= 0$ 时没有非平凡弱解，散焦情形 $c <= 0$ 亦然。]

#proof[对弱解作各向异性伸缩并在 $t = 0$ 处求导，得到作用量恒等式；与能量恒等式相减即得 Pohozaev 恒等式，幂次非线性时化为上述显式关系，符号相反的两边迫使 $u = 0$。]
