== 谱流、谱算子与 Titchmarsh–Weyl 理论

设 $E$ 为实拓扑向量空间。若 $E$ 上存在与其线性结构和拓扑相容的完备内积结构，则称 $E$ 可 Hilbert 化；这一性质沿连续线性等价传递，并对闭子空间、商空间与直积封闭。可 Hilbert 化空间上的连续双线性型称为 Fredholm 型，若其 Riesz 算子为 Fredholm 算子。

#definition[余维 Grassmannian][设 $E$ 为实赋范空间，$k in bb(N)$。余维 Grassmannian 由满足 $dim(E/W) = k$ 的闭子空间 $W$ 组成，拓扑由 Banach 图卡给出：固定 $W_0$ 及其补空间 $C$，$f |-> op("graph")(f)$ 是从 $op("Hom")(W_0, C)$ 到与 $C$ 互补的 $k$ 余维闭子空间之集的同胚。实 Hilbert 空间上，取正交补给出它与 $k$ 维 Grassmannian 的同胚。]

设 $omega$ 为实赋范空间上强非退化的连续辛形式，即 Riesz 算子可逆的反对称连续双线性型。Lagrange 子空间自动闭；可 Hilbert 化时，全体 Lagrange 子空间 $Lambda(omega)$ 以正交投影映射为拓扑嵌入。与 $L_1$ 互补者构成开集，并由图算子 $T_L : L_0 -> L_1$ 参数化，$T |-> omega(T u, v)$ 给出到 $L_0$ 上连续对称双线性型之空间的同胚。

子空间对 $(L_0, L)$ 称为 Fredholm 对，若 $L_0 inter L$ 有限维、$L_0 + L$ 闭且余维有限；该关系对称并沿连续线性等价保持。与参考 Lagrange 子空间构成 Fredholm 对的 Lagrange 子空间之集在 $Lambda(omega)$ 中是开集。

设 $H$ 为实 Hilbert 空间，自伴 Fredholm 算子 $T$ 的负惯性指数记为 $n_-(T)$。若 $K subset.eq H$ 有限维且 $T$ 在 $K^perp$ 上的压缩 $D$ 可逆，则称 $K$ 为容许 Schur 子空间，此时 Schur 补 $S$ 与 $T$ 分块合同，$n_-(T) = n_-(S) + n_-(D)$ 且 $ker S tilde.eq ker T$。把自伴 Fredholm 算子的连续道路分成有限段，每段取容许 Schur 子空间，各段 Schur 补的负惯性指数差之和即局部谱流。

#theorem[Schur 谱流][设 $L : [a, b] -> op("End")(H)$ 是自伴 Fredholm 算子的连续道路。局部 Schur 补谱流 $op("sf")(L; a, b) in bb(Z)$ 与容许分割无关，关于拼接可加、反向取负、正交直和可加；固定端点的同伦、合同与端点相匹配的紧扰动都不改变谱流；负惯性指数处处有限时它等于两端负惯性指数之差。]

#proof[把区间细分到每段内 Schur 补的负惯性指数差完全确定谱流，分割无关性来自对两个分割取公共细分时的可加性；同伦不变性由矩形边界上的谱流为零得到，合同不变性由 Schur 补的协变性推出。]

#theorem[Maslov 指数][设 $(E, omega)$ 为实可 Hilbert 化辛 Banach 空间，$L_0 in Lambda(omega)$。对 Fredholm Lagrange Grassmannian 中的连续道路 $ell : [a, b] -> Lambda(omega)$，存在整数值 Maslov 指数 $mu(ell; a, b)$，由图卡覆盖分割定义并与分割无关，单张图卡内等于图双线性型道路的双线性谱流。它关于拼接可加、同伦不变，并由这两条性质连同单图卡公式唯一确定。]

#proof[图卡之间的转换是可逆算子族诱导的合同，由谱流的合同不变性得局部值相等；拼接可加与单图卡公式随即给出分割无关性与唯一性。]

现转向复 Hilbert 空间上的谱算子。有界 Borel 单位分解是把可测集 $B$ 映到幂等算子 $E(B)$ 的映射，满足 $E(emptyset) = 0$、$E(X) = 1$、$E(B inter C) = E(B) E(C)$，且范数一致有界；有界 Borel 函数对 $E$ 的积分由在示性函数上取 $E(B)$ 唯一确定。

#theorem[谱算子的结构][每个有界 Borel 单位分解都与一个正交投影值测度相似。有界算子 $S$ 是标量型谱算子，当且仅当存在有界 Borel 单位分解 $E$ 与 $R >= 0$，使 $S = integral z dif E(z)$ 且 $E$ 支撑在 $norm(z) <= R$ 上；等价地，$S$ 相似于有界正规算子。若 $U = S + Q_0$，其中 $S$ 标量型谱、$Q_0$ 拟幂零且二者交换，则称 $U$ 为 Dunford 谱算子，此时 $sigma(U) = sigma(S)$。每个 Dunford 谱算子都有可数投影巢上的 Rogers 三角化 $U = N + Q_1$，其中 $N$ 正规、$Q_1$ 拟幂零、$sigma(N) = sigma(U)$，且 $Q_1 N$、$N Q_1$ 与换位子均拟幂零。]

#proof[Wermer–Mackey 定理把单位分解化为正交投影值测度；Rogers 的构造沿可数投影巢逐级逼近正规部分，使余项及其与正规部分的乘积和换位子都拟幂零。]

单边右移位算子不容许这样的三角化，因而不是 Dunford 谱算子。

最后设 $V : bb(R) -> bb(R)$。方程 $-u'' + V u = lambda u$ 的 Carathéodory 解是指函数对 $(u, u')$：$u'$ 连续，$u$ 以 $u'$ 为导数，且 $u'(b) - u'(a) = integral_a^b (V(t) - lambda) u(t) dif t$。以 $x_0$ 为基点的基本解 $theta$、$phi$ 分别满足初值 $(1, 0)$ 与 $(0, 1)$，其 Wronskian 恒为 $1$；它们关于 $lambda$ 为整函数并满足阶 $1/2$ 的增长估计。当 $op("Im") lambda != 0$ 且 $x_0 < b$ 时，Weyl 圆盘 $D_b(x_0, lambda)$ 由
$ (op("Im") lambda)^2 integral_(x_0)^b norm(theta(t) + m phi(t))^2 dif t <= op("Im") lambda * op("Im") m $
定义，它恰是半径为 $(2 abs(op("Im") lambda) integral_(x_0)^b norm(phi(t))^2 dif t)^(-1)$ 的闭圆盘，Dirichlet $m$-函数 $-theta(b)/phi(b)$ 在其边界上。圆盘随 $b$ 嵌套，交集非空，其中任一点给出右端 Titchmarsh–Weyl 函数 $m_+(x_0, lambda)$；Weyl 解 $psi_+ = theta + m_+ phi$ 属于 $L^2([x_0, infinity))$。

#theorem[Weyl 择一性与本质自伴性][设 $V$ 局部可积。若在某一点 $(x_0, lambda_0)$ 处 $theta$ 与 $phi$ 同时属于 $L^2([x_0, infinity))$，则一切解都平方可积；否则 $V$ 在 $+infinity$ 处为极限点，此时 $m_+$ 在 $bb(C) without bb(R)$ 上全纯，Weyl 半径趋于 $0$，有限区间 Dirichlet $m$-函数局部一致收敛于 $m_+$，且 $m_+(b) - m_+(a) = integral_a^b (-m_+(t)^2 + V(t) - lambda) dif t$。在 $(0, infinity)$ 上，极小算子 $T_0 = -dif^2/dif x^2 + V$ 本质自伴，当且仅当 $V$ 在 $0^+$ 与 $+infinity$ 两端均为极限点。]

#proof[圆盘的嵌套性与紧性给出交的非空性；极限点情形半径趋于零，圆盘收缩为一点，由此得到 $m$-函数的全纯性与 Riccati 方程；半直线上的结论则由边界 Wronskian 项消失及亏格子空间的刻画推出。]

极限点的充分条件包括 $V(x) >= -k x^2$、远端有下界与 Reed–Simon 比较判据。自由粒子 $V = 0$ 是极限点，$V(x) = 1 - e^(4x)$ 给出极限圆的例子。
