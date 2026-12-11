== 指数和的 Hankel 秩、径向基核与浅层网络的逼近

设 $b = (b_k)_(k in bb(N))$ 是取值于交换环 $R$ 的序列。与它对应的 $m times n$ 阶 Hankel 矩阵是 $H_(m,n)(b) = (b_(i+j))_(0 <= i < m, 0 <= j < n)$；将列的次序颠倒便得到 Prony–Toeplitz 矩阵。它只依赖于序列的前 $m+n-1$ 项，转置仍是同一序列的 Hankel 矩阵，小尺寸矩阵是大尺寸矩阵的主子矩阵。在任何交换半环上，这两种矩阵的秩相同。

#definition[指数和序列][设 $alpha_1, dots, alpha_M, z_1, dots, z_M in R$。由振幅 $alpha_j$ 与节点 $z_j$ 生成的指数和序列是 $b_k = sum_(j=1)^M alpha_j z_j^k$（$k in bb(N)$）。]

#theorem[Kronecker–Prony 秩定理][设 $F$ 为域，节点 $z_1, dots, z_M in F$ 两两不同，振幅 $alpha_j != 0$。若 $M <= n$，则 $n times n$ 阶 Hankel 矩阵 $H_(n,n)(b)$ 的秩等于 $M$。]

#proof[将 $H_(r,s)(b)$ 分解为 $r times M$ 阶与 $M times s$ 阶 Vandermonde 矩阵夹一个对角阵之积，秩不超过 $M$ 立即得出；当 $r, s >= M$ 时两个 Vandermonde 矩阵均满秩，故秩达到 $M$。]

一般 $r times s$ 阶 Hankel 矩阵的秩不超过 $M$，且在 $r, s >= M$ 时恰为 $M$；$M times (M+1)$ 阶 Prony–Toeplitz 矩阵的秩也是 $M$。$M times M$ 阶 Hankel 矩阵的行列式有精确的 Vandermonde 型公式，在上述条件下非零。

径向基函数由单变量径向核生成：薄板样条核 $phi_k(r) = r^(2k) log r$（$k >= 1$ 时在 $r = 0$ 处取值 $0$，连续且为偶函数，在 $(0,1)$ 上为负，在 $r > 1$ 时为正），以及径向幂核 $psi_nu(r) = r^nu$（$nu > 0$ 时在 $[0, infinity)$ 上连续）。给定中心 $c in bb(R)^d$，平移是 $x mapsto phi(norm(x - c))$；插值矩阵 $(phi(norm(x_i - x_j)))_(i,j)$ 对称，对角元为 $phi(0)$，其主子矩阵仍是以中心前缀构成的插值矩阵，径向幂插值矩阵在中心作正伸缩时按齐次方式变化，非奇异性则保持不变。

由于 $x mapsto norm(x - c)^2$ 处处实解析，两种核的平移在每个 $y != c$ 处都实解析。反之，$k >= 1$ 时的薄板样条平移、以及 $nu > 0$ 不是偶自然数时的径向幂平移，在中心 $c$ 处都不实解析；两两不同中心的这类平移在任意开集上线性无关。一维情形里 $t mapsto phi_k abs(t - t_0)$ 不满足任何系数在 $t_0$ 处实解析的二次关系。

#definition[脊函数网络与假设空间][设 $sigma : bb(R) -> bb(R)$。方向 $w in bb(R)^d$、偏置 $b in bb(R)$ 的脊原子是 $x mapsto sigma(lr(chevron.l w, x chevron.r) + b)$；宽度为 $N$ 的浅层网络取 $f(x) = sum_(j=1)^N a_j sigma(lr(chevron.l w_j, x chevron.r) + b_j)$。假设空间 $cal(H)_sigma$ 是所有脊原子张成的实线性空间，它等于所有宽度类 $cal(H)_(sigma,N)$ 的并。]

参数 $(a, w, b)$ 可与 $bb(R)^(N d + 2N)$ 的坐标向量互相拉平，宽度类关于零填充单调嵌套。激活 $sigma in C^k$ 时脊原子与网络求值都是 $C^k$ 的，连续激活给出连续函数。以 $P_(w,b) = lr(\{ x | lr(chevron.l w, x chevron.r) + b = 0 \})$ 记划分超平面：当 $w != 0$ 时，$x$ 到它的距离是 $abs(lr(chevron.l w, x chevron.r) + b) / norm(w)$，闭球与它相交当且仅当该距离不超过半径。

对 ReLU 网络可作规范化的定向描述。定向锥 $cal(O)_+ subset bb(R)^d without {0}$ 是凸锥，且与 $-cal(O)_+$ 一起划分非零向量，字典序锥是标准的例子。非退化网络可改写为规范化形式 $x mapsto b_2 + sum_(j=1)^N Delta_j (sigma_j (lr(chevron.l frak(n)_j, x chevron.r) - o_j))_+$，其中 $frak(n)_j$ 是 $cal(O)_+$ 中的单位法向。令 $P_j$ 为折线超平面，$A_j$ 为激活域，则该响应在 $union.big_j P_j$ 之外 Fréchet 可微，微分为 $sum_j chi_(A_j)(x) sigma_j Delta_j frak(n)_j$；单个 ReLU 神经元在其折线超平面上处处不可微。

#theorem[连续激活的紧集一致逼近][设 $sigma : bb(R) -> bb(R)$ 连续。则有限脊组合 $x mapsto sum_i c_i sigma(lambda_i x + theta_i)$ 能在每个紧区间上一致逼近任意连续函数，当且仅当 $sigma$ 不与任何多项式在 $bb(R)$ 上处处相等。]

#proof[充分性先对光滑非多项式激活用差分构造出各阶幂函数，再经多元多项式合成与紧集上的 Weierstrass 逼近过渡到一般连续激活；必要性则利用多项式激活的脊组合仍落在多项式空间中，从而给出统一的误差下界。]

特别地，光滑非多项式函数、有界非常数的 $C^k$ 函数、双曲正切、sigmoid、ReLU、指数函数以及不连续的 Heaviside 阶跃都是这种激活，而多项式与常值函数不是。于是对紧集 $K subset bb(R)^d$，任意连续非多项式激活的浅层网络在 $C(K)$ 中一致稠密；对有界非常数连续激活得到 Cybenko 定理，向量值网络逼近 $bb(R)^r$ 值函数的情形同样成立；有界非常数 $C^k$ 激活还给出 $C^k(K)$ 中的稠密性。设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域、$1 <= p < infinity$，则由有界非常数 $C^k$ 激活的浅层网络张成的子空间在 $W^(k,p)(Omega)$ 中稠密，并具有宽度阈值形式。

#theorem[Mhaskar 定量速率][设 $d >= 1$。存在只依赖于 $d$ 的常数 $mu_d > 0$，使得对任意光滑非多项式激活 $sigma$、任意 $R > 0$ 与立方体 $[-R, R]^d$ 上的 $C^1$ 函数 $f$，宽度为 $M$ 的浅层网络的逼近误差以 $M^(-1/2)$ 的量级衰减。]

#proof[Corominas 定理保证存在一点使激活的各阶导数全非零，于是固定宽度 $(K+1)^d <= M$ 的网格差分可以合成任意坐标次数不超过 $K$ 的多元多项式，再与 Chebyshev–Jackson 的 $C^1$ 逼近速率结合。]

Corominas 定理本身给出：光滑函数不是多项式，当且仅当存在一点使它的各阶导数全部非零。二次激活 $t mapsto t^2$ 的网络则不能以小于 $1/4$ 的误差逼近 $x mapsto x^3$。

#theorem[分支–主干网络的算子逼近][设 $X$ 为拓扑空间，$K_1 subset X$ 非空，$K_2 subset bb(R)^d$ 紧，$V subset C(K_1, bb(R))$ 紧，$G : V -> C(K_2, bb(R))$ 连续。则对任意 $epsilon > 0$，存在有限个传感器点 $y_1, dots, y_N in K_1$、连续函数 $phi_1, dots, phi_K$ 与主干浅层网络 $psi_1, dots, psi_K : bb(R)^d -> bb(R)$，使得 $abs(G(u)(x) - sum_(k=1)^K phi_k(u) psi_k(x)) < epsilon$ 对所有 $u in V$、$x in K_2$ 成立，并且每个 $phi_k$ 可由以 $u mapsto u(y_j)$ 为输入的浅层网络实现。]

#proof[先用紧空间上的 Schauder 帐篷单位分解把 $G$ 一致逼近为有限个张量项之和，再由 Stone–Weierstrass 定理用有限传感器点上的多项式逼近各分支函数，最后用浅层网络逼近这些多项式与主干函数。]
