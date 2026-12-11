== 增生算子、非线性发展方程与 Kato 双曲发展族

设 $E$ 为实赋范空间。对 $k, z in E$ 令 $q(t) = (norm(k + t z) - norm(k)) / t$。范数的凸性保证 $q$ 在 $(0, infinity)$ 上单调不减，因而右极限 $lim_(t -> 0^+) q(t)$ 存在并等于其下确界。在实内积空间中，括号化为 $lr(chevron.l z, k chevron.r)_+ = (z, k) / norm(k)$（$k != 0$），其中 $(z, k)$ 表示内积。

#definition[半内积括号与增生算子][
上、下半内积括号分别定义为
$ lr(chevron.l z, k chevron.r)_+ = op("inf")_(t > 0) q(t), quad lr(chevron.l z, k chevron.r)_- = - lr(chevron.l -z, k chevron.r)_+ . $
多值算子 $A$ 的图为 $lr(\{ (x, u) | u in A x \})$，有效定义域为 $D(A) = lr(\{ x | A x != emptyset \})$。称 $A$ 为增生的，若对任意 $u in A x$、$v in A y$ 与 $t > 0$ 有
$ norm(x - y) <= norm(x - y + t (u - v)) . $
若 $A$ 增生，且对每个 $t > 0$ 与每个 $z in E$，方程 $x + t u = z$（$u in A x$）有解，则称 $A$ 为 $m$-增生的。
]

#lemma[括号的性质与预解式][
括号关于 $(z, k)$ 联合上半连续，并满足径向平移恒等式
$ lr(chevron.l z + alpha k, k chevron.r)_+ = lr(chevron.l z, k chevron.r)_+ + alpha norm(k) . $
算子 $A$ 增生当且仅当 $lr(chevron.l u - v, x - y chevron.r)_+ >= 0$（$u in A x$，$v in A y$）。若 $A$ 是 $m$-增生的，则预解式 $J_t = (I + t A)^(-1)$ 对 $t > 0$ 是 $1$-Lipschitz 的，且 $A$ 的图在 $E times E$ 中是闭的。
]

#proof[前两条由凸函数的单调差商直接得到；第三条把增生不等式用于 $J_t z$ 与 $J_t w$ 的两个解对，闭图性则由括号的上半连续性与非负性的极限封闭性推出。]

在内积空间中，增生性等同于单调性 $lr(chevron.l u - v, x - y chevron.r) >= 0$。$m$-增生算子的典型例子是 $x mapsto x^3$ 与多值符号函数 $x mapsto op("sgn")(x)$，而 $x mapsto -x$ 不是增生的。

对于含有限个跳跃点的轨道，需要分片连续函数空间 $op("PC")([a, b]; X)$：其中的函数在 $[a, b] without J$ 上连续，在每个跳跃点左连续并有右极限。它关于一致范数成为 Banach 空间；每个分片连续函数在 $[a, b]$ 上一致有界，并在 $(a, b]$ 上 Bochner 可积。

为研究发展包含 $u'(t) + A u(t) in f(t)$，取 $[0, T]$ 的严格递增分割并构造隐式 Euler 链
$ (u_(i+1) - u_i) + h_i v_i = h_i f_i, quad v_i in A u_(i+1) . $
可积函数可由有界的全局 Lipschitz 函数在 $L^1$ 中任意逼近，避开零测集的采样引理保证采样 $epsilon$-离散化的存在。Kobayashi 双指标估计比较两条不同分割上的 Euler 链，是温和解理论的核心工具。

#definition[温和解][
设 $f$ 在 $[0, T]$ 上可积。称连续函数 $u : [0, T] -> E$ 为初值问题 $u' + A u in f$、$u(0) = u_0$ 的温和解，若对每个 $epsilon > 0$ 存在步长不超过 $epsilon$ 的采样离散化与隐式 Euler 链，其分片常值延拓在 $[0, T]$ 上一致逼近 $u$。
]

#theorem[Crandall–Liggett–Bénilan 生成定理][
设 $E$ 为实 Banach 空间，$A$ 为增生算子，并在对正数倍加法封闭的子集 $C$ 上满足值域条件；特别地，$m$-增生算子满足该条件。若 $f in L^1([0, T]; E)$ 几乎处处取值于 $C$ 且 $u_0 in C$，则初值问题存在唯一的温和解。把各区间 $[0, m + 1]$ 上的解拼接起来，即得 $[0, infinity)$ 上唯一的整体温和解。
]

#proof[由采样离散化与隐式 Euler 链的存在唯一性得到一族 $epsilon$-近似解，Kobayashi 双指标估计给出它们的一致 Cauchy 性，极限即为温和解；唯一性来自 Bénilan 积分压缩不等式 $norm(u(t_2) - v(t_2)) <= norm(u(t_1) - v(t_1)) + integral_(t_1)^(t_2) norm(f(tau) - g(tau)) dif tau$。]

温和解的取值落在 $D(A)$ 的闭包中，且解在每个子区间上的限制仍是温和解。强解是指取值于 $overline(D(A))$、连续且具有弱时间导数并几乎处处满足包含关系的解，古典解还要求在 $(0, T)$ 上连续可微。古典解必为强解，强解几乎处处可微且必为温和解；反之，若 $A$ 由闭集上的连续算子给出，则温和解满足 Bochner 积分方程，进而成为强解，当 $f$ 连续时成为古典解。

分数幂从另一方向刻画线性半群。设 $(S(t))_(t >= 0)$ 为复 Banach 空间 $X$ 上一致有界的复线性 $C_0$-半群，生成元为 $A$。若 $0 in rho(A)$，则对 $0 < theta < 1$ 有 Balakrishnan 负幂
$ (-A)^(-theta) = (sin(pi theta) / pi) integral_0^infinity s^(-theta) R(s, A) dif s , $
它满足矩不等式、互补合成律 $(-A)^(-theta) (-A)^(-(1 - theta)) = R(0, A)$ 与次单位合成律，并与预解式交换。若不假设 $0 in rho(A)$，则改用有界算子 $P = I - R(1, A)$，其分数幂由
$ P^theta = (sin(pi theta) / pi) integral_0^infinity s^(theta - 1) P R_P(s) dif s $
给出，其中 $R_P(s) = (s + 1)^(-1) I + (s + 1)^(-2) R(s / (s + 1), A)$；一般指数 $r >= 0$ 的 $P^r$ 由整数幂与分数部分复合而成，它与 $S(t)$ 及 $R(z, A)$ 交换，并满足矩插值不等式。

#theorem[Batty–Chill–Tomilov 多项式稳定性][
设 $S(t)$ 为复 Hilbert 空间 $H$ 上一致有界的复线性 $C_0$-半群，生成元为 $A$，虚轴除原点外属于预解集。若预解式在虚轴原点附近满足幂型增长条件，则半群作用于适当阶数的 Balakrishnan 负幂后按多项式速率衰减；对定义域中的向量同样如此。
]

#proof[把预解式在虚轴上的界与分数幂的矩插值不等式结合，先得到 $S(t) P^d (I - A)^(-d)$ 的一阶衰减，再用高阶矩插值导出一般速率。]

最后考虑 Kato 的双曲非自治构造。设 $A(t)$ 是实 Hilbert 空间 $H$ 上的闭算子族，其定义域恒等于固定闭算子 $A_0$ 的定义域，并生成满足 Kato 稳定性条件的 $C_0$-半群。在等距网格上取分片常值的步进，即得步进发展算子 $U_n(t, s)$。

#theorem[Kato 双曲发展族][
在上述条件下，步进发展算子 $U_n(t, s)$ 在演化单纯形 $lr(\{ (t, s) | 0 <= s <= t <= T \})$ 上对每个向量一致 Cauchy，其强极限 $W(t, s)$ 满足 $W(t, t) = I$、余循环恒等式 $W(t, s) W(s, r) = W(t, r)$、Kato 指数增长界与联合强连续性。
]

#proof[关键在于图空间：$lambda I - A(t)$ 是图空间到 $H$ 的同构，其逆在 $[0, T]$ 上一致有界且关于时间 Lipschitz 连续。离散扰动链由离散 Gronwall 不等式、Volterra 变易恒等式与一致 $L^1$ 强收敛引理控制，网格间的 Cauchy 差估计给出强极限。]

强极限还满足反向 Bochner 积分恒等式，由此得到图空间上的限制算子族与前向可微性；扰动算子 $B_0(t) = - B(t) (lambda I - A(t))^(-1)$ 在 $[0, T]$ 上强 Bochner 可积，使 Picard–Neumann 型的 Volterra 级数一致收敛。
