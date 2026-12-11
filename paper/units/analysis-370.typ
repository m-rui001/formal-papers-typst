== 外域上的聚焦薛定谔方程：临界指数、能量与基态

设 $N >= 1$，$Omega subset.eq bb(R)^N$ 为开集，$H_0^1(Omega) = W_0^(1,2)(Omega)$ 为齐次 Dirichlet Sobolev 空间。本节讨论该空间上的定常聚焦非线性薛定谔方程
$ -Delta u + lambda u + V(x) u = abs(u)^(p-2) u $
的变分结构，并给出全空间自治方程的径向正基态及其质量次临界重标度族。

#definition[区域类][开集 $Omega$ 称为外域，若其补集 $bb(R)^N without Omega$ 紧致；称为紧边界域，若其边界 $partial Omega$ 紧致。前者包含整个无穷远区域而只挖去一个紧集，后者只要求边界本身不伸向无穷远，两类区域是本节变分问题的基本舞台。]

#definition[临界指数][质量临界指数与 Sobolev 临界指数分别定义为
$ 2_c(N) = 2 + frac(4, N), quad 2^*(N) = frac(2 N, N - 2). $
当 $2 < p < 2_c(N)$ 时称 $p$ 为质量次临界指数，并定义标度指数
$ s(N, p) = frac(2, N) frac(p - 2, 2_c(N) - p). $
若 $p > 2$，并且在 $N >= 3$ 时还有 $p < 2^*(N)$，则称 $p$ 为能量次临界指数。]

指数 $2_c(N)$ 是使非线性项与 $L^2$ 质量在同一伸缩下同阶的临界幂，$2^*(N)$ 则是 $H^1(bb(R)^N)$ 嵌入 $L^q$ 的临界幂；后者只在 $N >= 3$ 时有意义，这正是能量次临界条件在低维不施加上界的原因。当 $2 < p < 2_c(N)$ 时，$s(N, p) > 0$，它记录了质量与非线性项在保质量伸缩下的相对变化率，后面的重标度族正以它为参数。

在 $H_0^1(Omega)$ 中，元素由其 $L^p$ 值分量唯一决定，因此值映射 $W_0^(1,p)(Omega) -> L^p(Omega)$ 是单射；将 $u in W_0^(1,p)(Omega)$ 零延拓到 $bb(R)^N$ 后，其值分量在 $Omega$ 上与 $u$ 一致而在 $bb(R)^N without Omega$ 上为零。图范数恒等式
$ norm(u)_(W_0^(1,2)(Omega))^2 = norm(u)_(L^2(Omega))^2 + norm(nabla u)_(L^2(Omega))^2 $
把函数值与弱梯度两部分联系在一起，而两个弱梯度的 $L^2$ 配对可按集合积分计算。这些性质连同零延拓算子的相应公式，使得 $H_0^1(Omega)$ 中的变分计算可以按集合积分进行。在全空间的情形，零延拓是恒等，故 $W_0^(1,2)(bb(R)^N) = H^1(bb(R)^N)$，两种写法可以互换。

#lemma[平移、伸缩与保质量伸缩][在全空间 $H^1(bb(R)^N)$ 上，$T_y u(x) = u(x - y)$ 给出线性等距同构；$D_t u(x) = u(t x)$（$t > 0$）给出连续线性同构，其逆为 $D_(t^(-1))$。对 $u in H^1(bb(R)^N)$ 令
$ u_t = t^(N / 2) D_t u, $
则 $u_t$ 与 $u$ 的 $L^2$ 范数相同，即该伸缩保持质量。]

#definition[能量泛函与弱解][对 $rho > 0$，质量球面为
$ S_rho(Omega) = lr(\{ u in H_0^1(Omega) | norm(u)_(L^2(Omega)) = rho \}). $
自治能量泛函为
$ E_infinity(u; Omega) = frac(1, 2) norm(nabla u)_(L^2(Omega))^2 - frac(1, p) integral_Omega abs(u(x))^p dif x, $
自治作用量为 $E_(lambda, infinity)(u; Omega) = E_infinity(u; Omega) + frac(lambda, 2) norm(u)_(L^2(Omega))^2$。带势情形在此基础上添加
$ frac(1, 2) integral_Omega V(x) u(x)^2 dif x, $
得到能量 $E(u)$ 与作用量 $E_lambda(u)$。称 $u in H_0^1(Omega)$ 为弱解，若对每个 $phi in H_0^1(Omega)$ 都有
$ integral_Omega (nabla u dot nabla phi + lambda u phi + V(x) u phi) dif x = integral_Omega abs(u)^(p-2) u phi dif x. $]

#lemma[Nehari 恒等式][设 $p > 2$，$u in H_0^1(Omega)$ 为弱解。则
$ norm(nabla u)_(L^2(Omega))^2 + lambda norm(u)_(L^2(Omega))^2 + integral_Omega V(x) u(x)^2 dif x = integral_Omega abs(u(x))^p dif x. $]
#proof[在弱形式中取试验函数 $phi = u$，整理即得。]

Nehari 流形 $cal(N)_lambda(Omega; V)$ 由非零的 $u in H_0^1(Omega)$ 组成，其中 $V u^2$ 与 $abs(u)^p$ 在 $Omega$ 上可积，并满足上述恒等式。它是作用量 $E_lambda$ 的自然约束：恒等式左端正是 $E_lambda$ 的二次部分，右端则是其非线性部分，因此流形上的点使这两部分相等。取 $V = 0$、$Omega = bb(R)^N$，弱解的定义即给出全空间自治方程 $-Delta u + lambda u = abs(u)^(p-2) u$ 的弱解，而 $H_0^1(bb(R)^N) = H^1(bb(R)^N)$。

最后考虑全空间上的自治方程。设 $w in H^1(bb(R)^N)$ 是 $-Delta w + lambda_infinity w = abs(w)^(p-2) w$ 在 $bb(R)^N$ 上的径向正解，$w_"rad"$ 为其径向剖面，$m$ 为其能量，$lambda_infinity$ 为其频率，$c_1$ 为其 Yukawa 前置系数；这样的五元组称为指数 $p$、质量 $rho$ 处的自治径向正基态构型。由于方程是平移不变的，基态可在任意平移下移动而不改变能量与质量，故只须固定一个径向代表；质量次临界条件则保证上述指数 $s(N, p)$ 为正，使重标度在质量增大的方向上不退化。记 $k rho^2$ 为新的质量参数，下面的重标度即由它给出。

#theorem[质量次临界重标度][设 $2 < p < 2_c(N)$，$k > 0$，并记 $s = s(N, p)$。定义
$ w_(k rho^2) = k^(s / (p - 2)) D_(k^(s / 2)) w, quad w_(k rho^2, "rad")(r) = k^(s / (p - 2)) w_"rad"(k^(s / 2) r), $
当 $k <= 0$ 时约定二者为零。则相应的能量、频率与前置系数为
$ m_(k rho^2) = k^(1 + s) m, quad lambda_(k rho^2) = k^s lambda_infinity, quad c_k = c_1 k^(s (1 / (p - 2) - (N - 1) / 4)). $]
#proof[前两式是幅值 $k^(s / (p - 2))$ 与伸缩 $D_(k^(s / 2))$ 复合的直接结果；后三式由 $D_t$ 下 $L^2$ 范数与梯度范数的缩放律、$s$ 的定义以及径向剖面的远场渐近代入算出。]
