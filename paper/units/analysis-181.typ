== 积分方程：Volterra 预解式、Grönwall 不等式与配置收敛

设 $E$ 为 Banach 空间，$a <= b$，核 $K$ 在 $[a,b] times [a,b]$ 上联合连续且取值于有界线性算子。锚定于 $a$ 的 Volterra 算子为 $(cal(V)_K u)(t) = integral_a^t K(t,s) u(s) dif s$，其迭代核由 $K_0 = K$ 与 $K_(n+1)(t,s) = integral_s^t K(t,tau) compose K_n(tau,s) dif tau$ 递推，预解核为 $R_K = sum_(n>=0) K_n$。

#lemma[阶乘估计][若 $norm(K(t,s)) <= M$，则 $norm(K_n(t,s)) <= M^(n+1) abs(t-s)^n / n!$，从而 $norm(R_K(t,s)) <= M e^(M abs(t-s))$。]

#proof[对 $n$ 归纳并对单纯形积分即得阶乘估计，预解核的界由指数级数求和得到。]

#theorem[第二类 Volterra 方程的适定性][对任意连续 $f$，方程 $u - cal(V)_K u = f$ 在 $C([a,b];E)$ 中有唯一解，且 $u(t) = f(t) + integral_a^t R_K(t,s) f(s) dif s$；解满足形如 $norm(u(t)) <= C e^(M(t-a))$ 的先验界。]

#proof[阶乘估计给出 Neumann 级数的一致收敛，代入方程并用预解核方程验证；唯一性由同一估计作用于两个解之差得到。]

标量情形中，核与预解核定义在闭三角形 $cal(T) = lr(\{ (x,y) | a <= y <= x <= b \})$ 上，预解核满足 $l(x,y) - k(x,y) = integral_y^x l(x,tau) k(tau,y) dif tau$ 以及指数界 $abs(l(x,y)) <= K e^(K(x-y))$。由此得到连续函数空间上的双向反演：$w = u - V_k u$ 当且仅当 $u = w + V_l w$。在 $L^2(a,b)$ 上，恒等算子加减三角 Volterra 算子均有界可逆。核的光滑性会传递：$k in C^1(cal(T))$ 时预解核与三角算子保持 $C^1$；$k in C^2(cal(T))$ 时它们把 $W^{2,2}(a,b)$ 映入自身，并给出弱一、二阶导数的显式公式。

半直线上，指数加权空间 $lr(\{ x | sup_(t >= 0) e^(-gamma t) norm(x(t)) < infinity \})$ 完备；非线性 Picard–Volterra 积分算子在 $L < gamma$ 时为压缩，故闭的非空不变集上存在不动点。标量第二类方程在紧区间上的解可在加权尾压缩条件 $integral_V^u e^(-kappa(u-v)) abs(K(u,v)) dif v <= theta < 1$ 下延拓到 $[V,infinity)$，而半直线上的唯一性不需要任何增长条件。

#theorem[Grönwall 型不等式][设 $1 <= p < q <= infinity$，$A, w >= 0$。若非负函数 $f in L^q(t_0,T)$ 满足 $f(t) <= A + w (integral_(t_0)^t f(s)^p dif s)^(1/p)$ 几乎处处成立，则存在仅依赖 $t_0,T,p,q,w$ 的常数 $C$ 使 $norm(f)_(L^q) <= C A$；当 $A = 0$ 时 $f = 0$ 几乎处处。其 $p = 1$ 的情形退化为线性 Grönwall 不等式。]

#proof[迭代积分不等式并用 Hölder 不等式控制余项，再取 $L^q$ 范数。]

迭代型引理及其弱奇异变体也成立：若 $phi_0 <= M$ 且 $phi_(n+1)(t) <= C integral_0^t phi_n(s) dif s$，则 $phi_n(t) <= M (C t)^n / n!$；核换成 $(t-s)^(-1/2)$ 时，相应的积分不等式迫使非负有界解恒为零。任意阶 $beta > 0$ 的分数阶情形中，弱奇异预解级数可闭式求和为 $w Gamma(beta)(t-s)^(beta-1) E_(beta,beta)(w Gamma(beta)(t-s)^beta)$，从而得到 Mittag–Leffler 型界；对尺度函数 $psi$ 的 $psi$-分数阶变体，只需以 $psi(t) - psi(a)$ 替换 $t - a$，等号由同一 Mittag–Leffler 函数达到。

Hammerstein 算子的基础是连续核 Fredholm 算子、节点求积泛函与 Nemytskii 叠加映射的连续性。基数 Lagrange 基满足 $L_i(x_j) = delta_(i j)$，线性无关并诱导插值投影 $P v = sum_j v(x_j) L_j$，其范数由 Lebesgue 常数控制。

#theorem[插值投影的刻画][设 $D$ 为紧 Hausdorff 空间，节点互异，$X_n$ 为维数不超过节点个数的子空间，$P$ 为到 $X_n$ 的插值投影。则 $X_n$ 的维数等于节点个数，$X_n$ 由唯一的基数 Lagrange 基张成，并且 $P r = 0$、$P r$ 在所有节点处为零、$r in X_n$ 三者互相等价。]

#proof[基给定时间值条件直接决定 $P$ 在 $X_n$ 上的作用；一般情形先由维数恒等式推出基的存在唯一性，再逐点比较。]

设 $H : E -> E$ 全局 Lipschitz，$g$ 连续。初值问题 $u' = -u + H(u) + g$、$u(0) = v$ 的解在 $[0,T]$ 上连续可微，并等价于 Volterra 积分形式与 Duhamel 公式 $u(t) = e^(-t) v + integral_0^t e^(-(t-s)) (H(u(s)) + g(s)) dif s$。存在性由压缩映射得到，唯一性由 Grönwall 不等式得到；包含初值、$H$ 与 $g$ 的闭子空间保持解。

#theorem[配置解的准最优性与收敛][设 $P$ 为有界投影，$u_P$ 是以投影数据得到的解。则 $(1 + norm(P))^(-1) norm(u - P u)_infinity <= norm(u - u_P)_infinity <= C norm(u - P u)_infinity$，其中 $C$ 仅依赖 $norm(P)$、$L$ 与 $T$。若有界投影列 $P_n$ 逐点强收敛于恒等算子，则相应配置解在 $[0,T]$ 上一致收敛于 $u$，且上述界中的常数可与 $n$ 无关。]

#proof[把 $P u$ 视为投影方程的近似解，由 Duhamel 公式与 Grönwall 不等式得上界；下界由 $u - P u = (u - u_P) - P(u - u_P)$ 得到。逐点强收敛与一致有界原理给出算子范数的一致有界性，再由连续轨道上的一致收敛推出结论。]

脉冲网格 $0 = tau_0 < dots < tau_(m+1) = T$ 上的分段连续空间 $cal("IC")([0,T];E)$ 由在每个 $[tau_j, tau_(j+1)]$ 上连续、在内节点左连续且右极限有限的函数组成，范数为上确界范数；每个内节点处有跳跃 $Delta z(tau_(j+1)) = z(tau_(j+1)^+) - z(tau_(j+1)^-)$，减去阶跃和后即在整个区间上连续。当 $0 < kappa < 1$ 时，阶为 $kappa$ 的 Caputo 分数阶问题与相应的积分方程等价，改用正则化导数后无需 $C^1$ 假设。

#theorem[脉冲分数阶 Volterra 方程的全局适定性][设 $0 < p < kappa < 1$，$z_0 in E$，脉冲映射连续。则带脉冲的分数阶 Volterra 积分方程在 $cal("IC")([0,T];E)$ 中存在唯一解，并满足一致先验界 $norm(z(t)) <= k_1 (1 + D^* E_kappa(k_2 Gamma(kappa) T^kappa))^m E_kappa(k_2 Gamma(kappa) T^kappa)$。]

#proof[先由脉冲弱奇异分数阶 Grönwall 不等式得到先验界，再在分段连续空间中对分数阶积分算子作 Picard 迭代；全程不需要非线性项的小 Lipschitz 条件。]

区间 $(a,b]$ 上因子 $1 + alpha(dif u)$ 的乘积积分由剖分乘积的网格极限定义，极限唯一；当区间函数可加且被单调右连续函数的增量控制时，它在相邻区间上可乘，连续单调函数 $A$ 的增量给出 $e^(A(b)-A(a))$。相应的 Stieltjes 乘积积分 Volterra 方程在离散与 Lebesgue–Stieltjes 两种情形下均存在唯一解，而跳跃因子 $1 + c x = 0$ 时存在性与唯一性均失效。

卷积与部分积分算子方面，$phi in L^1(E;bb(C))$ 给出 $L^2(E;bb(C))$ 上的有界卷积算子，范数不超过 $norm(phi)_1$，在 Fourier 变换下它是乘子 $hat(phi)$；实核对应的算子自伴当且仅当 $hat(phi)$ 处处取实值。乘积空间上连续核积分算子紧，部分积分算子及其和张成三粒子模型算子；对紧自伴的 $K_1$、$K_2$，张量和的谱为 $sigma(K_1) + sigma(K_2)$，两因子均无限维时本质谱为 $sigma(K_1) union sigma(K_2)$。
