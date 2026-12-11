== 碰撞、输运、守恒律与解耦不等式

在 $bb(R)^d$ 中考虑二体弹性碰撞。给定单位偏转方向 $omega in bb(S)^(d-1)$，碰撞后的速度为
$ v' = v - chevron.l (v - v_*) chevron.r omega, quad v_*' = v_* + chevron.l (v - v_*) chevron.r omega, $
而 $T_omega : (v, v_*) mapsto (v', v_*')$ 是 $bb(R)^d times bb(R)^d$ 上对合的线性保测变换。

#definition[碰撞算子][设碰撞核 $B(z, omega) >= 0$ 可测、关于角度可积且增长温和，角截面为 $A(z) = integral_(bb(S)^(d-1)) B(z, omega) dif omega$。Boltzmann 碰撞算子定义为
$ Q(f, f)(v) = integral_(bb(R)^d) integral_(bb(S)^(d-1)) B(v - v_*, omega) lr(( f(v') f(v_*') - f(v) f(v_*) )) dif omega dif v_*. $]

#theorem[Boltzmann H 定理][若 $f > 0$ 且碰撞积分可积，则由碰撞核与 $log f$ 的增量构成的熵产生率 $D(f)$ 非负，且
$ - integral_(bb(R)^d) Q(f, f)(v) log f(v) dif v = D(f) >= 0. $
等号成立当且仅当在 $lr(\{ B(v - v_*, omega) > 0 \})$ 上几乎处处有细致平衡 $f(v') f(v_*') = f(v) f(v_*)$。]
#proof[利用 $T_omega$ 的对合性与保测性作变量替换，并作 Darrozès–Guiraud 四重对称化，熵产生即化为 $(a - b)(log a - log b) >= 0$ 型的积分。]

特别地，Maxwell 分布 $cal(M)_(rho, u, T)(v) = rho (2 pi T)^(-d/2) exp(- norm(v - u)^2 / (2 T))$ 是碰撞算子的平衡态，而质量、动量与动能在碰撞下守恒。

线性输运方程的情形与之平行。设 $E$ 为有限维实内积空间，$mu$ 为其上的加性 Haar 测度，$rho_epsilon$ 为标准磨光子。Friedrichs 交换子
$ R_epsilon(b, u)(x) = integral_E u(y) lr(( chevron.l b(x) - b(y), nabla rho_epsilon (x - y) chevron.r + op("tr")("Db"(y)) rho_epsilon (x - y) )) dif mu(y) $
对 $b in W^(1,1)_("loc")(E)$ 与本质有界的 $u$ 在每个紧集上依 $L^1$ 收敛于零，这只需把差商的一致 $L^1$ 估计与磨光核的缩放恒等式结合起来。

#theorem[DiPerna–Lions 重整化定理][设漂移场 $b$ 及其空间弱导数 $"Db"$ 在 $(0, T) times E$ 上局部可积并满足相应的可积性界。若 $u in L^infinity((0, T) times E)$ 是 $partial_t u + chevron.l b, nabla_x u chevron.r = 0$ 的弱解，初值为 $u_0$，则对任意 $C^1$ 函数 $beta$，$beta(u)$ 也是同一输运方程的弱解，初值为 $beta(u_0)$。特别地，弱解唯一，并具有 $L^p$ 稳定性、$L^infinity$ 压缩性与极值原理。]
#proof[磨光后出现的交换子由上述引理在局部 $L^1$ 中消失，零速度与常速度两种基本情形直接验证。]

条件不可减弱：$b(x) = 2 op("sgn")(x) sqrt(abs(x))$ 虽属于 $W^(1,1)_("loc")$，其散度却无界，此时锥形指示函数 $u(t, x) = 1_(abs(x) < t^2)$ 给出零初值的非零重整化解。

#definition[Kružkov 熵解][设 $F in C^1(bb(R); bb(R)^d)$。称局部可积的 $u$ 为 $partial_t u + op("div")_x F(u) = 0$ 的熵解，若对每个 $k in bb(R)$ 与非负的 $phi in C_c^infinity$，
$ integral lr(( abs(u - k) partial_t phi + chevron.l op("sgn")(u - k) (F(u) - F(k)), nabla_x phi chevron.r )) dif x dif t >= 0, $
并且在 $t = 0$ 时取初值 $u_0$。]

#theorem[标量守恒律的适定性][对任意维数 $d >= 1$、$C^1$ 通量 $F$ 与 $u_0 in L^infinity(bb(R)^d)$，熵解存在且在每个时刻几乎处处唯一，并满足 $L^1$ 压缩
$ norm(u(t) - v(t))_(L^1) <= norm(u_0 - v_0)_(L^1), $
以及极值原理、比较原理与有限传播速度。]
#proof[存在性来自 Lax–Friedrichs 格式：格式单调、保持 $L^infinity$ 界并满足离散熵不等式，分片常值延拓具有一致的 $L^1$ 平移与时间连续模，由 Fréchet–Kolmogorov 紧性抽取子列后把离散熵不等式传至极限。唯一性与压缩性则由变量加倍与 Kato 锥估计得到。]

作为严格双曲系统的例子，通量 $F(u_0, u_1) = (-u_0, u_1)$ 的特征速度为 $-1 < 1$，其解沿特征反向传播，形如 $(x, t) mapsto (a(x + t), b(x - t))$；自相似的两波 Riemann 扇满足 Lax 熵不等式，并具有有限传播速度与 $L^1$ 稳定性。

解耦不等式始于投影估计：$n = k + 2$ 维的连续 Loomis–Whitney 不等式由 Fubini 定理与迭代 Hölder 不等式得到，Guth 的尺度归纳则给出坐标对齐管族的 $R^epsilon$ 多线性 Kakeya 不等式，并推广到抛物面法向管的 $nu$-横截族。一般框架以混合范数 $ell^q(s; L^p(mu))$ 与最优常数表述：$ell^2 L^p$ 界可由离散 Hölder 升级为 $ell^p L^p$ 界，常数在多尺度细分下次乘、在测度缩放下不变。

#theorem[弯曲超曲面的解耦不等式][设 $phi in C^3([-1,1]^m)$ 的 Hessian 在 $[-1,1]^m$ 上定号且 $abs(op("det") D^2 phi) >= K^(-1)$。对 $2 <= p <= 2(m+2)/m$ 与任意 $epsilon > 0$，把 $[-1,1]^m$ 分割为边长 $delta^(1/2)$ 的立方体 $cal(T)$，则存在只依赖于 $m, p, K, epsilon$ 的常数 $C_epsilon$，使 Fourier 支集分别落在 $phi$ 的图上厚度 $delta$ 的邻域内的 Schwartz 函数族 $lr(\{ f_c \})$ 满足
$ norm( sum_(c in cal(T)) f_c )_(L^p(bb(R)^(m+1))) <= C_epsilon lr(( sum_(c in cal(T)) norm(f_c)_(L^p)^2 ))^(1/2), $
其 $ell^p(L^p)$ 变体亦成立。]
#proof[先对标准椭圆抛物面作球膨胀与多尺度归纳，再用 Hessian 对角化、二阶 Taylor 逼近与仿射重标度把结论搬到一般的定号 Hessian 曲面；负定情形由反射得到。]

一维情形中，若 $eta in C^2([-1,1])$ 且 $c_eta <= abs(eta'') <= M$，则对 $2 <= p <= 6$ 有相应的 $ell^2(L^p(bb(R)^2))$ 解耦；其证明沿 $K$-进区间分解、抛物重标度与宽窄归纳进行，最后由 $L^2$ 与 $L^6$ 两个端点的混合范数插值得出。

离散方向上，在模 $p^(k N)$ 的剩余类群上取矩曲线延拓算子与 $ell^2 L^(k(k+1))$ 混合范数，记 $D_k(p, N)$ 为相应的解耦常数。则
$ 1 <= D_k(p, N) <= p^(N/2), $
而 $k = 1$ 时 $D_1(p, N) = 1$。双线性常数 $B_r(p, k, N; a, b)$ 满足平凡细分估计、Hölder 插值
$ B_r(a, b) <= B_(r-1)(a, b)^((k-r)/(k-r+1)) B_(k-r)(b, a)^(1/(k-r+1)) $
以及抛物重标化上界 $B_r(a, b; N) <= D_k(N-a)^(e_r/q) D_k(N-b)^((q-e_r)/q)$，其中 $e_r = r(r+1)$、$q = k(k+1)$；与低次解耦结合的同余提升和 $dif u / u^2$ 型压缩迭代给出严格指数增益，为 Vinogradov 均值定理的证明提供离散框架。
