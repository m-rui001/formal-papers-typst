== 超椭圆曲线的周期矩阵与不可压 Navier–Stokes 弱解的正则性

设 $g >= 1$，$c in bb(C) without {0}$，分支点 $r_0, dots, r_(2g) in bb(C)$ 的模长严格递增。记 $f(x) = c product_(k=0)^(2g) (x - r_k)$，相应的超椭圆曲线由 $y^2 = f(x)$ 给出。取各分支点的辐角 $alpha_k$（若 $r_0 = 0$ 则令 $alpha_0 = alpha_1$），并在模长区间上分段线性插值，得到连续函数 $theta$，使 $theta(norm(r_k)) = alpha_k$。

#definition[螺旋割线与切割平面上的平方根][螺线极坐标映射定义为 $(rho, phi) mapsto rho op("exp")(i (theta(rho) + phi))$，它给出 $(0, infinity) times (0, 2 pi)$ 到割线平面 $bb(C) without Gamma_r$ 的双射，其中 $Gamma_r$ 是依次连接相邻分支点的螺线段与自 $r_(2g)$ 出发的外射线之并。记 $S_r$ 为全体偶数段 $lr([r_(2m), r_(2m+1)])$ 与该外射线的并。]

#theorem[割线平面上的全纯平方根][在 $bb(C) without S_r$ 上存在全纯函数 $sigma$，满足 $sigma(x)^2 = f(x)$ 与 $sigma(x) != 0$，其对数导数为 $frac(1, 2) sum_(k=0)^(2g) (x - r_k)^(-1) sigma(x)$。在每条割线的两侧，边界值满足 $sigma^- = - sigma^+$。]

#proof[把每条偶数段上的平方根因子写成 $(x - q) op("exp")(frac(1, 2) integral_0^1 frac(gamma'(t), x - gamma(t)) dif t)$，对 $x$ 求导即得两端点处的留数型差；外射线上的因子取定辐角分支。各因子相乘后平方恰为 $f$，符号跳变来自绕分支点一周时对数增量的半个周期。]

周期由这些边界值读出。令 $rho_m$ 为 $norm(r_(2m+1))$ 与 $norm(r_(2m+2))$ 的中点，定义 $A$ 周期 $A_(i m) = integral.cont_(norm(x) = rho_m) frac(x^i, sigma(x)) dif x$，其值与分离环域中所取圆的半径无关；$B$ 周期 $B_(i m)$ 为沿奇数段 $r_(2m+1) -> r_(2m+2)$ 的积分，被积函数在两端点处有可积的平方根倒数奇性。沿割线平面作围道变形，可将 $A$ 周期表示为偶数割线上积分的负的累积和。再在割线平面上令 $F_i(x) = - integral_(norm(x))^infinity frac(s^i, sigma(x(s))) x'(s) dif s$，其中积分沿螺线极坐标的径向射线进行，则 $F_i$ 全纯，导数为 $x^i / sigma(x)$，在无穷远处为 $O(norm(x)^(-1/2))$；它跨过第 $m$ 条奇数段的跳变等于 $A$ 周期，跨过偶数段的跳变等于指标不小于 $m$ 的 $B$ 周期之和。

#theorem[黎曼双线性关系][设 $G$ 为全纯微分 $omega_i = x^i dif x / y$（$0 <= i < g$）的 $L^2$ Gram 矩阵，则周期矩阵满足第一与第二黎曼双线性关系。特别地，$A$ 可逆，$tau = A^(-1) B$ 对称，$op("Im")(tau)$ 正定，并且 $G = A op("Im")(tau) A^H$。]

#proof[第一关系由 $F_i$ 的跳变关系与围道变形得到，第二关系把 $G$ 的积分表达式与 $F_i$ 沿各条割线的增量等同起来；$op("Im")(tau)$ 的正定性则由 $G$ 的正定性传递。]

Gram 矩阵 $G_(i j) = 2 integral_(bb(C)) frac(x^i overline(x^j), norm(f(x))) dif x$ 是 Hermite 正定的，相应的 Bergman 核密度为 $B_X(x) = frac(op("Re")(m(x)^H G^(-1) m(x)), norm(f(x)))$，在分支轨迹之外严格为正，并满足 Bergman–Siegel 恒等式 $B_X(x) = frac(Q(tau, A^(-1) m(x)), norm(f(x)))$；在局部分支坐标 $z = sqrt(x)$ 下，密度为 $4 norm(z)^2 B_X(z^2)$。当首项系数与分支点随参数 $w$ 全纯变化时，可在一处固定锚定分支，得到关于 $(w, x)$ 联合全纯的平方根，端点处的奇性用二次帽变换消去，于是 $A$、$B$ 与 $tau$ 都随 $w$ 全纯变化。

#theorem[Griffiths–Berndtsson 次调和性][沿任意全纯族 $y^2 = c(w) product_k (x - r_k(w))$，其中分支点两两不同且 $c$ 处处非零，函数 $log B_X$ 关于 $w$ 是多重次调和的。]

#proof[将 $B_X$ 写成 Siegel 二次型与 $norm(f)$ 之商，前者由周期矩阵的全纯变化给出次调和性，后者的对数是调和的。]

现在转向不可压 Navier–Stokes 方程。

#definition[弱解与抛物缩放][设初值 $u_0 in L^2(bb(R)^3)$ 且分布无散。称 $u$ 为 $bb(R)^3 times (0, T)$ 上的 Leray–Hopf 弱解，若它满足分布意义下的 $partial_t u - Delta u + (u dot nabla) u + nabla pi = 0$ 与 $op("div") u = 0$，并具有能量不等式；适定弱解还要求压力 $pi$ 局部属于 $L^(3/2)$。抛物缩放为 $u_lambda(x, t) = lambda u(lambda x, lambda^2 t)$ 与 $pi_lambda(x, t) = lambda^2 pi(lambda x, lambda^2 t)$，据此定义尺度不变的动能泛函 $A(u; z_0, r)$、$L^3$ 速度泛函 $C(u; z_0, r)$、$L^(3/2)$ 压力泛函 $D(pi; z_0, r)$ 与 Dirichlet 耗散泛函 $E(u; z_0, r)$。若在某顶闭抛物柱上各阶空间导数连续且关于时间可微，则称柱顶为正则点。]

#theorem[球上的尺度协变 Sobolev 嵌入][存在仅依赖维数的常数 $C > 0$，使对任意开球 $B = B(x_0, a) subset bb(R)^3$ 与每个坐标属于 $W^(1,2)(B)$ 的向量场 $w$，有 $norm(w)_(L^6(B)) <= C (a^(-1) norm(w)_(L^2(B)) + norm(nabla w)_(L^2(B)))$。特别地，$norm(w)^q$ 在 $B$ 上可积（$2 <= q <= 6$），并由 Hölder 不等式得到指数 $10/3$、$18/7$ 与 $4$ 的乘法插值界；全空间情形为 $L^3 inter H^1 arrow.r.hook L^4$。]

#proof[先对单位球应用 Sobolev 嵌入，再按 $x = a y$ 缩放即得尺度协变形式；其余情形是共轭指数下 Hölder 不等式与有限测度球上 $L^p arrow.r.hook L^1$ 估计的组合。]

#theorem[无散无旋场的 Liouville 定理][若 $w : bb(R)^3 -> bb(R)^3$ 在分布意义下既无散又无旋，并且存在 $M$ 使对每个单位球 $B$ 都有 $integral_B norm(w)^2 dif x <= M$，则 $w$ 几乎处处为零。]

#proof[对二阶连续可微向量场有逐点恒等式 $Delta F = nabla op("div") F - op("curl")(op("curl") F)$，故 $w$ 弱调和；再对逐层扩大的球应用弱调和函数的均值估计与局部 $L^2$ 一致界，即得 $w = 0$。径向场 $w(x) = x$ 说明无旋条件非空，而 Couette 剪切场具有非零涡度，因而不满足该条件。]
