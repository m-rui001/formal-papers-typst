== 粗糙路径的缝合与积分及可逆扩散的遍历性

设 $E$ 为赋范空间。双参数芽 $Xi : bb(R) times bb(R) -> E$ 的三点上边缘为
$ (delta Xi)(s,u,t) = Xi(s,t) - Xi(s,u) - Xi(u,t) $，
函数 $f$ 的弦增量为 $delta_1 f(s,t) = f(t)-f(s)$。对单调分割 $pi$，记分割芽和
$ cal(S)(Xi,pi) = sum_(i=0)^(m-1) Xi(pi_i, pi_(i+1)) $。

#definition[双参数变差与超可加控制][对 $p>0$ 与 $R : bb(R) times bb(R) -> E$，其双参数 $p$-变差为
$ norm(R)_(p"-"upright("var")) = sup_pi (sum_i norm(R(pi_i, pi_(i+1)))^p)^(1/p) $，
上确界取遍所论区间上的一切单调分割；$delta_1 f$ 的双参数变差与 $f$ 的一参数 $p$-变差一致。若非负函数 $omega$ 满足 $omega(t,t)=0$ 且对 $s<=u<=t$ 有 $omega(s,u)+omega(u,t)<=omega(s,t)$，则称 $omega$ 为超可加控制。两个超可加控制的几何插值仍是超可加控制；有限 $p$-变差等价于存在这样的控制逐点控制 $R$。]

若上边缘受超可加控制的 $theta$ 次幂控制，则分割粗化的贪心估计给出二进加细和的一步压缩，压缩量形如 $2^(-n(theta-1))$，从而得到柯西列。

#theorem[Gubinelli 缝合引理][设 $omega$ 为 $[a,b]$ 上的连续超可加控制，$theta>1$，且 $delta Xi$ 由 $omega$ 的 $theta$ 次幂局部控制。则二进加细和收敛，且沿任意网格趋于零的单调分割族，$cal(S)(Xi,pi)$ 收敛到同一极限，记作 $cal(I)Xi(s,t)$。]

#proof[在 $2^n$ 等分网格上反复应用粗化估计并对被舍弃的子区间求和，得到显式的柯西界；一般分割族则由逐块加细估计归结为二进情形。]

缝合映射满足 Chasles 可加性并对 $Xi$ 线性，且 $cal(I)(delta_1 f)(s,t)=f(t)-f(s)$。当 $Y$ 为 $alpha$-Hölder、$X$ 为 $beta$-Hölder 且 $alpha+beta>1$ 时，左点芽的缝合给出 Young 积分，它在 $C^1$ 情形与 Bochner 区间积分一致。临界指数不可缝合：芽 $Xi_("crit")(s,t)=(t-s)log_2 abs(t-s)$ 满足 $0<=(delta Xi_("crit"))(s,u,t)<=t-s$，但 $cal(D)_n Xi_("crit")(0,1)=-n$ 发散到负无穷。

#definition[$alpha$-受控路径][设 $X$ 为 $alpha$-Hölder 双参数增量，$Y$ 取值于 $E$，$Y'$ 取值于 $cal(L)(V,E)$，余项为 $R^Y(s,t)=Y(t)-Y(s)-Y'(s)X(s,t)$。若 $delta_1 Y'$ 为 $alpha$-Hölder 而 $R^Y$ 为 $2alpha$-Hölder，则称 $(Y,Y')$ 为 $X$ 上的 $alpha$-受控路径，其全体记为 $cal(D)_X^(2alpha)([a,b],E)$，齐次半范数为 $norm(delta_1 Y')_alpha+norm(R^Y)_(2alpha)$。]

在紧区间上有 $norm(Y'(t))<=norm(Y'(a))+norm(delta_1 Y')_alpha (b-a)^alpha$，$Y$ 本身为 $alpha$-Hölder；当 $alpha>0$ 时 $Y$ 与 $Y'$ 连续。Gubinelli 导数一般不唯一，纯导数对与弦对是基本例子，标量情形下与 $C^2$ 函数的复合保持受控性。受控路径对连续线性推前、子区间限制与拼接封闭，粗糙积分在这些操作下不变。

#theorem[粗糙积分与线性粗糙微分方程][设 $bold(X)=(X,bb(X))$ 为 $[a,b]$ 上的二阶 $alpha$-Hölder 粗糙路径，$alpha>1/3$。则对任意受控路径 $(Y,Y')$，增强芽的上边缘满足 $3alpha$ 阶估计，故可缝合，且 $Z(t)=integral_a^t (Y,Y') dif bold(X)$ 与 $Y$ 构成受控路径，映射 $Y|->Z$ 连续线性。若 $E$ 为 Banach 空间，$L:E->cal(L)(V,E)$ 连续线性，则方程 $dif Y=L(Y)dif bold(X)$、$Y(a)=y_0$ 存在唯一的受控解。]

#proof[上边缘估计经缝合引理给出积分增量；受控闭包由余项估计得到。线性方程先在短区间上用粗糙积分的压缩估计作不动点迭代，再用子区间拼接覆盖整个区间，唯一性来自同一压缩估计与解的线性性。]

标量情形有 $integral_s^t (x,1)dif bold(X)=x(s)X(s,t)+bb(X)(s,t)$ 及相应的分部积分公式。线性方程的解关于初值与驱动在 $p$-变差粗糙路径距离下局部 Lipschitz 连续并沿滤子收敛；驱动为 $C^1$ 路径时，解与经典常微分方程 $y'(t)=L(y(t))(x'(t))$ 的解一致。

对 $1/3<H<=1/2$，坐标独立的高斯过程的锚定二进 Stratonovich 矩阵在 $L^2$ 中收敛，其偶数阶矩的高斯标度给出 Kolmogorov 准则，从而得到几何粗糙路径提升；提升几乎必然唯一且在正交变换下等变，分数布朗运动是其特例。分数布朗运动的协方差核在 $[s,t]^2$ 上有有限的 $1/(2H)$ 阶二维变差且不超过 $6(t-s)$，$H=1/2$ 时恰为 $t-s$。

#definition[散度型生成元][设 $pi,a in C^(2,gamma)_("loc")(bb(R)^d)$ 且严格为正。漂移为 $b_(pi,a)=(a/pi)nabla pi+nabla a$，生成元为
$ cal(L)_(pi,a)V=lr(chevron.l b_(pi,a),nabla V chevron.r)+a Delta V=pi^(-1)op("div")(pi a nabla V) $，
不变测度为 $Pi(dif x)=Z_pi^(-1)pi(x)dif x$。]

#theorem[遍历性与实现][在上述假设下，存在带滤子的概率律族与过程 $(P_x,X)$，实现极大局部扩散，并具有关于 $pi$ 可逆的最小预爆炸转移密度。非爆炸时，$Pi$ 在转移核下不变；任意正步长骨架核对 Lebesgue 测度不可约，紧集是 Doeblin 小集，故骨架全局 Harris 常返且不变概率测度唯一；对每个 $x$，$X_t$ 的边缘分布按全变差收敛到 $Pi$。在半群 Lyapunov 漂移条件下收敛是指数的，在多项式矩条件下是多项式速率。]

#proof[Lyapunov 估计给出闭球命中时的指数尾与非爆炸，Lyons–Zheng 的 $14T$ 狄利克雷能量估计给出球退出概率界及临界非爆炸；小集与不可约性经反射过程的正向—反向鞅表示得到，再由一般 Harris 理论推出常返性与全变差收敛。指数与多项式速率分别由 Foster–Lyapunov 漂移与加权 $f$-变差估计给出；零扩散与平坦密度的例子表明这些速率不能改进。]
