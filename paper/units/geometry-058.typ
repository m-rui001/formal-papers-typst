== 积分几何、凸体赋值与各向同性对数凹分析

以下 $E$ 表示有限维实内积空间，$bb(S)(E)$ 为其单位球面。

#definition[方向投影与有向直线测度][
对 $theta in bb(R)$，令 $u_theta = (cos theta, sin theta)$，并记
$ pi_theta(z) = lr(chevron.l z, u_theta chevron.r). $
对 $E subset.eq bb(C)$，定义其 Favard 长度为
$ "Fav"_infinity(E) = frac(1, pi) integral_0^pi lambda_1(pi_theta(E)) dif theta. $
有向直线空间取 $cal(L)(E) = bb(S)(E) times E$，其中 $(u,z)$ 表示过 $z$、方向为 $u$ 的直线。在基本域
$ cal(F)_E = lr(\{ (u,z) | lr(chevron.l u,z chevron.r) in [0,1) \}) $
上，以单位球面测度与体积之积的限制定义运动不变测度 $mu_"kin"$。
]

#theorem[Buffon–Crofton 恒等式与射线投影][
设 $cal(H)(E)$ 为与 $E$ 相交的有向直线之集。对 $sigma$-紧 $E subset.eq bb(C)$，
$ mu_"kin"(cal(H)(E)) = 2 pi "Fav"_infinity(E). $
若以命中闭圆盘 $D(c,r)$ 为条件，则对 $E subset.eq D(c,r)$ 有
$ bb(P)_(c,r)(cal(H)(E)) = frac("Fav"(E), 2 r). $
平面凸环上的 Crofton 周长由截线 Euler 特征积分给出，并满足 $P(C) = pi "Fav"(C)$（$C$ 为紧凸集）。另一方面，平行射线投影满足超平面 Fourier 切片定理：其频率变换等于原函数在同一频率处的值；维数至少为 $2$ 时，若沿几乎所有方向的射线投影几乎处处为零，则原 $L^1$ 函数几乎处处为零。
]

#theorem[Hadwiger Euler 特征][
紧凸集的有限并构成凸环 $cal(R)(E)$。Hadwiger Euler 特征由纵向切片的一维 Euler 特征及其左跳跃和递归定义，因而在 $cal(R)(bb(R))$、$cal(R)(bb(R)^2)$、$cal(R)(bb(R)^3)$ 上是平移不变、刚性运动不变的赋值。在一维它等于连通分支数，在任意非空紧凸集上等于 $1$。三维情形还给出与表面积及平均曲率对应的 Crofton 赋值；例如闭球的 Crofton 表面积为 $4 pi r^2$。
]

#definition[$alpha$-凹函数与 Ball 体][
设 $alpha > 0$，$f >= 0$。若函数 $f(x)^alpha$ 在 $s inter op("supp") f$ 上为凹函数，则称 $f$ 在 $s$ 上为 $alpha$-凹。若 $0 < beta <= alpha$，则 $alpha$-凹蕴含 $beta$-凹，且任意正指数 $alpha$-凹函数均为对数凹；锥幂模型
$ x -> c max(0, 1 - op("gauge")_L x)^(1/alpha) $
给出典型例子。对 $p > 0$ 及 $g : E -> bb(R)$，令
$ I_p(g,x) = integral_0^infinity p t^(p-1) g(t x) dif t, quad K_p(g) = lr(\{ x in E | g(0) <= I_p(g,x) \}), $
其中积分按非负 Lebesgue 积分理解。
]

#theorem[Ball 体的凸性与单调性][
若 $x -> max(0, g(x))$ 对数凹，则 $I_p(g,x)$ 关于 $x$ 拟凹，从而 $K_p(g)$ 为凸集；当 $0 < p <= q$ 且 $g(0) > 0$ 时，射线积分的标准化包含关系给出 $K_p(g)$ 到 $K_q(g)$ 的单调包含。该结论由一维调和平均积分不等式推出。若 $g$ 连续、上方有界、紧支撑且 $g(0) > 0$，则 $K_p(g)$ 为星体；$g$ 偶对称时它为中心对称凸体。其径向函数由
$ lr(frac(I_p(g,u), g(0)))^(1/p) $
给出，并满足相应的体积与极矩恒等式。
]

凸体的协变差函数 $g_K(x) = op("vol")(K inter (x + K))$ 满足 $integral_E g_K(x) dif x = abs(K)^2$，且 $g_K(x)^(1/op("dim") E)$ 在差集 $K-K$ 上为凹函数；其超水平集还可刻画单纯形。设 $mu$ 为对数凹概率测度，$Sigma_mu$ 为其协方差算子。Grünbaum 不等式说明中心对数凹密度的任意含均值半空间具有至少 $e^(-1)$ 的质量；势函数的逆 Hessian 则给出 Brascamp–Lieb 方差界。

#theorem[各向同性与薄壳估计][
对凸体 $K$，其各向同性常数定义为
$ L_K = frac(lr(op("det") op("Cov") K)^(1/(2 d)), abs(K)^(1/d)), quad d = op("dim") E. $
任意有界且内部非空的凸体均可经线性变换置于各向同性位置，该位置在正交变换下唯一；中心单位体积单纯形各向同性当且仅当它是正单纯形。总有 $L_K >= (4 sqrt(pi e))^(-1)$，而 Bourgain 切片猜想断言 $L_K$ 具有与维数无关的一致上界。进一步，由对数凹 $H^{-1}$ 界与 Stein 核矩界可推出薄壳估计
$ op("Var")_mu(norm(X)^2) <= 8 norm(Sigma_mu)_"HS"^2, $
其常数 $8$ 不可改进，由乘积中心指数测度达到。
]
