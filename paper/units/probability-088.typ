== 各向同性稳定过程的热核与 Dirichlet 热核

设 $H$ 为实 Hilbert 空间，$(T_t)_(t>=0)$ 为其上的强连续对称压缩半群。令
$ cal(E)_T (u) = sup_(t>0) t^(-1) chevron.l u, u - T_t u chevron.r $
并记其定义域为型域；预解式定义为
$ R_lambda u = integral_0^infinity e^(-lambda s) T_s u dif s $，其中 $lambda>0$。
预解式的像落在型域内并满足变分恒等式，其各次幂由 Gamma 积分公式给出，由此得到指数有界半群的 Post–Widder 反演。配合单侧左 Dini 导数的常微分方程比较引理，这些结果为下文的大跳截断与有界扰动提供了分析基础。

#definition[稳定从属过程与各向同性稳定核][
设 $d>=1$，高斯热核为
$ p^"BM"(t,x,y) = (2 pi t)^(-d/2) e^(-norm(x-y)^2/(2t)) $。
对 $0<alpha<2$，单侧 $(alpha\/2)$-稳定从属过程在时刻 $t>0$ 的分布有连续密度 $eta_alpha(t,s)$，其 Laplace 变换为
$ integral_0^infinity e^(-u s) eta_alpha(t,s) dif s = e^(-t u^(alpha\/2)) $。
各向同性 $alpha$-稳定热核在 $alpha=2$ 时取 $p^"BM"(t,x,y)$，其余情形取
$ p(t,x,y) = integral_0^infinity p^"BM"(2s,x,y) eta_alpha(t,s) dif s $。
]

#theorem[Cauchy–Poisson 跳跃热核][
取 $alpha=1$，并记 $c_d = Gamma((d+1)\/2) / pi^((d+1)\/2)$。对任意 $t>0$ 与 $x in bb(R)^d$，
$ P_t^"C"(x) = c_d t / (t^2 + norm(x)^2)^((d+1)\/2) $。
该函数处处严格正且光滑，关于 $x$ 偶对称，在线性等距同构下不变，总质量为一，并满足一次自相似性 $ P_(c t)^"C"(c x) = c^(-d) P_t^"C"(x) $。
]
#proof[把高斯热核对尺度为 $t^2\/2$ 的单侧 $1\/2$-稳定密度作 Bochner 从属，被积函数可积，积分由 Gamma 函数算出。质量为一与自相似性既可由从属公式推出，也可直接积分验证，其余性质由显式表达立即可见。]

在 $d=1$ 时这就是 Lorentz 密度 $t/(pi(t^2+x^2))$，它与中心 Cauchy 分布的密度一致，并在 $bb(R)$ 上满足 Chapman–Kolmogorov 卷积律。在 $bb(R)$ 上，任意非零的指数倾斜都使指数加权积分发散，这反映了它的重尾。

#corollary[尖锐的跳跃热核估计][
对任意 $t>0$ 与 $x != 0$，
$ 2^(-(d+1)\/2) c_d min(t^(-d), t / norm(x)^(d+1)) <= P_t^"C"(x) <= c_d min(t^(-d), t / norm(x)^(d+1)) $。
]
#proof[上界由对角值 $P_t^"C"(0) = c_d t^(-d)$ 与远场估计 $P_t^"C"(x) <= c_d t / norm(x)^(d+1)$ 合并而成；下界来自 $t^2 + norm(x)^2$ 与 $max(t^2, norm(x)^2)$ 之间的常数倍比较。]

设 $J$ 为乘积空间上的对称跳测度，即在交换两个坐标下不变。相应的跳 Dirichlet 型为
$ cal(E)_J(u,v) = 1/2 integral (u(x)-u(y))(v(x)-v(y)) dif J(x,y) $。
它满足 Cauchy–Schwarz 不等式与 Beurling–Deny 压缩性质：若 $phi(0)=0$ 且 $phi$ 为 $1$-Lipschitz，则 $cal(E)_J(phi(u), phi(u)) <= cal(E)_J(u,u)$；对非负有界可测函数还成立 Stroock–Lévy 幂不等式。二者均可由可逆 Markov 核的 Green 恒等式与非局部 Leibniz 法则得到。

#definition[对称次 Markov 转移密度与被杀热核族][
设 $D subset bb(R)^d$ 可测。称 $p_D(t,x,y)$ 为 $D$ 上的对称次 Markov 转移密度，若它非负可测、关于 $(x,y)$ 对称、关于 $x$ 的积分不超过 $1$，并满足 Chapman–Kolmogorov 关系。相应的 Green 函数为
$ G_D(x,y) = integral_0^infinity p_D(t,x,y) dif t $，
生存概率为 $integral_D p_D(t,x,y) dif y$。若 $D_1 subset D_2$ 时恒有 $p_(D_1) <= p_(D_2)$，则称这族核关于区域单调。
]

#theorem[首出时与被杀 Dirichlet 热核][
设 $(X_t)$ 为各向同性 $alpha$-稳定过程，其中 $0<alpha<=2$，$D$ 为开集，首出时为 $tau_D = inf {s>=0 : X_s in.not D}$。则 $tau_D$ 是停时，且几乎必然等于路径首次命中 $D^c$ 的时刻；对 $t>0$ 与 $x,y in D$，
$ p_D(t,x,y) = p(t,x,y) - bb(E)_x ( p(t - tau_D, X_(tau_D), y) ) $，
其中期望在事件 $tau_D<t$ 上取，并且
$ bb(P)_x (tau_D > t) = integral_D p_D(t,x,y) dif y $。
被杀热核非负、不超过环境热核、关于区域单调，并且关于 $(t,x,y)$ 联合连续且对称。
]
#proof[过程在右连续滤子上具有 Markov 性质与强 Markov 性质，预解式则具有拟左连续性。首出时由紧闭包穷竭与有理时刻首出时逼近，代入强 Markov 性质后取极限即得 Dynkin–Hunt 型公式。对称性由二进离散骨架逼近得到，联合连续性来自环境核的强 Feller 性质与 $L^1$ 连续性。]

#proposition[区域几何与首出时的稳定性][
设 $D subset bb(R)^d$ 为具有参数 $(eta, r_0, Lambda_0)$ 的一致 $C^(1,eta)$ 开集。则 $D$ 的不同连通分支之间的距离至少为 $(2(1+Lambda_0))^(-1) r_0$，且每个连通分支本身也是一致 $C^(1,eta)$ 开集。开球与开凸集满足外 $pi\/3$-锥条件，满足一致锥条件的开集也满足外锥条件。
]
#proof[分支分离由边界处的局部图表示得到；锥条件取反射方向，凸集情形使用 Hahn–Banach 分离定理。]

若 $D_1 subset D_2$，则 $tau_(D_1) <= tau_(D_2)$ 几乎必然成立，$tau_(D inter G) = min(tau_D, tau_G)$，从 $D$ 外出发时 $tau_D=0$。由 $D$ 与 $D inter G$ 的交截估计可得首出时的 $L^q$ 扰动界
$ integral abs(tau_D - tau_G)^q dif bb(P)_x <= 2 max(A_D, A_G) $，$q>0$；于是在一致的 $L^1$ 收敛下，生存概率与首出时分布联合收敛。多时刻离散转移链积分关于区域单调且不超过 $1$，借由 Bochner 从属，高斯链积分之间的比较可以转移为稳定链积分之间的比较。布朗情形在球上有一致的首出时矩估计，其球外尾概率满足高斯型上界。
