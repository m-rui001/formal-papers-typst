== 自治流中的周期轨道、形式流与异宿分岔

设 $Omega subset.eq E$ 为开集，$v : Omega -> E$ 为 $C^1$ 自治向量场，轨道 $gamma$ 满足 $gamma'(t)=v(gamma(t))$。若两条轨道相交，则必相差时间平移；非定常轨道处处满足 $v(gamma(t)) != 0$，周期轨道有极小正周期，并在一个周期区间上单射。

#theorem[Bendixson–Dulac 判据与一阶积分][
设 $Omega subset.eq bb(C)$ 或 $bb(R)^2$ 为凸开集，$rho : Omega -> bb(R)$ 为 $C^1$ 正乘子。若 $op("div")(rho v)$ 定号且不恒为零，则 $Omega$ 内没有非平凡周期轨道。更一般地，当 $v(Omega)$ 落在二维不变子空间 $S$ 时，以线性化限制在 $S$ 上的迹代替散度，判据仍成立。若 $H$ 为 $C^1$ 一阶积分，则 $H$ 沿轨道为常数；紧致的正则等值集上每条轨道均为周期轨道，而位于 $d H != 0$ 的正则等值集上的非平凡周期轨道必由附近不同等值集上的周期轨道逼近，故不孤立。若 $H$ 以 $x_0$ 为严格全局极小值、$x_0$ 为唯一平衡点且所有正则等值集紧致，则 $x_0$ 是全局中心。
]

例如线性螺旋汇 $(x',y')=(-x+y,-x-y)$ 的散度恒为 $-2$，无周期解；调和振子 $(x',y')=(-y,x)$ 以 $x^2+y^2$ 为强制一阶积分，原点为全局中心。

对权 $p in bb(N)^m$，记 $tau_p(t,x)_i=t^(p_i)x_i$。向量场 $F$ 称为 $p$-拟齐次一次，若 $F_i(tau_p(t,x))=t^(p_i+1)F_i(x)$；其指标点满足 $xi != 0$ 且 $-p_i xi_i=F_i(xi)$。在指标点 $xi$ 定义 Kovalevskaya 矩阵
$ K(p,F,xi)_(i j)=partial_j F_i(xi)+p_i delta_(i j). $

#theorem[普遍 $-1$ 指数][
若 $F$ 为 $p$-拟齐次一次且 $xi$ 为指标点，令 $v_i=p_i xi_i$，则 $K(p,F,xi)v=-v$。因此在特征零整环中，当所有 $p_i>=1$ 时，$-1$ 必为 Kovalevskaya 矩阵的特征值，且 $X+1$ 整除其特征多项式。对 Painlevé I 主部 $F(x_0,x_1)=(x_1,6x_0^2)$，权为 $(2,3)$，指标点为 $(1,-2)$，此时
$ K=mat(delim: "(", 2, 1; 12, 3), quad chi_K(X)=(X+1)(X-6). $
]

#proof[
由加权 Euler 恒等式 $sum_j p_j xi_j partial_j F_i=(p_i+1)F_i$ 与指标条件，立即得到 $K v$ 的各分量为 $-p_i xi_i$；其余结论由特征多项式的基本性质得到。
]

非自治扩张 $(x_1,6x_0^2+z)$ 在权重 $((2,3),4,5)$ 下满足单面 Newton 超平面条件，因而属于相应拟齐次类。

形式向量场 $u=sum_i u_i(X)partial_i$ 的 Lie 括号分量为 $lr([u, v])_i=sum_j(u_j partial_j v_i-v_j partial_j u_i)$，它们与多元形式幂级数的形式导子同构。消失阶滤过满足
$ lr([F^p, F^q]) subset.eq F^(p+q-1). $
对形式坐标自同构 $phi$，拉回 $phi^* u$ 保持括号与滤过。若 $b in F^2$ 且底环含有 $bb(Q)$，则其形式指数流存在，并满足 Lie 级数
$ (op("exp")(b))^* f=sum_(k>=0) frac(1, k!) op("ad")(b)^k f. $

设 $T$ 为概率空间 $(X,mu)$ 上的可测保测变换，屋顶 $f : X -> (0, infinity)$ 可测，$Omega_f=lr(\{ (x,s) | 0 <= s < f(x) \})$。归一化悬挂测度为
$ mu^f=frac(1, integral_X f dif mu)(mu times lambda)|_(Omega_f). $

#theorem[Suspension 遍历性与 Kac–Abramov 公式][
若 $T$ 遍历且 $f$ 有正下界，则特殊半流关于 $mu^f$ 遍历，并且对每个 $t>=0$ 保测；这一保测性不需要底测度 $sigma$-有限的额外假设。对可测等价 $T$ 及可测集 $A$ 且 $0<mu(A)<infinity$，Kakutani 诱导变换 $T_A$ 关于条件测度 $mu_A$ 仍遍历，首次回归时间 $tau_A$ 满足
$ integral_X tau_A dif mu_A=frac(1, mu(A)), $
且 Abramov 熵公式为
$ h_(mu_A)(T_A)=frac(h_mu(T), mu(A)). $
当 $f$ 取任意可积的可测正整数屋高时，Kakutani 摩天楼的相应概率性、保测性与熵公式仍成立。
]

三循环移位在均匀测度下遍历；对 $A=lr(\{0,1\})$，首次回归时间取 $1,2$，条件均值为 $frac(3,2)$，且原变换与诱导变换熵均为零。

设 $gamma$ 为从 $x_-$ 到 $x_+$ 的异宿连接，两端不同且为平衡点。沿 $gamma$ 的切向量解齐次线性变分方程，伴随方程的解 $psi$ 与齐次解 $z$ 的配对 $lr(chevron.l psi, z chevron.r)$ 为常数；非齐次解则给出全实数轴上的微积分基本定理 Melnikov 恒等式。对快慢系统
$ cal(V)(q,s,u)=(s, Phi(q,s,u,p), epsilon Psi(q,u,p)), $
令 $E_F(q)(xi)=op("exp")(-integral_0^xi partial_s F(q(tau), q'(tau)) dif tau)$，则 Abel 快伴随为
$ psi_F^0(xi)=E_F(q)(xi)(q''(xi),-q'(xi)), $
快 Melnikov 积分为 $cal(I)_F(q,G)=-integral_(bb(R)) E_F(q)(xi) q'(xi) G(xi) dif xi$。

#theorem[Sandstede 多脉冲定理][
考虑满足扭转异宿环假设的三维两参数系统：异宿轨道横截穿过 Poincaré 截面，Melnikov–Evans 积分非零，稳定质量算子符号 $M_f != 0$、$M_b != 0$，且主特征值满足相应的序关系。则对每个 $N>=1$，参数空间中存在一条 $C^1$ 的 $N$-前沿分支，由交替穿过前后截面的 $N$ 个脉冲组成，具有局部唯一性；相邻飞行时间按 Sandstede 回归指数呈指数渐近，奇数与偶数飞行时间之比趋于由主特征值决定的正极限。若 $M_f<0$、$M_b<0$，则存在与 $N$ 无关的 $delta_*>0$，使所有 $N$-前沿的谱除零特征值外位于稳定半平面且具有一致谱隙，从而谱稳定。交换前后脉冲即得 $N$-后沿的相同结论。
]

广义 Lotka–Volterra 方程为
$ x_i'=x_i(r_i+sum_(j in I) C_(i j)x_j), $
其线性化矩阵为 $J(x)=op("diag")(x)C+op("diag")(r+C x)$。

#theorem[MacArthur 稳定性判据][
在任一面平衡点处，Lotka–Volterra 的线性化具有按存活物种与灭绝物种分块的谱结构；MacArthur 实谱定理保证相关特征值全为实数。若加权 Lyapunov–Hurwitz 判据成立，则该面平衡点 Hurwitz 稳定，从而局部指数稳定、渐近稳定，并在某邻域内向前全局存在且指数吸引。反之，若线性化有正实特征值，或某个已灭绝物种的净增长为正，则平衡点不稳定；当 $-C$ 非半正定时同样出现正实特征值而导致失稳。
]
