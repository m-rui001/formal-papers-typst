== 离散分配、动态规划、分布鲁棒风险与反馈线性化

先看有限集上的离散分配。设指标集 $iota$ 有限，容量 $M_i in bb N$，预算 $K in bb N$，可行整数箱为
$ cal(F)(M,K) = lr(\{ y in bb Z^iota | 0 <= y_i <= M_i,\ sum_(i in iota) y_i = K \}). $
对 $y'in bb R^iota$，令 $s=K-sum_i floor(y'_i)$，将分数部分最大的 $s$ 个坐标上取整、其余下取整，所得舍入在 $L^q$（$q>=1$）与 $L^infinity$ 下均最优。指派指示矩阵与指派一一对应；可行集有限故最小值可达；带兜底目标的三目标容量由三条 Hall 不等式刻画。

动态时间规整路径从 $(0,0)$ 到 $(m,n)$，每步为 $(1,1),(1,0),(0,1)$，长度介于 $op("max")(m,n)+1$ 与 $m+n+1$ 之间。局部成本为 $c$ 时，Bellman 前缀递推
$ D(i,j) = c(x_i, y_j) + op("min")(D(i-1,j), D(i,j-1), D(i-1,j-1)) $
连同标准边界给出所有合法路径的最小成本，按最后一步分类即可证明。

一般的离散折现模型取状态转移 $f:S times U -> S$、阶段成本 $c:S times U -> bb R$ 和折现 $beta$。值函数为 $V(x)=op("inf")_u sum_(n=0)^infinity beta^n c(x_n,u_n)$，Bellman 算子是
$ (T V)(x)=op("inf")_(u in U) lr( c(x,u)+beta V(f(x,u)) ). $
#theorem[离散 Bellman 方程][
设 $0<= beta<1$，$U$ 非空，且 $c$ 一致有界。则 $T$ 在 $S->bb R$ 的有界函数空间上以 $beta$ 为压缩模，具有唯一不动点 $V^*$；该不动点正是折现值函数，满足离散 Bellman 方程，且值迭代以 $beta^m$ 几何收敛。
]
#proof[
有界性说明 $T$ 映入有界函数空间。对任意有界 $V,W$，逐点取差值并用下确界的 Lipschitz 性得 $norm("TV"-T W)_infinity<= beta norm(V-W)_infinity$。压缩映射定理给唯一不动点；一步分解说明不动点等于下确界值函数。
]

连续时间折现模型由 $x'=F(t,x,u)$ 与 $integral_0^infinity e^(-lambda t) C(t,x,u) dif t$ 给出。若值函数可微，则满足经典 HJB 方程
$ lambda V(x_0)+op("sup")_(u in U) lr( -chevron.l D V(x_0), F(t,x_0,u) chevron.r - C(t,x_0,u) ) = 0. $
非自治情形经时间增广化为自治方程，并得到演化 HJB 方程；反馈验证定理说明满足相应不等式且取等号的轨迹达到值函数。无折现最短路径则经 Kruzhkov 变换 $K(V)=e^{-V}$ 转为乘法动态规划，其逆为 $K^{-1}(v)=-op("log") v$。
#theorem[Kruzhkov 最短路径等价][
设 $U$ 非空、$h>0$。对目标集 $Omega_T$ 与时变安全集 $Omega_S(k)$，按步长 $h$ 计的最短到达成本记为 $R(k,x)$。则 Kruzhkov 动态规划算子在 $ell^infinity(bb N times S)$ 上有唯一不动点 $V_K$，满足 $V_K(k,x)=e^{-R(k,x)}$。从目标示性函数出发的迭代单调上升，并以 $e^{-h m}$ 几何逼近 $V_K$。
]
#proof[
变换把一步 Bellman 方程 $R=h+op("inf")_u R(k+1,f(x,u))$ 化为 $V_K=op("sup")_u e^{-h} V_K(k+1,f(x,u))$，在目标集上边界值为 $1$，故压缩模为 $e^{-h}$。边界条件与迭代单调性给出结论。
]
当转移由单位球速度控制时，$op("sup")_(norm(u)=1)(-chevron.l g,u chevron.r-1)=norm(g)-1$，于是零折现演化方程化为 $-V_t+norm(D_x V)=1$。

分布鲁棒风险以平移的 Rockafellar–Uryasev 目标
$ op("CVaR")_(epsilon.alt)(P,Q;t)=epsilon.alt^(-1) integral op("max")(Q(omega)+t,0) dif P(omega)-t $
为基本对象；对 $t$ 取下确界给出期望短缺。可行性是指 $Q$ 可积且存在 $t$ 使上式不大于零，它推出 Nemirovski–Shapiro 保守界 $1-epsilon.alt<= P(lr(\{ omega | Q(omega)<=0 \}))$。对紧多面体支撑上的线性损失，在半径 $r$ 的经验 1-Wasserstein 球上，阈值可与最坏情形一致交换，并由 Kantorovich 对偶乘子表示。
#theorem[紧多面体最坏 CVaR 对偶][
设支撑 $S$ 是紧多面体，$r>=0$，$epsilon.alt in (0,1)$。线性损失 $a dot zeta+b$ 在经验 1-Wasserstein 球上的最坏 $op("CVaR")_(epsilon.alt)$ 约束可行，当且仅当存在阈值 $t$ 与 Kantorovich 对偶乘子，使相应的平移 Rockafellar–Uryasev 目标在 $S$ 上满足对偶上界。
]
#proof[
紧性使极大极小可以交换。Kantorovich–Rubinstein 对偶把球上输运约束化为 Lipschitz 函数约束；对多面体上的分段仿射包络应用 Sion–Farkas 分离，得到阈值与乘子的联合不等式。反向代入球上每个测度即得原约束。
]
二次型损失则压缩到协方差。Gelbrich 球由半正定矩阵 $Sigma$ 与 $W_2^2(N(0,S),N(0,Sigma))<= rho^2$ 定义；Bures–Frobenius 不等式给出
$ W_2^2(N(0,S_1),N(0,S_2))<= norm(S_1^(1/2)-S_2^(1/2))_F^2. $
在均值–协方差歧义集上，二次期望的最坏值等于协方差迹的最大值，并有半正定强对偶。

最后是控制仿射系统的反馈线性化。设 $x'=f(x)+g(x)u$，输出 $y=h(x)$。Lie 导数为 $L_V phi(x)=D phi(x)[V(x)]$。若存在 $r>0$ 使 $L_g L_f^k h=0$（$k<r-1$）而 $L_g L_f^(r-1)h != 0$，则称 $r$ 为相对度。令 $z_i=L_f^i h$，反馈
$ u=(L_g L_f^(r-1)h)^(-1)(-L_f^r h+nu) $
把最后一个法坐标的导数化为 $nu$，前 $r-1$ 个给出积分链。多输入情形用解耦矩阵 $A_(i j)=L_(g_j)L_f^(r_i-1)h_i$；当 $A$ 可逆时，$u=A^(-1)(-b+v)$，$b_i=L_f^(r_i)h_i$，实现输入输出解耦。
#theorem[反馈线性化正规形][
设系统在开集 $U$ 上具有相对度 $r$，或在多输入情形具有可逆解耦矩阵的向量相对度 $(r_i)$。则在每点附近存在 Byrnes–Isidori 坐标 $(eta,z)$，使外坐标在反馈线性化输入下成为积分链，内部坐标满足 $eta'=q(eta,z)$；当 $r=op("dim") E$ 时，$z=(L_f^i h)_(i<r)$ 本身给出局部微分同胚，实现全状态反馈线性化。若零动力学 $eta'=q(eta,0)$ 在原点的线性化矩阵 Hurwitz，则原点局部指数稳定。对 Brunovsky 链，状态反馈与观测器的特征多项式可任意配置，因而可极点配置并镇定，块三角分离原理给出观测器反馈的稳定性。
]
#proof[
沿轨迹对 $y=h(x)$ 反复求导，$L_g L_f^k h$ 控制第 $k+1$ 阶导数；相对度条件使前 $r-1$ 阶与控制无关，而 $L_g L_f^(r-1)h$ 可逆，故所给反馈消去漂移项并留下 $nu$。多输入情形由可逆解耦矩阵解出各输入。补全内部坐标用微分同胚定理；零动力学稳定性由 Hurwitz 线性化与 Lyapunov 方程得到。Brunovsky 链的特征多项式公式直接给出极点配置。
]
四维平方根执行器系统的相对度为 $3$，其内部坐标与零动力学可直接写出，验证了上述补全。
