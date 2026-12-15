== 超矩形有限元、区间能量空间与最优检验范数

#definition[超矩形、Sobolev 半范数与协调拉格朗日空间][
设 $a,b in bb(R)^n$ 且 $a_i<b_i$，记开超矩形 $Q=product_(i=1)^n (a_i,b_i)$，网尺寸 $h_Q=upright("max")_i (b_i-a_i)$。若存在 $gamma>0$ 使 $h_Q<=gamma(b_i-a_i)$ 对所有 $i$ 成立，则称 $Q$ 形状正则。仿射映射 $x -> a+op("diag")(b-a)x$ 将单位立方体 $U=(0,1)^n$ 映到 $Q$。对 $u in H^m(Q)$ 与 $0<=k<=m$，令 $|u|_{H^k(Q)}=norm(D^k u)_{L^2(Q)}$；这些半范数满足 $norm(u)_{W^(m,2)(Q)}^2=sum_(k=0)^m |u|_{H^k(Q)}^2$，且对区域包含关系单调。记 $cal(Q)_p$ 为各坐标次数不超过 $p_i$ 的张量积多项式空间，$cal(P)_d$ 为总次数不超过 $d$ 的多项式空间。一维区间剖分上取 $P^1$、$P^2$ Lagrange 形函数并在结点拼接，高维单纯形剖分上作同样拼接，得到 $C^0$ 协调拉格朗日空间；均匀的一维与二维三角剖分给出准一致、形状正则的实例。
]

局部形函数在插值结点取 Kronecker $delta$，构成单位分解并精确再生相应次数的多项式。其单元质量矩阵正定，刚度矩阵半正定且以常向量为核；组装后得到全局质量矩阵与刚度矩阵。

#theorem[多项式逆不等式与 Bramble–Hilbert 逼近][
在单位立方体上，对任意固定次数的多项式 $q$ 有 $|q|_{H^k(U)}<=C norm(q)_{L^2(U)}$。经仿射缩放，在形状正则超矩形上得到尺度不变的逆不等式
$ |q|_{H^k(Q)} <= C h_Q^(-k) norm(q)_{L^2(Q)}. $
Deny–Lions 与 Bramble–Hilbert 论证进一步给出：当 $m<=p_i+1$ 对每个 $i$ 成立时，
$ |u-q|_{H^k(Q)} <= C gamma^m h_Q^(m-k) |u|_{H^m(Q)} $
对某个 $q in cal(Q)_p$ 成立；取总次数适当限制的多项式时，也有一致的同阶估计。
]

#definition[区间能量空间与分段线性子空间][
设 $H$ 为实 Hilbert 空间，$a<b$。区间能量空间 $E(a,b;H)$ 由满足 $u in L^2(a,b;H)$、弱导数 $u' in L^2(a,b;H)$ 的轨迹组成，并赋能量内积
$ lr(chevron.l u,v chevron.r)_E = integral_a^b lr(chevron.l u',v' chevron.r) dif t + lr(chevron.l u(a),v(a) chevron.r). $
映射 $u -> (u',u(a))$ 是到 $L^2(a,b;H) times_2 H$ 的等距同构，逆映射由 Volterra 原始函数给出；因而 $u(a)$ 与各点迹连续有界，且 $norm(u)_E^2=norm(u')_{L^2}^2+norm(u(a))^2$。能量范数与 $H^1$ 图范数等价，当 $H$ 有限维时到 $L^2$ 的嵌入是紧的。$H^2$ 轨迹组成其子空间，并具有唯一的弱二阶导数。对 $[a,b]$ 的严格剖分，由分片线性轨迹张成闭的 $P^1$ 协调子空间，结点求值给出其坐标与插值算子。
]

#theorem[分段线性插值与 Aubin–Nitsche 误差][
设 $u in H^2(a,b;H)$，$P$ 为严格剖分，网尺寸为 $h$，$I_h u$ 为结点 $P^1$ 插值，$Pi_h u$ 为能量正交投影。则 $I_h u$ 与 $u$ 在全部结点及两端点迹相同，且
$ norm(u-I_h u)_E <= h norm(u'')_{L^2}, quad norm(u'-(I_h u)')_{L^2} <= h norm(u'')_{L^2}. $
进一步有 $norm(u-I_h u)_{L^2} <= h^2 norm(u'')_{L^2}$，而 Aubin–Nitsche 对偶论证给出投影的 $L^2$ 误差 $O(h^2)$。当网尺寸趋于零时，插值与投影均在能量范数下强收敛。
]

对有限结点集上的权 $m_i>=0$，定义 $lr(chevron.l u,v chevron.r)_m=sum_i m_i u_i v_i$ 与 $norm(u)_m=sqrt(lr(chevron.l u,u chevron.r)_m)$；该配对满足加权 Cauchy–Schwarz 不等式与三角不等式。设 $K$ 为对称半正定矩阵，$m_i>0$，记
$ rho_m(K)=upright("max")_i frac(abs(K_(i i))+sum_(j != i) abs(K_(i j)), m_i). $
显式 Euler 步为 $u -> u - tau M^(-1) K u$，其中 $M=op("diag")(m)$。

#theorem[集中质量 Gershgorin 界、CFL 条件与极值原理][
若 $K v = mu M v$ 且 $v != 0$，则 $abs(mu)<=rho_m(K)$；等价地，对 $u != 0$ 有 $u^T K u <= rho_m(K) lr(chevron.l u,u chevron.r)_m$。因此当 $tau>=0$ 且 $tau rho_m(K)<=2$ 时，显式 Euler 步在加权范数下压缩。若 $K$ 行和为零、非对角元非正且 $tau K_(i i)<=m_i$，一步更新保持结点最小值；反之，若存在满足 $2<tau mu$ 的广义特征对，则该步不压缩，且迭代范数按指数增长。二结点拉普拉斯算子表明 $tau=1$ 是单位质量时的锐界。
]

对连续双线性型 $B:U times V -> bb(R)$，定义最优检验范数
$ norm(v)_(V,"opt")=norm(B^* v)_(U^*)=upright("sup")_(norm(u)<=1) abs(B(u,v)). $
若 $B$ 的伴随非退化，则此范数来自最优检验内积，并存在 Riesz 映射 $R_B:V -> U$ 使 $lr(chevron.l R_B v,u chevron.r)=B(u,v)$。记 $T:U -> V$ 为把 $u$ 映到泛函 $B(u,v)$ 关于 $v$ 的 Riesz 表示的试验到检验算子。

#theorem[最优检验空间的对偶等距与 Petrov–Galerkin 稳定性][
若 $B$ 的核为零，则把检验空间装备最优范数后，配对 $B$ 的 $U$ 侧对偶范数恰为 $norm(u)_U$，并满足下确界常数为 $1$ 的 inf–sup 条件；当检验空间完备时，$U$ 与最优检验空间的强对偶等距同构。对任意完备试验子空间 $U_h$，理想 Petrov–Galerkin 方法以 $T(U_h)$ 为检验空间，在 $U_h$ 完备且 $B$ 满足 inf–sup 条件时仍离散稳定；取最优检验空间且 $B$ 核为零时，误差满足精确的 $U$ 正交性与最佳逼近 $norm(u-u_h)<=norm(u-w_h)$。离散混合最小残量格式等价于残量极小化，其解唯一且满足 Fortin 型准最优估计。
]
