== 开普勒轨道运动与 Koopman 算子

设 $E$ 为实内积空间，$mu$ 为引力参数，记内积为 $r · v$；开普勒解指满足 $r'' = g_mu(r)$ 且 $r != 0$ 的可微曲线。

#definition[开普勒状态量与开普勒方程][
开普勒加速度、比机械能、角动量平方与 Laplace--Runge--Lenz 偏心率矢量分别定义为
$ g_mu(r) = - frac(mu, norm(r)^3) r, quad cal(E)_mu(r, v) = frac(norm(v)^2, 2) - frac(mu, norm(r)), $
$ H^2(r, v) = norm(r)^2 norm(v)^2 - (r · v)^2, quad e_mu(r, v) = lr(frac(norm(v)^2, mu) - frac(1, norm(r))) r - frac(r · v, mu) v. $
开普勒方程为 $M_e(E) = E - e sin E$。
]

#theorem[圆锥积分与椭圆轨道][
沿任意开普勒解，$H^2$、$e_mu$ 与 $cal(E)_mu$ 均恒定；三维情形下 $r times v$ 亦恒定。恒有
$ norm(r) + r · e_mu = frac(H^2, mu), quad norm(e_mu)^2 = 1 + frac(2 cal(E)_mu H^2, mu^2). $
若 $mu != 0$ 且 $r, v$ 线性无关，则 $cal(E)_mu < 0$ 当且仅当 $norm(e_mu) < 1$。此时半长轴 $a = -mu / (2 cal(E)_mu)$ 为正，周期 $T = 2 pi sqrt(a^3 / mu)$。每个 $mu > 0$、线性无关且 $cal(E)_mu < 0$ 的初值都有全局光滑周期解，其近焦点形式为
$ r(t) = a (cos E(t) - e) p + a sqrt(1 - e^2) sin E(t) q, quad E(t) = E_e(n t + M_0), $
其中 $n = sqrt(mu / a^3)$。
]
#proof[
对 $H^2$ 与 $e_mu$ 直接求导，并用 $r'' = -(mu / norm(r)^3) r$ 消去加速度项，即得守恒性；圆锥关系来自 $r · e_mu$ 的展开，能量—偏心率恒等式来自 $norm(e_mu)^2$ 的展开。负能量保证有界性，配合非共线条件得到椭圆周期解。
]

共轴圆轨道脉冲转移由活力公式给出 Hohmann 费用、外双椭圆费用与双抛物极限。Hohmann 与双抛物极限的临界半径比 $sigma_1$ 唯一，且 $11.938 < sigma_1 < 11.939$；双椭圆临界比 $sigma_2$ 是方程 $sigma^3 - 15 sigma^2 - 9 sigma - 1 = 0$ 在 $(1, infinity)$ 中的唯一根，且 $15.581 < sigma_2 < 15.582$。半径比小于 $sigma_1$ 时 Hohmann 更省，大于 $sigma_1$ 时充分大远地点的双椭圆更省；过渡区间存在等费用远地点。对称改平面中，$sin(i / 2) > sqrt(2) - 1$ 时大远地点方案优于单次改平面；等半径双抛物比较在 $i = pi / 3$ 处反向。

受扰时角动量、偏心率矢量与真近点角满足高斯变分方程；圆轨道上偏心率恒零迫使扰动恒零，无径向扰动时拱点孤立。轨道平均及逆幂平均 $I_k(e) = (2 pi)^(-1) integral_0^(2 pi) (1 - e cos u)^(-k) dif u$ 满足三项递推，且 $I_1(e) = (1 - e^2)^(-1/2)$。

#definition[Koopman 算子与生成元][
设 $(X, mu)$ 为概率空间。对保测变换 $T$，其 $L^2$ Koopman 算子由 $U_T phi(x) = phi(T x)$ 给出；若 $T$ 几乎处处可逆，则 $U_T$ 为酉算子。对连续流 $Phi_t$，令 $U^t psi(x) = psi(Phi_t x)$，则 $U^(s+t) = U^s U^t$。特征函数与阶 $k$ 广义特征函数分别满足
$ psi(Phi_t x) = e^(lambda t) psi(x), quad lr(frac(dif, dif t) - lambda)^k psi(Phi_t x) = 0. $
向量场 $v$ 的无穷小生成元为 $cal(L)_v phi(x) = D phi(x) v(x)$。随机情形由 $P_K phi(x) = integral_Omega phi(f_omega(x)) dif P(omega)$ 给出，它在有界连续函数空间上压缩并保持常数。
]

在线性系统中，复矩阵的广义特征向量给出广义 Koopman 特征函数基；若实矩阵的特征多项式在实数域上分裂，则存在实基。

#theorem[Koopman 谱与谱测度][
对正规有界算子，近似点谱等于谱；复 Banach 空间上非满射线性等距的谱为闭单位圆盘。遍历保概率变换的 $L^2$ Koopman 谱呈三分法：非满射时为闭单位圆盘；满射且有原子时为有限单位根群；满射且无原子时为单位圆周。谱含 $1$ 且对乘法封闭，满射时对取逆也封闭。单边 Bernoulli 移位实现圆盘，二点翻转实现 $\\{1, -1\\}$，圆周无理旋转实现单位圆周。酉 Koopman 算子在单位圆上有投影值谱测度，标量矩为
$ integral z^n dif mu_xi(z) = xi · U^n xi. $
经辐角得到角测度 $nu_phi$，其傅里叶系数满足
$ a_n = (2 pi)^(-1) integral e^(-i n theta) dif nu_phi(theta) = (2 pi)^(-1) (U^n phi · phi). $
偶滤波所得谱密度为实值，且积分为 $"filt"(0) norm(phi)^2$。
]
#proof[
谱结论由等距算子的谱包含单位圆盘及遍历性对不变函数空间的作用得到；非满射时由 Weyl 判据与近似点谱分离得到全圆盘。谱测度由酉算子的连续泛函演算构造，矩公式来自积分 $z^n$；辐角拉回把圆上测度化为角测度，相关积分即傅里叶系数。
]

#theorem[多项式 Galerkin 逼近][
在 $[-1, 1]^m$ 上取张量 Legendre 标准正交基 $Psi_alpha$。每个总次数不超过 $D$ 的多项式均可由这些基展开；对线性向量场 $f(x) = A x$，Koopman 李导数保持多项式总次数不增。若标准正交字典 $Phi$ 张成 $cal(L)_f$ 不变子空间，则矩阵
$ K_(i j) = integral_Omega (cal(L)_f Phi_i)(x) Phi_j(x) dif x $
精确表示生成元，且轨迹满足 $Phi(x(t)) = upright("exp")((t - t_0) K) Phi(x(t_0))$。对线性系统与 $D >= 1$，Legendre–Galerkin 截断精确；$D = 0$ 时一般失败。平面谐振子在次数不超过 $1$ 的基下生成元矩阵为
$ mat(delim: "(", 0, 0, 0; 0, 0, 1; 0, -1, 0). $
]
#proof[
正交性使展开系数等于相应积分，故 $K$ 是不变子空间上生成元的矩阵；线性向量场的李导数保持总次数，从而截断子空间不变，矩阵指数给出精确传播。谐振子矩阵由基函数的李导数逐项求得。
]
