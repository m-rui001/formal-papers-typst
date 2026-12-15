== 时间积分方法的稳定性、收敛性与结构保持

考虑非自治单步格式 $y_(m+1) = Phi_m(h, y_m)$。记步长 $h>0$，并令逐步增量为 $h^(-1)(Phi_m(h,y)-y)$。若该增量在每个节点关于状态满足 $Lambda$-Lipschitz 条件，则局部缺陷 $O(h^(p+1))+h eta$ 经离散 Grönwall 估计给出全局误差 $O(h^p)+eta$；这概括了 Gautschi 的稳定性与一致性蕴含收敛定理。相同的倍增估计也是 Parareal 两参数误差递推的基础。

在非标准差分方法中，称 $phi: bb(R) -> bb(R)$ 为可容许分母，若 $phi(h)>0$ 对所有 $h>0$ 成立，且当 $h -> 0^+$ 时 $phi(h) = h + O(h^2)$。经典指数分母 $phi_lambda(h) = (1 - e^(-lambda h))/lambda$（$lambda>0$）即为一例。对增益–损失方程 $x'_i = G_i(x,t) - L_i(x,t)x_i$，半隐式步为
$ x_i^("new") = frac(x_i + phi(Delta t) G_i(x,t), 1 + phi(Delta t) L_i(x,t)). $
当 $phi(Delta t) >= 0$ 且 $G,L >= 0$ 时，该步保持分量非负性；在成对通量系统中，通量平衡进一步给出总质量的离散与连续守恒。

投影时间积分可统一处理截断误差传播。设 $P,F:E -> E$ 为赋范空间上的映射，定义
$ x_(k+1) = P(F(x_k)), quad y_(k+1) = F(y_k), quad e_k = x_k - y_k. $
则一步分解为
$ e_(k+1) = (P(F(x_k)) - F(x_k)) + (F(x_k)-F(y_k)). $
若投影缺陷一致不超过 $epsilon$，且 $F$ 为 $q$-Lipschitz，便得到基本递推 $norm(e_(k+1)) <= q norm(e_k) + epsilon$。

#theorem[线性演化的 Lax–Richtmyer 等价][
设 $X$ 为 Banach 空间，$E$ 是 $X$ 上的强连续半群，$E_h$ 是一族有界线性演化算子。若 $E_h$ 在 $[0,T]$ 上稳定，且沿 $E$ 的每条轨道相容，则对所有 $u in X$ 与 $t_n = n h <= T$，
$ norm(E_h(h)^n u - E(t_n)u) -> 0 $
关于网格点 $t_n$ 一致成立；反之，收敛蕴含稳定。
]
#proof[将误差按最后一步的相容缺陷作望远镜求和，并用稳定性常数控制各步传播因子。相容性使单步缺陷随 $h -> 0$ 一致变小，结合稳定性即得一致收敛。反向命题取固定初值并令网格点趋于连续时间即可。]

#theorem[投影截断误差的几何界][
在基本递推下，当 $x_0=y_0$ 且 $0 <= q < 1$ 时，对所有 $k$ 有
$ norm(e_k) <= frac(1 - q^k, 1 - q) epsilon <= frac(epsilon, 1 - q); $
在 $q=1$ 时上界为 $k epsilon$，在 $q>1$ 时为 $frac(q^k-1, q-1) epsilon$。该界对耗散显式欧拉格式亦可直接验证，并在常值移位投影下达到尖锐。
]

#theorem[Parareal 有限步精确性][
设 $F_n,G_n$ 是加法群上的细、粗传播子。一次 Parareal 扫描由
$ y^("new")(0)=y_0, quad y^("new")(n+1)=G_n(y^("new")(n))+F_n(y(n))-G_n(y(n)) $
定义。若初始猜测满足 $y^0(0)=y_0$，则第 $k$ 次扫描在所有 $n <= k$ 上与细传播顺序轨迹完全一致；因此对任意 $N$，至多 $N$ 次扫描即在 $0,1,...,N$ 上精确。若粗传播子为压缩且粗细缺陷受控，还可得到超线性与几何压缩估计。
]

#theorem[Modified Patankar–Euler 的正性与守恒][
设有限隔室上的生产–破坏矩阵 $P,D$ 非负且列平衡 $sum_i P_(i j) = (D bold(1))_j$。对 $Delta t >= 0$ 与 $x >= 0$，置
$ B(Delta t,x) = I - Delta t (P - op("diag")(D bold(1))) op("diag")(x)^(-1). $
在边界消去条件下，$B$ 为可逆 M-矩阵且 $B^(-1) >= 0$，于是
$ y = B^(-1) x >= 0, quad sum_i y_i = sum_i x_i, $
并保持严格正性；其相对显式欧拉的局部残差为 $O(Delta t^2)$。同样的正性–守恒机制适用于具有 Hadamard 调制的受控系统。
]

算子分裂方面，Lie–Trotter 与 Strang–Marchuk 格式由连接算子的交换子展开得到局部误差表示与全局 $O(h)$ 界；Harten 增量总变差下降及 Rusanov–Lax–Friedrichs 通量在相应 CFL 条件下给出总变差下降界和逐点最大值原理。最后，对角 Padé–Cayley 约化给出线性哈密顿系统的辛变换；平均加速度 Newmark 格式在无阻尼时保持离散机械能，在阻尼半正定时给出无条件能量耗散；右 Gauss–Radau 配置得到代数稳定的 Radau IIA 格式；显式 Runge–Kutta–Munthe–Kaas 迭代则保持在闭单位子群中。这些结果共同表明，稳定性、收敛性与几何结构的保持可在统一的一步误差框架下处理。
