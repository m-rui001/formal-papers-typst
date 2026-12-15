== 超曲面刚性与关联几何

以下设 $n >= 1$。在 $bb(R)^(n+1)$ 中，记 $cal(H)^n$ 为 $n$ 维 Hausdorff 测度，$abs(Omega)$ 为体积。

#definition[正则区域与周长][
若 $Omega$ 是非空有界开集，且边界每点邻域内可写为 $C^2$ 函数 $phi$ 的零集，满足 $Omega inter U = lr(\{ y in U | phi(y) < 0 \})$ 与 $nabla phi != 0$，则称 $Omega$ 为 $C^2$ 有界区域。其周长与体积为
$ P(Omega) = cal(H)^n(partial Omega), quad abs(Omega). $
单位球满足 $P(bb(B)_1) = (n+1) abs(bb(B)_1)$。对开球，固定方向移动超平面的临界参数等于球心在该方向的坐标；边界切触球条件关于半径单调。
]

对 $C^2$ 区域，$partial Omega$ 的单位外法向与平均曲率 $H$（法向场的切向散度）存在且唯一，$H$ 连续；$H/n$ 为归一化平均曲率。若从内点 $c$ 到边界的最大距离为 $R$，则对应边界点 $x$ 满足 $nu(x) = (x-c)/R$ 且 $H(x) >= n/R > 0$。

#theorem[平均曲率刚性][
设 $Omega$ 为有界连通 $C^2$ 区域。则 $partial Omega$ 上 $H$ 为常数当且仅当 $Omega$ 为开球。若 $H>0$，Heintze--Karcher 不等式
$ (n+1) abs(Omega) <= integral_(partial Omega) n/H dif cal(H)^n $
成立，等号当且仅当 $Omega$ 为球；等号也等价于存在满足相应二阶导数与边界梯度条件的扭转势。若归一化平均曲率不超过 $1$，Almgren 原理给出 $P(bb(B)_1) <= P(Omega)$，等号仍仅对球取得。
]

#definition[各向异性表面张力与 Wulff 形][
非负、仅原点为零、正齐次且次可加的函数 $F$ 称为表面张力。其对偶范数为
$ F^*(x) = op("sup")_(F(v) <= 1) "inner"(x,v). $
令 $W_F(x_0,t) = lr(\{ x | F^*(x-x_0) <= t \})$。各向异性周长为 $P_F(Omega) = integral_(partial Omega) F(nu(x)) dif cal(H)^n$；各向异性平均曲率由 $nabla F(nu)$ 的切向散度给出。若 $F^2/2$ 在远离原点处 $C^2$ 且二阶导数一致正定，则称 $F$ 一致凸。
]

#theorem[各向异性 Minkowski 恒等式][
对 $C^2$ 有界区域，
$ (n+1) abs(Omega) = integral_(partial Omega) "inner"(x,nu(x)) dif cal(H)^n. $
对一致凸的 $F$，还有
$ n P_F(Omega) = integral_(partial Omega) H_F(x) "inner"(x,nu(x)) dif cal(H)^n. $
此时某边界点满足 $H_F>0$；任意内切 Wulff 形满足 $s H_F <= n$ 及行列式不等式，等号时为脐点。若 $H_F$ 为正常数 $c$，则每个内点 $z$ 可表为 $z = x - s nabla F(nu(x))$，其中 $x in partial Omega$。
]

转向关联几何。除环上的仿射空间中，不同两点唯一决定直线；若点集包含任两点连线则称线封闭。基域为 $bb(F)_3$ 时，线封闭集必为仿射子空间；基本仿射几何定理说明，维数至少 $2$、域基数大于 $2$ 时，保持共线性的双射唯一分解为 $v mapsto L v + t$，其中 $L$ 半线性；保持弱介于关系时在半序域上同样成立。圆几何由点、圆及 $rho <= 2$ 个平行关系组成；在点 $p$ 的剩余为仿射平面。有限阶 $q$ 时，按 $rho = 0,1,2$，点数依次为 $q^2+1$、$q(q+1)$、$(q+1)^2$。

偏线性点线结构若每线至少三点、任意两点恰在一线且存在非共线三点，并对任一不在线上的点，其与该线共线点恰一个或为全部，称为极空间；共线点恒唯一的厚情形即广义四边形。全由两两共线点组成的子空间称奇异子空间，其包含链长度减一为射影秩。

#theorem[有限极空间计数][
设有限极空间秩为 $n >= 2$、参数为 $(s, dots, s, t)$ 且 $s >= 2$。令 $binom(n,r)_s$ 为高斯二项式系数，则秩 $r$ 奇异子空间数为
$ N_r = binom(n,r)_s product_(u=0)^(r-1) (s^(n-1-u) t + 1), quad 0 <= r <= n. $
特别地 $N_1 = abs(P) = (s^(n-1)t+1)(s^n-1)/(s-1)$。当 $r+2 <= n$ 时，在秩 $r$ 奇异子空间处的剩余仍为秩 $n-r$ 的有限极空间；辛空间与双曲二次曲面给出 $W(2n-1,F)$ 与 $Q^+(2n-1,F)$ 两类实现。
]

#theorem[平面点线关联界][
设 $P$ 为有限点集，$L$ 为有限仿射直线族，$I(P,L)$ 为关联数。在任意二维实向量空间中，
$ I(P,L) <= 4 lr((abs(P)^(2/3) abs(L)^(2/3) + abs(P) + abs(L))). $
在素域平面中，Stevens--de Zeeuw 定理给出绝对常数控制的关联上界，并在 $abs(P) <= p^(8/5)$ 时推出 $k >= 2$ 的富线估计与 $L^2$ 矩截断；$k=1$ 时结论不成立，因过单点的直线可无限多。
]
