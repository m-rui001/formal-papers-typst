== 球面构型、覆盖与三角几何

设 $E$ 为实内积空间，$S(E)$ 为其单位球面。对单位向量 $x,y$，有
$ norm(x-y)^2 = 2 - 2 lr(chevron.l x, y chevron.r). $
对有限指标集 $I$ 上的族 $x=(x_i)_(i in I)$ 与实函数 $h$，定义离对角 $h$-能量和对数能量
$ cal(E)_h(x)=sum_(i != j) h lr(chevron.l x_i,x_j chevron.r), quad cal(L)(x)=sum_(i != j) log frac(1, norm(x_i-x_j)). $
当 $x$ 单射时，
$ cal(L)(x) = -frac(1,2) sum_(i != j) log (1 - lr(chevron.l x_i,x_j chevron.r)) - frac(abs(I)(abs(I)-1),2) log 2. $
若 $abs(I)>=2$ 且任意 $i != j$ 满足 $lr(chevron.l x_i,x_j chevron.r) = -1/(abs(I)-1)$，称 $x$ 为正则球面单形。

#theorem[正则单形与对数能量驻点][
设 $E$ 有限维且维数至少 $m-1$（$m>=2$），则 $E$ 含有正则球面 $m$-单形；同点数的任意两个正则球面单形由 $E$ 的线性等距互相联系，且其顶点和为零。若单射单位配置 $x$ 是对数能量在单位球面乘积上的局部极小点，则它沿每条与 $x_i$ 正交的单位切向的一阶导数为零，等价于
$ sum_(j != i) frac(1, 1 - lr(chevron.l x_i,x_j chevron.r)) (x_i-x_j) = (abs(I)-1) x_i. $
当 $abs(I)>=2$ 时，任何驻点配置的质心为零，并满足 $sum_j (1 - lr(chevron.l x_i,x_j chevron.r)) = abs(I)$。对成对非正内积的单位向量族有秩界 $abs(I) <= 2 op("dim") E$，且当点数超过张成维数时可分解为互相正交的子族。
]

球面测地距离为 $d_s(x,y)=arccos lr(chevron.l x,y chevron.r)$。对有限集 $T subset S(E)$，记 $d_T(omega)$ 为 $omega$ 到 $T$ 的最短距离（空集时取 $pi$），$d_e(omega)$ 为到对跖对 $lr(\{e,-e\})$ 的距离；球面极坐标把球面测度分解为赤道球面测度与 $sin^(d-2)t dif t$ 的乘积。

#theorem[球面 Voronoi 比较][
设 $E$ 维数 $d>=2$，$T subset S(E)$ 非空有限且不包含于任何开半球，$e in S(E)$。若 $h$ 在 $0<=t<=pi/2$ 上单调不减，则
$ integral_(S(E)) h(d_T(omega)) dif sigma <= integral_(S(E)) h(d_e(omega)) dif sigma. $
若 $h$ 严格递增且等号成立，则 $T = lr(\{e,-e\})$。
]
#proof[
关键是把球面沿经过 $e$ 与 $-e$ 的半大圆分层，并用 Voronoi 胞的径向截断描述距离的上水平集。在每个赤道方向，截断比较给出上水平集的球面测度不超过对跖对对应的测度；不包含于开半球的假设保证截断落在 $0$ 到 $pi/2$ 之间。于是对 $h$ 作层积分并应用球面极坐标公式即得不等式。严格递增时层测度必须逐层相等，这迫使每个方向的最外点只能来自 $e$ 与 $-e$，故 $T$ 为对跖对。
]

对 $d$ 维单位球面，记 $C(x;t)$ 为以 $x$ 为中心、高度阈值 $t$ 的球冠，$sigma_d(C(x;t))$ 为其归一化球面测度。对 $-1<=t<=1$ 及 $d>=1$，
$ sigma_d(C(x;t)) = c_d integral_t^1 (1-tau^2)^(d/2-1) dif tau, quad c_d = frac(Gamma((d+1)/2), sqrt(pi) Gamma(d/2)). $
故它关于 $t$ 严格递减，满足反射对称 $sigma_d(C(x;-t))=1-sigma_d(C(x;t))$，半球测度恒为 $1/2$；带权积分还给出偶数阶内积矩的 Gamma 闭式，奇数阶内积矩为零，平均归一化测地距离恒为 $1/2$。记 $M_c(n,theta)$ 为覆盖 $n$ 维欧氏空间单位球面所需角半径 $theta$ 的闭球冠的最少个数。

#theorem[球冠覆盖的 Wyner 渐近][
对每个 $theta in (0,pi/2)$，
$ lim_(n -> infinity) frac(log M_c(n,theta), n) = -log(sin theta). $
等价地，$log M_c(n,theta)+n log(sin theta)=o(n)$。因此当 $lambda>1$ 且 $lambda sin theta>1$ 时，最优球面覆盖半径 $r(n, floor(lambda^n))$ 对充分大的 $n$ 不超过 $theta$。
]

称 $n$ 个单位向量 $tau_1,...,tau_n$ 构成的族为 $(n,theta)$-球面码，若不同下标的内积至多为 $cos theta$；这等价于相应弦距至少为 $sqrt(2(1-cos theta))$。记 $A(d,theta)$ 为 $d$ 维欧氏空间中可实现的最大点数，$K(d)=A(d,pi/3)$ 为接吻数。

#theorem[球面码的核界与交叉多面体极值][
设 $tau_1,...,tau_n$ 是实内积空间中的 $(n,theta)$-球面码，$phi$ 为定义在 $-1<=r<=1$ 上的实函数，$c>0$。若
$ 0 <= sum_(j=1)^n sum_(k=1)^n phi lr(chevron.l tau_j, tau_k chevron.r), quad phi(r)+c<=0 quad (r <= cos theta), $
则 $n <= (phi(1)+c)/c$；若还有 $phi(1)+c<=1$，则 $n<=1/c$。更精细的 Gegenbauer 线性规划界给出同类的维数相关上界。特别地，当 $d>=2$ 时，$A(d,pi/2)=2d$，极值由交叉多面体的 $2d$ 个符号标准基向量实现。
]

最后转向单位 $2$-球面。三个单位向量 $A,B,C$ 的 Gram 行列式为 $Delta=1+2p q r-p^2-q^2-r^2$，其中 $p,q,r$ 为三对两两内积；若 $-1<r<1$ 且 $Delta>0$，则该内积数据可实现为线性无关的三点，且同一数据在三维欧氏空间中由线性等距唯一确定。可行边长恰由三角不等式和 $a+b+c<2pi$ 刻画。记三边角距为 $a,b,c$，三内角为 $alpha,beta,gamma$，球面角盈为 $Omega=alpha+beta+gamma-pi$。

#theorem[球面三角形的角盈与缩放比较][
非退化球面三角形的角盈严格为正。若 $a,b,c$ 为边角距，则 Euler 与 Cagnoli 公式分别给出
$ cos frac(Omega,2) = frac(1 + lr(chevron.l B,C chevron.r) + lr(chevron.l C,A chevron.r) + lr(chevron.l A,B chevron.r), 4 cos frac(a,2) cos frac(b,2) cos frac(c,2)), $
$ sin frac(Omega,2) = frac(delta, 4 cos frac(a,2) cos frac(b,2) cos frac(c,2)), $
其中 $delta$ 为正向三元组的标量三重积。若 $a+b+c<2pi$，把三边同时乘以 $t in (0, 2pi/(a+b+c))$，则三个内角随 $t$ 严格增大；当 $t -> 0^+$ 时它们趋于相应欧氏三角形的角。因此每个球面角严格大于其欧氏比较角。
]
