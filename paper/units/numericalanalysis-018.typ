== 有限差分算子与离散边值问题

有限差分在网格上用线性组合逼近导数。以下恒设 $h != 0$，节点为 $x_j=x_0+j h$。

#definition[差分、模板与节点差商][
对网格函数 $u$，一阶前向差分与 $m$ 阶非等距差分为
$ Delta_h u(x)=u(x+h)-u(x), quad Delta_(h_1,dots,h_m)u(x)=sum_(I subset.eq lr(\{1,dots,m\})) (-1)^(m-|I|) u(x+sum_(i in I) h_i). $
中心 $p$ 阶模板取
$ D_h^(p,q)u(x)=h^(-p) sum_(j=-r)^r c_j u(x+j h), quad r=floor((p-1)/2)+q, $
其中 $c_j$ 为使单项式矩 $sum_j c_j j^m$ 在 $m=p$ 时为 $p!$、在 $m<p+2q$ 且 $m != p$ 时为零的唯一权；反射性给出 $c_(-j)=(-1)^p c_j$。另一方面，对互异节点 $x_1,dots,x_n$，令
$ omega_k=product_(i != k)(x_k-x_i)^(-1), quad f[x_1,dots,x_n]=sum_(k=1)^n f(x_k) omega_k , $
称为节点权与牛顿差商。
]

这些差商与节点次序无关，并满足递推
$ f[x_1,dots,x_n]=frac(f[x_2,dots,x_n]-f[x_1,dots,x_(n-1)],x_n-x_1). $
$n$ 个节点上的差商消灭次数小于 $n-1$ 的多项式；若节点非负递增，则 $t^d$ 的差商非负，而节点均小于 $c$ 时 $(c-t)^(-1)$ 的差商为正。节点权还满足单位分解及相应的矩恒等式。

#theorem[矩条件与余项估计][
若 $u$ 在含 $x$ 的区间上 $p+2q$ 次连续可微，则
$ abs(D_h^(p,q)u(x)-u^((p))(x)) <= C_(p,q) M h^(2q), quad M=sup abs(u^((p+2q))), $
其中 $C_(p,q)=frac(1,(p+2q-1)!) sum_j abs(c_j) abs(j)^(p+2q)$。中心模板的反射对称性消去相反奇偶性的矩；若某阶矩偶然消失，误差阶可相应提高，但一般不能提高。例如 $p=q=1$ 时对 $x^3$ 的误差恒为 $h^2$。在相应正则性下，
$ abs(frac(u(x+h)-u(x-h),2h)-u'(x)) <= frac(B,6) h^2, quad abs(frac(u(x+h)-2u(x)+u(x-h),h^2)-u''(x)) <= frac(B,12) h^2 . $
逐坐标应用即得多维梯度与 Hessian 的 $O(h^2)$ 估计，以及迎风一阶格式的 $O(h)$ 估计。
]

#proof[
将各网格值在 $x$ 处作泰勒展开。矩条件消去低次项，积分型拉格朗日余项给出上述常数；中心模板的奇偶性进一步消去若干矩。$x^3$ 的中心一阶差分为 $x^2+h^2$，故 $h^2$ 项不可删。多维情形对每个坐标分别估计后取欧氏范数即可。
]

#definition[离散边值算子][
设 $N>=1$。一维 Dirichlet 拉普拉斯为
$ (L_h^D v)_j=frac(v_(j-1)-2v_j+v_(j+1),h^2), quad 1<=j<=N, $
边界 $v_0=v_(N+1)=0$；Neumann 情形以镜像 $v_(-1)=v_1$、$v_(N+1)=v_N$ 代替。二维矩形或三维方格上的算子取各坐标一维算子的克罗内克和，分别给出五点与七点格式。相应离散内积为
$ chevron.l u,v chevron.r_h=h^d sum_p u_p v_p , $
变量系数格式可写成 $R D R^T$，其中 $D$ 为通量系数对角阵，$R$ 为一阶差分矩阵。
]

#theorem[谱分解、条件数与离散 Poincaré 不等式][
一维 Dirichlet 算子的特征对为
$ lambda_k=frac(4,h^2) sin^2 frac((k+1)pi,2(N+1)), quad phi_k(j)=sqrt(frac(2,N+1)) sin frac((j+1)(k+1)pi,N+1). $
离散正弦变换矩阵对称且为对合，故给出正交谱分解；高维谱为各坐标特征值之和。Dirichlet 算子正定，Neumann 算子半正定且核为常数，加 $alpha L$ ($alpha>=0$) 后正定可逆。谱隙给出
$ 4 sin^2 frac(pi,2N) sum_j (v_j-mu)^2 <= sum_(i=1)^(N-1)(v_(i+1)-v_i)^2, $
以及周期情形右端改为相邻差平方和、常数改为 $4 sin^2(pi/N)$ 的同类不等式，其中 $mu$ 为相应离散均值。一维 Dirichlet 条件数有闭式
$ kappa(N)=frac(sin^2 frac(N pi,2(N+1)), sin^2 frac(pi,2(N+1))) tilde.eq frac(4,pi^2)N^2 ; $
方格上特征值关于坐标交换对称，至多有 $m(m+1)/2$ 个不同值。离散格林矩阵表明逆算子满足 $norm((L_h^D)^(-1))_infinity <= (N+1)^2/8$，而三维 Neumann 网格上的分部求和、逆不等式与 Sobolev 不等式给出相应的 $L^infinity$、$L^4$ 控制。
]

#theorem[守恒格式与极值原理][
对最近邻区室链，保守通量算子的总和只余线性清除项，并满足列对角占优的 $L^1$ 先验估计及正性保持；均匀正清除率下稳态方程唯一可解。多维 Lax–Friedrichs 与迎风通量均具有界面差分望远镜形式，故在周期盒上总质量守恒；在相应 CFL 条件，如 $d alpha d t \/ d x <= 1$ 或 $d t sum_k abs(v_k)<=d x$，下，前向 Euler 步保持区间 $[m,M]$，三阶段三阶强稳定 Runge–Kutta 步保持任意凸不变量。相应 Crank–Nicolson 离散对一维聚焦立方 Schrödinger 方程在 $L^2$ 与能量意义下精确守恒。
]

作为无需减法的导数近似，复步差分 $frac(upright("Im") f(x+i h),h)$ 对在实轴取实值的全纯函数以 $O(h^2)$ 误差逼近导数，对次数不超过二次的多项式无截断误差，其多维偏导、梯度与 Jacobian 有相同估计。最后，多项式图像弧长 $integral_a^b sqrt(1+P'(x)^2) dif x$ 对平移不变，且被导数差的 $L^1$ 范数控制；二次情形可由反双曲正弦原函数闭式求出。
