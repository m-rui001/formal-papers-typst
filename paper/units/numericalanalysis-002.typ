== 各向异性拉格朗日插值与误差估计

设 $Omega=(0,1)^2$，$bar Omega=[0,1]^2$，其边界记为 $partial Omega$。对轴平行闭矩形 $R=[a_x,b_x]times[a_y,b_y]$ 及 $u,v:R->bb(R)$，记
$ (u,v)_{L^2(R)}=integral_R u(p)v(p) dif p, quad abs(u)_(H^1(R))^2=integral_R (abs(partial_x u)^2+abs(partial_y u)^2) dif p, $
并令 $norm(u)_(L^2(R))^2=(u,u)_{L^2(R)}$。对 $epsilon.alt>=0$，定义奇异摄动能量范数
$ E_(epsilon.alt,R)(u)^2=epsilon.alt abs(u)_(H^1(R))^2+norm(u)_(L^2(R))^2. $

设区间 $[a,b]$ 的长度为 $h=b-a$，$k>=1$。取等距节点 $x_s=a+s h/k$，$s=0,1,dots.h,k$，并令 $lambda_s$ 为满足 $lambda_s(x_r)=delta_(s r)$ 的次数不超过 $k$ 的拉格朗日基函数。节点插值为
$ I_k f=sum_(s=0)^k f(x_s)lambda_s. $
该插值具有单位分解、仿射协变性与反射对称性，并精确再现次数不超过 $k$ 的多项式。

#theorem[一维稳定性与误差][
存在仅依赖 $k$ 的正常数，使
$ norm(lambda_s)_(L^infinity([a,b])) <= C_k, quad norm(lambda_s')_(L^infinity([a,b])) <= D_k h^(-1). $
若节点值满足 $abs(f(x_s))<=M$，则
$ norm((I_k f)')_(L^2(a,b))^2 <= C_k h^(-1) M^2, quad norm((I_k f)')_(L^2(a,b))^2 <= C_k h^(-2) norm(I_k f)_(L^2(a,b))^2. $
此外，若 $1<=m<=k+1$ 且 $f in C^m([a,b])$，则
$ norm(f-I_k f)_(L^2(a,b))^2 <= C_k h^(2m) norm(f^((m)))_(L^2(a,b))^2. $
]
#proof[
关键是把区间仿射缩放到单位区间，在参考区间上估计基函数及其导数，再用逆映射返回；误差界由带积分余项的泰勒展开与节点插值的局部消去得到。下文同一记号下的常数可因不等式的不同而改变。
]

在二维矩形 $R$ 上，记 $cal{Q}_k$ 为由 $x^m y^n$（$0<=m,n<=k$）张成的张量积多项式空间。以两个方向的一维基函数定义张量积插值
$ I_k^R v=sum_(s=0)^k sum_(t=0)^k v(x_s,y_t)lambda_s^x(x)lambda_t^y(y). $
它等于先沿一个坐标方向、再沿另一方向的迭代插值，并精确再现 $cal{Q}_k$；另一方面，$x^(k+1)$ 不属于 $cal{Q}_k$，故这一再现性质并非空洞。

#theorem[各向异性误差估计][
设 $R$ 的边长为 $h_x,h_y$，$k>=1$，并假设 $v$ 有相应阶数的连续偏导数。存在仅依赖 $k$、与网格长宽比无关的 $C_k>0$，使
$ norm(v-I_k^R v)_(L^2(R))^2 <= C_k (h_x^(2(k+1)) norm(partial_x^(k+1) v)_(L^2(R))^2 + h_y^(2(k+1)) norm(partial_y^(k+1) v)_(L^2(R))^2), $
且沿 $x$ 方向的误差满足
$ norm(partial_x(v-I_k^R v))_(L^2(R))^2 <= C_k (h_x^(2k) norm(partial_x^(k+1) v)_(L^2(R))^2 + h_y^(2(k+1)) norm(partial_x partial_y^(k+1) v)_(L^2(R))^2). $
]
#proof[
把张量插值写成 $I_k^R=I_x I_y$，将误差分解为 $I_x(I_y v-v)+(I_x v-v)$。第一项用一维插值误差与 $I_x$ 的稳定性估计，第二项直接用一维估计；对 $x$ 求导时改用 $I_x$ 的导数稳定性，从而所得常数不含网格步长之比。
]

在 $bar Omega$ 上取正则张量网格，其节点坐标 $x_0=0$、$x_N=1$ 与 $y_0=0$、$y_N=1$ 均严格递增。记 $h_(x,i)=x_(i+1)-x_i$，$h_(y,j)=y_(j+1)-y_j$，单元为
$ K_(i j)=[x_i,x_(i+1)] times [y_j,y_(j+1)]. $
网格可交换坐标及关于两轴反射；子矩形可分解为若干闭单元之并，不同单元在平面勒贝格测度意义下几乎处处不交，因而集合积分可按单元求和；公共边上的连续性又使分片积分可以合并。

#definition[网格函数空间][
记 $C_h^1$ 为在 $bar Omega$ 上连续、且在每个闭单元 $K_(i j)$ 上可延拓为全局 $C^1$ 函数类的函数全体。给定 $k$，令 $V_h$ 为在 $bar Omega$ 上连续、在每个 $K_(i j)$ 上属于 $cal{Q}_k$、并在 $partial Omega$ 上取零值的函数所成实向量空间。
]

在每条网格边的 $k$ 等分子节点上取一维帽函数，端点处的重复节点合并，得到全局节点基函数 $theta_(i,j)^(s,t)$，它等于两个方向帽函数的乘积。全局插值 $v^I$ 按节点值展开，并在 $bar Omega$ 上与任一属于分片 $cal{Q}_k$ 类的函数恒等；$V_h$ 中任一函数均可由内部节点基函数展开。当 $k>=1$ 且 $N>=2$，或 $N>=1$ 且 $k>=2$ 时，$V_h$ 非平凡。

对 $b=(b_1,b_2) in C^1(bar Omega,bb(R)^2)$，记 $D_b v=b_1 partial_x v+b_2 partial_y v$。

#theorem[分片分部积分与离散恒等式][
设 $v in C_h^1$ 且在 $partial Omega$ 上为零，$u in C^2(bar Omega)$。则
$ (-Delta u,v)_{L^2(Omega)}=(nabla u,nabla v)_{L^2(Omega)}, quad (-epsilon Delta u+mu u,v)_{L^2(Omega)}=epsilon(nabla u,nabla v)_{L^2(Omega)}+mu(u,v)_{L^2(Omega)}. $
若 $b in C^1(bar Omega,bb(R)^2)$，$u,v in C_h^1$ 中至少一个在边界为零，记 $d_b=partial_x b_1+partial_y b_2$，则
$ (D_b u,v)_{L^2(Omega)}=-(u,d_b v+D_b v)_{L^2(Omega)}, quad (D_b v,v)_{L^2(Omega)}=-1/2 integral_Omega d_b(p) v(p)^2 dif p. $
]
#proof[
在每一单元上对相应偏导使用一维微积分基本定理，再对所有单元求和。由于函数连续，相邻单元公共边上的法向边界项成对抵消；若其中某个函数在 $partial Omega$ 上为零，外边界项也消失，即得各恒等式。
]

#theorem[协调嵌入与 Poincaré 不等式][
每个在 $partial Omega$ 上为零的 $v in C_h^1$ 的零延拓属于 $W^(1,2)(bb(R)^2)$，并给出 $H_0^1(Omega)$ 中元素；其弱梯度在几乎处处意义下与分片梯度一致。若 $V_h$ 中两个函数给出同一 $H_0^1(Omega)$ 元素，则它们在 $bar Omega$ 上恒等。进一步，
$ norm(v)_(L^2(Omega))^2 <= 1/2 norm(partial_x v)_(L^2(Omega))^2, quad norm(v)_(L^2(Omega))^2 <= 1/2 abs(v)_(H^1(Omega))^2. $
因而对 $0<epsilon$、$mu>=0$，由能量内积定义的相应双线性型在 $H_0^1(Omega)$ 上强制。
]
#proof[
沿坐标方向使用边界为零的一维微积分基本定理，得到方向 Poincaré 界；零延拓跨越边界时不产生跳跃项，故弱可微。强制性与嵌入则由能量等式和上述 Poincaré 界直接推出。
]
