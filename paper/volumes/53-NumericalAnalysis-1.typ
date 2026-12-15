#import "/paper/lib/preamble.typ": *
#let unit-label = "数值分析"
#set document(title: "数值分析（1/2）——Numerical Analysis", author: "Formal Papers")
#counter(page).update(1)
#block(height: 62%)[#align(center + horizon)[
  #text(size: 11pt, fill: luma(90))[#series]
  #v(1.2em)
  #text(size: 26pt, weight: "bold")[数值分析（1/2）]
  #v(0.5em)
  #text(size: 13pt, fill: luma(80))[Numerical Analysis]
  #v(1.5em)
  #text(size: 9pt, fill: luma(110))[60 节]
]]
#pagebreak()
#outline(title: [目录], depth: 2, indent: 0em)
#pagebreak()
== 本章范围

本章按依赖顺序叙述 1316 个模块的内容，分为 79 节，涵盖 Linear Algebra、逼近、Time Integration、Finite Element、Neural Network、Finite Difference、求积、拟蒙特卡罗、Finite Volume、Floating Point、Model Reduction、Interpolation、Summation By Parts、边界元、鞍点、Interval Arithmetic，等 36 个方向。各节先给出定义，再给出主要结果。

#remark[规模][Linear Algebra 251 个模块；逼近 236 个模块；Time Integration 171 个模块；Finite Element 99 个模块；Neural Network 76 个模块；Finite Difference 74 个模块；求积 69 个模块；拟蒙特卡罗 34 个模块；Finite Volume 33 个模块；Floating Point 29 个模块；Model Reduction 29 个模块；Interpolation 23 个模块；Summation By Parts 20 个模块；边界元 19 个模块；鞍点 14 个模块；Interval Arithmetic 12 个模块。]
#pagebreak()
== 数值分析中的外推、卷积与伪逆条件数

#definition[几何比 Richardson 权][
设 $m>=1$，$r>0$ 且 $r != 1$；更一般地，只需 $r^k$ 在 $k=0, ..., m-1$ 上两两不同。令 $x_k=r^k$，定义 $m times m$ 矩阵 $V_m(r)$ 的 $(i,j)$ 元为 $r^(i j)$，并令
$ alpha_k = product_(j != k) frac(r^j, r^j - r^k), quad R_m(r,N,h)=sum_(k=0)^(m-1) alpha_k N(r^k h). $
称 $alpha_k$ 为几何比 Richardson 权，$R_m$ 为其 $m$ 点外推组合；$r=1/2$ 时即二进情形。
]

#theorem[Vandermonde 系统与矩恒等式][
当 $r^k$ 两两不同时，$V_m(r)$ 对称且非奇异，权向量满足
$ V_m(r) alpha = e_0, quad sum_(k=0)^(m-1) alpha_k = 1, quad sum_(k=0)^(m-1) alpha_k r^(k j)=0 quad (1<=j<m). $
该线性系统的解唯一，且第 $m$ 阶矩为
$ sum_(k=0)^(m-1) alpha_k r^(k m) = (-1)^(m-1) r^(m(m-1)/2). $
]

#proof[
把 $alpha_k$ 看成节点 $x_k=r^k$ 的 Lagrange 基多项式在 $0$ 处的值。于是对任意次数小于 $m$ 的多项式 $p$，有 $sum_k alpha_k p(x_k)=p(0)$，依次取 $p(t)=1,t,...,t^(m-1)$ 即得所述系统，节点互异则保证解唯一。余项公式 $t^m-P(t)=product_(j=0)^(m-1)(t-x_j)$ 在 $t=0$ 处取值，给出第 $m$ 阶矩恒等式。对称性与非奇异性分别来自 $r^(i j)=r^(j i)$ 与节点互异。
]

由矩恒等式，对任意 $P(t)=M+sum_(j=1)^(m-1) K_j t^j$ 均有 $R_m(r,P,h)=M$。若在每个节点 $t=r^k h$ 上 $|N(t)-P(t)|<=C|t|^m$，则
$ |R_m(r,N,h)-M| <= lr(sum_(k=0)^(m-1) abs(alpha_k) r^(k m)) C |h|^m, $
故 $N(h)-P(h)=O(h^m)$ 时外推后的误差仍为 $O(h^m)$。同一权系还给出 Neville--Richardson 递推
$ R_(m+1)(r,N,h)=frac(R_m(r,N,r h)-r^m R_m(r,N,h), 1-r^m), $
取 $r=1/2$ 即为二进递推。

下面转向离散序列上的循环算子。设 $X in bb(R)^(T times C)$，$T,K,S>0$。循环填充的总宽度为 $K-1$，左、右宽度分别为 $floor((K-1)/2)$ 与其余部分，越界下标按模 $T$ 回绕；记填充序列为 $tilde X in bb(R)^((T+K-1) times C)$。令 $T_S=ceil(T/S)$，核 $W in bb(R)^(N_f times K times C)$ 给出的步长 $S$ 一维循环卷积为
$ (cal(C)_W X)_(i,n)=sum_(k=0)^(K-1) sum_(c=0)^(C-1) W_(n,k,c) tilde X_(i S+k,c)+b_n, quad 0<=i<T_S, 1<=n<=N_f. $
逐点作用 $phi$ 即得激活循环卷积；$K=S=1$ 时退化为逐点 $1 times 1$ 卷积。取 Swish 激活 $phi(z)=z sigma(z)$，其中 $sigma$ 为 Sigmoid。通道注意力先作步长 $1$ 的激活卷积，再对每个时刻的通道向量作层归一化
$ "LN"_(epsilon,gamma,beta)(x)_c=gamma_c frac(x_c-bar x, sqrt(v(x)+epsilon))+beta_c, $
其中 $bar x$ 与 $v(x)$ 分别为该向量的均值与方差；随后经全局平均池化、两层带 Swish 的全连接网络和 Sigmoid 生成权重 $a_c$，最后令输出为归一化张量与 $a_c$ 的逐通道乘积。

#theorem[循环算子的正则性与等变性][
若 $phi$ 为 $C^k$，则循环填充、上述卷积及其激活版本、逐点 $1 times 1$ 卷积，以及 $epsilon>0$ 时的层归一化和完整通道注意力均为 $C^k$。Swish 对任意阶光滑，并满足
$ abs("swish" z)<=abs(z), quad "swish" z - "swish"(-z)=z. $
步长为 $1$ 的循环卷积与循环平移交换；全局平均池化与通道注意力权重 $a_c$ 均在循环平移下不变，且 $0<a_c<1$；层归一化在常值平移下不变，完整通道注意力输出亦与循环平移交换。
]

这些正则性结论由线性映射和光滑函数的复合保持 $C^k$ 直接得到；等变性则来自模 $T$ 回绕下标在整体平移后的重排，而滑动窗口的宽度不随平移改变。

对 $A in bb(R)^(m times n)$，记 $A^+$ 为其 Moore--Penrose 伪逆，定义
$ kappa_2^+(A)=norm(A)_2 norm(A^+)_2. $
对映射 $f:E -> F$ 及 $x in E$，令其相对条件数为比值 $frac(norm(f(y)-f(x)), norm(y-x)) frac(norm(x), norm(f(x)))$ 沿 $y -> x$、$y != x$ 的上极限，并在 $f(x)=0$ 时规定为 $infinity$。当 $f$ 在 $x$ 处可微且 $f(x)!=0$ 时，该数等于 $norm(D f(x)) norm(x)/norm(f(x))$。

#theorem[伪逆条件数与相对条件界][
若 $A in bb(R)^(m times n)$，$x in (op("ker") A)^perp$ 且 $A x != 0$，则
$ kappa_("rel")(A,x) <= kappa_2^+(A). $
当 $A$ 列满秩时该不等式对所有 $x != 0$ 成立；当 $A$ 非零且核非平凡时，存在 $x$ 使 $kappa_("rel")(A,x)>kappa_2^+(A)$。此外，$kappa_2^+(A)$ 对零矩阵取 $0$，对非奇异方阵等于通常的谱条件数，并在正秩时等于最大与最小正奇异值之比。
]

#proof[
记 $sigma_("min")^+$ 为 $A$ 的最小正奇异值，则 $norm(A^+)_2=1/sigma_("min")^+$。若 $x perp op("ker") A$，则 $x=A^+ A x$，从而 $norm(x)<=norm(A^+)_2 norm(A x)$，于是
$ frac(norm(A) norm(x), norm(A x)) <= norm(A) norm(A^+)_2 = kappa_2^+(A). $
线性映射的相对条件数正是该比值，故得正交补上的界。若 $x=u+v$，其中 $u in op("ker") A$、$v perp op("ker") A$，则 $A x=A v$ 与 $u$ 无关而 $norm(x)$ 可任意增大，故核非平凡时严格上界可被超越。奇异值之比及零矩阵、非奇异方阵的表述由谱分解直接得到。
]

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

== 数值逼近中的样条、切比雪夫与几何拼接

设 $f$ 在 $[t_0-r,t_0+r]$ 上充分光滑，给定系数 $a_0,dots.h,a_m$，称
$ P_m(a;t_0,t)=sum_(j=0)^m frac(a_j, j!)(t-t_0)^j $
为以 $t_0$ 为中心的 $m$ 次近似 Taylor 多项式。它连续，且当 $a_j=f^((j))(t_0)$ 时与精确 Taylor 展开一致。

#theorem[近似 Taylor 一致误差][
若 $abs(t-t_0)<=r$，$abs(f^((j))(t_0)-a_j)<=delta_j$（$0<=j<=m$），且 $abs(f^((m+1))(s))<=M$，则
$ abs(f(t)-P_m(a;t_0,t)) <= sum_(j=0)^m frac(delta_j r^j, j!) + frac(M r^(m+1), (m+1)!) . $
若每个系数误差均为严格不等式，则对应的和项也是严格的。
]
#proof[
将 $f-P_m$ 分成系数误差项与精确 Taylor 余项，前者用三角不等式逐项估计，后者由 $(m+1)$ 阶导数界控制；两式相加即得。严格情形只需在每一步保留严格不等号。
]

在单调节点列上，Cox–de Boor 递推给出 $p$ 次 B 样条基 $N_(i,p)$；钳制节点将端点重数为 $p+1$。基函数具局部支集，在 $bb{R}$ 上非负，并在钳制区间上单位分解。Bernstein–Bézier 基同样单位分解，升阶保持曲线不变，de Casteljau 分割给出曲面片细分。

#theorem[B 样条、有理样条与拟插值][
对钳制节点，有理 B 样条基 $R_i=frac(w_i N_i, sum_j w_j N_j)$ 在正权下非负并单位分解，对应曲线具有凸包性与仿射等变性。Böhm 插入单节点保持钳制性并使样条空间嵌套；$d$ 次钳制均匀曲线为 $C^(d-1)$，其 $r$ 阶导数由 $r$ 阶虚拟控制点表示。de Boor–Fix 拟插值精确再生次数不超过 $p$ 的多项式，并对 $C^(r,alpha)$ 函数给出由最大网格步长的 $r+alpha$ 次幂控制的均匀误差。
]

Chebyshev 多项式 $T_n$ 由 $cos(n theta)=T_n(cos theta)$ 定义。取第一类零点
$ x_j=cos((2j+1)pi/(2(n+1))), quad 0<=j<=n, $
以及 Lobatto 节点 $cos(j pi/n)$。重心 Lagrange 第二公式对权缩放不变，Salzer 权给出 Lobatto 节点的闭式；重心有理函数的箭头矩阵满足 $op("det")(z B-E)=-P_(t,beta)(z)$。

#theorem[Chebyshev 稳定化与谱收敛][
在 $n+1$ 个第一类零点上，等权求积对所有次数不超过 $2n+1$ 的多项式精确；对次数不超过 $n$ 的 $q$，有
$ integral_(-1)^1 q^2 dif x <= frac(pi, n+1) sum_(j=0)^n q(x_j)^2, $
其零点插值满足同一 $L^2$ 界。存在常数 $C$，使 Lebesgue 常数不超过 $C(1+log(n+1))$，Vandermonde 矩阵的条件数不超过 $sqrt(2)$。Lobatto 节点同样具有离散正交性与精确节点插值，且 Lebesgue 常数不超过 $frac(2,pi)log n+1$。若 $f$ 有到 Bernstein 椭圆 $E_rho$（$rho>1$）的全纯延拓 $F$ 且 $abs(F)<=M$，则 Chebyshev 系数指数衰减，截断投影、两类节点插值及 Clenshaw–Curtis 求积均按 $rho^(-n)$ 几何收敛，最佳一致误差同阶；张量积解析 Gevrey-1 类有同类误差界。对 Lipschitz 函数，最佳一致误差为 $O(n^(-1))$，且由 $abs(x)$ 的 Bernstein 下界可见一般不能改进；Chebyshev 插值多出对数因子，该因子不能无条件删去。
]
#proof[
离散正交性由余弦和差化积得到，由此推出求积精确性与 $L^2$ 界。对全纯延拓作代换 $z=(u+u^(-1))/2$，将 Chebyshev 系数写成单位圆 Laurent 系数，并在半径 $rho$ 的圆周上积分估计，即得几何衰减；张量积情形逐坐标应用。
]

给定四条边界曲线 $c_0,c_1,d_0,d_1$，两项线性放样与四角双线性插值的布尔和称为 Coons 片；当且仅当角点相容时它恰好插值四条边，并保持双线性精度和仿射等变性。两片 $F_L,F_R$ 若沿公共界面一阶可微，横向一侧导数 $v_L,v_R$ 与切向导数 $w$ 满足
$ alpha_R v_L - alpha_L v_R + beta w=0, $
其中 $alpha_L,alpha_R>0$，$beta$ 为一次函数，则称其满足分析适用 $G^1$ 拼接。

#theorem[双线性片拼接的充分性与定向][
两片匹配的双线性片若共享非退化界面线段且横向方向一致，则满足上述 $G^1$ 拼接条件。若两片在各自参数域上单射且一阶连续，则横向雅可比行列式之积在界面上处处严格为正，从而不会发生局部折叠。
]

多片计算中，将局部矩阵 $M_p$ 经延拓 $E_p$ 合成为
$ A=sum_p E_p^T M_p E_p. $
其二次型是各局部二次型之和，故保持对称与半正定；当局部矩阵正定且延拓具平凡公共核时，$A$ 正定。相应的能界还给出条件数控制。

== 逼近核、样条与一致逼近中的误差界

设 $a in bb(R)$。三次卷积核定义为
$ w_a(r) = cases(
 (a+2) abs(r)^3 - (a+3) abs(r)^2 + 1 & abs(r)<1,
 a abs(r)^3 - 5a abs(r)^2 + 8a abs(r) - 4a & 1 <= abs(r)<2,
 0 & abs(r)>=2
) $
它在 $abs(r)>=2$ 时为零，且 $w_a(0)=1$、$w_a(k)=0$ 对每个非零整数 $k$ 成立。对 $f: bb(Z)->bb(R)$，令
$ S_a f(x)=sum_(m=-1)^2 f(floor(x)+m) w_a(x-(floor(x)+m)) , $
二维插值取核 $w_a(x)w_a(y)$ 的双重张量积。

#theorem[三次卷积插值][
对每个 $a$，$w_a$ 属于 $C^1(bb(R))$ 但不属于 $C^2(bb(R))$；$S_a f$ 在整数节点处等于 $f$，并连续可微。当 $a=-1/2$ 时，$S_a$ 再生一次与二次多项式，且四点模板的 Lebesgue 函数满足
$ sum_(m=-1)^2 abs(w_a(t-m)) = 1+t(1-t) <= 5/4, quad t in [0,1] . $
二维张量积在整数网格上为恒等，并在 $a=-1/2$ 时再生双二次多项式。
]
#proof[
分段求导得到 $C^1$；在 $r=1,2$ 处左右二阶导数一般不相等。节点性质来自核的 Kronecker 性质。当 $a=-1/2$ 时，四点模板的一、二阶矩与 $1,t,t^2$ 相符，从而有二次再生；Lebesgue 估计由核的显式分段式直接求和得到。二维结论逐坐标应用即可。]

在分段多项式一侧，具有重数 $r_i$ 的结点序列给出次数 $p$、连续阶 $p-r_i$ 的 B 样条；积分归一化形式具有单位积分，而 Greville 坐标 $xi_{i,p}=frac(1,p)sum_(j=1)^p t_(i+j)$ 给出线性再生。

设 $a=t_0<dots<t_m=b$。自然三次样条是分段三次、跨节点二阶连续且在 $a,b$ 二阶导数为零的函数。

#theorem[Holladay 最小曲率][
若 $F$ 在 $[a,b]$ 上具有平方可积二阶导数，并在所有节点与自然三次样条 $s$ 相符，则
$ integral_a^b (D^2 F)^2 dif x = integral_a^b (D^2 s)^2 dif x + integral_a^b (D^2(F-s))^2 dif x . $
因此 $s$ 唯一最小化曲率能，等号成立当且仅当 $F=s$。
]
#proof[
由于 $s$ 在每段为三次多项式且 $F-s$ 在所有节点为零，交叉项经两次分部积分化为端点项并消失。于是得到上述正交分解，第二项非负即给最小性。严格性来自等号条件。]

在实再生核希尔伯特空间 $cal(H)$ 中，记 $K_x$ 为核截面，$f(x)=chevron.l f, K_x chevron.r$。节点 $x_j$ 的插值 $s_X$ 是 $"span" \{ K_(x_j) | j in J \}$ 中在节点匹配 $f$ 的元素，定义功率函数
$ P_X(z)=inf_(u in bb(R)^J) norm(K_z - sum_j u_j K_(x_j)) . $

#theorem[核插值的误差界][
核 $K(a,b)="exp"(-c norm(a-b)^2)$（$c>0$）在任意实内积空间上严格正定。若 $s_X$ 是节点插值，则
$ abs(f(z)-s_X(z)) <= P_X(z) norm(f-s_X)_cal(H) . $
加入 $lambda>0$ 的 Tikhonov 正则化后，对应的变分功率函数给出同样的平方误差界。
]
#proof[
高斯核的正定性由指数级数展开及正定性的逐项保持得到。误差 $f-s_X$ 在节点为零，故与节点核张成的子空间正交；用再生性把 $f-s_X$ 在 $z$ 的取值写成与 $K_z$ 的内积，再对节点子空间作正交投影即得功率函数界。正则化情形是相应二次泛函极小化的等价形式。]

令 $"sinc"(x)=sin(pi x)/(pi x)$，并令 $"sinc"(0)=1$。双指数带类由在 $abs(Im z)<d$ 上全纯并以双指数因子衰减的函数组成；对 $h>0$，无限插值级数为
$ S_h F(x)=sum_(k in bb(Z)) F(k h) "sinc"((x-k h)/h) . $

#theorem[双指数 Sinc 收敛][
若 $F$ 属于参数为正的双指数带类，且 $0<d<pi/2$，则上述级数绝对收敛并在每个节点插值。离散误差在实轴上一致地由参数 $L,R,alpha,beta,d$ 与步长给出的显式界控制。
]
#proof[
关键是估计 $F$ 在水平线 $Im z=plus.minus b$（$abs(b)<d$）上的 $L^1$ 范数，并把差的积分表示为围道积分。利用 $"sinc"$ 的留数结构逐项估计，得到级数收敛与误差界；对虚部参数取最优即得一致版本。]

对 $f in C([a,b])$，记 $E_n(f)=inf_(op("deg") p <= n) norm(f-p)_infinity$，节点插值投影 $L_n$ 的 Lebesgue 常数为 $Lambda_n$。有准最优估计
$ norm(f-L_n f)_infinity <= (1+Lambda_n) E_n(f) . $

#theorem[多项式投影的对数下界][
设 $L$ 是从 $C([a,b])$ 到次数不超过 $n$ 的多项式空间的连续线性投影，则对 $n>=1$，
$ norm(L) >= 2/pi^2 "log" n - 1/2 . $
]
#proof[
Berman 对称化把 $L$ 提升为圆周上的三角多项式投影，并保持范数不增。与 Dirichlet 核卷积后，投影范数不小于该核的 $L^1$ 范数；Dirichlet 核的 $L^1$ 积分具有调和和对数下界，代入即得结论。]

称多项式对 $(N,D)$ 在原点以阶 $p$ 逼近 $e^X$，若 $D(0)!=0$ 且 $D e^X-N$ 直到 $X^p$ 的系数均为零。

#theorem[指数有理逼近的阶障碍][
在特征零域上，若 $N/D$ 在原点以阶 $p$ 逼近 $e^X$，则
$ p <= op("deg") N + op("deg") D . $
若 $N,D in bb(R)[X]$ 且 $D$ 在实数上分解为一次因子，则更强地有 $p <= op("deg") N + 1$。两个界均可达；$[1/1]$ Padé 对 $(1+X/2,1-X/2)$ 具有实极点并达到 $p=2=op("deg")N+1$。
]
#proof[
阶条件意味着 $N$ 与 $D e^X$ 的前 $p+1$ 个系数一致；若 $p>op("deg")N+op("deg")D$，这些线性条件迫使 $N=D=0$，与 $D(0)!=0$ 矛盾。实极点情形对分母的实根个数归纳，利用实根多项式在 $P |-> P+P'$ 下仍分解为实一次因子，每增加一个极点至多提高一阶逼近。]

== 逼近论中的正交展开、有理逼近与样条

设 $phi_0, dots, phi_(m-1)$ 为 $[a,b]$ 上连续函数，定义 Gram 矩阵与矩向量
$ G_(i k)=integral_a^b phi_i (x) phi_k (x) dif x, quad b_i=integral_a^b f(x) phi_i (x) dif x. $

#theorem[正交最小二乘][：若诸 $phi_i$ 线性无关，则 $G$ 正定，极小化系数唯一，且由正规方程 $G c=b$ 给出；等价地，残差 $f-sum c_i phi_i$ 与每个 $phi_i$ 正交。若诸 $phi_i$ 两两 $L^2$-正交，则 $c_i=b_i \/ G_(i i)$。在 $[0,1]$ 上取单项式基，得 $G_(i k)=1\/(i+k+1)$，即正定的 Hilbert 矩阵。]

#proof[把误差写成 $(c-c_*)^T G(c-c_*)+"常数"$。正定性由 $c^T G c=integral (sum c_i phi_i)^2$ 与线性无关得到；一阶变分为零即正规方程。正交时交叉项消失。]

形式幂级数的 $[m\/n]$ Padé 逼近是一对 $(P,Q)$，满足 $op("deg") P<=m$、$op("deg") Q<=n$、$Q!=0$，且 $Q f-P$ 的 $0$ 至 $m+n$ 次系数全为零；若 $Q(0)$ 可逆，称 Baker 型。

#theorem[指数 Padé 与稳定性][：特征零域上的 Baker 型 $[m\/n]$ 逼近除标量外唯一。对 $e^z$，分母与分子满足 $q_(k,m)(-z)=p_(m,k)(z)$，且 $q_(k,m)(z) q_(k,m)(-z)-p_(k,m)(z) p_(k,m)(-z)=(-1)^m$；对角分母在闭左半平面无零点，故对角 Padé 逼近 $A$-稳定并在虚轴上模为 $1$。$(M+1)$ 级 Gauss--Legendre 配置法的稳定函数正是 $p_(M+1,M+1)\/q_(M+1,M+1)$，因而该方法辛、代数稳定且 $A$-稳定。混合阶 $P_(L,M;alpha)=alpha P_(M\/M)+(1-alpha)P_(L\/M)$ 在 $M-2<=L<=M$、$0<=alpha<=1$ 时仍 $A$-稳定，且界 $M-2$ 不可放宽。]

#proof[Padé 条件等价于 Toeplitz 线性系统；代入 $e^z$ 可得上述恒等式。稳定性由虚轴上的能量恒等式推出，而配置法的稳定性函数由配置矩阵行列式化为对角 Padé 比式。]

设 $X$ 紧致，$mu$ 为概率测度，$V$ 为连续实函数的有限维子空间。正求积用节点 $x_j$ 与正权 $omega_j$ 精确表示 $integral f dif mu$，若 $sum omega_j f(x_j)=integral f dif mu$ 对所有 $f in V$ 成立。

#theorem[Tchakaloff 正求积][：存在对所有 $f in V$ 精确的正求积，节点数 $N$ 满足 $1<=N<=op("dim") V+1$；若 $1 in V$，可取 $N<=op("dim") V$，且总权为 $1$。复化子空间亦成立。]

#proof[将 $V$ 的矩向量写成点评价的凸锥组合，再用 Carathéodory 定理把表示降到至多 $op("dim") V+1$ 个点；$1 in V$ 时总权约束省去一个自由度。]

Richardson 外推以除式 $r^p-1$ 逐项消去渐近误差，固定列保持原序列的极限。自然三次样条则是在严格分划上分段三次、二阶导数连续且两端二阶导数为零的函数。

#theorem[样条与核插值][：自然三次样条 $s$ 满足插值条件时，对任意在节点为零的 $g$ 有 $integral_a^b s''(x) g''(x) dif x=0$，故 $s$ 为最小曲率解。次数 $p$ 的夹持 B 样条配置矩阵非奇异，当且仅当每个内部配置点 $t_i$ 满足 $u_i<t_i<u_(i+p+1)$。对严格条件正定核 $Phi$ 与多项式空间 $cal(P)$，鞍点系统
$ sum_j c_j Phi(x_i,x_j)+sum_l d_l b_l(x_i)=y_i, quad sum_j c_j b_l(x_j)=0 $
在充分条件下唯一可解并再生 $cal(P)$ 中的多项式。移动最小二乘的 Backus--Gilbert 生成向量是满足 $A Psi=P(X)$ 并使 $frac(1,2) sum Psi_i^2\/w_i$ 最小的唯一向量。]

#proof[曲率正交由分部积分得到；B 样条部分用局部支集与全正性。核插值由鞍点矩阵的非奇异性及二次泛函的极小性得到，拉格朗日乘子给出矩条件。]

在奇多项式构成的子空间中，$x p(x)-1$ 在 $[a,1]$ 上的最佳一致逼近唯一，并在 $n+1$ 个严格递增点等幅交错；更多点的交错不可能。

#theorem[外边界最大模原理][：设 $K subset bb(C)$ 非空紧致，$partial_("out") K$ 为其填充包 $H(K)$ 的边界。若 $u$ 在 $K$ 上非负、在 $H(K)$ 上连续并在其内部次调和，则 $op("sup")_K u=op("sup")_(partial_("out") K) u$。特别地，若 $f$ 在 $H(K)$ 内部全纯且在其上连续，则 $op("sup")_K abs(f)=op("sup")_(partial_("out") K) abs(f)$；对多项式及有限个全纯函数模的和亦成立。]

#proof[在 $H(K)$ 内部应用次调和函数的最大值原理，再由连续性把上界延拓到边界。填洞后内边界不再是边界，于是只剩外边界。]

#example[Gauss--Legendre 节点][：$n$ 次 Legendre 多项式的根在 $(-1,1)$ 中严格递减，且 $z_(n-1-j)=-z_j$；奇数阶的中根为零。由上半节点得到的非负半网格及其平方严格递减。余纬节点 $theta_j=op("arccos") z_j$ 满足 $theta_(n-1-j)=pi-theta_j$，给出球面求积的对称网格。]

== 数值逼近中的插值、求积与样条

本节围绕区间上的函数逼近、求积与样条展开。先考察取值于实希尔伯特空间 $E$ 的函数。

#definition[区间二阶 Sobolev 空间与平滑样条][
设 $a<b$，$E$ 为实希尔伯特空间。二阶区间 Sobolev 空间 $H^2(a,b;E)$ 由初值 $u(a)$、$u'(a)$ 和弱二阶导数 $u'' in L^2((a,b);E)$ 描述，其范数为
$ norm(u)_(H^2)^2 = integral_a^b norm(u(t))^2 dif t + integral_a^b norm(u'(t))^2 dif t + norm(u'')_(L^2)^2. $
给定节点 $mu_i in [a,b]$、权重 $omega_i>0$、数据 $y_i in E$ 及 $alpha>0$，加权三次平滑样条的目标泛函为
$ J_alpha(s) = frac(sum_i omega_i norm(y_i - s(mu_i))^2, sum_i omega_i) + alpha norm(s'')_(L^2)^2. $
]

#theorem[平滑样条的极小元][
若节点中至少有两个不同点，则 $J_alpha$ 在 $H^2(a,b;E)$ 上有唯一极小元，并随 $E$ 的线性等距等变。若数据为仿射型 $y_i=c_0+mu_i c_1$，则 $s(t)=c_0+t c_1$ 是唯一极小元且 $J_alpha(s)=0$。
]
#proof[
将 $J_alpha$ 写成二次泛函，其一阶条件对应双线性型
$ B(s,v)= frac(sum_i omega_i s(mu_i) dot v(mu_i), sum_i omega_i) + alpha s'' dot v''. $
至少两个不同节点使点值控制与二阶导数项共同保证 $B$ 强制，故由 Lax–Milgram 定理得到唯一解，该解即极小元。仿射数据时取 $s(t)=c_0+t c_1$ 使两项均为零，由唯一性得最后断言。
]

一维求积的基本误差由 Peano 核给出。复合梯形规则以步长 $h$ 分割区间，其误差为二阶；二次函数说明该阶数不能改进。

#theorem[复合梯形求积误差][
设 $f in C^2([a,b])$，$M=op("max")_(x in [a,b]) abs(f''(x))$，$h=(b-a)/n$，并令
$ T_n(f)=h ( (f(a)+f(b))/2 + sum_(k=1)^(n-1) f(a+k h) ). $
则
$ abs(integral_a^b f(x) dif x - T_n(f)) <= frac((b-a)h^2,12) M. $
常数 $1/12$ 最优；$f(x)=x^2$ 在 $[0,1]$ 上取等号。
]
#proof[
在每个小区间上对 $f$ 作带积分余项的 Taylor 展开，得该区间误差为 $integral (x-u)(x-v) f''(x)/2 dif x$ 的绝对值不超过 $M(v-u)^3/12$；对 $n$ 个区间求和即可。二次函数的二阶导数恒定，余项同号，故等号成立。
]

圆周梯形规则
$ Q_N(f;c,R)=frac(R,N) sum_(j=0)^(N-1) e^(2 pi i j/N) f(c+R e^(2 pi i j/N)) $
对 Laurent 单项式 $(z-c)^k$ 精确当 $N divides k+1$，否则为零；这一别名行为在环域全纯函数上转化为几何收敛。反平方根则由 Laplace–Gaussian 表示
$ t^(-1/2) = 1/sqrt(pi) integral_(bb(R)) e^(x/2) e^(-e^x t) dif x $
与 sinc 离散化处理：
$ S_h(t)=frac(h,sqrt(pi)) sum_(m in bb(Z)) e^(m h/2) e^(-e^(m h) t). $
在 $[1,T]$ 上选取步长与截断指标可使相对误差不超过给定 $c_0$；矩阵版本 $S_h(W)$ 正定，并在谱落于 $[1,T]$ 时给出 $W^{-1/2}$ 的谱夹逼，从而预处理条件数不超过 $(1+c_0)^2/(1-c_0)^2$。条带全纯函数的无限梯形规则和无限 Sinc 离散误差由水平边界上的 $L^1$ 量控制并指数衰减；Stenger 有理逼近对 $x^beta$ 在 $[0,1]$ 上达到一致指数精度。

Chebyshev 插值与 Fourier 插值的收敛性取决于解析性。多元三角插值在 $N^d$ 网格上精确通过节点，并由 Poisson 别名公式把离散 Fourier 系数表为连续系数的平移和。

#theorem[解析插值的指数收敛][
设 $B=product_(r=1)^n [a_r,b_r]$。若 $f$ 在 $B$ 上连续且各坐标切片在包含相应区间的 Bernstein 椭圆内全纯，则张量 Chebyshev 插值在 $B$ 上一致指数收敛。若 $u$ 是 $2 pi$ 周期实解析函数，则 $N^d$ 网格上的三角插值一致指数收敛，误差由 $N$ 频率盒外 Fourier 系数的绝对和尾控制。
]
#proof[
围道积分对 Fourier 或 Chebyshev 系数给出 $rho^{-k}$ 估计，再对截断尾求和即可。
]

在一般节点插值中，两点 Hermite 插值在 $[0,h]$ 上以不超过 $2n-1$ 次的多项式匹配两端直到 $n-1$ 阶的导数，$n=2$ 时分片三次 Hermite 插值在均匀网格上全局 $C^1$。Thiele 连分式由逆差商递推生成，其 Wallis 分子分母满足
$ A_j(X)B_(j+1)(X)-A_(j+1)(X)B_j(X)=(-1)^(j+1) product_(k=0)^j (X-x_k). $
张量多线性插值在 $C^2$ 函数上具有 $O(N^{-2})$ 误差，并在所有张量网格节点上精确。$A_2$ Chebyshev 多项式由 Newton–Waring 恒等式与半群律刻画，其共轭切片的充满集是 Steiner 三尖瓣域。

Chebyshev–Lobatto 谱微分矩阵由 Lagrange 节点微分矩阵经区间伸缩得到，对次数不超过 $N$ 的多项式精确；边界修正三次 B 样条微分求积的配置矩阵严格对角占优，其逆的无穷范数不超过 $1/2$，一阶权重矩阵的无穷范数不超过 $5322/259$，且对三次多项式精确而四次不精确。平滑样条影响矩阵 $A(lambda)$ 满足
$ y^T A(lambda) y = norm(A(lambda)y)_2^2 + n lambda norm(S_lambda y)_(m,2)^2, $
由此得到特征值衰减、自由度迹界及 Utreras 方差界。

层级差分与组合技术把高维全网格和压缩为下闭指标集上的少量张量网格。

#theorem[稀疏网格组合恒等式][
对有限下闭指标集 $I subset.eq bb(N)^d$，定义
$ Delta_l P = sum_(z in \{0,1\}^d) (-1)^(sum_i z_i) P(l-z), $
越界项取 $0$。则稀疏网格和 $sum_(l in I) Delta_l P$ 等于组合技术加权和 $sum_(l in I) c_I(l) P(l)$，其中 $c_I(l)$ 为容斥组合系数。该恒等式对有限支撑的无限维多指标同样成立。
]

子周期三角多项式的 Videnskii 加权 Bernstein 不等式给出开区间上的尖锐导数界；向量值 Chebyshev 级数在 Bernstein 椭圆内绝对收敛，快照矩阵的奇异值按 $rho^{-k}$ 指数衰减，Chebyshev–Lobatto 插值误差为 $O(rho^{-r})$。Wilhelmsen 定理保证稠密序列中存在有限 Tchakaloff 集，Carathéodory–Tchakaloff 压缩给出不超过空间维数的正求积表示。

#theorem[Wendland 核的严格正定性][
对任意 $m in bb(N)$，核
$ K(x,y)=(1-norm(x-y))_+^(m+3)((m+3)norm(x-y)+1) $
在 $bb(R)^(2 m+1)$ 上严格正定。
]
#proof[
其径向 Fourier 变换非负、可积且不恒为零，故由 Bochner 定理的严格形式得证。
]

== 逼近论中的渐近递推、重心表示与张量样条

设 $p:bb(N)->bb(R)$。若存在 $r in bb(Z)$ 与常数 $c_j$，使每个 $N >= 0$ 都有
$ p(k) - sum_(j=0)^(N-1) c_j k^(r-j) = O(k^(r-N)) quad (k -> infinity), $
则称 $p$ 具有 $r$ 阶反幂渐近展开。系数由极限唯一确定；这类序列对加法、乘法封闭，首项非零者可形式取倒数，因而构成一个 $bb(R)$-子代数。下标平移 $k -> k+s$ 与 $k -> k-1$ 均保持该性质；若 $f$ 在 $0$ 处光滑或解析，则 $k -> f(k^{-1})$ 的系数由 Taylor 展开给出。例如 $exp(c)(1-1/(k+1))^alpha$ 也具有这种展开。

#definition[Levin–Sidi 递推类][
设 $m >= 1$。若存在具有反幂渐近展开的系数 $p_i$，使序列 $a$ 最终满足
$ a(k+m) = sum_(i=0)^(m-1) p_i(k) a(k+i), $
则称 $a$ 属于 $B^(m)$。若上述系数可取自在无穷远处平移不变的亚纯芽域，即零芽或形如 $k^r f(k^{-1})$ 的芽，其中 $f$ 在 $0$ 处解析且 $f(0) != 0$，则得到收敛类 $B_"conv"^(m)$。
]

这些递推类对阶数单调、最终相等、求和、数乘、乘 $k^alpha$ 以及乘以相邻比值具有反幂展开的非零因子封闭，也可由不超过 $m$ 维的平移不变空间提取递推。常数序列属于 $B^(1)$，有理采样序列属于 $B_"conv"^(1)$。复反幂展开序列的实振荡部分 $k -> op("Re")(exp(i(omega k+phi))A(k))$ 在 $sin omega != 0$ 时属于 $B^(2)$；由此，对所有实阶 $nu$ 与任意步长 $d$，均匀采样的 Bessel 序列 $k -> J_nu(k d)$ 都属于 $B^(2)$。另一方面，存在反例表明 $B^(1)+B^(1)$ 不包含于 $B^(2)$，也不包含于任何更高阶的 $B^(m)$。

#definition[重心有理表示][
设 $s$ 为有限节点集，记其节点数为 $n$，并设 $z_j,w_j,f_j in K$，其中 $z_j$ 互异。定义部分分式重心分子、分母
$ A(x) = sum_(j in s) frac(w_j f_j, x-z_j), quad B(x) = sum_(j in s) frac(w_j, x-z_j). $
其商为 $frac(A(x), B(x))$。清去分母后得到多项式对
$ N_s(x)=sum_(j in s) w_j f_j product_(k in s, k != j)(x-z_k), quad D_s(x)=sum_(j in s) w_j product_(k in s, k != j)(x-z_k). $
多项式商 $frac(N_s(x), D_s(x))$ 在节点处按连续延拓理解。标准重心权取为
$ w_j = (product_(k in s, k != j)(z_j-z_k))^(-1). $
]

#theorem[重心表示与 Froissart 对消][
设 $z$ 在 $s$ 上单射，$p,q$ 的次数均小于 $n$，且 $q(z_j) != 0$。若令 $f_j=frac(p(z_j), q(z_j))$ 并取 $w_j=q(z_j) product_(k != j)(z_j-z_k)^(-1)$，则相应的清分母多项式恰为 $p$ 与 $q$，重心商在节点外等于 $frac(p(x), q(x))$。因此任意分子、分母次数均小于 $n$ 且不在节点消失的约化有理函数都有这种表示。进一步，若 $Z$ 不是节点而 $N_s(Z)=D_s(Z)=0$，则线性因子 $x-Z$ 为二者的公因子，可对消并缩减一个支撑节点。
]

#proof[
在节点 $z_i$ 处，$D_s(z_i)=w_i product_(k != i)(z_i-z_k)=q(z_i)$，而 $N_s(z_i)=w_i f_i product_(k != i)(z_i-z_k)=p(z_i)$。由于 $p,q,N_s,D_s$ 的次数均小于 $n$，它们在 $n$ 个不同节点上相等便推出恒等。若 $Z$ 是节点外的公共零点，则 $x-Z$ 整除 $N_s,D_s$；约化后次数降至 $n-1$ 以下，故可在少一个节点的支撑上表示同一有理函数。
]

当 $w_i != 0$ 时，节点 $z_i$ 是可去奇点，其极限为 $f_i$，且多项式商在 $z_i$ 的导数为
$ -(w_i)^(-1) sum_(j in s, j != i) frac(f_i-f_j, z_i-z_j) w_j. $
节点外的简单极点留数由分子与该点处分母导数之比给出，奇次实系数分母必有实极点。对样本 $(Z_i,F_i)$ 与支撑 $(z_j,f_j)$，Loewner 矩阵 $L_(i j)=(F_i-f_j)/(Z_i-z_j)$ 满足
$ (L w)_i = F_i B(Z_i)-A(Z_i); $
故 $L w=0$ 给出精确插值，$M<N$ 时存在单位长度的精确零权向量，而最小右奇异向量在单位球上极小化线性化残差。合流导数 Loewner 矩阵刻画 Hermite 插值；带边箭头矩阵束的广义特征值恰为清分母分母多项式的根，支撑节点本身不是这类特征值。

在移位等距网格 $phi_k=phi_0+pi k / m$ 上，离散余弦正交性与裂项三角恒等式给出 $pi$ 周期、$pi$ 反周期以及 Henrici 的 $2pi$ 周期重心插值公式；将 $2m$ 个数据拆成 $u_"even"=(f_k+f_(k+m))/2$ 与 $u_"odd"=(f_k-f_(k+m))/2$，即得块镜像中心对称表示。它们在节点精确插值、在全实轴光滑，节点处仅有可去奇点，并可写成显式三角基数函数之和。类似地，物理 Hermite 多项式 $H_(n+1)=2x H_n-H_n'$ 与 Wendland 窗 $w(q)=20 phi_(3,1)(q/2)$ 生成二维各向异性基函数：其支集包含于半径 $2h$ 的闭圆盘，在正比例缩放 $(h,Delta x,Delta y) -> (c h,c Delta x,c Delta y)$ 下不变，且零阶基在原点取值为 $1$。

#proposition[Marsden 恒等式与 B 样条矩][
设 $k$ 为单调结序列。Marsden 恒等式将 $x^r$ 表为活动样条的线性组合，de Boor–Fix 对偶泛函在相应结区间上与 B 样条双正交。Cox–de Boor 样条 $B_(m,p)$ 的 Hermite–Genocchi 矩为
$ integral_(k_m)^(k_(m+p+1)) x^r B_(m,p)(x) dif x = frac(k_(m+p+1)-k_m, p+1) frac(h_r(k_m, dots, k_(m+p+1)), binom(p+1+r, r)), $
其中 $h_r$ 是完全齐次对称多项式；积分恒等式及钳制基的相应公式由此得到。
]

在简单开结序列上，B 样条局部为正、局部线性无关，并可在每个活动结区间重构所有次数不超过 $p$ 的多项式。Boehm 单结插入给出两项展开公式；结区间的二分中点加密产生两尺度系数，这些系数非负、列和为 $1$，且其正性由细基支集包含粗基支集刻画。对偶核具有统一的 $L^1$、$L^2$ 界，并给出从 $L^infinity$ 到系数一致界的控制；de Boor 加权 $L^2$ 下界无需网格比假设，并对钳制一致样条推出两侧 Riesz 稳定。加权 Gram 矩阵在任意测度下半正定，在有界密度权重下其特征值具有一致上下界。

#proposition[张量 Bézier 投影][
张量积 B 样条在半开盒上构成单位分解，在每个网格单元上局部线性无关并可重构坐标多项式。每个单元上的逆 Bézier 提取矩阵可逆，局部 $L^2$ Gram 矩阵正定；以体积平均权重拼接局部 $L^2$ 投影即得全局 Bézier 投影，它精确重构任意全局张量样条，并具有局部 $L^2$ 收缩与系数稳定性。
]

== Bernstein–Bézier 表示、细分与样条逼近

#definition[Bézier 曲线与极形式][
设 $d in bb(N)$，$d$ 次 Bernstein 基多项式为
$ B_i^d(t) = binom(d, i) t^i (1 - t)^(d-i), quad i = 0, ..., d. $
对实向量空间 $E$ 中的控制点列 $c = (c_0, ..., c_d)$，其 Bézier 曲线为
$ cal(P)_c(t) = sum_(i=0)^d B_i^d(t) c_i. $
曲线 $cal(P)_c$ 的极形式是唯一对称、对每个变量仿射且满足 $cal(B)_c(t, ..., t) = cal(P)_c(t)$ 的映射 $cal(B)_c : bb(R)^d -> E$，其显式为
$ cal(B)_c(u) = sum_(S subset.eq lr(\{1, ..., d\})) lr((product_(k in S) u_k product_(k in.not S) (1 - u_k))) c_(abs(S)). $
]

#theorem[单变量细分与求导][
Bernstein 基在 $[0,1]$ 上非负且和为 $1$，并在 $(0,1)$ 上线性无关，因此 $cal(P)_c(0) = c_0$、$cal(P)_c(1) = c_d$。极形式在变量置换下不变，各坐标仿射；当 $u in [0,1]^d$ 时有凸包界
$ cal(B)_c(u) in "conv" lr(\{c_0, ..., c_d\}). $
de Casteljau 递归的结果与极形式一致。对区间 $[a,b]$，取细分控制点 $tilde c_p = cal(B)_c(a, ..., a, b, ..., b)$，其中前 $d-p$ 个变量为 $a$、后 $p$ 个为 $b$，则成立重参数化恒等式
$ cal(P)_(tilde c)(s) = cal(P)_c((1 - s) a + s b). $
导数由前向差分控制点给出：
$ frac(upright("d"), upright("d") t) cal(P)_c(t) = sum_(i=0)^(d-1) B_i^(d-1)(t) d (c_(i+1) - c_i). $
]

对控制网 $C = (C_(r s))$ 定义张量积曲面
$ cal(S)_C(xi, eta) = sum_(r, s) B_r^m(xi) B_s^n(eta) C_(r s), $
对控制网 $P = (P_(i j k))$ 定义张量积体
$ cal(V)_P(u, v, w) = sum_(i, j, k) B_i^(d_1)(u) B_j^(d_2)(v) B_k^(d_3)(w) P_(i j k). $
极形式沿各坐标嵌套，箱形细分控制网由极形式在端点处取值给出。

#theorem[张量积细分、唯一性与收敛][
嵌套极形式满足对角恒等式，且张量积曲面或体的系数在相应开区域 $(0,1)^2$ 或 $(0,1)^3$ 上唯一。仿射箱限制保持重参数化。它们连续，二变量情形实为解析；偏导数由差分控制网给出，乘积由二项卷积闭合。各层二进细分控制网一致收敛到原曲面。对标量二变量曲面，在 $[0,1]^2$ 上的严格正性等价于某一层的全部二进控制网系数严格正。三变量细分控制网具有 $O(h^2)$ 误差，并在原函数严格正时于足够细的均匀细分上给出正的子控制网。
]

给定四个控制点 $Q_0, ..., Q_3$ 与张力 $tau$，满足端点插值 $cal(R)(0) = Q_1$、$cal(R)(1) = Q_2$ 及端点切向
$ cal(R)'(0) = frac(tau, 2) (Q_2 - Q_0), quad cal(R)'(1) = frac(tau, 2) (Q_3 - Q_1) $
的唯一三次多项式段称为张力为 $tau$ 的 Catmull–Rom 段。

#theorem[Catmull–Rom 样条与 Bézier 转换][
当 $tau = 0$ 时，该段退化为光滑化弦段 $Q_1 + (3 t^2 - 2 t^3)(Q_2 - Q_1)$，且位于 $Q_1$ 与 $Q_2$ 之间。相邻段在五个连续控制点上位置与切向一致，故整条链为 $C^1$ 连续。当张力非零时，Catmull–Rom 控制点组与三次 Bézier 控制点组由可逆线性映射相互转换，故每段都是三次 Bézier 曲线；当 $Q_2 != Q_0$ 时，离去切向范数随 $tau >= 0$ 严格增大。
]

设 $p in bb(N)$，中心整节点为 $k - (p-1)/2$，以 Cox–de Boor 递推定义 $p$ 次中心基数 B 样条 $M_(p+1)$。其 Speleers 拟插值采用对称整数节点 $-floor(p/2), ..., floor(p/2)$ 与由中心 de Boor–Fix 泛函给出的对称权。

#theorem[基数 B 样条与 Speleers 拟插值][
$M_(p+1)$ 平移不变，满足单位分解、反射对称、支撑内严格正以及单位盒核卷积递推。当 $p >= 1$ 时，$M_(p+1)$ 连续，且 $M_(p+2)$ 可微。Speleers 拟插值精确再现次数不超过 $p$ 的多项式；胞平均与 Speleers 系数相容，并保持相应次数。
]

在连续 $L^2([0,1])$ 空间中，取 Bernstein 基的 Gram 矩阵 $G_M$ 与矩向量 $mu_M(f)$，并令最小二乘系数向量为 $c_M(f) = G_M^(-1) mu_M(f)$。将投影作用于基函数即得积分与微分运算矩阵。

#theorem[Bernstein 最小二乘投影与运算矩阵][
Gram 矩阵元素具有闭式
$ G_M(i, j) = frac(binom(M, i) binom(M, j), (2M + 1) binom(2M, i + j)), $
它对称正定；$c_M(f)$ 是 $L^2([0,1])$ 范数极小解，并精确恢复次数不超过 $M$ 的多项式。对左 Riemann–Liouville 积分与 Caputo 导数所得运算矩阵 $P_M^(alpha)$、$D_M^(beta)$，其转置乘以多项式系数向量，等于相应积分或导数在 Bernstein 基下的投影系数；整数阶时求导精确，正阶时消去常数。三维时空展开的系数唯一，两个方向的运算矩阵满足 Kronecker 乘积并彼此交换。
]

== 三次样条与切比雪夫逼近

#definition[三次 Hermite 插值][
设 $x_0 < x_1 < dots < x_N$，给定节点值 $y_i$ 与斜率 $m_i$。在 $[x_i, x_(i+1)]$ 上，三次多项式 $H_i$ 由
$ H_i(x_i)=y_i, quad H_i(x_(i+1))=y_(i+1), quad H_i'(x_i)=m_i, quad H_i'(x_(i+1))=m_(i+1) $
唯一确定。采用仿射坐标 $t=(x-x_i)/(x_(i+1)-x_i)$，它可写成参考基
$ H_0(t)=(1-t)^2(1+2t), quad H_1(t)=t^2(3-2t), quad K_0(t)=t(1-t)^2, quad K_1(t)=t^2(t-1) $
的组合。逐段拼接所得函数 $S$ 满足 $S(x_i)=y_i$ 与 $S'(x_i)=m_i$，称为分段三次 Hermite 样条；它全局 $C^1$，并在每条小区间上次数不超过 $3$。
]

#theorem[夹持三次样条][
设节点严格递增并给定边界斜率 $d_0,d_N$。若要求拼接出的分段三次样条全局 $C^2$，则内节点斜率满足一个严格对角占优的三对角线性方程；其系数非负且相邻和为一，故矩阵可逆，解唯一。所得夹持三次样条 $S$ 满足 $S(x_i)=y_i$、$S'(x_0)=d_0$、$S'(x_N)=d_N$，并在 $bb(R)$ 上 $C^2$。三对角逆具有相邻行几何衰减，因而边界斜率扰动按节点距离指数衰减。若 $f in C^4$ 且 $abs(f^((4))) <= M_4$，令 $h="max"_i h_i$，则
$ norm(S-f)_infinity <= (5 / 384) M_4 h^4, quad abs(f'(x_i)-S'(x_i)) <= M_4 / 24 h^3 . $
单区间 Hermite 插值的最佳常数为 $1/384$。非均匀网格上的 Birkhoff--de Boor 估计还以网格比 $M$ 及因子 $3M(1+M)^2$ 控制高阶导数误差；自然边界条件有相应的 $O(h^4)$ 界。
]

#proof[
$C^2$ 条件在每个内节点给出一个线性方程；非负权重之和为一使该三对角矩阵严格对角占优，故可逆，从而内节点斜率唯一。单区间误差由四次 Hermite 余项得到，拼接后取各区间上的最大常数即得 $5/384$ 的整体界；节点导数误差则由三对角方程与右端余项的稳定性估计得到。
]

转而考虑 $[-1,1]$ 上的谱逼近。记 $T_k$ 与 $U_m$ 分别为第一、第二类切比雪夫多项式。对连续函数 $f$ 定义余弦系数与 $n$ 点离散系数
$ c_k(f)=frac(2, pi) integral_0^pi f(cos theta) cos(k theta) dif theta, quad c_(k,n)(f)=frac(2,n) sum_(l=0)^(n-1) f(t_l) T_k(t_l), $
其中 $t_l=cos((2l+1)pi/(2n))$ 是第一类零点。截断和记为 $C_d[f](x)=c_0/2+sum_(k=1)^d c_k T_k(x)$。对一般区间 $[a,b]$，通过仿射映射 $G(y)=a+(b-a)(y+1)/2$ 作变量替换，所有系数与节点随之搬运。

#theorem[离散正交与 Fox–Parker 混叠][
在第一类零点上，切比雪夫多项式满足离散正交性；更一般地，高斯--切比雪夫节点和满足全频恒等式：当 $2n divides r$ 时 $sum_(l=0)^(n-1) T_r(t_l)=(-1)^(r/(2n)) n$，否则为零。若 $f$ 在 $[-1,1]$ 连续且 $sum_k abs(c_k(f))<infinity$，则对 $1 <= n$ 与 $d < 2n$ 有混叠展开
$ c_(d,n)(f)-c_d(f)=sum_(j=0)^infinity (-1)^(j+1)(c_(2(j+1)n-d)(f)+c_(2(j+1)n+d)(f)) . $
该展开将 $L^infinity$、$L^1$ 与 Padé--切比雪夫截断误差化为单侧系数尾和。若 $f$ 的 $k$ 阶导数绝对连续且切比雪夫 $T$ 半范数 $V_k$ 有限，则系数按步长为 $2$ 的算术级数乘积分母衰减，从而得到 Trefethen--Majidian 型的一致与 $L^1$ 误差界。
]

#theorem[切比雪夫插值的 Lebesgue 常数][
对切比雪夫--洛巴托节点 $x_j=cos(j pi/n)$ 的 Lagrange 插值，Lebesgue 常数 $Lambda_n^("CC")$ 满足
$ frac(1,2pi) log(floor(n/2)+1) <= Lambda_n^("CC") <= 2pi+6+3log n . $
对由 $n+1$ 个第一类零点构成的节点组，Rivlin 界为
$ frac(2,pi) log(n+1) <= Lambda_n^("Cheb") <= frac(2,pi) log(n+1)+1, $
且其 Lebesgue 函数在端点 $x=1$ 达到最大值。两组插值算子范数均随 $n$ 无界增长；由一致有界性原理，存在连续函数使其插值不收敛。离散正交性同时保证从一致范数到节点平方和范数的稳定估计。
]

#theorem[平均算子的谱下界][
设 $K_rho$ 为切比雪夫平均算子，它在 $U_m$ 上为特征函数，特征值为
$ lambda_m(rho)=frac("sinc"((m+1)rho), "sinc" rho) . $
对 $0 < lambda < 1$ 与 $rho=lambda pi/r$，平均算子的逆在次数不超过 $r-1$ 的多项式空间上一致有界。由此，任何在该空间上重现 $K_rho$ 的有界线性算子 $L$ 都满足
$ norm(L) >= A log r - B, $
其中 $A,B>0$ 不依赖 $r$。若额外要求 $L$ 为到该多项式空间上的投影，同样有对数下界。
]

#theorem[Jackson 与有界变差速率][
若 $f in C^m([-1,1])$ 且其 $m$ 阶导数满足 $alpha$--Hölder 条件，常数记为 $kappa$，则最佳逼近满足
$ E_n(f) <= C frac(kappa, n^(m+alpha)), $
从而 Clenshaw--Curtis 插值误差为 $O(kappa(1+log n)/n^(m+alpha))$。若 $f^((m-1))$ 的变差为 $V$，则 Trefethen 型界给出无对数的一致误差
$ norm(L_n^("CC") f - f)_infinity <= C frac(V, n^m) . $
这两类估计与前述 Lebesgue 对数增长相容：光滑性越好，尾部衰减越快。
]

== 极小极大逼近、泛函连接与高斯求积

设 $I=[a,b]$（$a<b$），$C(I)$ 为 $I$ 上连续实函数全体，$cal(P)_n$ 为次数不超过 $n$ 的实多项式空间。

#definition[加权最佳一致逼近与等振荡][
对连续权 $w in C(I)$ 与 $f in C(I)$，定义加权最佳一致逼近误差
$ E_n(w; f) = op("inf")_(p in cal(P)_n) norm(w(f-p))_infinity . $
若存在 $I$ 中严格递增的节点 $x_0 < dots < x_(n+1)$ 及 $sigma in lr(\{ -1, 1 \})$，使 $w(f-p)$ 在这些点依次变号，且存在公共幅值 $E >= 0$ 满足
$ w(x_k)(f(x_k)-p(x_k)) = sigma (-1)^k E quad (0 <= k <= n+1), $
则称 $p$ 在 $I$ 上关于 $w$ 等振荡。
]

#theorem[加权交错定理][
设 $w$ 连续且处处严格为正。则 $p in cal(P)_n$ 是 $f$ 的加权最佳一致逼近元，当且仅当 $p$ 关于 $w$ 等振荡；此时等振荡幅值等于 $E_n(w;f)$。这样的最佳逼近元存在且唯一。
]

#proof[
关键想法是非零 $n$ 次多项式至多有 $n$ 个零点。若 $p$ 等振荡而另有 $r$ 使加权误差严格更小，则 $w(r-p)$ 在 $n+2$ 个交错节点上与 $w(f-p)$ 同号，迫使 $r-p$ 在相邻节点之间至少产生 $n+1$ 个零点，矛盾；这同时给出最优性与唯一性。反之，若最优元不等振荡，可在各最大残差处作次数不超过 $n$ 的多项式扰动，使这些残差同时严格下降，矛盾。存在性则由 $cal(P)_n$ 的有限维紧性得到。
]

更一般地，若 $w(f-p)$ 在 $n+2$ 个严格递增节点上交错且带符号幅值不小于 $mu$，则 $mu <= E_n(w;f)$，这就是 de la Vallée Poussin 下界。无权情形的 Remez 方法据此在 $n+2$ 个参考节点上解唯一系统 $f(t_k)-p_R(t_k)=(-1)^k eta_R$：恒有 $|eta_R| <= E_n(f)$，且用残差绝对值更大的点替换任一参考节点会使 $|eta_R|$ 严格上升。取 $w=1/f$（$f$ 严格正）得到相对误差极小极大问题；其零次最佳误差为 $(f_1-f_0)/(f_0+f_1)$，其中 $f_0,f_1$ 是 $f$ 的最小值与最大值，而任意次数的相对误差均严格小于 $1$。无权情形还表明，首一多项式中 $2^(1-n)T_n$ 在 $[-1,1]$ 上唯一地最小化一致范数，最小值为 $2^(1-n)$。

下面转向带线性约束的函数构造。设 $A$ 为集合，$F$ 为交换环，$V$ 为 $F$-模；给定线性约束 $C_i(u)=kappa_i$。自由函数 $g$ 一般不被约束，故以残差修正之。

#definition[泛函连接的约束表达][
设 $C_i^F:(A→F)→F$ 为标量约束线性泛函，支撑函数 $s_j:A→F$ 给出矩阵
$ S_(i j)=C_i^F(s_j). $
取满足 $S alpha=I$ 的矩阵 $alpha$，令
$ rho_i=kappa_i-C_i(g), quad phi_i(x)=sum_j s_j(x) alpha_(j i). $
则 $g$ 的泛函连接约束表达为 $u(x)=g(x)+sum_i phi_i(x) rho_i$。若 $S$ 可逆，直接取 $alpha=S^(-1)$。
]

#theorem[泛函连接基本性质][
设约束泛函满足标量相容性：将 $v$ 逐点乘以标量函数 $f$ 时 $C_l(f v)=C_l^F(f) v$，且 $S alpha=I$。则上述 $u$ 满足全部约束 $C_l(u)=kappa_l$。该构造幂等，其像恰为仿射子空间 $lr(\{ u | forall l, C_l(u)=kappa_l \})$；与约束族相容的线性映射可逐点交换此构造。特别地，当 $g$ 已满足全部约束时 $u=g$。
]

这一构造可沿有限乘积区域的坐标递归进行：对每个坐标 $k$，先把一元约束算子拉伸为固定其余坐标的切片算子，再依次套用上述修正。若各坐标满足标量相容性、支撑矩阵可逆、不同坐标算子成对交换且边界数据相容，则所得多元表达同时满足所有坐标约束，并保持幂等性与相同的像刻画。有限支撑点值约束自动满足标量相容性与坐标间交换性；奇异支撑矩阵、角点数据冲突或非交换算子的例子说明这些条件不可任意删去。

最后考虑 $I$ 上有限正 Borel 测度 $mu$ 的三项正交多项式系：$p_0,p_1,dots$ 满足 $integral p_i p_j dif mu=delta_(i j)$，并有实系数 $alpha_k,beta_k$，使对 $k>=1$ 有
$ x p_k(x)=beta_(k+1)p_(k+1)(x)+alpha_k p_k(x)+beta_k p_(k-1)(x), quad beta_0=0. $
其 $n$ 阶 Jacobi 矩阵 $J_n$ 是以 $alpha_0,dots,alpha_(n-1)$ 为对角元、$beta_1,dots,beta_(n-1)$ 为次对角元的对称三对角矩阵；记 $Phi_n(x)=(p_0(x),dots,p_(n-1)(x))^T$。

#theorem[Golub–Welsch 与高斯求积][
对 $n>=1$，$J_n$ 的实特征值恰为 $p_n$ 的根，这些根互异并全部落在 $(a,b)$ 内；按严格递增次序记为 $x_0<dots<x_(n-1)$，则 $Phi_n(x_j)$ 是对应特征向量。定义
$ w_j = (sum_(k=0)^(n-1) p_k(x_j)^2)^(-1). $
则 $w_j>0$，$sum_(j=0)^(n-1) w_j=mu(I)$，且
$ integral_I q(x) dif mu(x)=sum_(j=0)^(n-1) w_j q(x_j) $
对所有次数不超过 $2n-1$ 的多项式 $q$ 成立；对任意 $n$ 个节点与权，总存在次数至多 $2n$ 的多项式使该等式不成立。对任意 $f in C(I)$，上述求积的误差不超过 $2 mu(I)$ 乘以 $f$ 的次数不超过 $2n-1$ 的最佳一致逼近误差。
]

其核心是三项递推的矩阵形式：若 $p_n(x)=0$，则 $J_n Phi_n(x)=x Phi_n(x)$ 且 $Phi_n(x) != 0$；正交性又保证 $p_n$ 与所有次数小于 $n$ 的多项式正交，由零点计数得到 $n$ 个位于 $(a,b)$ 的互异节点。Golub–Welsch 的特征向量公式与 Christoffel–Darboux 关系给出权公式，再由正交性推出 $2n-1$ 次精确性；次数 $2n$ 的障碍则来自 $p_n^2$ 型的非零积分与其在全部节点处消失之间的矛盾。

== 自然三次样条、多点 Padé 逼近与解析多椭圆衰减

设 $a<b$，$n in bb(N)$，取 $n+2$ 个等距节点 $theta_r=a+r h$，其中 $h=(b-a)/(n+1)$，$r=0,1,...,n+1$。对节点数据 $y=(y_0,...,y_(n+1))$，自然矩 $M$ 由 $M_0=M_(n+1)=0$ 及
$ M_i+4M_(i+1)+M_(i+2)=frac(6,h^2)(y_i-2y_(i+1)+y_(i+2)), quad 0<=i<n $
确定。系数矩阵主对角为 $4$、次对角为 $1$，且 $2 sum_i v_i^2 <= sum_i v_i (A v)_i$，故可逆。用这些矩在每个 $[theta_r,theta_(r+1)]$ 上确定三次多项式，并在两端作仿射延拓，即得自然三次样条 $cal(S) y$。

#theorem[自然三次样条的性质][
当 $a<b$ 时，$cal(S) y$ 在节点处插值 $y$，在整个 $bb(R)$ 上为 $C^2$，并精确复现所有仿射函数。作为从节点数据到连续函数空间的线性算子，它在 $[a,b]$ 上具有统一范数界，与 Bochner 积分可交换；当各坐标属于 $L^2(Omega,P)$ 时，其一阶导数的上确界也有统一的 $L^2$ 估计。
]
#proof[
关键是矩方程的可逆性及相邻三次片的拼接。强制不等式给出矩的唯一性；在节点处，矩方程使左右一阶导数相等，左右二阶导数分别等于相邻矩，而自然边界条件与外部仿射延拓衔接，故得到全局 $C^2$ 正则性。线性性直接来自矩方程和分段公式；有限维空间上线性映射的连续性给出统一范数界，Bochner 积分的线性与连续性给出积分交换及导数上确界的 $L^2$ 估计。
]

设 $K$ 为域，$R$ 为 $K$ 上约分有理函数。称 $R$ 在 $z$ 有极点若其首一化分母在 $z$ 为零；称 $R$ 具有精确次数 $[n_1/n_2]$ 若分子、分母次数分别为 $n_1,n_2$。用倒数多项式可将 $R$ 展开为 $X^(-1)$ 的形式幂级数。给定互异节点 $z_j$、值 $a_j$ 及无穷远系数 $xi_1,...,xi_(n_infinity)$，有如下定义。

#definition[多点 Padé 逼近][
给定 $M in bb(N)$，称严格真有理函数 $R$ 为相应数据的多点 Padé 逼近，若分母次数不超过 $M$，在每个 $z_j$ 无极点且取值等于 $a_j$，并且其无穷远展开的前 $n_infinity$ 个负幂系数等于给定的 $xi$。
]
#theorem[唯一性与对称性][
若有限节点两两不同且 $p+n_infinity=2M$，则上述逼近至多一个；当存在时，它在同时保持节点值配对并固定 $xi$ 的域自同构下不变。阈值 $2M$ 不可降低：当 $p+n_infinity=2M-1$ 时可以出现两个不同的逼近。
]
在构造上，有限点 Thiele 变换 $R mapsto a/(1+(X-z)R)$ 及其逆变换逐点消去节点，偶数阶 Stieltjes C-分数则把无穷远系数组织为 Euler–Wallis 连续分式。

对余切函数，记 $P_m,Q_m in bb(R)[X]$ 为 $z op("cot") z$（以 $w=z^2$ 为变量）的 Lambert 连分式第 $m$ 个分子与分母多项式；$P_m/Q_m$ 给出相应的 Padé 逼近。

#theorem[余切 Padé 逼近与 Mittag-Leffler 展开][
这些多项式满足 Wronskian 恒等式 $P_(m+1) Q_m - P_m Q_(m+1)=-X^(m+1)$，故互素。Hermite 积分余项为
$ P_m(z^2) sin z - Q_m(z^2) z cos z = frac(z^(2m+3), 2^(m+1)(m+1)!) integral_0^1 (1-u^2)^(m+1) cos(z u) dif u. $
对 $m>=2$，$Q_m$ 有 $floor(m/2)$ 个正单根，且相邻 $Q_m$ 的根交错；对角分母 $Q_(2N)$ 的全部根为正单根，其留数均为正，从而 $P_(2N)/Q_(2N)$ 有实与复两种部分分式分解。固定 $i$ 时，第 $i$ 个正根趋于 $((i+1)pi)^2$；在避开 Mittag-Leffler 极点的紧集上，$P_(2N)(z^2)/Q_(2N)(z^2)$ 一致趋于 $z op("cot") z$，而 $P_(2N)(-y^2)/Q_(2N)(-y^2)$ 趋于 $y op("coth") y$。正则化函数 $psi_"cot"(z)=z op("cot") z$（原点取 $1$）在 $z in.not pi(bb(Z) without \{0\})$ 时满足
$ psi_"cot"(z)=1+2 sum_(n=0)^infinity frac(z^2, z^2-((n+1)pi)^2), $
且部分和在紧集上一致收敛；平移与旋转给出正切、双曲余切和双曲正切的类似展开。
]
Hermite 余项由对 $(1-u^2)^(m+1)$ 反复分部积分得到；根的交错则由相邻分母在 $Q_m$ 的根处符号交替推出。

对 $rho>1$，以 $plus.minus 1$ 为焦点的 Bernstein 椭圆记为 $cal(E)_rho$。其逐坐标积 $cal(E)_rho^d$ 经仿射变换送到盒 $product_i [a_i,b_i]$，称为张量积 Bernstein 多椭圆。

#theorem[多椭圆解析逼近与有效维数][
若 $F$ 在盒多椭圆上全纯且模不超过 $M$，则张量积 Chebyshev 截断在盒上一致收敛，并给出 $rho^(-n)$ 型几何误差界。若积分核在第一变量上可全纯延拓到该多椭圆，且关于另一变量一致有界，则相应 Hilbert–Schmidt 算子的奇异值满足
$ sigma_j(T) <= C exp(-c (j+1)^(1/d)), quad j=0,1,... , $
因而 $T$ 为迹类；当 $T$ 为正算子时，岭有效维数由 $ell^(-1)$ 的多重对数统一控制。若没有这种指数衰减，结论不再成立：取 $tau_j=(j+1)^(-1)$ 时，级数 $sum_j frac(tau_j, tau_j+ell)$ 对每个 $ell>0$ 发散。
]
该估计由 Chebyshev 系数的围道积分界按整数层分组得到，正核情形则通过算子谱分解转化为迹与岭有效维数估计。

== 球面求积、Sinc 逼近与样条细分

设 $S^2 subset bb(R)^3$ 为单位球面，$Q=(x_k,w_k)_(k in K)$ 为有限节点求积规则。

#definition[球面求积与超插值][
定义离散内积 $[u,v]_Q = sum_k w_k u(x_k)v(x_k)$。若所有 $w_k>0$，称 $Q$ 为正。称 $Q$ 对测度 $mu$ 在子空间 $V$ 上精确，若对所有 $u,v in V$，交叉乘积 $u v$ 可积且 $[u,v]_Q = integral u v dif mu$。若 $Y=(Y_i)$ 关于该内积标准正交，定义 Sloan 超插值算子 $H_Q f = sum_i [f,Y_i]_Q Y_i$。
]

#theorem[球面超插值][
设 $Q$ 对有限测度 $mu$ 在 $V$ 上精确，且 $Y_i in V$。若 $Y$ 关于 $L^2(mu)$ 标准正交，则它关于 $Q$ 标准正交，$H_Q$ 在 $op("span") Y$ 上为幂等投影，并在权非负时满足离散 Bessel 不等式 $[H_Q f,H_Q f]_Q <= [f,f]_Q$。此外，当 $Y$ 张成 $V$ 且 $1 in V$ 时，Sloan 的 $L^2(mu)$ 误差界成立。
]

#proof[
由求积精确性，离散内积与 $L^2(mu)$ 内积在 $V$ 上一致，故标准正交性自动转移。对任意 $f$，令 $c_i=[f,Y_i]_Q$，则 $H_Q f=sum_i c_i Y_i$，从而 $[H_Q f,H_Q f]_Q=sum_i c_i^2<=[f,f]_Q$，这同时给出幂等性与离散 Bessel 不等式。误差界则由把 $f$ 分解为 $V$ 中分量与正交余项直接得到。
]

八面体对称的六节点轴向 Lebedev 规则取节点 $plus.minus e_1, plus.minus e_2, plus.minus e_3$，权均为 $2 pi / 3$。它为正、八面体不变，且对所有总次数不超过 $3$ 的多项式精确；但四次不精确，例如 $z^4$ 的球面积分为 $4 pi / 5$，而求积值为 $4 pi / 3$。

对 $a<b$，单指数与双指数变换分别将实轴拉回到 $(a,b)$：
$ psi_"SE"(x)=frac(b-a,2)op("tanh")(frac(x,2))+frac(a+b,2) . $
$ psi_"DE"(x)=frac(b-a,2)op("tanh")(frac(pi,2)op("sinh") x)+frac(a+b,2) . $
它们具有复解析延拓，且双指数变换在端点给出双指数聚集；其像域在水平条带内具有端点扇形或双曲线刻画，并满足端点条带衰减与分段包含性质。单指数像域对右端点星形；双指数像域虽非全局星形，仍包含端点去心圆盘并满足竖中线分段包含。取 Sinc 基
$ S(j,h)(x)=op("sinc")(frac(pi(x-j h),h)) $
与不定积分基
$ J(j,h)(x)=h(1/2+frac(op("Si")(frac(pi(x-j h),h)),pi)) . $
在端点用仿射权 $omega_a(t)=frac(b-t,b-a)$、$omega_b(t)=frac(t-a,b-a)$ 修正，可得广义 Sinc 投影 $P_(N,h)$。

#theorem[Sinc 逼近][
$S(j,h)$ 在节点 $i h$ 处为 Kronecker 符号，$J$ 的导数为 $S$，且 $abs(J(j,h)(x))<=11h/10$；$P_(N,h)$ 插值节点、幂等且紧，并满足与区间和变换无关的对数算子范数界。若 $g$ 在水平条带 $abs(upright("Im") z)<d$ 内解析并在无穷远具双指数衰减，则 Sinc 插值、梯形求积及不定积分的无限与截断误差在闭子条带上由 $d$ 和 $h$ 指数控制，令 $y$ 趋于 $d$ 得开条带估计。
]

#definition[基数样条与细分算子][
令 $N_0$ 为 $[0,1)$ 的示性函数，并递推定义 $N_(d+1)(t)=integral_(t-1)^t N_d(s) dif s$。对夹紧节点向量 $Xi$，记 $B_i^Xi$ 为相应 $B$ 样条基，$cal(S)(Xi)$ 为它们张成的样条空间。对有限支撑掩模 $a:bb(Z)->bb(R)$，定义二分细分算子 $(S_a f)_i = sum_(j in bb(Z)) a_(i-2j) f_j$。
]

#theorem[样条刻画与细分收敛][
每个 $N_d$ 非负、具有单位积分，并满足二尺度细化方程与整数平移的单位分解；当 $d>=1$ 时还再现一次多项式。在夹紧网格上，Curry--Schoenberg 刻画表明 $cal(S)(Xi)$ 恰为具有节点重数所规定连续性的分段 $p$ 次多项式空间，其维数等于基函数个数。Mørken 乘积重数保证 $B$ 样条乘积仍位于乘积节点向量所定的样条空间中，并给出目标夹紧网格上的精确乘积积分。对有限支撑掩模 $a$，若细分方案一致收敛到非零连续极限 $phi$，则 $a$ 的奇偶系数和均为 $1$，掩模符号在 $1$ 与 $-1$ 处分别取值 $2$ 与 $0$，且存在唯一差商掩模 $b$ 使对应符号分解为 $(1+z)$ 与 $b$ 的符号之积；极限满足 $phi(t)=sum_l a_l phi(2t-l)$。基数 $B$ 样条掩模在 $d>=1$ 时收敛到 $N_d$，而 $d=0$ 时不存在连续基本极限函数。
]

== 虚轴酉有理逼近与截断分层 B 样条

=== 虚轴酉有理逼近

对复多项式 $P(z)=sum_k a_k z^k$，定义其伴随多项式 $P^*(z)=overline(P(-overline(z)))$。设 $r=P/Q$ 为既约有理函数，其中 $P,Q in bb(C)[z]$。若 $|r(i x)|=1$ 对所有 $x in bb(R)$ 成立，则称 $r$ 在虚轴上酉；等价地，$P P^*=Q Q^*$。

#definition[虚轴酉有理函数][
记 $cal(U)_n$ 为全体次数不超过 $(n,n)$ 的虚轴酉有理函数，即既约分子、分母次数均不超过 $n$ 且 $|r(i x)|=1$ 的 $r$。若 $r$ 可写成分母分子次数均不超过 $n-k$ 的有理函数且 $k>0$，则称它退化；否则称为非退化。对称性条件指 $r(-z)r(z)=1$。
]

任意两个次数不超过 $(n,n)$ 的有理函数若在虚轴上 $2n+1$ 个非极点处相等，则必相同；因而在这些点插值 $e^(i omega x)$ 的有理函数自动属于 $cal(U)_n$。有限虚轴 Blaschke 因子 $(z+a-i c)\/ slash (a+i c-z)$ 的乘积给出 $cal(U)_n$ 中的元素。另一方面，任一虚轴酉有理函数具有 Cayley 实多项式表示 $r(z)=e^(i theta)P(z)/P^*(z)$，且次数受限 Bézout 方程 $A V-B U=Q$ 保证其 Cayley 参数附近存在保持次数的扰动。

令
$ Delta_omega(r)=sup_(x in [-1,1]) abs(r(i x)-e^(i omega x)). $
再令 $phi_r(t)=op("Re")(-i (dif r(i t))\/ slash (dif t)\/ slash r(i t))$，并定义规范相位
$ g_r(x)=op("arg") r(0)+integral_0^x phi_r(t) dif t . $

#theorem[酉有理逼近的基本定理][
若 $0 <= omega < (n+1)pi$，则存在 $r in cal(U)_n$ 使 $Delta_omega(r)<2$。当 $Delta_omega(r)<2$ 时，$g_r$ 是唯一满足
$ r(i x)=e^(i g(x)), quad abs(g(x)-omega x)<pi $
的连续函数，并且
$ g_r(x)-omega x=op("arg")(r(i x)e^(-i omega x)), quad abs(r(i x)-e^(i omega x))=2 sin(abs(g_r(x)-omega x)\/ slash 2) . $
令 $E_n(omega)=inf_(r in cal(U)_n) Delta_omega(r)$。对任意实数 $omega$，此下确界可达到；当 $omega != 0$ 时它严格为正，并对 $omega>=0$ 单调不减。若 $0<omega<(n+1)pi$，极小元唯一、非退化且对称，其特征是相位误差 $g_r(x)-omega x$ 在 $[-1,1]$ 中至少 $2n+2$ 个递次点上取等幅交替值。
]

#proof[
关键在紧性与等振荡变分。将分子分母归一化后，在虚轴单位圆上的紧区间内避开极点并取系数有界的子列，即得 $cal(U)_n$ 中的收敛子列，故 $E_n$ 可达到；若误差为零，则有理函数在区间上等于指数函数，除 $omega=0$ 外与指数的超越性矛盾。若极小元缺乏 $2n+2$ 个等幅交替的相位点，沿 Bézout 方程给出的保次数 Cayley 扰动方向作无穷小调整，可使最大相位误差下降；反过来，交替点使任意竞争者的相位误差不可能处处更小，再由正弦半角公式得到唯一性。将 $x$ 换成 $-x$ 仍得极小元，故对称性成立。
]

=== 截断分层 B 样条

设 $p$ 为次数向量，由简单开结点向量 $k_0$ 出发逐层作二进中点细分，得到 $k_0,k_1,dots,k_L$。第 $ell$ 层张量积 B 样条记为 $B_(ell,j)$，其闭支撑为
$ product_(i=1)^m [k_(ell,i)(j_i), k_(ell,i)(j_i+p_i+1)] . $
取嵌套闭子域 $Omega_0 supset.eq Omega_1 supset.eq dots supset.eq Omega_L$。

#definition[截断分层 B 样条][
当 $ell<L$ 时选取满足支撑含于 $Omega_ell$ 而不含于 $Omega_(ell+1)$ 的 $B_(ell,j)$；在最细层 $L$ 则选取支撑含于 $Omega_L$ 者。将粗层样条按细一层 B 样条基展开，删去支撑完全落入细化子域的那些系数，并逐层重复至第 $L$ 层，所得函数记为 $T_(L,(ell,j))$，称为截断分层 B 样条。
]

#theorem[分层基的全局性质][
若各 $Omega_ell$ 均为闭集且相互嵌套，并覆盖底层的闭张量积盒，则选出的 $T_(L,(ell,j))$ 在开张量积盒上线性无关，在相应的半开盒上构成单位分解；每个函数非负，支撑含于其粗层种子的闭支撑内，且积分严格为正。最细层 $L$ 的截断样条就是普通张量积 B 样条；一般层上它不超过未截断的种子样条，并在 $Omega_(ell+1)$ 外与之恒等。
]

#theorem[保质量拟插值][
记 $B$ 为开张量积盒，并对每个选中的指标定义
$ a_(ell,j)(g)=(integral_B T_(L,(ell,j))(x)g(x) dif x)\/ slash (integral_B T_(L,(ell,j))(x) dif x), quad Q g(x)=sum_(ell,j) a_(ell,j)(g)T_(L,(ell,j))(x) . $
则 $Q$ 精确重构常数，且对开盒上任意可积函数 $g$ 保持总质量：
$ integral_B Q g(x) dif x = integral_B g(x) dif x . $
]

截断不可省略，嵌套也不可省略。在 $[0,1]$ 上取 $p=1$、$m_0=5$、$Omega_1=[0,1\/ slash 2]$ 的二层线性例子，不截断时 $x_0=1\/ slash 4$ 处各支之和为 $3\/ slash 2$；若改取 $Omega_0=[0,1\/ slash 2]$、$Omega_1=[1\/ slash 2,1]$，则该点之和至多为 $1\/ slash 2$，两者都破坏单位分解。

== 边界积分算子、格林恒等式与自适应边界元

#definition[边界层核与位势][
对 $Omega subset bb(R)^d$（$d=2,3$），二维拉普拉斯单层核与双层核为
$ G_2(x,y)=-frac(1, 2 pi) op("log") norm(x-y),quad K_2(x,y;nu)=frac(1,2pi) frac(lr(chevron.l x-y, nu chevron.r), norm(x-y)^2). $
三维相应核为 $G_3(x,y)=-frac(1,4 pi norm(x-y))$ 与 $K_3(x,y;nu_x)=frac(lr(chevron.l nu_x, x-y chevron.r), 4 pi norm(x-y)^3)$，伴随双层核取 $K'(x,y;nu_y)=K(y,x;nu_y)$。对曲线或曲面 $Gamma$，置
$ (V_Gamma f)(y)=integral_Gamma G(x,y) f(x) dif sigma(x),quad (K_Gamma f)(y)=integral_Gamma K(x,y;nu_x) f(x) dif sigma(x). $
修正亥姆霍兹核 $G_M(z)=frac(1,2pi) K_0(norm z)$ 满足 $Delta G_M=G_M$（$z!=0$）及分布恒等式 $(Delta-1)G_M=-delta_0$；三维亥姆霍兹核 $G_kappa(x,y)=frac(e^(-i kappa norm(x-y)), 4 pi norm(x-y))$ 在 $kappa->0$ 时以静态核为极限。
]

#theorem[格林第三恒等式][
设 $Gamma$ 为简单闭分段光滑平面曲线，围成 Jordan 区域 $D$，$phi in C^2(U)$ 于 $Gamma$ 的邻域 $U$。以 $D_nu$ 表示沿外法向的导数。对 $x in D$，
$ phi(x)=-integral_D G_2(x,z) Delta phi(z) dif z + integral_Gamma lr( G_2(x,xi) D_nu phi(xi) - phi(xi) D_(nu_xi) G_2(x,xi) ) dif s(xi). $
在两个嵌套闭曲线之间的环域上，同一公式对两条边界的外法向通量求和，其中内边界的法向指向孔洞。将 $G_2$ 换为 $G_M$ 并把 $Delta$ 换为 $Delta-1$，以及将核换为三维基本解时，相应恒等式仍成立。
]

#proof[
关键想法是格林第二公式与基本解的分布方程。先挖去以 $x$ 为中心的小圆盘，在剩余区域上积分，再令半径趋于零；奇性贡献给出 $-phi(x)$，其余项化为体积分和边界通量。环域只是把两个边界分支分别按外法向定向，故得到边界通量之和。修正亥姆霍兹核与三维核的情形改用相应基本解的奇性即可。
]

平直多边形片的二维 Hausdorff 面积测度等于参数平面上的 Lebesgue 测度，因而二维散度定理可拉回到多边形片。圆域上常数密度的单层位势及 $[-1,1]$ 裂缝上 Chebyshev 密度的精确位势与能量，也由上述核积分直接算出。

记 $H=H^{1/2}(Gamma)$，$H^-=H^{-1/2}(Gamma)$，$lr(chevron.l dot, dot chevron.r)$ 为 $H^- times H$ 的对偶配对。单层、双层、伴随双层和超奇异算子分别记为 $V:H^- -> H$，$K:H->H$，$K':H^- -> H^-$，$D:H->H^-$。由它们组成的斜对称与完整 Calderón 迹形式分别记为 $cal(C)_s$ 与 $cal(C)$。

#theorem[Calderón 迹恒等式与矫顽性][
若 $(lambda,w) in H^- times H$ 满足两条内部 Calderón 关系，则对任意 $(mu,v) in H^- times H$，
$ cal(C)((lambda,w),(mu,v))=lr(chevron.l w, mu chevron.r)+lr(chevron.l lambda, v chevron.r). $
当 $K'$ 为 $K$ 的对偶时，$cal(C)_s$ 的对角交叉项相消。若 $V$ 在 $H^-$ 上椭圆，且 $D$ 在零均值空间 $H_*=lr(\{ w in H | lr(chevron.l 1, w chevron.r)=0 \})$ 上椭圆，则 $cal(C)_s$ 在 $H^- times H_*$ 上满足由这两个椭圆性估计控制的矫顽性。
]

#proof[
把内部关系代入形式，利用 $K'$ 的对偶性，$K$ 与 $K'$ 的交叉项相消，仅余迹对偶项。矫顽估计分别使用 $V$ 与 $D$ 的椭圆性，并用乘积范数吸收低阶交叉项。
]

#definition[Dörfler 大块标记][
对有限指标集 $I$ 与局部指示子 $eta:I->bb(R)$，令 $E_2(S)=sum_(i in S) eta(i)^2$。给定 $theta>=0$，子集 $M$ 满足 Dörfler 标记若
$ theta E_2(I)<=E_2(M). $
极小基数标记是满足此条件且基数最小的子集。线性变体以 $E_1(S)=sum_(i in S) eta(i)$ 取代 $E_2$，混合变体以
$ theta sqrt(E_2(I))<=E_1(M) $
定义。
]

当 $eta>=0$ 时，标记关于集合包含向上单调、关于阈值向下单调，且 $theta<=1$ 时全集可行，故极小基数标记必存在；线性与混合变体在相应非负性条件下同样成立，且线性标记推出混合标记。缺少非负性时，这些单调性与可行性均可失效。

#theorem[离散 Helmholtz 分解与准 Helmholtz 投影][
设 $M=(V,E,F)$ 为闭可定向曲面网格，面边关联矩阵为 $Sigma$，边点关联矩阵为 $Lambda$，且 $Sigma^T Lambda=0$。边空间有正交分解
$ bb(R)^E=W^Sigma ⊕ W^H ⊕ W^Lambda,quad W^Sigma=op("im") Sigma,quad W^Lambda=op("im") Lambda,quad W^H=(W^Sigma ⊕ W^Lambda)^(perp). $
则 $op("dim") W^Sigma=|F|-1$，$op("dim") W^Lambda=|V|-1$，从而
$ op("dim") W^H+|F|+|V|=|E|+2. $
若网格三角剖分，则 $3|F|=2|E|$，上式化为 $|F|+4=2|V|+2 op("dim") W^H$。删除一列所得的约化矩阵 $Sigma_0,Lambda_0$ 均满列秩；取 $W^H$ 的基矩阵 $H$，则 $D=[Sigma_0 quad H quad Lambda_0]$ 可逆，并且准 Helmholtz 投影 $P^Sigma=Sigma(Sigma^T Sigma)^+ Sigma^T$ 满足
$ D^(-1) P^Sigma D=op("diag")(I_(|F|-1),0,0). $
]

#proof[
正交性由每个面的两条定向边在顶点处相消得到。双计数每条边属于两个面以及顶点关联边的重数，给出两个像空间的维数；约化矩阵满列秩保证这些像是直和，取正交补即得维数恒等式和欧拉关系。投影的块对角形式由约化矩阵的 Moore--Penrose 逆直接计算得到。
]

#proposition[低频块标度与预处理条件数][
设 $A(omega)$ 为 $3 times 3$ 块复矩阵族，第 $(i,j)$ 块满足 $norm(A_(i j)(omega))_2=O(omega^(p_(i j)))$（$omega->0^+$）。则两指数矩阵 $p,q$ 的块乘法对应热带极小—加乘积
$ r_(i j)=op("min")_(k=0,1,2)(p_(i k)+q_(k j)), $
加法取下确界；左乘 $op("diag")(s_0 I,s_1 I,s_2 I)$ 且 $s_i=O(omega^(a_i))$ 时，第 $i$ 行指数平移 $a_i$。若 $A(omega)->A_0$ 且 $A_0$ 可逆，则 $A(omega)$ 最终可逆，且其欧氏条件数收敛于 $A_0$ 的条件数。对非平凡 Hermitian 幂等投影 $P$，缩放 $alpha P+(1-P)$ 的条件数为 $op("max")(abs(alpha),abs(alpha)^(-1))$；取 $alpha=i omega$ 时条件数按 $omega^(-1)$ 增长。上述律对块向量及 $2 times 2$ 块矩阵同样成立。
]

三维亥姆霍兹核的静态提取余项 $G_r$ 的梯度满足与距离无关的一致界 $norm(nabla G_r^kappa)_2<=kappa^2/(8 pi)$，这是低频块标度的来源之一；同一提取法也给出时谐麦克斯韦横向平面波的低频线性标度。

== 分数阶 Caputo 差分与谱配置方法

#definition[Caputo 差分权与算子][
设 $alpha<1$，$tau>0$。归一化 L1 权定义为
$ a_k^((alpha)) = frac((k+1)^(1-alpha)-k^(1-alpha), Gamma(2-alpha)), quad k in bb(N), $
其未归一化形式为 $b_k^((alpha))=Gamma(2-alpha)a_k^((alpha))$。对节点值 $v:bb(N)->bb(R)$，令
$ D_tau^alpha v^n = tau^(-alpha) sum_(k=0)^(n-1) a_(n-1-k)^((alpha))(v_(k+1)-v_k). $
类似地，对 $beta<2$ 取修正 L2 权
$ c_k^((beta)) = frac((k+1)^(2-beta)-k^(2-beta), Gamma(3-beta)), $
并在 $beta=2$ 时对端点作连续约定；修正 L2 算子由二阶差商与初速度修正复合而成。当 $alpha=1$ 时 L1 算子退化为后向差商，当 $beta=2$ 时修正 L2 算子退化为中心二阶差商。
]

#theorem[L1 截断误差与分段线性插值精确性][
设 $0<alpha<1$，$n>=1$。权 $a_k^((alpha))$ 严格为正且严格递减。对 $v in C^2(lr([0, n tau]))$，L1 截断残差 $R^n(v)$ 满足
$ abs(R^n(v)) <= C_alpha (sup_(0 <= t <= n tau) abs(v''(t))) tau^(2-alpha), $
其中
$ C_alpha = frac(1, Gamma(2-alpha)) + frac(1, 8 Gamma(1-alpha)). $
该阶数在 $v(t)=t^2$ 上不可改进，而仿射函数上残差为零。若 $Pi_tau u$ 为节点值的连续分段线性插值，则 $Pi_tau u$ 的左 Caputo 导数在 $n tau$ 处恰等于 $D_tau^alpha u^n$。
]

#proof[
在每一子区间 $[t_(k-1),t_k]$ 上用线性插值误差的二阶积分表示，并将 Caputo 积分拆成单元积分后交换求和，即得权 $a_k^((alpha))$ 与残差的卷积表示。由此得到权的正性、单调性及望远镜部分和；再对核函数用二阶导数上界积分，便得到 $C_alpha tau^(2-alpha)$ 估计。取 $v(t)=t^2$ 时首步残差为 $frac{alpha}{(2-alpha)Gamma(2-alpha)}tau^{2-alpha}$，故阶数尖锐。
]

当 $0<alpha<1$ 时，未归一化权还给出任意实内积空间中序列 $w_0,...,w_N$ 的记忆不等式
$ frac(1,2) sum_(k=0)^N norm(w_k)^2 <= sum_(k=0)^N sum_(j=0)^k b_(k-j)^((alpha)) lr(chevron.l w_j, w_k chevron.r). $
常数 $1/2$ 在 $alpha in (0,1)$ 上一致最优；其核心是指数 Toeplitz 矩阵 $(upright("e")^(-abs(i-j)tau))_(i,j)$ 的 Cholesky 平方和恒等式，该矩阵对每个 $tau>0$ 严格正定。

对扩散波阶 $beta in (1,2)$，修正 L2 权 $c_k^((beta))$ 严格为正且递减，其残差在 $C^2$ 且内部 $C^3$ 的函数上为 $O(tau)$，在所有二次多项式上为零，而在 $v(t)=t^3$ 上非零；并有阶移关系 $c_k^((beta))=a_k^((beta-1))$。

#theorem[Numerov 紧致空间差分][
在步长 $h$ 的均匀网格上令
$ delta_x^2 u_i = frac(u_(i-1)-2u_i+u_(i+1), h^2), quad cal(A)_x u_i = frac(u_(i-1)+10u_i+u_(i+1), 12). $
对 $w in C^6(lr([x_(i-1),x_(i+1)]))$，残差 $R_x[w(x_i)]=cal(A)_x w''(x_i)-delta_x^2 w(x_i)$ 有 Peano 表示
$ R_x[w(x_i)] = frac(h^4,360) integral_0^1 (w^((6))(x_i-s h)+w^((6))(x_i+s h)) theta(s) dif s, $
其中 $theta(s)=(1-s)^3(5-3(1-s)^2)>=0$ 且 $integral_0^1 theta(s) dif s=3/4$。若 $abs(w^((6)))<=M_6$，则
$ abs(R_x[w(x_i)]) <= frac(M_6,240) h^4. $
此界尖锐：$w(x)=x^6$ 时残差为 $3h^4$。算子 $mu cal(A)_x-delta_x^2$ 在齐次 Dirichlet 网格函数上强制，故相应三对角边值问题唯一可解。
]

#theorem[投影与迭代投影的误差分解][
设 $E$ 为 Banach 空间，$P,K$ 为连续线性算子。令 Kulkarni 修正算子 $K^M=P K+K P-P K P$。若 $I-P K$ 可逆，配置解 $u^C$ 与 Sloan 迭代解 $u^S=K u^C+f$ 分别满足
$ (I-P K)(phi-u^C)=(I-P)phi, quad (I-K P)(phi-u^S)=K(I-P)phi, $
而修正投影误差满足 $(I-K^M)(phi-u^M)=(I-P)K(I-P)phi$。此外 $I-P K$ 可逆当且仅当 $I-K P$ 可逆，且
$ (I-K P)^(-1)=I+K(I-P K)^(-1)P. $
对算子列 $P_n$，若 $I-K$ 可逆、$norm((I-P_n)K)->0$ 且 $P_n$ 最终有界，则 $I-P_n K$、$I-K P_n$、$I-K_n^M$ 最终均可逆，并存在与 $n$ 无关的常数 $C$，使配置解与 Sloan 迭代解满足
$ norm(phi-u_n^C)<=C norm((I-P_n)phi), quad norm(phi-u_n^S)<=C norm(K(I-P_n)phi), $
Kulkarni 迭代投影也给出以 $norm((I-P_n)K(I-P_n)phi)$ 控制的同类估计。
]

#proposition[谱配置与不定积分矩阵][
Chebyshev–Lobatto 节点上的离散余弦变换给出 Vandermonde 矩阵的精确双侧逆，因此物理微分矩阵 $D_n=V_n D_n^((m))C_n$ 对次数不超过 $n$ 的多项式精确；经 $C^1$ 单调映射复合后，可用链式法则在像点恢复一阶导数。加权 Lagrange 向前、向后不定积分矩阵 $A^+$、$A^-$ 满足 $A^++A^-$ 为秩一常列矩阵，且在区间反射对称下互为共轭，故具有相同的复谱。对正权与正交多项式零点，Stenger 谱正性猜想断言相应向前积分矩阵的谱位于右半平面；其秩一、二情形已无条件成立。Gauss–Legendre 情形给出全阶右半平面谱定位、非奇异性以及低秩严格谱正性，而五点等距节点给出尖锐反例。正弦配置中，离散正弦变换正交化，Dirichlet Laplace 逆的谱矩阵 $Theta_m$ 对称正定；奇 $2b$-周期正弦三角插值存在唯一，三角反导数空间由等距半周期网格上的第一、二阶数据双射决定，所得一阶谱微分矩阵精确作用于相应模态与仿射函数。
]

== 深度算子网络与间断伽辽金离散

#definition[网格与破碎多项式][
设 $x_0<x_1<dots.c <x_N$ 是区间 $[x_0,x_N]$ 的严格递增网格，单元为 $K_j=[x_j,x_(j+1)]$，长度为 $h_j=x_(j+1)-x_j$。次数不超过 $k$ 的破碎多项式空间为
$ V_h^k = lr(\{ v=(v_0,dots.c,v_(N-1)) mid v_j in cal(P)_k \}) $.
记 $v_j(x_j^+)$ 与 $v_j(x_(j+1)^-)$ 为单元左右迹。
]

#definition[加权内罚型][
对正数 $a,b$，称 $H(a,b)=2 a b/(a+b)$ 为调和平均，并令界面权重
$ omega^+(a,b)=b/(a+b), quad omega^-(a,b)=a/(a+b) $.
相应的加权界面平均为 $cal(A)_(a,b)(u,v)=omega^+(a,b)u+omega^-(a,b)v$。给定对称项 $a_0$、界面通量 $F$ 与跳跃量 $J$，内罚双线性型定义为
$ B_gamma(u,v)=a_0(u,v)-F(u,v)-F(v,u)+gamma J(u,v) $.
]

#theorem[内罚稳定性][
设 $a_0$ 满足强制性常数 $c_1>0$ 与连续性常数 $c_2>0$，迹不等式常数为 $C_"tr">0$。若
$ gamma >= 2 C_"tr"^2 / c_1 + c_1 / 2 $,
则对所有试验函数 $v$，
$ (c_1/2) lr(norm(v)_"grad"^2+norm(v)_"jump"^2) <= B_gamma(v,v) $.
同时有连续性估计
$ abs(B_gamma(u,v)) <= (c_2+2 C_"tr"+abs(gamma)) norm(u)_E norm(v)_E $,
其中 $norm(v)_E^2=norm(v)_"grad"^2+norm(v)_"jump"^2$。所得阈值是尖锐的：当 $gamma<1$ 时，即使取 $c_1=c_2=C_"tr"=1$，在二维向量空间上仍可使强制性失效。
]

在节点离散层面，高斯–洛巴托–勒让德节点的集中质量矩阵正定，且当求积精确到次数 $2N-1$ 时，弱形式与强形式的微分矩阵一致并保持常数状态。单元 $[a,b]$ 上的左端点高斯–拉道投影由
$ Pi_k^+ u = Pi_(k-1)u + lr(u(a)-(Pi_(k-1)u)(a))L_k $
给出，其中 $Pi_(k-1)$ 是到 $cal(P)_(k-1)$ 的 $L^2$ 投影，$L_k$ 为标准化勒让德多项式。该投影在左端点插值，正交于 $cal(P)_(k-1)$，复现 $cal(P)_k$，并对 $C^(k+1)$ 函数给出 $O((b-a)^(k+1))$ 误差；右端点情形只差交错误号。

#theorem[多熵缩放限制器][
设 $eta_r$ 为一族凸熵，$bar u$ 是单元平均，并令
$ u^theta=bar u+theta(u-bar u), quad theta in [0,1] $.
其 Jensen 间隙等于沿缩放路径的平均 Bregman 散度；若 Bregman 散度具有二次上下界，则该间隙给出方差的双侧二次控制。对每个熵给定预算 $b_r>=eta_r(bar u)$，记 $E_r(theta)$ 为 $eta_r(u^theta)$ 的单元平均，并定义
$ theta_r = cases(1 & "若" E_r(1)<=b_r, (b_r-eta_r(bar u))/(E_r(1)-eta_r(bar u)) & "否则") $.
对任意有限或无限指标族取 $theta_"min"=op("inf")_r theta_r$（空族约定为 $1$），则 $theta_"min" in [0,1]$，缩放保持单元平均，并且同时满足
$ E_r(theta_"min") <= b_r quad "对所有" r $.
]

对多维守恒律，相对熵通量 $q(w)-q(v)-D eta(v)lr(f(w)-f(v))$ 可由 Bregman 散度估计；当 $2(nu/mu)L<=alpha$ 时，Lax–Friedrichs 数值熵流具有耗散占优的二次稳定性界。

#definition[深度算子网络][
连续场经传感器采样后编码为向量 $g_"enc" in bb(R)^m$。分支网络与主干网络分别输出长度为 $d_v p$ 的向量 $b(g_"enc" )$ 和 $t(x)$，深度算子网络的坐标形式定义为
$ cal(G)(g)(x)_i = sum_(j=1)^p b_(i j)(g_"enc") t_(i j)(x), quad i=1,dots.c,d_v $.
当 $d_v=1$ 时，它就是两向量的内积。连续激活保持输出连续，光滑激活保持相应正则性，而双曲正切激活给出光滑输出场。
]

对于硬边界约束，采用提升形式
$ U(g)(x)=h(g)(x)+l(x)R(g)(x) $.
只要在边界上 $h(g)=g_"val"$ 且 $l=0$，便严格满足给定边界值。截断权可取 $l(x)=u(x)/op("sup")_(y in overline(Omega))u(y)$，其中 $u$ 在边界为零且 $-Delta u>0$；此时截断权在内部严格为正、在边界为零，并在内部某点达到最大值 $1$。

#theorem[深度算子网络的逼近][
设 $X subset bb(R)^{d_x}$、$Y subset bb(R)^{d_y}$ 与 $cal(U) subset C(X,bb(R)^{d_u})$ 均为非空紧集，$cal(G):cal(U) -> C(Y,bb(R)^{d_v})$ 连续。对任意 $epsilon>0$，存在有限传感器、单隐层的双曲正切深度算子网络 $cal(N)$，使得
$ op("sup")_(u in cal(U), y in Y) norm(cal(G)(u)(y)-cal(N)(u,y)) < epsilon $.
标量情形直接化为对实值算子的逼近；若激活函数是代数多项式，则上述通用逼近性失败。进一步，在任意矩形 $[a,b] times [c,d]$ 上，光滑非多项式激活的单隐层零外偏置网络在 $C^{1,1}$ 与 $C^{0,1}$ 闭包中稠密；借助传感器的连续单位分解，可得到深度算子网络对函数、一阶偏导及混合偏导的同时逼近，以及 $C^{0,1}$ 情形的相应逼近。仿射激活不能同时逼近双线性函数 $x nu$ 及其混合偏导。
]

== 快速傅里叶变换：电路、分解与卷积

本节以直线算术电路描述快速傅里叶变换及其卷积应用。设 $K$ 为域，$alpha, beta$ 为输入、输出指标集。

#definition[直线算术电路][
一条直线算术电路由有限个有序门组成，每门对两条线施加加、减、乘、除之一。线为 $K$ 中的常数、输入变量或前层门的输出。给定输入赋值 $x: alpha -> K$，按门序递归求每门的值，输出端的线给出 $beta$ 上的结果。门数称为规模；电路支持依次复合、直积以及输入与输出的重标号。
]

#theorem[复到实编译][
任一复系数直线算术电路 $C$ 都可编译为实系数电路 $D$，其规模为 $11 abs(C)$。对任意实输入，$D$ 的每个输出等于 $C$ 在相应复输入下输出之实部；若该复输出本身为实数，则 $D$ 给出这个实数。
]

#proof[
将每个复运算按实部与虚部展开，每门可用 $11$ 个实门实现。按门序归纳，实输入下各门的虚部为零，故输出实部与实数输出均正确。
]

长度 $M$ 的未归一化一维离散傅里叶变换是快速算法的基本对象。

#definition[离散傅里叶变换][
长度 $M$ 的未归一化一维离散傅里叶变换在频率 $k$ 处为

$ cal(F)_M(x)(k) = sum_(j=0)^(M-1) x_j e^(2 pi i j k / M). $

$d$ 维情形以多重指标 $k,l in lr(\{0, dots, M-1\})^d$ 定义，相位由标量积 $sum_r k_r l_r / M$ 给出。
]

长度 $2^L$ 的 radix-2 Cooley–Tukey 算法将偶、奇下标分开，递归计算两个半长变换，再用蝶形 $(E_j + omega^j O_j, E_j - omega^j O_j)$ 合并，其中 $omega = e^(2 pi i / 2^L)$。

#theorem[并基 FFT 的正确性与操作数][
上述递归变换等于 $cal(F)_(2^L)$。若记其复运算数为 $T_L$，则

$ T_0 = 0, quad T_(L+1) = 2 T_L + 3 dot 2^L. $

故 $T_L = 3 L 2^(L-1)$（$L >= 1$），且 $T_L <= 3 L 2^L$。$d$ 维递归沿各轴执行一维变换，操作数为 $T_L^((d)) = d (2^L)^(d-1) T_L$；当 $M=2^L$ 时为 $O(d M^d op("log") M)$。
]

#proof[
两个半长变换各耗 $T_L$，合并 $2^L$ 个蝶形，每个蝶形需三次运算，故得递推。闭式由递推直接验证，维数公式则对维数归纳。
]

在电路模型中取 $omega = e^(-2 pi i / 2^k)$。对 $r=l-m$，离散正交性

$ sum_(j=0)^(2^k-1) omega^(j r) = cases(2^k & "若" 2^k divides r, 0 & "其他") $

给出逆变换。三门槛蝶形递归组装成规模 $3 k 2^(k-1)$ 的 FFT 电路；当 $omega^(2^k)=1$ 且 $omega^(2^(k-1))=-1$ 时，它计算相应 DFT。逆变换再加逐点缩放，规模不超过 $(3 k+1)2^k$；循环卷积电路规模不超过 $(9 k+2)2^k$。

对次数至 $n$ 的多项式乘法，取最小 $k$ 使 $2^k >= 2n+2$，将系数零填充到长度 $2^k$，作循环卷积并截断。所得复电路规模不超过 $11 k 2^k$；经复到实编译，实电路规模为 $O((n+2) op("log") (n+2))$，且无混叠。

分数阶变换把频率与分数参数同时连续化：对长度 $M$ 的信号 $x$、复参数 $delta$ 与复频率 $u$，置

$ R_delta(x)(u) = sum_(j=0)^(M-1) e^(-2 pi i j u delta) x_j. $

它关于信号线性，$u=0$ 时给出信号和；$delta=1/M$ 且 $u=k$ 时为长度 $M$ 的 DFT，$delta=-1/M$ 并乘 $M^(-1)$ 得逆变换。Bailey–Swarztrauber 算法利用恒等式

$ -2 j (k+s) = -(k+s)^2 - j^2 + (k-j+s)^2 $

把移位频率 $k+s$ 的分数阶变换化为长度 $2M$ 的循环卷积：先乘二次相位因子并零填充，再与相应二次相位核作循环卷积，最后作外层相位缩放；该卷积可由长度 $2M$ 的 DFT 计算，复杂度为 $O(M op("log") M)$。

#theorem[快速傅里叶分解][
在 $bb(Z) / N bb(Z)$ 上记 $omega_N = e^(-2 pi i / N)$，$cal(F)_N$ 为离散傅里叶变换。

（1）若 $N=n_1 n_2$，按

$ l = l_1 n_2 + l_2, quad k = k_1 + k_2 n_1 $

分解输入与输出指标，则 $cal(F)_N$ 成为两个较小 DFT 与旋转因子 $omega_N^(l_2 k_1)$ 的乘积。

（2）若 $n_1,n_2$ 互素，由 $(p_1,p_2)$ 映到 $p_1 n_2+p_2 n_1$ 模 $n_1 n_2$ 的映射是双射，它把 $cal(F)_N$ 化为无旋转因子的二维 DFT。

（3）若 $p$ 为素数且 $g$ 为模 $p$ 的原根，则非零频率分量经 $g$ 的幂重排后化为长度 $p-1$ 的循环卷积。

（4）令 $c_N(m)=e^(-pi i m^2 / N)$，则

$ omega_N^(l k) = c_N(l) c_N(k) overline(c_N(k-l)). $

当 $M >= 2N-1$ 时，长度 $N$ 的 DFT 可由长度 $M$ 的循环卷积计算。
]

#proof[
四种情形分别由指标分解、中国剩余定理的指标双射、模 $p$ 乘法群的循环性以及二次恒等式得到；将相应重排代入 DFT 定义即得所述较小变换或循环卷积。
]

#example[零填充与混叠][
对 $n=1$，零填充到长度 $4$ 的循环卷积计算 $(1+2X)(3+4X)$，得到系数 $(3,10,8)$。若只用长度 $2$ 的循环卷积，则 $X^2$ 项卷回常数项，$(1,2)$ 与 $(3,4)$ 的常数项变为 $3+8=11$ 而非 $3$。这说明条件 $2n+1<2^k$ 不可省略。
]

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

== 有限差分模板、离散拉普拉斯与稳定性

设 $I$ 为有限指标集，$x:I -> K$ 为特征零域 $K$ 中两两不同的节点，$L_j$ 为节点 $x_j$ 的拉格朗日基多项式，$u:I -> K$ 为节点值。

#definition[福恩伯格微分矩阵][
矩阵 $D^((k))(x)$ 以 $L_j^((k))(x_i)$ 为 $(i, j)$ 元。它把任意节点向量按次数小于 $abs(I)$ 的插值多项式微分 $k$ 次后在节点处取值。特别地，在三点非均匀模板 $x_0-a,x_0,x_0+b$ 上，对函数 $f$ 的一阶差分是
$ (a^2(f(x_0+b)-f(x_0))-b^2(f(x_0-a)-f(x_0)))/(a b(a+b)). $
]

#theorem[模板微分的精确性与传播][
若 $x$ 单射，则 $D^((0))=1$，且对任意次数小于 $abs(I)$ 的多项式 $p$，逐节点有 $D^((k))(x)p(x)=p^((k))(x)$。由此
$ D^((k))D^((l))=D^((k+l)), quad k,l >= 0, $
各阶矩阵可交换，且 $k >= abs(I)$ 时 $D^((k))=0$。又
$ (op("exp")(Delta D^((1))))_(i j)=L_j(x_i+Delta), $
故指数传播子把任意节点数据精确延拓为插值多项式在平移点的值，并在三点模板的不同行上恢复 Lax--Wendroff、Beam--Warming 与迎风权重。
]

非均匀三点一阶差分对二次多项式精确；当 $f$ 在所涉区间三阶连续可微且 $abs(f^((3))) <= M$ 时，其截断误差不超过 $M a b\/6$，二阶差分的主偏差则反映模板的不对称。中心与三点单侧的二阶精度一阶导数算子对二次多项式精确，局部 $C^3$ 截断为 $O(h^2)$；交错四阶模板对三次多项式精确，$C^5$ 截断为 $O(h^4)$，并在周期网格上满足负转置关系与尖锐的 $ell^2$ 范数界。

#definition[离散拉普拉斯族][
记 $G_N=bb(Z)_N$ 为 $N$ 阶循环群，令 $(D_N u)_i=u_(i+1)-u_i$。周期离散拉普拉斯 $L_N=D_N^T D_N$ 的作用为 $2u_i-u_(i+1)-u_(i-1)$。在 $N$ 节点路径网格上，诺伊曼拉普拉斯的内点模板相同，端点对角元为 $1$，内点为 $2$；二维矩形网格上的算子是相应一维算子的克罗内克和。变迁移率周期算子为
$ L_h(M)=h^(-2) D_N^T op("diag")(M) D_N, $
诺伊曼情形只替换前向差分矩阵。其二次型就是相应梯度平方和，并满足离散分部求和。
]

#theorem[正交对角化与能量恒等式][
在 $G_N$ 上，离散傅里叶变换把 $L_N$ 对角化，特征值为 $4(sin(pi k\/N))^2$。$N$ 节点诺伊曼拉普拉斯由正交的二型离散余弦矩阵 $C_N$ 对角化，特征值为 $4(sin(k pi\/(2N)))^2$，且 $C_N^T C_N=1$。二维情形由张量积对角化，特征值为两个一维特征值之和；狄利克雷情形由一型离散正弦张量积对角化。因此这些算子半正定，除常数零模外严格正定；加非负反应项后正定，谱条件数不增。对 $L_h(M)$ 还有
$ (phi, L_h(M) psi)_h = sum_i M_i (D^+ phi)_i (D^+ psi)_i h, $
所以 $M >= 0$ 时半正定并保持质量。
]

#theorem[离散最大值原理与预解估计][
在二维周期环面 $G_M times G_M$ 上取尺度 $h$，把通常五点拉普拉斯记为 $Delta_h$。对 $lambda >= 0$ 与 $c >= 0$，
$ lambda norm(u)_infinity <= norm(lambda u - c Delta_h u)_infinity. $
若 $lambda > 0$，则预解算子满足
$ norm((lambda I - c Delta_h)^(-1) g)_infinity <= lambda^(-1) norm(g)_infinity. $
此外，当 $eta >= 0$ 且 $4 eta\/h^2 <= mu$ 时，显式算子 $mu I+eta Delta_h$ 保正，并具有相应的 $ell^infinity$ 界。
]

这些方法也覆盖交错时间推进与非线性重构。交错蛙跳格式在对称质量矩阵下满足精确能量守恒；当 CFL 型 Schur 补正定时能量正，预解收缩。三阶加权本质无振荡重构的归一化权重形成单位分解，等光滑时恢复 $1\/3$；五阶情形的加权充分条件保证五阶精度，周期通量散度精确守恒。三阶强稳定龙格--库塔保持凸集与区间不变性。对称三层波动格式由色散余弦调整频率，并给出精确驻波传播；里斯中心分数阶权满足偶对称、递推和零和，其傅里叶级数为 $abs(2 sin(theta\/2))^alpha$。最后，二维方格势核满足五点方程，并在无穷远具有斜率 $1\/(2 pi)$ 的对数渐近；非共振周期平流扩散方程的核恰为常数张成的一维空间，弗雷德霍姆择一给出可解性判据。

== 高阶差分离散、程函方程与曲线坐标求和分部

本节讨论非均匀网格与曲线坐标块上的高阶差分离散。设 $M$ 为加法交换群，$V$ 为实向量空间。

#definition[中心差分算子][
设 $h in M$，$u: M -> V$。置 $delta_h^0 u = u$，并对 $k >= 0$ 定义
$ delta_h^(2(k+1)) u(x) = delta_h^(2k) u(x + h) - 2 delta_h^(2k) u(x) + delta_h^(2k) u(x - h). $
另置
$ D_h u(x) = frac(1, 2) lr((u(x + h) - u(x - h))), $
这里 $D_h$ 的幂指算子复合，并记 $D_h delta_h^(2k) u = D_h(lr(delta_h^(2k) u))$。在 $bb(Z)^2$ 上分别沿两坐标轴作用并相加，即得二维偶阶中心差分。]

这些算子具有二项式闭式，除零阶外消去常数，且 $delta_h^(2k) u(x)$ 只依赖 $abs(m) <= k$ 处的 $u(x + m h)$。一阶平均差分满足七点恒等式
$ D_h^3 = D_h delta_h^2 + frac(1, 4) D_h delta_h^4. $

#theorem[中心展开的任意阶一致性][
令 $c_k$ 由
$ (2 op("arsinh")(z / 2))^2 = sum_(k=1)^infinity c_k z^(2k) $
确定，并置
$ L_p(h) u(x) = frac(1, h^2) sum_(k=1)^p c_k delta_h^(2k) u(x). $
若 $u in C^(2p+2)$，则当 $h -> 0$ 时
$ L_p(h) u(x) - u''(x) = O(h^(2p)). $
该公式对次数小于 $2p+2$ 的多项式精确，且在 $u(t) = t^(2p+2)$ 上首个未消去项的系数非零，因而此阶数不可改进。]

对 $r$ 个候选子模板，给定最优线性权 $d_k > 0$、$sum_k d_k = 1$、光滑指标 $beta_k >= 0$ 与 $epsilon > 0$，定义 Jiang–Shu 权
$ alpha_k = frac(d_k, (epsilon + beta_k)^2), quad omega_k = frac(alpha_k, sum_l alpha_l), $
以及重构 $R_epsilon(s) = sum_k omega_k s_k$。光滑指标可取子模板重构多项式导数的 $L^2(-1, 0)$ 指标或等价差分指标；五、七、九阶情形分别取相应的最优线性权。

#theorem[加权本质无振荡权与导数模板][
设 $d_k > 0$、$sum_k d_k = 1$、$beta_k >= 0$、$epsilon > 0$。则 $omega_k > 0$ 且 $sum_k omega_k = 1$；当各 $beta_k$ 相等时恢复 $omega_k = d_k$。重构 $R_epsilon(s)$ 保持常数、与常数平移等变，并落在 $op("min")_k s_k$ 与 $op("max")_k s_k$ 之间。若节点权 $w_j$ 与偏移 $xi_j$ 满足 $sum_j w_j xi_j = 1$，且对 $0 <= m <= p$、$m != 1$ 有 $sum_j w_j xi_j^m = 0$，则相应差分算子对次数不超过 $p$ 的多项式精确，并对 $C^(p+1)$ 函数达到 $O(h^p)$ 一致性。五、七、九阶重构的子模板精度分别为三、四、五阶，其最优线性组合分别达到五、七、九阶；在跳跃附近，非线性权集中于光滑子模板。单元平均重构与 Lax–Friedrichs 数值 Hamiltonian 的一致性、单调性和 Lipschitz 连续性也由此得到保证。]

程函方程的局部推进由扩展正值部分描述。令 $a$ 为实数或 $+infinity$，置
$ d_a(t) = cases(0 & a = +infinity, op("max")(t - a, 0) & a in bb(R)). $
在 $d$ 维正交网格上，设间距 $Delta_nu > 0$，邻点值 $m_nu$ 可等于 $+infinity$，定义 Godunov 上风残量
$ G_Delta(m, t) = sum_(nu=1)^d lr((frac(d_(m_nu)(t), Delta_nu)))^2. $
称 $t$ 为因果局部根，如果存在 $nu$ 使 $m_nu < t$，且 $G_Delta(m, t) = f^(-2)$。

#theorem[Godunov 局部程函方程][
设 $Delta_nu > 0$、$f > 0$。若至少一个邻点有限，则因果局部根存在且唯一，记为 $T_Delta(m, f)$；若所有邻点均为 $+infinity$，规定 $T_Delta(m, f) = +infinity$。有限时有 $T_Delta(m, f) > op("min")_nu m_nu$，且
$ T_Delta(m, f) <= t <=> f^(-2) <= G_Delta(m, t), $
$ t <= T_Delta(m, f) <=> G_Delta(m, t) <= f^(-2). $
$T_Delta$ 关于 $m$ 单调，关于 $f$ 反单调，并在邻点同时平移常数时向同一方向平移。特别地，一维解为 $m_0 + Delta_0 / f$（允许 $m_0 = +infinity$），且 $T_Delta$ 只依赖严格上风方向中低于根的邻点值。]

连续情形下，沿单位法向分解速度可得程函方程 $norm(op("grad") phi) = 1 / F$。径向穿越时间
$ phi(x) = frac(norm(x - c) - R, F) $
在 $x != c$ 处满足该方程；两个径向解的极小包络在等距冲击线之外仍满足同一方程，而在源点或冲击线上不可微。

对正权函数 $g$，设 $1 / g$ 可积，置 $S(x) = integral_a^x frac(1, g(s)) dif s$、$S_T = S(b)$ 及 $xi(x) = S(x) / S_T$，并将其反函数记为 $X$。

#theorem[等分布网格与加权刚度][
若 $a < b$ 且 $g > 0$，则 $xi$ 严格递增，并将 $[a, b]$ 双射到 $[0, 1]$；反函数 $X$ 连续且满足
$ X'(xi) = S_T g(X(xi)). $
取节点 $x_i = X(i / N)$，则 $x_0 < x_1 < dots < x_N$，并且
$ integral_(x_i)^(x_(i+1)) frac(1, g(s)) dif s = frac(S_T, N). $
若 $m <= g <= M$，则 $(S_T / N) m <= x_(i+1) - x_i <= (S_T / N) M$。对非均匀步长 $h_L, h_R$，满足 Taylor 矩条件的三点一阶差分具有 $O(h_L h_R)$ 误差，二阶差分具有 $O(h_L + h_R)$ 截断界；在网格节点上，以 $w_i = (h_i + h_(i+1)) / 2$ 加权的二阶刚度
$ K_x = -op("diag")(w) D_(2,x) = R_m op("diag")(h_j^(-1)) R_m^T $
对称正定，其中 $R_m$ 为相邻差分矩阵；相应的二维变网格薛定谔算子也加权正定。]

最后考虑曲线坐标块上的连续求和分部。设 $H = op("diag")(omega)$ 与一维微分矩阵 $D_1$ 满足 $H D_1 + D_1^T H$ 等于仅首、末对角元为 $-1$ 与 $1$ 的对角矩阵；Gauss–Lobatto–Legendre 配置及相应物理区间配置均满足此式。张量积后，给定 $J > 0$ 的曲线坐标映射，取体积范数 $tilde(H) = op("diag")(omega_i omega_j J_(i j))$。

#theorem[曲线网格上的 Green 恒等式与声波能量平衡][
当一维配置为对角范数求和分部时，曲线坐标下的离散拉普拉斯满足 Green 第一恒等式：体积分部项化为负的坐标导数能量，仅余边界面法向导数项；多块网格中，协调界面上的惩罚项相互抵消，去重后的整体算子给出同一恒等式。约束矩阵 $L$ 的正交投影
$ P = I - H^(-1) L^T lr((L H^(-1) L^T))^(-1) L $
满足 $L P = 0$、$P^2 = P$、$P^T H = H P$，并在 $L$ 的零空间上为恒等。对声波方程的半离散解，离散能量
$ E = (v')^T H_(Omega) v' + c^2 (D_x E P v)^T H^+ (D_x E P v) + c^2 (D_y E P v)^T H^+ (D_y E P v) $
满足精确平衡，其变化率等于边界吸收项的负二次型；当 $c >= 0$ 且边界范数半正定时能量不增，从而零初值解唯一。]

== 有限差分：五阶 WENO 重构与二维 Neumann 拉普拉斯

在均匀网格上讨论两类离散对象：双曲守恒律的五阶 WENO 重构，以及二维齐次 Neumann 边界条件下的交错中心拉普拉斯算子。先固定网格函数 $f: bb(Z) -> bb(R)$，记 $Delta^n f_i$ 为其在 $i$ 处的 $n$ 阶前向未除差分，按
$ Delta^0 f_i = f_i, quad Delta^(n+1) f_i = Delta^n f_(i+1) - Delta^n f_i $
递归定义。下面用五点模板和这些差分描述 WENO5 的子模板结构。

#definition[WENO5 子模板与光滑指示子][
设五点模板为 $v = (v_0, v_1, v_2, v_3, v_4) in bb(R)^5$。对 $k=0,1,2$，令 $p_k$ 是唯一的二次多项式，使其在子模板 $k$ 的三个单元上的单元平均分别等于相应的 $v$ 值，并令候选界面通量为
$ q_0(v) = frac(2 v_0 - 7 v_1 + 11 v_2, 6), quad q_1(v) = frac(-v_1 + 5 v_2 + 2 v_3, 6), quad q_2(v) = frac(2 v_2 + 5 v_3 - v_4, 6). $
Jiang–Shu 光滑指示子定义为
$ beta_k(v) = integral_(-1/2)^(1/2) (p_k'(eta))^2 dif eta + integral_(-1/2)^(1/2) (p_k''(eta))^2 dif eta. $
取理想线性权重 $d = (frac(1,10), frac(3,5), frac(3,10))$。对 $epsilon in bb(R)$、$p in bb(N)$，令
$ omega_k = frac(d_k (epsilon + beta_k)^(-p), sum_(l=0)^2 d_l (epsilon + beta_l)^(-p)), quad cal(R)_(epsilon,p)(v) = sum_(k=0)^2 omega_k q_k(v). $
若将分子替换为 $alpha_k^Z = d_k lr(1 + lr(frac(tau, beta_k + epsilon))^p)$，其中 $tau$ 为全局光滑指示子，则归一化后得到 WENO-Z 权重 $omega_k^Z$。
]

线性权重的凸组合给出最优五阶左偏通量
$ q^("lin")(v) = frac(2 v_0 - 13 v_1 + 47 v_2 + 27 v_3 - 3 v_4, 60). $

#theorem[WENO5 重构的性质][
上述权重构成单位分解，且在 $epsilon>0$ 时均为正。若三个光滑指示子相等，则非线性权重恢复 $d$，从而常数模板与仿射模板 $lr(a-2b, a-b, a, a+b, a+2b)$ 均被精确重构，左偏重构给出 $a + frac(b,2)$。当权重非负且和为 $1$、所有 $|v_j| <= M$ 时，
$ abs(cal(R)_(epsilon,p)(v)) <= frac(10,3) M. $
最优线性通量的保守通量差对五次多项式精确，对四次多项式的单元平均精确；用于 $C^6$ 函数时通量差误差为 $O(h^5)$。WENO-Z 权重满足：若 $0 <= M <= beta_l$，则
$ abs(omega_k^Z - d_k) <= d_k lr(frac(tau, M + epsilon))^p. $
]

#proof[
若 $beta_0=beta_1=beta_2$，则公共因子在归一化时相消，直接得到 $omega_k=d_k$；线性组合随即恢复 $q^("lin")$。振幅界只需对每个 $q_k$ 的系数绝对值求和，最大值来自 $q_0$，为 $frac(10,3)$。线性通量的五阶精度由五阶矩条件给出，Taylor 展开即得通量差误差。WENO-Z 的偏差界由归一化因子至少为 $1$ 得到。
]

对多维问题，给定方向步长 $h_k>0$、物理通量 $F_k$、耗散系数 $alpha_k$，取 $p=2$ 的 WENO5-JS 权重按坐标方向逐层重构，记 $hat(F)_k(x)$ 为单元中心 $x$ 的右界面全局 Lax–Friedrichs 数值通量。多维持散算子定义为
$ (cal(D) u)(x) = sum_(k=1)^d frac(hat(F)_k(x) - hat(F)_k(x - h_k e_k), h_k). $
对向量值守恒律，逐分量应用同一构造。

#theorem[离散守恒与阶跃捕获][
若每个物理通量分量在空间上为常数，则 $cal(D)u=0$。沿任一坐标方向，通量差望远镜消去，因而在周期笛卡尔网格上离散散度的总和恒为零；向量系统的每个分量同样守恒。另一方面，在单位阶跃模板 $lr(0,0,0,1,1)$ 上取 $epsilon=frac(1,100)$，光滑左子模板的权重超过 $999/1000$，跨跳右子模板的权重小于 $1/10000$；此时非线性重构小于 $1/1000$，而最优线性通量给出 $2/5$。
]

#proof[
守恒性来自相邻单元共享同一界面通量，求和后内部项成对消去，周期边界使外部通量也闭合。阶跃模板上，左子模板的全部点相等，其光滑指示子为零，跨跳子模板的指示子为 $frac(4,3)$ 量级；代入权重公式即得上述集中估计，而线性通量只依赖五个模板值的线性组合。
]

现在转向椭圆离散。考虑 $[0,L]^2$ 上的 $M times M$ 个单元，步长 $h=L/M$，单元中心为
$ x_(i j) = lr( (i + frac(1,2)) h, (j + frac(1,2)) h ), quad 0 <= i,j < M, $
边坐标为 $i h$。令 $U_(i j)$ 为单元值，齐次 Neumann 边界条件以边通量为零实现。

#definition[二维交错 Neumann 拉普拉斯][
定义交错 $x$-导数
$ (D_x^+ U)_(i j) = cases( frac(U_(i j) - U_(i-1,j), h) & 1 <= i <= M-1, 0 & i=0 or i=M ), $
其中边索引 $0 <= i <= M$、$0 <= j < M$；$D_y^+ U$ 同理。离散散度给出拉普拉斯算子
$ (L_h U)_(i j) = frac((D_x^+ U)_(i+1,j) - (D_x^+ U)_(i j), h) + frac((D_y^+ U)_(i,j+1) - (D_y^+ U)_(i j), h). $
]

#theorem[Neumann 离散分部积分与截断误差][
算子 $D_x^+$ 与 $-D_x^-$ 互为离散伴随，故 $L_h$ 对称半正定，并满足离散分部积分恒等式
$ -sum_(i,j) U_(i j) (L_h U)_(i j) = norm(D_x^+ U)^2 + norm(D_y^+ U)^2 >= 0. $
其核由常数网格组成，相应矩阵是奇异 M-矩阵。若 $u in C^4$ 满足齐次 Neumann 边界条件并作偶反射，则偶延拓保持所需正则性，且
$ (L_h u)(x_(i j)) = (Delta u)(x_(i j)) + O(h^2). $
模板系数在 $C^2$ 范数下一致有界，因此余项在整个区域上一致。
]

#proof[
分部积分通过求和并移动差分实现；边界上的边通量为零，所以边界项消失，内部项相消。半正定性随即由范数平方得到，而零空间包含常数；若能量为零，则每个相邻网格值相等。偶反射把边界条件转化为光滑延拓，交错中心差分在内部点具有标准的二阶 Taylor 误差，在边界点由反射对称性保持同一阶数。
]

于是，交错网格在保留离散守恒的同时，以二阶精度逼近连续 Neumann 拉普拉斯算子。

== 有限元逼近的稳定性、误差估计与自适应标记

设 $V$ 为实 Hilbert 空间，$B$ 为 $V$ 上的连续双线性形式。先考察强制情形下的 Galerkin 逼近。

#definition[Galerkin 投影][
设 $W subset.eq V$ 为完备线性子空间，且存在 $alpha > 0$ 使 $B(v,v) >= alpha norm(v)^2$。对 $ell in V^*$，离散 Galerkin 解 $u_W in W$ 由
$ B(u_W, w) = ell(w), quad forall w in W $
唯一确定；对 $v in V$，投影 $P_W v in W$ 由 $B(P_W v,w)=B(v,w)$ 定义。若 $B$ 对称，则 $u_W$ 是能量
$ J(v) = frac(1,2) B(v,v) - ell(v) $
在 $W$ 上的唯一极小点，且 $J(w)-J(u_W)=frac(1,2) B(w-u_W,w-u_W)$。
]

#theorem[Céa 准最优性与对偶误差][
记 $M = norm(B)$。对所有 $w in W$ 有
$ norm(v-P_W v) <= frac(M, alpha) norm(v-w). $
若 $B$ 对称，常数可改进为 $sqrt(M/alpha)$。进一步，设 $iota: V -> H$ 为连续嵌入，$psi$ 为对偶问题的解，$sigma_W$ 为相应逼近距离，则
$ norm(iota(v-P_W v)) <= M sigma_W norm(v-P_W v) <= frac(M^2, alpha) sigma_W norm(v-w). $
对称情形中，相应常数分别改为 $M sqrt(M/alpha)$ 与 $M sigma_W sqrt(M/alpha)$。
]

对未必强制的有界半双线性形式 $A$，若存在 $gamma>0$ 使 $gamma norm(u) <= norm(A u)$ 对所有 $u$ 成立，称其满足试验下确界条件；若 $A u v=0$ 对所有 $u$ 蕴含 $v=0$，称其伴随非退化。由此得到非对称与鞍点问题的基本稳定性。

#theorem[Babuška–Céa 与 Schatz 吸收][
在实或复 Hilbert 空间上，试验下确界条件与伴随非退化性保证 $A$ 的 Riesz 算子是连续线性同构，故 $A u = phi$ 对每个连续共轭线性泛函 $phi$ 有唯一解。对有限维子空间 $W$，离散下确界稳定蕴含离散解唯一；若 $u_h in W$ 满足 $A(u-u_h)w_h=0$，则
$ norm(u-u_h) <= (1 + frac(M, gamma)) op("inf")_(w_h in W) norm(u-w_h), $
且非平凡空间中常数 $1+M/gamma$ 可改进为 $M/gamma$。若 $A$ 满足 Gårding 不等式
$ C_0 norm(w)^2 <= op("Re") A(w,w) + beta norm(J w)^2, $
并在 $W$ 上可吸收 $beta norm(J w)^2 <= theta C_0 norm(w)^2$（$theta<1$），则相应误差以 $frac(M,(1-theta)C_0)$ 乘逼近距离为上界。
]

逼近阶本身由多项式再生与 Bramble–Hilbert 引理给出。设线性映射 $iota,T$ 在某个多项式子空间 $P$ 上相等，且分别在范数意义下有界，常数记为 $C_iota,C_T$，则对 $p in P$，
$ norm(iota v - T v) <= (C_iota+C_T) norm(v-p), $
从而得到用商距离或导数表示的逼近估计。一维情形可具体写为如下结论。

#theorem[Bramble–Hilbert 与一维线性插值][
设 $[a,b]$ 上的分片线性插值为 $I u$，$u in C^2$，记 $h=b-a$。则局部误差满足
$ integral_a^b ((I u)'(x)-u'(x))^2 dif x <= h^2 integral_a^b (u''(x))^2 dif x, $
$ integral_a^b (I u(x)-u(x))^2 dif x <= h^4 integral_a^b (u''(x))^2 dif x. $
以步长 $h_N=(b-a)/N$ 均分区间并作分片线性插值，单元求和后仍给出 $O(h_N^2)$ 的 $H^1$ 平方估计；当 $u(a)=u(b)=0$ 时，整体 $L^2$ 误差平方不超过 $h_N^4 integral_a^b (u'')^2 dif x$。高维单纯形上的相应结论由 Bos 唯一可解性保证。
]

#theorem[阈值标记、Dörfler 判据与误差抵消][
设有限网格 $T$ 上指标 $eta_K in bb(R)$，$eta_"max"(T)=op("max")_(K in T) eta_K$（空集时为 $0$）。全局阈值标记取
$ M_gamma = lr(\{ K in T | gamma eta_"max"(T) < eta_K \}). $
在非负指标且 $0<=gamma<1$ 时，$M_gamma$ 是 Dörfler 意义下的块标记，可取代参数 $1/(1+(abs(T)-1)gamma^2)$，特别可取 $1/abs(T)$；对每个 $theta<=1$，极小基数的 Dörfler 标记子集存在。又若误差项 $e_K$ 同时含正负项，则
$ abs(sum_(K in T) e_K) + 2 op("min")(e^+, -e^-) <= sum_(K in T) abs(e_K), $
其中 $e^+,e^-$ 分别为正、负项中的代表；等号成立当且仅当所有 $e_K$ 同号。因此阈值标记既要控制总量，也应避免全局最大值造成子区域饥饿。
]

最后讨论离散极值原理。若有限方阵 $A$ 可逆且 $A^(-1)$ 逐项非负，则称 $A$ 为单调矩阵。此时 $A y=F$ 与 $F<=0$ 推出 $y<=0$；若基函数 $phi_i>=0$，便有
$ op("sup")_(x in s) sum_i y_i phi_i(x) <= 0. $
非奇异 M 矩阵恰为 Z 矩阵与单调矩阵的交，Stieltjes 矩阵必为单调矩阵，因而上述原理成立。

#theorem[离散极值原理与 Strang–Fix 条件][
实方阵中，非奇异 M 矩阵与单调 Z 矩阵等价；对称正定的 Z 矩阵及 Stieltjes 矩阵均满足上段所述比较原理。对三角形相邻角 $alpha,beta in (0,pi)$，余切恒等式给出
$ op("cot") alpha + op("cot") beta = frac(op("sin")(alpha+beta), op("sin") alpha op("sin") beta), $
故 $-(1/2)(op("cot") alpha+op("cot") beta)<=0$ 当且仅当 $alpha+beta<=pi$；这正是保证二维刚度矩阵非对角元非正的 Strang–Fix 判据。该条件允许个别钝角，但要求相邻角之和不超过平角。
]

这些工具也适用于自适应加密：三维四面体红绿加密每步改变节点数满足 $3 abs(V_"changed") <= 2 abs(E_"mid")$，累计平滑节点数不超过 $(5 abs(V_J)-2 abs(V_0))/3$；而 Oswald 节点平均在形状正则网格上给出协调的 $L^2$ 与 $H^1$ 误差估计。

== 有限元空间与 Sobolev 离散估计

设 $M$ 为实向量空间，$P <= M$。线性泛函族 $σ=(σ_i)_(i in I)$ 在 $P$ 上单可解，指节点求值映射
$ Phi_(P,σ): P -> bb(R)^I, quad p |-> (σ_i(p))_(i in I) $
是线性同构。有限时，对偶节点基由 $σ_i(θ_j)=δ_(i j)$ 刻画，节点插值为
$ cal(I)_(P,σ)(v)=sum_(i in I) σ_i(v) θ_i. $
该性质沿线性同构拉回不变；当 $|I|=op("dim") P$ 时，单可解等价于核条件 $σ_i(p)=0$（$forall i$）推出 $p=0$。

对 $d,k$，令
$ Lambda_(d,k)=lr(\{ α in bb(N)^d | sum_(j=1)^d α_j <= k \}), quad |Lambda_(d,k)|=binom(d+k,k), $
并记松弛坐标 $α_d=k-sum_(j=1)^d α_j$。在 $d$ 维仿射单纯形 $S$ 上，以重心权 $(α_1/k,...,α_d/k,α_d/k)$ 取格点 $x_(S,α)$；$k=0$ 时取重心。这些节点构成单纯形 Lagrange 元的 Ciarlet 节点系统。

#theorem[Nicolaides--Ciarlet 单可解性][设 $S$ 为 $d$ 维仿射单纯形。对每个 $k$，点值泛函族 $p |-> p(x_(S,α))$（$α in Lambda_(d,k)$）在总次数不超过 $k$ 的多元多项式空间上单可解。于是存在 Lagrange 基 $ℓ_α$ 满足 $ℓ_α(x_β)=δ_(α β)$，且每个 $p$ 有展开
$ p=sum_(α in Lambda_(d,k)) p(x_(S,α)) ℓ_α, quad sum_(α in Lambda_(d,k)) ℓ_α=1. $]
#proof[关键是把整数格点上的 Newton--Lagrange 多项式按松弛坐标逐个构造；它们在 $Lambda_(d,k)$ 上具有 Delta 性。向参考单纯形作缩放 $x |-> k x$，再经仿射变换搬到 $S$，即得 $ℓ_α$，次数仍不超过 $k$。节点数与多项式空间维数同为 $binom(d+k,k)$，核判据给出单可解，展开式与单位分解随即成立。平面 $P_1$ 中三点不共线时成功，而共线或重合节点失败，说明仿射独立性不可省。]

单纯形的几何与插值常数由形状正则性控制。记重心坐标为 $λ_i$，高度 $h_i=norm(∇λ_i)^(-1)$，外单位法向 $ν_i=-h_i ∇λ_i$，内切半径 $ρ_T=(sum_i norm(∇λ_i))^(-1)$；后者的内切球是 $T$ 内最大的球。若 $op("diam") T <= σ ρ_T$，称 $T$ 为 $σ$-形状正则。此时有分片 Gauss--Green 公式以及分片多项式迹估计：在单面 $F_i$ 上，$h_i integral_(F_i) p^2 <= C_(tr)(d,k,σ) integral_T p^2$，任意边界面上的同类估计也成立，常数仅依赖 $d,k,σ$。

#theorem[向量 $H^1_0$ 散度、旋度与梯度恒等式][设 $Ω subset bb(R)^d$ 为任意开集，$u=(u_1,...,u_d)$ 且 $u_i in W_0^(1,2)(Ω)$。则
$ norm(op("div") u)_(L^2(Ω))^2 + 1/2 sum_(i,j=1)^d norm(partial_j u_i - partial_i u_j)_(L^2(Ω))^2 = sum_(i=1)^d norm(∇u_i)_(L^2(Ω))^2. $
特别地，$norm(op("div") u)_(L^2(Ω)) <= (sum_i norm(∇u_i)_(L^2(Ω))^2)^(1/2)$。]

#proof[对紧支光滑函数连续两次分部积分，得交叉项对称性 $integral_Ω (partial_j u_i)(partial_i u_j)=integral_Ω (partial_i u_i)(partial_j u_j)$，对 $W_0^(1,2)$ 用紧支光滑函数逼近即可，边界项消失。展开右端并汇总交叉项，即得到左端恒等式。该论证不要求边界正则性或 $Ω$ 有界。]

上述 $H^1_0$ 条件不可省：在单位方形 $(0,1)^2$ 上取径向场 $u(x)=(x_0,x_1)$，其梯度范数为 $sqrt(2)$，而散度范数为 $2$，故无零边迹条件时相应不等式失效。

在间断分片场上取体积内积 $(u,v)_h$ 与范数。给定面的法向通量 $β_n$，上风迹 $hat(v)$ 在 $β_n >= 0$ 时取内侧值、在 $β_n<0$ 时取外侧值，下风迹则相反。内部面两侧通量相反时，$β_n hat(v)$ 单值；张量跳跃记为 $V_F=v_1 ⊗ n_1+v_2 ⊗ n_2$，当 $n_2=-n_1$ 为单位法向时，Frobenius 范数满足 $norm(V_F)_"F"^2=norm(v_1-v_2)^2$，边界面上为 $norm(v ⊗ n)_"F"^2=norm(v)^2$。

#theorem[迎风积分分部恒等式][记 $|v|_β$ 为由各面通量正负部定义的上风跳跃半范数。对任意分片向量场 $v$，
$ (v ⊗ β, ∇v)_h - lr(chevron.l (β dot n) hat(v), v chevron.r)_h = -1/2 |v|_β^2. $
等价地，$-(v ⊗ β, ∇v)_h+lr(chevron.l (β dot n) hat(v), v chevron.r)_h=1/2 |v|_β^2$。当逐面通量取为空间变化的平方根算子 $P_F^±=(β dot n_F)_±^(1/2)$ 时，同一恒等式成立，右端为相应的算子通量跳跃半范数平方；该半范数满足三角不等式。]

#proof[逐面按 $β_n$ 的正负验证恒等式
$ 1/2 β_n (norm(v_1)^2-norm(v_2)^2) - β_n(lr(chevron.l hat(v)_1, v_1 chevron.r)-lr(chevron.l hat(v)_2, v_2 chevron.r)) = -1/2 abs(β_n) norm(v_1-v_2)^2. $
内部面两侧通量相反，相加时体积项按方向配对，而上风迹单值，只留下跳跃平方；边界面取外部入流迹为零，得到同一形式。对变系数平方根通量算子，按正负部展开后逐面结论不变。]

离散复形方面，单纯复形的面向量 $(V,E,F,T)$ 的欧拉示性数为 $χ=V-E+F-T$，重心细分保持 $χ$；定向关联矩阵满足 $partial^2=0$。三维 Whitney 形式
$ W_(p q)=λ_p ∇λ_q-λ_q ∇λ_p, quad W_(p q r)=2(lr(λ_p ∇λ_q times ∇λ_r+λ_q ∇λ_r times ∇λ_p+λ_r ∇λ_p times ∇λ_q)) $
满足 $op("curl") W_(p q)=2 ∇λ_p times ∇λ_q$，并有梯度重现、旋度展开和双正交线性无关性。离散余链复形满足 $D_2 D_1=0$，故 $op("Div")_0=op("im") D_1 subset op("ker") D_2$，参考四面体上 $op("dim") op("Div")_0=3$。一维均匀网格上 $M_Q=h I$、$M_Q D=δ$，离散 Hodge 拉普拉斯 $L=δ M_V^(-1) δ^T$ 对称正定，并具有离散 Poincaré 不等式及分片常数 $P_0$ 与连续 $P_1$ 对的离散 inf-sup 稳定性。

均匀 $N times N$ 对角三角剖分将 $(0,1)^2$ 分成 $2N^2$ 个三角形，网宽为 $sqrt(2)/N$，是协调剖分且随 $N$ 增大而加密；二倍加密时，协调 Lagrange 空间、Taylor--Hood 速度空间 $V_h$（连续分片二次）、压力空间 $Q_h$（连续分片一次）及零均值压力子空间均嵌套。一维均匀 $P_1$ 子空间 $V_N$ 上，离散 Dirichlet 拉普拉斯 $Lambda_N$ 对称正定，并满足
$ pi^2 norm(u)^2 <= lr(chevron.l Lambda_N u, u chevron.r) <= 12(N+1)^2 norm(u)^2, $
其 Ritz 解满足 $norm(Lambda_N^(-1) P_N w - Lambda^(-1) w) <= (N+1)^(-2) norm(w)$。在形状正则单纯形上，顶点 $P^1$ 插值的各向异性 $W^(1,infinity)$ 误差为
$ norm(∇(u-I_T u))_infinity <= C (h_T^2 / bar(h)_T) norm(D^2 u)_infinity, $
高阶 Bramble--Hilbert 估计给出相应的 $H^m$ 逼近；单元泡 $b_T=product_i λ_i$ 与面泡 $b_(T,i)=product_(j != i) λ_j$ 及其沿法向常值延拓提供边界迹的稳定构造，常数只依赖形状正则参数。

== 非匹配矩形网格上的增强速度有限元与梯度恢复

设 $Omega subset bb(R)^(n+1)$ 为开超矩形，渗透张量 $K$ 对称、可测，且对几乎处处的 $x in Omega$ 与所有 $xi$ 满足
$ 0 < k_(min) abs(xi)^2 <= xi^T K(x) xi <= k_(max) abs(xi)^2 . $
则 $K(x)^(-1)$ 逐点存在且对称，二次型界反向，并诱导 $L^2(Omega; bb(R)^(n+1))$ 上一个有界、对称、强制的逆渗透算子，其范数不超过 $k_(min)^(-1)$，强制常数为 $k_(max)^(-1)$。

#definition[非匹配网格与增强速度空间][
取 $Omega$ 的非匹配轴对齐超矩形网格 $cal(T)_h$：每个单元均为开超矩形，每个面被分成有限个开子面；若某单元至少一个面的子面数大于 $1$，称其为界面单元，所有界面单元之并记为 $Omega^*$。记 $W_h$ 为单元示性函数张成的分片常数空间，$Pi_h$ 为 $L^2(Omega)$ 到 $W_h$ 的正交投影。每个子面上取一个法向通量自由度，要求相邻单元在共享子面上的通量相配；由这些自由度重构的分片向量场组成增强速度空间 $V_h$。对 $u_h in V_h$，其离散散度记作 $op("div") u_h$。
]

#proposition[压力投影与外部正交性][
对任意 $q in W_h$ 有 $(p - Pi_h p, q)_Omega = 0$，且 $Pi_h p$ 在每个单元上等于 $p$ 的单元平均。若 $p$ 在每个闭单元上连续可微而允许跨面跳跃，则
$ norm(p - Pi_h p)_(L^2(Omega)) <= h norm("grad" p)_(L^2(Omega)) , $
界面层 $Omega^*$ 上也有相应的 $L^2$ 估计；此外对任意 $u_h in V_h$，
$ (p - Pi_h p, op("div") u_h)_(Omega without Omega^*) = 0 . $
]

#theorem[增强速度投影的相容性][
设 $q$ 为分片 $C^1$ 向量场。在每个子面上令投影 $Pi^* q$ 的法向通量自由度等于 $q$ 在该子面上法向分量的平均值，再重构为 $V_h$ 中的向量场。则 $Pi^* q$ 满足法向通量相配，并在每个单元 $T$ 上保持散度总量：
$ integral_T op("div")(Pi^* q) dif x = integral_T op("div") q dif x . $
对任意 $w in W_h$ 有离散散度交换关系 $(op("div")(Pi^* q - q), w)_Omega = 0$，且
$ norm(q - Pi^* q)_(L^2(Omega)) <= 4 h lr( sum_(i,j) integral_Omega (partial_j q_i)^2 dif x )^(1/2) . $
]

一维参考元取等距单元上次数为 $k$ 的 Gauss–Lobatto–Legendre 节点，集中权重由各单元权重组装。节点严格递增，权重严格为正；参考 Lagrange 刚度矩阵对称半正定，由于被积函数次数不超过 $2k-2$，Gauss–Lobatto 求积对该刚度矩阵精确，两端耦合为 $(-1)^k 2/(k(k+1))$。将一维基函数作张量积，便得到超矩形上的 $Q_r$ 连续元与全局 $H^1$ 协调插值。

#definition[节点保持的梯度恢复][
设网格为每方向有 $M_k$ 个单元的等距笛卡尔超矩形剖分，次数 $r >= 1$。对每个粗顶点 $v$，取含该顶点的 $2^d$ 个相邻单元并在边界处向内平移，作为顶点片；在片上节点值处作 $Q_(r+1)$ 离散最小二乘拟合，记所得多项式为 $p_v[u]$。在网格节点 $z_i$ 处定义
$ (G_h u)(z_i) = sum_v w_(i v) "grad" p_v[u](z_i) , $
其中 $w_(i v)$ 为张量积多线性重心权；再用 Lagrange 基函数在单元间延拓，得到全局恢复梯度 $G_h u$。
]

#theorem[恢复梯度的保持性、有界性与相容性][
恢复算子 $G_h$ 线性。若 $p$ 为总次数不超过 $r+1$ 的多项式，则
$ G_h(I_h^r p) = "grad" p ; $
对几乎处处等于此类多项式的 $H^1$ 函数，在 $L^2$ 意义下仍有相应的保持性。单元超片的重叠重数不超过 $3^d$，因而在一致长宽比有界网格上，$G_h$ 的 $L^2$ 到 $H^1$ 范数一致有界。对 $u in C^(r+2)$、满足 $d < 2(r+2)$ 的 $u in H^(r+2)$ 以及 $u in W^(r+2,infinity)$，离散恢复与真实梯度之误差达到最优阶
$ O(h^(r+1)) , $
其中 $h$ 为全局最大网格尺寸。
]

#example[二维精确性与尖锐性][
在 $(0,1)^2$ 上每方向取两个单元并令 $r=1$。对 $q(x) = x_0^2 + x_0 x_1 + x_1^2 in P_2$，有 $G_h(I_h^1 q) = "grad" q$ 处处成立；而对 $x_0^3 in.not P_2$，恢复在 $x=0$ 处失效且误差严格为正。若改用每方向 $K$ 个均匀单元，则该误差按 $K^(-2)$ 衰减，表明阶数 $r+1=2$ 不可提高。
]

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

== 鞍点变分原理与单纯形离散

设 $U,V,Q,H$ 为实 Hilbert 空间，$B:U times V -> bb(R)$ 为连续双线性形式。

#definition[试验 inf–sup 条件][若存在 $β>0$，使对一切 $u in U$ 有
$ β norm(u) <= op("sup")_(v != 0) abs(B(u,v))/norm(v), $
则称 $B$ 满足试验 inf–sup 条件。若 $B(u,v)=0$ 对一切 $u$ 成立必推出 $v=0$，则称 $B$ 伴随非退化。其 inf–sup 常数为
$ β(B) = op("inf")_(u != 0) norm(B u)/norm(u). $
]

对偶范数等于在闭单位球上的上确界，故上述条件也可用闭单位球刻画。

#theorem[Nečas–Babuška 同构定理][连续双线性形式 $B:U times V -> bb(R)$ 诱导 $U$ 到 $V'$ 的可逆有界算子，当且仅当它满足试验 inf–sup 条件且伴随非退化。此时对每个 $ell in V'$，方程 $B(u,v)=ell(v)$（$forall v in V$）有唯一解 $u$，并满足 $norm(u) <= norm(ell)/β$，且逆算子范数不超过 $β^(-1)$。]

有限维且两空间维数相等时，试验条件自动蕴含可逆性与伴随非退化。双线性形式 $x_0 y_0-x_1 y_1$ 表明 inf–sup 稳定性不要求强制性，而退化秩一形式 $x_0y_0$ 不满足该条件。若 $B$ 对称，则试验条件自动推出伴随非退化；此外，$B$ 在核正交补上的试验常数等于转置形式在其核正交补上的对偶常数。

#theorem[Brezzi 鞍点定理][设 $a:V times V -> bb(R)$ 与 $b:V times Q -> bb(R)$ 连续，$a$ 在 $op("ker") b$ 上以 $α>0$ 强制，且 $b$ 的转置满足常数为 $β>0$ 的 inf–sup 条件。则对任意 $f in V'$、$g in Q'$，鞍点方程
$ a(u,v)+b(v,p)=f(v), quad b(u,q)=g(q) quad (v in V, q in Q) $
有唯一解 $(u,p)$，并有尖锐估计
$ norm(u) <= frac(1,α) norm(f) + frac(1,β) lr((1+frac(norm(a),α))) norm(g), $
$ norm(p) <= frac(1,β) lr((1+frac(norm(a),α))) norm(f) + frac(norm(a),β^2) lr((1+frac(norm(a),α))) norm(g). $
]

离散情形以约束核上的强制常数和离散 LBB 常数取代上述假设，即得 Brezzi–Falk 的原始变量与乘子拟最优误差界；若离散约束核包含于连续约束核，原始误差与乘子完全解耦。对称扰动系统
$ G((w,u),(w',u'))=a(w,w')+b(u,w')+b(u',w)-κ d(u,u') $
在相应的强制与约束稳定性假设下有唯一解，其分量估计关于充分大的 $κ$ 一致；若 $op("ker") b inter op("ker") d$ 非零，则唯一性可能失效。

#theorem[Petrov–Galerkin 拟最优性][设闭子空间 $U_h subset U$、$V_h subset V$ 上 $B$ 满足常数为 $β_h>0$ 的离散试验 inf–sup 条件。则对每个 $z in U$，存在唯一 $P_h z in U_h$，使 $B(P_h z,v_h)=B(z,v_h)$ 对一切 $v_h in V_h$ 成立；当 $abs(B(z,v)) <= M norm(z) norm(v)$ 时，
$ norm(z-P_h z) <= lr((1+M/β_h)) op("inf")_(w_h in U_h) norm(z-w_h). $
]

若存在有界投影算子将 $V$ 映入 $V_h$ 并保持测试泛函，则上述离散稳定性自动成立，此即 Fortin 判据。对相容混合问题 $B v=F$，用 Riesz 表示将 $B$ 视为 $V -> Q$；当 $F$ 在 $op("ker") B$ 上为零时，解唯一且满足 $norm(u) <= norm(F)/m$。在满足离散 LBB 条件的闭子空间上，鞍点最小二乘离散有唯一解，并具有由离散 LBB 常数与连续性常数控制的尖锐双侧误差界。

在测度空间上，集合均值最小化 $L^2$ 偏差，方差满足勾股分解，且双积分方差等于 $2μ(S)$ 乘中心化方差。由此得到一维 Friedrichs 与 Poincaré–Wirtinger 不等式；在乘积棱柱 $K_t times K_x$ 上总方差正交分解为时间积分空间方差与时间方差之和，并得到各向异性及加权检验函数的抛物 Poincaré 估计。相应的 $H^(1/2)$ 型估计以时间分数阶半范数控制总方差，重叠小块则借交集测度给出方差粘合。

#definition[Kuhn 分片仿射插值][在标准概率单纯形
$ cal(P)_(m+1) = lr(\{ μ in bb(R)^(m+1) | μ_i >= 0, sum_i μ_i = 1 \}) $
上取分辨率 $J>=1$ 的 Kuhn 格剖分。每个网格单形的边长为 $sqrt(2)/J$，直径不超过 $sqrt(m+1)/J$。给定节点值 $g$，在每个单形上用重心坐标作仿射延拓，得到分片仿射插值 $cal(I)_J g$。]

该剖分覆盖标准单纯形，任意共享面上的延拓一致；插值满足节点精确性，并在线性函数与仿射函数上精确再现。三角形上的望远镜式公式给出每个单元上的显式仿射表达。在非退化 $d$-单纯形上，以 Ciarlet 形状正则性控制仿射坐标及其 Jacobian，结合 Poincaré–Wirtinger、迹不等式、多项式逆不等式与均值零多项式的上确界界，即得到单纯形上 $L^2$ 正交投影的稳定性及 $W^(k+1,infinity)$ 逼近估计。区间上的一维多项式 $H^1 -> L^2$ 逆不等式、Slobodeckij 插值、分段多项式分数阶逆不等式以及 Binev–DeVore 加密树叶界，为自适应加密提供定量工具。

对基函数族 $φ_i$，Galerkin 刚度矩阵与 Gram 质量矩阵分别定义为 $K_(i j)=a(φ_j,φ_i)$ 与 $M_(i j)=lr(chevron.l ι φ_j, ι φ_i chevron.r)$。在线性无关以及相应强制、单射条件下二者均对称正定；利用子空间 Poincaré 不等式、离散逆不等式与质量矩阵框架界，可得最小、最大特征值的两侧界，进而控制谱条件数。合同预处理 $R^T K R$ 若满足 $γ_min norm(y)^2 <= y^T R^T K R y <= γ_max norm(y)^2$，则其谱条件数不超过 $γ_max/γ_min$。

#theorem[一维 $P_1$ 刚度矩阵的精确谱][在 $[0,1]$ 上取步长 $h=1/(m+1)$ 的均匀网格与齐次 Dirichlet 条件。离散正弦模态
$ v^((k))_j = sin(((j+1)(k+1)π)/(m+1)) $
是刚度矩阵与质量矩阵的共同特征向量，三对角模板的特征值为 $4 sin^2(((k+1)π)/(2(m+1)))$。质量矩阵条件数满足 $κ_2(M)<=3$，且成立离散 $H^1$–$L^2$ 逆不等式
$ c^T K c <= frac(12,h^2) c^T M c. $
刚度矩阵的精确条件数为 $κ_2(K)=cot^2(π h/2)$，从而
$ frac(4,π^2 h^2)-1 <= κ_2(K) <= frac(1,h^2), $
即条件数严格按 $Theta(h^(-2))$ 增长。]

== 有限体积离散、界面通量与高分辨率重构

#definition[单元平均与守恒更新][
设一维网格的界面坐标为 $x_(j+1/2)$，单元 $I_j=[x_(j-1/2),x_(j+1/2)]$ 的宽度为 $h_j$。函数 $u$ 的单元平均为
$ overline(u)_j = frac(1,h_j) integral_(x_(j-1/2))^(x_(j+1/2)) u(x) dif x . $
给定界面数值通量 $F_(j+1/2)$，守恒更新写作
$ u_j^(n+1)=u_j^n - frac(Delta t,h_j)(F_(j+1/2)^n-F_(j-1/2)^n). $
二维笛卡尔网格、非均匀网格及移动网格使用相同的通量差形式；单元宽度随时间变化时，新时间层以新宽度加权。
]

#theorem[离散守恒][
在任意有限区间 $[j_-,j_+]$ 上，
$ sum_(j=j_-)^(j_+) h_j u_j^(n+1) = sum_(j=j_-)^(j_+) h_j u_j^n - Delta t (F_(j_+ + 1/2)^n - F_(j_- - 1/2)^n). $
故两端界面通量相等时总质量严格守恒。二维矩形区域上先后对两个方向作望远镜求和，得到完全相同的二维守恒恒等式。
]

界面通量由 Riemann 问题近似求解。对一维标量通量 $f$，Godunov 通量取区间极值；HLL 采用两波中间通量；HLLC 增加接触波；系统情形的 Roe 矩阵需满足双曲性、对角一致性与跳跃守恒。记 $f_L=f(u_L)$，$f_R=f(u_R)$。

#definition[Riemann 数值通量][
Godunov 通量为
$ f^"G"(u_L,u_R)=cases(inf_(u in [u_L,u_R]) f(u) & "若" u_L <= u_R, sup_(u in [u_R,u_L]) f(u) & "若" u_L > u_R). $
当 $s_L != s_R$ 时，HLL 的中间通量为
$ F_*^"HLL" = frac(s_R f_L - s_L f_R + s_L s_R (u_R-u_L), s_R-s_L), $
完整通量依 $s_L,s_R$ 的符号在 $f_L,F_*^"HLL"$ 与 $f_R$ 之间选取。对系统，Roe 矩阵 $A(u_L,u_R)$ 要求可实对角化、$A(u,u)=f'(u)$，并满足
$ A(u_L,u_R)(u_R-u_L)=f(u_R)-f(u_L). $
]

这些通量均相容且具有反射反对称性；Roe 通量满足性质 U，并在所有 Roe 波速同号时退化为迎风通量，其波速可用 Harten–Hyman 阈值修正。Godunov 格式在 CFL 条件 $K Delta t <= Delta x$ 下保持不变区间与总变差有界，周期网格上严格保持总质量；HLL 的中间状态在次声波情形是左右状态的凸组合，因而保持不变区间。

高分辨率重构以模板选择抑制振荡。对等距单元平均 $v_j$，$Delta^r v_j$ 为从 $j$ 出发的 $r$ 阶前向差分。贪心 ENO 从 $s=i$ 开始，每步比较 $abs(Delta^r v_(s-1))$ 与 $abs(Delta^r v_s)$，选择较小者并相应移动左端点；经 $k-1$ 步得 $s_i^(k)<=i$，且 $s_i^(k)<=s_(i+1)^(k)$。在节点 $s-1/2, ..., s+k-1/2$ 上作 Newton 插值 $Q_(s,k)$，令 $P_(s,k)=Q'_(s,k)$，并记界面跳跃
$ J_i^k = P_(s_(i+1)^(k),k)(x_(i+1/2)) - P_(s_i^k,k)(x_(i+1/2)). $

#theorem[ENO 保号性][
对 $1 <= k <= 4$，上述重构在每个模板单元上的积分恢复相应的 $v_j$，并且
$ 0 <= J_i^k (v_(i+1)-v_i). $
因此 ENO 重构在界面处产生的跳跃不改变相邻单元平均差的方向。
]

WENO、WENO-Z 与 TENO 以光滑度指标对模板加权；归一化权构成单位分解，光滑区恢复线性最优组合，并且常状态与线性守恒泛函保持不变。斜率限制器方面，minmod 及其三参数推广、广义 $theta$ 限制器和 van Albada 限制器均具有对称性、正齐次性与收缩界；在 $0<=theta<=2$ 时保持相邻单元区间，$theta>2$ 时可越界。特征变量逐分量限制在矩阵互逆时保持单元平均和常状态。

#theorem[Godunov 阶障碍][
设线性有限模板格式
$ (L u)_j = sum_(l in C) w_l u_(j+l) . $
若它满足 $sum w_l=1$、$sum l w_l=-nu$、$sum l^2 w_l=nu^2$ 而二阶精确，且单调（等价于所有 $w_l >= 0$），则 Courant 数 $nu$ 必为整数。对一致格式，单调性等价于在总变差有界数据上的保总变差性，故同样的结论对保总变差且二阶精确的线性格式成立。于是任何 $0<nu<1$ 都不存在这样的线性格式。
]

对守恒律的熵对 $(eta,Q)$，设 $w=eta'$，$F=Q'$。Tadmor 数值熵通量由熵变量与两点熵稳定通量配对给出；称两个相容两点通量 $(f_D,F_D)$ 构成单元熵耗散对，若它们满足相应的半单元熵不等式。Tadmor 判据把熵稳定性等价地转化为存在配对熵通量；Osher 标量 Godunov 通量提升到向量状态后给出这样的对，Lax–Friedrichs 通量在适当黏性界下亦然，LeFloch–Mercier–Rohde 的 $2p$ 点组合在权满足相应矩条件时保持一致性与半离散熵守恒。

在几何一侧，平面三角形的重心对偶盒边界上两条线段的长度加权外法向量之和等于 $-abs(T) nabla lambda_i$，由此得到单元通量与有限元积分的等价；多边形剖分上可用局部 $L^1$ 振荡估计控制单元平均误差。弱解定义则由对任意紧支撑 $C^1$ 检验函数的分布恒等式给出，并包含经典解到弱解的相容性。

== 有限体积离散中的保正限制、格子动理学与对偶网格

#definition[Zhang–Shu 保正限制][
设 $overline{u}, ε, m in RR$ 分别为单元平均、目标下界与单元最小值，定义缩放因子
$ θ(overline{u}, ε, m) = cases(1 & "若" ε <= m, min(1, frac(abs(overline{u} - ε), abs(overline{u} - m))) & "若" ε > m) . $
对实向量空间中的状态 $u$ 与常值方向 $c_1$，受限状态取
$ cal(L)_θ(u) = θ u + (1 - θ) overline(u) c_1 . $
]

#theorem[保正性与守恒重映射][
若 $ε <= overline{u}$ 且 $m <= u$，则 $cal(L)_θ(u) >= ε$；把 $ε$ 换为负的上界参数可得上界保持。非负权重的加权平均不小于最小值，因而子单元求积也保持下界。设有限可测分划 $lr(\{I_i\})$ 与 $lr(\{J_j\})$ 在忽略零测集后覆盖同一区域 $Ω$，且目标单元互不相交，定义重映射平均
$ overline{u}_J = frac(1, μ(J)) ∑_i integral_(I_i inter J) "uHat"_i dif μ . $
当各源单元的子场积分等于原场积分时，总质量与单元平均守恒；若每个交集上的平均不低于 $ε$，则 $overline{u}_J >= ε$。常数场与给定可积场均被精确保持。
]

格子玻尔兹曼方法以有限速度求积模板 $(c_i,w_i)$ 表示离散速度空间：权重归一化、一阶矩为零、二阶矩为 $δ_(α β)/3$，并满足四阶各向同性矩条件；张量积逐分量拼接速度并相乘权重。标准 D1Q3、D2Q9、D3Q19 及其三重张量积 D3Q27 均满足这些条件。给定密度 $ρ$、速度 $u$ 与温度 $T$，流体和热局部平衡分别取
$ f_i^("eq") = w_i lr(ρ + 3 lr(chevron.l c_i, u chevron.r) + frac(9,2) lr(chevron.l c_i, u chevron.r)^2 - frac(3,2) norm(u)^2), $
$ g_i^("eq") = w_i T lr(1 + 3 lr(chevron.l c_i, u chevron.r)) . $

#theorem[格子矩与离散波方程][
流体平衡的零、一、二阶矩分别为 $ρ$、$u$ 与 $frac(ρ,3) δ_(α β)+u_α u_β$，热平衡的零、一阶矩为 $T$ 与 $T u$。二维五速波模型取 $e_0=(0,0)$、$e_1=(1,0)$、$e_2=(0,1)$ 及它们的反向，其局部平衡为
$ f_α^("eq") = cases(a_0 u & α = 0, a u + b frac(lr(chevron.l v_α, J chevron.r), 2 c^2) & α != 0) . $
相应零、一、二阶矩为 $(a_0+4a)u$、$b J$ 与 $2a c^2 u δ_(i j)$。当 $b=1$、$a_0+4a=1$ 且权重非负时，BGK 碰撞在 $τ=Δ t / 2$ 下为对合，宏观密度满足二阶离散波方程，物理传播速度为 $c_w=(Δ h / Δ t) sqrt(2a)$。
]

节点中心边基有限体积的关键是对偶面度量。在二维中，记有向边向量 $n(a,b)=(b_1-a_1,a_0-b_0)$，三角形三个外法向有向面积向量之和为零；对顶点 $j$ 及余下顶点 $k,r$，局部中位对偶面满足
$ n_(j k)^E = frac(1,3) lr(n_j^E + frac(1,2)n_r^E) . $
三维以 $n(a,b,c)=frac(1,2)(b-a) times (c-a)$ 为面向量，两个中位对偶三角面共面。

#theorem[单纯形中位对偶度量][
在协调三角或四面体网格上，传统中位对偶面聚合等于面内贡献加边界修正，边界系数二维为 $1/6$、三维为 $1/12$，并关于 $j,k$ 反对称；内边无边界修正。每节点入射面向量之和等于相应边界法向量之半（二维）或三分之一（三维）的负值，内点闭合为零。边聚合与单元聚合给出的对偶面积或体积相等，全网格求和等于网格总有向面积或体积。对仿射通量 $F(x)=F_0+A x$，边中点通量加相应的线性边界求积精确给出控制体散度积分，内点无需边界项。
]

两点通量近似中，面迁移率取上游值：
$ m(ϑ_1,ϑ_2,m_1,m_2) = cases(m_1 & ϑ_2 < ϑ_1, m_2 & ϑ_1 < ϑ_2, frac(m_1+m_2,2) & "其他") , $
通量为 $w m (ϑ_1-ϑ_2)$。设内部导纳非负对称、边界导纳非负，且每个单元经正权路径连到 Dirichlet 边界；离散 Dirichlet 能量为
$ cal(E)(u)=frac(1,2) ∑_(K,L) w_(K L)(u_K-u_L)^2 + ∑_K w_K u_K^2 , $
它强制正定，其线性 Euler–Lagrange 算子给出离散 Green 恒等式与同构。

#theorem[迎风 TPFA 的存在唯一性][
在连通 Dirichlet 导电网中，单边耗散的有界性沿图上路径给出统一压力上下界。非线性迎风质量平衡残差可写成 $γ in [0,1]$ 的仿射同伦，Schaefer 不动点定理给出解的存在性并给出一致先验界；Crandall–Tartar 单调性给出解的唯一性。若没有 Dirichlet 面，则饱和压力下常数解不唯一。
]

#definition[Gauss–Lobatto 插值与界面导数][
在 $[-1/2,1/2]$ 取 $r+1$ 个对称 Gauss–Lobatto–Legendre 节点 $X_k$ 与权重 $w_k$。均匀单元 $K_j$ 上的节点为 $x_(j,k)=x_j+Δ x X_k$，求积取 $Δ x ∑_k w_k v_k$。以节点上的 Lagrange 基 $L_k$ 重构 $∑_k L_k(ξ)v_k$，其中 $ξ=(x-x_j)/Δ x$。在界面 $x_(j+1/2)$ 定义左、右偏导数算子
$ D_j^+ v = frac(1,Δ x) ∑_k L_k'(1/2) v_k, quad D_j^- v = frac(1,Δ x) ∑_k L_k'(-1/2) v_k . $
三点节点为 $-1/2,0,1/2$，四点与五点节点为相应的对称零点；左右偏算子由空间反射相互对应。
]

== 浮点舍入、消去与精确算术

#definition[标准相对舍入][
设 $u >= 0$。若存在实数 $delta$ 使
$ abs(delta) <= u, quad x_hat = x (1 + delta), $
则称 $x_hat$ 为 $x$ 的 $u$-相对舍入，并记作 $op("fl")(x)$。对 $0 <= n u < 1$，定义误差因子
$ gamma_n(u) = frac(n u, 1 - n u), quad gamma(t,u)=frac(t u, 1-t u). $
]

#theorem[乘积扰动与前向误差][
设 $0 <= u$、$n u < 1$，且 $abs(delta_i) <= u$。则
$ abs(product_(i=1)^n (1+delta_i)-1) <= gamma_n(u). $
若从左至右以每步相对误差不超过 $u$ 的舍入计算和与内积，记结果为 $hat S$、$hat P$，则
$ abs(sum_(i=1)^n x_i - hat S) <= gamma_(n-1)(u) sum_(i=1)^n abs(x_i), $
$ abs(sum_(i=1)^n x_i y_i - hat P) <= gamma_n(u) sum_(i=1)^n abs(x_i) abs(y_i). $
又有 $(1+u)^n -1 <= gamma_n(u)$，且它减去 $n u$ 后为 $O(u^2)$。
]
#proof[
关键是把每个因子展开，并以 $(1+u)^n-1$ 控制所有一阶及高阶项；该式不超过 $gamma_n(u)$。求和时第一个加数没有加法误差，其后每步至多引入一个相对误差，故把 $n$ 换成 $n-1$；内积先对每个乘积舍入，再作累加，共 $n$ 层。二项余项由 $(1+u)^n$ 的展开式直接得到。
]

对不全为零的 $a,b$，定义消去比
$ rho(a,b) = frac(abs(a-b), abs(a)+abs(b)), $
并约定 $rho(0,0)=0$。它落在 $[0,1]$ 内，对称且在非零数乘下不变。若 $a != b$、$abs(Delta a) <= eta abs(a)$、$abs(Delta b) <= eta abs(b)$，则减法相对误差满足
$ frac(abs((a+Delta a)-(b+Delta b)-(a-b)), abs(a-b)) <= frac(eta, rho(a,b)). $
对一般乘性扰动，在任一赋范环中有
$ norm((A+Delta A)(B+Delta B)-A B) <= norm(A)norm(Delta B)+norm(Delta A)norm(B)+norm(Delta A)norm(Delta B). $
若 $A B != 0$、$norm(Delta A) <= eta chi_A norm(A)$、$norm(Delta B) <= eta chi_B norm(B)$，右端除以 $norm(A B)$ 即得到含因子 $norm(A)norm(B)/norm(A B)$ 的相对扰动界。

#definition[二进浮点网格与最近偶数舍入][
固定精度 $p>=1$，置 $u_p=2^(-p)$、$epsilon_p=2^(1-p)$。对 $x!=0$ 令
$ e(x)=floor(log_2 abs(x)), quad Delta_p(x)=2^(e(x)+1-p), $
并令 $Delta_p(0)=0$。若 $x=0$，或存在整数 $k,m$ 使
$ 2^(p-1) <= abs(m) < 2^p, quad x = m 2^(k+1-p), $
则称 $x$ 属于精度 $p$ 的二进浮点网格。最近偶数舍入 $op("RN")_p$ 定义为
$ op("RN")_p(x) = Delta_p(x) op("roundEven")(x / Delta_p(x)) quad (x != 0), $
其中 $op("roundEven")$ 取最接近整数，恰在半整数时取偶数。
]

#theorem[舍入界与吸收阈值][
设 $p>=1$。对任意实数 $x$，$op("RN")_p(x)$ 属于二进浮点网格；它等于 $x$ 当且仅当 $x$ 本身在网格上。并且
$ abs(op("RN")_p(x)-x) <= frac(Delta_p(x),2), $
故非零时相对误差不超过 $u_p$。当 $p>=2$ 且 $0<=delta<=u_p$ 时，
$ op("RN")_p(1+delta)=1, $
而 $delta>u_p$ 时严格大于 $1$；$epsilon_p$ 是使 $1+epsilon$ 恰为网格点的最小正数。更一般地，若 $x$ 是位于 $[2^k,2^(k+1))$ 内的网格点且 $0<=epsilon<2^(k-p)$，则 $op("RN")_p(x+epsilon)=x$。
]

#theorem[精确减法与无误差变换][
设 $p>=1$，$x,y$ 为精度 $p$ 的二进浮点数。若 $y/2 <= x <= 2y$，则 $x-y$ 仍在网格上（Sterbenz 定理）。在 $abs(b)<=abs(a)$ 时，令 $s=op("RN")_p(a+b)$、$t=op("RN")_p(b-op("RN")_p(s-a))$，则 $s+t=a+b$；去掉大小次序假设时，六步加减的 TwoSum 仍能恢复精确和。当 $p>=2$ 时，对网格数 $a,b$，其乘积舍入残差 $a b-op("RN")_p(a b)$ 本身是网格数，并可由融合乘加无误差地算出。Kahan 补偿求和进一步消去误差中的 $n u$ 主项，只留下 $O(u)+O(nu^2)$ 量级（在 $n u<=1/2$ 下）。
]

对矩阵，逐元素绝对值具有子加性与子乘性，矩阵乘积的范数误差与上述乘性界同形。内积长度为 $n$ 时，矩阵乘法的 Frobenius 范数误差由 $gamma_n(u) norm(A)_F norm(B)_F$ 控制，谱范数界再乘维数平方根。混合精度中令
$ eta_("mix") = ((1-u_h)^p (1-u_l)^q)^(-1) -1, quad mu_("mix") = p u_h + q u_l. $
由 $p$ 个高精度因子与 $q$ 个低精度因子的有符号相对扰动合成的 $theta$ 满足 $abs(theta)<=eta_("mix")$，且 $eta_("mix")=mu_("mix")+O(u^2)$。

== 插值、核方法与离散恢复

#definition[三次 Hermite 基][令 $tau=(t-t_0)/h$。在 $[0,1]$ 上定义
$ H_(00)(tau)=2 tau^3-3 tau^2+1, quad H_(10)(tau)=tau^3-2 tau^2+tau, $
$ H_(01)(tau)=-2 tau^3+3 tau^2, quad H_(11)(tau)=tau^3-tau^2. $
它们满足 $H_(00)+H_(01)=1$、$H_(01)+H_(10)+H_(11)=tau$、反射对称性以及 $abs(H_(10)(tau))+abs(H_(11)(tau))<=1/4$。给定实赋范空间 $E$ 中的端点值 $x_0,x_1$ 与导数 $v_0,v_1$，两点插值定义为
$ H(t)=H_(00)(tau) x_0+h H_(10)(tau) v_0+H_(01)(tau) x_1+h H_(11)(tau) v_1. $
]

相邻单元在公共端点处同时匹配值与一阶导数时，此构造给出全局 $C^1$ 分片插值；其误差由下面的尖锐余项控制。

#theorem[尖锐 $O(h^4)$ 误差界][设 $h>0$，$f in C^4([t_0,t_0+h],E)$ 且 $norm(f^((4))(s))<=M_4$。则对 $t in [t_0,t_0+h]$，
$ norm(f(t)-H(t))<=frac(M_4 h^4,384). $
常数 $1/384$ 是尖锐的：$f(t)=t^4$ 在 $[0,1]$ 的中点达到等号。]
#proof[标量情形将误差与 $(s-t_0)^2(s-t_0-h)^2$ 作比较，反复应用四重 Rolle 定理，得某个 $xi in (t_0,t_0+h)$ 满足
$ f(t)-H(t)=frac((t-t_0)^2(t-t_0-h)^2,24) f^((4))(xi). $
向量值情形经线性泛函化归为标量情形；取上确界即得所述估计，而四次单项式在中点说明常数不能改进。]

把端点值及一至三阶导数作为八个自由度，可同样构造七次 Hermite 基。均匀网格上的拼接保持函数及其一阶导数连续；在六点 Gauss–Legendre 配置下，缩减的 Dirichlet 配置矩阵具有半带宽 $6$，且当步长非零、配置点互异并落在 $(0,1)$ 内时无条件可逆。配合离散分部积分，Crank–Nicolson 格式给出单步离散 $L^2$ 压缩。

#proposition[张量帽函数与 Smolyak 网格][置 $phi.alt_1(t)=max(1-abs(t),0)$。对有限指标集 $I$，张量帽函数 $product_(i in I)phi.alt_1(y_i)$ 非负且连续；其平移在活动超立方体上构成单位分解并精确复现仿射函数，因此规则网格多线性插值保单调，且对 Lipschitz 函数有一阶误差 $O(Delta x)$。若一维节点族嵌套，则水平 $kappa$ 的 Smolyak 指标集
$ Sigma_(d,kappa)=\{nu in bb(N)^d | sum_(j=1)^d nu_j <= kappa\} $
的基数为 $binom(d+kappa,kappa)$；稀疏网格点数 $N(d,kappa)$ 满足 $N(d,kappa)<=2^kappa binom(d+kappa,kappa)$，并在 $d>=2$、$kappa>=1$ 时严格少于满张量网格。]

一般节点的 Lagrange 插值可用重心形式表示。令 $w_j=(product_(k != j)(x_j-x_k))^(-1)$，则
$ p(t)=frac(sum_(j=0)^n frac(w_j,t-x_j) f_j, sum_(j=0)^n frac(w_j,t-x_j)) $
在每个非节点处给出同一插值多项式，并在 $t=x_j$ 处连续延拓为 $f_j$；即使将权换为任意非零数，节点奇性仍可去。对第一类 Chebyshev 节点，Lebesgue 常数 $Lambda_n$ 满足
$ Lambda_n<=frac(2,pi) log(n+1)+1, $
而 Lebesgue 引理给出 $norm(f-p_n)_infinity <= (1+Lambda_n)E_n(f)$。第二类节点上的重心权则由 Salzer 公式给出。在平面插值中，赋值映射满射等价于节点的 $n$-独立性，双射等价于 $n$-适定性；线分割定理说明，落在次数 $k$ 的代数曲线上的独立节点数至多为 $binom(n+2,2)-binom(n-k+2,2)$。

#definition[径向核与 Wendland 核][称 $W:bb(R) -> bb(R)$ 为截断半径 $h$ 的径向磨光核，若它紧支撑、$C^1$、为偶函数，并在 $abs(r)<h$ 时严格为正、在此范围外恒为零，且满足 $W'(0)=0$。令
$ psi_ell(r)=max(1-abs(r),0)^ell (ell abs(r)+1), quad K_d(x,y)=psi_(floor(d/2)+3)(norm(x-y)). $
$K_d$ 是 $d$ 维 $C^2$ Wendland 核；将相应的五次 Wendland 剖面按极坐标归一化，便得到单位质量的径向核。]

#theorem[核的正定性与再生][上述径向磨光核满足严格正性刻画 $W(r)>0 <=> abs(r)<h$。对可测集 $D$，平滑体积分数
$ Phi_D(x)=integral_D W(norm(x-y)) dif y $
落在 $[0,1]$ 中；当 $D$ 为闭集时，$Phi_D(x)=1$ 当且仅当开球 $B(x,h)$ 包含于 $D$。Wendland 核在维数不超过 $d$ 的实内积空间中严格正定，因而任意互异节点的配置 Gram 矩阵正定；其正则性恰为 $C^2$，一般不属于 $C^3$。此外，归一化 sinc 核 $"sinc"_pi (t)=frac(sin(pi t),pi t)$ 在整数点构成克罗内克增量，并满足再生卷积
$ integral_(bb(R)) "sinc"_pi (t-x) "sinc"_pi (t-y) dif t = "sinc"_pi (x-y). $
]

离散恢复方面，Prony 矩 $h_m=sum_j c_j z_j^m$ 的 Hankel 矩阵分解为 $V^T D V$（$D$ 以权为对角元），故在域上可逆当且仅当节点互异且所有权非零，相应的 Hankel 方程唯一恢复 Prony 系数。多面体网格上的杂交高阶离散则以局部多项式空间和破碎 Sobolev 范数为骨架：$d$ 元 $k$ 次多项式空间的维数为 $binom(d+k,k)$，胞腔误差可按网格尺寸 $h$ 的一致幂次聚合。

== 数值线性代数的分裂迭代、预条件与矩阵逼近

本节讨论有限维线性系统 $A x=b$ 的若干核心算法。标量取 $bb R$ 或 $bb C$；凡只涉及代数恒等式的结论，可在交换环上理解。

#definition[仿射定常迭代与 Aitken 加速][设 $P$ 为实方阵，$c,x^0$ 为实向量，定常仿射迭代由 $x^(p+1)=P x^p+c$ 给出。若 $1-P$ 可逆，则由相邻两次迭代定义一步 Aitken 线性加速
$ a_P(x^p,x^(p+1))=(1-P)^(-1)(x^(p+1)-P x^p). $
]

#theorem[Aitken 精确加速][若 $x^*$ 为 $x mapsto P x+c$ 的不动点且 $1-P$ 可逆，则对任意初值和任意 $p>=0$，有 $a_P(x^p,x^(p+1))=x^*$，不要求 $P$ 的谱半径小于 $1$。]
#proof[令 $e_p=x^p-x^*$。由 $x^(p+1)=P x^p+c$ 与 $x^*=P x^*+c$ 得 $e_(p+1)=P e_p$，因而 $x^(p+1)-P x^p=(1-P)x^*$。左乘 $(1-P)^(-1)$ 即得结论；同一计算给出 $p$ 步误差 $P^p e_0$。]

迭代的误差传播是局部化与预条件的共同主线。给定限制矩阵 $R_i$、局部可逆矩阵 $tilde B_i$ 与整体矩阵 $B$，定义加性 Schwarz 预条件矩阵的逆及其算子
$ B_"as"^(-1)=sum_i R_i^T tilde B_i^(-1) R_i, quad P_"as"=B_"as"^(-1) B. $
若取粗空间限制 $R_0$，记 $F=R_0^T(R_0 B R_0^T)^(-1)R_0$、$G=1-B F$，则平衡两级预条件为 $M_2^"bal"=G^T M_1 G+F$；而降维预条件由 $E=Z^* A Z$、$Q=Z E^(-1)Z^*$、$P_"def"=1-A Q$ 给出。当 $E$ 可逆时，$P_"def"$ 幂等，且 $op("range") P_"def"=op("ker") Z^*$、$op("ker") P_"def"=op("range")(A Z)$；适配预条件 $M^(-1)P_"def"+Q$ 可逆当且仅当 $op("ker") Z^* inter op("range")(M Z)=\{0\}$。将此判据用于重叠子域限制与单位分解，得到优化限制加性 Schwarz 预条件的同一非奇异性条件。

#definition[加性 Schwarz 算子][在由 $B$ 定义的二次型空间中，若投影 $P_i$ 满足变分关系 $b_i(P_i u,w)=a(u,R_i w)$，则称 $R_i P_i$ 为 Schwarz 投影，并令
$ P_"as"=sum_i R_i P_i. $
]

#theorem[两级 Schwarz 条件数界][设稳定分解常数为 $C_0>0$，局部稳定性常数为 $omega$，局部子空间按 $n_c$ 种颜色分组且同色子空间关于 $B$ 正交。若粗空间与局部校正组成两级加性预条件，则对称化算子的谱条件数满足
$ kappa_2(B^(1/2) B_"as"^(-1) B^(1/2)) <= C_0^2 omega (n_c+1). $
]
#proof[抽象能量恒等式表明各 Schwarz 投影关于 $B$ 自伴，加性算子的二次型可分解为局部项之和。Lions 引理给出稳定分解下界 $a(u,u)<=C_0^2 a(P_"as" u,u)$；强化 Cauchy–Schwarz 不等式与颜色分组给出上界 $a(P_"as" u,u)<=omega(n_c+1)a(u,u)$。夹逼所得商即为条件数界。]

带状矩阵的逆与解析函数具有离对角指数衰减。若 $|sigma(i)-sigma(j)|>w$ 时 $A_(i j)=0$，称 $A$ 关于阶段映射 $sigma$ 的带宽为 $w$。

#theorem[带状逆的指数衰减][设 $A$ 为实对称正定矩阵，关于 $sigma$ 带宽为 $w$，且谱包含于 $[a,b]$，其中 $0<a<b$。则存在仅依赖 $w,a,b$ 的常数 $C$ 与 $0<rho<1$，使
$ abs((A^(-1))_(i j)) <= C rho^(abs(sigma(i)-sigma(j))). $
对带状 Hermitian 矩阵的解析函数，也有由 Bernstein 椭圆上的 Chebyshev 逼近给出的同类估计。]
#proof[先用仿射变换把谱区间映到 $[-1,1]$，在 Bernstein 椭圆上对函数 $x^(-1)$ 作 Chebyshev 截断；椭圆参数由谱上下界决定，系数按几何级数衰减。再乘回带宽为 $w$ 的矩阵幂并利用其稀疏性，即得离对角估计。]

直接法方面，单位对角下双对角矩阵的逆由降序乘积显式给出；分块下双对角矩阵的行列式为 $op("det") H^m$，其可逆性等价于 $H$ 可逆，逐块前代由 Duhamel 展开描述。对分块 Jacobi、前向 Gauss–Seidel 与对称 Gauss–Seidel 分裂，当所有对角块可逆时，两遍恒等式
$ (1-M_"BGS"^(-1)A)(1-M_"FGS"^(-1)A)=1-M_"SGS"^(-1)A $
成立；周期角点的秩二修正及 Woodbury 公式则把近带状 Sylvester 方程化为若干移位线性方程。

多项式光滑算子将上述迭代统一为残差多项式问题：固定多项式 $p$ 的作用为 $p(M^(-1)A)M^(-1)b$，非定常 Richardson 迭代则由 $x_(t+1)=x_t+omega_t M^(-1)(b-A x_t)$ 给出。记 $T_nu$ 为第一类 Chebyshev 多项式，并令 $mu_t$、$omega_t$ 为区间 $[alpha,beta]$ 上的移位 Chebyshev 根及其倒数。

#theorem[Chebyshev 残差多项式][设 $0<alpha<beta$、$nu>=1$，定义
$ mu_t=frac(alpha+beta,2)-frac(beta-alpha,2) cos(frac((2t+1)pi,2nu)), quad omega_t=mu_t^(-1). $
则中心化残差多项式 $r_nu$（满足 $r_nu(0)=1$、$deg r_nu=nu$）有因式分解
$ r_nu(X)=product_(t=0)^(nu-1)(1-omega_t X), $
且对所有 $mu in [alpha,beta]$，
$ abs(r_nu(mu)) <= T_nu(frac(beta+alpha,beta-alpha))^(-1). $
相应的 $nu$ 步非定常 Richardson 迭代误差恰为 $r_nu(M^(-1)A)$ 作用于初误差。]
#proof[由 Richardson 递推，误差多项式满足 $r_(nu+1)(X)=(1-omega_nu X)r_nu(X)$，故因式分解成立。Chebyshev 多项式在 $[-1,1]$ 上等幅振荡；经仿射变换到 $[alpha,beta]$ 并按 $T_nu((beta+alpha)/(beta-alpha))$ 归一化后，其根正是 $mu_t$，最大绝对值即归一化常数之倒数。]

列置换 QR、Givens 反射、Brand 增量奇异值分解、列采样与随机行块草图，以及块 Krylov 子空间和块 Arnoldi 分解，围绕同一主线给出矩阵分解与低秩逼近的稳定性、秩界和复杂度估计。压缩稀疏行存储、条件数与 Rigal–Gaches 后向误差则把上述代数结论连接到稀疏计算和扰动分析。

== 矩阵结构、预条件与低秩逼近

设 $bb(F)$ 为 $bb(R)$ 或 $bb(C)$。Householder 反射与 Givens 旋转给出满 QR 与薄 QR 分解、正对角薄 QR 的唯一性，以及酉上 Hessenberg 化和 Hermite 三对角化；相应的 LQ 分解、单位下三角分解与转置 LU 分解可由原地置换和两次三角扫描完成。Toeplitz 矩阵的逆保持中心对称，并可由第一列与最后一列的逆像经两个三角 Toeplitz 因子之差表示。Hankel 矩阵按列向量化后构成 $2n-1$ 维子空间，其结构矩阵 $S$ 满足 $S^T S$ 为反对角重数构成的对角阵，因而在实情形正定。

若按图 $G$ 的顶点集 $I_u$ 标定矩阵行列，且当 $d_G(u,v)>B$ 时 $i in I_u$、$j in I_v$ 的 $A_(i j)=0$，则称 $A$ 具有 $G$-带宽 $B$。对具有此类带宽的非奇异实矩阵 $X$，若
$ sigma_min norm(v) <= norm(X v) <= sigma_max norm(v), quad 0<sigma_min<=sigma_max, $
则图距离为 $d$ 的逆元满足
$ abs((X^(-1))_(j i)) <= frac(sigma_max, sigma_min^2) q^d, $
其中 $q in (0,1)$ 只依赖 $B$ 与 $frac(sigma_max,sigma_min)$，子块的 $ell^2$ 范数亦按同一几何因子衰减。若有序块划分的截断非对角块秩不超过 $alpha,beta$，则称矩阵为块 $(alpha,beta)$-半可分；此条件在求逆下保持，并可用生成元以 $O((alpha+beta+1)N)$ 的算术量完成两遍乘向量。多级 $cal(H)^2$ 矩阵 $D+U S V$ 的向下扫描精确计算稠密乘向量，Petrov–Galerkin 粗化保留结构；当 $U^T U=1$、$V V^T=1$ 时，粗算子直接吸收远场 $S$。

对正定权 $B,A$，定义能量算子范数
$ norm(M)_(B -> A) = norm(A^(1/2) M B^(-1/2))_2, $
它等于能量比 $frac(norm(M v)_A, norm(v)_B)$ 的上确界，具有跨中间度量的次乘性，且对 $A$-自伴矩阵等于谱半径。Hermite 矩阵的谱隙 $delta_i(mu)=min_(j != i) abs(mu-lambda_j)$ 控制近似特征向量：若 $theta$ 为 $v$ 与第 $i$ 个特征向量的夹角，则
$ delta_i(mu) norm(v) sin theta <= norm((T-mu I) v). $
由此得到不同特征对的近似特征向量自动正交，以及相对谱隙版本。

#theorem[虚拟空间引理][
设 $a$ 为实 Hilbert 空间 $H$ 上对称强制双线性形式，$b$ 为辅助空间 $H_D$ 上对称正定形式，$A,B$ 分别为它们的 Riesz 算子，$R:H_D -> H$ 有界，且 $T=R B^(-1) R^* A$。若存在 $c_T,c_R>=0$ 使
$ a(R u_D,R u_D) <= c_R b(u_D,u_D) $
对一切 $u_D$ 成立，且每个 $u in H$ 有分解 $u=R u_D$ 满足 $c_T b(u_D,u_D) <= a(u,u)$，则
$ c_T a(u,u) <= a(T u,u) <= c_R a(u,u). $
]

#proof[
令 $w=B^(-1)R^*A u$，则 $a(T u,u)=b(w,w)$。由连续性及 Cauchy–Schwarz 得
$a(T u,u) <= c_R a(u,u)$；再由稳定分解，
$a(u,u)=b(w,u_D) <= sqrt(b(w,w)b(u_D,u_D))$，两边平方即得下界。两边夹逼还表明广义特征值落在 $[c_T,c_R]$，对称化预条件算子的谱条件数不超过 $frac(c_R,c_T)$。
]

求解算法方面，Kaczmarz 步是到超平面 $a^T z=b$ 的欧氏正交投影；加权步与块步分别给出 $W^(-1)$ 度量下的正交投影，伪逆版本在相应 Gram 矩阵奇异时仍满足相容约束。Landweber 阻尼步
$ f -> (1-beta epsilon) f + beta T^H(g-T f) $
的不动点满足 $(T^H T+epsilon I)f=T^H g$，且当 $beta(norm(T^H T)+epsilon)<2$ 时由任意初值全局收敛到 Tikhonov 解。不完全 Cholesky 在包含对角的三角模式 $S$ 上寻找正对角下三角 $L$，使 $(L L^T)_(i j)=A_(i j)$ 于 $S$ 上成立；解若存在则唯一，存在性等价于递归无失效主元，并可由足够大的对角移位保证。对带状分裂 $A=T_m-E_m-F_m$，严格行对角占优使广义 Jacobi 与 $0<omega<=1$ 的广义 SOR 谱半径小于 $1$；若 $A$ 与 $T_m$ 均正定，则 $omega in (0,2)$ 时广义超松弛收敛。

#theorem[截断奇异值与 CUR 最优性][
设 $A$ 的奇异值为 $sigma_1>=sigma_2>=dots$。对任意秩不超过 $k$ 的 $B$，
$ norm(A-B)_F^2 >= sum_(j>k) sigma_j(A)^2, $
截断奇异值 $A_k$ 达到等号，且 $norm(A-A_k)_2=sigma_(k+1)$。又对任意列因子 $C$ 与行因子 $R$，中间矩阵 $U^(*)=C^(+) A R^(+)$ 使 $C U R$ 在 Frobenius 范数下最优；同时残差谱范数不超过分别用 $C$、$R$ 正交投影所得残差谱范数之和。
]

#proof[
奇异值分解把 $A$ 对角化，删去后 $n-k$ 个奇异方向即得下界及等号。对 CUR，正规方程 $C^H(A-C U R)R^H=0$ 恰好给出 $U=C^(+)A R^(+)$，余项按两个子空间正交分解便得到 Pythagorean 恒等式。谱界由三角不等式和正交投影不增谱范数推出。
]

插值分解选取骨架列 $J$ 与系数 $C$，使 $A approx A_J C$、$C$ 在 $J$ 上限制为单位阵且系数有界；给定骨架时 Moore–Penrose 最小二乘给出最佳系数。离散经验插值以最小指标确定性选主元，对列的非零缩放及换基不变，其投影的谱范数等于选择矩阵转置与正交基乘积之逆的谱范数，从而与 CUR 合并为可计算的谱误差界。广义 Nyström 近似 $(A X)(Y^H A X)^(+) (Y^H A)$ 在核矩阵与 $A$ 同秩时精确恢复 $A$。随机草图中，$A Omega$ 以概率一保持不超过原矩阵秩的注入性；$k+p$ 列 Gaussian 投影的余项平方 Frobenius 期望不超过 $(1+frac(k,p-1))$ 倍尾部能量，并有相应尾概率界。实对称矩阵的高斯迹估计以概率至少 $1-2e^(-u)$ 满足
$ abs(op("tr")_m(A)-op("tr")(A)) <= 2 norm(A)_F sqrt(frac(u,m))+2 norm(A)_2 frac(u,m), $
半正定情形还有相对误差界。最后，矩阵指数余项 $e^S-sum_(i<N)frac(S^i,i!)$ 的加权 Gram 尾和正半定，其截断误差由 $frac(e^(2 norm(S)) norm(S)^(2N),(N!)^2)$ 控制。

== 数值线性代数中的结构化矩阵、迭代与随机正则化

求解线性方程组与最小二乘时，结构化表示、迭代分裂、随机降维与正则化是四种基本工具。下面先讨论前两者，再转向后两者。

#definition[半可分矩阵][设 $p,q in NN$。若存在 $U,V in bb(R)^{n times p}$ 与 $W,Z in bb(R)^{n times q}$，使 $A$ 等于 $U V^T$ 的上三角部分和 $W Z^T$ 的严格下三角部分之和，则称 $A$ 为 $(p,q)$-半可分。若还允许加上一个对角矩阵，则称为对角加半可分。等价地，严格上或严格下三角部分可写为秩 $s$ 的和 $sum_(r=1)^s u_(i r) v_(j r)$。]

#theorem[结构化矩阵的秩界与对角化][严格上三角半可分矩阵在弱上三角中的任一子矩阵秩不超过 $s$，而对角加半可分矩阵在严格下三角中的子矩阵秩不超过 $q$。两侧非对角秩 $s$ 的矩阵可由前缀和后缀扫描以 $cal(O)(N)$ 次运算完成矩阵向量积；二维有效卷积则等价于向量化后的双块 Toeplitz 矩阵乘法。记 $S_m$ 为 Type-I 离散正弦变换矩阵，则 $S_m^T=S_m$ 且 $S_m^2=I$；Bini–Capovani $tau$ 矩阵 $T_m(w)$ 满足 $S_m T_m(w) S_m = "diag"(lambda_0, dots, lambda_(m-1))$，其中 $lambda_i=w_0+2 sum_(k=1)^(m-1) w_k cos(frac(pi(i+1)k,m+1))$。]

#definition[矩阵分裂与松弛][设 $A=M-N$ 且 $M$ 可逆，称 $(M,N)$ 为 $A$ 的分裂，$G=M^(-1)N$ 为迭代矩阵，一步更新为 $x -> M^(-1)(N x+b)$。取 $D$ 为 $A$ 的对角部分，$L,U$ 为严格下、上三角部分的负，则 Jacobi、Gauss–Seidel 与 SOR 迭代矩阵分别为
$ D^{-1}(D-A), quad (D-L)^{-1}U, quad (D-omega L)^{-1}((1-omega)D+omega U). $
]

#theorem[迭代收敛判据][对任意初始向量与右端，平稳迭代收敛当且仅当 $rho(G)<1$；等价地，存在可逆 $S$ 使 $norm(S G S^(-1))<1$。若 $A$ 为 Hermitian 且对角元为正，则 $0<omega<2$ 时 SOR 收敛当且仅当 $A$ 正定；$omega=1$ 即得 Gauss–Seidel 的 Ostrowski–Reich 判据。若干松弛因子依次作用于 Jacobi 步得到 SRJ 循环，其迭代矩阵由放大多项式 $G_M(lambda)=product_(i=1)^M lr((1-omega_i)+omega_i lambda)$ 给出，谱为该多项式在 Jacobi 谱上的像。]

称 $Theta in bb(K)^{s times m}$ 为子空间 $Y subset.eq bb(K)^m$ 的 $epsilon$-子空间嵌入，若 $0<=epsilon<1$ 且
$ (1-epsilon)norm(y)^2 <= norm(Theta y)^2 <= (1+epsilon)norm(y)^2 $
对所有 $y in Y$ 成立。

#theorem[子空间嵌入与草图误差][若 $Theta$ 是 $Y$ 的 $epsilon$-子空间嵌入，则对所有 $y_1,y_2 in Y$，
$ abs(lr(chevron.l y_1, y_2 chevron.r) - lr(chevron.l Theta y_1, Theta y_2 chevron.r)) <= epsilon norm(y_1) norm(y_2). $
当 $Q$ 的列为 $Y$ 的标准正交基时，$Q^H Theta^H Theta Q$ 正定，且其逆的谱范数不超过 $(1-epsilon)^(-1)$，从而草图最小二乘由正规方程唯一确定。随机 CountSketch 与 $d$ 阶 TensorSketch 在相应哈希和符号独立时，分别满足二阶矩近似乘法恒等式，并在桶数足够大时以高概率给出近似矩阵乘法误差界；若 $s<m$，则不存在对全空间的子空间嵌入。]

对 $K in bb(R)^{m times n}$ 与 $L in bb(R)^{n times m}$，定义影响矩阵 $H=K L$、残差矩阵 $R=I-H$、有效残差自由度 $d=op("tr") R$，以及广义交叉验证得分
$ "GCV"(g)=frac(norm(K L g-g)^2,d^2). $
若 $Omega$ 为惩罚算子且 $alpha>0$，一般形式 Tikhonov 正则化算子取 $L=(K^T K+alpha Omega^T Omega)^(-1)K^T$。

#theorem[Tikhonov 正则化的唯一性与自由度][若 $K$ 与 $Omega$ 的联合核平凡且 $alpha>0$，则目标 $norm(K x-g)^2+alpha norm(Omega x)^2$ 有唯一极小点，由正规方程 $(K^T K+alpha Omega^T Omega)x=K^T g$ 刻画。相应影响矩阵与残差矩阵均对称半正定，有效残差自由度满足 $0<=d<=m$；当 $Omega=I$ 且观测指标非空时 $d>0$，而一般情形 $d>0$ 等价于存在某个观测方向不属于 $K(ker Omega)$。]

此外，对称约束 Frobenius 最小二乘的驻点满足 Lyapunov 方程 $S^T S B+B S^T S=2 "symm"(S^T Y)$，其最优解使残差平方和按 $A$-能量正交分解；$A$-正交的 Ritz–Galerkin 投影满足相应的能量正交性与极小性，而带岭项的正规方程在惩罚矩阵半正定时不会增大能量。稳健最小二乘中，半径 $lambda$ 的 Frobenius 扰动最坏残差为 $norm(A x-b)+lambda sqrt(norm(x)^2+1)$，故其目标凸、强制，并在 $lambda>0$ 时具有全局极小点。

== 加权线性系统与指数卷积的数值理论

#definition[加权指数卷积][
设 $E_1, ..., E_n$ 为独立同分布的单位速率指数变量，权重 $w_i > 0$。对可积函数 $g$，置
$ T_w g(y) = w^(-1) e^(-y/w) integral_0^y e^(x/w) g(x) dif x, quad y > 0. $
单步密度为 $p_w(y)=w^(-1)e^(-y/w)$，并按
$ p_(w_1,...,w_n)(y)=T_(w_1) p_(w_2,...,w_n)(y) $
递推，令 $y <= 0$ 时为零。所得 $p_(w_1,...,w_n)$ 称为加权指数卷积密度。
]

该递推给出 $sum_i w_i E_i$ 的密度。它连续、在 $(0,infinity)$ 上严格正，对权重置换不变；至少两个权重时在 $0$ 处为零。其导数由相同的分部积分递推给出，并满足一阶微分恒等式，使密度至多由非负转非正一次，故为弱单峰。记 $F_w(alpha)=P(sum_i w_i E_i <= alpha)$。在标准概率单纯形上，$F$ 关于 $w$ 连续并达到最大值；关于 $w$ 的一阶变分核为
$ Phi_(w s)(alpha, v) = p_(w s)(alpha) - integral_0^alpha e^(-t/v) p'_w s(alpha - t) dif t. $
对 $alpha > 0$ 及至少两个正权重，任一常值在 $(0,infinity)$ 上至多被该核取两次；在内点严格正极大点处，相同坐标给出相同核值。

#theorem[小概率上界][
设 $E_i$ 相互独立且服从单位速率指数分布，$w_i >= 0$， $sum_i w_i = 1$。对 $0 < alpha <= 1\/2$，
$ P(sum_i w_i E_i <= alpha) <= 1 - e^(-alpha). $
特别地有 $P(sum_i w_i E_i <= alpha) <= alpha$。若 $n=1$、$w_1=1$，则对一切 $0 <= alpha$ 等式 $P(E_1 <= alpha)=1-e^(-alpha)$ 成立；若 $n=2$ 且权重均为 $1\/2$，则在 $(0,1\/2]$ 上不等式严格；而 $1-e^(-alpha)$ 不能作为对所有 $alpha > 0$ 的上界。
]

下面转向线性系统。设 $W$ 为实对称正定矩阵，$C$ 为 $k times n$ 实矩阵，$d in bb(R)^k$。若 $C p=d$ 相容，定义加权最小范数解
$ p^* = W C^T (C W C^T)^(+) d. $
当 Gram 矩阵 $C W C^T$ 可逆时也可用其逆；一般情形伪逆即可。$p^*$ 与在 $W^(-1)$ 所定义内积下投影到解集的投影一致。

#theorem[加权最小范数解与 KKT 鞍点][
在 $W^(-1)$ 所定义的内积下，$p^*$ 是仿射可行集 $\{p | C p=d\}$ 的唯一最小范数元；对任意可行 $p$，有勾股分解
$ p^T W^(-1)p = (p^*)^T W^(-1)p^* + (p-p^*)^T W^(-1)(p-p^*). $
当 $C W C^T$ 可逆时，鞍点系统
$ mat(delim: "(", W^(-1), C^T; C, 0) mat(delim: "(", p; lambda) = mat(delim: "(", g; d) $
有唯一解；其原变量在 $g=0$ 时为 $p^*$，而位于 $C^T$ 值域内的 $g$ 只改变约束乘子。
]

#proof[
关键是把约束乘子消去。由第一式得 $p = W(g - C^T lambda)$，代入第二式得到 $C W C^T lambda = C W g - d$，故 Gram 矩阵可逆时解唯一。再令 $g=0$ 即得 $p=p^*$。勾股分解则由 $C(p-p^*)=0$ 推出 $p-p^*$ 与 $p^*$ 正交。
]

对正权向量 $r_i$ 与相容系统 $A x=b$，加权最小能量
$ E(A,b,r) := op("inf") lr(\{ sum_i r_i x_i^2 | A x=b \}) $
由 $D=op("diag")(r_1^(-1),...,r_n^(-1))$ 所给出的 $D A^T (A D A^T)^(+) b$ 达到；它对 $r$ 单调、对正数缩放齐次，并具有相应的灵敏度下界。进一步，令 $D=op("diag")(d_1,...,d_n)$，置
$ Delta_0 = D lr(g - A^T (A D A^T)^(+) A D g), quad eta = g^T Delta_0. $
当 $d_i>0$ 且 $eta>0$ 时，增广系统 $mat(delim: "(", A; g^T) Delta = mat(delim: "(", 0; tau)$ 的最小加权能量为 $tau^2 \/ eta$，其极小元为 $(tau\/eta) Delta_0$；而 $eta=0$ 当且仅当 $g$ 与 $A$ 的核正交。

对三对角矩阵 $T=op("tridiag")(a,b,c)$，即 $T_(i i)=a_i$、$T_(i+1,i)=b_i$、$T_(i,i+1)=c_i$，Thomas 主元由
$ w_0=a_0, quad w_(k+1)=a_(k+1)-frac(b_k c_k,w_k) $
递推，下因子 $L$ 的对角元为 $1$、次对角元为 $b_k\/w_k$，上因子 $U$ 的对角元为 $w_k$、超对角元为 $c_k$。

#theorem[Thomas 分解与稳定性][
若全部主元 $w_k != 0$，则 $T=L U$，且 $op("det") T = product_k w_k$，前后代入给出 $T x=d$ 的唯一解。若 $T$ 严格行对角占优且最小占优余量为 $delta>0$，则在任意赋范域上所有主元非零，并有
$ norm(x)_infinity <= delta^(-1) norm(d)_infinity. $
在实数域上若对角线元均为正，则所有 $w_k>0$ 且 $op("det") T>0$。Thomas 算法的运算量为 $8(n-1)+1$。严格性不可削弱：即使 $T$ 可逆，弱行对角占优仍可能发生主元消失。
]

对矩阵 $A,B$，$X$ 极小化 $norm(A X-B)_F$ 当且仅当正规方程 $A^*A X=A^*B$；唯一最小范数解为 $A^(+) B$，并有残差与最小范数两种勾股分解。非负对角权可通过左乘或右乘平方根对角阵化为此情形。奇异值阈值截断由谱投影
$ P_"tol" = chi_( \{ s>0, s >= op("max")("tol",0)^2 \} )(A^* A), quad A_"tol" = A P_"tol" $
定义。若 $P_K$ 为到 $ker K$ 的正交投影，则 Eldén 加权伪逆
$ K_L = lr(1 - (L P_K)^(+) L) K^(+) $
满足前两条 Penrose 方程，其列由联合 Gram 矩阵 $K^*K+L^*L$ 的值域投影固定。若 $G=B^*B$ 且 $B$ 可逆，矩阵 $K$ 称为 $G$-酉，是指 $K^* G K=G$；这等价于 $B K B^(-1)$ 为通常酉矩阵。

#theorem[酉 Procrustes 最优性][
设方阵 $M$ 的奇异值分解为 $M=U_1 Sigma U_2^*$，其中 $U_1,U_2$ 为酉矩阵， $Sigma=op("diag")(sigma_i)$ 且 $sigma_i >= 0$。则 $U_1 U_2^*$ 在全体酉矩阵 $U$ 中极小化 $norm(M-U)_F$。更一般地，对 $G=B^*B$（$B$ 可逆）及参考矩阵 $K_0$，存在 $G$-酉矩阵 $K$ 极小化 $norm(B(K_0-K)B^(-1))_F$，且其计算化归为对 $B K_0 B^(-1)$ 的通常 Procrustes 问题。
]

== 结构化线性系统：块消去、稀疏图与预条件迭代

#definition[分块三对角矩阵与 Schur 主元][
设有限维空间分解为 $I_0,... ,I_m$，算子 $T$ 的块方程为
$ (T u)_0=D_0u_0+U_0u_1,quad (T u)_k=L_(k-1)u_(k-1)+D_k u_k+U_k u_(k+1),quad (T u)_m=L_(m-1)u_(m-1)+D_mu_m. $
逐层消元所得 Schur 主元序列定义为
$ S_0=D_0,wide S_(k+1)=D_(k+1)-L_k S_k^{-1}U_k. $
]

#theorem[块 LDU 分解与 Thomas 求解][
若 $S_0,... ,S_m$ 均可逆，则
$ T=cal(L)op("diag")(S_0,... ,S_m)cal(U), $
其中 $cal(L)$、$cal(U)$ 分别为单位下、上双对角分块阵，其非平凡块依次为 $L_k S_k^{-1}$ 与 $S_k^{-1}U_k$。于是
$ op("det") T=product_(k=0)^m op("det") S_k , $
且 $T u=f$ 的解由前推
$ y_0=S_0^{-1}f_0,wide y_(k+1)=S_(k+1)^{-1}(f_(k+1)-L_k y_k) $
及回代 $u_m=y_m$、$u_k=y_k-S_k^{-1}U_k u_(k+1)$ 唯一给出。若 $T$ 正定，则各 $S_k$ 正定，可逆性自动成立。
]
#proof[
关键是对块行归纳消元。消去 $I_0$ 后的 Schur 补仍为块三对角阵，其首块为 $S_1$；重复此手续给出 LDU 分解。前推与回代只是单位双对角因子的三角求解；正定性则经合同消元传给各 Schur 补。
]

#definition[对角稀疏与稀疏图][
对 $n × n$ 矩阵 $A$，记非零对角线集为
$ "ND"(A)=lr(\{ j-i | A_(i j)!=0 \}) subset.eq cal(D)_n=lr(\{ -(n-1),... ,n-1 \}), $
并称 $A$ 为 $(l,u)$-带状，若 $"ND"(A) subset.eq [-l,u]$。稀疏图以 $i arrow.r j$ 表示 $A_(i j)!=0$，其有向测地距离 $op("dist")_A(i,j) in bb(N) union {infinity}$ 是连接两点的最短有向游走长度。节点分划 $P$ 若同一块内不同节点均满足 $d<op("dist")_A(i,j)$，称为距离 $d$ 分划；支撑于 $S$ 的 $0$-$1$ 向量记为探测向量 $v_S$。
]

#theorem[稀疏多项式的精确探测迹恢复][
若 $P=(P_1,... ,P_m)$ 是 $A$ 的距离 $d$ 分划，而 $p$ 的次数不超过 $d$，则
$ sum_(l=1)^m v_(P_l)^T p(A)v_(P_l)=op("tr")(p(A)). $
]
#proof[
同块内不同指标 $i,j$ 的距离大于 $d$，故不存在长度不超过 $d$ 的有向游走，从而 $p(A)_(i j)=0$。因此每个探测二次型只保留对角元，块上求和即为迹。
]

非零对角线集满足
$ "ND"(A B) subset.eq ("ND"(A)+"ND"(B)) inter cal(D)_n , $
故带状宽度在乘法、幂与多项式运算下可加；Toeplitz 矩阵由对角线符号决定，其主子阵保持对称性与平移结构，离散卷积的支撑包含于 Minkowski 和，移位按位或递推精确复现截断对角和集。

层次分块可由平面二进四叉树实现：第 $l$ 层方盒以坐标 $(r,c) in \{0,... ,2^l-1\}^2$ 标记，行、列坐标差均不超过 $1$ 的方盒构成 Moore 近场，其余为远场。一个方盒的相互作用表由“其父盒处于父盒近场、但自身不与原盒相邻”的同层方盒组成；远场由此表及父盒远场的全部子盒不交分解，且相互作用表至多有 $27$ 个方盒，父盒为内点时恰达到 $27$。

#theorem[HODLR 的秩分解刻画][
设 $cal(T)$ 是深度 $L$ 的二叉簇树，$sigma alpha$ 表示兄弟节点。矩阵 $A$ 关于 $cal(T)$ 为秩不超过 $r$ 的 HODLR 矩阵，当且仅当存在叶对角块 $D_alpha$ 与矩阵 $U_alpha,V_alpha$，使
$ A(I_alpha,I_alpha)=D_alpha,wide A(I_alpha,I_(sigma alpha))=U_alpha V_(sigma alpha)^H, $
且按树递归拼装这些块所得矩阵等于 $A$；等价地，任一 HODLR 矩阵都有统一秩 $r$ 的这种因子表示，而任一由该表示拼装的矩阵其全部兄弟非对角块秩不超过 $r$。
]
#proof[
每个兄弟非对角块秩不超过 $r$，取其秩分解并补零至统一秩 $r$，即得 $U_alpha,V_alpha$，叶对角块直接保留。二叉分块的二分性质保证每个矩阵坐标或属于唯一叶对角块，或属于唯一兄弟非对角块，故递归拼装无重叠并恢复原矩阵；反向断言由乘积秩不增得到。
]

高斯消去在第 $k$ 步对活动子块作更新 $A_(i j) <- A_(i j)-A_(i k)A_(k j)\/A_(k k)$；若所有主元非零，则得到单位下三角与上三角分解以及主元乘积形式的行列式。记 $M(A)=op("max")_(i,j)abs(A_(i j))$，增长因子为
$ rho(A)=frac(op("max")_(k,i,j)abs(A_(i j)^(k)),M(A)). $
完全主元法要求每步活动子阵的最大模元位于主元。

#theorem[完全主元增长因子的 Wilkinson 界][
对实数或复数域上 $0<n$ 阶的完全主元矩阵，
$ rho(A)<=sqrt(n)sqrt(product_(m=2)^n m^(1/(m-1)))<=2sqrt(n)n^((op("log") n)\/4). $
在 $n=1$ 时上确界为 $1$，在 $n=2$ 时为 $2$，由 $mat(delim: "(", 1, 1; 1, -1)$ 达到；实情形 $n=3$ 有无条件界 $rho(A)<=2sqrt(2)<3$，而 Day–Peterson 矩阵给出下界 $9\/4$。复情形中 Tornheim 矩阵给出 $rho=16\/(3sqrt(3))>3$。
]
#proof[
完全主元使第 $k$ 步活动子阵的最大模元即为主元。对前导子阵应用 Hadamard 行列式不等式，并把相邻主元比值与行列式增量相联系，即得乘积形式的上界；有限乘积的单调估计再将其化为准多项式界。小维等式及复反例由直接消元计算得到。
]

部分主元法在 Wilkinson 矩阵上达到 $2^(n-1)$ 的最坏因子；部分、完全与 Rook 主元类构成相应包含关系，阈值 Rook 主元的增长不超过 $product_k(2+op("max")(epsilon_k,0))$。实情形的 Cryer 有界性、Edelman–Urschel 阈值与超线性猜想仍为公开问题；若超线性猜想成立，则 Cryer 有界性不成立。

正交化方面，列满秩实矩阵的薄 QR 分解在正交因子、上三角因子且对角元为正的条件下唯一；正半定矩阵也有对角非负的上三角 Cholesky 因子。两阶段随机 Cholesky QR 先以草图矩阵压缩并取薄 QR，再对缩放后的输入作 Cholesky 正交化；当草图乘积单射时，其输出具有正交列并与原矩阵的薄 QR 正交因子一致，且与按行分块的两次全体归约算法逐项相同；单射条件缺失时秩亏反例可使正交性失效。

对正定系统 $A x=F$ 及对称正定预条件子 $K$，预条件残差配对 $r(K r)$ 与能量误差 $(A e)(e)$ 满足等价估计
$ L^{-1}r(K r)<=(A e)(e)<=mu^{-1}r(K r), $
从而可作为可计算的停机判据。分裂预条件算子 $K^(1/2)A K^(1/2)$ 的谱落在由 Rayleigh 商确定的区间 $[mu,L]$ 内，令 $kappa=L\/mu$、$q=(sqrt(kappa)-1)\/(sqrt(kappa)+1)$，预条件共轭梯度满足尖锐 Chebyshev 界
$ norm(x_k-x_*)_A<=frac(2q^k,1+q^(2k))norm(x_0-x_*)_A. $
若非精确解法只满足相对误差不超过一半，则准最优性估计把其误差控制在真解误差的两倍之内。

== 结构化矩阵、分层张量分解与迭代最小二乘

设 $s$ 为实数列，则 $m times n$ 汉克尔矩阵由 $H_(i j)=s_(i+j)$ 给出；等价地，其元素只依赖于指标和 $i+j$。给定节点 $x_l$ 与权重 $w_l$，加权范德蒙德矩阵 $V_(l j)=sqrt(w_l)x_l^j$ 的 Gram 矩阵 $V^T V$ 是汉克尔矩阵。

#theorem[汉克尔矩阵的求积分解][设 $H$ 为 $n times n$ 实对称正定汉克尔矩阵。则存在互异实数 $x_0, ..., x_(n-1)$ 与正权重 $w_0, ..., w_(n-1)$，使
$ H = X^T op("diag")(w) X, quad X_(l j)=x_l^j . $
此外存在由非负节点生成的两个加权范德蒙德 Gram 矩阵 $H_1,H_2$，使
$ H=H_1+D H_2 D, quad D=op("diag")((-1)^j). $
若 $0 <= A <= B$ 为半正定矩阵，则其最大奇异值满足 $sigma_1(A) <= sigma_1(B)$。]

#proof[将正定汉克尔二次型限制在次数小于 $n$ 的多项式空间上并作 Gram–Schmidt 正交化，所得正交多项式的零点互异且权重为正，其矩阵形式即第一式。Loewner 单调性由 Rayleigh 商关于半正定序的单调性得到；第二式则由按节点正负分组并以交错符号矩阵共轭得到。]

有限模式集 $iota$ 上的一棵维数树是包含根 $iota$、由非空子集构成的有限层叠族；它至多有 $2 abs(iota)-1$ 个节点，且可递归取中点得到平衡二叉树。张量 $Psi$ 关于节点 $t$ 的矩阵化记为 $cal(M)_t(Psi)$，其第 $alpha$ 个奇异值称为分层奇异值，矩阵化秩 $r_t(Psi)$ 称为分层秩；所有非根节点秩不超过 $r$ 的张量组成定秩类 $cal(H)_r$。自底向上逐节点作秩 $r$ 截断得到 HSVD 截断 $Pi_r$。在模式维数不超过 $D$、秩不超过 $R$ 时，二叉树的参数个数由 $abs(iota)(D R+R^3)$ 控制。

#theorem[分层奇异值截断][对任意张量 $Psi$，自底向上的秩 $r$ 截断 $Pi_r(Psi)$ 属于 $cal(H)_r$，且其平方误差满足
$ norm(Psi-Pi_r(Psi))_2^2 <= sum_(t != iota) sum_(alpha >= r) sigma_alpha^((t))(Psi)^2, $
其中 $sigma_alpha^((t))(Psi)$ 为节点 $t$ 处的分层奇异值。若各非根节点有一致的指数衰减 $sigma_alpha^((t))(Psi) <= C_1 e^(-c(alpha+1))$，则
$ norm(Psi-Pi_r(Psi))_2 <= C_2 e^(-c r) $
对某常数 $C_2>0$ 成立。]

该估计来自矩阵化的范数保持性质与 SVD 截断的勾股恒等式；指数衰减时，被舍弃奇异值的平方和由几何级数控制。

对非零行向量 $a$，单行 Kaczmarz 步是在超平面 $a dot x=b$ 上的正交投影，而松弛步以参数 $alpha in [0,1]$ 在旧点与投影之间作凸组合。沿指标列表依次施加所得映射具有仿射形式 $T_R v+v_R$，其中 $v_R$ 落在这些行张成的子空间 $U_R$ 中，$T_R$ 保持 $U_R$、在正交补 $U_R^perp$ 上恒等且整体非扩张。对行子集 $S$，定义概率加权的归一化行 Gram 矩阵
$ G_S = sum_(l in S) frac(w_l, norm(a_l)^2) a_l a_l^T . $

#theorem[Kaczmarz 序列的收缩性][若 $x^*$ 是单行方程的解，则对任意 $alpha in [0,1]$ 有
$ norm(v^+-x^*)^2 + norm(v^+-v)^2 <= norm(v-x^*)^2 . $
若 $S$ 中各行非零、在采样概率下具有正概率且共同张成全空间，则 $G_S$ 正定，随机 Kaczmarz 更新以只依赖于 $G_S$ 的正收缩因子收敛。对任意非零行矩阵，存在一致常数 $c_r in (0,1)$、$B_r >= 0$ 与 $B_max >= 0$，使任意有限更新序列在相应 $r$ 维坐标子空间上以 $c_r$ 收缩，并满足
$ norm(v^+-v) <= B_r, quad norm(T_R v+v_R) <= norm(v)+B_max . $
]

上述界由正交投影的勾股恒等式、行空间不变性以及加权 Gram 矩阵的正定性推出；某行为零时 Gram 矩阵退化，说明非零行条件不可去掉。

对 $m times n$ 矩阵定义矩形条件数 $kappa_2(A)=norm(A) norm(A^+)$。若 $A=Q R$ 为薄 QR 分解，$Q$ 的列标准正交且 $R$ 可逆，则 $A^+=R^(-1)Q^H$、$norm(A)=norm(R)$ 且 $kappa_2(A)=kappa_2(R)$；满列秩时又有 $kappa_2(A)=frac(norm(A), sigma_("min")(A))$。扰动 QR 分解的 Gram 矩阵满足合同关系 $tilde(R)^T tilde(R)=R^T(I+Delta)R$，其中 $Delta=(Q^T E R^(-1))^T+Q^T E R^(-1)+(E R^(-1))^T(E R^(-1))$，由此可估计半正规方程迭代矩阵；在 $epsilon kappa_2(A)<1$ 下得到 Wedin 型最小二乘前向误差界。

#theorem[最小二乘的扰动与鞍点表述][设 $A$ 满列秩。则 $A^+$ 在 $norm(A^+) norm(Delta A)<1$ 下稳定，且 $norm((A+Delta A)^+) <= frac(norm(A^+), 1-norm(A^+)norm(Delta A))$。Björck 增广鞍点矩阵
$ mat(delim: "(", alpha I_m, A; A^T, 0) $
与正规方程等价；当 $alpha != 0$ 且 $A$ 满列秩时，它有显式分块逆，并可由完全 QR 分解化为块 $L D L^T$ 分解。若左右扰动不超过 $epsilon norm(A)$ 且 $(sqrt(2)+1) epsilon kappa_2(A)<1$，则鞍点解的扰动和伪逆界由 $frac(kappa_2(A), sqrt(1-beta))$ 控制，其中 $beta=(sqrt(2)+1) epsilon kappa_2(A)$。]

证明工具是伪逆的扰动恒等式、QR 分解以及鞍点矩阵的分块消去。对 $H_(n,d)=op("diag")(I_n,-I_d)$ 与正定矩阵 $A$，考虑广义束 $(A,H_(n,d))$；它的广义特征值可定义为 $A^(1\/2)H_(n,d)A^(1\/2)$ 按降序排列的特征值。

#theorem[不定束与双曲分解][设 $A$ 为 $n+d$ 阶实对称正半定矩阵。则 $(A,H_(n,d))$ 的前 $n$ 个广义特征值非负、后 $d$ 个非正；当 $A$ 正定时分别严格为正和负，且存在可逆矩阵将 $A$ 与 $H_(n,d)$ 同时合同对角化。对任意满足 $X^T H_(n,d)X=-I_d$ 的 $X$，有变分不等式
$ op("tr")(X^T A X) >= -sum_(j=0)^(d-1) lambda_(n+j), $
等号由对应的广义特征向量矩阵取得。这样的 $X$ 恰可写为双曲余弦–正弦形式，其中参数满足 $c_j^2-s_j^2=1$。此外，对称正定矩阵 $M$ 满足 Kantorovich 不等式
$ (x^T M x)(x^T M^(-1)x) <= frac((lambda_("max")+lambda_("min"))^2, 4 lambda_("max") lambda_("min")) norm(x)^4 . $
]

同时合同对角化来自正定平方根变换，迹不等式由负定子空间上的 Ky Fan 原理得到；双曲 CS 分解则对相应双曲 Gram 矩阵作奇异值分解。

== 矩阵补全、投影约化与最小二乘后向误差

设 $I$ 为指标集，$cal(V)$ 为答案集。确定性自适应查询树或终止并输出，或询问指标 $i in I$，按答案 $v in cal(V)$ 进入相应子树。

#definition[自适应查询树][沿输入 $x:I -> cal(V)$ 执行时记录查询次数与已观察指标集。两个输入若在已观察指标上相同，则输出、观察集与查询次数均相同；观察指标数不超过查询次数。树可依次复合、沿指标映射拉回、按固定指标列非自适应查询，亦可顺序执行有限状态转移；累计查询数由各步预算之和控制。]

#theorem[顺序乘积测度与停止界][设独立坐标样本顺序驱动状态 $S_0, dots, S_N$。若非负势函数 $Phi$ 满足每步条件期望不增，则 $bb(E) Phi(S_N) <= Phi(S_0)$。若失败吸收，且每一步每个存活状态的失败概率不超过 $p_j$，则终止失败概率不超过 $sum_(j=0)^(N-1) p_j$；秩预算停止界是其特例。]

设 $U$ 为欧氏空间 $bb(R)^I$ 的 $r$ 维子空间，$n=|I|$，$P_U$ 为其正交投影。定义子空间相干性
$ mu(U)=frac(n,r) op("max")_i norm(P_U e_i)_2^2, $
并在 $U=0$ 时约定 $mu(U)=0$。

#theorem[子空间相干性与列主元 QR][迹恒等式 $sum_i norm(P_U e_i)_2^2=r$ 给出 $1<=mu(U)<=n/r$，且单位向量 $y in U$ 满足 $abs(y_i)^2<=mu(U)r/n$。若 $Q$ 列正交，其杠杆分等于投影范数平方。Khatri–Rao 乘积在一整环上：若 $A$ 每列非零且 $B$ 单射，则乘积单射；若 $A,B$ 均单射，则乘积单射。每一步选取剩余列范数最大的贪心列主元 QR 给出 $M Pi=Q R$，其中 $R$ 为上梯形并按列范数递减，可选取前 $p$ 行保持列满秩。]

对有限矩阵令 $norm(A)_1=op("max")_j sum_i abs(a_(i j))$。它与向量的一范数相配，满足次乘性、幂界 $norm(A^k)_1<=norm(A)_1^k$ 与作用界，并给出范数环与范数代数结构；于是矩阵指数满足 $norm(op("exp") A)_1<=op("exp") norm(A)_1$，且当 $norm(A-I)_1<1$ 时矩阵对数级数绝对收敛。分块行或分块列的谱算子范数不超过各块谱范数平方和的开方。

设 $P(lambda)=sum_(k=0)^d lambda^k P_k$ 为 $d$ 次矩阵多项式，$(op("rev")P)_k=P_(d-k)$。若 $d n$ 阶线性束经单模多项式矩阵左右等价于 $op("diag")(P(lambda),I,dots,I)$，则称其为线性化；当反向束同时线性化 $op("rev")P$ 时称强线性化。

#theorem[强线性化与友矩阵稳定性][第一 Frobenius 友矩阵束对任意 $d>=1$ 的矩阵多项式都是强线性化，其核向量由多项式在相应点的取值与幂次块刻画。标量友矩阵的特征多项式为相应伴随多项式，故谱位于开单位圆盘时其幂按几何速度衰减且算子范数可和。对 $lambda^m-sum c_k lambda^k$（$c_k>=0$），所有复根位于开圆盘当且仅当 $1-sum c_k>0$；和等于 $1$ 时根在闭圆盘。四块友矩阵在 $abs(zeta)<=1$ 且标量伴随多项式谱位于开圆盘时幂有界；若 $sum d_k=1$ 且 $sum b_k!=0$，则出现线性增长。]

设 $V$ 为列满秩复框架，$S_V=V^H V$，$H_V=V^H H V$，$P_V=V S_V^(-1)V^H$，$Q_V=I-P_V$，$G=S_V^(-1)H_V$。对约化状态 $c$ 与候选速度 $u$，令 $cal(R)(u,c)=norm(V u + i H V c)_2^2$。

#theorem[McLachlan 变分原理][残差有正交分解
$ cal(R)(u,c)=norm(Q_V H V c)_2^2+norm(V(u+i G c))_2^2. $
因此 $u=-i G c$ 是唯一全局极小元；全局极小、投影法方程、Galerkin 方程与约化方程 $i S_V c'=H_V c$ 四者等价。若 $H$ 为 Hermite 矩阵，则沿该方程 Gram 型 $c^H S_V c$ 守恒；在 $H$-不变子空间上约化流精确。]

对满足 $i Psi_m'=P_V H Psi_m$、$Psi_m(0)=P_V Psi_0$ 的轨迹，有后验误差界
$ norm(op("exp")(-i t H)Psi_0-Psi_m(t))_2 <= norm(Q_V Psi_0)_2 + integral_0^t norm(Q_V H Psi_m(s))_2 dif s. $
此外，正定 $S$ 的传播子范数受 $sqrt(kappa_2(S))$ 控制；当 $norm(S^(-1) Delta S)<1$ 时左预条件 Neumann 界给出扰动稳定性；谱截断 $lambda |-> op("max")(lambda,tau)$ 可使逆范数不超过 $tau^(-1)$。

设 $A in bb(R)^(m times n)$，$B,X$ 维数相配，$R=B-A X$，$theta>0$，$tau=theta^(-1)$。相容扰动矩阵由 $R$ 乘以分块矩阵 $mat(delim: "[", X; -tau I)$ 的 Moore–Penrose 广义逆给出，它使满足 $(A+E)X=B+tau F$ 的扰动范数最小。最小二乘后向误差 $eta_theta$ 定义为满足正规方程 $(A+E)^T(A+E)X=(A+E)^T(B+F)$ 的扰动 $(E,F)$ 之 Frobenius 范数下确界，$theta=infinity$ 时令 $F=0$。记二元后向误差
$ mu(A,R)=sqrt(op("inf")_Y norm(Y Y^dagger A)_F^2+norm((I-Y Y^dagger)R)_F^2), $
并令 $nu(A,r)$ 为 Rayleigh 商上确界
$ nu(A,r)=op("sup")_(norm(p)_2=1) frac(abs(p^T A^T r),sqrt(norm(A p)_2^2+norm(r)_2^2)), $
多右端项时在右端正交基下取平方和。

#theorem[最小二乘后向误差的谱刻画与估计][当 $0<theta<infinity$ 时 $eta_theta=mu(A,R_tau)$；$theta=infinity$ 时以相应一致扰动矩阵替换，在值域条件或 $X$ 列满秩下同样成立。二元后向误差满足
$ mu(A,R)^2=norm(R)_F^2+sum_i op("min")(lambda_i(A A^T-R R^T),0), $
并由 $A A^T-R R^T$ 的负特征空间正交投影达到；且 $mu(A,R)=mu(R,A)$，$mu(A,R)<=norm(R)_F$，并在补零行与列满秩增广下连续。Karlson–Waldén 估计满足 $nu(A,R)<=mu(A,R)<=sqrt(2) nu(A,R)$，单右端项同理。]

若 $S$ 是 $A$ 的 $eta$ 子空间嵌入，即 $0<=eta<1$ 且 $(1-eta)norm(A p)_2<=norm(S A p)_2<=(1+eta)norm(A p)_2$，则草图估计 $nu_S$ 满足
$ frac(nu(A,r),1+eta)<=nu_S(A,r)<=frac(nu(A,r),1-eta). $

== 稀疏矩阵、矩阵函数与随机嵌入

设指标集有限，标量域为实数域或复数域。对矩阵 $A$，其支撑模式为 $"supp"(A)=lr(\{(i,j) | A_(i j)!=0\})$，非零元个数记为 $"nnz"(A)$。给定 $S subset.eq I times J$，定义标准稀疏子空间与坐标投影
$ V_S = lr(\{ A | (i,j) in.not S => A_(i j)=0 \}), quad (P_S A)_(i j) = cases(A_(i j) & (i,j) in S, 0 & "否则"). $
#definition[稀疏模式与坐标投影][
上述 $V_S$ 与 $P_S$ 分别称为由 $S$ 定义的标准稀疏子空间和坐标投影。
]

对角、上三角、块三角模式均为其特例。$V_S$ 随 $S$ 单调，由 $S$ 中位置对应的标准矩阵单位张成，维数为 $abs(S)$；当 $S$ 包含对角模式时，单位矩阵属于 $V_S$。坐标投影是 Frobenius 内积下的正交投影，满足勾股恒等式与最佳逼近
$ norm(A-V)_F^2 = norm((I-P_S)A)_F^2 + norm(P_S A-V)_F^2, quad V in V_S. $
此外，Frobenius 范数与谱范数下的残差夹逼可由
$ norm(A W-V)_F <= norm(A W V^(-1)-I)_F norm(V)_F $
及其反向估计得到。令 $"walk"(S,0)$ 为对角模式，递推地用 $S$ 的边连接 $"walk"(S,k)$，则任意半环上 $(T^p)$ 的支撑包含于 $"walk"("supp"(T),p)$；当 $T$ 逐元非负时取等号。

#theorem[截断 Neumann 级数与向量丢弃][
设 $N_k(S)=sum_(ell=0)^k S^ell$。恒有 $(I-S)N_k(S)=I-S^(k+1)$；若 $S$ 的谱范数小于 $1$，则 $I-S$ 可逆，且
$ norm((I-S)^(-1)-N_k(S)) <= frac(norm(S)^(k+1), 1-norm(S)). $
对向量先用相对阈值 $tau$ 丢弃小幅坐标，再保留绝对值最大的至多 $p$ 个坐标，所得向量 $D_(tau,p)(v)$ 不增大范数，至多有 $p$ 个非零分量，并满足
$ norm(v-D_(tau,p)(v)) <= sqrt(n) tau norm(v). $
]

对于非零半正定矩阵 $A$，取 $Y_0=frac(A, norm(A)_F)$、$Z_0=I$，并令
$ (Y_(k+1), Z_(k+1)) = lr( (1/2)Y_k(3I-Z_k Y_k), (1/2)(3I-Z_k Y_k)Z_k ). $
#definition[耦合 Newton--Schulz 迭代][
缩放近似 $X_k=sqrt(norm(A)_F) Y_k$ 称为 $A$ 的第 $k$ 步耦合 Newton--Schulz 平方根近似。
]

#theorem[平方根收敛界][
对任意非零半正定 $A$，存在 $C>0$ 与 $0<=q<1$ 使
$ norm(X_k-A^(frac(1,2)))_2 <= C q^(2^k) $
（Frobenius 范数同理），故 $X_k$ 二次收敛到主平方根；$A=0$ 时所有迭代均为零。迭代与酉共轭相容，并在 $A$ 的特征基上化为标量迭代，这正是双指数误差界的来源。
]

任一实或复矩形矩阵均有满酉奇异值分解，其奇异值向量与对应线性算子的奇异值一致；取前 $"rank"(A)$ 个分量即得约化酉分解，其左、右奇异向量分别张成列空间与行空间。同样，秩为 $k$ 的矩阵具有列主元 QR 分解 $A=Q R P^H$，其中 $Q$ 为酉矩阵，$R$ 为上梯形秩揭示矩阵；截取前 $k$ 列得到瘦形式 $A=Q_1 R_1 P^H$。主元置换不可省略：存在矩阵使无主元分解的首个对角元恒为零。

记秩相对条件数为 $kappa_r(A)=frac(norm(A)_2, sigma_min^+(A))$。若 $0<=epsilon<1$ 且
$ (1-epsilon) norm(y) <= norm(Theta y) <= (1+epsilon) norm(y) quad (y in Y), $
则称 $Theta$ 为子空间 $Y$ 上的 $epsilon$-范数嵌入；随机矩阵分布若以至少 $1-delta$ 的概率对每个 $r$ 维子空间成立此性质，则称为 $(r,epsilon,delta)$-遗忘子空间嵌入。

#theorem[高斯遗忘嵌入与几何平衡][
设高斯矩阵 $G$ 的元素独立服从 $cal(N)(0,s^(-1))$，令 $Theta=s^(-frac(1,2))G$。若 $1<=r$、$0<epsilon<1$、$0<delta<frac(1,10)$ 且
$ s >= 96 epsilon^(-2) r op("log")(r/delta), $
则 $Theta$ 的分布是 $(r,epsilon,delta)$-遗忘子空间嵌入。另一方面，若 $B$ 的秩为 $r$ 且奇异值为 $sigma_i$，置 $g=(product_i sigma_i)^(frac(1,r))$，则
$ W = U "diag"(g/sigma_i) U^T + I_s-U U^T $
使 $W B$ 的非零奇异值全等于 $g$，从而 $kappa_r(W B)=1$。对 $epsilon$-嵌入 $Phi$，有
$ kappa_r(Phi A) <= frac(1+epsilon, 1-epsilon) kappa_r(A); $
再施以上述平衡变换，即得以至少 $1-delta$ 概率成立的两重网格谱与扰动估计。
]

最后考虑 Ruge--Stüben 能量范数。对实方阵 $A$，定义
$ chevron.l u,v chevron.r_(0,A)=sum_i A_(i i)u_i v_i, quad chevron.l u,v chevron.r_(1,A)=u^T A v, quad chevron.l u,v chevron.r_(2,A)=(A u)^T "diag"(A)^(-1)(A v). $
一维全权限制矩阵 $R_N$ 在 $2r,2r+1,2r+2$ 三列分别取值 $1,2,1$，其转置 $P_N=R_N^T$ 为延拓。

#theorem[全权插值与两重网格逼近][
$P_N$ 列满秩，且对任意 $v$，存在粗网格向量 $e_H$ 使 $v-P_N e_H$ 的能量误差由 $L_N v$ 的能量范数控制，其中 $L_N$ 是符号为 $4 sin^2(theta/2)$ 的 Toeplitz 矩阵。二维限制 $R_N times.o R_N$ 具有相应的 Kronecker 逼近；若 $A$ 的对角元为正常数并在二次型意义下控制 $c(L_N times.o I+I times.o L_N)$，则两重网格能量误差严格收缩。$N=3$ 的二维离散 Laplacian 给出具体的严格收缩见证。
]

== 三阶张量的乘积、Stein 方程与对称 Gauss–Seidel 迭代

设 $p,m,n$ 为正整数，三阶实张量由其正面切片 $X_k$（$k=0,dots.h,p-1$）给出。

#definition[张量积、转置与傅里叶变换][
对 $X=(X_k)$ 与 $Y=(Y_k)$，定义 T-乘积
$ (X ast Y)_k = sum_(j=0)^(p-1) X_(k-j) Y_j, $
其中下标模 $p$。令 $I_(m,p)$ 的第 $0$ 个切片为单位矩阵 $I_m$，其余切片为零；令 $(X^T)_k = X_(-k)^T$。若 $X^T=X$，称 $X$ 为 t-对称；若 $Q^T ast Q=Q ast Q^T=I$，称 $Q$ 为 t-正交。存在 $Y$ 使 $X ast Y=Y ast X=I$ 时记 $X^{-1}=Y$。管状傅里叶变换定义为
$ hat(X)_xi = sum_(k=0)^(p-1) e^(-(2 pi i xi k) / p) X_k, $
逆变换由逐频率平均给出。实张量的傅里叶谱满足共轭对称 $hat(X)_(-xi)=overline(hat(X)_xi)$。若每个正面切片均为对角矩阵，则称该张量为 f-对角。另记实 Frobenius 内积
$ chevron.l X, Y chevron.r_F = sum_(k,i,j) X_k i j Y_k i j. $
]

#theorem[傅里叶对角化与张量分解][
T-乘积在傅里叶域逐切片相乘：
$ hat(X ast Y)_xi = hat(X)_xi hat(Y)_xi, $
且 Frobenius 范数满足 Parseval 恒等式。由此，t-对称、t-正交与 f-对角分别等价于每个傅里叶切片为埃尔米特、酉与对角矩阵。每个实张量均有 T-QR 分解 $X=Q ast R$，其中 $Q$ 为 t-正交而 $R$ 的各切片为上梯形；当 $n <= m$ 时有薄分解 $X=Q_1 ast R_1$，$Q_1^T ast Q_1=I_(n,p)$，且当傅里叶对角元严格为正时分解唯一。每个 t-对称张量有对称特征分解 $X=V ast D ast V^T$，其中 $V$ 为 t-正交，$D$ 为 f-对角且傅里叶特征值非增。每个实张量均有 T-SVD $X=U ast S ast V^T$，其管秩等于所有傅里叶切片矩阵秩的最大值；截断到管秩 $R$ 的 T-SVD 是所有管秩不超过 $R$ 的张量中 Frobenius 误差最小者。此外，张量 t-正半定当且仅当所有傅里叶切片半正定，正定情形同理，其谱平方根由逐切片平方根合并得到。
]

#proof[
关键想法是沿模 $3$ 作离散傅里叶变换。由上述乘积公式，T-乘积化为每个频率处矩阵的通常乘积，转置化为共轭转置，而实性使共轭频率成对出现。于是逐频率应用矩阵 QR 分解、埃尔米特谱分解和奇异值分解，再由逆变换合并，并利用共轭对称性得到实分解。最后，截断误差恰为被舍去的傅里叶奇异值平方和，故最优性归结为矩阵的 Eckart–Young 定理。
]

#theorem[张量伪逆与低秩恢复][
复张量的 Moore–Penrose 伪逆 $X^dagger$ 由逆傅里叶变换逐频率取矩阵伪逆得到，它唯一满足四条彭罗斯方程，并与共轭转置交换；实张量情形的伪逆仍为实张量。满列秩时
$ X^dagger = (X^T ast X)^(-1) ast X^T, $
满行秩时 $X^dagger = X^T ast (X ast X^T)^(-1)$。张量 $X^dagger B$ 是 Frobenius 最小二乘的最小范数解。若交子张量 $W$ 的每个傅里叶切片均与 $X$ 同秩，则张量 CUR 骨架满足 $C ast W^dagger ast R=X$，从而精确恢复原张量。
]

#theorem[矩形 Stein 方程][
列堆叠向量化把 $X-A X B=C$ 化为乘以 $I-B^T times.o A$ 的线性方程，把移位方程 $A X B+d X=C$ 化为乘以 $B^T times.o A+d I$ 的线性方程。设 $A,B$ 为实正半定矩阵且 $d>0$，则移位 Stein 方程对任意 $C$ 唯一可解，其谱条件数为
$ (lambda_("max")(B) lambda_("max")(A)+d)/(lambda_("min")(B) lambda_("min")(A)+d). $
若 $A,B$ 为 Schur 稳定矩阵，则 $X-A X B=C$ 的唯一解为 $sum_(j=0)^infinity A^j C B^j$，由 $X_0=C$、$X_(k+1)=A X_k B+C$ 给出的 Smith 迭代收敛，而平方加倍迭代每步把部分和的项数加倍。Cayley 变换把连续时间 Sylvester 方程等价地化为此类 Stein 方程；当 $A,B$ 正定且移位参数为正时，所得 Cayley 矩阵均 Schur 稳定。
]

#theorem[对称 Gauss–Seidel 迭代][
线性定常迭代对所有初值收敛，当且仅当迭代矩阵的谱半径小于 $1$。令 $A=D-L-U$ 分别为对角、严格下三角与严格上三角部分，并记
$ G_f=(D-L)^(-1)U, quad G_b=(D-U)^(-1)L, quad G_s=G_b G_f. $
对角元均非零时，$G_s=(D-U)^(-1)L(D-L)^(-1)U$；令 $M=(D-L)D^(-1)(D-U)$、$N=L D^(-1)U$，则 $A=M-N$，其分裂迭代矩阵正是 $G_s$。逐分量正向扫描与反向扫描的复合给出同一步更新。转置对偶给出
$ chi_(G_b(A^T))=chi_(G_f(A)), quad chi_(G_s(A^T))=chi_(G_s(A)). $
严格行对角占优时，$norm(G_b)_infinity <= norm(J)_infinity < 1$ 且 $norm(G_s)_infinity <= norm(G_f)_infinity$，故各类迭代全局收敛；严格列对角占优通过转置对偶保证反向迭代收敛。若 $A$ 为埃尔米特正定矩阵，则 $(M,N)$ 是 $P$-正则分裂，因而 $rho(G_s)<1$。在二维情形，$G_s$ 与 $G_f$ 的特征多项式相同。
]

== 树张量网络与最小二乘变分

#definition[树张量网络][
设 $T=(V,E)$ 为有限树，$X subset.eq V$ 为外部物理顶点集，$n:X -> bb(N)$ 给出物理维数，$r:E -> bb(N)$ 给出键维数。对 $e in E$，记 $I_e = lr(\{1, dots, r(e)\})$，并记 $E_q$ 为与顶点 $q$ 关联的边集。每个顶点 $q$ 配有一个局部核 $C_q$，其模式由物理轴（当 $q in X$ 时）与 $E_q$ 中的键轴组成。在外部多重指标 $i$ 处的离散收缩为
$ M(i) = sum_(alpha in product_(e in E) I_e) product_(q in V) C_q(i_q, (alpha_e)_(e in E_q)), $
其中内部顶点的物理轴视为单点。若物理指标由函数族参数化，并将相应求和换为函数求值，则得到函数型树张量网络。
]

树网络的基本结构是沿边分离键指标。对边 $e=\{v,k\}$，删去 $e$ 后树分为含 $v$ 与含 $k$ 的两侧；将每一侧的内部键收缩成以边界键为参数的分支因子，便得到如下分解。

#theorem[边割分解与递归分支][
设 $e=\{v,k\}$ 为 $T$ 的边，$S_v$ 与 $S_k$ 为删去 $e$ 后所得的两侧顶点集。对任意外部指标 $i$，有
$ M(i) = sum_(alpha=1)^(r(e)) D_v(alpha, i_(S_v)) D_k(alpha, i_(S_k)). $
固定边 $e$ 及边界键后，每个分支因子可在其根顶点处递归分解为该顶点的局部核与各子分支因子之积；当根顶点为叶时，只剩该顶点的局部核。
]

#proof[
删去 $e$ 后，每个局部核只涉及所在侧的顶点和内部边，故全局乘积按两侧分离；对其余全部键指标求和即得第一式。固定边界键，在含 $v$ 的一侧选择与 $v$ 相连的诸分支，重复按边分离的论证，即得对子分支乘积的递归分解；叶端没有子分支，故退化为局部核求值。
]

#proposition[规范、恢复与消息传递][
对任一满足 $M(i) != 0$ 的实树张量网络，可按正标量逐节点缩放，使各局部核达到平衡的单位范数，而整体收缩只乘以这些标量之积。若各草图片段因子列满秩且相应边矩阵分解具有满秩，则各节点的草图线性系统可唯一确定局部核，至多相差一个可逆边规范；在正交边规范下，局部核的 Frobenius 范数保持不变，而整体收缩不变。节点的模式矩阵化还把整体内积归约为以分支 Gram 消息表示的局部二次型；对局部平方残差加对数障碍时，强凸性在有界正象限上成立，在无界正象限上则可能失效。路径树、爪形树与四元树上的具体例子给出键秩为一与更高秩的分离见证。
]

下面转向线性系统的最小二乘扰动理论。

#definition[三类最小二乘扰动][
设 $A in bb(R)^(m times n)$，$b in bb(R)^m$，$x in bb(R)^n$，矩阵范数取 Frobenius 范数。记
$ r(x)=A x-b, quad d(x)=b-A x. $
普通最小二乘以下式为其残差扰动：
$ rho_O(x)=r(x). $
数据最小二乘在 $x != 0$ 时取秩至多为一的扰动矩阵
$ E_D(x)=frac(1, norm(x)^2)d(x)x^T, $
它满足 $(A+E_D(x))x=b$。总体最小二乘同时扰动矩阵与右端：
$ E_T(x)=frac(1, norm(x)^2+1)d(x)x^T, quad rho_T(x)=-frac(1, norm(x)^2+1)d(x), $
并满足 $(A+E_T(x))x=b+rho_T(x)$。直接计算得
$ norm(E_D(x))_F^2 = frac(norm(d(x))^2, norm(x)^2), quad norm(E_T(x))_F^2+norm(rho_T(x))^2 = frac(norm(d(x))^2, norm(x)^2+1). $
]

#theorem[固定与全局变分刻画][
对每个固定的 $x$，有
$ op("min")_(A x=b+rho) norm(rho)^2 = norm(r(x))^2, $
$ op("min")_((A+E)x=b) norm(E)_F^2 = frac(norm(d(x))^2, norm(x)^2) quad (x != 0), $
$ op("min")_((A+E)x=b+rho) (norm(E)_F^2+norm(rho)^2) = frac(norm(d(x))^2, norm(x)^2+1). $
对 $x$ 取下确界后，三种全局问题分别等价于对 $norm(r(x))^2$、$norm(r(x))^2 slash norm(x)^2$（$x != 0$）与 $norm(r(x))^2 slash (norm(x)^2+1)$ 取下确界。普通最小二乘的全局下确界由 $x_0=A^+ b$ 处的残差达到；数据最小二乘在 $x != 0$ 上取全局下确界，当 $b != 0$ 时方程 $(A+E)x=b$ 的解自动满足 $x != 0$，故可去掉该限制；总体最小二乘的全局等价性对一切 $A,b$ 无条件成立。
]

#proof[
第一式由 $rho=r(x)$ 直接得到。若 $(A+E)x=b$，则 $norm(r(x))^2=norm(E x)^2 <= norm(E)_F^2 norm(x)^2$，而定义中的 $E_D(x)$ 使等号成立，故得第二式。对于总体最小二乘，把 $b-A x$ 写成扩展向量 $(E,-rho)$ 在 $(x,1)$ 上的作用，Cauchy--Schwarz 不等式给出 $(norm(E)_F^2+norm(rho)^2)(norm(x)^2+1)$ 的下界，而 $E_T(x),rho_T(x)$ 达到该下界。最后对 $x$ 取下确界；普通最小二乘的全局极小由 Moore--Penrose 伪逆给出的最小二乘解达到，其余两种等价性随即成立。
]

#theorem[一维总体最小二乘][
设 $E$ 为实内积空间，$s,y in E$，且
$ gamma = lr(chevron.l s, y chevron.r) != 0. $
令 $r(alpha)=alpha y-s$，并定义
$ q(alpha) = frac(norm(r(alpha))^2, alpha^2+1), quad alpha in bb(R), $
以及
$ alpha_0 = frac(norm(s)^2-norm(y)^2 + sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2), 2 gamma), $
$ lambda = frac(norm(y)^2+norm(s)^2 - sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2), 2). $
则对一切 $alpha$ 有
$ norm(r(alpha))^2 - lambda dot (alpha^2+1) = (norm(y)^2-lambda)(alpha-alpha_0)^2, $
从而 $alpha_0$ 是 $q$ 的唯一全局极小点，极小值为 $lambda$，并且两个方向的最优步长互为倒数。普通与数据最小二乘的唯一极小点分别为
$ frac(lr(chevron.l s, y chevron.r), norm(y)^2), quad frac(norm(s)^2, lr(chevron.l s, y chevron.r)). $
当 $gamma=0$ 且 $norm(s) <= norm(y)$ 时，$alpha=0$ 达到 $q$ 的全局极小；若 $norm(y)<norm(s)$，则下确界为 $norm(y)^2$，但不由任何实数 $alpha$ 达到。
]

#proof[
令 $Delta=sqrt((norm(y)^2-norm(s)^2)^2+4 gamma^2)$。展开 $norm(r(alpha))^2$ 并与 $lambda dot (alpha^2+1)$ 相减；二次项系数为 $norm(y)^2-lambda > 0$，一次项由 $alpha_0$ 消去，常数项亦配方相消，即得恒等式。因 $norm(y)^2 > lambda$，等号仅在 $alpha=alpha_0$ 处成立。交换 $s$ 与 $y$ 可见两个最优步长互为倒数；普通与数据最小二乘的结论分别由二次函数配方及同一 Cauchy--Schwarz 论证得到。
]

== 奇窗中值算子与一维空间中值滤波

#definition[奇窗中值算子][
设 $(α, <=)$ 为线性序，$m in bb(N)$，$v = (v_0, ..., v_(2m))$ 是长为 $2m+1$ 的序列。将各分量按非降序排列，取正中的第 $m$ 项，记为 $op("med")_m(v)$，下标从 $0$ 开始。
]

#theorem[秩刻画与稳定性][
对任意 $y in α$，$op("med")_m(v) = y$ 当且仅当 $v$ 中严格小于 $y$ 的项至多有 $m$ 个，严格大于 $y$ 的项也至多有 $m$ 个。由此中值保留原序列的值域及任意包含全部项的区间；它对重排不变，对逐点序单调，并与线性序之间的单调映射可交换。当 $α = bb(R)$ 时，中值还与平移和非负缩放可交换，且为奇算子。对实序列 $u, v$ 有
$ abs(op("med")_m(u) - op("med")_m(v)) <= max_j abs(u_j - v_j) $,
故中值对最大范数是一致 $1$-李普希茨的。
]

#definition[离散与空间中值滤波][
对 $x : bb(Z) -> α$ 与 $i in bb(Z)$，令
$ (cal(D)_m x)(i) = op("med")_m(x_(i-m), ..., x_(i+m)) $,
这给出半窗半径为 $m$ 的双向无穷离散中值滤波。对有限序列 $x_0, ..., x_(N-1)$，在满足 $m <= i$ 且 $i+m < N$ 的内部指标采用同一公式，边界指标保留原值，所得边界保护版本在内部与任意双向无穷延拓的滤波值一致。对固定时刻 $t$、空间步长 $h in bb(R)$ 与 $u : bb(R) times bb(R) -> α$，再定义
$ (cal(S)_{m,h} u)(x,t) = op("med")_m(u(x-m h,t), ..., u(x+m h,t)) $,
即一维连续空间中值滤波。
]

#theorem[保边、保平台与空间稳定性][
离散与空间中值滤波都保持值域；固定时间切片时，空间滤波对输入的空间逐点序关系单调，且实值情形下两输出的逐点差不超过模板上输入差的最大值。若
$ x_i = cases(a & i <= i_0, b & i > i_0) $，
则不论 $a, b$ 的大小关系如何，都有 $cal(D)_m x = x$；连续阶跃
$ u(y,t) = cases(a & y <= x_0, b & y > x_0) $
也为 $cal(S)_{m,h}$ 所保持，其中 $h >= 0$。若离散序列在以 $i$ 为端点的左半窗或右半窗上为常数，则滤波不改变 $x_i$；若固定时间的空间切片在区间 $[x-m h,x]$ 或 $[x,x+m h]$ 上恒等于 $u(x,t)$，则空间滤波也不改变中心值。
]

#theorem[脉冲清除][
若 $x : bb(Z) -> α$ 只在有限集合 $S$ 上偏离常数 $c$，且 $|S| <= m$，则 $cal(D)_m x$ 处处等于 $c$。连续情形下，设 $m >= 1$、$h != 0$，若固定时间的空间切片在某个宽度小于 $m abs(h)$ 的区间之外恒为 $c$，则任一模板至多有 $m$ 个采样点落入该区间，从而空间中值滤波对所有 $x$ 都取值为 $c$。
]

#example[三点中值与特征尺度][
当 $m = 1$ 时，
$ op("med")_1(a,b,c) = max(min(a,b), min(max(a,b),c)) $。
在整数序列上，任意幅值的单点脉冲经 $cal(D)_1$ 后完全消失，而支撑于相邻两点的矩形脉冲被逐点保持。反之，真实宽度为 $1$ 的窄脉冲会被 $cal(D)_1$ 削去峰值；连续空间中宽度为 $2h/3 < h$ 的窄支撑脉冲也会被削平。可见中值滤波清除小于半窗尺度的异常，同时削弱真实的窄特征。
]

== 模型降阶中的投影、插值与稳定性

设 $H$ 为实 Hilbert 空间，$U_0,dots.h,U_(M-1)$ 为快照，$Phi=(phi.alt_0,dots.h,phi.alt_(d-1))$ 为标准正交族。定义 POD 投影
$ Pi_Phi v=sum_(j=0)^(d-1) chevron.l v,phi.alt_j chevron.r phi.alt_j, $
并记经验协方差与快照相关矩阵为
$ C_U v=frac(1,M)sum_(m=0)^(M-1) chevron.l U_m,v chevron.r U_m, quad R_(i j)=frac(1,M) chevron.l U_i,U_j chevron.r. $
若 $sigma_0>=dots.h>=sigma_(M-1)>=0$，且 $a_0,dots.h,a_(M-1)$ 是 $R$ 的排序标准正交特征向量，则 Sirovich 模态为
$ phi.alt_j=frac(1,sqrt(M sigma_j))sum_(m=0)^(M-1)a_(j m)U_m, $
并在 $sigma_j=0$ 时约定 $phi.alt_j=0$。连续轨迹情形以 Bochner $L^2$ 内积与积分协方差代替离散平均；双指标快照先展平。拟矩阵的 Gram 矩阵 $U^T V=(chevron.l U_i,V_j chevron.r)$ 与快照矩阵的奇异值分解 $X=Y Sigma Z^T$ 给出同一结论的坐标形式。

#theorem[快照 POD 的最优性与能量恒等式][
设 $(sigma,a)$ 是 $R$ 的排序标准正交特征系统，$phi.alt_j$ 为相应 Sirovich 模态。则
$ sum_(m=0)^(M-1) norm(U_m)^2=M sum_(j=0)^(M-1)sigma_j, $
并且任意 $d$ 维标准正交族的 POD 残差都不小于前 $d$ 个 Sirovich 模态的残差。后者的精确值为
$ sum_(m=0)^(M-1)norm(U_m-Pi_Phi U_m)^2=sum_m norm(U_m)^2-M sum_(j=0)^(d-1)sigma_j. $
连续时间情形的右端是总期望能量减去保留的特征值。
]
#proof[
将 $R$ 正交对角化，$M sigma_j$ 即 $C_U$ 的非零特征值，而 $phi.alt_j$ 是对应标准正交特征向量。沿 $(phi.alt_j)$ 展开每个 $U_m$，由 Parseval 等式即得能量恒等式与残差公式；任意 $d$ 维子空间的尾能量不小于最小的 $M-d$ 个特征值之和，故得最优性。
]

在正定矩阵 $Q$ 定义的加权内积 $x^T Q y$ 下，若 $V^T Q V=I$，则 $Q$-正交投影为 $Pi_(V,Q)=V V^T Q$；对双正交对 $W^T V=I$，斜投影 $P_(V,W)=V W^T$ 幂等。取选择矩阵 $E_p$，DEIM 投影为
$ P_(U,E_p)=U(E_p^T U)^(-1)E_p^T, $
而 Gappy POD 使用伪逆投影 $cal(P)_(M,Z)=M(Z^T M)^+Z^T$，在不假设秩的情形下仍幂等。两侧 TEIM 由两个一维投影夹成，其采样指标在矩形网格上等于两个方向确定性一维 DEIM 指标的笛卡尔积。

#theorem[斜投影范数恒等式与采样误差界][
设 $Q$ 正定，$P^2=P$ 为非零非单位的幂等矩阵，则 Szyld 恒等式
$ norm(I-P)_Q=norm(P)_Q $
成立；退化情形仍有 $norm(I-P)_Q<=norm(P)_Q$。若 $U^T Q U=I$ 且 $E_p^T U$ 可逆，则
$ norm(f-P_(U,E_p)f)_Q<=norm(P_(U,E_p))_Q norm((I-Pi_(U,Q))f)_Q. $
欧氏情形进一步有 $norm(P_(U,E_p))_2=norm((E_p^T U)^(-1))_2$。Gappy POD 的伪逆投影满足相应的 Kato–Szyld 谱误差界；两侧 TEIM 的 Frobenius 误差由两个一维投影误差控制。列线性无关时，贪心 DEIM 的指标互异且 $E_p^T U$ 可逆；矩形网格 TEIM 可由 Kronecker–Khatri–Rao 分解显式求逆。
]

对线性系统 $G v=b$，基矩阵 $Q$ 分别给出 Galerkin 系统 $Q^T G Q z=Q^T b$ 与最小残差 Petrov–Galerkin 系统 $(G Q)^T(G Q)z=(G Q)^T b$。后者在 $G Q$ 单射时对称正定且唯一，并使相对残差 $norm(G Q z-b)_2/norm(b)_2$ 最小；其系数矩阵的条件数是 $G Q$ 条件数的平方。对描述系统
$ H(s)=C(s E-A)^(-1)B+D, $
取试验基 $V$、测试基 $W$，令 $hat(E)=W^T E V$、$hat(A)=W^T A V$、$hat(B)=W^T B$、$hat(C)=C V$。有理 Krylov 基的列由 $(s_i E-A)^(-1)B b_i$ 给出，可在 $s=infinity$ 与 $s=0$ 处匹配 Markov 矩。引入馈通差 $Delta D=D_r-D$ 后，约化矩阵可取
$ hat(A)=W^T A V+C_("dir")^T Delta D B_("dir"), quad hat(B)=W^T B-C_("dir")^T Delta D, quad hat(C)=C V-Delta D B_("dir"), $
从而对任意预设约化馈通 $D_r$ 保持切向插值。

#theorem[描述系统的 Petrov–Galerkin 插值][
设 $s E-A$ 与 $s hat(E)-hat(A)$ 可逆。若 $(s E-A)^(-1)B b in op("range")(V)$，则存在 $z$ 使 $(s hat(E)-hat(A))^(-1)hat(B)b=z$，相应的右切向值插值在全阶与约化传递函数之间成立。若同时对偶条件 $(s E^T-A^T)^(-1)C^T c in op("range")(W)$ 成立，则双线性配对 $c^T H(s)b$ 相等，Hermite 型 resolvent 乘积也匹配。采用上述馈通保持矩阵后，这些结论对任意预设 $D_r$ 成立；扩展 Krylov 条件保证 $s=infinity$ 与 $s=0$ 的矩匹配。
]
#proof[
由范围条件写 $(s E-A)^(-1)B b=V z$，左乘 $s E-A$ 得 $B b=(s E-A)V z$，再左乘 $W$ 得 $hat(B)b=(s hat(E)-hat(A))z$，故约化 resolvent 给出同一 $z$。代回输出即得右插值，对偶与 resolvent 乘积同理。
]

端口哈密顿系统具有形式
$ x'=(J-R)nabla H(x)+B u, quad y=B^T nabla H(x), $
其中 $J^T=-J$、$R$ 半正定。沿轨迹有
$ frac(upright(d) H(x(t)), upright(d) t)=y(t)^T u(t)-nabla H(x(t))^T R nabla H(x(t)), $
积分即得 Willems 耗散不等式 $H(x(t_1))-H(x(t_0))<=integral_(t_0)^(t_1)y(t)^T u(t) dif t$。合同降阶取 $hat(J)=W^T J W$、$hat(R)=W^T R W$、$hat(H)(z)=H(V z)$，保持斜对称性、半正定性与耗散结构；当 $V^T Q V=I$ 且 $W=Q V$ 时，还给出指定点处的切向插值。

最后，定义加权对数 Lipschitz 常数
$ M_Q[F]=sup_(u!=v) frac((u-v)^T Q(F(u)-F(v)), norm(u-v)_Q^2). $
它满足 $-L_Q(F)<=M_Q[F]<=L_Q(F)$，并在平移和正数倍下相应变换。对线性映射 $A$，该常数是矩阵对数范数 $mu_Q(A)$；当 $Q=C C^T$ 且 $C$ 可逆时，$mu_Q(A)$ 等于 $frac(1,2)(C^T A C^(-T)+C^(-1)A^T C)$ 的最大特征值。局部版本 $m_Q^Omega[F](y)$ 只需在含锚点 $y$ 的区域 $Omega$ 上控制单向差商，因而适用于仅在局部耗散或仅有单边增长的非线性场。

#theorem[加权对数 Lipschitz 常数与 Gronwall 界][
设 $Q$ 正定。若扰动轨迹满足 $hat(x)'=f(t,hat(x))+d(t)$，而 $x'=f(t,x)$，且对区间内所有 $t$，映射 $x mapsto f(t,x)$ 的加权对数 Lipschitz 常数不超过 $alpha$，则
$ norm(hat(x)(t)-x(t))_Q<=e^(alpha(t-t_0))norm(hat(x)(t_0)-x(t_0))_Q+integral_(t_0)^t e^(alpha(t-s))norm(d(s))_Q dif s. $
局部区域版本以相应局部常数代替 $M_Q$；当系数仅为可积函数时，相应的带符号 $L^1$ Carathéodory 型 Gronwall 界仍成立。
]
#proof[
令 $e=hat(x)-x$，由对数 Lipschitz 不等式得 $e^T Q e'<=alpha norm(e)_Q^2+norm(e)_Q norm(d)_Q$。于是 $r=norm(e)_Q$ 满足 $r'<=alpha r+norm(d)_Q$，乘积分因子并从 $t_0$ 积分即得结论；局部情形沿轨迹分小段应用后拼接。
]

== 结构化 Hermite 插值、Loewner 实现与加权低秩逼近

本节围绕因子化传递函数
$ H(s)=G(s)K(s)^(-1)F(s) $
讨论保结构约化、切向与 Hermite 插值，以及加权低秩逼近。

#definition[结构化约化与斜投影][
设 $G(s): bb(C)^(p times i)$、$K(s): bb(C)^(i times i)$、$F(s): bb(C)^(i times m)$ 在 $s$ 处取值，$V,W in bb(C)^(i times r)$。定义约化传递函数
$ hat(H)(s)=(G(s)V)(W^H K(s)V)^(-1)(W^H F(s)). $
在 $W^H K(s)V$ 可逆时，右、左频率斜投影为
$ P_r(s)=V(W^H K(s)V)^(-1)W^H K(s), quad P_l(s)=K(s)V(W^H K(s)V)^(-1)W^H, $
二者均为幂等映射，并给出误差分解
$ H(s)-hat(H)(s)=G(s)K(s)^(-1)(1-P_l(s))K(s)(1-P_r(s))K(s)^(-1)F(s). $
]

#theorem[结构化 Hermite 插值][
设 $G,K,F$ 在 $sigma$ 附近复解析，$K(sigma)$ 与 $W^H K(sigma)V$ 非奇异。若 $V$ 的列空间包含 $K(s)^(-1)F(s)$ 在 $sigma$ 处的 $k$ 阶右 Hermite 链，$W$ 的列空间包含对偶链的 $theta$ 阶左 Hermite 链，则 $H$ 与 $hat(H)$ 的相应切向 Hermite 数据在 $sigma$ 处一致到 $k+theta+1$ 阶；交换左右角色时所得双线性转置形式同样成立。
]
#proof[
关键是把误差写成斜投影的乘积。由 $1-P_l$ 与 $1-P_r$ 的幂等性，误差分解中的左右因子分别被 Hermite 子空间条件消去相应阶数；矩阵乘积的非交换 Leibniz 法则与逆矩阵的解析性再把消去阶数提升到 $k+theta+1$。当数据关于共轭成对时，取实部与虚部基相当于作用一个酉坐标变换，传递函数不变，故实化保持同一插值阶数。
]

在节点合并的 Loewner 情形，Hermite 切向 Loewner 实现由输入、输出、描述矩阵与状态矩阵构成，在节点处同时复现右切向值及 Hermite 导数；当节点互异且相应的 $sigma_j E-A$ 可逆时，其 Petrov–Galerkin 约化与原实现精确等价。对两组互异节点，置
$ L_(j i)=frac(overline(v_j)^T r_i-overline(l_j)^T w_i, mu_j-kappa_i), $
则 $L$ 与移位矩阵 $L_s$ 满足 Sylvester 位移方程和单位向量铅笔恒等式，并在 $kappa_i$ 处给出右切向插值；若截断基保持相关列空间，则 SVD 截断后插值仍成立，双侧情形同理。酉块
$ J_2=frac(1,sqrt(2))mat(delim: "(", 1, -i; 1, i) $
满足 $J_2^H J_2=I_2$，用它作块对角坐标变换可把共轭成对的复实现实化而不改变传递函数。

对二阶系统，给定 $A,B$ 与 $v_0$，令
$ v_0, quad v_1=A v_0, quad v_(j+2)=A v_(j+1)+B v_j, $
并定义 $r$ 阶二阶 Krylov 子空间 $cal(S)_r(A,B;v_0)=op("span")\{v_j:j<r\}$；它随 $r$ 单调，且在 $B=0$ 时退化为经典 Krylov 子空间。对二次铅笔
$ cal(P)(s)=s^2M+s C+K, quad H(s)=g^T cal(P)(s)^(-1)f, $
在非奇异移位 $s_0$ 处有矩公式 $H^((j))(s_0)=j!,g^T v_j$，其中 $v_j$ 由移位后的二次铅笔系数生成。若 $V$ 的列空间包含相应右 Krylov 链，且对偶左条件成立，则约化传递函数保持相应阶矩；截断铅笔的系数导数在给定阶数前一致时，预解式的迭代导数亦一致。

标量重心有理函数可由 $(n+1) times (n+1)$ 双对角铅笔 $D(t,w)+s E_n$ 表示，其行列式满足
$ op("det")(D(t,w)+s E_n)=(-1)^n p_"den"(t,w;s), $
故非奇异点由分母零点刻画；在支持节点外以及注入节点处的非奇异点，铅笔二次型等于重心值。取非奇异移位 $D_0=D(t,w)+s_0E_n$ 后，有分解 $D(t,w)+s E_n=D_0(I-(s-s_0)tilde(D))$，其中 $tilde(D)=-D_0^(-1)E_n$，于是 Taylor–Neumann 系数给出 $l$ 阶导数为 $l!,a(f,w)^T tilde(D)^l tilde(b)$，并与 $3 times 3$ 边界箭头铅笔具有相同奇点集。

现在转向加权几何。设 $M_x,M_y$ 为对称半正定矩阵，定义
$ lr(chevron.l Z,W chevron.r)_(M_x,M_y)=sum_(i=1)^m sum_(j=1)^n (M_x Z M_y)_(i j)W_(i j), quad norm(Z)_(M_x,M_y)^2=lr(chevron.l Z,Z chevron.r)_(M_x,M_y). $
当 $M_x,M_y$ 正定时该内积非退化。若 $A_x,A_y$ 半正定并令 $L_x=-M_x^(-1)A_x$、$L_y=-M_y^(-1)A_y$，则
$ lr(chevron.l L_x Z+Z L_y^T,Z chevron.r)_(M_x,M_y)<=0, $
这正是加权反应扩散算子的耗散性。对 $U in bb(R)^(m times r)$、$S in bb(R)^(r times r)$、$V in bb(R)^(n times r)$，加权低秩切空间 $T_(U S V^T)cal(M)_r$ 由
$ delta Z=delta U S V^T+U delta S V^T+U S delta V^T, quad U^T M_x delta U=0, quad V^T M_y delta V=0 $
组成；其规范分解唯一，并可由互补加权投影拆成三块。满足 $U^T M_x U=I_r$、$V^T M_y V=I_r$ 的基称为加权正交基。

#theorem[加权低秩逼近的等价性与最优性][
设 $M_x,M_y$ 正定，$U,V$ 为加权正交基且 $S$ 可逆。加权动态低秩逼近的切空间投影刻画具有四重等价形式；在对角正权重情形，它进一步与广义 QR 及广义 SVD 的最优低秩刻画等价。更具体地，对 $W in bb(R)^(m times n)$，先对
$ upright("diag")(sqrt(d_x)),W,upright("diag")(sqrt(d_y)) $
作秩 $r$ 截断奇异值分解，再反变换得到 $Z_r$，则 $op("rank")(Z_r)<=r$，且 $Z_r$ 在所有此种矩阵中极小化 $norm(W-Z)_(M_x,M_y)$。
]
#proof[
平方根权重把加权 Frobenius 范数化为标准 Frobenius 范数，故标准 Eckart–Young 定理立即给出截断奇异值的最优性；反变换只改变坐标并保持秩与加权正交性。另一方面，切空间的正交分解使把向量场投影到切空间与极小化加权残差给出同一规范更新，从而得到四重等价。
]

== 神经网络：计算图、微分与逼近

设 $G$ 是顶点按拓扑序 $0,dots.h,n-1$ 排列的有向无环计算图，每个顶点 $v$ 带赋范输出空间 $X_v$、参数与局部算子 $f_v$。若 $f_v$ 只通过前驱集 $op("pred")(v)$ 中的坐标依赖上游赋值，则称 $G$ 满足前驱局部性。沿拓扑序可递归定义精确求值、替换顶点集 $P$ 中算子的扰动求值以及截断到前缀 $k$ 的混合轨迹；顶点 $p$ 的局部步跳定义为其替换算子与名义算子在同一上游轨迹上的差。记 $E_P$ 与 $E_0$ 分别为扰动求值与名义求值。

#theorem[计算图的望远镜扰动界][
若对每个 $p in P$，从顶点 $p$ 注入值后的下游传播与读出映射 $phi.alt$ 的复合在包含两端轨迹值的集合上为 $L_p$-Lipschitz，则
$ norm(phi(E_P) - phi(E_0)) <= sum_(p in P) L_p norm(Delta_p) , $
其中 $Delta_p$ 为顶点 $p$ 的局部步跳。若 $phi.alt$ 本身为 $K$-Lipschitz，可将下游传播吸收到因子 $L_p$ 中。
]

前馈网络是上述图的特例。设层宽为 $d_0,dots.h,d_L$，第 $k$ 层为仿射映射 $x|-> W^{(k)}x+b^{(k)}$ 后接一元激活 $sigma_k$，其实现是这些映射的复合。深度为 $L$，隐层数为 $L-1$，标量参数数为
$ sum_(k=1)^L d_k(d_(k-1)+1) . $
若各激活连续，则实现连续；若各激活实解析，则实现实解析，$op("tanh")$ 与 logistic sigmoid 均满足此条件。串行组合合并前一个网络的末层与后一个网络的首层，深度相加减一，且实现等于复合。分层参数与平坦坐标之间存在线性同构。

#theorem[反向传播][
设损失 $cal(J)$ 在输出处可微，各激活在相应预激活处可微。记 $a^((0))$ 为输入，$z^((k))=W^((k))a^((k-1))+b^((k))$，$a^((k))=sigma_k(z^((k)))$，并令 $delta_j^((k))$ 满足
$ delta_j^((k)) = sigma_k'(z_j^((k))) sum_i W_(i j)^((k+1)) delta_i^((k+1)) . $
则对每一层 $k$ 和相应指标有
$ (partial cal(J)) / (partial W_(j u)^((k))) = a_u^((k-1)) delta_j^((k)), quad (partial cal(J)) / (partial b_j^((k))) = delta_j^((k)) . $
因此在平坦参数空间上，方向导数等于梯度与该方向的内积。
]

#proof[
末层的 $delta_j^((L))$ 由输出梯度乘以输出激活导数直接得到。假设第 $k+1$ 层敏感度已知，链式法则给出
$ partial cal(J) / partial a_j^((k)) = sum_i W_(i j)^((k+1)) delta_i^((k+1)) , $
再乘以 $sigma_k'(z_j^((k)))$ 即得递推。对权重 $W_(j u)^((k))$ 求偏导时，链式法则只额外产生因子 $a_u^((k-1))$。
]

对 $n$ 个顶点上的标量信号 $x$，令其均值为 $mu$，方差为 $sigma^2$，并在 $sigma^2>0$ 时定义标准化 $(x_j-mu)/sqrt(sigma^2)$。若一个批量由大小分别为 $n_g$、总顶点数为 $N>0$ 的互不相交图组成，则批量方差满足加权总方差分解
$ sigma_"batch"^2 = sum_g frac(n_g, N) sigma_g^2 + sum_g frac(n_g, N)(mu_g - mu_"batch")^2 . $
单图批量时批量标准化与单图标准化一致；若各图具有相同均值与方差，则批量标准化与逐图标准化重合。

在有限神经元集 $iota$ 上，取对称且零对角的权重矩阵 $W$ 与阈值 $theta$，定义能量
$ E(s) = -frac(1,2) s^("T") W s + theta^("T") s , quad h(s)=W s-theta . $
若状态 $s'$ 只将第 $i$ 坐标改为 $v$，则
$ E(s')-E(s) = -(v-s_i) h_i(s) . $
异步更新把第 $i$ 坐标置为 $1$（$h_i(s)>=0$）或 $-1$（$h_i(s)<0$）。

#theorem[Hopfield 网络的能量单调性][
在良构 Hopfield 网络的双极状态上，异步单神经元更新从不增加能量；若该更新确实翻转第 $i$ 个神经元，则能量严格下降 $2 abs(h_i(s))$。由于状态数有限，任一严格改变的异步轨迹必在有限步内进入固定点，而固定点是单翻转局部最小。全局最小总是存在，但固定点未必是全局最小。
]

对 ReLU 网络，固定所有隐藏层的激活符号得到一个激活模式 $a$；相应激活片段定义为 $cal(R)_Phi(a)=\{x mid frak(A)_Phi(x)=a\}$。

#theorem[ReLU 激活片段的凸性与仿射性][
每个 ReLU 激活片段 $cal(R)_Phi(a)$ 都是凸集，并且在该片段上网络实现 $Phi_("ReLU")$ 等于一个仿射映射。
]

此外，任意 $k$ 个互异输入点及任意目标向量都可由深度 $2$、隐宽 $3k$ 的 ReLU 网络精确插值；若两个输入点重合而目标不同，则任何激活函数都不可能实现插值。

#theorem[万能逼近与定量速率][
在任意实赋范空间的紧集上，$1$-Lipschitz 标量函数可由非扩张前馈网络一致逼近。在 $bb(R)^d$ 的紧集上，单隐层 $op("tanh")$ 网络可同时按函数值与 Fréchet 导数范数逼近任意多元多项式。多元 Hölder 函数与广义带限函数可由深度 ReLU 网络逼近，并具有显式的深度与参数界；Hölder 情形允许去掉测度任意小的例外集。对深度预算 $D$、参数预算 $W$ 的 ReLU 函数类，其 Pollard 伪维数不超过 $64 W D log W$（$W>=2$）。
]

周期二维“same”卷积由模 $p$ 的环绕索引给出，与循环平移等变，且对输入矩阵连续、任意阶可微，核的零填充嵌入不改变输出。门控线性单元的前向映射
$ W_("down")((W_("up") X) dot.o phi(W_("gate") X)) $
可按隐神经元分解为秩一贡献之和；当 $W_("down") op("diag")(s)=0$ 时，同步置零相应的行列不改变结果。前向区间传播与 CROWN 反向仿射界给出的包络对相应激活映射可靠。

== Kolmogorov–Arnold 网络、sigmoidal 核与卷积算子

下面把三类对象放在同一分析框架中：一维边激活的多层复合、sigmoidal 核的局部平均，以及多通道卷积的平移等变。

#definition[Kolmogorov–Arnold 层与链][
设输入维数 $n_("in")$、输出维数 $n_("out")$。未缩放层由一元边激活 $φ_(j i): bb(R) -> bb(R)$ 给出，前向计算与边评估矩阵为
$ (Φ(x))_j = ∑_(i=1)^(n_("in")) φ_(j i)(x_i), quad A_Φ(x)=(φ_(j i)(x_i))_(j i). $
因此 $A_Φ(x) 1 = Φ(x)$。再给定矩阵 $M=(m_(j i))$、$W=(w_(j i))$ 和基础激活 $σ$，缩放残差层定义为
$ (Φ^*_(M,W,σ)(x))_j = ∑_i m_(j i) φ_(j i)(x_i) + ∑_i w_(j i) σ(x_i). $
多层链按层复合；在隐藏层过渡后逐坐标施加 $"tanh"$ 夹紧，最终层不夹紧。每层边激活的连续性和 $C^r$ 光滑性沿链继承。
]

#theorem[Kolmogorov–Arnold 表示与夹紧可达性][
两层架构 $[n,2n+1,1]$ 精确实现经典叠加
$ ∑_(h=1)^(2n+1) α_h (∑_(g=1)^n β_(h g)(x_g)). $
隐藏层逐坐标 $"tanh"$ 夹紧使每个中间坐标严格落在 $(-1,1)$；只要倒数第二层宽度至少为 $1$，对任意基础激活、输入与目标向量，存在链使夹紧后的最终输出等于该目标。连续性与光滑性逐层继承，欧氏空间版本相同。
]

#definition[sigmoidal 核与离散矩][
称可测函数 $σ: bb(R)->bb(R)$ 为 sigmoidal，若 $lim_(x -> -infinity) σ(x)=0$ 且 $lim_(x -> infinity) σ(x)=1$。Costarelli–Spigler 正则 sigmoidal 还满足连续、$σ(0)=1/2$、$σ(-x)=1-σ(x)$、$0<=σ(x)<=1$，以及某个 $β>1$ 下当 $x -> infinity$ 时 $1-σ(x)=O(|x|^(-β))$。中心核和张量核为
$ φ_σ(x)=frac(σ(x+1)-σ(x-1),2), quad Φ_σ(x)=∏_(i=1)^d φ_σ(x_i). $
对一元核 $φ$，定义 $r$ 阶离散绝对矩
$ m_r(φ)=sup_(x in bb(R)) ∑_(k in bb(Z)) |x-k|^r |φ(x-k)|. $
]

#theorem[单位分解与矩有限性][
对单调 sigmoidal 函数 $σ$，中心核满足整数平移单位分解
$ ∑_(k in bb(Z)) φ_σ(x-k)=1. $
若 $σ$ 还是正则的，则在 $[0,1]$ 上有
$ φ_σ(1) <= ∑_(k=0)^n φ_σ(n x-k) <= 1, $
其 $d$ 维张量版本也满足相应的 $φ_σ(1)^d$ 下界与 $1$ 上界。若 $σ$ 具有 $O(|x|^(-β))$ 尾部且 $β>1$，则 $0<=r<β-1$ 时 $m_r(φ_σ)<infinity$；logistic sigmoid 与归一化双曲正切 $( "tanh"(x)+1)/2$ 对所有 $r>=0$ 都有有限离散矩。
]

#definition[卷积层与填充][
设输入通道数 $C_("in")$、空间尺寸 $H×W$，卷积核尺寸 $k_H×k_W$，输出通道数 $C_("out")$。有效卷积的输出尺寸为 $"validOutDim"(m,k)=m+1-k$（当 $m<k$ 时取 $0$）。带偏置 $b_o$ 的二维层计算
$ (L_* x)_(r,s,o)=b_o+∑_(c=1)^(C_("in"))∑_(u=0)^(k_H-1)∑_(v=0)^(k_W-1) K_(o,c,u,v)x_(r+u,s+v,c). $
Same 填充沿每个空间轴在两侧共加 $k-1$ 个零，起始偏移为 $floor((k-1)/2)$。带步长 $s_H,s_W$ 的版本在相应坐标上乘以步长，输出尺寸为 $floor((m+2p-k)/s)+1$，前提是 $s>0$ 且 $m+2p>=k$。参数个数为 $C_("out")(C_("in")k_H k_W+1)$。二维特征张量可用通道优先或像素主序表示，二者与行主展平的坐标向量之间都有线性同构。
]

对 $2×2$ 平均池化 $"avgPool2x2"$、最近邻上采样 $"upsample2x2"$ 以及逐通道批归一化 $N$，其参数为 $(μ_c,v_c,γ_c,β_c)$，且 $N$ 的逐通道作用为 $γ_c(x_c-μ_c)/sqrt(v_c+ε)+β_c$。同 padding 卷积 $K$ 的核 Frobenius 范数记作 $norm(K)_F$。给定标量激活 $a$，卷积残差块为
$ T(X)=X-h K_1 (a (N(K_2 X))). $

#theorem[卷积残差块的稳定性][
平均池化满足 $norm("avgPool2x2"(x))_2 <= 1/2 norm(x)_2$，上采样满足 $norm("upsample2x2"(x))_2 = 2 norm(x)_2$，并且池化是上采样的左逆。批归一化的欧氏 Lipschitz 常数为
$ L_N=sup_c frac(|γ_c|, sqrt(v_c+ε)), $
同 padding 卷积 $K$ 的 Lipschitz 常数为 $L_K=sqrt(k_H k_W) norm(K)_F$。若激活 $a$ 是 $K_a$-Lipschitz，则残差块满足
$ norm(T(X)-T(Y))_2 <= (1+|h| L_1 K_a L_N L_2) norm(X-Y)_2. $
]

卷积层的零偏置保持加法，并在单位步长下满足平移等变；带步长层在行主展平下等价于块 Toeplitz 仿射层，权值共享使其参数严格少于稠密层（当核空间点数不超过输入空间点数且输出空间点数大于一时）。多层卷积链展平为前馈网络时保持深度和隐藏层数，并保持实现；矩阵状态与矩阵对代理给出等价计算。以五点差分模板作 $3×3$ 卷积核，可在内部节点实现二阶精度的离散拉普拉斯算子并湮灭常数场。

== 非线性方程、数值微分与最优恢复

#definition[残量 Armijo 条件][
设 $E$ 为实赋范空间，$F:E -> E$。若 $omega>0$ 且
$ norm(F(x + omega d)) < (1 - alpha omega) norm(F(x)), $
则称步长 $omega$ 在 $x$ 沿方向 $d$ 满足残量 Armijo 条件。有限维情形中记 $norm(r)_2$ 为欧氏范数；相对、绝对与发散判据分别由 $norm(F(x))_2 < epsilon_r norm(F(x_0))_2$、$norm(F(x))_infinity < epsilon_a$ 与 $epsilon_d < norm(F(x))_2$ 给出。
]

#theorem[非精确 Newton 的 Armijo 下降][
设 $F$ 在 $x$ 处可微，导数为 $J$，且 $F(x) != 0$。若非精确 Newton 方向 $d$ 满足 $norm(J d + F(x)) <= eta norm(F(x))$ 且 $alpha + eta < 1$，则所有充分小的 $omega>0$ 均满足残量 Armijo 条件；对任意 $0<gamma<1$，某一步长 $gamma^m$ 被接受。对精确 Newton 方向 $J d = -F(x)$，条件简化为 $alpha<1$。若 $J$ 在半径 $norm(d)$ 的闭球上 $L$-Lipschitz，则
$ norm(F(x + omega d) - F(x) - omega J d) <= (L/2) norm(d)^2 omega^2, $
且当 $L norm(d)^2 omega < 2(1-alpha) norm(F(x))$ 时该步被接受；在简单根附近由此得到统一的单位步长接受域。根处不存在可接受步长，且 $alpha omega >= 1$ 时条件也不可能成立。
]

#proof[
将一阶展开写成 $F(x + omega d) = (1 - omega) F(x) + omega (J d + F(x)) + o(omega)$。由非精确条件，
$ norm(F(x + omega d)) <= (1 - omega + omega eta) norm(F(x)) + o(omega), $
而 $alpha + eta < 1$，故充分小的 $omega$ 使右端小于 $(1 - alpha omega) norm(F(x))$。取 $gamma^m -> 0$ 即得几何回溯的存在性。Lipschitz 情形用带积分余项的泰勒公式控制 $o(omega)$，直接得到二阶余项界与接受判据。
]

为同时取得一阶与高阶导数，使用向量对偶数。其元素为 $(a,w) in bb(R) times bb(R)^rho$，乘法为 $(a,w)(b,v)=(a b, a v + b w)$。对光滑映射 $f:bb(R)^sigma -> bb(R)^iota$、点 $x$ 与切矩阵 $D$，前向模式返回 $(f(x), J_f(x)D)$；该规则与复合相容。反向伴随 $(x,y) -> J_f(x)^T y$ 的前向-反向导数收缩加权 Hessian，令伴随切向量为零即得 Hessian–向量积。若 $f$ 在简单根 $r$ 附近 $C^4$，其局部逆 $g$ 在 $0$ 处满足
$ g'(0) = (f'(r))^(-1), quad g''(0) = -f''(r)/(f'(r))^3, $
三、四阶导数由同一链式法则给出。另一方面，令 $h=b-a$、$theta=(X-a)/h$，匹配两端函数值与一阶导数的三次 Hermite 多项式为
$ p(X) = (1+2 theta)(theta-1)^2 y_0 + theta(theta-1)^2 h y_0^{(1)} + theta^2(3-2 theta) y_1 + theta^2(theta-1) h y_1^{(1)}. $
若 $g$ 为 $C^4$ 函数，则 Hermite–Genocchi 余项为四阶差商乘 $(z-y_0)^2(z-y_1)^2$，从而
$ abs(g(z)-p(z)) <= (M_4/24) abs(z-y_0)^2 abs(z-y_1)^2, $
其中 $M_4$ 为四阶导数上界。

#theorem[迭代法的收敛与延拓][
设 $F(x)=A(x)x-b(x)$，$G(x)=A(x)^(-1)b(x)$。若 $G$ 在不变凸集上为 $K<1$ 的压缩，则 Picard 迭代及其松弛 $G_omega(x)=(1-omega)x+omega G(x)$（$0<omega<=1$）几何收敛到唯一解；先作若干步 Picard 再切换 Newton 的混合格式保持全局收敛，并在进入简单根的二次收敛域后按 Newton 界收敛。若 $F(x_s)=0$，$J$ 为 $L$-Lipschitz 且 $norm((J(x))^(-1)) <= M$，则当 $norm(x^0 - x_s) < 2/(M L)$ 时，Newton 迭代保持在该闭球中并满足
$ norm(x^(k+1) - x_s) <= (M L/2) norm(x^k - x_s)^2. $
Davidenko 恒等式 $D_x H(x,t) v + D_t H(x,t)=0$ 决定同伦零曲线的速度；当 $D_x H$ 可逆时它唯一确定延拓速度，局部解支在全局非奇异条件下拼接为唯一连续解支。仿射子空间上的非精确 Newton 与自适应强迫 $eta_k = op("min")(eta_0, nu norm(F(x^k)))$ 保持局部二次收敛与残量下降；GMRES 迭代保持在相应不变子空间中。一维中点平均迭代与标量 Newton 迭代在给定导数条件下全局单调收敛。
]

在最优恢复中，设 $V$ 为实 Hilbert 空间，$A subset.eq V$ 非空有界。令 $R_A(v)$ 为 $norm(u-v)$ 在 $u in A$ 上的上确界，$op("rad")(A)$ 为 $R_A(v)$ 在 $v in V$ 上的下确界，达到下确界者为 $A$ 的 Chebyshev 中心。又设观察映射 $cal(I):V -> Y$、目标映射 $cal(S):V -> Z$，其中 $Z$ 为度量空间，$W$ 为凸、平衡、吸收集。对观察值 $z$，记纤维为 $W$ 中满足 $cal(I)(u)=z$ 的元素，目标值集为其 $cal(S)$-像；信息半径是这些目标值集的 Chebyshev 半径在 $z in cal(I)(W)$ 上的上确界。恢复算子 $cal(R):Y -> Z$ 的最坏误差是 $d(cal(S)(u), cal(R)(cal(I)(u)))$ 在 $u in W$ 上的上确界，内禀误差则是其对所有 $cal(R)$ 的下确界。

#theorem[Chebyshev 中心与最优恢复对偶][
在实 Hilbert 空间中，每个非空有界集有唯一 Chebyshev 中心；若该集闭凸，则中心属于它。对任意观察与目标映射及容许集 $W$，内禀恢复误差等于信息半径，因此逐纤维选取 Chebyshev 中心给出最优恢复算子。目标为实值时，纤维中点算子无条件最优。若观察与目标均为线性且 $W$ 非空、凸、对称，则 Micchelli–Rivlin 恒等式成立：信息直径等于 $W$ 与观察核交集中目标范数上确界的两倍；目标为实线性泛函时，信息半径等于该核上的目标绝对值上确界。Chebyshev 中心恢复在任意有界模型类上达到最优最坏误差，且该误差介于零空间切片直径的一半与直径之间。连续函数空间上的 $L^2$ 熵球与 Lipschitz 类均为容许集，并由该框架给出有限正信息半径。
]

#proof[
唯一性来自 $R_A$ 的平行四边形不等式：
$ R_A((v+w)/2)^2 + norm(v-w)^2/4 <= (R_A(v)^2 + R_A(w)^2)/2, $
故两个极小点重合；闭凸成员性由将点投影到该闭凸集得到。任一恢复算子的误差按信息纤维分解为各目标值集 Chebyshev 离心率的上确界，逐纤维取下确界即得 Golomb–Weinberger 对偶。纤维中点给出实值情形的最优性。线性情形中，同一纤维内两点之差落在 $W$ 与观察核的交集中，目标值集的直径等于目标范数最大值之两倍；半径等于半直径即得 Micchelli–Rivlin 恒等式。
]

最后，两步超二次误差递推 $abs(e_(n+2)) <= C (abs(e_n) abs(e_(n+1)))^2$ 的临界阶是 $p^2=2p+2$ 的正根 $p=1+sqrt(3)$。当最大初始误差小于 $C^(-1/3)$ 时误差趋于零；若相邻乘积比趋于 $L>0$，则对数比趋于 $1+sqrt(3)$，相邻比趋于 $L^(1/sqrt(3))$。此小性条件不可去掉：常值序列 $e_n=1$ 满足 $C=1$ 的递推却不趋于零。

== 连续模量与 Peetre $K_2$-泛函

本节在单位区间 $I=[0,1]$ 与单位正方形 $I^2$ 上讨论连续函数的二阶连续模量及 Peetre $K_2$-泛函，并以连续模量控制后者。记 $C(I)$、$C(I^2)$ 为相应的一致范数空间，$C^2$ 表示二阶连续可微函数空间。

#definition[连续模量][
设 $f in C(I^2)$，$delta_1,delta_2,delta >= 0$。定义箱模量与欧氏模量
$ omega(f;delta_1,delta_2)=op("sup") lr(\{ abs(f(p)-f(q)) | p,q in I^2, abs(p_1-q_1)<=delta_1, abs(p_2-q_2)<=delta_2 \}), $
$ omega(f;delta)=op("sup") lr(\{ abs(f(p)-f(q)) | p,q in I^2, norm(p-q)<=delta \}), $
以及关于第一变量的部分模量
$ omega^1(f;delta_1)=op("sup") lr(\{ abs(f(x_1,y)-f(x_2,y)) | abs(x_1-x_2)<=delta_1, y in I \}). $
以下上确界均与 $0$ 合并，空集时取 $0$。当 $f in C(I)$ 时，其二阶连续模量定义为
$ omega_2(f;delta)=op("sup") abs(f(x+2h)-2f(x+h)+f(x)), $
其中 $h>0$、$h<=delta$，且 $x,x+h,x+2h in I$。对 $f in C(I^2)$，将 $h$ 换成步向量并对正方形内的二阶差分取上确界，得到二维二阶连续模量 $omega_2(f;delta)$。
]

#definition[Peetre $K_2$-泛函][
对 $f in C(I)$ 与 $delta >= 0$，令
$ K_2(f,delta)=op("inf") lr(\{ norm(f-g)_(C(I)) + delta norm(g'')_(C(I)) | g in C^2(I) \}). $
对 $f in C(I^2)$，令
$ K_2(f,delta)=op("inf") lr(\{ norm(f-g)_(C(I^2)) + delta norm(g)_(C^2(I^2)) | g in C^2(I^2) \}), $
其中
$ norm(g)_(C^2(I^2)) = sum_(i+j <= 2) norm(partial_x^i partial_y^j g)_(C(I^2)). $
光滑函数均限制于相应的区间或正方形。显然 $K_2(f,delta)>=0$，且它关于 $delta$ 单调不减。
]

#theorem[连续模量的基本估计][
设 $f in C(I^2)$，$p,q in I^2$，$delta_1,delta_2>0$。则
$ abs(f(p)-f(q)) <= lr((1+abs(p_1-q_1)/delta_1)) lr((1+abs(p_2-q_2)/delta_2)) omega(f;delta_1,delta_2). $
对 $lambda_1,lambda_2 >= 0$，有
$ omega(f;lambda_1 delta_1,lambda_2 delta_2) <= (1+lambda_1)(1+lambda_2) omega(f;delta_1,delta_2). $
当 $norm(p-q)<=delta$ 时 $abs(f(p)-f(q))<=omega(f;delta)$；并且
$ abs(f(t,s)-f(x,s)) <= lr((1+abs(t-x)/delta_1)) omega^1(f;delta_1). $
对二阶连续模量，减去任一仿射函数不改变其值；在区间上它关于反射 $x |-> 1-x$ 不变，且对 $lambda >= 0$、$delta>0$ 满足
$ omega_2(f;lambda delta) <= (1+lambda)^2 omega_2(f;delta); $
当 $lambda=m in NN$ 时右侧可精确取为 $m^2$。此外 $0<=omega_2(f;delta)<=4 norm(f)_(C)$，且 $lim_(delta -> 0) omega_2(f;delta)=0$。
]

#proof[
对一阶模量，用中间分点把 $p$ 到 $q$ 的坐标增量分成不超过给定尺度的若干步，每一步的变差由模量定义控制，累加后即得两个因子；缩放界由细分区间并重复此估计得到。对二阶模量，仿射函数的二阶差分为零，反射只是重新排列区间内的增量，尺度估计则来自二阶差分在细分下的可加性及凸性计数。最后，$f$ 的一致连续性保证所有充分小的二阶差分同时受控，从而模量在原点趋于零。
]

#theorem[一维 Taylor 余项与 DeVore–Lorentz 上界][
对 $g in C^2(I)$ 及 $x,t in I$，有
$ abs(g(t)-g(x)-g'(x)(t-x)) <= 1/2 norm(g'')_(C(I)) abs(t-x)^2. $
对任意 $f in C(I)$ 与 $delta >= 0$，则
$ K_2(f,delta) <= 27 omega_2(f;sqrt(delta)), quad K_2(f,0)=0. $
]

#proof[
Taylor 余项由对 $g'$ 积分两次直接得到。为估计 $K_2$，先把 $f$ 作保持二阶差分的 Hestenes 边界反射并延拓到整个实轴，再取两次迭代的 Steklov 平均作为光滑逼近。该平均的二阶导数可写成二阶差分的平均，因此逼近误差与 $delta$ 乘二阶导数范数都能由 $omega_2$ 控制；将平滑步长取为 $sqrt(delta)$ 的数量级即得常数 $27$。当 $delta=0$ 时，二阶连续可微函数在 $C(I)$ 中稠密，故下确界为零。这也解释了函数 $t$ 的二阶模量为零，而 $t^2$ 在尺度 $1/4$ 处具有严格正模量。
]

在二维情形，二阶 Taylor 余项受 $norm(g)_(C^2(I^2))$ 与步长平方的常数倍控制；结合局部 Peano 估计，余项在步长趋于零时为 $o(norm(p-q)^2)$。为处理边界，沿四条边依次作保持二阶差分的一维奇反射。

#proposition[Hestenes 边界反射][
对任意 $f in C(I^2)$，上述逐边反射给出连续延拓 $F in C(RR^2)$，使 $F=f$ 于 $I^2$，且
$ norm(F)_(C(RR^2)) <= 169 norm(f)_(C(I^2)). $
在 $I^2$ 的 $h$-邻域（$0<h<=1/8$）上，$F$ 的联合二阶差分受 $omega_2(f;dot.op)$ 的一绝对倍数控制。
]

#proof[
先对一个坐标反射，再对另一坐标反射；一维构造保证二阶中心差分跨过边界时连续，边界与角点处的值也彼此相容，故所得 $F$ 全局连续并在 $I^2$ 上与 $f$ 重合。远离正方形的区域按反射链逐层估计，至多累乘得到常数 $169$；联合二阶差分则按反射层数相加，并由 $f$ 在 $I^2$ 上的二阶模量控制。
]

记步长为 $h>0$ 的一维 Steklov 平均为
$ S_h phi(x) = 1/h integral_(x-h/2)^(x+h/2) phi(u) dif u, $
二维时取张量积并迭代两次。此类平均将二阶偏导数表示为相应二阶差分的平均，因而可直接应用连续模量估计。

#theorem[二维 $K_2$-泛函上界][
对任意 $f in C(I^2)$，有 $K_2(f,0)=0$。存在绝对常数 $C>0$，使对一切 $delta >= 0$，
$ K_2(f,delta) <= C lr( omega_2(f;sqrt(delta)) + op("min")(1,delta) norm(f)_(C(I^2)) ). $
此外，对每个 $delta>0$，可选取仿射函数 $L(x,y)=a x+b y+c$，使上界中不再出现 $norm(f)_(C(I^2))$ 项，而仅出现 $omega_2(f-L;sqrt(delta))$ 的普适常数倍。
]

#proof[
用 Hestenes 延拓把 $f$ 延至平面，再作两次迭代的张量积 Steklov 平均得到光滑函数 $g_h$。由二阶导数的差分表示，逼近误差和 $delta norm(g_h)_(C^2(I^2))$ 分别受 $omega_2(f;h)$ 及与 $h$ 有关的范数项控制；选择 $h$ 与 $sqrt(delta)$ 同阶，并用 $g=0$ 给出的平凡界处理大尺度，即得 Butzer–Berens 型估计。最后，将适当仿射函数从 $f$ 与逼近函数中同时减去，可消去整体范数项，留下仅由二阶模量控制的部分。零函数及 $x^2$ 在尺度 $1/4$ 处的行为表明这些界并非恒等平凡。
]

== 数值求积的误差核与结构化节点

#definition[复合中点与梯形求积][
设 $f:[a,b] -> bb(R)$，$N >= 1$，置 $h=(b-a)/N$。$N$ 段复合中点与复合梯形公式分别为
$ M_N(f) = h sum_(j=0)^(N-1) f(a+(j+1/2)h), quad T_N(f) = h lr(1/2 f(a) + sum_(j=1)^(N-1) f(a+j h) + 1/2 f(b)) . $
对 $f in C^2[a,b]$，单区间校正梯形公式
$ Q_("CT")(f) = (b-a)/2 (f(a)+f(b)) - (b-a)^2/12 (f'(b)-f'(a)) $
对三次多项式精确；其误差可写为皮亚诺核 $K_("CT")(x)=((x-a)(x-b)+(b-a)^2/6)/2$ 与 $f''$ 的积分。更一般地，$[0,1]$ 上的插值型求积由节点 $xi_j$ 和权 $w_j = integral_0^1 L_j(t) dif t$ 给出，其中 $L_j$ 为 Lagrange 基；若它对所有次数不超过 $d$ 的多项式精确，则称其具有 $d$ 阶精确度。
]

#theorem[中点与梯形误差][
设 $M_2 = op("sup")_(x in [a,b]) abs(f''(x))$。则
$ abs(integral_a^b f(x) dif x - M_N(f)) <= M_2 (b-a)^3/(24 N^2), $
常数在 $f(x)=x^2$ 上取到。若 $gamma>0$ 且 $f'$ 在 $[a,b]$ 上满足 $gamma$-Hölder 条件 $abs(f'(t)-f'(s)) <= C abs(t-s)^gamma$，则单区间梯形误差不超过 $C(b-a)^(gamma+2)/(4(gamma+2))$；$N$ 段复合梯形的振荡型估计为
$ abs(integral_a^b f(x) dif x - T_N(f)) <= (b-a)^2/(8N) (M_1-m_1), $
其中 $m_1 <= f'(x) <= M_1$。在 $m_2 <= f''(x) <= M_2$ 而无需 $f''$ 连续时，
$ abs(integral_a^b f(x) dif x - Q_("CT")(f)) <= (b-a)^3/(36 sqrt(3)) (M_2-m_2), $
严格优于相应的 $1/48$ 系数。偶阶闭 Newton--Cotes 公式则有 Steffensen 型中值余项。
]

#proof[
中点估计把每个小区间上的积分与中点值之差用二阶 Taylor 余项控制并求和，$x^2$ 的情形说明常数不可改进。梯形估计来自一阶皮亚诺核；校正梯形只需考察核的变号区间并积分 $abs(K_("CT"))$，$sqrt(3)$ 正来自核的两个零点。复合 Newton--Cotes 的中值余项则由标准化区间上的核积分得到。
]

#definition[高斯型求积][
设 $mu$ 为区间 $I$ 上的有限正 Borel 测度，$pi_n$ 为关于 $mu$ 的 $n$ 次正交多项式。以 $pi_n$ 的零点 $x_i$ 为节点、以
$ w_i = integral_I L_i(x) dif mu(x), quad L_i(x)= product_(j != i) (x-x_j)/(x_i-x_j) $
为权的公式称为 $n$ 点高斯求积。Legendre 测度给出 Gauss--Legendre 公式；加入端点得到 Gauss--Lobatto 公式，固定一个端点得到 Gauss--Radau 公式；标准高斯测度与 Gamma 测度 $x^alpha e^(-x) dif x$（$alpha > -1$）分别给出 Gauss--Hermite 与广义 Gauss--Laguerre 公式。
]

#theorem[高斯求积的精确度与稳定性][
标准 $n$ 点高斯公式对次数不超过 $2n-1$ 的多项式精确，且所有 $w_i>0$；多项式 $pi_n^2$ 说明次数 $2n$ 的精确性一般不成立。对 $p+1$ 个节点，Gauss--Legendre 的精确度为 $2p+1$，Gauss--Lobatto 为 $2p-1$，Gauss--Radau 为 $2p$。Gauss--Lobatto--Legendre 节点是 $[-1,1]$ 上的全局 Fekete 点，且其 Lagrange 基满足 Fejér 界
$ sum_j L_j(t)^2 <= 1 quad (t in [-1,1]), $
等号仅在节点处成立；其 Lebesgue 常数由 $C(1+log p)$ 控制。若 $f$ 连续且 $e^(r x) f(x)$ 在 $[0,infinity)$ 上有界，$r>0$，则尺度化 Gauss--Laguerre 求积当 $n -> infinity$ 时收敛到 $integral_0^infinity f(x) dif x$。
]

#proof[
精确性由带余除法 $q=a pi_n+b$（$deg b<n$）及正交性得到，正权由 $L_i^2$ 的非负性得到。Fekete 性由 Fejér 和平方恒等式与 Vandermonde 行列式比较推出；Gauss--Laguerre 的收敛则先用多项式矩估计控制指数权，再作多项式逼近。
]

#definition[周期、圆盘与有理轮廓求积][
设 $p_0 in bb(R)^2$、$r>0$，记连续圆周平均与离散周期梯形平均为
$ A(f,p_0,r)=1/(2pi) integral_0^(2pi) f(p_0+r(cos theta, sin theta)) dif theta, quad A_n(f,p_0,r)=1/n sum_(k=0)^(n-1) f(p_0+r(cos theta_k, sin theta_k)), $
其中 $theta_k=2pi k/n$。两点圆外推为 $1/3 lr(4 A(f,p_0,R/2)-A(f,p_0,R))$，其离散版本以 $A_n$ 替代 $A$。端点奇异积分采用 Takahasi--Mori 双指数变换
$ psi(t)=tanh(pi/2 sinh t), quad x_(a,b)(t)=(a+b)/2+(b-a)/2 psi(t), quad w_(a,b)(t)=(b-a)/2 psi'(t). $
对于复平面加权弧或 Banach 代数中的元素 $a$，以单极点有理函数 $r(s)=C_0+sum_k w_k/(s-z_k)$ 逼近轮廓跳量，便得到 $sum_k w_k f(z_k)$ 及算子逼近 $sum_k w_k f(z_k)(z_k-a)^(-1)$。
]

#theorem[周期、圆盘与端点奇异求积][
周期梯形平均对所有次数小于 $n$ 的三角多项式精确；由 $2m$ 个等距节点构成的 Kress 对数权对所有次数不超过 $m$ 的三角多项式精确。设 $f in C^3$ 且 $n>=3$，则圆周平均的离散误差不超过 $M_3 abs(r)^3/3$，两点外推与完全离散外推分别不超过 $M_3 abs(R)^3/12$ 和 $M_3 abs(R)^3/4$；带次数 $d_w$ 的三角权时需 $n>d_w+2$，误差仍为 $O(abs(r)^3)$。双指数变换给出无需端点有界性的换元公式
$ integral_(bb(R)) f(x_(a,b)(t)) w_(a,b)(t) dif t = integral_a^b f(x) dif x, $
并对代数端点奇性给出双指数尾部与收敛性。
]

#proof[
圆周误差由三次 Taylor 余项沿圆积分并利用离散三角正交性得到；两圆外推消去二阶径向项，故常数由 $1/3$ 改善为 $1/12$。Kress 精确性只需核的对数 Fourier 矩；双指数误差则分为无限格点的混叠项与由 $delta(t) <= 2 exp(-pi abs(sinh t))$ 控制的截断尾部。
]

高频振荡积分可将两点 Hermite 插值乘以 $e^(i omega t)$ 后精确积分，所得 Hermite--Filon 公式对次数不超过 $2s+1$ 的多项式精确，误差受 $M(b-a)^(s+1) min((b-a)^(s+2), abs(omega)^(-s-2))$ 控制。Dunford 有理逼近的误差由内外轮廓上的一致逼近误差与轮廓长度控制；二维 Duffy 变换把角点奇性化为权因子 $sigma$，并与张量积求积的迭代精确性相容。交错点 Birkhoff--Rott 算子经离散 Fourier 对角化，其奇半角余切和在 $1<=k<M$ 时等于 $-i M$，在 $0$ 与 $M$ 处为零。

== 数值求积的误差结构

#definition[节点求积与精确阶][设 $Omega subset bb(R)^d$ 可测，节点求积规则 $xi=(x_j,w_j)_{j=1}^J$ 定义为
$ Q(xi,f) = sum_(j=1)^J w_j f(x_j). $
若对每个总次数不超过 $p$ 的多项式 $P$ 均有 $Q(xi,P)=integral_Omega P$，则称 $xi$ 在 $Omega$ 上 $p$ 阶精确。随机规则 $mu$ 若几乎处处 $p$ 阶精确，且对每个可积 $f$ 都有 $bb(E)_mu Q(xi,f)=integral_Omega f$，则称其无偏。复合规则将 $[a,b]$ 等分为 $J$ 个子区间，并在每个子区间上施加同一局部规则；高维情形按坐标取张量积。]

端点、中点、梯形与 Simpson 规则构成一维复合求积的基本族，其误差可由 Peano 核、Euler–Maclaurin 展开或广义 Rolle 余项统一分析。

#theorem[一维复合求积的误差][设 $h=(b-a)/J$。复合左右端点规则之差为 $h(f(b)-f(a))$，二者平均即梯形规则，且中点规则满足 $M_L=2T_{2L}-T_L$。若 $f$ 分段 $C^2$ 且 Lipschitz，则复合梯形误差为 $O(h^2)$，折点函数 $|t-1/2|$ 使 $1/4$ 常数达到最优；端点规则在 $C^1$ 下为 $O(h)$，加入一阶 Euler–Maclaurin 边界项后，一阶修正的余项为 $O(h^2)$。中点规则的全阶 Euler–Maclaurin 展开由偶 Bernoulli 多项式给出，系数满足 $|B_{2r}(x)/(2r)!| <= 1/(12(2 pi)^{2r-2})$；当奇数阶端点导数相同时，相应边界项全部消失。Simpson $1/3$ 规则对三次多项式精确，对 $C^4$ 函数的误差为 $O(h^4)$，而 $x^4$ 使 $1/2880$ 的尖锐常数饱和；$3/8$ 规则同样三次精确。Taylor 展开的中点规则 $E_{L,K}$ 对 $2K+1$ 次多项式精确，误差由 $2K+2$ 阶导数控制，并在 $x^{2K+2}$ 上达到尖锐性。闭 Newton–Cotes 的权由节点排除多项式的积分唯一确定，$Q$ 阶规则对 $Q$ 次多项式精确；偶数阶的 Steffensen 误差核在 $(0,Q)$ 上严格为正。误差估计还依赖广义 Rolle 重数约化与两点 Hermite 插值的余项公式。]

上述规则可直接张量化，从而得到矩形盒上的复合中点求积，并对复值被积函数保持相应误差估计。

#theorem[随机求积的无偏性与方差][设 $0<|Omega|<infinity$。普通 $N$ 点 Monte Carlo 估计
$ Q_{"MC"}(Omega,x,f)=frac(abs(Omega),N) sum_(k=1)^N f(x_k) $
在 $f in L^1(Omega)$ 时无偏，在 $f in L^2(Omega)$ 时方差为
$ frac(abs(Omega)^2,N) lr( frac(1,abs(Omega)) integral_Omega f^2 dif x - lr( frac(1,abs(Omega)) integral_Omega f dif x )^2 ). $
重要抽样以 $f(x_k)/rho(x_k)$ 替代 $f(x_k)$；当 $integral_Omega rho=1$ 时同样无偏，且取比例密度 $rho^star=f/integral_Omega f$ 达到零方差。分层估计 $sum_k |E_k|f(x_k)$ 对可测分割无偏，其方差为各层方差之和，并在分片常数函数上给出确定性的精确零方差。除这些平均意义结论外，普通 Monte Carlo 不可能对连续函数给出统一的逐点误差界；例如在 $(0,1)$ 上 $f(x)=x$ 的方差为 $1/(12N)$，在 $(0,2)$ 上为 $4/(3N)$。]

#theorem[解析与样条求积的收敛性][设 $F$ 为 $2 pi$ 周期函数，在水平带 $|upright{Im}\,z|<a$ 内全纯，且在闭带上有界 $M$，则 $N$ 点周期梯形公式满足指数误差界，指数衰减率由 $a$ 决定，且常数 $4 pi$ 最优；若去掉全纯性或周期性，均存在违反该界的反例。对水平带内双指数衰减的解析函数，无限 sinc 求积 $k sum_{l in bb(Z)}f(l k)$ 的混叠误差与截断 Lund–Bowers 误差均随步长和截断指数衰减；Balakrishnan 核在对数变量替换下精确表示 $lambda^{-s}$（$0<s<1$），平衡选择步长与截断数后得到显式指数误差界及关于 $lambda$ 的一致稳定性，而取消步长上界会导致发散。另一方面，均匀开节点 B 样条的对称带限拟插值具有 $O(p)$ 带宽和 $p$ 次多项式再现，其 $C^{p+1}$ 误差为 $O(h^{p+1})$；当 $p$ 为偶数时，相应求积提升为 $O(h^{p+2})$ 的超收敛，并精确积分次数不超过 $p+1$ 的多项式。]

#theorem[高斯型与单纯形求积][$n$ 点 Gauss–Hermite 规则对权 $e^{-x^2}$ 精确到 $2n-1$ 次，其 Christoffel 权重全为正，误差由 $2n$ 阶导数与节点多项式给出；经平移与缩放后可用于权 $e^{-a x^2+kappa x+gamma}$。Gauss–Jacobi 规则在 $[0,1]$ 上对权 $(1-s)^k$ 精确到 $2m-1$ 次。Stroud 锥积规则把这一精确性推广到参考三角形与四面体：每个坐标取 $m$ 个 Gauss–Jacobi 节点时，规则对总次数小于 $2m$ 的多项式精确；在三棱柱上则得到各向异性的精确次数条件。左端点 Gauss–Radau 规则的 $M+1$ 个节点与正权满足 $2M$ 次精确性，但不精确到 $2M+1$ 次。二维乘积 Gauss–Laguerre 规则在适当的有界性条件下收敛于相应二重积分；平面三角形上的 $S_3$ 对称轨道规则中，三点 Hammer–Stroud 规则二次精确但不三次精确。]

#theorem[格点求积的临界误差][若 $F$ 是 $bb(R)^d$ 上的 $1$ 周期 $C^m$ 函数且 $d <= m$，则对任意 $x$ 有
$ abs(F(x)-integral_([0,1]^d) F) <= (2^d-1) integral_([0,1]^d) norm(D^m F). $
另一方面，临界索伯列夫嵌入 $W^{d,1}(bb(R)^d) arrow.r.hook C_0(bb(R)^d)$ 给出连续代表元，并使平移格点迹在 $bb(Z)^d$ 上为 $ell^1$；对 $u in W^{m,1}(bb(R)^d)$（$d <= m$），以步长 $epsilon$ 的格点求积具有 $O(epsilon^m)$ 的一致误差界。该阶数在 $m=0<d$ 时不能再改进：集中于原点的光滑小凸包使积分趋于零，而格点和保持为正。]

== 数值求积：高斯测度、剖分与球面误差

设 $n >= 1$，$sigma in bb(R)$，记 $gamma_(n,sigma)=cal(N)(0,sigma^2 I_n)$ 为 $bb(R)^n$ 上的中心化各向同性高斯概率测度。多变量多项式关于它可积，奇次单项式的期望为零，二阶方向矩为 $sigma^2 norm(u)^2$。

#definition[求积公式与精确度][
$bb(R)^n$ 上的有限带权节点组 $(z_m,w_m)_(m in M)$ 定义求积泛函
$ Q(h)=sum_(m in M) w_m h(z_m). $
若对一切总次数不超过 $d$ 的多项式 $P$ 都有 $Q(P)=integral P dif gamma_(n,sigma)$，则称该公式关于 $gamma_(n,sigma)$ 为 $d$ 次精确；若对一切 $h$ 有 $Q(x mapsto h(-x))=Q(h)$，则称其中心对称。
]

#theorem[高斯矩条件与高阶公式][
中心对称公式湮灭奇函数。若其权重和为 $1$，且对一切方向 $u$ 有
$ Q((chevron.l x, u chevron.r)^2)=sigma^2 norm(u)^2, $
则它关于 $gamma_(n,sigma)$ 三次精确；若再匹配四阶方向矩 $Q((chevron.l x,u chevron.r)^4)=3 sigma^4 norm(u)^4$，则五次精确。Julier--Uhlmann $2n+1$ 点公式取中心 $0$ 与轴向节点 $plus.minus delta e_i$，其中 $delta=sqrt(n+kappa) sigma$，在 $n+kappa>0$ 时三次精确。Lu--Darmofal $n^2+3n+3$ 点公式（$n>=2$）与 McNamee--Stenger $2n^2+1$ 点公式均五次精确。这些公式中心对称且权重和为 $1$；二维规则对 $x_0^2 x_1^2$、一维规则对 $x_0^6$ 的偏差说明上述次数一般不能提高。
]

#proof[
关键是把高斯矩化为二阶与四阶协方差配对，并利用中心对称消去奇数项。对单项式应用高斯混合矩恒等式，其积分只依赖坐标轴与边方向的配对；节点公式的权系数正是按这些配对选定的，故总次数不超过相应上限的多项式逐项吻合。中心对称由节点成对出现直接得到，权重和则由中心权与轴向权求和得出。最后的检验单项式表明相应精确次数是尖锐的。
]

对区间 $[a,b]$ 的有限严格递增剖分 $cal(P):a=x_0<dots.c<x_n=b$，记网径 $h(cal(P))=max_i (x_(i+1)-x_i)$，并称各单元长度一致有界时为拟一致。单元平均投影 $Pi f$ 在每个单元 $[x_i,x_(i+1))$ 上取 $f$ 的积分平均值；带标记剖分在每单元选取 $t_i$，其黎曼和为 $sum_i (x_(i+1)-x_i) f(t_i)$。逐单元应用标准公式得到复合中点、梯形、Simpson 与 Gauss--Legendre 求积。作为超收敛求积的辅助工具，均匀网格上的局部 Lagrange 窗与 Cox--de Boor 基、对偶泛函一起构成钳制样条拟插值，并在仿射变换与反射下不变。

#theorem[剖分误差与随机求积][
设 $1<=p<=infinity$。单元平均投影在 $L^p([a,b])$ 上为压缩，对 Lipschitz 函数及 $W^(1,p)$ 函数均有 $O(h(cal(P)))$ 误差估计；后一情形的常数可取导数 $L^p$ 范数。连续函数的带标记黎曼和随网径趋于零而收敛到积分。另一方面，对有限体积可测集 $s$ 上的 $L^2$ 函数取 $N$ 个均匀样本，令
$ hat(I)_N=frac(abs(s),N) sum_(i=1)^N L(X_i), $
则它无偏，且
$ op("Var")(hat(I)_N)=frac(abs(s)^2,N) op("Var")(L(X_0)) = frac(abs(s),N) integral_s L^2 - frac(1,N) lr((integral_s L))^2. $
在互不相交的可测分块上求和便得分层估计；当各块样本独立时，方差逐块相加。Siegel--O'Brien 三次规则以 $(0,1)$ 上密度 $3x^2$ 的概率测度为权，并定义
$ P_3(L;x)=frac(L(x)-2L(0)+L(-x),3x^2)+2L(0). $
它无偏，对次数不超过 $3$ 的多项式逐点精确且零方差；对 $C^4$ 被积函数，其方差由四阶导数上界控制。将区间均分为 $K$ 段后求和得到复合估计，其方差为 $O(K^(-9))$，按总求值次数 $3K$ 计同阶。
]

在 $[-1,1]$ 上取 Chebyshev--Lobatto 节点 $x_j=cos(j pi/n)$，以显式余弦和权 $w_j^((n))$ 定义
$ Q_n^("CC")(f)=sum_(j=0)^n w_j^((n)) f(x_j). $
这些节点在次数倍增时二进嵌套，并可经仿射变换搬到 $[0,1]$。

#theorem[Clenshaw--Curtis 求积][
$Q_n^("CC")$ 等于对 $f$ 的 $n$ 次插值多项式在 $[-1,1]$ 上的积分，因而对次数不超过 $n$ 的多项式精确。其权满足对称性 $w_(n-j)^((n))=w_j^((n))$，总和为 $2$，且由 Imhof 定理全部严格为正。对连续函数，$Q_n^("CC")(f)$ 随 $n$ 增大收敛到积分；若 Chebyshev 系数绝对可和，则有尾部混叠误差界，而在相应光滑性或系数几何衰减假设下分别得到代数与几何收敛速度。该公式在任意实 Banach 代数中仍保持多项式精确。
]

记 $S^d$ 为单位球面，$Z_m$ 为次数 $m$ 的带状调和核。节点 $u_1,...,u_N in S^d$ 的模误差为 $N^(-2) sum_(i,k) Z_m(u_i,u_k)$。

#theorem[球面 Sobolev 误差的再生核级数][
设 $d>=1$，$s>d/2$。最坏情形 Sobolev 求积误差的平方满足
$ "WCE"_(d,N,s)^2(u)=sum_(m=1)^infinity frac(N^(-2) sum_(i,k) Z_m(u_i,u_k),m^(2s)+1). $
若将 $S^d$ 分成面积正则单元并在各单元内抖动采样，则抖动拟蒙特卡洛均方根误差的平方也由同类核级数表示，其第 $m$ 项由分块平均给出；该级数在 $s>d/2$ 时收敛。配套估计还给出球谐空间维数的累积下界、带状调和函数的二次振幅界，以及次数不超过 $2L$、$L^1$ 范数一致有界的平顶带状核。
]

== 拟蒙特卡洛积分：数字网、格规则与加权误差界

本节在单位立方体 $[0,1]^d$ 上讨论均匀点集与求积规则。对整数 $k$ 与实数 $x$，用基 $b$ 数字展开定义 Walsh 函数；它们在每个 $b$ 进区间上为常数，并在 $[0,1]$ 上正交。基 $b$ 初等区间形如
$ product_(j=1)^d [a_j / b^(k_j), (a_j+1) / b^(k_j)), $
其体积为 $b^(-sum_j k_j)$。由有限域 $bb F_b$ 上的矩阵生成的数字网与数字序列，其质量参数可由生成矩阵行向量的线性无关性刻画；多项式格以及数字交错后的多项式格满足相应的 Walsh 特征正交性。

#definition[数字网与数字序列][
设 $b>=2$。若 $[0,1)^s$ 中的 $b^m$ 个点满足：每个体积为 $b^(-(m-t))$ 的基 $b$ 初等区间恰含 $b^t$ 个点，则称其为基 $b$ 的 $(t,m,s)$-网。若序列 $S$ 对一切 $m>=t$ 的每个长度 $b^m$ 的块都是 $(t,m,s)$-网，则称 $S$ 为基 $b$ 的 $(t,s)$-序列。
]

秩一格规则由 $N$ 个点
$ x_k = lr(\{ k z_1 / N \}, ..., \{ k z_d / N \}), quad k=0,...,N-1, $
定义，其中 $z in bb Z^d$ 为生成向量；其对偶格为 $Lambda^perp(z,N)=\{l in bb Z^d : N divides l dot z\}$。对素数 $N$，随机抽取生成向量时，任一非零频率命中对偶格的概率至多 $1/(N-1)$。相应的 Korobov 频率水平集具有双侧幂律基数界，其外部尾和按幂律衰减。

#theorem[对偶格混叠与加权 Korobov 界][
设 $f(x)=sum_(l in bb Z^d) c_l e^(2 pi i l dot x)$ 绝对收敛。随机移位 $Delta$ 下，$h$ 次 Fourier 系数的格点估计满足
$ (1/N) sum_(k=0)^(N-1) f(lr(\{ k z / N + Delta \})) e^(-2 pi i h dot lr(\{ k z / N + Delta \})) = sum_(l in Lambda^perp(z,N)) c_(l+h) e^(2 pi i l dot Delta). $
故非零混叠项恰由非零对偶向量给出；对满足 $r^(-1)$ 可和的正权 $r$，格点混叠和严格为正。取加权 Korobov 权 $r_(2 alpha,gamma)(h)=product_j max(|h_j|^(2 alpha)/gamma_j,1)$，分量逐次构造的生成向量使混叠和对所有 $lambda in (1/(2 alpha),1]$ 同时满足上下界；相应的加权 Korobov 空间紧嵌入 $L^2([0,1]^d)$，其奇异值由平方根权给出。指数 Korobov 空间同样等距同构于 $ell^2(bb Z^d)$。
]

#proof[
将 Fourier 级数代入格点平均并交换有限和，得到因子 $e^(2 pi i (l-h) dot z k/N)$ 的平均。字符正交性说明该平均在 $N$ 整除 $(l-h) dot z$ 时为 $1$，否则为 $0$，即 $l-h in Lambda^perp(z,N)$，于是得到所列混叠展开。减去目标系数 $c_h$ 即得非零混叠误差公式；其余界由对频率按权分层求和得到。
]

对有限 $b$ 进展开的整数 $k$，Dick 高阶权 $mu_(b,alpha)(k)$ 是前 $alpha$ 个最大非零数字位置之和。它满足剥离与左移不等式，并给出 Walsh 系数的指数衰减及生成级数的显式收敛上界。

#theorem[数字网的差异界][
任意基 $b$ 的 $(t,m,d)$-网的无归一化星差异不超过 $b^t F_(b,d)(m-t)$，其中 $F_(b,d)$ 为 Faure–Kritzer 多项式；一维时上界为 $b^t$，二维时为 $b^t(A_0(b)+A_1(b)(m-t))$。加权星差异通过各非空坐标投影的 $L_infinity$ 星差异以及 Pillichshammer 交换恒等式控制，因此同一界适用于 $(t,m,s)$-网。
]

在加权锚定与无锚定一阶混合 Sobolev 空间中，等权求积的平方最坏情形误差由再生核展开；对随机移位取平均后，一维核的成对积分分别化为 $B_2(lr(\{x-y\}))+c^2-c+1/3$ 与 $B_2(lr(\{x-y\}))$，其中 $B_2$ 为 Bernoulli 多项式。

#theorem[加权 Sobolev 空间中的随机移位求积][
随机移位保持求积规则的无偏性；在加权锚定与无锚定一阶混合 Sobolev 空间中，移位平均平方最坏情形误差由再生核及其二重积分精确表示。独立重复 $R$ 次时，均方误差降为单次方差的 $1/R$；存在确定性移位使其最坏情形误差不超过平均平方误差的平方根。对一维分层 $(0,m,1)$-网，在 Owen 边界增长条件下，方差由显式常数控制并随层数增大而衰减。
]

#theorem[多层拟蒙特卡洛复杂度][
设层间偏差与方差分别按速率 $alpha,beta$ 衰减，单层代价按速率 $chi$ 增长，且随机化拟蒙特卡洛方差按 $lambda>1$ 衰减。Hölder 分配
$ n_k^* "proportional" (V_k/C_k)^(1/(lambda+1)) $
在给定方差约束下达到连续总代价的全局最优；向上取整后，方差不超过 $epsilon/2$，总代价至多多出 $R sum_k C_k$。在 $lambda chi$ 与 $beta$ 的三种关系中，所得离散代价达到 KSSSU 渐近复杂度，且保留第 $0$ 层可严格改进相应界的常数。
]

#corollary[Niederreiter–Sobol 序列][
由 $bb F_2$ 上次数 $1,...,d$ 的首一不可约多项式构造的 Niederreiter–Sobol 序列是基 $2$ 的 $(t,d)$-序列，其质量参数为
$ t = sum_(j=0)^(d-1) j, $
因而在 $[0,1)^d$ 上均匀分布。经仿射缩放与区域保留，任意非空开盒以及任意非空有界 Lipschitz 区域（边界零测）上也存在均匀分布序列。
]

== 求根迭代、同伦延拓与有理稳定函数

设 $f$ 在 $[a,b]$ 上连续且 $f(a)f(b) <= 0$。对整数 $N >= 2$，置节点
$ x_j = a + frac(j(b-a), N), quad 0 <= j <= N. $
若某 $j<N$ 满足 $f(x_j) f(x_(j+1)) <= 0$，取最小的 $j$，以 $[x_j,x_(j+1)]$ 作为下一步括号；反复迭代得到 $[a_k,b_k]$。

#theorem[区间 $N$ 分法的收敛性][
括号满足 $[a_(k+1), b_(k+1)] subset.eq [a_k,b_k]$ 且 $b_k-a_k = (b-a) / N^k$。当 $N>=2$ 时，每个 $[a_k,b_k]$ 含 $f$ 的根；中点 $p_k=(a_k+b_k)/2$ 满足对任意根 $p in [a_k,b_k]$，
$ |p_k-p| <= frac(b-a, 2 N^k). $
若根唯一，则 $p_k -> p$。达到宽度不超过 $epsilon$ 的最少迭代次数为 $ceil(frac(ln((b-a)/epsilon), ln N))$。
]

#example[二分误差比的非单调性][
令 $p = sum_(k=1)^infinity 2^(-k^2) in (1/2,1)$，取连续 $f$ 在 $[0,1]$ 上有唯一根 $p$ 且 $f(0)f(1)<0$。其二分中点误差并非最终单调，连续误差比也无界：在 $i=(n+1)^2-1$ 时该比值大于 $2^(2n+1)$，而在 $i=(n+1)^2$ 时小于 $1/2$。因此不存在常数 $C$ 使最终 $|p_(i+1)-p| <= C |p_i-p|$。相反，$f(x)=x-1/3$ 在 $[0,1]$ 上给出 $|p_i-1/3|=1/(6 times 2^i)$，误差比恒为 $1/2$。
]

设 $E,V$ 为实赋范空间，$F,G:E -> V$ 可微。凸同伦
$ H(X,lambda) = lambda G(X) + (1-lambda) F(X) $
的零集限制在 $0 <= lambda <= 1$ 上。沿位于该零集的可微曲线 $(X(t),lambda(t))$，记 $J_lambda = lambda D G + (1-lambda) D F$。

#theorem[同伦分支的切向方程与预测步长][
若 $H(X(t),lambda(t))=0$ 在 $t=s$ 附近成立，则
$ J_(lambda(s))(X(s)) X'(s) = lambda'(s) lr((F(X(s))-G(X(s)))). $
若 $J_(lambda(s))$ 单射且 $(X',lambda') != (0,0)$，则 $lambda' != 0$；若 $J$ 可逆，则 $X'$ 有显式表达式。对曲率不超过 $K$ 的曲线，一阶切向预测的误差不超过 $frac(1,2) K |Delta s|^2$；若 $H$ 在零集附近利普希茨常数为 $L$，相应残差不超过 $frac(1,2)L K |Delta s|^2$。给定容许半径 $rho>0$，步长满足 $|Delta s| <= sqrt(frac(2rho, K))$ 即可；总弧长 $s_T$ 等分 $N$ 段时，每步残差界为 $frac(L K s_T^2, 2N^2)$。
]

设 $K$ 为赋范域。称多项式 $P$ 是 $f:K->K$ 在 $alpha$ 处的 $N$ 阶渐近 Taylor 射流，若 $f(x)-P(x-alpha)=O((x-alpha)^(N+1))$。称迭代映射 $Phi$ 在 $alpha$ 有至少 $p$ 阶收敛，若 $Phi(x)-alpha=O((x-alpha)^p)$；若进一步
$ Phi(x)-alpha-T(x-alpha)^p = O((x-alpha)^(p+1)), $
则 $T$ 为该阶的渐近误差常数。

#theorem[局部收敛阶][
若 $Phi$ 在 $alpha$ 有 $N$ 阶射流 $P$，且 $P(0)=alpha$，$P$ 的 $1$ 至 $p-1$ 次系数均为零（$1<=p<=N$），则 $Phi$ 在该处至少 $p$ 阶收敛，且 $p$ 次系数即渐近误差常数；该系数非零时，收敛阶不能提高到 $p+1$。对单根 $alpha$，Newton 映射 $N_f(x)=x-f(x)/f'(x)$ 有二阶误差主项 $d_1(x-alpha)^2$，其中 $d_1=f''(alpha)/(2f'(alpha))$；Halley 映射
$ H_f(x)=x-frac(2f'(x)f(x), 2f'(x)^2-f''(x)f(x)) $
在简单 $C^3$ 零点处三阶收敛，且对 $x^2-1$ 在 $alpha=1$ 处的三次项常数为 $1/4$。若 $y=N_f(x)$，两点权函数法
$ Phi_p(x)=y-p(lr(frac(f(y), f(x)))) frac(f(y), f'(x)) $
在 $p(0)=1$、$p'(0)=2$ 时至少四阶；King 有理权 $p_beta(u)=(1+beta u)/(1+(beta-2)u)$ 即给出这样的四阶族。若 $alpha$ 是 $m$ 重零点，写 $f=(x-alpha)^m g$ 且 $g(alpha)!=0$；解析 $m$ 次根分支 $F$ 满足 $F^m=f$ 时，修正 Newton 步 $x-m f(x)/f'(x)$ 与 $N_F$ 一致，故二阶，而把上式中的 $f(y)/f(x)$ 换成 $F(y)/F(x)$ 并用 $m f(x)/f'(x)$ 代替 $f(y)/f'(x)$ 时，满足同样权条件即得四阶收敛。复平面上的规范分支唯一到 $m$ 次单位根，故根比值与分支无关；奇重根时也可取带符号实根。
]

此外，Kantorovich 标量优函数 $psi(t)=frac(beta L,2)t^2-t+eta$ 给出牛顿法的半局部判据；凸且导数处处正的标量函数上，Newton 迭代可从任意初值单调收敛到根，而 S 形函数可出现周期振荡，此时需用最大步长截断与区间投影保护。Halley 步所需的函数值及前两阶导数，可在任意交换环上通过同步 Horner 递推或改进 Shaw--Traub 三角表精确计算。

称实函数 $R$ 为 $A_0$ 稳定，若 $x<=0$ 时 $|R(x)|<=1$；若又有 $x->-infinity$ 时 $R(x)->0$，则称 $L_0$ 稳定。称 $R$ 在原点 $p$ 阶逼近指数函数，若 $R(z)-e^z=O(z^(p+1))$。

#theorem[有理放大函数的稳定性][
对 $R_a(z)=frac(1+(1-a)z, 1-a z)$，其为 $A_0$ 稳定当且仅当 $a>=1/2$；当 $a!=0$ 时 $R_a(z)->1-a^(-1)$，故隐式 Euler 法 $a=1$ 为 $L_0$ 稳定，而 Crank--Nicolson 法 $a=1/2$ 虽二阶逼近 $e^z$，却不 $L_0$ 稳定，并在 $z<-2$ 时变号。对
$ R_a(z)=frac(1+(1-a)z, (1-r_1(a)z)(1-r_2(a)z)), $
其中 $r_1(a)=frac(a-sqrt(a^2-4a+2),2)$、$r_2(a)=frac(a+sqrt(a^2-4a+2),2)$，当 $1/2<a<=2-sqrt(2)$ 时分母在 $z<=0$ 上为正，函数 $A_0$ 稳定、在负无穷远处趋于零，并在原点二阶逼近指数函数；下端以下出现负极点，上端之后判别式为负而无实分解。相应矩阵传播子在相似变换下不变，并在特征向量上按同一标量放大函数作用。
]

== 鞍点系统的舒尔补、惯性与预条件

有限维鞍点系统由正定或半正定的主块与线性约束块组成。舒尔补消元和核空间上的强制性分别刻画其可逆性、惯性、离散下确界常数与预条件谱。

#definition[鞍点矩阵与舒尔补][
设 $A in bb(R)^(n times n)$、$B in bb(R)^(m times n)$、$S in bb(R)^(m times m)$。称 $B$ 满行秩，若线性映射 $x |-> B x$ 满射；在实数域上这等价于 $y |-> B^T y$ 单射。以
$
K(A,B,S) = mat(delim: "(", A, B^T; B, -S)
$
记稳定化对称鞍点矩阵。当 $A$ 可逆时，称
$
Sigma(B,S) = B A^{-1} B^T + S
$
为其舒尔补。$S=0$ 时得到标准 KKT 矩阵；三块双鞍点矩阵和混合鞍点矩阵可经逐层块消元化为嵌套舒尔补。
]

#theorem[舒尔补与惯性][
设 $A$ 对称正定，$S$ 对称半正定。则 $Sigma(B,S)$ 对称半正定，且 $Sigma(B,S)$ 正定当且仅当
$
"ker" B^T inter "ker" S = lr(\{0\}).
$
故 $K(A,B,S)$ 可逆当且仅当上述核交平凡，此时线性系统有唯一解。取 $S=0$，该条件恰为 $B$ 满行秩。更一般地，当 $A$ 与 $Sigma(B,S)$ 均可逆时，合同变换给出 $K$ 的惯性等于 $A$ 与 $-Sigma(B,S)$ 的惯性之和；因而若 $A$ 与 $Sigma(B,S)$ 均正定，则 $K$ 的惯性为 $(n,m,0)$。对 KKT 矩阵 $K(H,B,0)$，在 $B$ 满行秩时，其惯性为 $(n,m,0)$ 当且仅当 $H$ 在 $"ker" B without \{0\}$ 上严格正。若左上块取负，则正惯性指数为 $m$，符号差为 $m-n$。
]

#proof[
合同恒等式
$
mat(delim: "(", I, 0; -B A^{-1}, I) K(A,B,S) mat(delim: "(", I, -A^{-1}B^T; 0, I) = mat(delim: "(", A, 0; 0, -Sigma(B,S))
$
同时给出可逆性与惯性结论。对任意 $z$，
$
z^T Sigma(B,S) z = norm(A^{-(1/2)} B^T z)^2 + z^T S z.
$
右端两项非负，其和为零当且仅当 $B^T z=0$ 且 $S z=0$；因此核交平凡等价于 $Sigma(B,S)$ 正定，并进而等价于 $K(A,B,S)$ 可逆。$S=0$ 时 $Sigma(B,0)=B A^{-1}B^T$ 正定恰等价于 $B$ 满行秩。
]

当 $Q$ 正定且 $E$ 满行秩时，等式约束 KKT 矩阵可用符号对角矩阵 $op("diag")(I,-I)$ 作符号 Cholesky 分解，所得因子下三角且对角元严格正；同一分解给出投影逆块及相应 Gram 恒等式。对混合鞍点系统，若 $M$ 正定、$E$ 满行秩且堆叠矩阵 $mat(-E; N^T)$ 满行秩，则乘子舒尔补正定，系统可逆，原系统与局部约束消元所得的凝聚方程等价；子域块对角情形的乘子舒尔补按子域求和。

#theorem[加权下确界常数][
设 $C in bb(R)^(m times n)$，$T,W$ 对称。定义 $T$-加权正交补
$
V_C = lr(\{ v in bb(R)^n | C u=0 => u^T T v=0 \})
$
及离散下确界常数
$
beta(C,T,W) = inf_(mu != 0) sup_(v != 0) frac(v^T C^T mu, sqrt(v^T T v) sqrt(mu^T W mu)).
$
若 $C$ 满行秩且 $T,W$ 正定，则 $beta(C,T,W)>0$，并且
$
beta(C,T,W)^2 = lambda_"min" lr(W^{-(1/2)} C T^{-1} C^T W^{-(1/2)})
 = inf_(0 != v in V_C) frac(v^T C^T W^{-1} C v, v^T T v).
$
等价地，$beta(C,T,W)^2$ 是广义特征值问题 $(C^T W^{-1}C)v=nu T v$ 的最小正特征值，也是在 $V_C without \{0\}$ 上相应 Rayleigh 商的下确界。此外，对 $c>0$ 有伸缩律 $beta(C,T,c W)=c^{-(1/2)} beta(C,T,W)$。
]

#theorem[罚鞍点系统的参数一致稳定性][
设 $X,M$ 为实 Hilbert 空间，对称双线性形式 $a$ 在 $X$ 上半正定，且在 $"ker" b$ 上具有常数 $alpha>0$ 的强制性；$b$ 满足 LBB 下确界常数 $beta>0$。则对任意 $epsilon_"max" > 0$，存在只依赖 $alpha,beta,norm(a),epsilon_"max"$ 的常数 $C>0$，使得当 $abs(epsilon) <= epsilon_"max"$ 时，系统
$
a(x,y)+b(y,lambda)=F(y), quad b(x,mu)-epsilon^2 c(lambda,mu)=G(mu)
$
对任意连续线性泛函 $F,G$ 有唯一解 $(x,lambda)$，并满足与 $epsilon$ 无关的估计
$
norm(x)+norm(lambda) <= C lr(norm(F)+norm(G)).
$
特别地，$abs(epsilon)<=1$ 时该稳定性常数可只依赖 $alpha,beta,norm(a)$。
]

#theorem[预条件子的谱包络][
设 $hat(A)$ 对称半正定且 $"ker" hat(A) inter "ker" C=\{0\}$，$W$ 对称正定，$gamma>0$，并令 $hat(A)_gamma=hat(A)+gamma C^T W^{-1}C$。增广系统矩阵 $mat(delim: "(", hat(A)_gamma, C^T; C, 0)$ 的理想上三角预条件子为
$
mat(delim: "(", hat(A)_gamma, C^T; 0, -gamma^{-1} W).
$
其预条件算子的复谱全部为实数并含于 $[eta,1]$，其中 $eta$ 是相应增广商的 $hat(A)$-加权正交补上的下确界；$1$ 的几何重数至少为 $n$。若 $hat(A)$ 正定，则 $eta=gamma beta(C,hat(A),W)^2 / lr(1+gamma beta(C,hat(A),W)^2)$。

对块对角预条件子 $mat(delim: "(", G+C^T W^{-1}C, 0; 0, W)$，当 $G$ 半正定、$W$ 正定且 $"ker" G inter "ker" C=\{0\}$ 时它正定；其预条件算子的复谱均为实数并含于 $\{1,-1\} union (-1,0)$，其中 $1$ 的几何重数至少为 $n$，$-1$ 的几何重数至少为 $G$ 的零度；若 $G$ 正定，则 $-1$ 不出现。约束预条件子 $mat(delim: "(", E, A^T; A, 0)$ 的非 $1$ 特征值对应于 $"ker" A$ 上的广义特征值问题，而 $1$ 的代数重数至少为 $2m$。
]

最后，非奇异矩阵分裂 $A=M-N$ 的平稳迭代收敛，当且仅当迭代矩阵谱半径小于 $1$；复化保持可逆性与迭代矩阵。若可逆矩阵 $A$ 满足 $p(A)=0$，其中 $"deg" p <= k$ 且 $p(0) != 0$，则第 $k$ 步 GMRES 残差消失并给出精确解；最小多项式次数因此给出终止步数。对实对称矩阵，任意非零复向量处的复 Rayleigh 商均落在最小特征值与最大特征值之间。

== 散乱数据逼近中的径向核与局部再生

设 $E$ 为实内积空间。由轮廓 $phi$ 生成的径向核写作 $K(x,z)=phi(epsilon norm(x-z))$；以下范数均指相应再生核空间中的范数。

#definition[严格正定核与幂函数][
若对称核 $K:Omega times Omega -> bb(R)$ 对任意有限互异节点 $x_1, dots, x_n in Omega$ 所成的矩阵 $lr((K(x_i,x_j)))$ 都正定，则称 $K$ 严格正定，其再生核希尔伯特空间记为 $cal(H)$。给定有限节点集 $X={x_i}$，令 $K_X=lr((K(x_i,x_j)))$、$k_X(z)=lr((K(z,x_i)))_i$，并定义幂函数
$ P_X(z)^2 = K(z,z) - k_X(z)^T K_X^(-1) k_X(z). $
]

#theorem[径向轮廓的拉普拉斯][
设 $E$ 为 $d$ 维实内积空间，$phi$ 在非负半轴上二次连续可微且 $phi'_+(0)=0$。则 $x -> phi(norm(x))$ 在 $E$ 上二次连续可微，并且
$ Delta (y -> phi(norm(y)))(x) = phi''(norm(x)) + frac(d-1, norm(x)) phi'(norm(x)), quad x != 0, $
$ Delta (y -> phi(norm(y)))(0) = d phi''_+(0). $
对 $P -> phi(epsilon norm(P-A))$，右端整体乘以 $epsilon^2$。若 $phi''(r)+phi'(r)/r -> L$（$r -> 0^+$），中心值也可写成 $epsilon^2 d L/2$。当 $phi$ 在正半轴上实解析时，该轮廓及其拉普拉斯在 $A$ 外实解析；若 $phi(r) -> 0$，则相应径向函数在无穷远趋于零，而拉普拉斯在 $phi''+phi'/r -> 0$ 时同样衰减。
]

#proof[
在 $x != 0$ 处把二阶导数分成径向一项与垂直于 $x$ 的 $d-1$ 个切向项，即得第一式。原点处连续性要求 $phi'_+(0)=0$；又 $frac(phi'(r),r) -> phi''_+(0)$，故各方向二阶导数均为 $phi''_+(0)$，得到第二式。伸缩因子在二阶导数中产生 $epsilon^2$，解析性与衰减性由复合函数法则和径向公式直接得到。
]

紧支撑径向窗给出另一类基本模型。对 $(1-norm(u)^2)_+^(2m)$，一维算子 $cal(L)_d(P)=2d P'+4X P''$ 将因子 $(1-X)^(p+2)$ 降为 $(1-X)^p$；迭代 $2m$ 次后得到非零常数，故单位球积分有 $Gamma$ 表达，傅里叶余弦变换随频率衰减，分离点集上的逆幂和受控。

#theorem[尺度混合与常用径向核][
若对称核具有表示
$ K(x,z)=alpha integral_0^infinity w(t) e^(-s(t) norm(x-z)^2) dif t, $
其中 $alpha>0$、$w(t)>0$、$s(t)>0$，则它严格正定。于是高斯核、Matérn 核（$nu>0$）以及广义逆多二次核 $(c^2+norm(x-z)^2)^(lambda/2)$（$lambda<0$）在任意实内积空间上严格正定。相应轮廓在正半轴上实解析；Matérn 轮廓在 $nu>1$ 时全局二次连续可微并在无穷远衰减。Matérn 二次核的特征映射与核截面还是全局 $c$-Lipschitz 的，因而其再生空间函数满足
$ abs(f(x)-f(y)) <= c norm(f) norm(x-y). $
]

此外，对 $bb(R)^D$ 中两两 $delta$-分离的有限节点与 $beta>0$，高斯 Gram 矩阵严格正定，其最小特征值有仅依赖维数的显式正下界；该结论在节点重合或 $beta<=0$ 时失效。

#theorem[核插值与交叉验证][
设 $K$ 严格正定，$X={x_i}$ 有限互异。则 $K_X$ 正定，且对 $y in bb(R)^n$，函数
$ s_(X,y)(z)=sum_i c_i K(z,x_i), quad c=K_X^(-1)y, $
是唯一满足节点插值的极小范数解；当 $y_i=f(x_i)$ 时，它是 $f$ 到节点张成空间的正交投影。其平方范数为 $y^T K_X^(-1)y$，余项平方范数为 $norm(f)_(cal(H))^2-y^T K_X^(-1)y$。留一残差满足 Rippa 恒等式
$ e_i=frac(c_i,(K_X^(-1))_(i i))=c_i P_(X without {x_i})(x_i)^2. $
Fekete 节点还给出 $abs(ell_j(z))<=1$ 及 Lebesgue 函数不超过节点数。
]

#proof[
将 $K_X$ 按最后一个节点分块，Schur 补说明 $(K_X^{-1})_{i i}$ 的倒数是删点系统的幂函数值，而 $c_i(K_X^{-1})_{i i}^{-1}$ 正是删点插值在 $x_i$ 的误差，故得 Rippa 恒等式。其余等式来自正交投影的勾股定理；Fekete 界由行列式比与最大行列式假设得到。
]

#theorem[填充距离与幂函数误差界][
设 $Psi subset bb(R)^d$ 紧凸且内点非空，$kappa$ 为 $Psi times Psi$ 上的 $C^m$ 核（$m>=1$），并记节点集的填充距离为 $h=sup_(y in Psi) inf_i norm(y-x_i)$。存在仅依赖 $d,m,Psi$ 与核导数上界的 $h_0,C>0$，使得当 $h<=h_0$ 且 $y in Psi$ 时，
$ P_X(y) <= C h^(m/2), quad abs(f(y)-s_(X,y)(y)) <= C h^(m/2) norm(f)_(cal(H)). $
若 $kappa$ 为 $C^(2 gamma)$ 类，则相应指数提高为 $h^gamma$。
]

#proof[
插值误差泛函的范数正是幂函数，故只需估计 $P_X$。在凸域上对核作带积分余项的泰勒展开，结合填充距离与局部多项式界，得 $P_X(y)<=C h^(m/2)$；偶阶情形把 $m$ 换为 $2 gamma$。再用柯西–施瓦茨不等式作用于误差泛函即得函数误差界。
]

#theorem[局部多项式再生][
设 $Omega subset bb(R)^d$ 为满足内锥条件的有界区域，内锥半径为 $R$、半角为 $theta$，再生次数为 $n$。存在仅依赖 $d,n,R,theta$ 的 $h_0,C>0$，使得当节点集在 $Omega$ 中的填充距离 $h<=h_0$ 时，每个 $z in Omega$ 都有一组支集位于 $norm(x_j-z)<=C h$ 内的权 $u_j(z)$，满足
$ sum_j u_j(z) p(x_j)=p(z), quad p in cal(P)_n, quad sum_j abs(u_j(z))<=C. $
在轴上超立方体情形，若点集与每个边长 $2/q$ 的均匀子立方体相交且 $q>=gamma_d(n+1)$，则多项式上确界由节点值控制，其中
$ gamma_0=0, quad gamma_(d+1)=2(d+1)(1+gamma_d). $
这给出箱填充距离阈值下的子立方体占有与局部再生。
]

#proof[
先在内锥参照锥上由 Chebyshev 极值增长界和三角 Bernstein 不等式得到有限维多项式范数的等价估计，再经平移、旋转、缩放与仿射重叠构造局部再生权；最后用单位分解把局部权拼成区域上的整体再生。
]

== 半拉格朗日离散：网格插值、特征脚与守恒重映射

#definition[均匀网格插值][
设空间、时间步长 $Delta x, Delta t > 0$，网格点为 $x_i = i Delta x$、$t_n = n Delta t$。定义尺度化离散范数
$ norm(W)_(2,Delta x)^2 = Delta x sum_(j in bb(Z)) W_j^2, $
周期情形取有限周期求和。令 $theta = x / Delta x - floor(x / Delta x)$ 为局部坐标，分别定义分片线性插值 $I_1$、中心四点三次插值 $I_3$，以及周期 $N$ 点三角基数插值 $I_N$。更一般地，对 $q$ 点模板 $S$ 定义
$ I_S[V](x) = sum_(i in S) Lambda_(S,i)(x) V_i, $
其中 $Lambda_(S,i)$ 是均匀网格上的 Lagrange 基数多项式。
]

#theorem[插值的结构性质][
上述插值均为线性、保常数并满足节点插值；$I_1$ 单调，而 $I_3$ 在任意非零步长下不单调。当相应导数有界时，二者分别满足
$ abs(w(x) - I_1 w(x)) <= 1/8 M_2 (Delta x)^2, quad abs(w(x) - I_3 w(x)) <= 3/128 M_4 (Delta x)^4, $
其中 $M_k$ 是 $w$ 的 $k$ 阶导数上界；它们也分别精确再现一次与三次多项式。一般 $q$ 点模板插值精确再现次数不超过 $q-1$ 的多项式。周期三角插值精确再现次 Nyquist 模态；其常位移算子在 $N$ 为奇数时于上述范数下为等距，对任意 $N$ 非扩张，偶数 $N$ 的半格平移湮灭 Nyquist 模态。保单调性与非扩张性对凸组合及迭代封闭，准非扩张迭代给出 $(1+C Delta t)^n$ 与 $exp(C T)$ 界。
]

#definition[半拉格朗日步][
对一维线性输运方程 $u_t + f(x,t) u_x = 0$，特征曲线满足
$ frac(partial, partial s) X(x,t,s) = f(X(x,t,s), s), quad X(x,t,t) = x. $
沿特征线有 $u(x,t) = u(X(x,t,t-Delta t), t-Delta t)$。若 $X_Delta$ 是计算出的回退特征脚，则一步半拉格朗日格式为
$ V_i^(n+1) = I V^n (X_Delta(x_i,t_(n+1),t_n)). $
对扩散部分，令位移 $delta$ 由
$ delta = sqrt(2 Delta t nu(x + s delta)) $
确定，其中 $s=1$ 或 $s=-1$；相应的两点加权值用于逼近向两侧位移后的函数值。
]

#theorem[特征脚与扩散位移的相容性][
在速度场空间 Lipschitz 及轨迹相应高阶导数有界的条件下，显式 Euler、二阶中点法与隐式中点法的特征脚误差分别为
$ O((Delta t)^2), quad O((Delta t)^3), quad O((Delta t)^4). $
隐式中点方程在 $(Delta t / 2) F_1 < 1$ 下为压缩映射，故解唯一。扩散位移若满足
$ frac(sqrt(Delta t / 2) M_nu, sqrt(nu_"min")) < 1, $
则位移算子为压缩映射，存在唯一不动点，且该不动点落在 $[sqrt(2 Delta t nu_"min"), sqrt(2 Delta t nu_"max")]$ 中；仅有 $0 <= nu <= nu_"max"$ 的连续性时，二分法仍保证区间套中存在不动点。在无 $nu_"min" > 0$ 假设时，一、二阶及非对称三阶矩估计成立，故两点平均给出一阶抛物相容近似；用 $O((Delta t)^2)$ 的位移近似替换不改变这一相容性。若特征脚误差为 $O((Delta t)^(r+1))$、空间插值误差为 $O((Delta x)^m)$，则局部截断误差为
$ O((Delta t)^r) + O((Delta x)^m / Delta t). $
若仅假设特征脚误差为 $O((Delta t)^r)$，则一致性阶数降为 $r-1$。
]

#proof[
沿特征线有恒等式 $u(x_i,t_(n+1)) = u(X(x_i,t_(n+1),t_n),t_n)$。于是截断误差由特征脚偏差按空间 Lipschitz 常数 $L_u$ 放大的部分与插值误差相加而成，分别为 $O((Delta t)^(r+1))$ 和 $O((Delta x)^m)$；同除以 $Delta t$ 即得所陈界。若只知脚误差 $O((Delta t)^r)$，同一估计只留下 $O((Delta t)^(r-1))$。
]

矩形胞上的 $Q^1$ 函数具有形状 $c_0+c_1x+c_2y+c_3x y$。四个角值确定的双线性插值在非退化矩形上存在且唯一，并精确再现 $Q^1$ 函数。给定位移场 $(alpha,beta)$，令
$ Phi_tau(x,y) = (x + tau alpha(x,y), y + tau beta(x,y)), $
其 Jacobi 行列式为
$ J_tau = (1 + tau partial_x alpha)(1 + tau partial_y beta) - tau^2 partial_y alpha partial_x beta. $
当 $alpha,beta$ 为双线性函数时，$J_tau$ 为仿射函数。

#theorem[变形胞上的通量与输运恒等式][
若 $alpha,beta$ 在胞上 $L$-Lipschitz 且 $abs(tau) L < 1$，则 $Phi_tau$ 单射。若在胞上 $J_tau >= 0$，则可测子集的面积由 Jacobi 行列式换元给出；当 $J_tau > 0$ 时其像具有正面积。双线性位移下四角有向三角面积的正性给出变形保持定向的边界判据。对 $C^1$ 的上述单射变形，二维 Piola 散度恒等式与 Gauss–Green 公式把胞内散度积分化为逆时针边界通量；相邻胞在变形公共边上的通量相消，故总通量可分片求和。进一步，对随 $Phi_tau$ 运动的双线性四边形，Reynolds 输运定理给出
$ frac(dif, dif t) integral_(Phi_tau(K)) u = integral_(Phi_tau(K)) (u_t + op("div")(u (alpha,beta))), $
该式适用于线性对流扩散及非线性守恒扩散方程；纯拉格朗日守恒时，移动胞质量的时间导数恒为零。
]

为在分片重构中保持胞平均，对正有限测度胞 $K$ 和候选重构 $p$ 定义均值移动
$ R_K p(x) = p(x) - frac(1,op("meas")(K)) integral_K p(y) dif y + frac(M,op("meas")(K)). $
它满足精确质量守恒 $integral_K R_K p(y) dif y = M$。若 $abs(p-u) <= epsilon.alt_1$ 且目标质量误差不超过 $epsilon.alt_0 op("meas")(K)$，则 $abs(R_K p(x)-u(x)) <= 2 epsilon.alt_1 + epsilon.alt_0$ 在 $K$ 上一致成立；在所有具有指定胞积分的可积函数中，$R_K p$ 是 $L^2(K)$ 中最小化 $integral_K (q-p)^2 dif y$ 的正交投影。

== 单纯形样条、切比雪夫谱方法与球面设计

#definition[平面单纯形样条][
设 $K=(K_0, dots, K_(d+2)) in (bb(R)^2)^(d+3)$，$x in bb(R)^2$。以半开三角形 $[u,v,w)$ 的示性函数为 $d=0$ 的初值；半开性由无穷小抛物扰动 $x + epsilon e_0 + epsilon^2 e_1$ 的字典序符号刻画。按 Micchelli 递推
$ M[K](x) = sum_i beta_i M[K without \{K_i\}](x), quad sum_i beta_i = 1, quad sum_i beta_i K_i = x $
定义次数 $d$ 的二元单纯形样条，并令 $Q_A[K] = A M[K]$ 为面积归一化样条。若 $sigma$ 是 $bb(R)^(s+d)$ 中的 $(s+d)$-单纯形，则正交投影截得的体积切片样条为
$ M_sigma(x) = frac("vol"_d(lr(\{ y in bb(R)^d | (x,y) in sigma \})), "vol"_(s+d)(sigma)). $
]

#theorem[单纯形样条的正则性与协变性][
$M[K]$ 关于结点排列不变、非负，支集包含于 $"conv"(K)$，并在所有非结点线处局部为次数不超过 $d$ 的多项式。若点 $x_0$ 位于直线 $ell=0$ 且不在其他结点线上，而该线上含 $m$ 个结点，则跨越该线时 $M[K]$ 具有 $C^(d+1-m)$ 阶光滑性。面积归一化样条保持仿射协变性，并满足结点插入与方向导数递推。等价地，分片多项式 $f = cases(P(x) & "若" ell(x) >= 0, 0 & "否则")$ 跨越 $ell=0$ 为 $C^r$ 时存在唯一光滑余因子 $Q$，$op("deg") Q <= d-r-1$，使 $P = ell^(r+1) Q$；两条或三条独立直线上相应的线性关系只有平凡解，遗传单纯复形上的边脊余因子条件正是拼接的充要条件。体积切片样条满足单位积分、投影结点排列不变性及 Peano 平均恒等式，并在 $s=d=1$ 时给出一元一次 B 样条。
]

#definition[单纯形 Bernstein–Bézier 表示][
设 $S$ 为 $k$ 维仿射单纯形，$lambda_0,dots,lambda_k$ 为其重心坐标。对 $alpha in bb(N)^(k+1)$ 且 $sum_a alpha_a = d$，令
$ B_alpha^S(x) = frac(d!, alpha_0! dots.c alpha_k!) product_a lambda_a(x)^(alpha_a). $
这些多项式构成 $S$ 上次数不超过 $d$ 的多项式空间的一组基，任意 $p$ 有唯一展开 $p=sum_alpha c_alpha(p) B_alpha^S$。以控制点 $b_alpha$ 定义的单纯形 Bernstein–Bézier 片为 $sum_alpha b_alpha B_alpha^S(x)$，其像落在控制点凸包内，且沿面的限制只由该面支撑的系数决定。相应域点 $xi_alpha^S = sum_a frac(alpha_a, d) S_a$（$d>0$）在该基下唯一确定 $p$。
]

#theorem[剖分样条空间与确定集][
对有限纯 $k$ 维几何单纯复形 $Delta$，记 $S_d^r(Delta)$ 为在各最大面上为次数不超过 $d$、整体 $C^r$ 的分片多项式空间。面多项式抽取映射单射；$S_d^r(Delta)$ 有限维，单一最大面时维数为 $binom(d+k, k)$。在 Bernstein–Bézier 坐标下，函数在面 $J$ 上为零当且仅当其 $J$ 支撑系数全为零，两个表示在同一面上相等当且仅当对应的面支撑系数相等。域点集 $M$ 为确定集若系数在 $M$ 上为零推出函数为零；极小确定集恰由限制映射为双射刻画，其基数等于 $op("dim") S_d^r(Delta)$，恒存在且具有仿射协变性。对 $C^0$ 样条且 $d>0$，全局域点系数映射为到全体域点函数的同构。此外，共形三角剖分在加密下保持，对共形三角剖分上的 $C^m$ 拼接，顶点–边宏单元空间的维数为 $k_V |cal(V)| + k_E |cal(E)|$。
]

令 $T_j$ 为第一类 Chebyshev 多项式；对 $n >= 2$、域 $K$ 及 $s^2=2$，设 $p(t)=sum_(j=0)^n c_j T_j(t)$。把 $n times n$ 三对角矩阵的末次超对角元修正并按首行秩一更新，所得矩阵记为同事矩阵 $C_n(s, c)$。又设 $A_n$ 为单项式到 Chebyshev 基的下三角变换矩阵。

#theorem[Chebyshev 同事矩阵][
将 $A_n$ 对角归一化为 $U=1+N$，其中 $N^n=0$，故 $U^(-1)=sum_(k=0)^(n-1)(-1)^k N^k$，并给出单项式系数与 Chebyshev 系数的互转。对 $n >= 2$，
$ op("charpoly")(C_n(s, c))(t) = frac(1, 2^(n-1) c_n) sum_(j=0)^n c_j T_j(t). $
因此 $r in K$ 是 $C_n(s, c)$ 的特征值当且仅当它是多项式 $sum_(j=0)^n c_j T_j$ 的根；取 $s=sqrt(2)$ 即得实同事矩阵的根–特征值等价。
]

在单位球面 $S^d subset bb(R)^(d+1)$ 上取归一化旋转不变测度 $mu_d$。称 $N$ 点构型为球面 $t$-设计，若对每个总次数不超过 $t$ 的多项式 $P$ 有
$ frac(1, N) sum_i P(x_i) = integral_(S^d) P(y) dif mu_d(y); $
称其为尖锐度为 $m$ 的构型，若它是 $(2m-1)$-设计且不同点之间恰有 $m$ 个不同内积。面积正则剖分指 $S^d$ 的 $N$ 个闭胞腔覆盖球面、各测度为 $1/N$ 且两两交为零测集，其范数为各胞腔球面直径的最大值。抖动求积即在各胞腔内独立按均匀测度取点。Fejér 核的三角展开及延迟 de la Vallée Poussin 核的再生性给出圆周三角多项式的相应求积公式。

#theorem[球面设计、尖锐构型与抖动求积][
设 $d >= 1$。任何球面 $(2k)$-设计至少含 $binom(d+k, k)+binom(d+k-1, k)$ 个点，且一般的 $t$-设计点数至少为 $c_d t^d$。以零均值多项式空间的 Riesz 再生核 $G_x$ 表出，则 $x_1,dots,x_N$ 为 $t$-设计当且仅当 $sum_i G(x_i)=0$。若 $x$ 是尖锐度为 $m$ 的构型，则对 $(0,4]$ 上完全单调势 $f$，它使两两弦长能量
$ E_f(x) = sum_(i != j) f(norm(x_i-x_j)^2) $
在所有同基数单射构型中达到极小；若 $f$ 严格完全单调，等号仅在同构构型处成立。该结论由 Hermite 插值多项式的 Gegenbauer 系数非负性得到；交叉多胞体构型给出 $m=2$ 的尖锐例子，而 $m=1$ 时任一等距 $1$-设计均最小，且完全单调性或尖锐性假设的缺失均有反例。最后，对每个 $d >= 1$ 存在常数 $B_d$，使 $S^d$ 具有 $N$ 个面积正则胞腔且范数不超过 $B_d N^(-1/d)$；其构造可经极坐标领圈 $Psi(u,theta)=(sin(theta) u, cos(theta))$ 的乘积测度分解归纳完成。在 $d/2<s<d/2+1$ 时，经胞腔内独立均匀抖动采样，最坏情形 Sobolev 求积误差的均方根具有最优双侧阶 $N^(-s/d)$，且 $N=1$ 时下界为 $1/sqrt(2)$；而在 $S^1$ 的等弧剖分上 $H^2$ 误差至少按 $N^(-3/2)$ 衰减，说明上界 $s<d/2+1$ 不可放宽。
]

== 求和分部算子、熵稳定通量与多维离散

设节点 $x_i$ 严格递增且 $x_0=x_L$、$x_(N-1)=x_R$。记节点值为 $bold(u)=(u(x_0),...,u(x_(N-1)))^T$。令 $R:bb(R)^N -> bb(R)^2$ 取首末两端点，$B=op("diag")(-1,1)$，并置 $E_N=R^T B R$；$E_N$ 仅在首末对角元为 $-1$ 与 $1$。

#definition[对角范数函数空间求和分部算子][
给定正权 $p_i>0$ 与微分矩阵 $D$，置 $P=op("diag")(p)$、$Q=P D$。若对函数空间 $cal(F)$ 中每个函数 $u$ 均有 $D bold(u)=bold(u')$，且
$ Q+Q^T=E_N, $
则称 $(x,p,D)$ 是 $cal(F)$-精确的 FSBP 算子。该等式等价于离散分部求和恒等式
$ u^T Q v+u^T Q^T v=u_(N-1)v_(N-1)-u_0v_0. $
]

若把单一微分矩阵换成一对 $D_+,D_-$，则 $P D_+ +(P D_-)^T=E_N$ 定义对偶配对算子；其平均 $1/2(D_+ + D_-)$ 回到普通 FSBP 算子，而 $1/2(D_+ - D_-)$ 给出负半定的迎风耗散。加上端点惩罚可将区间算子化为无边界周期算子；交错网格上同型的双线性恒等式亦成立。均匀网格上的二阶、四阶差分以及带同时近似项的谱正则化均满足这一结构；当惩罚参数不小于 $1/2$ 时，正则化算子的复特征值实部非负。

设物理通量为 $f$，熵为 $eta$，熵通量为 $F$，熵变量为 $w=nabla eta$，通量势为 $psi(u)=w(u) dot f(u)-F(u)$。

#definition[两点熵守恒与熵稳定通量][
一致且对称的两点通量 $g$ 指 $g(u,u)=f(u)$ 且 $g(u,v)=g(v,u)$。若
$ (w(v)-w(u)) dot g(u,v)=F(v)-F(u), $
则称 $g$ 熵守恒。给定矩阵耗散 $Lambda(u,v)$，令
$ h(u,v)=g(u,v)-1/2 Lambda(u,v)(w(v)-w(u)). $
若 $Lambda(u,v)$ 在 $w(v)-w(u)$ 上的二次型非负，则相邻单元界面上的熵产生为
$ sigma(u,v)=-1/2 (w(v)-w(u)) dot Lambda(u,v)(w(v)-w(u)) <= 0, $
此时 $h$ 熵稳定。
]

#theorem[通量差分格式的守恒与熵平衡][
在 FSBP 节点上取体积项 $sum_n 2 D_(i n) f^("vol")(u_i,u_n)$，并加入边界惩罚 $p_i^(-1)(R^T B(R f(u)-hat(f)))_i$，其中 $hat(f)$ 收集左右目标边界通量 $f_L,f_R$。若体积通量一致对称，则离散质量满足
$ frac("d", "d" t) (sum_i p_i u_i)=f_L-f_R. $
若体积通量为熵守恒流，则离散熵的时间导数等于边界熵势差；在多单元网格上还须加上各内部界面的熵产生。熵守恒通量使内部界面贡献成对抵消，熵稳定通量使其总和不正。因此总离散熵仅由物理边界驱动，并在周期或弱耦合边界条件下守恒或单调不增。
]

#proof[
关键是将 $Q+Q^T=E_N$ 作用于体积项。用全 $1$ 向量收缩时，通量的一致性与对称性使内部节点成对消去，仅余两端边界。对熵收缩，Tadmor 等式把每个对称对的贡献写成熵势差，而边界项给出表面通量。多单元求和时相邻界面的法向相反，故界面项按给定通量相加；耗散二次型的负性立即给出熵不等式。
]

另一类构造合并体积节点与表面节点。设 $Q^v$ 为体积微分算子，$E^v$ 为体积到表面的外推，$B^f$ 为对称表面法向矩阵，定义分块矩阵
$ Q=1/2 mat(delim: "[", Q^v-(Q^v)^T, (E^v)^T B^f; -B^f E^v, B^f). $

#theorem[广义偏斜混合求和分部恒等式][
对任意 $Q^v,E^v$ 与对称 $B^f$，上述 $Q$ 恒满足
$ Q+Q^T=op("diag")(0,B^f). $
该式不依赖体积或表面求积精度。若 $V$ 把模态系数映到体积与表面的合并节点，则
$ V^T(Q+Q^T)V=(V^f)^T B^f V^f. $
]

在 $bb(R)^d$ 的有限周长区域上，若正权求积对总次数不超过 $2p$ 的多项式精确，则每个坐标方向均存在 $p$ 阶对角范数求和分部算子；其离散形式把体积导数化为边界法向积分，区域剖分时内部面法向积分成对抵消。任意次数的 Gauss--Lobatto--Legendre 配点也给出同一结构。

#theorem[设计阶判据][
设 FSBP 算子族 $D_n$ 满足 $norm(D_n)_infinity <= C h_n^(-1)$，其精确函数空间由 $p+1$ 个 $C^(p+1)$ 函数张成，这些函数的 $p+1$ 阶导数一致有界且逆 Wronskian 一致有界，则差分对每个 $C^(p+1)$ 函数具有 $p$ 阶截断误差。特别地，多项式精确到次数 $d$ 的一致有界族具有设计阶 $d$；通量差分体积项在同样正则性下保持此阶。
]

== 时间积分的稳定性、守恒性与阶条件

设 $E$ 为 Banach 空间。对步长 $Delta t>0$，曲线 $w:bb(R)->E$ 的后向差分商定义为

#definition[后向差分商][
  对于 $Delta t > 0$，$w: bb(R) -> E$，令
  $ partial_t^+ w(t) = frac(w(t) - w(t - Delta t), Delta t). $
]

该算子关于函数线性，在常值曲线上为零；当 $Delta t!=0$ 时乘回步长即得后向增量。在均匀网格 $t_n=n Delta t$ 上，每个差分商是相邻区间上导数的平均，由 Cauchy–Schwarz 不等式得到一致 $L^2$ 估计。

#theorem[后向差分的网格 $L^2$ 稳定性][
  若 $w$ 在 $[0,N Delta t]$ 上连续可微，则
  $ Delta t sum_(n=1)^N norm(partial_t^+ w(n Delta t))^2 <= integral_0^(N Delta t) norm(w'(t))^2 dif t. $
  类似地，$[a,b]$ 上有 $norm(w(b)-w(a))^2 <= (b-a) integral_a^b norm(w'(t))^2 dif t$。
]

#proof[
  对每个网格单元用 $norm(w(t_n)-w(t_(n-1)))^2 <= Delta t integral_(t_(n-1))^(t_n) norm(w'(t))^2 dif t$，除以 $Delta t$ 后求和即可。二阶情形将后向 Taylor 积分余项 $(b-a)u'(b)-(u(b)-u(a))=integral_a^b (t-a)u''(t) dif t$ 应用于各单元，得到截断误差的离散 $L^2$ 界 $frac(1,3) (Delta t)^2 integral_0^(N Delta t) norm(u''(t))^2 dif t$。
]

累积误差由离散 Grönwall 不等式控制。若 $u,beta:bb(N)->bb(R)$，$A in bb(R)$，且 $beta_i>=0$、$u_n<=A+sum_(i=0)^(n-1) beta_i u_i$，则

#theorem[离散 Grönwall 不等式][
  对整数 $j$ 有
  $ u_j <= A product_(i=0)^(j-1)(1+beta_i) <= A upright("exp")(sum_(i=0)^(j-1) beta_i), $
  后一不等式在通常的非负性条件下成立。
]

证明由乘积恒等式 $product_(i=0)^(j-1)(1+beta_i)=1+sum_(i=0)^(j-1) beta_i product_(m=0)^(i-1)(1+beta_m)$ 归纳吸收。隐式、滞后耗散和线性强迫版本由同样的吸收技巧与离散极化恒等式 $2a(a-b)=a^2-b^2+(a-b)^2$ 得到；当 $a Delta t<=1/2$ 时无需额外的小性条件。均匀网格上的 Caputo $L^1$ 离散采用权 $delta_p(alpha)=(p+1)^(1-alpha)-p^(1-alpha)$；当 $0<alpha<1$ 时权严格递减，分部求和将历史差分重排为正系数项，在仿射函数上精确，并有 $O(Delta eta^(2-alpha))$ 截断误差。

为保持耗散与哈密顿结构，考虑内积空间上的泛函 $H$。

#definition[离散梯度][
  映射 $g:H times H -> H$ 称为 $H$ 的离散梯度，若
  $ lr(chevron.l g(y,x), y-x chevron.r) = H(y)-H(x) $
  对所有 $x,y$ 成立；若还有 $g(x,x)=nabla H(x)$，则称其为相容离散梯度。
]

一维情形在 $y!= x$ 时离散梯度唯一为 $(H(y)-H(x))/(y-x)$。平均向量场、Gonzalez 中点和 Itoh–Abe 坐标增量构造都是相容离散梯度；坐标版本在闭球内有局部 Banach 压缩可解性，并有二阶展开。若一步满足 $x_1-x_0=Delta t B(x_1,x_0)g(x_1,x_0)$ 且 $B$ 半负定，则
$ H(x_1)-H(x_0)=lr(chevron.l g(x_1,x_0),x_1-x_0 chevron.r)=Delta t lr(chevron.l g(x_1,x_0),B(x_1,x_0)g(x_1,x_0) chevron.r)<=0, $
故离散梯度步保持能量单调性；斜对称的 $B$ 保持与流正交的另一不变量。对称半步组合给出时间对称格式。

算子分裂以两个步长指标传播族 $phi.alt_D,phi.alt_R$ 为基本对象，对称 Strang 步为 $S_{Delta t}=phi.alt_D(Delta t/2)circle.small phi.alt_R(Delta t)circle.small phi.alt_D(Delta t/2)$。若 $phi.alt_D(Delta t/2)circle.small phi.alt_D(Delta t/2)=phi.alt_D(Delta t)$，则 $N+1$ 个 Strang 步可望远镜消去为初始半步、一个 $phi.alt_R$ 与 $N$ 个合并内步；这一合并对强连续半群、群和子步 Euler 都成立。若 $J$ 在两个基本步下不增，则迭代保持 $J$；范数空间上迭代的 Lipschitz 因子为 $(C_D^2 C_R)^N$。子步 Euler 的稳定性由 CFL 条件控制，且一致子步数下的 Lipschitz 界由 $upright("exp")(Delta t K)$ 控制。线性 carryover 分裂中，显式-隐式顺序在垂直半步之后取水平两步可消去全部二阶交叉项，冻结预测状态则留下 $O(Delta t^2)$ 缺陷。

Runge–Kutta 方法的阶由 Butcher 有根树描述。对表 $(A,b,c)$ 和树 $tau$，递归定义基本微分与树权 $Phi(tau)$，密度记为 $gamma(tau)$。

#theorem[Butcher 阶定理][
  表 $(A,b,c)$ 具有 $p$ 阶，当且仅当对所有 $abs(tau)<=p$ 的有根树 $tau$ 有
  $ Phi(tau)=frac(1,gamma(tau)). $
  对显式表，这等价于局部误差 $O(h^(p+1))$。
]

代数稳定条件 $b_i>=0$ 且 $M_(i j)=b_i a_(i j)+b_j a_(j i)-b_i b_j$ 半正定，蕴含 $B$-稳定，并在稳定函数有定义时蕴含 $A$-稳定；若 $R_T(z)->0$ 当 $abs(z)->infinity$，则得到 $L$-稳定。对称表 $M=0$ 保持二次不变量，并给出辛流定理。简化假设 $B(p),C(q),D(r)$ 通过超收敛定理推出树阶，三级 Radau IIA 达到 $5$ 阶且为尖锐。配置 Runge–Kutta 表由节点 Lagrange 插值的积分生成，满足 $C(M+1)$，并由求积次数得到 $B(d+1)$ 和读出超收敛；修正中点方法用显式校正迭代实现，其稳定函数为 $(z+2)/(2-z)$，$A$-稳定但非 $L$-稳定。嵌入对 $(b,hat(b))$ 的误差估计为 $h sum_i (hat(b)_i-b_i) f(Y_i)$。阻尼 Chebyshev 稳定化则给出负实轴稳定区间下界 $beta(epsilon.alt)s^2<ell_s^epsilon.alt$，其阶段递推具有闭式 Chebyshev 表示。

== 时间积分离散化方法的结构与误差估计

本节讨论二阶振荡系统、分数阶演化方程、刚性系统及几何系统的离散化。以下从单步格式出发，依次说明逼近界、离散分数阶算子、稳定性估计与一般阶条件。

#definition[滤波三角积分器][考虑标量二阶振荡方程 $u'' + omega^2 u = g(u)$。设 $k$ 为步长，$omega$ 为频率，精确传播矩阵为
$ M(k, omega) = mat(delim: "(", cos(k omega), k "sinc"(k omega); -omega sin(k omega), cos(k omega)) , $
其中 $"sinc"(x) = sin x \/ x$ 且在 $x = 0$ 取 $1$。滤波单步格式保留该线性传播，并在位移分量中加入 $(k^2 \/ 2) psi(k omega) g(phi(k omega) u)$。常用滤波器有 $psi(x) = "sinc"(x)$、$phi(x) = "sinc"(x \/ 2)^2$，以及 Grimm–Hochbruck 组合 $ "sinc"(x) "sinc"(x \/ 2)^2$、$cos x "sinc"(x)^2$、$ "sinc"(x)^3$。]

#theorem[三角逼近与谐振子判据][对任意实数 $x$ 及 $0 <= gamma <= 1$，有 $|sin x| <= |x|^gamma$；并且 $|"sinc"(x) - 1| <= x^2 \/ 6$ 及 $|"sinc"(x) - 1| <= 2|x|^gamma$（$0 <= gamma <= 2$）。在区间 $[0,k]$ 上，余弦传播核的一步时间 $L^2$ 缺陷不超过
$ frac(4, 2 gamma + 1) k^(2 gamma + 1) omega^(2 gamma) , $
缩放 $"sinc"$ 核有同类界，而位移核具有与频率无关的三次界 $k^3 \/ 3$。对 Störmer–Verlet，修正二次能量
$ tilde(H)_(k,omega)(u,v) = frac(1,2) lr((omega^2 (1 - (k omega \/ 2)^2) u^2 + v^2)) $
在 $(0,0)$ 外正定当且仅当 $omega != 0$ 且 $|k omega| < 2$。界内轨道一致有界；越界时存在模大于 $1$ 的实特征值，轨道指数增长。前向 Euler 严格增能，后向 Euler 严格耗能，而精确三角步保持能量。]

#definition[变步长 L1 Caputo 差分][设 $t_k$ 在基指标后严格递增，$rho_k = t_k - t_(k-1)$。L1 Caputo 权定义为
$ A_(n-k)^((n)) = frac((t_n - t_(k-1))^(1-beta) - (t_n - t_k)^(1-beta), Gamma(2-beta) (t_k - t_(k-1))) , $
离散算子为
$ cal(D)_(n_0)^beta v_n = sum_(k = n_0 + 1)^n A_(n-k)^((n)) (v_k - v_(k-1)) . $
互补核 $P_(n-j)^((n))$ 由对偶恒等式 $sum_j P_(n-j)^((n)) A_(j-k)^((j)) = 1$ 递归确定；归一化核 $G$ 满足 $P_(n-j)^((n)) = Gamma(2-beta) rho_n^beta G_(n,j)$。]

#theorem[离散 L1 算子的稳定性][设 $H$ 为实内积空间。L1 算子满足离散矫顽性
$ frac(1,2) cal(D)_N^beta (norm(v)^2)^n <= chevron.l cal(D)_N^beta v^n, v^n chevron.r . $
互补核对偶给出精确离散反演
$ sum_(j = n_0 + 1)^n P_(n-j)^((n)) cal(D)_(n_0)^beta v_j = v_n - v_(n_0) . $
由此得到离散比较原理：若初值及所有差分逐点有序，则终值有序；在任意严格单调网格上还成立 Kopteva 型障碍与稳定性估计。]

#theorem[离散 Grönwall 与误差传播][设 $mu > 0$，谐波权递推满足
$ e_n <= frac(mu,n) sum_(i=1)^(n-1) e_i + delta . $
则 $e_n <= delta F_mu(n)$，其中 $F_mu$ 是相应的谐波权因子。该因子在 $0 < mu < 1$ 时一致有界，在 $mu = 1$ 时不超过 $log n + 1$，在 $mu > 1$ 时渐近等价于 $n^(mu - 1) \/ ((mu - 1) Gamma(mu))$。隐式格式的乘积因子 $product (1 - Delta t a_k)^(-1)$ 给出同类估计。连续流则由 Lady Windermere 分解把局部缺陷经 $exp(L t)$ 累积，得到阶 $p$ 格式的全局误差 $O(h^p)$。]

#theorem[一般阶条件与结构保持][一般 Runge–Kutta 方法由 Butcher 表 $(A,b,c)$ 给出，其阶 $p$ 条件可统一写成：对每个阶不超过 $p$ 的 Butcher 树 $tau$，方法树权等于 $1 \/ gamma(tau)$，其中 $gamma(tau)$ 为树密度。Gauss–Legendre 配置法满足 $B(2M+2)$ 与 $C(M+1)$，并等价于相应 Petrov–Galerkin 条件；Lobatto IIIC 格式刚性精确且 $A$-稳定；IMEX 表在共享节点下分离隐式、显式及交叉树条件。分裂格式的伴随由逆序并交换算子得到，可逆传播子满足精确伴随反演；分级辛分裂由升序与降序半步的对称复合得到，保持时间对称性。Kahan–Hirota–Kimura 离散化将二次向量场极化，得到双有理的一步映射。]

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
#context metadata(counter(page).get().first()) <pages>
