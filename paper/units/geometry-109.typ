== 环面配置、广义重心坐标与平移孤子

设 $T=(bb(C)^times)^n$。对整数向量 $a in bb(Z)^n$，定义洛朗特征
$ chi_a (z) = product_(j=1)^n z_j^(a_j) . $
#definition[环面配置][
给定 $m times n$ 整数矩阵 $A=(a_(i j))$ 与参数 $alpha_i in bb(C)^times$，第 $i$ 个子环面为 $H_i=lr({ z in T | chi_(a_i)(z)=alpha_i })$。这些子环面的族记为 $A$，其并 $union.big_i H_i$ 为配置的支撑，补空间 $M(A)=T without union.big_i H_i$ 为开子流形。若所有 $abs(alpha_i)=1$，称 $A$ 为复化的；若所有 $alpha_i=1$，称其为中心化的。中心化蕴含复化。
]
每个特征连续，故各 $H_i$ 闭，补空间确实开。坐标置换、以幺模整数矩阵作单项变换以及平移均保持配置结构，并诱导补空间之间的 $C^r$ 微分同胚；它们也分别保持中心化或复化性质。

#theorem[复化配置补空间的极小性][
复化环面配置的补空间 $M(A)$ 是极小空间，即同伦等价于胞腔数等于贝蒂数的胞腔复形；其整数奇异同调在各维自由，中心化配置的整数上同调无扭。极小性与同伦型及微分同胚不变，空配置和全环面亦属极小情形。
]
特别地，$bb(C)^times without {1}$ 是极小空间。虽然 $z_1=2$ 定义的配置不复化，其补空间仍与上述空间微分同胚且极小；反过来，两条平行子环面的例子说明，要消去参数而中心化任意配置，最大秩假设不可省。

设 $(M,g)$ 为黎曼流形，以 $nabla$ 记列维-奇维塔联络。对光滑向量场 $V$，若存在光滑函数 $f$ 与光滑一形式 $theta$，使
$ nabla_u V(x)=f(x)u+theta_x(u)V(x) $
对所有切向量 $u$ 成立，则称 $V$ 以 $f$ 和 $theta$ 为数据托斯形成。

#definition[托斯形成向量场][
满足 $nabla_u V(x)=f(x)u+theta_x(u)V(x)$ 的光滑向量场 $V$ 称为托斯形成的；$theta=0$ 时称共圆型，$f=1$、$theta=0$ 时满足 $nabla_u V=u$，而 $f=0$ 且 $theta!=0$ 时称循环型。若还满足 $theta_x(V_x)=0$，则称扭矩型。
]
当维数至少为 $2$ 且 $V$ 处非零时，$f$ 与 $theta$ 唯一确定。令 $omega=g.flat V$，则
$ (nabla_u omega)_x(w)=f(x)g_x(u,w)+theta_x(u)omega_x(w), $
$ upright("d")omega_x(u,w)=theta_x(u)omega_x(w)-theta_x(w)omega_x(u). $
若进一步有 $omega(V)=e^(2 rho)$，则 $theta_x(u)=upright("d")rho_x(u)-f(x)e^(-2 rho(x))omega_x(u)$，且扭矩条件等价于 $f=upright("d")rho(V)$。共形换标 $tilde(g)=e^(2sigma)g$ 使黎曼梯度乘以 $e^(-2sigma)$；而秩一变形 $bar(g)=g+omega times.o omega$ 给出
$ op("grad")_bar(g)phi=op("grad")_g phi-frac(V(phi),1+g(V,V))V . $

设平面定向欧氏空间中 $P$ 是以 $p_0,...,p_(n-1)$ 为顶点的凸多边形，$e_i=p_(i+1)-p_i$ 且下标模 $n$。取定向面积形式 $omega$，定义边高 $h_i(x)=omega(e_i,x-p_i)$ 与转角面积 $c_j=omega(e_(j-1),e_j)$，并令 $I_j=\{0,...,n-1\} without \{j-1,j\}$。瓦赫斯普雷斯权与坐标分别为
$ W_j(x)=c_j product_(k in I_j) h_k(x), quad lambda_j(x)=frac(W_j(x),sum_k W_k(x)) . $

#theorem[瓦赫斯普雷斯坐标的基本性质][
若 $P$ 严格凸且所有转角面积 $c_j>0$，则分母 $W=sum_j W_j$ 在 $P$ 的凸包上处处为正；每个 $lambda_j$ 非负，在内部严格正，并满足
$ sum_j lambda_j(x)=1, quad sum_j lambda_j(x)p_j=x . $
在顶点 $p_m$ 处有 $lambda_j(p_m)=delta_(j m)$，在边上退化为线性插值，且各 $lambda_j$ 在凸包上连续可微。非凸或退化多边形可使分母为零，故严格凸性不可削弱。
]
正 $n$ 边形中心处各坐标均为 $n^(-1)$，而在正方形上分母恒为 $1$。这些坐标是凸多边形上插值与几何造型的标准工具。

设 $Omega subset bb(R)^n$ 为非空开集，$u in C^infinity(Omega)$，其图为 $X_u(x)=(x,u(x))$。记 $nu_u$ 为向上单位法向量，$H_u$ 为图关于此定向的平均曲率。若单位向量 $T$ 满足
$ H_u(x)=lr(chevron.l nu_u(x), T chevron.r) $
对所有 $x in Omega$ 成立，则称 $u$ 为速度 $T$ 的图平移孤子；当 $Omega=bb(R)^n$ 时称其定义于全空间。图的像在环境空间中闭时，其诱导度量完备。由 $u$ 生成的移动高度
$ w(t,x)=u(x-t T')+t T_(n+1) $
给出图的平移族，并满足图平均曲率流方程。

#definition[图平移孤子][
称满足 $H_u(x)=lr(chevron.l nu_u(x), T chevron.r)$、$norm(T)=1$ 且 $u in C^infinity(Omega)$ 的函数 $u$ 为定义在 $Omega$ 上的图平移孤子；若 $Omega=bb(R)^n$，则称其为全空间图平移孤子。
]
例如 $-log(cos x_0)$ 在 $abs(x_0)<pi\/2$ 上是竖直的格里姆收割者孤子；沿无关方向作柱面延拓，可把低维极小图提升为水平运动的平移孤子。

#theorem[图平移孤子的椭圆结构、刚性与分类][
定义在连通开集上的图平移孤子的平均曲率及加权平均曲率满足二阶椭圆方程；若 $H_u>=0$，则或 $H_u equiv 0$，或处处 $H_u>0$。定义在全空间且梯度全局有界的平移孤子必为仿射函数。在 $bb(R)^2$ 上，任一竖直全空间图平移孤子均为二维碗孤子；三维中任何内在完备的竖直图平移孤子在定义域上严格凸。非竖直方向的情形不存在定义在有界区域上的外闭图平移孤子。
]
平均曲率流的内点梯度估计与曲率估计给出相应的紧性；完全二维图平移孤子在小熵条件下的吹缩具有二分性。二维碗孤子的高斯熵小于 $2$。

最后，对 $bb(R)^(n+1)$ 中子集 $S$，以高斯 $F$-泛函关于中心与尺度取上确界得到高斯熵 $lambda(S)$。它在欧氏运动、正伸缩和抛物重标度下不变，任一仿射超平面的熵为 $1$。若 $lambda(S)<infinity$，则对任意 $x_0$ 与 $R>0$，
$ mu^n(S inter B_R(x_0)) <= e^(1\/4)(4pi)^(n\/2)R^n lambda(S), $
其中 $mu^n$ 为归一化 $n$ 维欧氏面积测度；故有限熵子集在每个欧氏球内有有限面积。
