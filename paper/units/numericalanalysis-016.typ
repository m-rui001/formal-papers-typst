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
