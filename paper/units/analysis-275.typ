== 非自治二分性、非局部边值问题与 Painlevé I 方程

设 $E$ 为实 Banach 空间。对两个非自治方程 $x'(t) = f(t, x(t))$ 与 $y'(t) = g(t, y(t))$，称映射族 $(H(t), G(t))$ 给出二者之间的全局非自治拓扑共轭，如果对每个 $t$ 映射 $H(t)$ 与 $G(t)$ 互为连续的逆，且它们与恒等映射之差关于 $t$ 一致有界；局部版本把这一要求限制在给定集合上。每个时间截面因此给出 $E$ 的一个同胚。自治情形的共轭关系对恒等映射、交换与复合封闭，全局共轭可限制为任意子集上的局部共轭；若线性部分具有均匀指数二分性且非线性项在原点取零值，则任何这样的全局共轭都固定原点。Hartman–Grobman 正则性尖锐性猜想（全局与局部）断言，存在 $C^1$ 的有界 Lipschitz 扰动，使所得共轭映射的正则性不能再提高；在欧氏空间上该猜想要求对每个维数 $n >= 2$ 成立，其成立即在每个这样的维数中给出谱双曲自治系统的相应反例。

对线性部分 $x'(t) = A(t) x(t)$，指数二分性要求演化算子沿投影 $P(t)$ 的像在时间正向指数衰减、在 $P(t)$ 的核上反向指数衰减；均匀情形中常数与指数率不依赖于时间，非均匀情形则允许依赖于初值时刻的指数修正。二分性给出整条实轴上的 Green 核算子。

#definition[非自治 Green 算子][设 $A(t)$ 为连续算子族，$P(t)$ 为投影算子族，$U(t,s)$ 为相应的演化算子。定义 Green 核
$ k(t,s) = cases(U(t,s) P(s) & "若" s <= t, - U(t,s)(1 - P(s)) & "若" s > t) $
并令 $(cal(G) phi)(t) = integral_(-infinity)^infinity k(t,s) phi(s) dif s$。]

当核可积时，$cal(G)$ 在半直线上给出常数变易公式；Tonelli 型的指数核移位不等式给出其指数权估计。

#theorem[半线性流的全局适定性][设 $A$ 与 $f$ 在 $bb(R) times E$ 上联合连续，且存在局部可积函数 $r$ 使 $norm(f(t,x) - f(t,y)) <= r(t) norm(x-y)$。则初值问题 $x'(t) = A(t)x(t) + f(t,x(t))$ 对任意初值在整个实轴上有唯一经典解 $X(t, t_0, x_0)$，它满足初值条件 $X(t_0, t_0, x_0) = x_0$、上链恒等式 $X(t,s,X(s,t_0,x_0)) = X(t,t_0,x_0)$ 以及稳定性估计
$ norm(X(t,t_0,x_0) - X(t,t_0,y_0)) <= norm(x_0 - y_0) exp(abs(integral_(t_0)^t (norm(A(s)) + r(s)) dif s)) $。]

#proof[局部解的存在唯一性由压缩映射给出，局部 Lipschitz 率在紧区间上可积；用 Grönwall 比较估计控制解的范数，即可把解延拓到整条实轴，所得估计同时给出唯一性。]

在截断方面，到半径 $epsilon$ 的闭球的径向收缩在一般赋范空间中是 $2$-Lipschitz 的，在实内积空间中是 $1$-Lipschitz 的；因此 $F(t, rho_epsilon(x))$ 在全空间上联合连续、全局 $2 r(t)$-Lipschitz，并且在 $F(t,0) = 0$ 时有界于 $r(t) epsilon$。

转向区间 $[a,b]$ 上的 $n$ 阶首一线性微分算子
$ T_n[M] u(t) = u^((n))(t) + sum_(k=0)^(n-1) c_k(t) u^((k))(t) + M u(t) $。

#definition[非局部两点边值问题][设 $B_i(u) = sum_(j=0)^(n-1) (alpha_(i j) u^((j))(a) + beta_(i j) u^((j))(b))$ 为两点边值泛函，$C$ 为 $C([a,b])$ 上的连续线性泛函，$delta_i in bb(R)$。非局部边值问题是指求 $u in C^n([a,b])$，使
$ T_n[M] u = sigma, quad B_i(u) = delta_i C(u) quad (1 <= i <= n) $；
$C = 0$ 时即回到通常的两点边值问题。]

#theorem[齐次 Green 函数的存在唯一性][设 $a < b$，$n >= 1$。齐次 Green 函数 $G(t,s)$ 在 $[a,b] times [a,b]$ 上至多一个；当 $n >= 2$ 且系数连续时，$G$ 在整个正方形上联合连续。$G$ 存在当且仅当齐次边值问题只有零解，也当且仅当 $n$ 个单位边值问题 $T_n[M] omega_i = 0$、$B_j(omega_i) = delta_(i j)$ 同时唯一可解。]

#proof[把 $n$ 阶方程写成 $n$ 维一阶伴随方程组，并用 Dyson 传播子表示其解；在 $t = s$ 处对 $n-1$ 阶导数规定跳跃条件，即得 Green 函数与单位边值解之间的显式对应。]

#theorem[秩一非局部扰动][设 $n >= 2$，$G$ 为 $(T_n[M], B)$ 的齐次 Green 函数，$omega_i$ 为第 $i$ 个单位边值问题的解，$C$ 为连续线性泛函。若 $1 - sum_j delta_j C(omega_j) != 0$，则扰动后的非局部 Green 函数存在，并由 $G$、$omega_i$ 与 $C$ 显式给出，其形状与 Sherman–Morrison 公式一致。]

作为对照，$M = 0$ 时 $[0,1]$ 上的周期问题 $u'' = 0$、$u(0) - u(1) = 0$、$u'(0) - u'(1) = 0$ 是共振的，不存在齐次 Green 函数。

最后考虑第一 Painlevé 方程 $y''(z) = 6 y(z)^2 - z$。在 Boutroux 坐标下，形式渐近级数的各项由分支系数给出；在带割线的复平面以及共轭对称的移位楔形域 $D_R = lr(\{ t in bb(C) | op("Re") t + abs(op("Im") t)/3 >= R \})$ 上可以逐项截断并得到余项估计。借助移位射线上的 Green 算子与压缩映射，可以构造出唯一的全纯 Boutroux tritronquée 解 $y_0$，其定义域包含扇形 $lr(\{ z in bb(C) | abs(op("arg") z) <= 7 pi / 15, abs(z) >= R_0 \})$。五重旋转对称给出旋转分支 $y_1(z) = omega^2 y_0(omega z)$ 与 $y_(-1)(z) = overline(omega)^2 y_0(overline(omega) z)$，其中 $omega = exp(2 pi i / 5)$；沿正实轴，$y_1$ 与 $y_(-1)$ 之间的 Stokes 跳跃指数小，其振幅 $c$ 为纯虚数。

该方程可写成等单值的 Lax 对：谱矩阵 $A(lambda; x, y, y')$ 与形变矩阵 $B(lambda; y)$ 满足零曲率恒等式，并可经精确规范变换化为标准形。沿五条典型 Stokes 射线 $op("arg") lambda = 2 pi k / 5$ 构造次主导解 $psi_k$ 后，相邻解的 Wronskian 满足 $W(psi_k, psi_(k+1)) = i$，Stokes 乘子则为 $s_k = -i W(psi_(k-1), psi_(k+1))$。

#theorem[Painlevé I 的等单值性][设 $y$ 为开集 $U subset bb(C)$ 上方程 $y'' = 6 y^2 - x$ 的全纯解。则典型 Stokes 解满足 Jimbo–Miwa–Ueno 形变方程 $partial_x Psi_k(0; x) = B(0; y(x)) Psi_k(0; x)$，从而每个 Stokes 乘子 $s_k(x, y(x), y'(x))$ 在 $U$ 上导数为零；若 $U$ 连通，则这些乘子与 $x$ 无关。]

#proof[沿复线段把 $x$-导数从 Lax 方程输运到射线上的 Volterra 算子，对核中的指数项作二阶 Taylor 余项估计，再用压缩映射控制参数 $x$ 的扰动；令 $x$ 趋于 $x_0$ 即得形变方程，对 Wronskian 求导即得乘子不变。]

在正实轴 $x = 6 s^2 -> +infinity$ 上，$lambda = s$ 是 Lax 相位的简单鞍点。在鞍点附近，四次根分支与相位满足精确恒等式，如 $u_2(s) = -u_0(s)$ 与 $Phi_2(s) = Phi_0(s)$；据此得到 $psi_0$ 与 $psi_2$ 的鞍点射线 Volterra 表示及最速下降型扰动估计。把它与钥匙孔形 Cauchy 色散关系以及正实轴上的精确 Wronskian 跳跃结合，即得鞍点 Stokes 连接公式，并精确确定 tritronquée 解的跳跃振幅 $c$。
