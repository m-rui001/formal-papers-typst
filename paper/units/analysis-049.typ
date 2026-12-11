== 变分法：Γ 收敛、Young 测度、形状演算与极小极大

设 $X$ 为拓扑空间，$cal(L)$ 为指标集 $I$ 上的滤子，$(F_iota)_(iota in I)$ 是一族取值于 $[-infinity, infinity]$ 的泛函。

#definition[沿滤子的 Γ 收敛][
称 $(F_iota)$ 沿 $cal(L)$ 下 Γ 收敛于 $f$，若对每个 $x in X$ 与每个沿 $cal(L)$ 趋于 $x$ 的网 $(u_iota)$，
$ f(x) <= op("liminf")_(iota -> cal(L)) F_iota (u_iota). $
上 Γ 收敛由反向不等式 $f(x) >= op("limsup")_(iota -> cal(L)) F_iota (u_iota)$ 定义；两者同时成立即称沿 $cal(L)$ Γ 收敛于 $f$。
]

沿 $bb(N)$ 的滤子 Γ 收敛与序列式 Γ 收敛一致；在真滤子下 Γ 极限唯一。

#theorem[Γ 收敛的基本变分定理][
设 $cal(L)$ 为真滤子，$(F_iota)$ 沿 $cal(L)$ Γ 收敛于 $f$。若 $u_iota -> x_0$，且 $u_iota$ 是 $F_iota$ 的渐近极小点，则 $x_0$ 是 $f$ 的全局极小点，$f(x_0) = op("inf")_(x in X) f(x)$，并且 $F_iota (u_iota) -> f(x_0)$。
]
#proof[下界由下 Γ 不等式与常值网给出，上界由取近似极小点得到；两条不等式夹出等号，能量收敛随之成立。]

点态极限与 Γ 极限可以不同：一维移动势阱在 $x = nu$ 处取 $0$、其余处取 $1$，沿 $nu -> 0^+$ 逐点收敛于 $1$，却 Γ 收敛于在 $0$ 取 $0$ 的泛函。

设 $(alpha, mu)$ 为有限 Borel 测度空间，$E$ 为局部紧、第二可数 Hausdorff 的标准 Borel 空间。称族 $(nu_x)_(x in alpha)$ 为 Young 测度，若每个 $nu_x$ 是概率测度且 $x mapsto nu_x (A)$ 对可测集 $A$ 可测。称可测映射列 $u_n$ 生成 $nu$，若对每个在无穷远处消失的连续函数 $phi$ 有
$ integral_alpha phi (u_n (x)) dif mu -> integral_alpha integral_E phi dif nu_x dif mu. $
称 $(u_n)$ 相对 $mu$ 紧，若对任意 $epsilon > 0$ 存在紧集 $K$ 使 $mu (lr(\{ x | u_n (x) in.not K \})) <= epsilon$ 对所有 $n$ 成立；非负强制函数的积分一致有界即可推出紧性。

#theorem[Young 测度基本定理][
紧的可测映射列 $(u_n)$ 有子列生成某个 Young 测度 $nu$。
]
#proof[对图测度作 vague 紧性抽取，再用可测剖分把它分解为纤维概率测度；紧性保证质量不逃逸到无穷远。]

若 $u_n$ 几乎处处取值于闭集 $A$，则极限纤维的支集含于 $A$，且非负连续被积函数的积分下半连续。Rademacher 方波列取值于 $[-1, 1]$，因而紧，并生成对称两点测度。Carathéodory 被积函数保证复合映射与配对可测，重心与 Jensen 不等式给出凸能量的松弛下界。

称 $W : bb(R)^(m times n) -> bb(R)$ 秩一凸，若对任意 $A$ 与秩不超过 $1$ 的 $X$，函数 $t mapsto W(A + t X)$ 在 $bb(R)$ 上凸。行列式沿秩一直线是仿射函数，因而秩一凸。若沿每条秩一直线 $g(s) = W(A + s (a times.o b))$，$g$ 与 $g'$ 均在 $bb(R)$ 上可微，则 $W$ 秩一凸当且仅当所有这些 $g$ 的二阶导数处处非负，这是沿直线的一维凸性判据逐方向使用的结果。
若 $f in C^2$ 且 $mu > 1$，称 $f$ 为 $mu$-椭圆的，若二阶导数满足以 $(1 + norm(B)^2)^(mu/2)$ 归一化的双侧界；此时 $f$ 严格凸。面积型被积函数 $m_p (Z) = (1 + norm(Z)^p)^(1/p)$ 具有线性增长，而 $m_2$ 是 $3$-椭圆的。

在形状演算中取 $F_tau (x) = x + tau Theta (x)$。若 $Theta$ 全局 $M$-Lipschitz 且 $abs(tau) M < 1$，则 $F_tau$ 是保域同胚，$det D F_tau >= (1 - abs(tau) M)^d > 0$，且梯度的拉回满足只依赖于导数上界与 Jacobi 行列式正下界的 $L^2$ 估计。

#proposition[平面周长的形状导数][
设 $Omega subset bb(R)^2$ 为有界开集，其边界由正则简单闭曲线给出，$nu$ 为外法向，$H$ 为标量平均曲率。则对 $V_0 in C^1 (bb(R)^2, bb(R)^2)$ 有
$ dif/(dif t)|_(t=0) cal(H)^1 (partial F_t (Omega)) = integral_(partial Omega) H chevron.l V_0, nu chevron.r dif cal(H)^1. $
]
#proof[将超曲面片边界积分的变分公式与切向散度恒等式合并，其中 $op("div")_Gamma V_0 = op("div") V_0 - chevron.l D V_0 nu, nu chevron.r$。]

区域积分的形状导数由 Hadamard–Zolésio 边界表示给出，状态方程与伴随方程给出 Céa 型微分公式；强制双线性型 $B$ 下的 Riesz 形状梯度满足 $B(nabla_B J, v) = -dif J (v)$ 与 $dif J (nabla_B J) <= -C norm(nabla_B J)^2$。

极小极大理论以 Krasnoselskii 属为基础。对称集 $A$ 的属 $gamma(A)$ 是使存在连续、奇且处处非零的映射 $A -> bb(R)^n$ 的最小 $n$；它对包含单调并在闭对称集上次可加，$gamma(emptyset) = 0$，含 $0$ 的集之属为无穷，$bb(R)^m$ 中正半径球面的属恰为 $m$。Borsuk 奇映射定理断言：$n$ 维实赋范空间中有界对称开邻域上的连续奇映射，若目标维数小于 $n$，必有零点；故对称边界的属至少为 $n$。

设 $E$ 为实 Banach 空间。容许路径空间由在闭集 $K_0 subset K$ 上与 $g_0$ 一致的连续映射 $gamma : K -> E$ 组成，极小极大值为 $c = op("inf")_gamma op("sup")_(u in K) phi (gamma (u))$，其中 $K$ 为非空紧伪度量空间。

#theorem[山路定理][
设 $phi in C^1 (E, bb(R))$，且存在 $rho, alpha > 0$ 与 $e in E$ 使 $rho < norm(e)$，$phi (0) <= 0$，$phi (e) <= 0$，并在球面 $norm(u) = rho$ 上有 $phi (u) >= alpha$。则在水平
$ c = op("inf")_gamma op("sup")_(t in [0, 1]) phi (gamma (t)) >= alpha $
处存在 Palais–Smale 序列，其中 $gamma$ 遍历连接 $0$ 与 $e$ 的连续路径；若 $phi$ 在水平 $c$ 满足 Palais–Smale 条件，则存在临界点 $u$ 使 $phi (u) = c$。
]
#proof[单位分解帐篷伪梯度给出沿路径的最速下降形变，Ekeland 原理把它变成定量近似临界点；Palais–Smale 条件再补出收敛子列。]

同一机制给出多种变体：Cerami 序列形式，Nehari 流形上的极小极大原理，有限维鞍点定理，借助 Brouwer 度的环绕定理，以及基于属的对称山路定理、喷泉定理与有限属重数定理；Ricceri 三临界点定理由不连通下水平集得到三个临界点；Szulkin 非光滑理论对 $cal(F) = phi + psi$ 以斜率 $op("inf")_(xi in partial psi (u)) norm(phi' (u) + xi)$ 刻画临界点与 Palais–Smale 序列。

#theorem[对称临界性原理][
设 $E$ 为实 Hilbert 空间，$(rho_i)_(i in I)$ 是一族线性等距同构，$E^rho = lr(\{ x | rho_i x = x " 对所有 " i \})$ 为不动点子空间，$I in C^1 (E, bb(R))$ 在每个 $rho_i$ 下不变。则对 $x in E^rho$，$I$ 在 $x$ 处的导数在 $E$ 上为零，当且仅当其限制在 $E^rho$ 上的导数在 $x$ 处为零。
]
#proof[在不动点处，导数的 Riesz 表示元是 $rho_i$-不变的，因而落在闭子空间 $E^rho$ 中；限制导数与全空间导数的算子范数相等，故二者同时为零。]

取 $W^(1,2) (bb(R)^d)$ 上全体线性等距同构的不动点子空间即得径向 Sobolev 子空间，径向不变泛函的临界点因此可在径向函数中寻找。
