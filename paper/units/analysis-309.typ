== 完全电极模型、多中心库仑本征函数与一维对角双曲系统

设 $Omega subset bb(R) times E$ 为有界连通的 Lipschitz 区域，其中 $E$ 为有限维欧氏空间。边界上给定有限族电极 $cal(E)_i subset partial Omega$，其表面测度均为正，接触阻抗 $z_i > 0$，电导率 $sigma$ 在 $Omega$ 上可测、有界且有正下界。记接地电势空间 $V_0 = lr(\{ U in bb(R)^iota | sum_i U_i = 0 \})$，并在 $H^1(Omega) times V_0$ 上赋乘积 Hilbert 结构。

#definition[完全电极模型的弱形式][
定义对称双线性型
$ B((u,U),(v,W)) = integral_Omega sigma lr(chevron.l nabla u, nabla v chevron.r) dif x + sum_i frac(1, z_i) integral_(cal(E)_i) (u - U_i)(v - W_i) dif S , $
其中边界积分取迹。给定注入电流模式 $I in V_0$，称 $(u,U)$ 为该模型的弱解，若对一切 $(v,W) in H^1(Omega) times V_0$ 有 $B((u,U),(v,W)) = lr(chevron.l I, W chevron.r)$。
]

#theorem[适定性与阻抗性质][
在上述条件下，$B$ 强制且连续，因而对每个 $I$ 存在唯一弱解，并满足先验估计 $norm((u,U)) <= C norm(I)$。定义阻抗配对 $Lambda_sigma(I_1, I_2) = lr(chevron.l I_1, U_sigma(I_2) chevron.r)$，则它关于两个变元对称，$Lambda_sigma(I,I) >= 0$，且当 $I != 0$ 时严格为正。
]

#proof[
强制性由迹不等式、区域的连通性与电极的正测度得到，再由 Lax–Milgram 定理给出存在唯一性；双线性型的对称性即为互易性。功率分解把 $Lambda_sigma(I,I)$ 写成内部 Dirichlet 积分与边界接触阻抗之和，两项均非负，严格正性则由电极迹可分离的检验函数保证。若电极全为空集，则强制性失效；球冠电极则给出假设非空的实例。
]

设 $sigma$ 与 $sigma_0$ 为两组容许电导率，$u_1, u_2$ 为相应于 $sigma_0$ 的两个弱解的电势分量。Calderón–Geselowitz 恒等式断言，阻抗配对之差等于 $integral_Omega (sigma - sigma_0) lr(chevron.l nabla u_1, nabla u_2 chevron.r) dif x$ 的相反数。由此得到沿有界可测扰动 $eta$ 的方向导数公式 $t |-> Lambda_(sigma_0 + t eta)(I_1, I_2)$ 在 $t = 0$ 处可微，其导数为 $- integral_Omega eta lr(chevron.l nabla u_1, nabla u_2 chevron.r) dif x$，以及解关于 $L^infinity$ 扰动的一致 Lipschitz 稳定性。记 $u$ 为相应于 $sigma_0$、电流模式 $I$ 的电势分量。对功率配对，Harrach–Seo 型上下界给出 $integral_Omega (sigma_0 - sigma) norm(nabla u)^2 <= Lambda_sigma(I,I) - Lambda_(sigma_0)(I,I) <= - integral_Omega frac(sigma_0, sigma)(sigma - sigma_0) norm(nabla u)^2$；特别地，$sigma_0 <= sigma$ 几乎处处成立时边界耗散功率不增。

再看多中心库仑薛定谔算子。设构型空间 $cal(C)_N = (bb(R)^3)^N$，$x = (x_1, dots, x_N)$，势
$ V(x) = - sum_l sum_j frac(Z_l, norm(x_j - R_l)) + sum_(j < k) frac(1, norm(x_j - x_k)) . $
称平方可积函数 $psi$ 为能量 $E$ 的弱本征函数，若对一切紧支光滑检验函数 $phi$ 有 $integral psi (-Delta phi) + integral V psi phi = E integral psi phi$。这一性质在粒子置换与复共轭下不变。

#theorem[库仑–Hardy 不等式][
对任意 $u in W^(1,2)(bb(R)^3)$ 与任意极点 $a in bb(R)^3$，有
$ integral_(bb(R)^3) frac(abs(u(x))^2, norm(x - a)^2) dif x <= 4 integral_(bb(R)^3) norm(nabla u(x))^2 dif x . $
经逐粒子分裂，此不等式提升到 $cal(C)_N$：存在只依赖 $N$ 与核电荷的常数 $C_H$，使 $V u$ 平方可积且 $integral V^2 u^2 <= C_H integral norm(nabla u)^2$。特别地，对任意 $epsilon > 0$ 有 $integral abs(V) u^2 <= epsilon integral norm(nabla u)^2 + frac(C_H, 4 epsilon) integral u^2$。
]

#proof[
三维情形先在紧支光滑函数上由球坐标与分部积分证明，再由稠密性延拓；多体情形对每个粒子坐标应用平移后的三维不等式，并以柯西不等式控制交叉项。由此可得实部与虚部的分解、$W^(1,2)$ 与 $W^(2,2)$ 两种变分刻画，以及穿越全部库仑奇点的 Caccioppoli 梯度估计。
]

研究奇异性的解析工具是 Yukawa 预解核 $G_lambda = (-Delta + lambda^2)^(-1)$，其定义为 $G_lambda(z) = integral_0^infinity e^(-lambda^2 t) K_t(z) dif t$，$K_t$ 为热核。

#lemma[三维 Yukawa 核][
对 $lambda > 0$ 与 $u != 0$，有 $G_lambda(u) = frac(e^(-lambda norm(u)), 4 pi norm(u))$，且 $nabla G_lambda(u) = - frac((1 + lambda norm(u)) e^(-lambda norm(u)), 4 pi norm(u)^3) u$。它在原点处不可微。
]

在角频率约定下，其 Fourier 变换为 $hat(G)_lambda(omega) = frac(1, norm(omega)^2 + lambda^2)$，故卷积对应乘子；与库仑核的卷积有精确公式 $integral_(bb(R)^3) G_lambda(u - v) frac(1, norm(v)) dif v = frac(1, lambda) h(lambda norm(u))$，其中 $h(s) = integral_0^1 e^(-theta s) dif theta$。

在单位立方体上，余弦模 $e_k(x) = product_(i=1)^d cos(pi k_i x_i)$ 给出 Neumann 边值问题的弱演算：对 $u in H^1((0,1)^d)$ 成立逐坐标的弱分部积分与 Green 恒等式，以及余弦系数的 Bessel 梯度不等式。由此可知，在每个维数 $d$ 下嵌入 $H^1((0,1)^d) arrow.r.hook L^2((0,1)^d)$ 是紧算子，且值域稠密。

最后考虑一维对角拟线性双曲系统 $partial_t u_i + lambda_i(t,x,u) partial_x u_i = g_i(t,x,u)$，$i = 1, dots, n$，状态取值于开集 $U subset.eq bb(R)^n$。

#definition[紧致包围的经典解][
称 $u$ 为板 $[t_0,t_1] times bb(R)$ 上的经典解，若 $u$ 在其上连续可微、满足方程与初值 $u(t_0,x) = u_0(x)$，且函数及其导数一致有界；若存在紧集 $K subset.eq U$ 使 $u(t,x) in K$ 恒成立，则称解被 $K$ 紧致包围。
]

#theorem[局部存在性、唯一性与爆破择一][
设系数 $lambda, g$ 在 $[t_0, infinity) times bb(R) times U$ 上局部一致连续可微并满足定量界，初值 $u_0$ 连续可微、值域含于某紧集 $K_0 subset.eq U$ 且空间导数有界。则存在显式的 Courant–Lax 正时间步长 $delta$，使系统在 $[t_0, t_0 + delta]$ 上有紧致包围的经典解；这样的解可沿时间延拓，并在公共时间区间上唯一。若最大寿命有限，则解不能同时停留在某紧集 $K subset.eq U$ 内并保持空间导数一致有界。
]

#proof[
在 $K_0$ 的闭 $ell^infinity$ 增厚上取系数的局部一致界，沿特征线写出 Duhamel 表示，并对空间导数作积分因子估计，用压缩映射原理在 Courant–Lax 步长内得到解。唯一性来自特征线上的 Volterra 估计：若特征速度被 $M$ 控制，则向后特征线留在梯形依赖域 $lr(\{ (t,x) | abs(x) <= R + M (t_1 - t) \})$ 内，在其上迭代可得阶乘型界。延拓只需把已得解作为新初值重新应用存在性。
]

阻尼输运方程 $partial_t u + c_0 partial_x u = - mu u$ 取初值 $sin x$ 时最大寿命为无穷；而 $partial_t u = u^2$ 取初值 $1$ 时最大寿命恰为 $1$，说明爆破择一不可改进，梯形依赖域的底半径同样是尖锐的。
