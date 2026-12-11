== 球面 Fourier 变换、圆周求和与试验函数空间

设 $E$ 为 $d$ 维实内积空间，$S^(d-1)$ 为单位球面，$sigma_d$ 为其上的归一化均匀概率测度。球面测度的 Fourier 变换定义为
$ hat(sigma)_d (xi) = integral_(S^(d-1)) e^(-2 pi i lr(chevron.l xi, y chevron.r)) dif sigma_d (y) . $
它正交不变，因而只依赖于 $norm(xi)$；同时它关于 $xi$ 偶、实值且光滑，其 $k$ 阶导数有一致界 $(2 pi)^k$。把球面积分写成余弦积分并用球坐标计算，可得精确的 Bessel 表示。

#theorem[球面 Fourier 变换的 Bessel 表示][设 $d >= 2$，则对 $xi != 0$，
$ hat(sigma)_d (xi) = Gamma(d/2) (pi norm(xi))^(-(d-2)/2) J_((d-2)/2)(2 pi norm(xi)) . $
特别地，$hat(sigma)_2 (xi) = J_0 (2 pi norm(xi))$，而 $hat(sigma)_3 (xi) = frac(sin(2 pi norm(xi)), 2 pi norm(xi))$。存在常数 $C > 0$，使
$ norm(hat(sigma)_d (xi)) <= C (1 + norm(xi))^(-(d-1)/2) $
对一切 $xi$ 成立。]

#proof[径向性把积分化为一维的振荡积分，取球坐标后恰为半整数阶 Bessel 函数的积分表示；衰减率由 Bessel 函数的渐近估计给出。维数 $2$ 与 $3$ 的特例直接化简，其中三维公式在 $norm(xi) = 1/2$ 处取零，说明该变换变号且非常数。]

设 $T > 0$，圆周上赋 Haar 测度，$e_k (x) = e^(2 pi i k x/T)$，$hat(f)(k)$ 为 $f$ 的 Fourier 系数。对称部分和、Cesàro–Fejér 平均与 Abel–Poisson 平均分别为
$ S_N f = sum_(k=-N)^N hat(f)(k) e_k , quad sigma_N f = frac(1, N) sum_(m=0)^(N-1) S_m f , quad P_r f = sum_(k in bb(Z)) r^abs(k) hat(f)(k) e_k . $
相应的 Dirichlet 核、Fejér 核与 Poisson 核为 $D_N = sum_(abs(k) <= N) e_k$、$K_N = sum_(abs(k) < N) (1 - abs(k)/N) e_k$ 与 $P_r^T = sum_(k in bb(Z)) r^abs(k) e_k$。三者都是偶的连续函数，各有闭式的三角或有理表达式；$K_N$ 与 $P_r^T$ 非负，且 Haar 质量均为 $1$。

#theorem[Fejér 平均与 Abel–Poisson 平均的收敛][设 $E$ 为复 Banach 空间。对连续函数 $f$，$sigma_N f$ 与 $P_r f$ 都连续，且上确界范数不超过 $norm(f)$；当 $N -> infinity$ 时 $sigma_N f$ 一致收敛于 $f$，当 $r -> 1^-$ 时 $P_r f$ 一致收敛于 $f$。对 $1 <= p < infinity$，$L^p$ 范数下的压缩性与相应的收敛同样成立。]

#proof[三种平均分别等于与 $D_N$、$K_N$、$P_r^T$ 的卷积。核的非负性与单位质量给出压缩性，而 $K_N$ 与 $P_r^T$ 的质量向原点集中，故对连续函数给出一致逼近；$L^p$ 情形再由连续函数或三角多项式的稠密性得到。]

逐点收敛需要对函数作正则性假设。

#theorem[Dirichlet–Jordan 收敛定理][设 $f$ 为圆周上取值于复 Banach 空间的函数，其提升在 $[0, T]$ 上有界 Jordan 变差。则在每点 $x$ 处，对称部分和 $S_N f (x)$ 收敛于左右极限的算术平均；若 $f$ 在 $x$ 处连续，则收敛于 $f(x)$。若 $f$ 处处连续且有界变差，则 $S_N f$ 一致收敛于 $f$。]

#proof[用 Dirichlet 核的闭式把部分和写成卷积，再以第二中值定理控制正弦积分 $abs(integral_a^b frac(sin(omega t), t) dif t) <= 4$，并对有界变差函数作分部求和。一致情形是 Hardy 一致 Tauberian 定理的推论：由 Fejér 平均的一致收敛，加上系数条件 $norm(hat(f)(n)) <= C/abs(n)$，即可推出部分和的一致收敛，而有界变差保证这一系数条件。]

正交级数的收敛性则呈现出相反的一面。

#theorem[正交系的几乎处处发散][存在 $L^2(0, 1)$ 中的标准正交序列 $(psi_k)_(k >= 1)$、平方可和的 $(alpha_k)$ 以及单位向量 $w$，使 $lr(chevron.l w, psi_k chevron.r) = alpha_k$，而部分和 $sum_(k=1)^N alpha_k psi_k$ 在 $(0, 1]$ 上几乎处处无界。因此对每个非零的 $f in L^2(0, 1)$，存在标准正交系 $(phi_k)$，使 $f$ 关于它的 Fourier 部分和几乎处处无界。]

#proof[出发点是反对称的离散 Hilbert 矩阵 $H_(j l) = 1/(j-l)$（$j != l$），它满足双线性不等式 $abs(sum_(j, l) H_(j l) x_j y_l) <= pi norm(x)_2 norm(y)_2$；Halmos 正交膨胀保证范数不超过 $1/2$ 的反对称实矩阵总可作为某个 $2m$ 阶正交矩阵的左上 $m$ 阶块。把膨胀矩阵的各行逐段实现为 $L^2(0, 1)$ 中的阶梯函数，并选取二进区间上的振幅，即得几乎处处无界的部分和；把这一构造嵌入以 $f/norm(f)$ 为首元的标准正交系，便得到一般情形。]

反过来，Menshov–Rademacher 定理给出收敛的充分条件：若 $(phi_n)$ 是有限测度空间上 $L^2$ 中的标准正交序列，且 $sum_n c_n^2 (log n)^2 < infinity$，则正交级数 $sum_n c_n phi_n$ 几乎处处收敛。非周期情形也有对应的逼近理论。对 $g : bb(R) -> E$ 令
$ norm(g)_(S^1) = sup_(x in bb(R)) integral_x^(x+1) norm(g(t)) dif t , $
局部可积且可按此范数由有限三角多项式逼近的函数称为 Stepanoff 概周期函数；其 Bohr–Fourier 系数由双侧遍历平均的极限定义，频谱至多可数。

#theorem[Bochner–Fejér 逼近定理][每个 Stepanoff 概周期函数在 Stepanoff $S^1$ 范数下可由有限三角多项式逼近到任意精度。]

#proof[取由多维 Bochner–Fejér 核给出的遍历平均，其为有限三角多项式；核的正定性与质量集中保证这些平均在 $S^1$ 范数下收敛于原函数。]

最后考虑欧氏空间上的试验函数。设 $cal(S)(E; H)$ 为取值于复赋范空间 $H$ 的 Schwartz 函数空间。

#theorem[紧 Fourier 支集试验函数的稠密性][Fourier 变换具有紧支集的 Schwartz 函数构成 $cal(S)(E; H)$ 的稠密子空间；对 $1 <= p < infinity$，其 $L^p$ 类在 $L^p(E; H)$ 中稠密。若 $H$ 可分，则存在由这类函数组成的可数 $L^2$-稠密序列。进一步，以这类函数为空间截面、有限个开区间特征函数为时间截面的张量和，在混合范数空间 $L^(q, p)(E times (0, T); H)$ 中稠密。]

#proof[取非负偶的、Fourier 变换紧支集的磨光子，用 $L^1$ 归一化的伸缩 $chi_epsilon (x) = abs(epsilon^d)^(-1) chi(epsilon^(-1) x)$ 作逼近；Schwartz 空间中的稠密性由频率截断得到，$L^p$ 与混合范数的结论再由简单函数的逼近推出。]

逐片定义的 Bochner–Fourier 变换可以取到联合可测的代表，$L^1 + L^2$ 中的函数也有良好定义的逆变换；有限区间上的 Hardy 不等式
$ integral_0^(T') frac(1, t^2) lr(( integral_0^t h(s) dif s ))^2 dif t <= 4 integral_0^(T') h(t)^2 dif t $
以及 $L^1$ Volterra 方程的唯一性与常数变易公式，是把这些逼近用于演化方程的基础。
