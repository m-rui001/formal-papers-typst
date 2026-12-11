== 傅里叶不确定性原理与环面上的 Delsarte 极值问题

设 $E$ 为 $d$ 维实内积空间，赋以 Borel 测度，记 $cal(S)(E, bb(C))$ 为其上的复值 Schwartz 函数空间，$hat(f)$ 为 $f$ 的傅里叶变换。对单位向量 $e$ 与中心 $x_0, xi_0 in E$，沿 $e$ 的空间与频率二阶矩分别由 $chevron.l x - x_0, e chevron.r^2$ 与 $chevron.l xi - xi_0, e chevron.r^2$ 的积分给出。

#theorem[Heisenberg–Pauli–Weyl 不等式][对任意单位向量 $e in E$、任意 $x_0, xi_0 in E$ 与任意 $f in cal(S)(E, bb(C))$，
$ (integral_E chevron.l x - x_0, e chevron.r^2 norm(f(x))^2 dif x)(integral_E chevron.l xi - xi_0, e chevron.r^2 norm(hat(f)(xi))^2 dif xi) >= frac(1, 16 pi^2) (integral_E norm(f(x))^2 dif x)^2 $
各向同性形式以 $norm(x - x_0)^2$、$norm(xi - xi_0)^2$ 代替上述两个因子，右端为 $frac(d^2, 16 pi^2) (integral_E norm(f(x))^2 dif x)^2$。]

#proof[沿 $e$ 作分部积分并用 Cauchy–Schwarz 不等式，再利用方向导数的傅里叶变换等于 $2 pi i chevron.l xi, e chevron.r hat(f)(xi)$；各向同性形式对一组标准正交基求和即得。]

中心化高斯函数 $g_a(x) = e^(-a norm(x)^2)$（$a > 0$）使方向形式与各向同性形式同时取等。它的傅里叶变换为 $(pi / a)^(d / 2) e^(-(pi^2 / a) norm(xi)^2)$，$L^2$ 质量为 $(pi / (2a))^(d / 2)$，沿 $e$ 的空间与频率二阶矩分别为 $frac(1, 4a)(pi / (2a))^(d / 2)$ 与 $frac(a, 4 pi^2)(pi / (2a))^(d / 2)$，各向同性二阶矩分别为它们的 $d$ 倍。结论可从 Schwartz 空间延拓到平方可积函数：若 $f$ 与方向导数 $partial_e f$ 均平方可积，则
$ integral_E norm(partial_e f(x))^2 dif x = (2 pi)^2 integral_E chevron.l xi, e chevron.r^2 norm(hat(f)(xi))^2 dif xi $
对 $L^1 inter L^2$ 中的逐点傅里叶积分同样成立；二阶矩为无穷时，不等式在扩充实数中无条件成立。

#theorem[Hardy 不确定性原理][设 $a, b > 0$，$f : E -> bb(C)$ 几乎处处强可测，且几乎处处满足 $norm(f(x)) <= C_1 e^(-a norm(x)^2)$ 与 $norm(hat(f)(xi)) <= C_2 e^(-b norm(xi)^2)$。若 $a b > pi^2$，则 $f = 0$ 几乎处处；若 $a b = pi^2$，则 $f$ 是高斯函数的常数倍；而当 $a b < pi^2$ 时存在非零的连续函数同时满足这两个界。]

#proof[在高斯衰减下 $hat(f)$ 连续，故频率侧的几乎处处界自动成为逐点界；一维情形对复 Fourier–Laplace 变换用水平线 $lr({ z in bb(C) | "Im" z = c })$ 上的移位 Plancherel 恒等式，高维情形由一维结论与张量结构得到。]

一维结论在未归一化的变换 $F(z) = integral e^(i z x) f(x) dif x$ 下临界条件写作 $alpha beta = 1 / 4$。同一方法还给出 Pólya 判据：若 $f$ 连续、偶且可积，在 $(0, infinity)$ 上二阶连续可微并满足 $f' < 0$、$f'' > 0$ 与 $f'(x) -> 0$，则 $hat(f)$ 处处非负。

#theorem[Beckner 对数不确定性原理][对 $d = 1, 2$ 与任意 $f in cal(S)(bb(R)^d, bb(C))$，
$ lr(( "Re" psi(frac(d, 4)) - log pi )) integral norm(f(x))^2 dif x <= integral log norm(x) norm(f(x))^2 dif x + integral log norm(xi) norm(hat(f)(xi))^2 dif xi $
其中 $psi$ 为 digamma 函数；$psi(1 / 4) = -3 log 2 - pi / 2 - gamma$，$psi(1 / 2) = -2 log 2 - gamma$。]

#proof[将 $f$ 按奇偶性（一维）或按角向 Fourier 模（二维）分解，作对数坐标提升，再对每个分量应用一维 Mellin–Plancherel 恒等式与 $psi$ 的实部在右半平面上的单调性。]

二维自对偶高斯 $g(x) = e^(-pi norm(x)^2)$ 的对数矩之和等于 $(-gamma - log(2 pi)) integral norm(g(x))^2 dif x$，严格小于以 $psi(1) - log pi$ 代替 $psi(1 / 2) - log pi$ 所得的界。

与支集有关的结论有如下几种。若 $f in L^1 inter L^2$ 非零，在可测集 $A$ 外几乎处处为零而 $hat(f)$ 在可测集 $B$ 外几乎处处为零，则在 $A, B$ 测度有限时 $op("vol")(A) op("vol")(B) >= 1$；这是 Matolcsi–Szűcs 不等式的有限测度形式，其证明用到 $2N > d$ 时的乘性欧氏 Bernstein 积分准则及其 $L^p$ 范数形式。若 $f in L^1$ 有紧支集而 $hat(f)$ 在某个非空开集上为零，则 $f = 0$ 几乎处处；特别地，$f$ 与 $hat(f)$ 不能同时有紧支集。

离散情形取基数 $M >= 2$ 与数字字母表 $cal(A) subset lr({0, dots, M - 1})$。第 $k$ 层离散 Cantor 集 $C_k$ 由 $lr({0, dots, M^k - 1})$ 中 $M$ 进制展开的各位数字均属于 $cal(A)$ 的整数组成，其基数为 $|cal(A)|^k$，相应的 Cantor 维数为 $delta = log |cal(A)| / log M$。以 $P_k$ 记 $C_k$ 上的对角投影、$F_(M^k)$ 记 $M^k$ 阶酉离散傅里叶变换，并令 $r_k = norm(P_k F_(M^k) P_k)$。

#theorem[Dyatlov–Jin 离散 Cantor 分形不确定性原理][设 $M >= 3$ 且 $1 < |cal(A)| < M$。则存在 $beta > max lr({0, frac(1, 2) - delta})$ 与 $C > 0$，使对一切 $k$ 有 $r_k <= C (M^k)^(-beta)$。]

#proof[体积界 $r_k <= (M^k)^(-(1 / 2 - delta))$ 由 Hilbert–Schmidt 估计给出，而 $M >= 3$ 时在 $k = 2$ 处已有严格改进；结合 $r_(k_1 + k_2) <= r_(k_1) r_(k_2)$ 与 $r_k <= r_1^k$ 的迭代估计得到结论。]

上述限制 DFT 范数控制量子化开面包师映射 $B_(M L, chi) = F_(M L)^(-1) D$ 的谱，其中 $chi$ 为支集含于 $(0, 1)$ 的光滑截断函数，$D$ 为按字母表取块的分块对角矩阵。其核由迭代离散分部求和得到超多项式衰减，并局域化到顶层 Cantor 集的 $Delta$ 邻域；沿 $M$ 的幂次的极限谱半径因而严格小于 $1$，给出正的谱隙指数。

最后设 $bb(T) = (bb(R) / bb(Z))^iota$ 为紧加法环面。称连续函数在 $bb(T)$ 上 Fourier 正定，若它的全部 Fourier 系数都是非负实数；称有限 Borel 测度 Fourier 正定，若它的 Fourier–Stieltjes 系数都是非负实数。

#definition[Delsarte 常数][对 $bb(T)$ 的子集 $Omega$，原始容许集由在 $Omega$ 外非正、$phi(0) = 1$ 的连续 Fourier 正定函数 $phi$ 组成，其积分的上确界记为 $d(Omega)$；对偶容许集由满足 $nu(Omega without {0}) = 0$ 与 $nu({0}) = 1$ 的有限 Fourier 正定测度 $nu$ 组成，其总质量的上确界记为 $d^*(Omega)$。]

#theorem[Delsarte 强对偶][若 $Omega$ 是 $0$ 的开对称邻域，则 $d(Omega) d^*(Omega) = 1$。]

#proof[弱对偶 $d(Omega) d^*(Omega) <= 1$ 是 Fourier 正定函数与 Fourier 正定测度配对非负性的直接推论；反向不等式需要分离偶函数情形中的点 $-psi_0$，并对容许对象作逼近论证。]

连续的 Fourier 正定函数自动为偶函数，其 Fourier 级数绝对收敛并逐点反演，且满足 $integral phi <= phi(0)$。例如一维环面上开半圆弧 $lr({ x | "dist"(x, 0) < 1 / 2 })$ 的原始常数为 $1 / 2$，开四分之一弧的对偶常数为 $4$；开性不可省去，在 $Omega = {0}$ 时原始容许集为空而对偶质量无界，强对偶失效。
