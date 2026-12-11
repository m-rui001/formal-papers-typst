== 随机矩阵普适性：累积量展开、行列式相关与 Dyson 核

设 $mu$ 为概率测度，实值可观测量 $X$ 的 $r$ 阶矩记为 $m_r = integral X^r dif mu$。当 $X$ 不是高斯变量时，高斯分布的分部积分恒等式必须加上由古典累积量加权的高阶导数修正项。

#definition[古典累积量][前四个古典累积量为
  $ kappa_1 = m_1, quad kappa_2 = m_2 - m_1^2, quad kappa_3 = m_3 - 3 m_2 m_1 + 2 m_1^3, $
  $ kappa_4 = m_4 - 4 m_3 m_1 - 3 m_2^2 + 12 m_2 m_1^2 - 6 m_1^4. $
  若 $kappa_4 <= 0$，称 $X$ 为次峰度的。]

它们与中心矩相容：$kappa_2 = integral (X - m_1)^2 dif mu$，$kappa_4 = integral (X - m_1)^4 dif mu - 3 (integral (X - m_1)^2 dif mu)^2$。前两个累积量在仿射变换下分别按一次与二次齐次变化，并在独立可加时分别可加。高斯测度下坐标变量的四阶累积量为零，Rademacher 测度下为 $-2$，方差为 $1$ 的对称三点测度 $frac(1,8) delta_(-2) + frac(3,4) delta_0 + frac(1,8) delta_2$ 下为 $1$。

#theorem[累积量分部积分展开][设 $X$ 是有限测度空间上中心化的可观测量，$abs(X)^3 in L^1(mu)$，$f in C^2(bb(R))$ 且 $abs(f'') <= M_2$。则
  $ abs( integral X f(X) dif mu - kappa_2(X) f'(0) ) <= frac(M_2, 2) integral abs(X)^3 dif mu. $
  在概率空间上可把 $f'(0)$ 换成 $integral f'(X) dif mu$；若 $f$ 三次连续可微且三阶导数绝对值不超过 $M_3$，则再添入 $frac(kappa_3, 2) f''(0)$ 一项，余项由 $M_3$ 与 $integral abs(X)^4 dif mu$ 控制。四阶展开及其期望平移形式类似。]

#proof[在原点处作带积分余项的 Taylor 展开，中心化使一阶项消失，二阶与三阶矩分别化为 $kappa_2$ 与 $kappa_3$，余项用导数上界与矩的绝对值估计。]

现在转向行列式点过程。给定 $L^2(bb(R))$ 中的标准正交族 $phi_1, dots, phi_N$，其 Gram 核为 $K(x,y) = sum_(j=1)^N phi_j(x) phi_j(y)$，$N$ 粒子联合密度为 $rho_N(x) = frac(1, N!) (op("det") (phi_j(x_i))_(i,j=1)^N)^2$。Gram 矩阵半正定，其行列式非负并满足 Hadamard 上界；当 $r > N$ 时 $r$ 阶 Gram 行列式为零。仿射重标 $phi_j(u) |-> phi_j(beta + alpha^(-1) u) / sqrt(alpha)$ 保持标准正交性，密度则按 $alpha^(-N)$ 的雅可比因子变换。

#theorem[Gaudin–Mehta–Andréief 相关恒等式][对任意标准正交族与有界可测函数 $g_1, dots, g_r$，
  $ integral sum_(iota) product_(a=1)^r g_a(x_(iota(a))) rho_N(x) dif x = integral product_(a=1)^r g_a(x_a) op("det")(K(x_a, x_b))_(a,b=1)^r dif x, $
  求和遍历所有保序嵌入 $iota : lr(\{1, dots, r\}) arrow.r.hook lr(\{1, dots, N\})$。]

证明只需把行列式平方展开成交换求和，再用标准正交性把双重求和收缩为 $r$ 阶 Gram 行列式。

Dyson 布朗运动的确定性骨架是对数气体哈密顿量 $cal(H)_(beta,gamma)(x) = frac(gamma,4) sum_p x_p^2 - frac(beta,4) sum_(p != q) log abs(x_p - x_q)$，其负梯度给出漂移 $b_(beta,gamma)(x)_p = -frac(gamma,2) x_p + frac(beta,2) sum_(q != p) (x_p - x_q)^(-1)$，定义在严格递增的 Weyl 室 $cal(W)_N$ 上。成对斥力的总和恒为零，故质心只受谐振子项作用；维里恒等式为 $sum_p x_p b_(beta,gamma)(x)_p = -frac(gamma,2) sum_p x_p^2 + frac(beta,4) N (N-1)$。当 $beta >= 0$ 时漂移耗散：
$ sum_p (x_p - y_p) (b_(beta,gamma)(x)_p - b_(beta,gamma)(y)_p) <= -frac(gamma,2) sum_p (x_p - y_p)^2, $
从而在 $gamma > 0$ 时，确定性 Dyson 流的任意两条轨道在 $L^2$ 距离下指数收缩。

软边一侧的核由 Airy 函数给出。Wronskian 恒等式 $W("Ai", "Bi") = pi^(-1)$ 说明 Airy 方程的两个标准解张成全部整解。Airy 核由这两个解及其导数的 Wronskian 商定义，可连续延拓到对角线，满足对称性、Christoffel–Darboux 型恒等式 $K_"Ai"(x,y) - K_"Ai"(x+L, y+L) = integral_0^L op("Ai")(x+t) op("Ai")(y+t) dif t$，并在 $x <= 0$ 上对角元严格为正。对形变矩阵 $A + sqrt(t) G$（$G$ 为 $N$ 阶 GUE），Brézin–Hikami 构造高斯基函数 $Phi_j(u) = (2 pi t / N)^(-1/2) exp(-N (u-a_j)^2 / (2t))$ 与 Lagrange 对偶多项式，两族双正交；相应核可写成矩形或阶梯形双围道积分，并在指数型规范变换下不变，由此得到最大特征值分布函数的精确 Fredholm 行列式展开。

#theorem[体区正弦核普适性][设 $(H_N)$ 为复 Hermite 渐近广义 Wigner 矩阵序列，具有一致的方差平坦性与次指数尾。则对任意 $E in (-2, 2)$、$k >= 1$ 与紧支撑连续函数 $O$，按 $N rho_"sc"(E) (lambda_i - E)$ 重标后的 $k$ 点经验相关和的期望收敛到
  $ integral O(x_1, dots, x_k) op("det")(K_"sin"(x_a, x_b))_(a,b=1)^k dif x, quad K_"sin"(x,y) = op("sinc")(pi (x-y)). $]

#proof[先用短时 $t_N = N^(-3/4)$ 的保方差插值 $H_u = alpha(u) H + u G$ 把原系综与高斯可除系综连接，再用 Green 函数比较把微观体区的 resolvent 逐点转移；可除系综的核由 Brézin–Hikami 渐近分析化为正弦核。]

一点与两点情形以及 $x |-> x + h$ 下的微观平移不变性都是特例。方差平坦性不可省：独立同分布的 $lr([ -sqrt(3), sqrt(3) ])$ 对角矩阵在 $E = 0$ 处给出不同的极限；而在开区间 $(-2, 2)$ 之外半圆密度为零，经验相关和发散。二阶矩阵的精确间隙分布分别给出 GOE 的 Rayleigh 律与 GUE 的三次能级排斥。软边的对应结论则把耦合 Ornstein–Uhlenbeck 流的 Moser 迭代与 $"TW"_2$ 边缘桥接起来，其输入是强局部律与边缘刚性。
