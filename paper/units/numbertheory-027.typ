== Hecke L 函数的解析理论：theta 核、函数方程与零点

设 $K$ 为数域，$cal(O)_K$ 为其整数环，$D$ 为不同理想，$frak(m)$ 为模，$chi$ 为模 $frak(m)$ 的本原射线类特征，$frak(f)$ 为其导子的有限部分。特征 $chi$ 限制到商环 $cal(O)_K mod frak(f)$ 的单位群上给出乘法特征 $chi_f$：对每个真因子 $frak(f)' subset.eq frak(f)$，存在模 $frak(f)'$ 同余于 $1$ 的单位 $u$ 使 $chi_f(u) != 1$。此外 $chi_f(-1) = (-1)^(op("card")(frak(m)_infinity))$，即本原射线类特征在其导子的每个实位上都是奇的。

#definition[射线类 Gauss 和][
设 $y in frak(f)^(-1) D^(-1)$。加法特征 $x mapsto exp(2 pi i op("Tr")_(K slash bb(Q))(x y))$ 定义在 $cal(O)_K mod frak(f)$ 上；它是本原的，当且仅当 $(y) frak(f) D$ 是与 $frak(f)$ 互素的整理想，而这样的 $y$ 总存在。射线类 Gauss 和定义为
$ tau(chi, y) = sum_(x in (cal(O)_K mod frak(f))^times) chi_f(x) exp(2 pi i op("Tr")_(K slash bb(Q))(x y)) . $
]

#lemma[Gauss 和的乘法性质][
若 $y$ 对应的加法特征不是本原的，则 $tau(chi, y) = 0$。对任意 $b in cal(O)_K$，无论它是否与 $frak(f)$ 互素，都有 $tau(chi, b y) = chi_f(b)^(-1) tau(chi, y)$，并且共轭满足 $overline(tau(chi, y)) = (-1)^(op("card")(frak(m)_infinity)) tau(chi^(-1), y)$。于是对本原的 $y_0$ 有
$ norm(tau(chi, y_0))^2 = N(frak(f)), quad tau(chi, y_0) != 0, $
且对任意 $b in cal(O)_K$ 有有限傅里叶反演
$ chi_f(b mod frak(f)) = N(frak(f))^(-1) tau(chi, y_0) tau(chi^(-1), -b y_0). $
]

Gauss 和控制着 Hecke theta 级数的 Poisson 变换。给定无穷型 $(p, m, v)$，即各实位的奇偶性、各复位的角频率与实参数，无穷权 $W(y) = product_w y_w^((d_w) slash 2 - i mu_w v_w slash 2)$ 与调和多项式一起构成 Gauss 核。对与 $frak(f)$ 互素的整理想 $frak(a)$，相应的带权 theta 级数 $Theta_chi(frak(a), y)$ 绝对收敛，其径向伸缩常数为 $c_frak(a) = 4^(r_2) slash (abs(d_K) N(frak(f)) N(frak(a))^2)$，常数项当且仅当 $chi$ 的导子平凡时为 $1$。Hecke 的 Poisson 变换律把它与对偶格上的 Gauss 型有限和联系起来。按单位基本域求和得到的 Hecke 核 $K_chi(u)$ 在 $(0, infinity)$ 上连续，在无穷远处呈 广义指数衰减，并在 $u mapsto 1 slash u$ 下按典范根数 $W(chi)$ 变换。

#theorem[Hecke–Tate 解析延拓与函数方程][
设 $chi$ 为数域 $K$ 的本原射线类特征。完备 $L$ 函数
$ Lambda(s, chi) = (abs(d_K) N(frak(f)))^(s slash 2) Gamma_chi(s) L(s, chi) $
在半平面 $op("Re") s > 1$ 上等于 $chi$ 的 狄利克雷级数，并可亚纯延拓到整个复平面：当 $chi$ 非平凡时它全纯，当 $chi = 1$ 时仅在 $s = 0$ 与 $s = 1$ 处有单极点。它满足函数方程
$ Lambda(s, chi) = W(chi) Lambda(1 - s, chi^(-1)), quad norm(W(chi)) = 1, $
并且是阶不超过 $1$ 的亚纯函数。特别地，任意非平凡射线类特征的 $L$ 函数是整函数，Dedekind zeta 函数延拓到 $bb(C) without {1}$。
]

#proof[在 $op("Re") s > 1$ 上把 Hecke 核的 Mellin 变换按单位基本域展开为理想格上的求和，单位作用被无穷权吸收，各无穷位上的积分给出 $Gamma_chi(s)$。核在 $u mapsto 1 slash u$ 下的变换律给出函数方程，Gamma 因子的竖直方向界与 Poisson 求和给出的 Gauss 和估计保证所得函数具有有限阶。]

#corollary[Hadamard 分解与光滑显式公式][
阶不超过 $1$ 的非零整函数 $f$ 可写成 $f(z) = z^m exp(A + B z) product_(rho) E_1(z slash rho)$，其中 $m$ 为零点的阶，$E_1$ 为一阶 Weierstrass 因子；在两个非零点 $s_1$ 与 $s_2$ 处相减，对数导数之差化为关于全部零点的绝对收敛级数。应用于完备 $L$ 函数，有 $op("Re") B = - sum_(rho) m(rho) op("Re")(rho^(-1))$。再结合可容许轮廓权的双边 Laplace 变换的竖线反演与单极点处的竖直轮廓平移，即得任意射线类 Hecke $L$ 函数的光滑显式公式。
]

#theorem[无零点区域与例外零点的排斥][
对任意数域 $K$ 与模 $frak(m)$，存在经典的 Weiss 无零点区域，其中至多有一个实特征 $chi_1$ 的简单实零点 $beta_1 in (0, 1)$。若这样的 $beta_1$ 存在，则模 $frak(m)$ 的任意特征的其他零点都被推离直线 $op("Re") s = 1$，排斥量由 $min(1, (1 - beta_1) log M)$ 控制，其中 $M$ 为解析导子；同时成立与对数因子无关的零密度估计。
]

#proof[把对数导数的高阶导数展开与局部零点计数、Turán 幂和估计、Selberg 二进筛以及二次扩张上的约化结合起来，并对范数较小的素理想幂与较大的素数分别估计。]

与零密度估计合并，上述结论给出 Hecke–Tate 解析零点定理、显式公式与素理想定理。设 $L slash F$ 为数域的有限伽罗瓦扩张；由 Heilbronn 虚特征的配对恒等式，若 $zeta_L$ 在 $(0, 1)$ 内有单实零点，则存在次数至多为 $2$ 的中间域承载该零点，而一般地有 Aramata–Brauer 定理 $op("ord")_(beta_1) zeta_E <= op("ord")_(beta_1) zeta_L$。有效常数依赖于判别式塔界、二次数域的理想范数倒数和的估计以及 Gamma 函数的竖直方向界。
