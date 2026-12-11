== 黎曼 ξ 函数与紧双曲曲面的 Selberg ζ 函数

#definition[黎曼 ξ 函数][
设 $zeta$ 为黎曼 ζ 函数。定义
$ xi(s) = frac(1, 2) s (s - 1) pi^(-s/2) Gamma(s/2) zeta(s) , quad Xi(tau) = xi(1/2 + i tau) . $
]

ξ 是整函数，满足函数方程 $xi(1-s) = xi(s)$，因而 Ξ 是偶函数。它还满足反射对称 $xi(overline(s)) = overline(xi(s))$，在实轴上取实值；Ξ 取实值则对应于 ξ 在临界线 $"Re"(s) = 1/2$ 上取实值。又 $xi(0) = 1/2$，且对称中心处 $xi(1/2) > 0$。在开临界带 $0 < "Re"(s) < 1$ 内，ξ 的零点恰为 ζ 的零点，而且 ξ 的全部零点都落在该带内。

ξ 沿竖直方向指数衰减：对任意竖直带 $a <= "Re"(s) <= b$ 和任意 $delta < pi/4$，存在 $C > 0$ 使
$ abs(xi(s)) <= C e^(-delta abs("Im"(s))) . $
于是 ξ 沿每条竖直线可积，乘以至多按 $e^(delta abs(t))$（$delta < pi/4$）增长或多项式增长的函数后仍可积；特别地，$x > 0$ 时 $s -> x^(-s) xi(s)$ 沿竖直线可积。由此可以移动竖直积分线：若函数在闭带 $a <= "Re"(z) <= b$ 上连续、在开带内全纯且沿两条边可积，则两条竖直线上的积分相等；若带内只有一个单极点，则两积分之差为 $2 pi i$ 乘以该点留数。取被积函数 $xi(z)/(z-w)$，得沿 $"Re"(s) = b$ 与 $"Re"(s) = a$ 的两条积分线之差等于 $xi(w)$，其中 $a < "Re"(w) < b$。特别地，ξ 自身的竖直积分与竖直线的选取无关。

Riemann 的 Φ 核由高斯级数给出：
$ Phi(x) = 2 sum_(n=0)^infinity (2 pi^2 (n+1)^4 x^4 - 3 pi (n+1)^2 x^2) e^(-pi (n+1)^2 x^2) , quad x > 0 . $
它在正半轴上严格为正，满足模变换 $Phi(1/x) = x Phi(x)$，并在两端高斯型衰减：对任意 $delta < pi$，$Phi(x)$ 在无穷远处被 $C e^(-delta x^2)$ 控制，在原点附近被 $C e^(-delta / x^2)$ 控制。因此其 Mellin 变换在全平面收敛，且
$ integral_0^infinity x^(s-1) Phi(x) dif x = xi(s) , quad s in bb(C) ; $
折叠后即 $xi(s) = integral_1^infinity (x^(s-1) + x^(-s)) Phi(x) dif x$，而 $integral_0^infinity Phi(x) dif x = 1/2$。反演给出竖直线上的 Bromwich 公式 $frac(1, 2 pi i) integral_((c)) x^(-s) xi(s) dif s = Phi(x)$，以及中心化函数的余弦表示
$ Xi(t) = 2 integral_0^infinity e^(u/2) Phi(e^u) op("cos")(t u) dif u . $

#theorem[临界线上的零点][
对任意实数 $T$，存在 $t > T$ 使 $Xi(t) = 0$；等价地，黎曼 ζ 函数在临界线上有无穷多个零点。
]
#proof[
由 Ξ 的余弦积分表示与反演公式出发，利用 Φ 的严格正性和高斯型衰减比较积分的两段；若 Ξ 在某处之后不再变号，则所得的核无法保持正性。
]

正临界线零点的纵坐标构成闭的局部有限集（$t = 0$ 不是零点），故可按严格递增次序排成 $tau_0 < tau_1 < tau_2 < dots$，且 $tau_n -> infinity$；这一枚举是完备的。Ξ 的实零点同时也是 Hardy 的 Z 函数的零点。

以下设 $Gamma$ 为 $"PSL"(2, bb(R))$ 的余紧无挠 Fuchs 子群。它在上半平面 $bb(H)$ 上作用自由，商 $Gamma without bb(H)$ 是亏格 $g >= 2$ 的紧双曲曲面，其 Euler 示性数为偶数，Gauss–Bonnet 公式给出余体积 $4 pi (g-1)$。双曲闭球的面积不超过 $6 e^R$，以 $i$ 为中心的 Dirichlet 域是紧的基本域，于是轨道计数有统一指数界 $lr(\{ gamma in Gamma | d(z, gamma w) <= R \})$ 的基数不超过 $C e^R$。因此对 $sigma > 1$，轨道和 $sum_gamma e^(-sigma d(z, gamma w))$ 收敛。每个非单位元共轭于一个具有正平移长度的伸缩元，并可唯一写成其本原根的正整数次幂；于是非单位共轭类与本原闭测地线及正整数之间有典范双射，且 $sum_P N(P)^(-sigma)$ 对 $sigma > 1$ 收敛。

#definition[双曲 Green 核][
对 $s > 1$，记 $G_s(rho)$ 为上半平面 $bb(H)$ 上只依赖于双曲距离 $rho$ 的自由 Green 核，即自由预解核。
]

沿水平线的积分可以精确算出：
$ integral_(-infinity)^infinity G_s(d(i, x + i y)) dif x = frac(sqrt(y) e^(-(s-1/2) abs(op("log") y)), 2s-1) , $
全平面积分 $integral_(bb(H)) G_s(d(z, w)) dif mu(w) = 1/(s(s-1))$，而 Fourier–Mellin 变换为
$ integral_(bb(H)) G_s(d(i, w)) ("Im" w)^(1/2 + i t) dif mu(w) = frac(1, t^2 + (s-1/2)^2) . $
此外，$s(s-1)$ 乘以球外的积分在 $s -> infinity$ 时趋于零，而对平移长度为 $ell$ 的伸缩元的轨道积分等于 $frac(ell_0, 2 op("sinh")(ell/2)) frac(e^(-(s-1/2) ell), 2s-1)$。径向积分公式 $integral_(bb(H)) f(d(i, w)) dif mu(w) = 2 pi integral_1^infinity f(op("arccosh") u) dif u$ 及其变体给出 horocyclic 变换的唯一性：若连续函数的该变换恒为零，则它本身恒为零。

#theorem[预解恒等式][
设 $s, a > 1$，$s != a$，$z, w in bb(H)$，则
$ integral_(bb(H)) G_s(d(z, zeta)) G_a(d(zeta, w)) dif mu(zeta) = frac(G_s(d(z, w)) - G_a(d(z, w)), a(a-1) - s(s-1)) . $
]
#proof[
利用两点传递性把积分化为只依赖 $d(z, w)$ 的径向卷积，再用 horocyclic 变换把卷积化为两个预解因子之积，反演即得。
]

对这样的 $Gamma$，令 $F$ 为 Dirichlet 基本域，自守 Green 核为 $K_s(z, w) = sum_(gamma in Gamma) G_s(d(z, gamma w))$。它对称，关于 $w$ 在 $F$ 上有统一的 $L^2$ 界，且总质量仍为 $1/(s(s-1))$。由 $R_s f(z) = integral_F K_s(z, w) f(w) dif mu(w)$ 定义 $L^2(F)$ 上的预解算子；它是自伴的 Hilbert–Schmidt 算子，算子范数不超过 $1/(s(s-1))$，核为零，并满足 $R_s - R_a = (a(a-1) - s(s-1)) R_s R_a$。由紧自伴单射算子的谱定理，离散 Laplace 算子在 $L^2(F)$ 上有谱分解。预解的迹按谱分解求和后，可几何地展开为 $Gamma$ 的轨道积分之和；与 Selberg Euler 乘积的对数导数（按本原闭测地线与绕数求和）比较，即得 $s > 1$ 上的 Selberg 预解迹公式。

#theorem[Selberg ζ 函数][
余紧无挠 Fuchs 群 $Gamma$ 的 Selberg ζ 函数 $Z_Gamma$ 可延拓为整函数；在 $"Re"(s) > 1$ 上它等于其 Euler 乘积，且对数导数有按本原闭测地线与绕数求和的精确展开；$s = 1$ 是它的单零点；并且它满足函数方程。
]
#proof[
从 $s > 1$ 上的预解迹公式与离散 Laplace 算子的谱数据出发，构造一个整函数候选，在右半平面上与 Euler 乘积比对，再利用轨道积分的解析延拓得到函数方程。
]
