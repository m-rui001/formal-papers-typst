== 随机 Airy 算子、Airy 行列式与随机矩阵普适性

随机 Airy 算子 $H_1 = -upright("d")^2 / upright("d") x^2 + x + 2 B'(x)$ 是随机矩阵边缘普适性的算子模型，其分析依托一个带权的 Sobolev 型空间。记 $L^2_+$ 为 $(0, infinity)$ 上实值平方可积函数所成的 Hilbert 空间。

#definition[随机 Airy 型空间][
设 $cal(L)^*$ 为满足下列条件的函数 $f : (0, infinity) -> bb(R)$ 所成的空间：$f(0) = 0$，$f$ 的弱导数 $f'$ 属于 $L^2_+$，并且 $sqrt(1 + x) f(x)$ 属于 $L^2_+$。赋予范数
$ norm(f)^2 = norm(f')_(L^2_+)^2 + norm(sqrt(1 + x) f(x))_(L^2_+)^2 . $
]

由 $f(x) = integral_0^x f'(t) dif t$ 可给出逐点的连续取值。映射 $u |-> (f', sqrt(1 + x) f)$ 把 $cal(L)^*$ 实现为 $L^2_+ times L^2_+$ 中的闭子空间，故 $cal(L)^*$ 是 Hilbert 空间。向 $L^2_+$ 的自然嵌入 $J$ 连续、单射且值域稠密，而 Rellich 型紧性定理断言 $J$ 是紧算子。支撑在 $[0, L]$ 上、网格为 $1 / K$ 的紧支分段线性函数在 $cal(L)^*$ 中稠密，因此乘积求导公式与分部积分可以先在光滑函数上验证，再经逼近推广到一般情形。

解析方面的基础是 Airy 函数的位移围道表示：对任意 $c > 0$，
$ "Ai"(u) = frac(1, 2 pi) op("Re") integral_(-infinity)^infinity exp(i ((w + i c)^3 / 3 + u (w + i c))) dif w , $
并有导数的相应公式。取鞍点高度 $c = sqrt(u)$ 即得右尾的拉伸指数衰减，而直接估计给出 $abs("Ai"(u)) <= (2 sqrt(pi c))^(-1) exp(c^3 / 3 - c u)$。实 Airy 核满足正移恒等式
$ K_"Ai"(x, y) = integral_0^infinity "Ai"(x + u) "Ai"(y + u) dif u , $
并由此得到核的指数右尾界与双围道表示；积分变换 $f |-> (x |-> integral_0^infinity "Ai"(x + y + s) f(y) dif y)$ 是从 $L^2_+$ 到 $L^2(bb(R))$ 的等距嵌入。

#definition[可容许噪声与随机 Airy 二次型][
连续路径 $B : [0, infinity) -> bb(R)$ 称为可容许的，若存在常数 $C > 0$，使对每个 $x >= 0$ 及 $x <= y <= x + 1$ 都有 $abs(B(y) - B(x)) <= C (1 + x)^(1/4)$。此时随机 Airy 二次型 $Q_B$ 是 $cal(L)^*$ 上的有界对称双线性型；当 $u, v$ 在 $[L, infinity)$ 上消失时，
$ Q_B(u, v) = integral_0^L (u' v' + x u v - 2 B (u' v + u v')) dif x , $
再由稠密性延拓到整个 $cal(L)^*$。
]

噪声的光滑化平均 $tilde(B)(x) = integral_x^(x + 1) B(t) dif t$ 满足 $tilde(B)'(x) = B(x + 1) - B(x)$，把 $B$ 分解为这一平均与振荡部分即得如下的强制性估计。

#theorem[Gårding 不等式][
设 $B$ 是常数为 $C$ 的可容许噪声，并令 $beta(C) = 1 + 4 C^2 + 64 C^4$。则对每个 $u in cal(L)^*$，
$ frac(1, 2) norm(u)^2 <= Q_B(u, u) + beta(C) norm(J u)^2 . $
]

#proof[光滑平均部分经分部积分并入导数项，振荡部分用单位区间上的振荡界与带权 Cauchy–Schwarz 不等式估计，所得常数只依赖于 $C$。]

把 $B$ 换成 $B + delta min(dot, 1)$（$delta > 0$）使二次型增加 $2 delta integral_0^1 u v dif x$。结合强制性估计与变分谱定理，可以得到完整的谱分解。

#theorem[谱分解与严格单调性][
对可容许噪声 $B$，存在 $cal(L)^*$ 的正交基 $(e_r)_(r in bb(N))$ 与实数列 $lambda_0 <= lambda_1 <= dots.c$，使得 $lambda_r -> infinity$ 且对一切 $v in cal(L)^*$ 有 $Q_B(e_r, v) = lambda_r chevron.l J e_r, J v chevron.r$。每个 $lambda_r$ 由 Courant–Fischer 极小极大原理刻画；若把 $B$ 换成 $B + delta min(dot, 1)$（$delta > 0$），则每个 $lambda_r$ 严格增大。
]

本征函数满足唯一延拓性质：在 $[0, 1]$ 上消失的变分解必恒为零。标准布朗运动的样本路径几乎必然可容许，这由反射原理与 Borel–Cantelli 引理得到；映射 $(omega, z) |-> lambda_r(W + z min(dot, 1))$ 联合 Borel 可测。进一步，由布朗桥分解与严格单调性可知每个本征值的分布无原子，因而 $k$ 点边缘联合分布函数连续。同一框架还给出 $chi_m$ 变量的分位数与标准正态分位数在 $L^2(0, 1)$ 中的耦合：
$ integral_0^1 (sqrt(2) (q_m(u) - sqrt(m)) - Phi^(-1)(u))^2 dif u -> 0 quad (m -> infinity) . $

行列式一侧，GUE 的 Airy Fredholm 级数
$ F_2(s) = sum_(k = 0)^infinity frac((-1)^k, k!) integral_((s, infinity)^k) op("det")(K_"Ai"(x_i, x_j)) dif x $
绝对收敛并在 $bb(R)$ 上连续；Hadamard 不等式及其因子化形式是估计各项的主要工具，并由此得到具有一致指数右尾的核列逐点收敛时行列式收敛的传递定理。GOE 情形使用 Hankel 核 $B_s(x, y) = "Ai"(x + y + s)$ 与 $2 times 2$ 块核。

#theorem[GOE Airy 行列式的平方公式][
对每个 $s in bb(R)$，$2 times 2$ 块 GOE Airy Fredholm 行列式满足
$ op("det")(I - K_"GOE") = F_1(s)^2 , $
其中 $F_1(s) = op("det")(I - B_s)$ 是 Hankel Airy 行列式。
]

#proof[对充分大的 $s$，用规范共轭把块核分解为 $I - B_s^2$ 的因子，并通过偶次 Neumann 预解式求逆；余下的标量因子由迹导数恒等式与一个一阶常微分方程确定，恰好给出平方。两侧均可全纯延拓到 $bb(C)$，故由解析延拓知等式对所有 $s$ 成立。]

同一算子演算给出 Painlevé II 方程 $q''(s) = s q(s) + 2 q(s)^3$ 与第一积分 $u^2 - 2 v = q^2$；相应的 Hastings–McLeod 解在全直线上严格为正，并给出 GUE 与 GOE 行列式的积分恒等式。

#theorem[局部半圆律与体本征值刚性][
对 GUE 矩阵 $H$，在远离谱边缘 $plus.minus 2$ 的区域一致局部半圆律成立。并且对任意 $kappa' in (0, 1 / 2)$、$epsilon > 0$ 与 $D > 0$，存在 $N_0$，使得当 $N >= N_0$ 时，在概率至少为 $1 - N^(-D)$ 的事件上，$H$ 的全部本征值落在 $[-3, 3]$ 内，且每个体本征值满足 $abs(lambda_i - gamma_(N, i)) <= N^(-1 + epsilon)$。
]

#proof[先由闭路偶次矩估计排除 $[-3, 3]$ 之外的离群本征值，再用高矩涨落平均与竖直方向的迭代自举在 $N^(-4)$ 网格上建立一致局部律，最后由 Helffer–Sjöstrand 公式把局部律转化为计数误差与刚性。]

确定性一侧，Brézin–Hikami 围道积分的分析给出形变系综 $A + sqrt(t) "GUE"(N)$ 的鞍点、Biane 曲线与阶梯围道几何；经最速下降法，规范化共轭后的重标度核在体内一致收敛于 Dyson 正弦核，误差由 $1 / sqrt(N t)$ 与 $t / N^2$ 阶的显式项控制。
