== Hurwitz–Lerch zeta 函数与 L 函数的解析延拓

Hurwitz zeta 函数 $zeta(s, x)$（$x > 0$）在 $"Re"(s) > 1$ 上由 $sum_(n=0)^infinity (n+x)^(-s)$ 定义。给它乘上几何因子 $e^(2 pi i alpha n)$ 得到 Lerch zeta 函数，再把单位根换成任意复数 $z$，便得到三参数的 Hurwitz–Lerch zeta 函数，它把 Hurwitz zeta 函数、Lerch zeta 函数、Riemann zeta 函数与多重对数函数统一为同一个对象。

#definition[Hurwitz–Lerch zeta 函数][设 $a in.not {0, -1, -2, dots}$，$z, s in bb(C)$，定义
$ Phi(z, s, a) = sum_(n=0)^infinity z^n / (n+a)^s . $
当 $norm(z) < 1$ 时该级数对任意 $s$ 绝对收敛；当 $norm(z) <= 1$ 且 $z != 1$ 时，它在 $"Re"(s) > 1$ 上绝对收敛。取 $z = e^(2 pi i alpha)$ 得 Lerch zeta 函数 $phi(alpha, a; s)$，取 $z = 1$ 得 $zeta(s, a)$，取 $a = 1$ 得 $z Phi(z, s, 1) = "Li"_s (z)$。]

延拓所用的工具是 Euler–Maclaurin 求和、反复的 Abel 分部求和以及 Laplace–Mellin 积分：前者把 $zeta(s, x)$ 延拓到去掉 $s = 1$ 的全平面，后两者把 $Phi(z, s, a)$ 关于 $s$ 延拓为整函数。

#theorem[解析延拓与特殊值][对任意 $x > 0$，$zeta(s, x)$ 是 $bb(C) without {1}$ 上的亚纯函数，在 $s = 1$ 处有单极点；$zeta(-n, x) = -B_(n+1)(x)/(n+1)$，特别地 $zeta(0, x) = 1/2 - x$，而 $zeta'(0, x) = op("log") Gamma(x) - (1/2) op("log")(2 pi)$。当 $norm(z) <= 1$、$z != 1$ 时，$Phi(z, s, a)$ 是 $s$ 的整函数，$Phi(z, 0, a) = 1/(1-z)$，$Phi(-1, s, 1) = (1 - 2^(1-s)) zeta(s)$。]
#proof[在 Euler–Maclaurin 公式中代入非正整数即得伯努利多项式的取值；减去极点主部后对 $s$ 求导，并与 $Gamma$ 函数的 Euler 乘积比较，得到零点处的导数公式。反复分部求和给出 $Phi$ 的整性，其余等式由级数直接计算。]

#theorem[Lerch 泛函方程][设 $0 < x < 1$，$0 < a <= 1$。Lerch zeta 函数 $phi(x, a; s)$ 可延拓到全平面，当 $x in.not bb(Z)$ 时为整函数；它满足 Lerch 泛函方程，即 $phi(x, a; 1-s)$ 是 $phi(-a, x; s)$ 与 $phi(a, 1-x; s)$ 的线性组合，系数由 Gamma 函数与单位根的指数给出。]
#proof[把 $phi$ 按奇偶性分解为偶部与奇部，二者分别是偶 theta 核与奇 theta 核的 Mellin 变换；两个核各自满足一条 theta 变换关系，取 Mellin 变换并作变量替换即得结论。]

完备 L 函数的自对偶性决定了中心点处消失阶的奇偶性。记 $Lambda(s) = N^(s/2) gamma(s) L(s)$，$Lambda_0$ 为去掉极点后的整函数，$Omega$ 为极点的总重数。

#theorem[自对偶性与中心消失阶][若完备 L 函数自对偶，则其根数 $epsilon$ 等于 $1$ 或 $-1$，且 $Lambda_0(1-s) = (-1)^Omega epsilon Lambda_0(s)$。若 $Lambda_0$ 在中心点 $s = 1/2$ 处的消失阶 $m$ 有限，则 $(-1)^m = (-1)^Omega epsilon$；特别地，无极点的自对偶 L 函数在中心点有奇数阶零点，当且仅当 $epsilon = -1$。]
#proof[对偶性把 $Lambda(1-s)$ 与 $overline(Lambda(overline(s)))$ 联系起来，在中心点比较 $Lambda_0$ 的 Taylor 展开首项，即得消失阶的奇偶性。]

未完备的 L 函数由 $L(s) = N^(-s/2) gamma(s)^(-1) Lambda(s)$ 定义，其中 $gamma^(-1)$ 取为整函数；取亚纯正规形可知它在全平面亚纯，且其亚纯阶等于 $gamma^(-1)$ 的阶与 $Lambda$ 的阶之和。由此得到平凡零点的完整描述：Riemann zeta 函数在 $s = 1$ 有单极点，在 $s = 0$ 取值 $-1/2$，负偶整数都是单零点；对非主本原 Dirichlet 特征 $chi$，$L(chi, 0) = 0$ 当且仅当 $chi$ 为偶特征，此时零点是一阶的。

#theorem[Perron–Riesz 反演公式][设 $r >= 1$，$c > 0$，$x > 0$，且 $sum_n norm(u(n)) n^(-c) < infinity$。则
$ sum_(n <= x) u(n) (1 - n/x)^r = 1/(2 pi i) integral_(c - i infinity)^(c + i infinity) (sum_(n=1)^infinity u(n) n^(-s)) x^s / (product_(j=0)^r (s+j)) dif s . $
若该 Dirichlet 级数亚纯延拓到带域 $b <= "Re"(s) <= c$，则积分可平移到竖线 $"Re"(s) = b$，并得到由极点留数与水平边贡献组成的显式误差界。]
#proof[先对单个幂函数证明标量核恒等式，再以绝对收敛的 Dirichlet 级数作线性组合；围道平移的误差界来自对矩形四边的积分估计。]

把它用于 $zeta$ 的对数导数并把围道推到左半平面，得到 Ingham 的积分显式公式：对 $x > 1$，
$ integral_0^x psi(t) dif t = x^2/2 - "Re" sum_rho x^(rho+1)/(rho(rho+1)) - x op("log")(2 pi) + dots . $

#theorem[Ikehara–Delange 定理][设 $a_n >= 0$，$alpha > 0$，$w > 0$，且 Dirichlet 级数在 $"Re"(s) > alpha$ 上等于 $g(s)/(s-alpha)^w + h(s)$，其中 $g, h$ 在闭半平面 $"Re"(s) >= alpha$ 的邻域内解析。则
$ sum_(n <= x) a_n = g(alpha)/(alpha Gamma(w)) x^alpha (op("log") x)^(w-1) + o(x^alpha (op("log") x)^(w-1)) . $]
#proof[借助 Mellin–Laplace 恒等式把 Dirichlet 级数写成 Laplace 变换，再应用带解析余项的 Ikehara–Delange 定理；系数的非负性用于控制余项。]

边界上的收敛性有一批精确结果。对非平凡的 Dirichlet 特征，$sum_(n>=1) chi(n) mu(n) n^(-s) = L(chi, s)^(-1)$ 在 $"Re"(s) >= 1$ 上全纯，其按序部分和在 $s = 1$ 处收敛到 $L(chi, 1)^(-1)$；主特征的情形以及 $sum_(n<=K) mu(n)/n$ 的极限都是 $0$。按特征的奇偶性把这些和分解到模 $n$ 的剩余类上，并与 $pi cot(pi u/n)$ 的有限 Fourier 展开配对，得到权 $1$ 的双线性正交关系；权 $r >= 2$ 时相应级数绝对收敛，关系化为 $2(delta_(u,v) + (-1)^r delta_(u,-v))$。Ramanujan 和 $c_N(a)$ 的两个 Dirichlet 级数分别为 $sum_N c_N(a) N^(-s) = sigma_(1-s)(abs(a))/zeta(s)$（$a != 0$）与 $sum_n c_N(n) n^(-s) = zeta(s) sum_(d divides N) mu(N/d) d^(1-s)$，绝对收敛横坐标都是 $1$；当 $N >= 2$ 时后者可延拓为整函数，在 $s = 1$ 处按序收敛到 $-Lambda(N)$。

估计方面，Weyl 差分法给出临界线上的次凸界 $abs(zeta(1/2 + i t)) <= C (abs(t)+2)^(1/6) op("log")(abs(t)+2)$；素数幂模上本原特征的部分和 $sum_(N < n <= M) chi(n) n^(-i t)$ 有 Korobov–Vinogradov 型界。Gallagher 的混合乘法大筛给出 Dirichlet 多项式的特征平均二阶矩的界，其离散形式适用于虚部 $1$-分离的复指数，并导出除数有界系数的大值估计。其余工具还包括非负函数 Mellin 变换的 Landau 定理、开矩形上全纯函数的原函数定理、振荡 Dirichlet 级数的分部求和延拓，以及 Selberg 积分辐角函数 $S_1(t) = integral_0^t S(u) dif u$ 的连续性与 Backlund 界。

最后，Riemann 假设在本节中被无条件地证明：完备 zeta 函数的零点全部位于临界线 $"Re"(s) = 1/2$ 上，等价地，$zeta(s)$ 在 $"Re"(s) > 1/2$ 上不为零。结合积分显式公式，这给出加权 von Mangoldt 和、Gauss 核平滑的 Chebyshev 误差与素数 Euler 乘积对数的 Mertens 型渐近，例如 $psi(x) - theta(x) = sqrt(x) + O(sqrt(x)/op("log") x)$。
