== 复平面上的对数势、Pick 函数与多项式根的分布

设 $bb(R)_(>= 0 infinity)$ 为扩展非负实数轴。在其上定义负、正对数部分：$L_-(0) = infinity$，$L_-(x) = -log x$（$0 < x <= 1$），$L_-(x) = 0$（$x >= 1$）；$L_+(infinity) = infinity$，$L_+(x) = log x$（$1 <= x < infinity$），其余情形取 $0$。二者都是连续函数，并满足层蛋糕表示
$ L_-(x / r) = integral_0^r 1_(x <= t) t^(-1) dif t $
（$r > 0$）。对 Möbius 变换 $psi(z) = (a z + b) / (c z + d)$，令其模在无穷远点取 $norm(a) / norm(c)$；只要 $a d - b c != 0$，$z |-> abs(psi(z))$ 在黎曼球面上连续，并且其单位圆原像上的有理 Jensen 不等式成立。

#theorem[Möbius 对数势的唯一性][设 $m_1, m_2$ 为黎曼球面上的 Borel 概率测度。若对几乎处处的系数四元组 $(a, b, c, d)$ 都有
$ integral L_-(abs(psi(z))) dif m_1(z) <= integral L_-(abs(psi(z))) dif m_2(z) $，
则 $m_1 = m_2$。]
#proof[将假设沿系数空间积分，并利用层蛋糕表示把两侧化为对一族足够丰富的检验函数的积分比较，再由测度的唯一性得出相等。]

上半平面上全纯且虚部非负的函数称为 Pick 函数。记 Berg 规范化的核
$ K(t, z) = (t - z)^(-1) - t / (1 + t^2) $。

#theorem[Berg–Pick 表示][每个 Pick 函数 $f$ 唯一地表示为
$ f(z) = alpha + beta z + integral K(t, z) dif mu(t) $，
其中 $beta >= 0$，$mu$ 是使 $(1 + t^2)^(-1)$ 可积的 Borel 测度。]
#proof[由调和边界极小原理取到表示测度，再用 Stieltjes–Perron 反演证明唯一性。]

在边界上，若 $"Im" f(x + i y) / pi$ 随 $y -> 0^+$ 在开集 $U subset bb(R)$ 的紧子集上一致收敛于 $phi$，则 $mu$ 在 $U$ 上以 $phi$ 为密度；$mu({a}) = m$ 当且仅当 $y "Im" f(a + i y) -> m$。若 Nevanlinna 积分在开集 $E$ 的每点附近可全纯延拓，则 $mu(E) = 0$；反之，在 $mu$-零测的开集上，积分可在实轴上逐项求导。原子处的例子 $z |-> -z^(-1)$ 不连续，说明这些条件不能减弱。

上半平面的 Poisson 核为 $P_w(t) = pi^(-1) "Im" w / (("Re" w - t)^2 + ("Im" w)^2)$，它在边界集合上的积分给出调和测度；以区间为底的 Carleson 帐篷由 $a <= "Re" z <= b$ 与 $0 < "Im" z <= b - a$ 界定，帐篷测度不超过底边长的常数倍的测度称为 Carleson 测度。Poisson 卷积在 $L^2(bb(R), bb(C))$ 中收敛到 $f$，共轭 Poisson 卷积收敛到一维 Hilbert 变换，因而直线上的 Cauchy 积分的边界极限为 $-H f + i f$；闭半平面上连续有界且在上半平面调和的函数等于其边界迹的 Poisson 积分。

#theorem[Carathéodory 类与 Herglotz 表示][设 $F$ 在单位圆盘上全纯且实部非负。则存在单位圆周上的有限 Borel 测度 $mu$，使
$ F(w) = integral (zeta + w) / (zeta - w) dif mu(zeta) + i "Im" F(0) $，
于是对 $n >= 1$ 有 $norm(F^((n))(0) / n!) <= 2 "Re" F(0)$，且由 Taylor 系数组成的各阶 Carathéodory–Toeplitz 矩阵半正定。]
#proof[把 $F$ 化为右半平面上的正实部函数并应用 Poisson 表示；系数界与 Toeplitz 正性由矩展开直接得到。]

此外还有 Harnack 型估计 $ (1 - norm(z)) / (1 + norm(z)) "Re" F(0) <= "Re" F(z) $ 以及导数界 $norm(F'(z)) <= 2 "Re" F(z) / (1 - norm(z)^2)$。

把首一 $n$ 次多项式写成 $X^n + sum_(i < n) a_i X^i$，并以低次系数 $a$ 为参数。有限元组的非降重排对置换不变，且若两个元组在某个置换下逐项相差小于 $epsilon$，则它们的第 $k$ 小元素也相差小于 $epsilon$；因此第 $k$ 小的根模长连续依赖于 $a$。奇数次实系数多项式的有序根实部中至少有一个是原多项式的实根。另一方面，存在按字典序可测的根选择，由此得到经验根测度 $mu_p$，并且对紧支 $C^2$ 函数 $phi$ 有
$ (2 pi)^(-1) integral log norm(p(z)) Delta phi(z) dif z = integral phi dif mu_p $。
若权 $w_k >= 0$ 不全为零，则 $sum_k w_k product_(j != k) (X - Z_j)$ 的根都落在 $lr(\{ Z_j \})$ 的凸包内，模长不超过 $max_k norm(Z_k)$。

#theorem[连续根选择的单值性障碍][对每个 $n >= 2$，不存在连续映射 $s : bb(C)^n -> bb(C)$，使 $s(a)$ 是首一多项式 $X^n + sum_(i < n) a_i X^i$ 的一个根。]
#proof[根的置换给出系数空间上的非平凡覆叠，全局连续选择将给出它的连续截面，与单值性矛盾。]

#theorem[Runge 逼近与 Mittag-Leffler 定理][设 $K subset bb(C)$ 紧，$P$ 与 $K^c$ 的每个有界连通分支相交，则 $K$ 的邻域上的全纯函数可由极点在 $P$ 中的有理函数在 $K$ 上一致逼近；特别地，若 $K$ 没有有界补分支，则可由多项式逼近。又若 $Omega subset bb(C)$ 开，$S subset Omega$ 在 $Omega$ 中闭且离散，并在每点 $s in S$ 给定多项式 $Q_s$，则存在 $Omega$ 上的亚纯函数，其在 $s$ 处的主部为 $Q_s((z - s)^(-1))$。]
#proof[先用 Cauchy 积分的有限离散化得到以任意点为极点的逼近，再沿补分支把极点推移到 $P$ 或无穷远；主部情形沿紧 exhaustion 逐级修正。]

与之相关的还有 Cauchy–Fujiwara 根界，以及判据：亚纯函数 $f$ 为有理函数，当且仅当 $w |-> f(w^(-1))$ 在 $0$ 处亚纯。

本节其余结果涉及：复二次与实四次多项式的 Schur–Cohn 稳定性判据及其对二步线性递推渐近行为的分类；有界开集上的 Poincaré–Bohl 零点存在定理与多变量 Rouché 定理；恰当全纯映射的按重数计的纤维数为常数；两值 Montel 正规性判据与无穷远处的 Picard 定理；亚纯函数对数导数的 Nevanlinna 引理；黎曼曲面上 $1$-形式的闭路积分；以及实圆盘代数的径向膨胀与稳定性秩。
