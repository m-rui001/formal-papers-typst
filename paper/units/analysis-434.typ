== Dirichlet 变分极大极小特征值

设 $Omega subset.eq bb(R)^d$（$d >= 1$）为开集，$W_0^(1,2)(Omega)$ 为其零边值 Sobolev 空间。在该空间上取 Dirichlet 能量 $cal(E)(u) = integral_Omega norm(nabla u)^2 dif x$、双线性型 $cal(E)(u, v) = integral_Omega chevron.l nabla u, nabla v chevron.r dif x$ 以及 $L^2$ 内积 $chevron.l u, v chevron.r = integral_Omega u v dif x$。只要 $Omega$ 非空，这个空间就是无穷维的。

#definition[Rayleigh 商与变分特征值][
非零元 $u$ 的 Rayleigh 商定义为 $R(u) = cal(E)(u) / norm(u)_(L^2)^2$。对子空间 $E subset.eq W_0^(1,2)(Omega)$，记 $m(E) = inf_(u in E, u != 0) R(u)$。第 $n$ 个变分 Dirichlet 特征值定义为
$ lambda_n (Omega) = sup_E m(E), $
其中上确界取遍 $W_0^(1,2)(Omega)$ 中余维数不超过 $n-1$ 的非零子空间 $E$。与之相应的非严格计数函数为
$ N_Omega (lambda) = op("card") lr(\{ k >= 1 : lambda_k (Omega) <= lambda \}). $
]

由定义直接得到：变分特征值非负且随指标单调不减；区域扩大使每个特征值不增，即 $Omega_1 subset.eq Omega_2$ 时 $lambda_n (Omega_2) <= lambda_n (Omega_1)$；而 $lambda_1 (Omega)$ 正是 Rayleigh 商在全体非零元上的下确界。若某个 $n$ 维子空间上恒有 $R <= M$，则 $lambda_n (Omega) <= M$；利用 $L^2$ 中几乎标准正交的试验族也可得到同类的上界。

#theorem[有限测度开集上的离散谱][
设 $Omega subset.eq bb(R)^d$ 非空且 Lebesgue 测度有限。则存在 $L^2 (Omega)$ 的一组标准正交 Hilbert 基 $(u_k)$ 与正数序列 $(kappa_k)$，使每个 $u_k in W_0^(1,2)(Omega)$ 满足
$ cal(E)(u_k, v) = kappa_k chevron.l u_k, v chevron.r quad (v in W_0^(1,2)(Omega)), $
并且 $lambda_(k+1)(Omega) = kappa_k$。特别地，每个变分特征值都是 $-Delta$ 的弱 Dirichlet 特征值，严格为正，且 $lambda_k (Omega) -> infinity$。
]
#proof[测度有限保证嵌入 $W_0^(1,p)(Omega) arrow.r.hook L^p(Omega)$ 紧，于是 Dirichlet 双线性型在 $L^2$ 范数下强制，变分极大极小原理给出标准正交特征基；正性、离散性与发散性随后由 Poincaré 不等式与紧性得到。]

在有界区域上，上述构造还可由任意一组标准正交弱特征基通过能量 Parseval 恒等式重新得到：$cal(E)(v) = sum_k kappa_k chevron.l u_k, v chevron.r^2$，且缩放后的族在 $W_0^(1,2)(Omega)$ 的图内积下构成 Hilbert 基。几何上，若 $Omega$ 含于平板 $lr(\{ x : a < x_i < b \})$，则对一切 $u in W_0^(1,2)(Omega)$ 有
$ (pi / (b - a))^2 norm(u)_(L^2)^2 <= norm(partial_i u)_(L^2)^2 <= norm(nabla u)_(L^2)^2, $
且常数是尖锐的。

#proposition[盒子的精确谱][
设 $Omega = product_i (a_i, b_i)$，$a_i < b_i$。则 $lambda_1 (Omega) = sum_i (pi / (b_i - a_i))^2$，全部特征值由正整指标 $m$ 给出，为 $sum_i (m_i pi / (b_i - a_i))^2$，其重数等于取同一值的指标个数。因此 $N_Omega (lambda)$ 等于落入椭球 $sum_i (m_i pi / (b_i - a_i))^2 <= lambda$ 的正整点个数；特别地在区间 $(0,1)$ 上 $lambda_n = n^2 pi^2$。
]
#proof[乘积正弦模在 $L^2$ 中标准正交并对角化 Dirichlet 双线性型，于是特征基已经显式给出，极大极小原理只需核对枚举。]

#theorem[Weyl 渐近律][
设 $Omega subset.eq bb(R)^d$ 非空有界且边界为零测集，记 $omega_d$ 为单位球的体积。则当 $lambda -> infinity$ 时
$ N_Omega (lambda) = (omega_d |Omega| / (2 pi)^d) lambda^(d/2) (1 + o(1)), $
从而对任意固定偏移 $k_0$，$lambda_(k + k_0) (Omega)$ 与 $lr(( (2 pi)^d k / (omega_d |Omega|) )^(2/d))$ 同阶，且体积 $|Omega|$ 可由计数函数或特征值渐近地恢复。若只假定 $Omega$ 非空有界，则存在常数 $c_1, c_2 > 0$ 使 $c_1 k^(2/d) <= lambda_k (Omega) <= c_2 k^(2/d)$。
]
#proof[用内、外方格逼近区域：Courant 的 Dirichlet 上界与 Neumann 余弦下界给出两侧的格点计数，再由方格体积收敛得到渐近；多项式界则由盒子的格点计数与区域单调性夹逼得到。]

#theorem[内半径与 Li–Yau 两侧界][
设 $Omega$ 非空有界，$rho(Omega)$ 为其内半径，$j_(d/2-1, 1)$ 为 Bessel 函数 $J_(d/2-1)$ 的第一个正零点。则
$ lambda_1 (Omega) <= (j_(d/2-1, 1) / rho(Omega))^2, $
若 $Omega$ 此外是凸的，则 $pi^2 / (4 rho(Omega)^2) <= lambda_1 (Omega)$。另一方面，对任意 $k >= 1$ 有 Berezin–Li–Yau 型下界
$ ((2 pi)^2 d / (d + 2)) (k / (omega_d |Omega|))^(2/d) <= lambda_k (Omega). $
]
#proof[上界取内切球上的径向 Bessel 基模作试验函数并用区域单调性；凸情形的下界沿到边界的距离方向使用一维 Poincaré 不等式。Li–Yau 下界由 Fourier 变换的动能估计与正交族的逐点 Bessel 界对特征值求和得到。]

这些界在简单区域上是尖锐的：区间上 Hersch–Protter 界与内切球界同时取等，单位正方形上 $rho = 1/2$、$lambda_1 = 2 pi^2$，而 Li–Yau 界在 $k=1$ 时给出 $2 pi$。

#proposition[刚体变换与伸缩][
设 $e$ 为 $bb(R)^d$ 的刚体等距，$a > 0$，$v in bb(R)^d$。则对每个 $n$ 有
$ lambda_n (e Omega) = lambda_n (v + Omega) = lambda_n (Omega), quad lambda_n (a Omega) = lambda_n (Omega) / a^2, $
相应地 $N_(a Omega) (lambda) = N_Omega (a^2 lambda)$。坐标置换同样不改变变分谱。
]
#proof[这些变换把零边值 Sobolev 空间等距地映到对应区域上，并分别保持或按比例改变 $L^2$ 范数与 Dirichlet 能量，故 Rayleigh 商及其极大极小值按所述方式变化。]

最后，变分原理还给出 Dirichlet 与 Neumann 谱的比较：在有界开集上 $mu_k (Omega) <= lambda_(k+1)(Omega)$，因而 $N_Omega^D (lambda) <= N_Omega^N (lambda)$；对两两不交的开子族，Dirichlet 计数函数超可加，而覆盖区域的 Neumann 计数函数次可加。由此可以陈述 Pólya 猜想 $N_Omega^D (lambda) <= (omega_d |Omega| / (2 pi)^d) lambda^(d/2)$，它对刚体变换与正伸缩不变，并沿全等的开铺砌向铺砌块传递。
