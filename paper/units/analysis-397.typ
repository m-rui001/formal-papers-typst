== 一维复值 Sobolev 空间、角频率 Fourier 分析与局部域加权空间

设 $Omega subset.eq bb(R)$ 为开集。记 $W^(k,2)(Omega)$ 为实值 Sobolev 空间。弱导数给出有界线性算子 $partial_x : W^(k+1,2)(Omega) -> W^(k,2)(Omega)$，其各阶迭代 $partial_x^j : W^(k,2)(Omega) -> L^2(Omega)$（$j <= k$）也都有界。

复值高阶一维 Sobolev 空间定义为 $H^k(Omega; bb(C)) = W^(k,2)(Omega) plus i W^(k,2)(Omega)$，即由实部与虚部给出的复 Hilbert 空间。其范数满足 $norm(u)^2 = sum_(j=0)^k norm(partial_x^j u)_(L^2)^2$，内积亦逐项分解；取值嵌入 $H^k(Omega; bb(C)) arrow.r.hook L^2(Omega; bb(C))$ 为有界单射，且 $H^0(Omega; bb(C))$ 与 $L^2(Omega; bb(C))$ 等距同构。

弱导数逐分量延拓为有界复线性算子 $D : H^(k+1)(Omega; bb(C)) -> H^k(Omega; bb(C))$，并由此得到各阶导数 $D^j : H^k(Omega; bb(C)) -> L^2(Omega; bb(C))$。降阶映射关于阶数具有函子性，限制映射也是连续的。

#theorem[有界区间上的紧性、连续代表与微积分基本定理][
设 $a < b$，$k >= 1$。则降阶算子与取值算子 $H^k((a,b); bb(C)) -> L^2((a,b); bb(C))$ 均为紧算子。每个 $f in H^k((a,b); bb(C))$ 有连续代表 $tilde(f) in C([a,b], bb(C))$；对 $j < k$，第 $j$ 阶导数的逐点求值是有界线性泛函，且当 $j + 1 <= k$ 时成立
$ (partial_x^j f)(y) - (partial_x^j f)(x) = integral_x^y (partial_x^(j+1) f)(s) dif s $，
并在区间内部具有经典导数。
]

#proof[紧性是一维 Rellich–Kondrachov 定理的结论。连续代表由一阶绝对连续代表逐阶复合得到，其余由绝对连续函数的性质推出。]

分部积分以半双线性形式成立：$lr(chevron.l D^(j_1+1) f, D^(j_2) g chevron.r)$ 等于边界项减去 $lr(chevron.l D^(j_1) f, D^(j_2+1) g chevron.r)$，另一位置对称。左、右原函数算子 $H^k -> H^(k+1)$ 均有界，全局 $C^k$ 函数自然嵌入 $H^k$。若 $f(a) = 0$，则 $norm(f)_(L^2)^2 <= ((b - a)^2)/2 norm(f')_(L^2)^2$；对 $H^2$ 中满足 $f(a) = f'(a) = 0$ 的函数，范数被二阶导数的 $L^2$ 范数控制。区间 $(0,1)$ 上的复值阶跃函数属于 $H^0$ 而不属于 $H^1$，斜坡函数属于 $H^1$ 而不属于 $H^2$，各阶严格区分。

#theorem[Gagliardo–Nirenberg 插值与最高阶导数范数等价][
设 $a < b$。存在仅依赖于区间的常数 $c > 0$，使每个 $f in H^1((a,b); bb(C))$ 满足 $norm(tilde(f))_infinity <= c norm(f)_(L^2)^(1/2) norm(f)_(H^1)^(1/2)$。更一般地，对 $0 <= j < k < m$，$H^m$ 中函数的中间阶范数被其低阶范数与高阶范数插值控制；并且存在 $c > 0$ 使 $norm(f)_(H^m) <= c (norm(f)_(L^2) + norm(partial_x^m f)_(L^2))$。在常数函数上检验可知这些常数是尖锐的。
]

#proof[一维 $H^1$ 函数绝对连续，由积分表示与 Cauchy–Schwarz 不等式即得上确界估计；高阶情形对各阶导数反复应用。范数等价由低阶项的紧性给出。]

插值结论对任意有界区间、半无限区间以及整条实轴都成立。

设 $E$ 为有限维实内积空间。未规范化角频率 Fourier 变换定义为 $hat(f)(tau) = integral_E e^(-i lr(chevron.l x, tau chevron.r)) f(x) dif x$。它在 Schwartz 空间上是连续线性同构，反演公式为 $(2 pi)^(-op("dim") E) integral_E e^(i lr(chevron.l x, tau chevron.r)) hat(f)(tau) dif tau = f(x)$；在 $L^2$ 上延拓为连续线性算子并满足 Plancherel 恒等式 $integral_E norm(hat(f)(tau))^2 dif tau = (2 pi)^(op("dim") E) integral_E norm(f(x))^2 dif x$。在 $(bb(R) without {0})^n$ 上，坐标反演保持测度 $abs(product_i xi_i)^(-1) dif xi$。

称局部可积函数 $f$ 在 $(x_0, xi_0)$ 处微局部 $H^s$，若对每个在 $x_0$ 附近恒为 $1$ 的实值光滑截断 $phi$，$lr(chevron.l tau chevron.r)^s hat(phi f)(tau)$ 在 $xi_0$ 的某个锥邻域上平方可积；这与分布意义下的微局部 Sobolev 定义等价。

#theorem[锥分离与微局部截断稳定性][
设 $Gamma_1, Gamma_2$ 为有限维实赋范空间中的开锥，且 $overline(Gamma_2 inter S) subset.eq Gamma_1$，$S$ 为单位球面。则存在 $c > 0$，使对一切 $tau in Gamma_2$ 与 $eta in.not Gamma_1$ 有 $c norm(tau) <= norm(tau - eta)$。若 $f in L^2(E)$ 的 Fourier 变换在 $Gamma_1$ 上几乎处处为零，则对任意实值检验函数 $phi$ 与任意 $s in bb(R)$，$phi f$ 在 $Gamma_2$ 的每个方向上微局部 $H^s$。
]

#proof[锥分离由紧集 $overline(Gamma_2 inter S)$ 与闭集 $S without Gamma_1$ 的正距离得到。截断稳定性把 $hat(phi f)$ 写成频域卷积，再用分离不等式把 $Gamma_2$ 上的贡献归入 $Gamma_1$ 之外。]

全局 $H^s$ 函数在每一点微局部 $H^s$，Schwartz 函数对任意阶皆然。

这一条件是尖锐的：$bb(R)^2$ 中闭单位方形 $[0,1]^2$ 的特征函数所诱导的正则分布，在角点 $x_0 = 0$、对角频率方向 $xi_0 = (1,1)$ 处不是微局部 $H^1$ 的。事实上，对截断后的特征函数分部积分，其 Fourier 变换含主项 $O(abs(xi_0 xi_1)^(-1))$，沿对角线它不是平方可积的。

设 $K$ 为非阿基米德局部域，$chi$ 为秩零加性特征，$mu$ 为 $K^n$ 上归一化的乘积 Haar 测度，$q$ 为剩余域的基数。超度量配对满足 $abs(x dot xi)_K <= norm(x)_(K^n) norm(xi)_(K^n)$。记 $lr(chevron.l xi chevron.r)_(K^n) = max(1, norm(xi)_(K^n))$，则 $lr(chevron.l xi chevron.r)^(-s)$ 可积当且仅当 $s > n$（$n >= 1$）。

#definition[局部域上的加权 Hilbert–Sobolev 空间][
对 $ell in bb(N)$，定义 $cal(H)_ell(K^n) = lr(\{ u in L^2(K^n) | lr(chevron.l xi chevron.r)^ell hat(u)(xi) in L^2(K^n) \})$，其范数由 $norm(u)_ell^2 = integral_(K^n) lr(chevron.l xi chevron.r)^ell abs(hat(u)(xi))^2 dif mu(xi)$ 给出。
]

加权测度 $lr(chevron.l xi chevron.r)^ell dif mu$ 是 $sigma$-有限的并关于 $ell$ 单调。Fourier 变换给出酉同构 $cal(H)_ell(K^n) tilde.eq L^2(K^n, lr(chevron.l xi chevron.r)^ell dif mu)$，特别地 $cal(H)_0(K^n) tilde.eq L^2(K^n)$；当 $ell <= m$ 时有压缩嵌入 $cal(H)_m(K^n) arrow.r.hook cal(H)_ell(K^n)$。

#theorem[连续嵌入与全局 Hölder 正则性][
若 $ell >= n + 1$，则 Fourier 反演给出连续线性嵌入 $cal(H)_ell(K^n) arrow.r.hook C_0(K^n, bb(C))$，其连续代表与原来的 $L^2$ 类几乎处处一致，且 $norm(tilde(u))_infinity <= C_(n,ell) norm(u)_ell$。若 $beta > 0$ 且 $ell > n + 2 beta$，则 $norm(tilde(u)(x) - tilde(u)(y)) <= 2 C_(n, ell - 2 beta) norm(u)_ell norm(x - y)^beta$。
]

#proof[常数 $C_(n,s)$ 满足 $C_(n,s)^2 = 1 + (1 - q^(-n))/(q^(s - n) - 1)$，即 $lr(chevron.l xi chevron.r)^(-s)$ 在 $s > n$ 时的积分。对 $hat(u)$ 用 Cauchy–Schwarz 不等式即得 $L^1$ 控制与上确界估计，Hölder 估计对差值应用带权 $L^1$ 估计。]

光滑空间 $cal(H)_infinity(K^n) = inter.big_(ell=0)^infinity cal(H)_ell(K^n)$ 以射影度量成为 Fréchet 空间，其中的收敛等价于在每个 $cal(H)_ell(K^n)$ 中收敛；局部 Schwartz–Bruhat 函数在其中稠密。其元素对任意 $beta > 0$ 全局 Hölder 连续，并对任意实指数 $t$ 满足 $lr(chevron.l xi chevron.r)^t hat(u)$ 可积。

Vladimirov–Taibleson 算子定义为 $D^alpha u(x) = c_(n,alpha) integral_(K^n) norm(x - y)_K^(-(n + alpha)) (u(x) - u(y)) dif mu(y)$，其中 $c_(n,alpha) = (q^alpha - 1)/(1 - q^(-alpha - n))$。设 $L/K$ 为 $n$ 次非分歧扩张，则经剩余类提升的积分坐标，$K^n$ 上的 $D^alpha$ 与 $L$ 上的内蕴算子 $D_L^(alpha/n)$ 一致；Kelvin 变换与 Riesz 位势互为反演，Vladimirov 算子在 Kelvin 变换下不变。

最后考虑分数阶 Musielak–Sobolev 嵌入所需的测度论估计，设 $Omega subset.eq bb(R)^(n+1)$ 为有界 Lipschitz 区域。

#proposition[逐点 Hedberg–Orlicz 估计][
存在 $c > 0$，使对每个球 $B$ 有 $abs(B inter Omega) >= c abs(B)$。在满足这一一致下密度条件的可测区域上，Gagliardo 切片在二进球截交上的平均被两点 $(A_1)$ 型模量估计及其 Hardy–Littlewood 最大函数逐点控制。
]

#proof[密度下界由 Lipschitz 区域中每个球包含一个内接锥得到。逐点估计由带因子 $1/2$ 的拟凸 Jensen 不等式给出对角线性控制，再对二进尺度求和。]
