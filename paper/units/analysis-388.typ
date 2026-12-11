== 直线与全空间上的 Sobolev 理论

设 $1 <= p <= infinity$，记 $W^(1,p)(bb(R))$ 为整条实直线上的 Sobolev 空间：其元素是一个几乎处处定义的函数 $u$ 连同它的弱导数 $u'$，二者都属于 $L^p(bb(R))$。在每个有界区间上，$u$ 有绝对连续的代表元；把这些代表元沿越来越大的区间拼接起来，就得到整个直线上的规范代表元。

#definition[规范连续代表元][对每个 $u in W^(1,p)(bb(R))$，存在唯一的连续函数 $tilde(u) : bb(R) -> bb(R)$，它在每个闭区间 $[a, b]$ 上与 $u$ 的区间代表元逐点相同，因而与 $u$ 几乎处处相等；反之，任何与 $u$ 几乎处处相等的连续函数都与 $tilde(u)$ 逐点相同。]

#theorem[直线上的微积分基本定理][对任意 $a <= b$ 有
$ tilde(u)(b) - tilde(u)(a) = integral_a^b u'(t) dif t . $
若 $p = 1$，则 $tilde(u)(x) -> 0$ 当 $abs(x) -> infinity$，且
$ tilde(u)(x) = integral_(-infinity)^x u'(t) dif t , quad integral_bb(R) u' = 0 , quad abs(tilde(u)(x)) <= 1/2 integral_bb(R) abs(u'(t)) dif t . $]

#proof[在有界区间上对绝对连续代表元使用微积分基本定理，再令区间端点趋于无穷；左尾表示把积分常数确定为 0，而两端衰减说明弱导数的总积分为零。把积分拆成 $(minus infinity, x)$ 与 $(x, infinity)$ 两段并利用 $integral u' = 0$，即得系数 $1/2$。]

系数 $1/2$ 是最佳的：$x |-> exp(-abs(x))$ 在 $x = 0$ 处取等。反之，$x |-> (1 + x^2)^(-1/2)$ 虽光滑、在无穷远处消失且导数可积，却不对应 $W^(1,1)(bb(R))$ 的元素。构造方面，若 $f$ 连续且可积、$g$ 可积，并且对一切 $a <= b$ 有 $f(b) - f(a) = integral_a^b g$，则 $f$ 与 $g$ 确定 $W^(1,1)(bb(R))$ 的一个元素，其规范代表元正是 $f$。

当 $p = 2$ 时，$H^1(bb(R)) = W^(1,2)(bb(R))$ 是 Hilbert 空间，常系数一阶算子在其中有特别简单的结构。

#theorem[一阶常系数算子][映射 $u |-> u' + u$ 与 $u |-> u' - u$ 都是 $H^1(bb(R))$ 到 $L^2(bb(R))$ 的等距同构，即 $norm(u' + u)_(L^2) = norm(u)_(H^1) = norm(u' - u)_(L^2)$。]

#proof[分部积分给出 $lr(chevron.l u', u chevron.r) = 0$，故范数恒等式成立；解相应的一阶线性方程并利用 $H^1$ 中的衰减性，即得满射性。]

同样的分部积分在全直线上成立：若 $u w$ 在两端趋于零且 $u w'$、$u' w$ 可积，则 $integral_bb(R) u w' = - integral_bb(R) u' w$；二阶形式给出 $integral u w'' = - integral u' w' = integral u'' w$。取 $w = u$ 得 $integral u u'' = - integral (u')^2 <= 0$。对负部 $u^-$，若 $u^- u''$ 可积且 $u^- u' -> 0$，则 $integral_bb(R) u^- u'' >= 0$，其中边界衰减条件不可省。乘法也有界：$V in W^(1,infinity)(bb(R))$ 通过逐点乘法作用于 $H^1(bb(R))$，其算子范数不超过 $2 (norm(V)_(L^infinity) + norm(V')_(L^infinity))$。

转到 $bb(R)^N$。对 $v in H^1(bb(R)^N)$ 有嵌入 $H^1(bb(R)^N) arrow.r.hook L^q(bb(R)^N)$，其中 $2 <= q <= infinity$，$N = 2$ 时去掉 $infinity$，$N >= 3$ 时要求 $q <= 2N/(N-2)$。对检验函数成立分部积分 $integral v partial_i phi = - integral partial_i v phi$；取在 $norm(x) <= R$ 上等于 1、在 $norm(x) >= 2R$ 上为零的光滑径向截断，并注意其导数为 $O(1/R)$，即可由局部结果得到全空间的结论。

二阶情形中，弱 Laplace 算子 $Delta u = op("tr")(D^2 u)$ 是 $W^(2,2)$ 到 $L^2$ 的有界算子，并满足 $norm(D^2 u)_(L^2) <= norm(Delta u)_(L^2)$；在 Fourier 变换下它对应乘子 $-4 pi^2 norm(xi)^2$。

#theorem[二阶 Rellich 不等式][设 $E$ 为 $n$ 维实内积空间，$n >= 5$。则每个 $u in W^(2,2)(E)$ 满足
$ integral_E frac(u(x)^2, norm(x)^4) dif x <= frac(16, n^2 (n-4)^2) integral_E (Delta u(x))^2 dif x , $
并且 $W^(2,2)(E) arrow.r.hook L^(2n/(n-4))(E)$。]

#proof[先对光滑紧支函数作带权分部积分，得到带小参数的正则化不等式，再令参数趋于零；嵌入结论由同一估计与一阶嵌入得到。维数限制是尖锐的：$n = 4$ 时存在满足 $phi(0) = 1$ 的光滑紧支函数使左端发散。]

在临界指数一侧，记 $2^* = 2n/(n-2)$，其共轭指数为 $q = 2n/(n+2)$。

#theorem[Riesz 逆算子][设 $n >= 3$。则存在有界线性算子 $(-Delta)^(-1) : L^q(bb(R)^n) -> D_0^(1,2)(bb(R)^n)$，由
$ lr(chevron.l (-Delta)^(-1) f, v chevron.r) = integral_(bb(R)^n) f v dif x $
唯一确定，且 $norm((-Delta)^(-1) f)_(D_0^(1,2)) <= S_(n,2) norm(f)_(L^q)$，其中 $S_(n,2)$ 是最佳 Sobolev 常数。它保持正性：$f >= 0$ 蕴含 $(-Delta)^(-1) f >= 0$，而 $f != 0$ 时后者几乎处处严格为正。]

#proof[临界 Sobolev 不等式给出 $D_0^(1,2) arrow.r.hook L^(2^*)$，与 $L^q$ 对偶即得泛函的连续性，再用 Hilbert 空间中的 Riesz 表示定理。]

更一般的 Riesz 核 $norm(x-y)^(alpha-n)$ 与多项式权 $(1+norm(y))^(-gamma)$ 的卷积在 $alpha < gamma$ 时可积，并满足增长界 $(1+norm(x))^(alpha-gamma)$，临界情形 $gamma = n$ 需再乘以 $1 + log(1+norm(x))$；对自身满足这种加权估计的非负函数，再迭代一次即可消去对数因子。一维的加权 Hardy 不等式
$ integral_0^infinity x^(-r-1) (integral_0^x h(y) dif y)^p dif x <= (p/r)^p integral_0^infinity x^(p-r-1) h(x)^p dif x $
及其迭代形式，与 Hilbert 积分不等式，属于同一类积分估计。

区域方面，开集 $Omega$ 满足线段条件，是指每个边界点附近存在一个非零方向，使闭包沿该方向的小位移仍落在 $Omega$ 内；此时对 $1 <= p < infinity$，全空间光滑紧支函数在 $Omega$ 上的限制在 $W^(1,p)(Omega)$ 中稠密。对有界星形域，Poincaré–Wirtinger 不等式 $norm(u - overline(u))_(L^p(Omega)) <= C norm(nabla u)_(L^p(Omega))$ 对 $W^(1,p)(Omega)$ 成立，常数只依赖区域的几何；它对无界域或不连通的有界域不成立。在单位球面上，零均值函数满足最佳 Poincaré 不等式 $integral norm(nabla_T f)^2 >= (n-1) integral f^2$，等号由线性函数取得。
