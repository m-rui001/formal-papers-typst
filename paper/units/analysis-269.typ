== 阻尼行波、固支梁边值问题与分数阶初值问题

#definition[双稳态非线性][
设 $eta in (0,1)$。称 $f in C^1([0,1])$ 为具有不稳定阈值 $eta$ 的双稳态非线性，若它在 $[0,1]$ 中的零点恰为 $0$、$eta$、$1$，并且 $f'(0)<0$、$f'(eta)>0$、$f'(1)<0$。
]

于是 $f$ 在 $(0,eta)$ 上严格为负，在 $(eta,1)$ 上严格为正。三次 Allee 非线性 $u mapsto u(u-eta)(1-u)$ 是标准例子，并满足 $integral_0^1 u(u-eta)(1-u) dif u = (1-2eta)/12$。把 $f$ 在 $[0,1]$ 之外按端点处的一阶导数作仿射延拓，可得保持同样符号结构的整体 $C^1$ 函数。考虑阻尼二阶方程 $-u'' - c u' = f(u)$，它等价于平面向量场 $(u,v) mapsto (v,-c v - f(u))$。当 $f$ 全局 Lipschitz 时，该向量场也全局 Lipschitz，故整体解存在唯一，并在紧区间上连续依赖于初值与阻尼系数。令 $F(u) = integral_0^u f(s) dif s$，则机械能 $E(u,v) = v^2/2 + F(u)$ 沿解满足 $dif/(dif s) E(u(s),u'(s)) = -c (u'(s))^2$：$c>0$ 时能量严格递减，$c=0$ 时能量守恒。

#theorem[行波速度的符号][
设 $U$ 是 $-U'' - c U' = f(U)$ 的整体解，取值于 $(0,1)$，且 $U(s) -> 0$（$s -> -infinity$）、$U(s) -> 1$（$s -> +infinity$）。则 $c<0$ 当且仅当 $integral_0^1 f(u) dif u > 0$，而 $c>0$ 当且仅当 $integral_0^1 f(u) dif u < 0$。
]
#proof[
由 $s -> -infinity$ 时能量非正、$s -> +infinity$ 时能量趋于 $F(1) = integral_0^1 f$，再结合能量沿解的单调性即得。
]

例如对三次非线性，$U(s) = (1+exp(-s/sqrt 2))^(-1)$ 是波速 $c = sqrt 2 (eta - 1/2)$ 的精确行波。

#theorem[鞍点分支与阻尼比较][
设 $f$ 是全局 Lipschitz 的 Allee 型双稳态非线性，$c in bb(R)$ 任意。则存在不稳定鞍点分支 $u$，即 $u(s) -> 0$、$u'(s) -> 0$（$s -> -infinity$），且在充分小的 $s$ 处 $u>0$、$u'>0$；这样的分支在水平平移意义下唯一。记 $p(x) = u'(s)$，其中 $s$ 由 $u(s)=x$ 唯一确定，则 $p$ 满足 $p'(x) = -c - f(x)/p(x)$，且 $p(x)/x$ 在 $x -> 0^+$ 时趋于 $lambda^2 + c lambda + f'(0) = 0$ 的正根。若 $c_1 < c_2$，则在两条分支的公共上升段上有 $0 < p_2(x) < p_1(x)$，并且在 $(0,eta)$ 上一致地有 $abs(p_1(x)-p_2(x)) <= abs(c_1-c_2) x$。
]
#proof[
存在性与唯一性来自原点在相平面中的双曲鞍点结构；相速度方程由原方程消去时间变量得到，阻尼比较则由该一阶方程的逐点比较给出。
]

对偶变换 $(f,c,u) mapsto (-f(1-·),-c,1-u(-·))$ 把不稳定分支换成 $(1,0)$ 处的稳定分支。上述分支至少上升穿过整个 $(0,eta)$；对三次非线性，精确行波的相速度为 $x(1-x)/sqrt 2$。

四阶固支梁边值问题 $u^((4)) = phi$、$u(0)=u(1)=u'(0)=u'(1)=0$ 的 Green 函数为
$ G_0(t,s) = frac(1,6) cases(s^2 (1-t)^2 (3t - s - 2 t s) & "若" s <= t, t^2 (1-s)^2 (3s - t - 2 t s) & "若" s > t). $
记 $cal(G)_0 phi (t) = integral_0^1 G_0(t,s) phi(s) dif s$，并以 $G_1,G_2,G_3$ 表示它关于 $t$ 的各阶导数核。

#theorem[固支梁 Green 函数的精确界与边值问题][
$G_0$ 在 $[0,1]^2$ 上连续、非负，在内部严格为正，且关于 $(t,s)$ 对称、关于反射 $(t,s) mapsto (1-t,1-s)$ 不变；$G_0(t,s) <= 1/192$，并且 $integral_0^1 abs(G_0(t,s)) dif s <= 1/384$，等号在 $t = 1/2$ 处取得。对连续的 $phi$，$cal(G)_0 phi$ 是该边值问题的唯一经典解，且算子 $cal(G)_0$ 把 $C^n$ 提升为 $C^(n+4)$。
]
#proof[
正性与逐点界由显式表达式直接估计；精确的 $L^1$ 范数由 $integral_0^1 G_0(t,s) dif s = t^2(1-t)^2/24$ 取极大得到。解的刻画由 Green 函数表示与四重分部积分给出。
]

复合梯形求积对 $cal(G)_0$、$cal(G)_1$、$cal(G)_2$ 给出显式常数的 $O(N^(-2))$ 一致误差估计；对在对角线上有跳跃的 $G_3$，改用中点平均核可在内节点上得到 $O(N^(-2))$，而在端点处只有 $O(N^(-1))$，且误差 $1/(4N)$ 是精确的。

设 $E$ 为实 Banach 空间，$0 < m <= 1$。对 $f:[a,b] -> E$，令
$ D^m_(a^+) f(t) = frac(1,Gamma(1-m)) dif/(dif t) integral_a^t (t-s)^(-m) (f(s)-f(a)) dif s, $
并约定 $m=1$ 时它就是 $f'(t)$。在 $C^1$ 函数上，这一正则化导数与经典 Caputo 导数一致，并满足幂函数法则 $D^m_(a^+)(s-a)^beta = frac(Gamma(beta+1),Gamma(beta-m+1))(t-a)^(beta-m)$；连续线性映射与它交换。

#theorem[Volterra 等价与 Mittag-Leffler 比较][
设 $F$ 连续。则 $x$ 是初值问题 $D^m_(t_0^+) x(t) = F(t,x(t))$、$x(t_0)=x_0$ 在 $[t_0,T]$ 上的连续解，当且仅当
$ x(t) = x_0 + frac(1,Gamma(m)) integral_(t_0)^t (t-s)^(m-1) F(s,x(s)) dif s. $
在标量情形，若 $F(t) <= -lambda u(t)+mu$ 且 $lambda != 0$，则
$ u(t) <= (u(t_0)-mu/lambda) E_m(-lambda (t-t_0)^m) + mu/lambda, $
反向不等式以及逻辑斯蒂型上界同理。又若 $D^m_(t_0^+) x = x g(t)$、$g >= -K$ 且 $x(t_0)>0$，则 $x(t) >= x(t_0) E_m(-K(t-t_0)^m) > 0$。
]
#proof[
Volterra 等价由 Riemann–Liouville 积分的半群性质反演得到；比较原理利用核 $w^(m-1) E_(m,m)(-b w^m)$ 的正性及其尾积分 $integral_R^infinity w^(m-1) E_(m,m)(-b w^m) dif w = E_m(-b R^m)/b$。
]

在自治情形，扇形线性化判据表明：若线性化的谱与不稳定扇形 $lr(\{ abs(arg lambda) < m pi/2 \})$ 不相交，则平衡点局部渐近稳定；若谱落入该扇形内部，则平衡点不稳定。Hankel 围道变形给出不稳定扇形内 $E_m(mu r^m)$ 与 $r^(m-1) E_(m,m)(mu r^m)$ 的指数增长，增长率由 $op("Re")(mu^(1/m))$ 决定。

最后考虑分段光滑向量场。设 $F_1$、$F_2$ 分别作用于切换函数 $H$ 的两侧，李导数为 $L_F H(x) = D H(x)(F(x))$。在切换流形上，$L_F H != 0$ 刻画横截穿越；$L_F H = 0$ 而二阶李导数非零刻画非退化二次切触，此时恰为可见或不可见之一，且 $H mapsto -H$ 交换二者；沿 Filippov 滑动向量场，$L_F H$ 恒为零。设边界平衡分岔发生于 $(x^*,mu^*)$，记 $N$ 为可逆的 Jacobi 矩阵，$M = partial_mu F_1$，$C = D H$，$D = partial_mu H$，$E = F_2 - F_1$，均在分岔点取值。一阶线性化给出正则平衡的位移 $-(mu-mu^*) N^(-1) M$、容许性标量 $lambda_1 = (D - C^T N^(-1) M)(mu-mu^*)$，以及伪平衡的凸组合权重 $alpha_P = lambda_1/(C^T N^(-1) E)$。

#theorem[线性化边界平衡分岔的二分][
设 $sigma = -1$（取正侧）或 $sigma = 1$（取负侧）。若 $C^T N^(-1) E != 0$，则 $lambda_1 = (C^T N^(-1) E) alpha_P$。当 $sigma C^T N^(-1) E > 0$ 时，对每个 $mu != mu^*$ 恰有一条分支存留：$alpha_P<0$ 时正则平衡容许，$alpha_P>0$ 时正则平衡虚拟而由伪平衡替代。当 $sigma C^T N^(-1) E < 0$ 时，两条分支出现在同一侧，另一侧则都不容许。
]
#proof[
两个一阶方程组分别唯一可解，代入即得恒等式；分支的存留与消失由 $lambda_1$ 与 $alpha_P$ 的符号决定。
]

退化情形 $C^T N^(-1) E = 0$ 有实例表明一阶线性化不足以判定分岔类型。
