== 无零点多项式的对数逼近与 Denjoy–Wolff 映射的极值双曲速率

设 $I subset.eq bb(C)$ 为实单位区间 $[0, 1]$ 在复平面中的像。对 $delta > 0$，记
$ U_delta = lr(\{ z in bb(C) | d(z, I) < delta \}) $
为 $I$ 的开邻域。点 $z$ 到 $I$ 的最近点恰为 $min(max("Re" z, 0), 1)$，因此 $d(z, I) <= r$ 蕴含 $norm(z) <= 1 + r$。集合 $U_delta$ 是开凸集，当 $delta > 0$ 时单连通，并且随 $delta$ 单调增大；这些是把多项式的零点排除在外所需的全部几何条件。

#definition[保角多项式][
对每个 $delta > 0$，存在有理系数多项式 $phi_delta in bb(Q)[X]$、目标点 $w_0(delta) in (0, 1)$、次数界 $D(delta) >= 2$ 以及尺度参数 $S(delta)$，使得 $phi_delta(0) = 0$，$phi_delta(w_0(delta)) = 1$，$op("deg") phi_delta <= D(delta)$，并且
$ phi_delta lr(\{ w in bb(C) | norm(w) <= 1 \}) subset.eq U_delta . $
]

#proof[由单位圆盘到 $U_delta$ 的保角映射的有理多项式逼近及其径向压缩得到；次数界 $D(delta)$ 关于 $1/delta$ 指数增长，而 $1 - w_0(delta)$ 由 $S(delta)$ 控制。]

#theorem[无零点多项式的对数逼近][
设 $g in bb(C)[X]$ 的次数不超过 $n$，$g(0) = 1$，且 $g$ 在 $U_delta$ 上无零点。则存在 $U_delta$ 上满足 $L(0) = 0$ 与 $exp(L(w)) = g(w)$ 的全纯对数分支 $L$、只依赖于 $n$、$delta$、$epsilon$ 的截断阶 $K$，以及关于前 $K$ 个系数的有理系数多元多项式 $P_(K, delta)$，使得
$ norm(L(1) - P_(K, delta)(g_1, dots, g_K)) <= epsilon . $
]

#proof[把 $g$ 与保角多项式复合后在单位圆盘上展开对数幂级数并截断；截断阶的量级为 $exp(O(1/delta)) (1 + log(n / min(epsilon, 1)))$，误差由尾部估计给出。]

用 $g$ 在 $0$ 处的各阶导数值代替系数，可得同一逼近的导数变量版本；对实系数多项式 $p$ 作特例化，则得到 $p(1) > 0$ 以及 $P_(K, delta)$ 对 $log p(1)$ 的逼近。反之，若只要求多项式在 $[0, 1]$ 上严格为正而不在其复邻域上无零点，则任何只依赖前 $K$ 个系数的 $K$ 元多项式都无法在所有这类多项式上一致逼近 $log p(1)$。

以下设 $bb(H)$ 为上半平面。对 $c > 0$，记无穷远处的非切向扇形
$ S_c = lr(\{ w in bb(H) | abs("Re" w) < c "Im" w \}) . $
在旋转 Cayley 变换 $z |-> I (tau + z) / (tau - z)$（$norm(tau) = 1$）下，$S_c$ 中趋于无穷的极限与 $tau$ 处 Stolz 区域内的非切向极限相互对应。由此得到上半平面自同构在无穷远处的刚性：若一个双全纯自同构把 $bb(H)$ 中余有界的部分仍送到余有界集，则它必为 $w |-> a w + b$，其中 $a > 0$，$b in bb(R)$；圆盘到上半平面的对应结论给出 $psi(z) = a I (tau + z) / (tau - z) + b$。

#definition[双曲圆盘映射与极值双曲速率][
设 $g$ 为单位圆盘的全纯自映射，在圆盘内无不动点，其 Denjoy–Wolff 点 $tau$ 位于单位圆周上，角导数 $alpha in (0, 1)$；称这样的 $g$ 为双曲圆盘映射。更一般地，设 $Omega$ 为双曲域，记 $g^([n])$ 为第 $n$ 次迭代。称 $g$ 在 $Omega$ 上以乘子 $alpha$ 达到极值双曲速率，若存在 $z, w in Omega$ 与常数 $C$，使
$ abs(d_Omega (g^([n]) z, w) - n log(1 / alpha)) <= C quad (n in bb(N)) . $
]

该条件与基点和初始点的选取无关，并在双全纯共轭下保持；在 $bb(H)$ 上，域双曲距离就是 Poincaré 度量。对双曲圆盘映射，每条正向轨道从某一步起始终落在 $tau$ 处的同一个 Stolz 区域内，因而迭代是非切向收敛的。

#theorem[迭代轨道上的定量速率][
设 $g$ 为单位圆盘的全纯自映射。

+ 若 $g$ 为双抛物型，则对任意 $z, w$ 有 $d(g^([n]) z, g^([n]) w) -> 0$，且步长 $d(g^([n+1]) z, g^([n]) z) -> 0$；非自同构的椭圆型映射同样具有前一条压缩性质。
+ 若 $g$ 在单位圆周上一点 $p$ 处的边界角导数 $delta$ 满足 $0 <= delta < 1$，则对每个 $z$ 级数 $sum_n (1 - norm(g^([n]) z))$ 收敛；特别地，双曲型映射具有满足 $0 < delta < 1$ 的边界 Denjoy–Wolff 点，因而属于这种情形。
+ 若某条轨道的步长最终满足 $2 d(g^([n+1]) z_0, g^([n]) z_0) <= 1 / n + C / n^r$，其中 $r > 1$，则双曲距离至多对数增长，$1 - norm(g^([n]) z)$ 具有反线性下界，而级数 $sum_n (1 - norm(g^([n]) z))$ 发散。
]

#proof[成对双曲距离的单调下降来自 Schwarz–Pick 引理；各条结论分别由各类 Cowen 模型下的双曲度量渐近、角导数给出的 Julia 极限圆收缩，以及步长与径向距离之间的比较得到。]

圆盘的 Poisson 核 $P_z(zeta)$ 满足精确的 Möbius 比值恒等式，并由此得到双曲 Harnack 下界 $exp(- 2 d(z, w)) P_w(zeta) <= P_z(zeta)$ 与逐点振荡估计 $abs(P_z(zeta) - P_w(zeta)) <= (exp(2 d(z, w)) - 1) P_w(zeta)$。对绝对值不超过 $M$ 的边界函数积分，Poisson 积分的振荡被 $M (exp(2 d(z, w)) - 1)$ 控制。因此，若 $u$ 是 $g$-不变的有界 Poisson 积分，且成对双曲距离趋于零，则 $u(z) = u(w)$；特别地，双抛物型映射的不变有界 Poisson 积分必为常数。

现设 $f$ 为 $bb(H)$ 的全纯自映射，$lambda > 1$，并且 $f(w) / w$ 在每个扇形 $S_c$ 中非切向地趋于 $lambda$。作为 Pick 函数，$f$ 有唯一的 Nevanlinna 表示，其线性系数为 $lambda$、测度 $mu$ 有限。相应的虚部恒等式给出 Julia 型估计 $lambda "Im" w <= "Im" f(w)$，从而每条正向轨道在 $bb(H)$ 中趋于无穷，且沿轨道的虚部比趋于 $lambda$。

#theorem[极值双曲速率的判据][
在上述假设下，以下三条等价：

+ $f$ 在 $bb(H)$ 上以乘子 $lambda$ 达到极值双曲速率；
+ Nevanlinna 测度满足 $integral log(1 + abs(t)) dif mu < infinity$；
+ $f$ 的任一全纯 Koenigs 线性化 $H$，即满足 $H(f(w)) = lambda H(w)$ 的映射 $H : bb(H) -> bb(H)$，在每个扇形中满足 $H(w) / w -> 1$。
]

#proof[由对数可积性构造归一化线性化 $Psi(w) = lim_(n -> infinity) f^([n])(w) / lambda^n$，再在扇形上作局部全纯反演并比较 Poincaré 距离；反向则由沿扇形轨道的距离增长与 $H$ 的渐近行为推出。]

圆盘版本给出对应的刻画：若 $g$ 是以 $tau$ 为 Denjoy–Wolff 点、乘子为 $alpha$ 的双曲圆盘映射，$h$ 是满足 $h(g(z)) = alpha^(-1) h(z)$ 的全纯线性化，则 $g$ 达到极值双曲速率当且仅当 $h$ 在 $tau$ 处具有相应的非切向渐近行为。

#example[达到与未达到极值速率的映射][
双曲 Möbius 自同构 $z |-> (1 + 3 z) / (3 + z)$ 以 $tau = 1$ 为 Denjoy–Wolff 点、乘子 $alpha = 1 / 2$，并达到极值双曲速率；上半平面的伸缩 $w |-> 2 w$ 以恒等映射为线性化，同样达到极值速率。反之，抛物平移 $w |-> w + 1$ 不具有 $n log 2 + O(1)$ 形式的极值增长。
]
