== 双侧维纳空间上的平稳 Ornstein–Uhlenbeck 过程与遍历性

设 $Omega$ 为在 $0$ 处取零的连续函数 $omega : bb(R) -> bb(R)$ 所成的空间，赋予由连续函数空间 $C(bb(R), bb(R))$ 的紧开拓扑诱导的拓扑。这一空间是后者的闭子空间，坐标求值 $(omega, t) mapsto omega(t)$ 联合连续；映射进入该空间可测当且仅当其与所有坐标求值复合后可测。

#definition[保增量的平移与双侧维纳测度][对 $t in bb(R)$，定义平移 $theta_t omega (s) = omega(s+t) - omega(t)$。由两条独立的标准布朗运动在原点拼接，得到 $Omega$ 上的概率测度 $bb(P)$，使其坐标过程 $t mapsto omega(t)$ 为高斯过程，协方差为 $frac(abs(s) + abs(t) - abs(s-t), 2)$，且增量 $omega(t) - omega(s)$ 服从方差为 $abs(t-s)$ 的中心高斯分布。]

平移给出 $bb(R)$ 在 $Omega$ 上的流：$theta_0$ 为恒等，$theta_(s+t) = theta_t compose theta_s$，且 $(t, omega) mapsto theta_t omega$ 联合连续并联合 Borel 可测。

#theorem[平移不变性与强混合][对每个 $t in bb(R)$，$theta_t$ 保持 $bb(P)$；当 $t != 0$ 时，$theta_t$ 关于 $bb(P)$ 强混合，从而遍历。]

#proof[测度不变性来自拼接测度的构造与增量的平稳性。强混合则由不相交时间区间上增量相互独立得到：把两个事件各自逼近由有限多个坐标增量生成的柱集，当平移量足够大时，两组增量落在不相交区间上，故乘积测度分解。由此立得非平凡平移的遍历性。]

考虑亚线性增长的路径所成的集合
$ W = lr(\{ omega in Omega | lim_(t -> plus.minus infinity) omega(t)/t = 0 \}) $
它是 Borel 集，对每个平移不变，并在 $bb(P)$ 下测度为 $1$。零路径属于 $W$，而线性路径 $t mapsto t$ 不属于 $W$，说明这一条件并非平凡。以 $W$ 取代 $Omega$，并把 $bb(P)$ 与 $theta_t$ 限制到 $W$ 上，所得概率空间与流分别记作 $bb(P)_W$ 与 $theta_t$；限制后的流仍保持测度，且关于 $bb(P)_W$ 强混合。

对 $omega in W$，亚线性增长蕴含全局线性界 $abs(omega(t)) <= C(1 + abs(t))$，因而对任意 $T$ 与任意 $r$，指数加权函数 $s mapsto e^r omega(r)$ 在半直线 $lr((-infinity, T])$ 上 Lebesgue 可积。

#definition[平稳 Ornstein–Uhlenbeck 变量][对 $omega in W$，定义
$ X(omega) = - integral_(-infinity)^0 e^r omega(r) dif r $
并令 $X_t(omega) = X(theta_t omega)$。]

映射 $X$ 是 Borel 可测的，在零路径上取零。

#theorem[路径积分的 Langevin 方程][对每个 $omega in W$ 与 $t in bb(R)$，
$ X_t(omega) - X(omega) + integral_0^t X_s(omega) dif s = omega(t) $
且 $t mapsto X_t(omega)$ 在 $bb(R)$ 上连续。]

#proof[将 $X(theta_t omega)$ 写成半直线表示
$ X(theta_t omega) = omega(t) - e^(-t) integral_(-infinity)^t e^u omega(u) dif u $
并与 $t=0$ 时的表达式相减，即得所求等式。连续性由被积函数在有限区间上的连续性与积分对端点的连续依赖给出。]

沿轨道还有若干增长性质：$X_t(omega)/t -> 0$ 当 $t -> +infinity$；对任意 $gamma > 0$ 有 $e^(-gamma t) abs(X_t(omega)) -> 0$；Cesaro 平均 $t^(-1) integral_0^t X_s(omega) dif s -> 0$。带阻尼的指数尾积分
$ s mapsto exp(c s + a X_s(omega) + b integral_s^0 X_r(omega) dif r) $
在每条半直线 $lr((-infinity, T])$ 上可积，并在平移下以多项式速率衰减，这些性质随后用于交换积分与极限。

#theorem[平稳高斯律与绝对矩][在 $bb(P)_W$ 下，$X$ 服从方差为 $1/2$ 的中心高斯分布；特别地 $X$ 可积，且 $bb(E)[abs(X)] = 1/sqrt(pi)$。]

#proof[$X$ 是布朗运动的线性泛函，故为高斯变量。由平移不变性，其分布不随时间改变；由 Langevin 方程取方差可得 $op("Var")(X) = 1/2$。绝对矩则由高斯密度直接积分得到。]

最后取出使双向 Cesaro 平均
$ t^(-1) integral_0^t abs(X_s(omega)) dif s -> 1/sqrt(pi) $
当 $t -> plus.minus infinity$ 同时成立的路径所成的集合 $E subset W$。它是 Borel 集，对每个平移严格不变，在 $bb(P)_W$ 下测度为 $1$；零路径不属于 $E$，说明这一要求确实排除了退化轨道。

#corollary[遍历的缓增路径空间][把测度与平移流限制到 $E$ 上，仍得到保持测度的连续流；该流及其时间反向流均遍历。对 $E$ 中的每个路径，$X_t(omega)$ 连续且满足 Langevin 方程，$abs(X_t)$ 的正向 Cesaro 平均收敛于 $1/sqrt(pi)$，而 $X_t$ 本身正向 Cesaro 平均收敛于 $0$。]

#proof[对几乎处处的路径应用平稳过程的双向 Birkhoff 遍历定理，$abs(X)$ 的时间平均收敛于其期望 $1/sqrt(pi)$；平移不变性保证 $E$ 的满测度性与严格不变性，限制到 $E$ 后遍历性由原流的强混合直接继承。]
