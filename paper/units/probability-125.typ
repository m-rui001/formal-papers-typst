== 随机过程的正则性、谱表示与极限

设 $(Omega, cal(F), mu)$ 为有限测度空间，$(cal(G)_n)$ 为 $cal(F)$ 的递降子 $sigma$-代数序列，并记 $cal(G)_infinity = inter.big_n cal(G)_n$。

#theorem[条件期望的向下收敛][对实 Banach 空间 $E$、$1 <= p < infinity$ 与 $f in L^p(mu; E)$，条件期望 $mu[f | cal(G)_n]$ 在 $L^p(mu; E)$ 中收敛于 $mu[f | cal(G)_infinity]$；当 $f$ Bochner 可积时，还有 $integral norm(mu[f | cal(G)_n] - mu[f | cal(G)_infinity]) dif mu -> 0$。]

证明用反向鞅收敛定理、收缩性与稠密性。若 $cal(G)_infinity$ 是 $mu$-平凡的，则极限为常数，概率测度情形下等于 $integral f dif mu$。两个有限测度限制到各 $cal(G)_n$ 所得的全变差距离，也向下收敛到限制在 $cal(G)_infinity$ 上的全变差距离。

实核 $K : T times T -> bb(R)$ 称为协方差核，如果对任意 $x_1, dots, x_m in T$，矩阵 $(K(x_i, x_j))_(i,j)$ 半正定。秩一核 $g(x)g(y)$、有限和、逐点可和的级数与沿滤子的逐点极限都仍是协方差核，而 $-g(x)g(y)$ 在 $g$ 非零时不是。

#definition[Laplace 混合协方差][设 $mu$ 是集中在 $[0, infinity)$ 上的有限测度。令 $c(tau) = c_infinity + integral_0^infinity e^(-a tau) dif mu(a)$，$r(tau) = integral_0^infinity a e^(-a tau) dif mu(a)$，分别称为平稳协方差函数与伴随的弛豫响应函数。]

对 $tau > 0$ 有涨落耗散关系 $r(tau) = -c'(tau)$。若 $mu$ 几乎处处满足 $a >= iota > 0$，则 $c(tau) - c_infinity$ 以 $e^(-iota tau)$ 的速率衰减；若一阶矩有限，则 $c$ 是 Lipschitz 的。核 $(s,t) mapsto c(abs(t-s))$ 是 $bb(R)$ 上的协方差核；谱测度取 $delta_0$ 时 $c$ 为常数，说明严格谱隙不可省。

分数布朗运动族的核同样由积分表示获得。令 $C_(H K)(s,t) = t^(2 H K) + s^(2 H K) - (t^(2H) + s^(2H))^K$，则 $0 < K <= 1$ 时它是 $bb(R)_(>=0)$ 上的协方差核，$C_(H 1)$ 恒为零而 $C_(1 2)$ 不是。

#theorem[三分数布朗运动的存在与光滑性][设 $0 < H <= 1$，$0 < K < 1$，则存在几乎必然连续、在每个紧区间上局部 Hölder 的三分数布朗运动；若只假定 $0 < H$ 与 $0 < K < 1$，则任一三分数布朗运动的样本轨道在 $(0, infinity)$ 上几乎必然为 $C^2$。]

#proof[半正定性来自表示 $C_(H K)(s,t) = integral_0^infinity (1 - e^(-u s^(2H)))(1 - e^(-u t^(2H))) u^(-(1+K)) dif u$；连续修正由下述准则得到，轨道可微性则把过程与其两个形式导数耦合成三维 Gauss 射流后逐分量应用同一准则。]

更高阶的情形由递推给出：$n$ 阶分数布朗运动的核由 $abs(t-s)^(2H)$ 减去 $n$ 项二项式修正构成，并满足把 $(n+1, H)$ 化为 $(n, H-1)$ 的二重积分递推。当 $n - 1 < H < n$ 时该核半正定，且存在样本轨道几乎必然为 $C^(n-1)$ 的过程；在 $(H, n) = (3/2, 1)$ 处半正定性失效。

#theorem[Kolmogorov–Chentsov 连续修正定理][设 $X$ 为取值于完备度量空间 $E$ 的过程，且存在 $p > 0$、$q > 1$、$M >= 0$ 使 $integral d(X_s, X_t)^p dif P <= M abs(t-s)^q$。则 $X$ 有几乎必然连续的修正；对每个 $0 < gamma < (q-1)/p$ 与 $T > 0$，该修正在 $[0, T]$ 上几乎必然是 $gamma$-Hölder 的。]

思路是二进链：相邻二进增量最大值的 $p$ 阶矩有显式上界，阈值 $2^(-gamma n)$ 处的尾概率级数可和，由 Borel–Cantelli 引理得到链的一致收敛与局部 Hölder 界。临界指数 $q = 1$ 失效：单位跳跃过程 $J_t(omega) = 1_(omega <= t)$ 满足 $q = 1$ 的条件，却没有几乎必然连续的修正。若指标集是 $d$ 维实赋范空间的紧子集，则条件改为 $q > d$ 与 $0 < gamma < (q-d)/p$，此时 Hölder 半范与上确界位移的 $p$ 阶矩都有显式界，并给出分布的紧性；$q = d$ 时两界均不成立。

两个过程互为修改，是指对每个时刻二者几乎必然相等。在可数指标集上，修改与不可区分等价；指标集可分、目标空间为 Hausdorff 且样本轨道几乎必然连续或右连续时仍然等价。互为修改的过程的有限维分布相同，且不需要底测度有限。对角尖峰过程 $X_t(omega) = 1_(omega = t)$ 是零过程的修改，却与零过程不同，说明可数性或轨道正则性不可省去。

随机时间 $tau$ 称为因果的，如果事件 $tau(omega) <= t$ 只依赖于轨道在 $lr(\{ s | s <= t \})$ 上的取值。在各纤维非空的预序指标集上，$tau$ 是停时，当且仅当各水平集可测且 $tau$ 因果；一步前瞻时间的水平集全可测却不因果，因而不是停时。

轨道的可微性可以用可数的有理差商刻画：在开区间上，连续函数满足一阶有理差商的一致 Cauchy 条件即为 $C^1$，同时满足一阶与二阶条件即为 $C^2$。相应事件可测，故具有相同路径分布的两个过程中，一个几乎必然为 $C^1$ 时另一个也如此。

谱表示从正交散射测度开始：它由线性等距的随机积分 $I : L^2(mu; bb(C)) -> L^2(Omega, P; bb(C))$ 给出，不交可测集的像互相正交，协方差为 $mu(Delta_1 inter Delta_2)$；稠密张成族与相同的 Gram 内积唯一确定这样的测度。

#theorem[Cramér–Rozanov 谱表示][设 $eta = (eta_u (n))$ 是 $q$ 维宽平稳复序列，相关矩阵 $R(tau)$ 的 $(u,v)$ 元为 $integral eta_u (tau) overline(eta_v (0)) dif P$。则 $R$ 是正定核，且存在集中在 $[0, 2 pi)$ 上的有限控制测度 $mu_u$ 与正交散射测度 $Phi_u$，使 $integral e^(i omega n) dif Phi_u (omega) = eta_u (n)$ 几乎处处成立；对任意可测集 $Delta_1, Delta_2$ 有 $integral Phi_u (Delta_1) overline(Phi_v (Delta_2)) dif P = F_(u v)(Delta_1 inter Delta_2)$，其中 $F_(u v)$ 是由 $eta_u plus.minus eta_v$ 的 Herglotz 测度极化得到的交叉谱分布。]

其依据是 Herglotz 定理与三角多项式的稠密性。

最后，在可数离散空间上，沿任意滤子的弱收敛等价于各单点质量的逐点收敛；在序列空间 $bb(N) -> alpha$ 上，它等价于有限前缀柱事件的概率收敛。边缘分布的收敛不够：交替公平硬币路径的律在每个时刻都是同一 Bernoulli 分布，却不弱收敛于任何概率测度。Ryll–Nardzewski 定理则断言：独立复系数幂级数的收敛半径几乎必然为 $1$ 时，若它以正概率不以单位圆为自然边界，则系数的随机性退化。
