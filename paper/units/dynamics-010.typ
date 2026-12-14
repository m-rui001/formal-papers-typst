== 分布式时滞与离散稳定性

设 $E$ 为实巴拿赫空间。一个 Borel 可测函数 $K: bb(R) -> bb(R)$ 若在 $(-infinity,0)$ 上恒为零、在 $[0,infinity)$ 上非负且可积，则称为时滞核。对过去有定义的轨线 $x$，定义分布式记忆
$ (cal(M)_K x)(t) = integral_0^infinity K(tau) x(t - tau) dif tau . $
给定 $N,m >= 1$ 与 $T > 0$，阶为 $m$ 的 Erlang 核为
$ K_m^((N,T))(tau) = cases(frac(N^m, (m - 1)! T^m) tau^(m - 1) e^(-N tau / T) & "若" tau >= 0, 0 & "若" tau < 0) . $
#definition[时滞核与 Erlang 核][上述 $cal(M)_K$ 与 $K_m^((N,T))$ 分别给出分布式记忆和 Erlang 分布式时滞核。Erlang 核的均值、方差和相对宽度依次为 $m T / N$、$m T^2 / N^2$ 与 $1 / sqrt(m)$。]

#theorem[Erlang 渐近与线性链技巧][每个 $K_m^((N,T))$ 是形状 $m$、速率 $N/T$ 的 Gamma 密度；若 $m_N / N -> r$，则相应核弱收敛于 $r$ 处的狄拉克质量。终阶 $m = N$ 时，对过去有界的 $C^2$ 轨线 $x$ 有
$ (cal(M)_(K_N^((N,T))) x)(t) -> x(t - T), quad N ( (cal(M)_(K_N^((N,T))) x)(t) - x(t - T) ) -> frac(T^2, 2) x''(t - T). $
另一方面，若 $y_0$ 连续且各 $y_j$ 过去有界，则 $y_j = cal(M)_(K_j^((N,T))) y_0$（$1 <= j <= N$）当且仅当它们满足链式方程
$ y_(j+1)' = frac(N, T) (y_j - y_(j+1)), quad 0 <= j < N. $
这就是线性链技巧。]

#theorem[测度分布式线性时滞方程][考虑
$ u'(t) = alpha integral u(t - tau) dif mu(tau), quad t >= 0, quad u(t) = phi(t) quad (t <= 0). $
当 $mu$ 支撑于 $[0,infinity)$ 且 $phi$ 在 $(-infinity,0]$ 上连续有界时，或当 $mu$ 支撑于某个 $[0,R]$ 且 $phi$ 连续时，方程存在唯一全局解。若 $mu$ 为概率测度且 $norm(phi(s)) <= C$，则解满足延迟一致的指数增长界 $norm(u(t)) <= C e^(abs(alpha) t)$。常值初值 $c$ 下，对 $s > abs(alpha)$，函数 $t |-> e^(-s t) u_mu(t)$ 在 $(0,infinity)$ 上可积，其半线拉普拉斯变换由延迟矩生成积分 $m_s(mu) = integral e^(-s tau) dif mu(tau)$ 的预解式显式给出；常时滞与测度分布两种情形的一致性可由狄拉克测度刻画。]

现在转向离散动力系统。设 $V$ 为有限维实向量空间，$L$ 为其上的线性自映射，考察复化谱 $sigma_bb(C)(L_bb(C))$。若谱全在开单位圆盘内，称 $L$ 为离散吸引；若谱不交单位圆，称为双曲；若同时含模小于 $1$ 和大于 $1$ 的谱值，称为鞍；若含模等于 $1$ 的谱值，称为非双曲。非平凡空间上的线性自映射由这四类穷尽；矩阵情形下复化谱即特征多项式之根，并具有相似不变性、共轭对称性及分块上三角可加性。雅可比矩阵给出固定点的相应分类。

#theorem[离散 LaSalle 不变原理][设 $K$ 紧，$f(K) subset K$，$x_0 in K$，而 $f$ 与连续函数 $V$ 在 $K$ 上满足 $V(f(x)) <= V(x)$。则离散 $omega$ 极限集 $omega_f(x_0)$ 非空、紧且完全不变，$V$ 在 $omega_f(x_0)$ 上为常数，并且
$ omega_f(x_0) subset \{ y in K | forall k in bb(N), V(f^k(y)) = V(y) \} . $
在伪度量空间中，轨道到上述最大前向不变零耗散集的距离趋于零；若该集含于单点 $x^*$，则 $f^k(x_0) -> x^*$。]

#theorem[离散局部稳定性与收敛][对 $2 times 2$ 实矩阵 $A$，线性映射为离散吸引当且仅当
$ 0 < 1 + op("tr") A + op("det") A, quad 0 < 1 - op("tr") A + op("det") A, quad op("det") A < 1. $
这是二次 Jury 判据的矩阵形式：复根全在单位圆内当且仅当 $1 + B + C > 0$、$1 - B + C > 0$ 且 $C < 1$。更一般地，$C^1$ 固定点若其导子为离散吸引，则局部指数稳定；当导子算子范数小于 $1$ 时可直接取收缩球，而一般吸引导子经 Stein 重范数化后同样得到局部指数稳定。若导子的复化谱在单位圆内，则迭代局部 $R$-线性收敛：任意 $r$ 大于谱半径时可有 $O(r^k)$ 估计；$C^2$ 且雅可比可对角化时达到精确谱半径率，非对角 Jordan 块则一般只保证任意较慢的几何率。连续时间线性化的 Hurwitz 谱在显式欧拉离散化下给出一致步长上界：对特征值 $mu$ 要求 $h < abs(Re mu)^(-1) dot frac(2, 1 + (Im mu / Re mu)^2)$。]

#theorem[三次 Schur 稳定三角][多项式 $P(z) = z^3 - t z^2 + s z - d$ 的所有复根严格位于开单位圆盘内，当且仅当 $abs(d) < 1$ 且 $(t,s)$ 位于由
$ s = t + d - 1, quad s = -t - d - 1, quad s = d (t - d) + 1 $
围成的开三角内；三条边界依次对应鞍结、倍周期与 Neimark--Sacker 分岔。对 $3 times 3$ 实矩阵 $M$，取 $t = op("tr") M$、$s$ 为其二阶主余子式之和、$d = op("det") M$，即得矩阵及其离散线性化的吸引判据。在开三角之外，乘子按五个区域分类，四个鞍区中的线性映射均为离散鞍。]

最后，离散扰动系统 $x_(k+1) = f(x_k,w_k)$ 的区域输入—状态稳定由比较函数刻画：存在 $beta in cal(K)cal(L)$ 与 $gamma in cal(K)$，使轨道满足
$ norm(x_k) <= beta(norm(x_0), k) + gamma( sup_(i < k) norm(w_i) ) . $
严格类 $cal(K)cal(L)$ 由 Sontag 复合给出，并支配任意普通类 $cal(K)cal(L)$ 函数；Khalil 径向包络把正定连续函数夹在类 $cal(K)$ 函数之间。若存在满足夹逼条件与单步耗散不等式的输入—状态稳定李雅普诺夫函数，则系统为离散输入—状态稳定；这一判据在区域与全局两种形式下均成立，且对线性收缩与不稳定标量系统分别给出非空性与锐性例证。
