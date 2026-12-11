== Stern 二项序列、有理数树与临界线二阶矩

#definition[Stern 二项序列][设 $f : bb(N) -> bb(N)$ 满足 $f(0) = 0$、$f(1) = 1$，以及对一切 $n >= 1$ 有
$ f(2n) = f(n), quad f(2n+1) = f(n) + f(n+1) $.
称 $f$ 为 Stern 二项序列，其取值依次为 $0, 1, 1, 2, 1, 3, 2, 3, dots$。]

设 $M$ 为加法交换幺半群。从一对端点 $a, b$ 出发，反复在相邻两项之间插入它们的和，得到第 $n$ 个广义 Stern 行；由 $(0, 1)$ 出发所得第 $n$ 行的前 $2^n + 1$ 项恰为 $f(0), dots, f(2^n)$，而且每插入一步，前一行仍是新行的前缀。

#theorem[Stern 序列的基本性质][对一切 $k$ 与 $n <= 2^k$，
$ f(2^k + n) = f(2^k - n) + f(n) $.
此外 $f(2^k) = 1$，$f(n) > 0$ 当且仅当 $n >= 1$，并且 $op("gcd")(f(n), f(n+1)) = 1$。]

#proof[对 $n$ 作归纳，并按 $n$ 的奇偶性使用递归式即可得到反射加法恒等式；互素性同样由 $f(2n) = f(n)$ 与 $f(2n+1) = f(n) + f(n+1)$ 归纳得出。]

#theorem[Calkin–Wilf 树][从根 $(1, 1)$ 出发，令左子节点为 $(a, b) mapsto (a, a+b)$，右子节点为 $(a, b) mapsto (a+b, b)$。则二叉树的路径与互素的正整数对一一对应，相应的商 $a / b$ 不重复地给出全部正有理数。按广度优先次序编号，第 $k$ 个节点为 $(f(k), f(k+1))$，故 $k mapsto f(k) / f(k+1)$ 是正整数集到正有理数集的双射。]

#proof[逆映射由欧几里得减法给出：若 $a < b$ 则退回 $(a, b-a)$ 并加一个左步，若 $a > b$ 则退回 $(a-b, b)$ 并加一个右步；终止性由 $a+b$ 的严格下降保证。]

第 $k$ 层的 $2^k$ 个商之和为 $(3 dot 2^k - 1) / 2$，故其平均值趋于 $3 / 2$；把该层反序则恰好交换每个有序对的两个坐标。

#theorem[非负幺模矩阵的自由幺半群][令 $"SL"_2(bb(N)_0)$ 为行列式为 $1$ 的非负整数 $2 times 2$ 矩阵所成的幺半群。则
$ S = mat(delim: "(", 1, 0; 1, 1), quad T = mat(delim: "(", 1, 1; 0, 1) $
生成它，且生成是自由的：$S$、$T$ 上的自由幺半群同构于 $"SL"_2(bb(N)_0)$。]

#proof[每个非单位元恰以 $S$、$T$ 之一为左因子，且二者不会同时出现；沿此二分法递归即得分解的存在性与唯一性。]

上述生成元正是 Stern–Brocot 剪切矩阵 $L$ 与 $R$。它们满足 $L^m = mat(delim: "(", 1, m; 0, 1)$，行列式为 $1$，在特征 $p$ 的环中 $L^p = I$；把行向量 $(0, 1)$ 右乘 $n$ 位二进制字所对应的矩阵乘积，所得相邻两项恰为 $(f(k), f(k+1))$。以 Farey 括号 $((0, 1), (1, 0))$ 为根，在两端点之间取中项并按左右分支替换端点，即得 Stern–Brocot 树；其顶点与正有理数一一对应，所得图同构于二叉树，因而是树。经 $q mapsto q / (1+q)$ 搬运到单位区间后，各层的相邻两项互为 Farey 邻元。经典 Farey 序列 $cal(F)(n)$ 也可递归构造：在相邻两项分母之和不超过 $n$ 时插入中项，所得严格递增列表与按定义排序的 $n$ 阶 Farey 序列完全相同。

#definition[临界线二阶矩][记
$ M(T) = integral_0^T abs(zeta(1/2 + i t))^2 dif t, quad L(delta) = integral_0^infinity abs(zeta(1/2 + i t))^2 e^(-delta t) dif t, $
并令 $H(T) = T log T + (2 gamma - 1 - log(2 pi)) T$，$A(u) = u log u + (gamma - log(2 pi)) u$。]

在临界线上有初等线性界 $abs(zeta(1/2 + i t)) <= 6 (1 + abs(t))$，$M$ 在 $[0, infinity)$ 上严格递增；对 $delta > 0$ 上述 Laplace 积分收敛，$L$ 可微，其导数为 $- integral_0^infinity t abs(zeta(1/2 + i t))^2 e^(-delta t) dif t$，左右割线斜率分别给出它的下界与上界。

#theorem[Balasubramanian 定理][对每个 $delta > 0$，
$ M(T) = H(T) + O(T^(1/3 + delta)) quad (T -> infinity) $.]

#proof[用高斯–Mellin 截断把 $abs(zeta(1/2 + i t))^2$ 分解为对角项与非对角项：对角项经竖直围道移动给出 $log t + 2 gamma - log(2 pi)$，非对角项经分部积分与 van der Corput 估计得到次凸界，最后用高斯窗平滑并优化过渡尺度。]

特别地，$M(T) = H(T) + O(T^(1/2) log T)$，这就是 Hardy–Littlewood–Ingham 公式，并且 $M(T) tilde.eq T log T$。

#corollary[Good 的 Ω 定理][误差项 $E(T) = M(T) - H(T)$ 满足 $E(T) = Omega(T^(1/4))$：存在 $c > 0$，使 $abs(E(T)) >= c T^(1/4)$ 对任意大的 $T$ 成立。因此对任何 $theta < 1/4$，$E(T)$ 都不是 $O(T^theta)$。]

Laplace 侧的对应结论是 Kober–Atkinson 渐近式：存在实常数 $c_0$，使 $L(delta)$ 在 $delta -> 0^+$ 时以 $A(1/delta)$ 型的项为主项展开；对其求导可得
$ integral_0^infinity t abs(zeta(1/2 + i t))^2 e^(-delta t) dif t = frac(1 + gamma - log(2 pi delta), delta^2) + O(delta^(-1) log(1/delta)) $。
取容许的截断函数 $mu$（例如 $mu(y) = 8 y log y$）并令 $F_mu(x) = integral_0^(mu(x)) abs(zeta(1/2 + i t))^2 e^(-(2/x) t) dif t$，方程 $F_mu(2 phi_1(T)) = M(T)$ 唯一确定 Moser 的 Jacob 梯 $phi_1$。于是
$ M(T) = phi_1(T) log phi_1(T) + (gamma - log(2 pi)) phi_1(T) + c_0 + O(frac(log T, T)) $，
从而 $T - phi_1(T) tilde.eq (1 - gamma) frac(T, log T)$。其逆迭代 $phi_1^(-k)(T)$ 仍与 $T$ 渐近等价，而相邻两段上的积分满足 $integral_(phi_1^(-(r-1))(T))^(phi_1^(-r)(T)) abs(zeta(1/2 + i t))^2 dif t tilde.eq (1 - gamma) T$。
