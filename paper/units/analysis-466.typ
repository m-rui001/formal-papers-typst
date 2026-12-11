== Z 变换与差分方程的稳定性

#definition[双边 Z 变换][设 $X : bb(Z) -> bb(C)$ 为复值序列。对 $z in bb(C)$，若级数 $sum_(n in bb(Z)) X(n) z^(-n)$ 绝对可和，则称 $X$ 在 $z$ 处 Z 可和，并定义其双边 Z 变换为
  $ cal(Z) X (z) = sum_(n in bb(Z)) X(n) z^(-n) . $]

有限支撑序列在每一点都可和。Z 变换对零序列、取负与数乘无条件地相容，并在可和序列上可加；单个脉冲 $a delta_k$ 的变换为 $a z^(-k)$，平移在 $z != 0$ 时保持可和性并给出相应的前移公式。

有限支撑的 $c : bb(Z) -> bb(C)$ 称为模板，它对序列的作用为
$ (c star X)(n) = sum_(k in op("supp") c) c(k) X(n + k) , $
其符号为 $sigma_c (z) = sum_(k in op("supp") c) c(k) z^k$。当 $z != 0$ 时模板作用保持 Z 可和性，于是 Z 变换把差分方程化为代数方程。

#theorem[差分方程的传递函数][设 $z != 0$，序列 $U$、$V$ 在 $z$ 处 Z 可和，且 $cal(Z) V (z) != 0$。若 $a star U = b star V$ 且 $sigma_a (z) != 0$，则
  $ frac(cal(Z) U (z), cal(Z) V (z)) = frac(sigma_b (z), sigma_a (z)) . $]

#proof[对两个模板分别应用 $cal(Z)(c star X)(z) = sigma_c (z) cal(Z) X (z)$，再除以非零因子即得。]

#theorem[因果几何模式][对 $a in bb(C)$，令 $g_a (n) = a^n$（$n >= 0$），$g_a (n) = 0$（$n < 0$）。设 $z != 0$，则 $g_a$ 在 $z$ 处 Z 可和当且仅当 $norm(a) < norm(z)$，此时
  $ cal(Z) g_a (z) = frac(z, z - a) . $
特别地，$norm(a) < 1$ 时 $g_a (n) -> 0$（$n -> infinity$）；而 $g_(-1)$ 在闭单位圆盘上处处不可和，其模恒为 $1$。]

#proof[可和性归结为几何级数 $sum_(n >= 0) (a / z)^n$ 的收敛性，求和即得闭式；边界情形由通项不趋于零得出。]

设 $E$ 是非平凡赋范域上的完备赋范向量空间。序列 $f : bb(N) -> E$ 称为指数有界的，若存在 $b_1, b_2 > 0$ 使 $norm(f(t)) <= b_1 b_2^t$。常数序列、多项式增长序列与移位二项式序列都是指数有界的，该性质对数乘、和以及有界映射的像封闭。

#definition[单边 Z 变换][设 $f : bb(N) -> E$，$z != 0$。其单边 Z 变换定义为
  $ cal(Z)_+ f (z) = sum_(t in bb(N)) z^(-t) f(t) . $
若 $norm(f(t)) <= b_1 b_2^t$ 且 $b_2 < norm(z)$，则该级数绝对收敛，并且
  $ norm(cal(Z)_+ f (z)) <= frac(b_1 norm(z), norm(z) - b_2) . $]

设 $m : E times F -> G$ 为双线性配对，因果卷积由 $(f star_m g)(t) = sum_(j=0)^t m(f(j), g(t-j))$ 给出。它与单位脉冲的卷积就是平移，并在 $m$ 有界时保持指数有界性。

#theorem[单边 Z 变换的卷积定理][设 $m$ 为连续双线性映射，$f$、$g$ 分别满足上界 $norm(f(t)) <= b_1 b_2^t$ 与 $norm(g(t)) <= c_1 c_2^t$，且 $b_2 < norm(z)$、$c_2 < norm(z)$。则
  $ cal(Z)_+ (f star_m g)(z) = m(cal(Z)_+ f (z), cal(Z)_+ g (z)) . $]

#proof[绝对收敛允许交换求和次序，令 $t = j + k$ 后二重级数分解为两个一维级数的乘积。]

单边 Z 变换对指数有界序列是线性的，并与连续线性映射及左乘交换。系数可由尾部恢复：
$ z^N (cal(Z)_+ f (z) - sum_(t=0)^(N-1) z^(-t) f(t)) -> f(N) quad (norm(z) -> infinity) . $
因此，若两个指数有界序列的变换在充分大的 $norm(z)$ 处相等，则二者相等；实变量情形只需它们在某个大于 $R$ 的实数上相等即可。

对二元序列 $X : bb(Z) times bb(Z) -> bb(C)$，二维双边 Z 变换定义为
$ cal(Z)_2 X (z_1, z_2) = sum_((m, n) in bb(Z)^2) X(m, n) z_1^(-m) z_2^(-n) , $
可和性仍按绝对收敛理解。有限支撑、单脉冲、平移与线性等性质与一维情形平行；并且 $z_1 != 0$ 时二维可和性蕴含每一行在 $z_2$ 处的一维可和性。

#theorem[二维可分分解][设 $X$ 在 $(z_1, z_2)$ 处二维 Z 可和，则
  $ cal(Z)_2 X (z_1, z_2) = sum_(m in bb(Z)) cal(Z) (n mapsto X(m, n)) (z_2) z_1^(-m) . $
若 $X_1$ 在 $z_1$ 处、$X_2$ 在 $z_2$ 处一维可和，则张量积 $(m, n) mapsto X_1(m) X_2(n)$ 二维可和，且
  $ cal(Z)_2 (X_1 times.o X_2) (z_1, z_2) = cal(Z) X_1 (z_1) cal(Z) X_2 (z_2) . $]

#proof[迭代求和由绝对收敛级数的重排得到，乘积公式则是分离变量的直接结果。]

二维有限模板 $C$ 的符号 $sigma_C (z_1, z_2) = sum_p C(p) z_1^(p_1) z_2^(p_2)$ 满足同样的卷积公式，故差分方程 $A star U = B star V$ 的传递函数为 $sigma_B / sigma_A$。若模板本身可分离，即 $C = c_1 times.o c_2$，则其符号分解为 $sigma_(c_1) (z_1) sigma_(c_2) (z_2)$，传递函数随之分解为两个一维有理函数的乘积。

最后取二维因果几何模式 $G_(a, b)(m, n) = g_a (m) g_b (n)$。它在 $(z_1, z_2)$ 处可和当且仅当 $norm(a) < norm(z_1)$ 且 $norm(b) < norm(z_2)$，此时变换为 $frac(z_1, z_1 - a) frac(z_2, z_2 - b)$。若 $norm(a), norm(b) < 1$，则它沿余有限集以及对角线都趋于零；反之，只要 $norm(z_1) <= 1$，模式 $G_(-1, b)$ 在任意非零的 $z_2$ 处都不可和，其水平切片也不衰减，说明双圆盘上的稳定性条件不可减弱。
