== Stiefel 流形、Loewner 序与对数行列式散度

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$iota, kappa$ 为有限指标集，$A^H$ 表示矩阵 $A$ 的共轭转置。

#definition[Stiefel 集与 $k$-数值域][
Stiefel 集是列标准正交的 $iota times kappa$ 矩阵全体：
$ "St"(iota, kappa) = lr(\{ U | U^H U = 1 \}) $。
给定 Hermite 矩阵 $B$，$B$-加权 Stiefel 集由满足 $X^H B X = 1$ 的矩阵组成；再给定子空间 $S subset bb(C)^iota$，子空间限制的加权 Stiefel 集由列落在 $S$ 中且满足同一等式的矩阵组成。对 $k = |kappa|$，矩阵 $A$ 的 $k$-数值域是
$ W_k(A) = lr(\{ op("tr")(U^H A U) | U in "St"(iota, kappa) \}) $，
加权与子空间限制的 $k$-数值域以相应的矩阵族代替 "St"。
]

当 $B$ 正定时，左乘 $B^(1/2)$ 与 $B^(-1/2)$ 给出 "St" 与加权 Stiefel 集之间的同胚，加权 Stiefel 集因而是闭的、紧的，在复数情形下还是路径连通的；它非空当且仅当 $k$ 不超过 $iota$ 的大小，且其中每个矩阵满足 $norm(X)^2 <= k / lambda_"min"(B)$。对子空间限制的情形，取 $S$ 的任一标准正交框架 $V$ 并作压缩 $Y arrow.r.bar V Y$，即可把问题化归为 $S$ 上的矩阵 $V^H A V$。若 $U_0$ 是 $U arrow.r.bar abs(op("tr")(U^H A U))$ 在 "St" 上的局部极值点，则一阶变分条件成立，并由此得到 $A$ 沿 $U_0$ 的 Hermite 块对角化；加权与子空间限制的情形有相应的结论。

#theorem[Ky Fan 变分原理][
设 $M$ 为 $n$ 阶 Hermite 矩阵，特征值按降序排列为 $lambda_1 >= dots >= lambda_n$。若 $k <= n$ 且 $U^H U = 1$，则
$ sum_(i=n-k+1)^n lambda_i <= op("tr")(U^H M U) <= sum_(i=1)^k lambda_i $，
且两端都能取到。等号成立当且仅当 $U$ 的列空间是 $M$-不变的，且 $U^H M U$ 的特征值恰为相应的 $k$ 个极端特征值；若第 $k$ 与第 $k+1$ 个特征值之间有严格间隙，则取等框架在右乘酉矩阵的意义下唯一。
]
#proof[
把 $M$ 酉对角化并将 $U$ 的列按特征子空间展开，压缩矩阵的迹是特征值的凸组合；取极端特征向量即达到界，等号条件由逐项比较得到。
]

对 Hermite 矩阵对 $(A, B)$，若 $B$ 正定并令 $N = B^(-1/2) A B^(-1/2)$，则 $X^H A X = (B^(1/2) X)^H N (B^(1/2) X)$，而 $X^H B X = 1$ 等价于 $(B^(1/2) X)^H (B^(1/2) X) = 1$。于是 $B$-正交框架上的 Ky Fan 原理恰好对应于 $N$ 的普通 Ky Fan 原理。

#theorem[Berger 凸性定理][
实矩阵的 $k$-数值域是 $bb(R)$ 中的凸集。若 $B$ 正定，则加权 $k$-数值域以及子空间限制的加权 $k$-数值域也是凸集。
]
#proof[
考察方向支撑函数 $h(theta) = sup_(z in W_k(A)) op("Re")(e^(-i theta) z)$，把它写成旋转 Hermite 铅笔 $e^(-i theta) A + e^(i theta) A^H$ 的 Ky Fan 极值问题，再用凸集由其支撑函数刻画。
]

对位于第一象限的紧凸集 $K$，其最小范数点 $z_0$ 的辐角 $theta_1 in (0, pi/2)$ 使方向反支撑函数在 $[0, pi/2]$ 上取得最大值 $norm(z_0)$；代入 $K = W_k(A)$ 及其加权变体，即得最小范数的 minimax 定理。

以下设矩阵均为正定。二次分式型 $cal(Q)(X, Y) = X^H Y^(-1) X$ 满足分块 Schur 刻画：$mat(delim: "(", Y, X; X^H, Z)$ 半正定当且仅当 $cal(Q)(X, Y) <= Z$。由此得到 Kiefer 次可加性
$ cal(Q)(sum_i X_i, sum_i Y_i) <= sum_i cal(Q)(X_i, Y_i) $
以及 $cal(Q)$ 关于 $(X, Y)$ 的联合 Loewner 凸性。求逆在正定锥上反序且 Loewner 凸。并行和
$ A : B = A (A+B)^(-1) B = (A^(-1)+B^(-1))^(-1) $
关于两个变元单调、超可加且联合凹，并满足变分刻画
$ op("Re") chevron.l x, (A : B) x chevron.r = inf_(y+z=x) lr(( op("Re") chevron.l y, A y chevron.r + op("Re") chevron.l z, B z chevron.r )) $，
下确界在 $y = (A+B)^(-1) B x$、$z = (A+B)^(-1) A x$ 处取到。其两倍不超过算子几何均值，后者又不超过 $(A+B)/2$。

#theorem[算子幂的 Loewner 凹凸性][
若 $0 <= p <= 1$，则 $A^p$ 在半正定锥上关于 $A$ 是 Loewner 凹的；若 $1 <= p <= 2$，则它是 Loewner 凸的；若 $-1 <= p <= 0$，则它在正定锥上反序且 Loewner 凸。
]
#proof[
把 $A^p$ 写成谱积分表示，再对积分使用 Loewner 序的保持性与凸组合的 Jensen 型估计。
]

等距压缩给出算子 Jensen 不等式：对 $V^H V = 1$，当 $0 <= p <= 1$ 时 $V^H A^p V <= (V^H A V)^p$，当 $-1 <= p <= 0$ 时不等号反向；正定情形还给出 $(V^H A V)^(-p) <= (V^H A^p V)^(-1)$ 及其变体。指数越出上述区间时结论失效：二阶矩阵的例子表明 $p = 2$ 时幂映射既不单调也不凹，$p = 3$ 时中点凸性失效。另一方面，若 $A - B$ 正定且 $0 < alpha <= 1$，则 $A^alpha - B^alpha$ 也正定。若 $b I <= P, Q$ 且 $0 < theta <= 1$，则对任意酉不变半范数 $N$ 有 Bhatia 估计
$ N(P^theta - Q^theta) <= theta b^(theta-1) N(P - Q) $，
负幂有相应形式。Furuta 的条件数幂比不等式给出：若 $m_1 I <= A <= M_1 I$、$A <= B$ 且 $r >= 1$，则 $A^r <= (M_1/m_1)^(r-1) B^r$。

作为压缩与求逆反序的定量版本，若 $0 < m <= M$ 且 $m I <= A <= M I$，则对任意等距 $V$ 有
$ (V^H A V)^(-1) <= V^H A^(-1) V <= ((m+M)^2 / (4 m M)) (V^H A V)^(-1) $；
取 $V$ 为单个单位向量即得标量 Kantorovich 不等式。

矩阵值映射的 Bochner 可积性等价于逐元素可积，而积分保持 Hermite 性、半正定性与逐点的 Loewner 序。特别地，合同积分 $integral_a^b F(t) M(t) F(t)^H dif t$ 在 $M(t) >= 0$ 时半正定，关于 $M$ 单调，并在 $d_1 I <= M(t) <= d_2 I$ 时被 $d_1 integral_a^b F(t) F(t)^H dif t$ 与 $d_2 integral_a^b F(t) F(t)^H dif t$ 夹住。降序特征值关于 Loewner 序单调，因而这些积分不等式可逐个特征值地传递。区间积分要求 $a <= b$：在反向区间上，常值正定被积函数的积分不再是半正定的。

#proposition[谱压缩][
设 $A$ 为 Hermite 矩阵，$P_A(mu)$ 为由连续函数演算给出的特征投影（$mu$ 不在 $A$ 的实谱中时为零），并定义
$ E_A(B) = sum_(mu in bb(R)) P_A(mu) B P_A(mu) $。
则 $E_A$ 是保单位的正线性映射，$E_A(E_A(B)) = E_A(B)$，$op("tr")(E_A(B)) = op("tr")(B)$，且 $E_A(B) = B$ 当且仅当 $B$ 与 $A$ 交换；对与 $A$ 交换的 $X$ 还有 $op("tr")(X (B - E_A(B))) = 0$。
]
#proof[
由谱投影的两两正交与单位分解直接验证；正性来自各对角块 $P_A(mu) B P_A(mu)$ 的正性。
]

当 $A$ 为对角矩阵时，$E_A(B)$ 保留 $A$ 的相等对角元所对应的块而消去其余元素。

#theorem[对数行列式散度][
对正定矩阵 $X, Y$，令
$ D(X, Y) = op("Re") op("tr")(X Y^(-1)) - log(op("det")(X Y^(-1))) - n $。
则 $D(X, Y) >= 0$，且等号成立当且仅当 $X = Y$。
]
#proof[
以 $phi(M) = -log op("det") M$ 为生成元，$D$ 是它的 Bregman 散度，其梯度为 $-Y^(-1)$；把 $X Y^(-1)$ 对角化后即归结为标量不等式 $t - log t - 1 >= 0$。
]

该散度满足合同不变性 $D(Q X Q^H, Q Y Q^H) = D(X, Y)$、反演对偶 $D(X^(-1), Y^(-1)) = D(Y, X)$ 以及对称化恒等式
$ D(X, Y) + D(Y, X) = op("tr")(X Y^(-1) + Y X^(-1)) - 2 n $。
以单位矩阵为锚点时它是各特征值处标量核 $g(t) = t - log t - 1$ 之和；对角时 $D(op("diag") x, op("diag") y) = sum_i g(x_i / y_i)$。一般地，若 $X = V op("diag")(x) V^H$、$Y = U op("diag")(y) U^H$，则 $D(X, Y)$ 按权 $omega_(i j) = abs((U^H V)_(i j))^2$ 展开为标量核之和，而 $omega$ 是双随机矩阵，由此得到谱下界 $sum_i g(lambda_i(X) / lambda_i(Y)) <= D(X, Y)$，其中特征值均按降序排列。同一双随机矩阵给出 Ruhe 的迹不等式
$ sum_i lambda_i(A) lambda_(n+1-i)(B) <= op("tr")(A B) <= sum_i lambda_i(A) lambda_i(B) $，
并推出 Bushell–Trustrum 下界 $sum_i lambda_i(A) / lambda_i(B) <= op("tr")(A B^(-1))$。
