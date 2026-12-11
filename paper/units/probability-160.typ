== 尖峰样本协方差矩阵的谱边缘与相变

设 $H$ 为 $[0, infinity)$ 上紧支撑的 Borel 概率测度，$c > 0$ 为样本量与维数之比。由 $(c, H)$ 唯一确定广义 Marchenko–Pastur 律 $mu_(c,H)$ 及其伴随律 $omega_(c,H)$，并记 $b_H$ 为 $H$ 的支撑上缘。尖峰样本协方差问题关心的是：当总体协方差在少数方向上的特征值远离 $H$ 的支撑时，相应的样本特征值是仍被吸在体边缘，还是脱离体而成为离群值。

矩的计算是整个分析的第一步。对 $p times n$ 矩阵 $W$，迹矩 $op("tr")((W W^T)^m)$ 可精确展开为长度 $2m$ 的闭二分游走之和；每个游走由行、列指标函数给出顶点与边的编码，并可借助势函数作规范编码，以控制同一游走的重数。这一展开是后续高阶矩算子范数估计的出发点。

#definition[Silverstein 阈值、转移映射与体边缘][
对 $x > b_H$ 令
$ J_(c,H)(x) = c integral (t / (t - x))^2 dif H(t), quad psi_(c,H)(x) = x lr(( 1 + c integral t / (x - t) dif H(t) )) . $
尖峰阈值与体右边缘分别定义为
$ lambda^*_(c,H) = op("inf") lr(\{ x > b_H | J_(c,H)(x) <= 1 \}), quad b_(c,H) = op("inf") psi_(c,H) lr(( lambda^*_(c,H), infinity )) . $
]

#theorem[Silverstein–Choi 右支撑边缘][
设 $H$ 为 $[0, infinity)$ 上紧支撑的概率测度，$c > 0$。则 $mu_(c,H)$ 的支撑上缘恰为 $b_(c,H)$。此外，对 $x > lambda^*_(c,H)$ 有自复合恒等式 $psi_(c, mu_(c,H))(psi_(c,H)(x)) = psi_(c,H)(x)^2$，并且对任意 $c_1 > 0$ 与 $c_2 in bb(R)$ 恒有 $b_(c_1,H) <= lambda^*_(c_2, mu_(c_1,H))$。
]

#proof[
右边缘的刻画由 Silverstein 不动点方程的单调性与阈值积分的符号变化给出，自复合恒等式则说明转移映射在体外的二次结构，迭代支配性则由阈值积分关于 $c$ 的单调性得到。对标准情形 $H = delta_1$，所得体律无原子，且在 $1/2$ 处其分布函数严格小于 $1$。
]

随机矩阵一侧取缩放平方根样本矩阵 $n^(-1/2) B^(1/2) Z$，其 Gram 矩阵就是各向异性样本协方差，而伴随矩阵 $n^(-1) Z^T A Z$ 与它具有相同的非零谱（按降序补零）。浓度工具包括留一法的偶数阶 Burkholder–Rosenthal 界、列独立性以及 Stieltjes 变换的 McDiarmid 有界差分：改动一列使 $n^(-1) op("tr")(A R(z))$ 的改变量不超过 $2C / (n op("Im") z)$，由此得到指数尾界。Silverstein 方程的稳定性由积分 $c integral t^2 / abs(s - t)^2 dif H(t)$ 控制；配合截断矩阵到嵌套切片的转移，以及从 $z_m = q + i / (m+1)$ 到实轴 $q > b_(c,H)$ 的解析延拓，第零阶段的平均偏差界 $O(n^(-1/2) v^(-3) + n^(-1) v^(-4))$ 于是转化为体外的实轴长期方程极限。标准 Marchenko–Pastur 律的对数势 $integral log(1 + eta x) dif mu_gamma(x)$ 在 $eta > 0$ 时有限，并可借助根式核 $F(x, z) = (sqrt(x (1 + sqrt z)^2 + 1) - sqrt(x (1 - sqrt z)^2 + 1))^2$ 写成根式闭式；对其求导即可把预解式矩 $integral x / (1 + eta x) dif mu_gamma(x)$ 化为同一核的有理式。

#proposition[负实轴上的 Silverstein 方程][
设 $c > 0$，$lambda > 0$，并记
$ v(lambda) = integral (s + lambda)^(-1) dif omega_(c,H)(s), quad m(lambda) = integral (s + lambda)^(-1) dif mu_(c,H)(s) . $
则
$ v(lambda)^(-1) = lambda + c integral t / (1 + t v(lambda)) dif H(t), quad m(lambda) = (v(lambda) - (1 - c) / lambda) / c, $
且导数满足
$ v'(lambda) = lr(( v(lambda)^(-2) - c integral t^2 / (1 + t v(lambda))^2 dif H(t) ))^(-1) . $
这些量严格为正，并且是上半平面相应 Stieltjes 变换的边界极限。
]

#theorem[加权预解式迹的 Ledoit–Péché 极限][
设 $S_k = n_k^(-1) Z_k^T A_k Z_k$，总体谱测度趋于 $H$，$p_k / n_k -> c$，且 $sum_k n_k^(-2) < infinity$，$norm(A_k)$ 最终一致有界。则在同一个满测度事件上，对每个满足 $op("Im") z > 0$ 的 $z in bb(C)$，
$ p_k^(-1) op("tr") lr(( A_k (S_k - z I)^(-1) )) -> c^(-1) lr(( -(z g_(c,H)(z))^(-1) - 1 )), $
其中 $g_(c,H)$ 为伴随律的 Stieltjes 变换；对每个 $lambda > 0$ 相应地有
$ p_k^(-1) op("tr") lr(( A_k (S_k + lambda I)^(-1) )) -> c^(-1) lr(( (lambda v(lambda))^(-1) - 1 )) . $
]

#theorem[广义 BBP 相变][
设总体协方差在尖峰方向上的特征值为 $alpha$，体方差为 $sigma^2 > 0$，纵横比 $c > 0$。若 $alpha > sigma^2 (1 + sqrt c)$，则对应的各向同性样本特征值几乎必然收敛到
$ alpha lr(( 1 + c sigma^2 / (alpha - sigma^2) )) ; $
否则它收敛到体边缘 $sigma^2 b_c$，其中 $b_c$ 为标准 Marchenko–Pastur 律的支撑上缘。以 $alpha = sigma^2 (1 + theta)$ 参数化时，该极限等于 $sigma^2$ 乘以相应的 BBP 顶特征值函数。
]

#proof[
把样本协方差与伴随矩阵的长期方程约化为总体谱测度 $H$ 的确定性函数，再结合右边缘刻画、负实轴上的 Silverstein 方程与加权预解式迹的几乎必然极限，即可在体外的实轴上逐点取极限；所需的一致控制由谱网格上的 Stieltjes 尾界与截断转移给出，而阈值的迭代支配性保证极限落在体边缘之内或之外。
]
