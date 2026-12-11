== 几何测度论的基本工具

设 $X$ 为度量空间。对 $s >= 0$，$s$ 维 Hausdorff 测度 $cal(H)^s$ 由直径覆盖定义；若只允许用可数族开球覆盖并取半径 $s$ 次幂之和的下确界，则得到开球 Hausdorff 含量 $cal(H)^s_(infinity, "ball")$。两种含量至多相差因子 $2^s$，因而它们与 $cal(H)^s$ 的零集完全相同。$s>0$ 时单点的含量为零，$s=0$ 时非空集合的含量至少为 $1$，而 $K$-Lipschitz 映射使含量至多放大 $K^s$ 倍。

设 $(X, cal(B), mu)$ 为测度空间。对任意函数 $g : X -> [0, infinity]$，定义其上 Lebesgue 积分为
$ integral^* g dif mu = inf lr(\{ integral^- h dif mu | h "可测且" g <= h "几乎处处" \}) . $
它对函数与测度均单调，对非负常数齐次，在可测函数上与下 Lebesgue 积分相等；常值函数 $c$ 的上积分为 $c mu(X)$，且上积分为零当且仅当 $g$ 几乎处处为零。

#theorem[Eilenberg–Harrold 余面积不等式][设 $X$ 为 Borel 度量空间，$F subset X$，$f : X -> bb(R)$ 在 $F$ 上为 $K$-Lipschitz。则对任意 $alpha in bb(R)$，
$ integral^* cal(H)^alpha (F inter f^(-1)(lr(\{y\}))) dif y <= K cal(H)^(alpha+1)(F). $
当 $f$ 为 $1$-Lipschitz 时常数可取为 $1$。]

#proof[将 $F$ 分成可数个直径充分小的部分，在每一部分上把纤维的 $alpha$ 维覆盖与 $F$ 的 $alpha+1$ 维覆盖对应起来，再利用上积分的可数次可加性。]

因此，若在某个正测度集上几乎每个纤维的 Hausdorff 维数都至少为 $r>0$，则 $"dim"_H F >= r+1$。同一论证的乘积形式给出柱体下界：对任意 $E subset X$ 与 Lebesgue 零测集 $T subset bb(R)$，
$ cal(L)^1(T) cal(H)^s(E) / 2 <= cal(H)^(s+1)(E times T), $
其中乘积取 $ell^2$ 乘积度量。

在单位立方体 $[0,1)^n$ 中，第 $k$ 层的半开二进立方体两两不交或相互嵌套。给第 $k$ 层的方块赋权 $2^(-k alpha)$，对覆盖取权重和的下确界即得 $alpha$ 维二进网含量；它沿递增集合列连续，且正的 $alpha$ 维 Hausdorff 测度蕴含正的网含量。各向异性版本把立方体换成时间步长 $2^(-a_k)$、空间步长 $2^(-b_k)$ 的方块，其中 $a_k, b_k$ 单调，相应的嵌套二分法、含量连续性与加权 Frostman 定理同样成立。

#theorem[Frostman 引理][设 $E subset bb(R)^n$ 为 Borel 可测集或解析集，$alpha >= 0$ 且 $cal(H)^alpha(E) > 0$。则存在有限非零 Borel 测度 $mu$ 与常数 $C < infinity$，使得 $mu(E^c) = 0$ 且对一切 $x in bb(R)^n$、$r>0$ 有 $mu(overline(B)(x,r)) <= C r^alpha$。]

#proof[紧集情形由二进网的极大不交子族构造测度；解析集先抽取正测度的紧子集；Borel 集则用网含量的连续性由紧子集逼近。]

#proposition[曲线的弧长公式][设 $V$ 为有限维实内积空间，$gamma : bb(R) -> V$ 在 $[a,b]$ 上 Lipschitz 且在 $(a,b)$ 上单射。则
$ cal(H)^1(gamma([a,b])) = integral_a^b norm(gamma'(t)) dif t. $
若 $gamma$ 为 $C^1$ 且在有界开区间上单射，则同一等式对 $gamma((a,b))$ 成立，并且不需要 Lipschitz 假设。]

#proof[一维面积公式把导数范数的积分与像的测度联系起来，Banach 指示函数定理则把全变差与像的一维 Hausdorff 测度等同；开区间情形取紧子区间的并。]

例如圆弧 $theta mapsto c + R e^(i theta)$（$theta in (0, 2 pi)$）的长度为 $2 pi abs(R)$，而抛物线弧 $t mapsto t + i t^2$ 的长度为 $integral_0^1 sqrt(1 + 4 t^2) dif t$。

若存在 Borel 测度 $mu$ 与常数 $c_1, c_2 > 0$，使得对一切 $x in E$ 与 $0 < r < R_0$ 有
$ c_1 r^s <= mu(E inter overline(B)(x,r)) <= c_2 r^s, $
则称 $E$ 为 Ahlfors–David $s$-正则集。

#theorem[维数重合][设 $E$ 为非空有界、有限质量的 Ahlfors–David $s$-正则集。则
$ "dim"_H E = "dim"_P E = overline("dim")_B E = "dim"_A E = s, $
紧集情形还与下维数 $"dim"_L E$ 重合。]

#proof[正则性给出闭球的倍增性质与填充数界，由此得到 Assouad 维数的上界；两个方向的 Hausdorff 测度比较由覆盖论证给出，其余维数夹在 Hausdorff 维数与 Assouad 维数之间。]

在 $bb(R)^d$ 的闭集 $K$ 上，Schmidt 的 $(alpha, gamma)$-博弈由双方交替收缩闭球构成：合法对局在 $alpha gamma < 1$ 时确定唯一的极限点，且 $K$ 闭时该极限点落在 $K$ 中。若对每个 $gamma in (0,1)$ Alice 都有策略迫使极限点落入 $E$，则称 $E$ 在 $K$ 上 $alpha$-获胜。

#theorem[获胜集与维数][设 $K subset bb(R)^d$ 闭，$alpha in (0,1)$，$E$ 在 $K$ 上 $alpha$-获胜。则 $"dim"_L K <= "dim"_H (E inter K)$；若 $K$ 内部非空，则 $"dim"_H (E inter K) = d$。$alpha$-获胜集对可数交封闭，而当 $alpha > 1/2$ 时 $bb(R)^d$ 的真子集都不是 $alpha$-获胜的。]

#proof[对每个 $gamma$ 构造嵌套的闭球树，由质量分布定理得到维数下界；下维数的界则用可数覆盖的变分刻画。]

嵌套闭区间组成的 Cantor 树，若第 $k$ 层分支数 $m_k >= 2$、兄弟区间的间隙为单调递减的 $epsilon_k > 0$，则
$ liminf_(k -> infinity) frac(log product_(j<k) m_j, -log(m_k epsilon_k)) <= "dim"_H S. $
取 $m_k = 2$、$epsilon_k = 3^(-(k+1))$ 即得三分 Cantor 集的下界 $log 2 / log 3$。平面四角 Cantor 集 $C = C_(1/4) times C_(1/4)$ 的斜投影 $pi_tau (u,v) = tau u + v$ 满足 $"dim"_H pi_tau(C) >= 1/2$，且 $pi_(1/2)(C) = [0, 3/2]$；当 $p, q$ 的末位非零四进制数字均为奇数时，$pi_(p/q)(C)$ 的 Lebesgue 测度为零且维数严格小于 $1$。对有限维实内积空间中的 Borel 可数 $1$-可求长集，Federer 投影不等式用坐标投影的纤维重数积分控制其 $1$ 维 Hausdorff 测度。

Alberti 表示把限制测度分解为曲线片段上的概率测度与参数 Lebesgue 测度的推前。Bate 的分解定理给出二分：紧度量空间上的有限测度要么在某个正测度子集上具有有界双 Lipschitz 曲线的 Alberti 表示，要么存在闭的曲线锥使测度沿该方向被压扁；在欧氏空间中，$n$ 个线性无关方向上的 Alberti 表示迫使集合含有正测度的双 Lipschitz 片。

集合 $E subset bb(R)$ 的 Fourier 维数是使某个支撑在 $E$ 上的概率测度的 Fourier 变换以 $(1 + abs(xi))^(-beta/2)$ 衰减的 $beta in [0,1]$ 的上确界。它不超过 Hausdorff 维数；欧氏版本取值于 $[0,d]$，单点与仿射超平面的 Fourier 维数为零，而紧区间上连续函数图像的 Fourier 维数至多 $1$。
