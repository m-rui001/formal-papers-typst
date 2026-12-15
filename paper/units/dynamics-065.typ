== 环面上的解析结构、遍历混合与非一致双曲性

记 $bb(T)^d$ 为 $d$ 维单位加法环面，$mu$ 为其归一化 Haar 测度。对 $k in bb(Z)^d$，置 $|k|_1 = sum_i abs(k_i)$，并记
$ hat f(k) = integral_(bb(T)^d) f(x) e^(-2 pi i k dot x) dif mu(x). $
对 $0<theta<=1$，满足下式的 $f in L^2(bb(T)^d,mu)$ 组成解析空间 $cal(H)_theta$：
$ norm(f)_theta^2 = sum_(k in bb(Z)^d) abs(hat f(k))^2 theta^(-2|k|_1) < infinity. $
对偶序列空间赋予权范数 $norm(u)_(theta^(-1))^2 = sum_k abs(u_k)^2 theta^(2|k|_1)$，配对为 $chevron.l u,f chevron.r = sum_k u_k overline(hat f(k))$。

#theorem[格点和、解析估计与 Haar 判据][
设 $0<eta<1$。则
$ sum_(k in bb(Z)^d) eta^(|k|_1) = lr(((1+eta)/(1-eta)))^d, quad sum_(k != 0) eta^(|k|_1) = lr(((1+eta)/(1-eta)))^d - 1. $
并且 $sum_(|k|_1 >= R) eta^(|k|_1) <= D_(eta,d) eta^(R/d)$，其中 $D_(eta,d)=2d lr(((1+eta)/(1-eta)))^d \/ (1+eta)$。解析空间连续嵌入 $L^2$，且当 $0<theta<=1$ 时有加权估计
$ abs(lr(chevron.l u,f chevron.r)) <= norm(u)_(theta^(-1)) norm(f)_theta . $
可测映射 $T:bb(T)^d -> bb(T)^d$ 保持 $mu$，当且仅当对所有 $k in bb(Z)^d$，
$ integral_(bb(T)^d) e_k(T x) dif mu(x) = delta_(k,0), quad e_k(x)=e^(2 pi i k dot x). $
]

#proposition[环面的 Hausdorff 维数与矩阵自同态][
对测度 $nu$ 定义
$ op("dim")_H nu = inf lr(\{ op("dim")_H B | B "可测且" nu(B)=1 \}). $
$n$ 维单位环面的 Hausdorff 维数为 $n$，其归一化 Haar 测度满维；商投影 $pi:bb(R)^n -> bb(T)^n$ 及其原像运算均保持子集的 Hausdorff 维数。设整数 $n times n$ 矩阵 $A$ 满足 $op("det") A != 0$，则 $x$ 映为 $A x$ 下降为环面的满射连续自同态，并且每个原像保持 Hausdorff 维数。
]

#theorem[Kronecker 等分布与同时逼近][
称 $alpha in bb(R)^d$ 模 $bb(Z)^d$ 非共振，若对任意非零 $gamma in bb(Z)^d$ 与 $m in bb(Z)$ 都有 $sum_j gamma_j alpha_j != m$。该条件等价于 $1, alpha_1, dots, alpha_d$ 在 $bb(Q)$ 上线性无关。此时对任意连续 $F$ 与基点 $x_0$，
$ frac(1,N) sum_(m=0)^(N-1) F(x_0+m alpha) -> integral_(bb(T)^d) F dif mu, $
且正向轨道 $lr(\{ x_0+m alpha | m in bb(N) \})$ 稠密。进一步，对任意 $beta in bb(R)^d$ 与 $epsilon>0$，存在任意大的 $q in bb(N)$ 和 $p in bb(Z)^d$，使 $abs(q alpha_j-beta_j-p_j)<epsilon$ 对所有坐标成立。若 $s in bb(R)^d$ 的坐标在 $bb(Q)$ 上线性无关，则正实倍数 $lr(\{r s | r>0\})$ 的投影仍在环面中稠密。
]

#theorem[不变闭集与有理点][
称 $bb(N)_+$ 的乘法子半群 $S$ 非稀疏，若它含两个乘法独立元，即不存在 $a,b>0$ 使 $p^a=q^b$。若 $A subset bb(T)$ 闭且 $S$-不变，则或者 $A=bb(T)$，或者 $A$ 为有限集且其中每点的分母都与 $S$ 的所有元素互素。因此对任意无理数 $alpha$，轨道 $lr(\{s alpha mod 1 | s in S\})$ 在圆上稠密；每个非空闭 $S$-不变集也含有这样的有理点。
]

#theorem[环面自同构的遍历性与混合性][
设 $A in "GL"_d(bb(Z))$ 诱导保测自同构 $bar A$。则以下条件等价：$bar A$ 遍历；$bar A$ 弱混合；$bar A$ 强混合；对偶作用 $A^T$ 没有非零有限轨道；对所有 $m>0$ 都有 $op("det")(I-A^m) != 0$。故遍历的整数环面自同构自动强混合。另一方面，圆周旋转从不弱混合，因而遍历环面自同构既不是圆周旋转的模零测集意义下的因子，也不与其模零同构。阿诺德猫矩阵所定义的自同构是强混合的。
]

#proof[
对偶特征满足 $e_k(bar A(x))=e_(A^T k)(x)$，所以遍历性与弱混合性都归结为 $A^T$ 无非零有限轨道；而 $A^m$ 存在不动对偶向量当且仅当 $op("det")(I-A^m)=0$。强混合性则要求每个非零对偶轨道逸向无穷，恰与上述判别一致。圆周旋转存在非平凡特征值，因而不弱混合；因子与模零同构均保持这一谱障碍。
]

在二维情形，商投影及导数处处可逆的 $C^1$ 自映射都是覆盖，覆盖必为满射且纤维有限；保持 Haar 测度的局部微分同胚在每个纤维上满足
$ sum_(z in f^(-1)(y)) abs(op("det") D_z f)^(-1)=1. $

#theorem[覆盖端同态的非一致双曲性][
设 $f:bb(T)^2 -> bb(T)^2$ 为保持 Haar 测度的 $C^1$ 覆盖端同态，且其纤维平均后向对数扩张具有一致正下界，即存在 $r>0$ 和 $N$，使任意方向沿各原像按 $abs(op("det") D_y f^n)^(-1)$ 加权平均的扩张至少为 $n r$。则 $f$ 非双射，其整数同伦矩阵 $E$ 满足 $2 <= abs(op("det") E)$，且 $f$ 关于归一化 Haar 测度非一致双曲。特别地，若整数二阶矩阵 $A$ 满足 $op("det") A !=0$ 且 $(1+op("det") A)^2 < (op("tr") A)^2$，则 $bar A$ 非一致双曲。
]
