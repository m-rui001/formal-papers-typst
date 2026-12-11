== 数的几何：约化基、凸体与转移原理

设 $E$ 为有限维实内积空间。$E$ 中离散且满秩的 $bb(Z)$-子模称为格，记作 $Lambda$；其对偶格为 $Lambda^* = lr(\{ y in E | forall x in Lambda, chevron.l x, y chevron.r in bb(Z) \})$，余体积记作 $op("covol")(Lambda)$。对含原点的凸体 $K$，记 $lambda_i(Lambda, K)$ 为 $Lambda$ 关于 $K$ 的第 $i$ 个逐次极小，即使 $Lambda$ 中有 $i+1$ 个线性无关向量落入 $t K$ 的最小 $t$。整矩阵的列所生成的格在右乘幺模矩阵时不变；满行秩整矩阵经幺模列变换可化为下三角 Hermite 标准形，其对角元为正，行列式为对角元之积。

设 $b_0, dots, b_(d-1)$ 为线性无关的向量，其 Gram–Schmidt 正交化记作 $b_i^*$，系数为 $mu_(i j) = chevron.l b_i, b_j^* chevron.r / norm(b_j^*)^2$。

#definition[约化基][称该族为尺寸约化的，若对一切 $j < i$ 有 $abs(mu_(i j)) <= 1/2$。若它尺寸约化，且对每个 $i$ 有 $ (delta - mu_(i+1, i)^2) norm(b_i^*)^2 <= norm(b_(i+1)^*)^2 $，则称它以参数 $delta$ 为 Lovász 约化；把后一条件换成 $norm(b_i^*)^2 <= 2 norm(b_(i+1)^*)^2$，则称 Siegel 约化。参数 $delta >= 3/4$ 时，Lovász 约化蕴含 Siegel 约化。]

#theorem[约化基的存在性][设 $B$ 为列线性无关的整矩阵，$1/4 < delta <= 1$。则存在幺模矩阵 $U$，使 $B U$ 的列构成参数为 $delta$ 的 Lovász 约化基。令 $alpha(delta) = 4/(4 delta - 1)$，则对任何非零整系数组合 $v$ 有 $norm(b_0) <= alpha(delta)^((d-1)/2) norm(v)$；更一般地，各基向量与相应逐次极小之比也受同一底的幂控制。]

#proof[以前 $k$ 列的 Gram 行列式之积为位势，相邻两列互换使位势严格下降，故过程有限步终止；尺寸约化由不改变任何 Gram–Schmidt 向量的幺模列变换完成。]

在边界 $delta = 1/4$ 处不存在这样的逼近常数：矩阵 $mat(delim: "(", 2 C, C; 0, 1)$ 的一族例子表明，约化基首向量与最短格向量之比无界。与约化基相配的是最近向量与最短向量的枚举：把残差投影到前 $k$ 个 Gram–Schmidt 向量所张成空间的正交补上，其平方范数满足向下递推式，柱面剪枝后的候选集总是有限；沿每个陪集取最近整数的 Babai 最近平面舍入以及 Schnorr–Euchner 折线枚举给出相应的算法。Minkowski 约化基可由贪心逐步扩充得到，并满足 $norm(b_i) <= (3/2)^i lambda_i(Lambda)$；正交缺陷 $product_i norm(b_i)^2 / norm(b_i^*)^2$ 恒不小于 $1$。

#theorem[Minkowski 定理与 Hermite 常数][设 $Lambda subset.eq bb(R)^d$，$d > 0$，$B_d$ 为闭单位球。则 $lambda_0(Lambda, B_d)^d op("vol")(B_d) <= 2^d op("covol")(Lambda)$，特别地 $lambda_0(Lambda, B_d) <= sqrt(d) op("covol")(Lambda)^(1/d)$；并且 $op("covol")(Lambda) <= product_i lambda_i(Lambda, B_d) <= sqrt(d)^d op("covol")(Lambda)$。记 $gamma_d$ 为 $lambda_0^2/op("covol")^(2/d)$ 对所有格取上确界，则 $gamma_1 = 1$，$gamma_4 >= sqrt(2)$，且 $gamma_d <= 2/3 d$。]

#proof[体积论证给出第一个不等式，单位球所含立方体的体积给出 $sqrt(d)$ 形式；乘积下界是 Hadamard 不等式，上界是 Minkowski 第二定理。Hermite 常数的线性界由第二定理的精确形式经各向异性伸缩得到。]

若以 $ell_1$ 范数代替欧氏范数，相应的 Hermite 常数夹在 $1$ 与 $(n!)^(1/n)$ 之间，且不小于 $(n!)^(1/n)/2$（$n >= 2$），故其阶为 $n$；Rankin 的上界给出更精细的渐近常数。又若实矩阵 $A$ 的列线性无关，则集合 $lr(\{ x | A x in [-1/2, 1/2]^kappa \})$ 的体积不小于 $op("det")(A^top A)^(-1/2)$。Mahler 紧性定理断言：行列式有界且最短非零向量有统一下界的可逆矩阵列，经幺模右乘后可取收敛子列；格点对原点处的 Voronoi 胞腔构成基本域，其体积即余体积。

#theorem[转移原理][设 $K$ 为含原点于内部的对称凸体，$K^"pol"$ 为其极体，$n = dim E$。则 $1 <= lambda_i(Lambda, K) lambda_(n-1-i)(Lambda^*, K^"pol") <= (n!)^2$。欧氏情形有更精细的界：以单位球为凸体时，$1 <= lambda_j(Lambda) lambda_(m-1-j)(Lambda^*) <= m$。]

#proof[下界由极体的规范函数所满足的 Cauchy–Schwarz 型不等式与 Auerbach 双正交基得到，上界归结为体积乘积的夹逼 $4^n/(n!)^2 <= op("vol")(K) op("vol")(K^"pol") <= 4^n$；欧氏情形的上界则借助格的高斯和与 Poisson 求和。]

非齐次问题有 Cassels 的转移定理：若非奇异方阵 $M$ 满足齐次容许性，即对每个非零整向量 $u$ 有 $max_i abs((M u)_i) >= 1$，则对任意目标 $c$ 存在整向量 $u$ 使 $max_i abs((M u)_i - c_i) < (abs(op("det") M) + 1)/2$。伪复合平行六面体给出另一形式的转移：对偶格在坐标半长为 $eta_i^(-1) product_j eta_j$ 的盒中含非零点时，原格在坐标盒 $lr(\{ z | abs(z_i) <= eta_i \})$ 中含非零短向量。

#theorem[高斯 theta 级数的互反律][设 $B$ 为正定实对称矩阵。对任意平移 $y$，theta 级数 $theta(pi B, y) = sum_(x in bb(Z)^n) op("exp")(-chevron.l x - y, B (x - y) chevron.r)$ 等于 $op("det")(B)^(-1/2)$ 乘以对偶矩阵 $B^(-1)$ 的 theta 级数在相应平移处的值。对格的高斯和 $theta_Lambda(tau, v) = sum_(u in Lambda) op("exp")(-tau norm(u - v)^2)$，有 $theta_Lambda(tau, v) <= theta_Lambda(tau, 0) <= op("exp")(tau op("dist")(v, Lambda)^2) theta_Lambda(tau, v)$。]

#proof[用 Schur 补配方并逐维作一维高斯函数的 Poisson 求和；第二个不等式是在每个格点与最近格点之间逐项比较。]

#theorem[多点 Blichfeldt 原理与 Van der Corput 定理][设 $L$ 为 $bb(R)^d$ 中的可数加法子群，$F$ 为其加法基本域，$mu$ 为 Haar 测度。若 $mu(F) k 2^d < mu(s)$，其中 $s$ 为凸的对称集，则 $s$ 含 $L$ 中 $2k+1$ 个点。]

#proof[沿轨道对示性函数求和并在基本域上积分，得到重数的精确恒等式；由此得到 $k+1$ 个平移的公共交非空，再取两两之差并作无对径点的差集分解。]

平面开矩形 $(-1,1) times (-k,k)$ 的体积恰为 $4k$，却只含有限多个整点，说明严格不等式与紧性条件不可省。计数方面：秩 $2$ 的整平面格 $bb(Z)^3 inter lr(\{ (x,y,z) | a x + b y + c z = 0 \})$ 的余体积为 $sqrt(a^2+b^2+c^2)/op("gcd")(a,b,c)$，其格点多边形的面积满足 Pick 定理；边界属于显式 Lipschitz 类的有界集，其格点数与体积之差由图的个数、Lipschitz 常数与最短向量长度显式控制；坐标逐个周期的子集在正象限单形 $lr(\{ z >= 0 | sum_i z_i <= x \})$ 中的格点数密度趋于周期内的比例，而该单形的体积为 $x^d/d!$；三变元齐次线性方程在长方体内的本原解个数亦有显式上界。
