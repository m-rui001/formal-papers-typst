== 广义 Wigner 矩阵的局部半圆律与谱刚性

设 $H$ 为 $N times N$ 实对称矩阵，其上三角元素相互独立、均值为零、方差为 $1/N$，并带一致的次高斯尾界。分析准备有二，其一是凸分析。

#definition[强凸势][设 $Omega subset.eq bb(R)^d$ 为开凸集，$c > 0$。若 $V$ 对 $x, y in Omega$ 与 $0 <= theta <= 1$ 满足
  $ V((1 - theta) x + theta y) <= (1 - theta) V(x) + theta V(y) - (c/2) theta (1 - theta) norm(x - y)^2 $，
  则称 $V$ 在 $Omega$ 上 $c$-强凸。]

#theorem[Bakry–Émery 对数 Sobolev 不等式][设 $mu$ 是 $Omega$ 上密度为 $e^(-V)$ 的概率测度，$V$ 为 $c$-强凸的可测势。则对任意 $C^1$ 函数 $f$，
  $ integral f^2 log f^2 dif mu - (integral f^2 dif mu) log (integral f^2 dif mu) <= (2/c) integral norm(nabla f)^2 dif mu $。]

#proof[由 Prékopa–Leindler 不等式经下卷积论证得到，先对有界 Lipschitz 函数证明，再用逼近过渡。]

其二是区间 $[s_L, s_R]$ 上不需主值的正则化 Hilbert 变换
$ cal(H) g (x) = integral_(s_L)^(s_R) (g(t) - g(x))/(x - t) dif t + g(x) log ((x - s_L)/(s_R - x)) $
及其二阶差商积分；它们在反射与仿射变换下不变并满足精确的求导恒等式，用于半圆密度时给出 Stieltjes 变换的显式恒等式。

实对称矩阵与上三角实坐标一一对应，独立的上三角元素被推前为乘积测度，渐近 Wigner 条件在此坐标化下保持不变；矩条件较弱的系综则作截断与中心化。所需尾界由次高斯偶数阶矩界、复线性组合的尾界以及复二次型与双线性型的 Hanson–Wright 不等式提供。

记 $G(z) = (H - z I)^(-1)$，$G^(i)$ 为删去第 $i$ 行与第 $i$ 列所得的预解式。确定性代数给出逐元素界 $norm(G_(i j)(z)) <= 1/op("Im") z$、谱参数的 Lipschitz 界、Ward 恒等式与 Schur 恒等式 $G_(j k) - G_(j k)^(i) = G_(j i) G_(i k)/G_(i i)$（$j, k != i$），以及自洽方程 $G_(i i)(z + sum_j S_(i j) G_(j j) - r_i) = -1$，其中误差 $r_i$ 由二次涨落、加权主小偏移与 $S_(i i) G_(i i)$ 组成。

#theorem[自归一化条件 Schur 尾界][设次高斯参数为 $K$，$op("Im") z > 0$，$j != i$。则事件
  $ norm( sum_(a != i) G_(j a)^(i) H_(a i) ) >= t sqrt(K op("Im") G_(j j)^(i) / op("Im") z) $
  的概率由次高斯型尾界控制，常数只依赖 $K$，无需对 $G^(i)$ 作先验截断；二次型涨落 $chevron.l a_i, G^(i) a_i chevron.r - sum_(j != i) S_(i j) G_(j j)^(i)$ 在阈值 $u K sqrt(op("Im") op("tr") G^(i)/op("Im") z)$（$u >= 64$）下有同类型尾界。]

#proof[条件于第 $i$ 行以外的元素，$G^(i)$ 是确定的；线性情形用复线性组合的尾界并以 Ward 恒等式归一化，二次情形用条件 Hanson–Wright 不等式。]

涨落平均用到乘积测度上的行条件期望与涨落投影 $P_A = sum_(B subset.eq A) (-1)^(abs(B)) E_B$，这些投影两两交换。Schur 展开把 $P_A$ 作用到预解式对角元的倒数上，表示为至多 $(4 abs(A) + 1)^(abs(A))$ 个单项式之和；配合 Hölder 不等式与孤立指标计数得到二次涨落的高阶矩界，常数与维数无关。

确定性稳定性给出半圆变换的外部下界、判别式对虚部的控制与对角偏差的线性稳定性。结合自归一化尾界与逐点 Schur 误差估计，先自举出 $op("Im") G_(j j)^(i) <= 2 op("Im") G_(j j)$，再沿虚轴以步长 $N^(-5)$ 的格点归纳得到弱局部律；在 $N^(-4)$ 网格上做一步改进并结合涨落平均，得到最优平均局部律。

#theorem[弱局部半圆律与最优平均局部律][设 $H$ 为独立实对称广义 Wigner 矩阵，$eta_"min" <= op("Im") z <= eta_"max"$。则存在概率随 $N$ 与 $eta_"min"$ 多项式小的坏事件，在其补集上
  $ abs(m_N (z) - m_"sc" (z)) <= C/(N op("Im") z) $
  对矩形区域内的 $z$ 一致成立，$m_N = N^(-1) op("tr") G$；逐元素弱局部律以同一尺度成立，平均局部律达到最优阶。]

#proof[先在网格点上用自归一化 Schur 尾界估计好事件的概率，再用预解式关于谱参数的 Lipschitz 界延拓到整个矩形。]

谱计数函数由一维反正切矩形恒等式控制：$op("Im") m_mu (x + upright(i) y)$ 沿实轴区间的积分等于 Poisson 核的反正切积分，实部沿虚轴的积分给出相应差值。代入最优平均局部律，得经验分布函数与半圆分布函数之差为 $1/N$ 量级。外部排除先由粗算子范数尾界给出中等尺度排除，再由外部稳定性得到尖锐谱边排除 $abs(lambda_k) <= 2 + N^(-2/3 + 3 tau)$。

#theorem[最优谱刚性][设特征值均落在 $[-3, 3]$ 内，且经验分布函数与半圆分布函数之差在 $[-3, 3]$ 上被 $M/N$ 控制。记 $gamma_(N, k)$ 为经典位置，则
  $ abs(lambda_k - gamma_(N, k)) <= C N^(4 tau) hat(k)^(-1/3) N^(-2/3) $，
  从而 $ sum_k (lambda_k - gamma_(N, k))^2 <= C' N^(-1 + 8 tau) $。对次高斯系综与有界元素系综，存在事件使局部半圆律与刚性同时成立，且 $bb(E)[sum_k (lambda_k - gamma_(N, k))^2] <= C'' N^(-1 + 9 tau)$。]

#proof[把计数函数界与谱边排除结合，把每个特征值夹在相邻的半圆分位数之间；逐点界平方求和得 $L^2$ 界，期望情形再用坏事件的概率估计。]

高斯正交系综是基线系综：实对称矩阵由对角与严格上三角坐标参数化，上三角元素独立，对角方差为 $2/N$，非对角方差为 $1/N$，系综有显式的高斯密度，特征值重合的轨迹测度为零。实反对称矩阵上的 Cayley 变换 $K mapsto 2 (I - K)^(-1) - I$ 给出正交群中单位元邻域的坐标图，它在 Weyl 腔与 Cayley 盒的乘积上单射。

#theorem[高斯正交系综的 Weyl 积分公式][在上述坐标图上换元，系综上的积分化为 Weyl 腔上的积分，常数由 Haar 纤维的重数、Cayley 盒上 Jacobi 行列式绝对值的积分与特征值映射的 Jacobi 行列式给出；特征值的边缘密度由矩阵的高斯权重与 Vandermonde 行列式的乘积给出。]

#proof[用 Haar 测度的平移不变性把正交作用化为坐标变换，再以 Jacobi 行列式与纤维重数计算积分。]

以上结论经逐元素测度的桥接传递到一般系综：截断的广义 Wigner 矩阵、Ornstein–Uhlenbeck 正则化的三阶矩匹配系综与高斯正交系综在乘积空间上相互比较。
