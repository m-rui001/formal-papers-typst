== 二次 Wasserstein 距离的基础与弱收敛

设 $E$ 为可分赋范空间，其开集均 Borel 可测。$E$ 上概率测度 $mu$ 与 $nu$ 的耦合，是指 $E times E$ 上以 $mu$ 与 $nu$ 为边缘的概率测度。

#definition[二次 Wasserstein 距离][
$mu$ 与 $nu$ 的二次 Wasserstein 广义距离定义为
$ W_2 (mu, nu)^2 = op("inf")_pi integral_(E times E) norm(x - y)^2 dif pi(x, y), $
其中 $pi$ 遍历 $mu$ 与 $nu$ 的全部耦合。
]

#theorem[Kantorovich 原始表示][
$W_2 (mu, nu)^2$ 等于以 $norm(x - y)^2$ 为代价的原始 Kantorovich 运输代价，任意耦合 $pi$ 都给出上界。若 $L : E -> F$ 为连续线性映射，则推前后的二次距离平方不超过 $norm(L)_"op"^2 W_2 (mu, nu)^2$；线性等距同构的推前保持任意指数 $p$ 的 Wasserstein 广义距离不变。
]

#proof[上界由任取耦合得到，反向不等式由下确界的定义给出。线性情形把耦合沿乘积映射推前，并用 $norm(L (x - y)) <= norm(L)_"op" norm(x - y)$。]

记 $S_k (mu)$ 为 $mu$ 的 $k$ 个独立样本的归一化和 $k^(-1/2) sum_(i=0)^(k-1) Y_i$ 的分布，约定 $S_0 (mu) = delta_0$。于是 $S_1 (mu) = mu$，且归一化和与连续线性映射交换。若 $mu = cal(N)(m, S)$，其中 $S$ 半正定且 $k >= 1$，则 $S_k (mu) = cal(N)(sqrt(k) m, S)$，故标准高斯测度保持不变。四阶矩也反复出现：若 $norm(y)^4$ 关于 $mu$ 可积，则恒等映射属于 $L^4 (mu; E)$ 并可积，且以 $integral y_i y_j norm(y)^2 dif mu(y)$ 为元素的四阶矩矩阵的 Frobenius 范数不超过 $integral norm(y)^4 dif mu$。

对称张量幂给出一类非线性统计量。把 $op("Sym")_d (bb(R)^n)$ 按多重指标等同于欧氏空间，并令
$ x^(times.o d)_alpha = sqrt(frac(d!, product_r alpha_r!)) product_r x_r^(alpha_r). $
则 $chevron.l x^(times.o d), y^(times.o d) chevron.r = chevron.l x, y chevron.r^d$ 且 $norm(x^(times.o d)) = norm(x)^d$。对 $w ~ cal(N)(0, I_n)$，$w^(times.o d)$ 的分布的协方差矩阵对称半正定，中心化不改变协方差，其 $k$ 个独立样本的归一化和给出 Wishart 型对称张量分布；$d = 1$ 时该分布就是中心高斯测度。

以下转向 $bb(R)^d$ 上的弱收敛。记闭下象限 $O_x = lr(\{ y in bb(R)^d | forall i, y_i <= x_i \})$，称 $F_mu (x) = mu (O_x)$ 为有限 Borel 测度 $mu$ 的联合分布函数。$O_x$ 的内部是严格下象限，边界含于过 $x$ 的坐标超平面之并，故 $F_mu$ 在 $x$ 处连续当且仅当 $mu (partial O_x) = 0$，连续点稠密，半开盒的质量由 $F_mu$ 在角点处的交错和给出。

#theorem[多元 Helly–Bray 定理][
沿可数生成的滤子，$bb(R)^d$ 上的概率测度族弱收敛于 $mu$，当且仅当其联合分布函数在 $F_mu$ 的每个连续点处逐点收敛；对 $bb(R)^d$-值随机向量，依分布收敛与此逐点收敛等价。
]

#proof[闭下象限在连续点处边界为零测，可直接用弱收敛的等价刻画；反向由半开盒的容斥公式与连续点的稠密性延拓到生成 Borel $sigma$-代数的一族半开盒上。]

联合分布函数间的 Kolmogorov 距离为 $op("sup")_x abs(F_mu (x) - F_nu (x))$，对概率测度不超过 $1$。

#theorem[多元 Pólya 定理][
设概率测度族 $mu_i$ 沿滤子弱收敛于 $mu$，且 $mu$ 在每个坐标超平面上为零测。则 $op("sup")_x abs(F_(mu_i) (x) - F_mu (x)) -> 0$。随机向量的版本同样成立，两族测度收敛到同一无原子边缘的极限时其 Kolmogorov 距离也趋于 $0$。
]

#proof[$F_mu$ 全局连续等价于 $mu$ 在所有坐标超平面上为零测，此时它一致连续；结合 Helly–Bray 定理的逐点收敛与对角线上的紧性即得一致收敛。]

协方差半正定且对角元全为正的多元高斯测度在每个坐标超平面上为零测，故定理适用；对角元为零时失效。

#theorem[Skorokhod 表示定理][
设 $E$ 为 Polish 空间，概率测度族 $mu_i$ 沿任意滤子弱收敛于 $mu$。则存在概率空间 $(Omega, P)$ 及可测映射 $Y_i, Y : Omega -> E$，其分布分别为 $mu_i$ 与 $mu$，且 $Y_i -> Y$ 几乎处处成立；实直线上可取 $Omega = (0, 1)$ 并取下分位数函数。
]

#proof[实直线情形由广义逆分布函数在极限分位数函数连续点处的收敛与单调性得到；一般情形用零边界球的可数嵌套分割构造 Borel 分割树并按质量之比重整化。]

Fernique 的参数化定理更强：在 Polish 空间 $Y$ 上存在映射 $Phi$，对每个概率测度 $nu$ 给出可测的 $Phi (nu) : [0, 1] -> Y$，其推前恰为 $nu$。但它不能连续：在 $bb(R)$ 上不存在推前为 $frac(1, 2) delta_0 + frac(1, 2) delta_1$ 的连续映射；只要 $Y$ 含两个不同的点，在零测集 $\{0\}$ 上改动仍合法，故几乎处处收敛不能加强为处处收敛。

连续映射定理：若 $X_i$ 几乎处处或依测度收敛于 $X_0$，且 $g$ 在 $X_0$ 处几乎处处连续，则复合序列几乎处处、依测度与依分布收敛于 $g (X_0)$，且此假设不可减弱。若连续映射 $f_i : D -> Y$ 在真度量空间的开子集 $D$ 的紧子集上一致收敛于 $f_0$，则 $D$ 上弱收敛的测度族沿 $f_i$ 的推前弱收敛于沿 $f_0$ 的推前。Rao 的一致弱收敛定理断言：若 $mu_i$ 弱收敛于 $mu$ 且族 $\{mu\} union \{mu_i\}_i$ 紧，则对一致有界、逐点等度连续的函数族 $f_i$，
$ op("sup")_i abs(integral f_i dif mu_i - integral f_i dif mu) -> 0. $
等度连续性不可去：$delta_(1/(n+1)) -> delta_0$ 与 $f_i (x) = op("min")(1, (i+1) abs(x))$ 即给出反例。

最后设 $bb(T)^d$ 为 $d$ 维单位加法环面，$h$ 为其 Haar 概率测度，$chi_m$ 为整格频率 $m$ 对应的特征标。

#theorem[环面上的 Weyl 判别][
概率测度族 $mu_i$ 沿任意滤子弱收敛于 $mu$，当且仅当对每个频率 $m$ 有 $integral chi_m dif mu_i -> integral chi_m dif mu$；特别地，$mu_i$ 弱收敛于 $h$ 当且仅当每个非零频率的 Fourier 矩都趋于 $0$。Fourier 矩唯一决定环面上的 Borel 概率测度。
]

经几乎处处连续的坐标图把环面推前到半开盒 $[0, p)^d$，即得模 $p$ 约化的 Weyl 判别。若实随机变量 $X$ 的特征函数在无穷远处趋于 $0$，且对每个非零 $m in bb(Z)^d$ 有 $abs(sum_i m_i g_i (t)) -> infinity$，则向量 $(x_0 (t)_i + g_i (t) X)_i$ 模 $p$ 约化后依分布收敛于盒上的乘积均匀分布。特征函数不消失或某个非零频率组合不散开时结论失效。
