== 高斯测度的结构、比较与积分表示

设 $H$ 为实 Hilbert 空间，$E$ 为可分 Banach 空间，$j : H -> E$ 为连续线性单射且像稠密。对 $l in E^*$，复合 $l compose j$ 由 Riesz 表示定理对应唯一的 $h in H$，这给出连续线性映射 $E^* -> H$，其像在 $H$ 中稠密。

#definition[抽象 Wiener 空间][三元组 $(H, E, mu)$ 称为抽象 Wiener 空间，若 $j : H -> E$ 连续线性、单射且像稠密，$mu$ 是 $E$ 上中心化的高斯概率测度，并且每个 $l in E^*$ 拉回到 $H$ 后是方差为 $1$ 的高斯泛函。]

#theorem[Cameron–Martin–Segal 二分定理][对 $y in E$，记 $mu_y$ 为 $mu$ 经平移 $x |-> x + y$ 的像测度。则 $mu_y$ 关于 $mu$ 绝对连续当且仅当 $y in j(H)$，此时密度为 $x |-> exp(I(h)(x) - norm(h)^2 / 2)$，其中 $h$ 是 $y = j(h)$ 的原像，$I(h)$ 是 Paley–Wiener 积分；若 $y in.not j(H)$，则 $mu_y$ 与 $mu$ 互奇异。]

#proof[映射 $l |-> l$ 按稠密性延拓为等距同构 $I : H -> L^2(mu)$，这就是 Paley–Wiener 积分。平移公式先在有限维高斯空间上直接计算，再由 $L^2$ 逼近过渡到一般情形。]

经典的 Wiener 空间是这一框架的原型：$E$ 为 $[0,1]$ 上在 $0$ 处消失的连续路径空间，$mu$ 为标准 Wiener 测度，$H$ 为绝对连续且弱导数平方可积的路径空间，范数取导数的 $L^2$ 范数，嵌入把 $h$ 送到它在 $[0,t]$ 上的弱导数积分；该嵌入连续、单射且像稠密，逐段线性插值给出稠密性的具体逼近。端点求值在 Riesz 对偶下的像是恒等路径，其 Paley–Wiener 积分几乎处处等于端点求值。有限维内积空间配上标准高斯测度与恒等嵌入同样给出抽象 Wiener 空间。

对角协方差的适当复高斯向量由两倍维数的独立标准实高斯推前得到，其不同坐标相互独立，坐标模的一阶矩为 $sqrt(pi)/2$，两个不同坐标模的交叉矩为 $pi/4$，平方模可积。

#theorem[高斯 Poincaré 不等式][设 $z tilde.eq "CN"(0, v I)$，$f$ 为 $C^1$ 的复值函数且其坐标导数平方可积，则
$ bb(E) norm(f(z) - bb(E) f)^2 <= v sum_i bb(E) lr([ norm(partial_i f(z))^2 + norm(bar(partial_i) f(z))^2 ]) . $
其实值形式以及实标准乘积高斯下的对应变体同样成立。]

分部积分公式 $bb(E)[z_i f(z)] = v bb(E)[bar(partial_i) f(z)]$ 及其共轭变量形式是证明的关键。

比较不等式的共同工具是光滑高斯插值与二元正态的 Plackett 恒等式 $Phi_2(x, y; rho) - Phi(x) Phi(y) = integral_0^rho phi_2(x, y; t) dif t$，它给出二元上尾概率的显式界；多元 Stein 恒等式则把插值导数写成协方差之差。

#theorem[Slepian 比较不等式][设 $U$ 与 $V$ 为中心化高斯向量，各分量方差相等且对一切 $i, j$ 有 $"Cov"(U_i, U_j) <= "Cov"(V_i, V_j)$，则对任意阈值向量 $r$，
$ bb(P)(forall i, U_i <= r_i) <= bb(P)(forall i, V_i <= r_i) . $]

最大值形式、开象限形式、连续轨道过程上的上确界形式，以及列独立高斯阵列的行次序统计量形式，都由同一插值论证得到。Berman 正态比较不等式给出定量版本：联合象限概率之差被协方差之差的绝对值控制，协方差相同时两端同时为零，故界是尖锐的。

积分表示方面，标准高斯上尾函数满足 Craig 公式
$ Q(x) = 1/pi integral_0^infinity exp(-(x^2 / 2)(t^2 + 1)) / (t^2 + 1) dif t . $
Rayleigh 衰落情形的乘积积分由 Taricco–Biglieri 权重
$ B_G(delta) = 4^(-G) sum_(l=0)^(G-1) binom(G - 1 + l, l) (2/(1 + delta))^(G - l) $
控制：该权重非负、随 $delta$ 单调递减，并在 $delta = 0$ 与 $delta = 1$ 处有显式值；Alouini–Simon 积分 $1/pi integral_0^infinity ((t^2+1)(1+delta t^2)^G)^(-1) dif t$ 恰等于 $B_G(sqrt(delta))$，由此得到相应的乘积上界。指数倾斜与平移的高斯区间积分及其一阶、二阶变体都有用上尾函数或误差函数表示的闭式，半直线情形归结为 $integral_(-infinity)^a phi(x) dif x = Q(-a)$。高斯平滑的 ReLU 函数 $g(b) = bb(E) max(Z + b, 0)$ 具有闭式 $g(b) = phi(b) + b Phi(b)$，导数为 $Phi(b)$，并满足反射恒等式 $g(-b) = g(b) - b$；它光滑且严格递增，因而在正半轴上有严格递增的反函数，且比值 $g(b)/Phi(b)$ 严格递增。

在过程一侧，趋于零的凸序列给出半正定的平稳 Toeplitz 核，Mittal–Ylvisaker 凸截断保持这一性质，而满足 $r_0 = 1$ 且趋于零的平稳相关序列在正滞后处一致严格小于 $1$。

#theorem[高斯过程的连续修正与路径空间律][设 $X$ 为 $bb(R)^d$ 上中心化的高斯过程，其协方差核 $K$ 在每个紧立方体上满足 $K(u,u) + K(v,v) - 2 K(u,v) <= C norm(u - v)^alpha$，$alpha > 0$。则 $X$ 有连续修正，并且在 $C(bb(R)^d, bb(R))$ 上存在以 $K$ 为协方差的中心高斯 Borel 概率测度；线性增量情形即 $alpha = 1$。在局部紧第二可数空间 $T$ 上，$C(T, bb(R))$ 上由同一均值与协方差确定的两个高斯路径测度相等。]

偶数阶绝对增量矩由增量方差与双阶乘给出，这正是连续性判据的输入。沿保基点的连续映射作数乘拉回，路径测度仍由拉回后的均值与协方差唯一确定。此外，若紧伪度量空间上独立中心随机变量级数的部分和在连续函数空间中依概率收敛，则它几乎必然按一致范数收敛；对连续轨道的高斯过程及其 Karhunen–Loève 展开同样成立。

最后，$d$ 个最大坐标能量满足变分刻画 $"Top"_d(a) = max_(abs(S) = d) sum_(i in S) a_i = inf_(tau >= 0) (d tau + sum_i (a_i - tau)_+)$，并有层蛋糕表示 $integral_0^infinity min(d, N(t)) dif t$，其中 $N(t)$ 是超过 $t$ 的坐标个数。标准乘积高斯下加权平方和的期望为 $sum_i lambda_i$。Mallat–Zeitouni 猜想比较非增方差向量经正交变换前后的最大坐标能量期望，其重构误差形式与保留能量形式由正交变换保持范数而互相等价。
