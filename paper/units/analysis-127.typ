== 周期 Sobolev 空间与 Nazarov–Jaming 不确定性原理

设 $d >= 1$，$L > 0$，记周期为 $L$ 的 $d$ 维环面为 $bb(T)^d_L = bb(R)^d slash (L bb(Z)^d)$，其上赋以伸缩后的 Haar 测度。对波矢 $k in bb(Z)^d$ 记 $xi_k = 2 pi k / L$，并以 $c_k(u)$、$s_k(u)$ 表示 $u in L^2(bb(T)^d_L)$ 的余弦系数与正弦系数。

#definition[周期 Sobolev 空间][对整数 $m >= 0$，$H^m_"per"(bb(T)^d_L)$ 是由满足
$ sum_(k in bb(Z)^d) (1 + norm(xi_k)^2)^m (c_k(u)^2 + s_k(u)^2) < infinity $
的 $u in L^2(bb(T)^d_L)$ 构成的空间，赋以由该级数给出的 Hilbert 范数。]

当 $m = 0$ 时由 Parseval 恒等式回到 $L^2$。若 $m_1 <= m_2$，则 $H^(m_2)_"per"$ 连续嵌入 $H^(m_1)_"per"$；有限频率的对称截断沿有限波矢集合的滤子收敛到恒等。把这一理论逐坐标搬到任意有限维实 Hilbert 空间 $E$ 上，即得向量值空间 $H^m_"per"(bb(T)^d_L; E)$，其梯度能量为各坐标能量之和。

#theorem[嵌入与紧性][若 $m_1 < m_2$，则嵌入 $H^(m_2)_"per" arrow.r.hook H^(m_1)_"per"$ 是紧算子。任一有界序列可取子列在 $H^(m_1)_"per"$ 中强收敛、在 $H^(m_2)_"per"$ 中弱收敛，且零均值条件在弱极限下保持。]

实值偶符号 $sigma$ 满足 $norm(sigma(k)) <= C (1 + norm(xi_k)^2)^s$ 时，定义连续算子 $H^(m + 2 s)_"per" -> H^m_"per"$，其作用是逐系数乘以 $sigma(k)$；偶符号与奇符号的复合按符号相乘，对称性、斜对称性与非负性均由符号的逐点性质给出。特别地，周期 Laplace 算子对应符号 $- norm(xi_k)^2$，坐标偏导数对应奇符号 $2 pi k_j / L$，而 $H^1$ 范数的平方等于 $L^2$ 范数平方与梯度能量之和。

#lemma[周期 Poincaré 不等式][对零均值的 $u in H^1_"per"(bb(T)^d_L)$，有
$ (2 pi / L)^2 norm(u)_(L^2)^2 <= integral_(bb(T)^d_L) norm(nabla u)^2 dif x. $]

椭圆符号在两侧均被 $(1 + norm(xi_k)^2)^s$ 控制时给出同构 $H^(m + 2 s)_"per" arrow.l.r.double H^m_"per"$，由此得到周期 Laplace 算子的椭圆正则性；零均值子空间上的相应结论只需在非零波矢处控制符号。格点级数 $sum_k (1 + norm(xi_k)^2)^(-s)$ 在 $2 s > d$ 时收敛，这给出如下的嵌入结论。

#proposition[Sobolev 嵌入][若 $2 m > d$，则 $H^m_"per"(bb(T)^d_L)$ 连续嵌入 $C^0(bb(T)^d_L) inter L^infinity$，并因此嵌入每个有限的 $L^p$ 空间。当 $d <= 3$ 时，$H^1_"per"$ 连续嵌入 $L^6$，并成立 Ladyzhenskaya 型估计
$ integral_(bb(T)^d_L) u^4 dif x <= C norm(u)_(L^2) norm(u)_(H^1)^3. $
对 $d <= 3$，$H^2_"per"$ 满足 Agmon 型的 $L^infinity$ 界；其连续代表在三维时为 $1/2$-Hölder 连续，在二维时为任意指数小于 $1$ 的 Hölder 连续。]

#example[单位圆周上的 Helmholtz 核][一维周期算子 $1 - partial_x^2$ 的 Green 核为
$ g(x) = cosh(tilde(x) - 1 slash 2) / (2 sinh(1 slash 2)), $
其中 $tilde(x) in [0, 1)$ 是 $x$ 模 $1$ 的代表元。核 $g$ 是周期的连续偶函数，积分为 $1$，其导数在整数点处有跃度 $-1$ 且绝对值不超过 $1 slash 2$。卷积算子 $f mapsto g * f$ 是 $1 - partial_x^2$ 在周期函数类中的逆：若 $f$ 连续且以 $1$ 为周期，则 $g * f$ 属于 $C^2$ 且满足 $u - u'' = f$；这样的周期古典解唯一。]

#definition[有界符号的 Hankel 算子][设 $E$ 是有限维实内积空间，$Omega subset E$。Paley–Wiener 空间 $"PW"(Omega)$ 是 $L^2(E)$ 中 Fourier 变换的支集含于 $Omega$ 的函数构成的闭子空间。对 $psi in L^infinity(E)$，定义
$ H_psi f = P_Omega (psi dot f(- dot)), $
其中 $P_Omega$ 是到 $"PW"(Omega)$ 的正交投影。]

#theorem[Hankel 算子的伴随][映射 $psi mapsto H_psi$ 是从 $L^infinity(E)$ 到 $"PW"(Omega)$ 上有界算子空间的连续线性映射，且
$ H_psi^* = H_(psi^*), quad psi^*(t) = overline(psi(-t)). $
若 $psi$ 可积且其 Fourier 变换亦可积，则 $H_psi$ 的作用可写成 Fourier 侧的核公式；每个这样的算子都由 $Omega$ 内部的两倍和上的某个分布表示，因而是抽象意义下的 Hankel 算子。]

#lemma[环面上的 Turán $L^2$ 引理][设 $P$ 是频率落在有限集 $S subset bb(Z)^d$ 中的三角多项式，$E subset [0, 1)^d$ 可测且测度为正。则 $integral_E norm(P)^2 dif x$ 被一个只依赖于 $norm(S)$ 与 $E$ 的测度的常数控制；当 $E$ 的测度不小于 $1 slash 2$ 时，该常数可取 $2^(16 norm(S))$。]

#proof[把 $P$ 周期化并用 Zak 变换化为晶格上的函数；在恒等矩阵附近宽度为 $delta = 1 / (8 d dot d!)$ 的盒子中选取剪切矩阵 $M$，其行列式介于 $1 slash 2$ 与 $2$ 之间，使加权格点重数不超过平均值，再结合 Turán 引理即得所需估计，其余情形由对称性得到。]

#theorem[Nazarov–Jaming 定量不确定性原理][设 $E$ 是非平凡的有限维实内积空间，$f in L^2(E)$。若 $cal(F) f$ 在有限测度的可测集 $B$ 外几乎处处为零，则对任意可测集 $A$，存在只依赖于维数的常数 $C > 0$ 使
$ integral_A norm(f)^2 dif x <= C exp(C dot m(A) m(B)) integral_(E without A) norm(f)^2 dif x, $
其中 $m$ 为 Lebesgue 测度。]

#proof[一维情形由 Mahler 导数不等式 $M(p') <= d dot M(p)$ 与环面上的 Turán 引理给出。高维情形把测度乘积分支与平均宽度分支结合起来：前者用周期化的 Zak 变换和格点重叠平均，后者用极坐标下沿各方向的线截面界；两种估计给出同一形式的不等式，交换 $f$ 与 $cal(F) f$ 即得双侧形式。]
