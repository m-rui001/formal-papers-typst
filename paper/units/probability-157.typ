== 整条直线上的随机热方程：Walsh 积分、矩估计与 Trotter 分裂

设 $(Omega, cal(F), mu)$ 为概率空间，$(cal(F)_t)_(t in bb(R))$ 为滤流，$W$ 为时空白噪声，即满足
$ bb(E)[W(f) W(g)] = integral_(bb(R)^2) f(s, y) g(s, y) dif y dif s $
的等距高斯过程。称 $W$ 关于该滤流是因果的，若对每个 $t$，$W$ 在半空间 $\{ s > t \}$ 上生成的 σ-代数与 $cal(F)_t$ 独立。称被积函数 $H(s, y, omega)$ 可预测，若它关于时空与样本的乘积可测结构可测，且对几乎处处的 $(s, y)$，$H(s, y, omega)$ 关于 $cal(F)_s$ 可测。记 $cal(P)_T$ 为支撑在 $(0, T] times bb(R)$ 上的平方可积可预测被积函数所成的空间。

#definition[适应 Walsh 积分算子][对时空矩形 $A subset (s, r] times bb(R)$ 与有界 $cal(F)_s$-可测的 $Y$，令 $J(1_A Y) = Y W(1_A)$。称线性映射 $J : cal(P)_T -> L^2(mu)$ 为适应 Walsh 积分算子，若它在上述简单被积函数上由该式给出，且对一切 $H in cal(P)_T$ 满足等距性 $bb(E)[J(H)^2] = integral H^2 dif nu$，其中 $nu$ 为时空 Lebesgue 测度。]

可预测阶梯函数在 $cal(P)_T$ 中按 $L^2(nu)$ 稠密，因此简单被积函数上的随机积分可以按等距性连续延拓。

#theorem[存在性与唯一性][对任意因果时空白噪声，存在适应 Walsh 积分算子 $J$。它满足极化恒等式
$ bb(E)[J(H_1) J(H_2)] = integral H_1 H_2 dif nu, $
且由同一白噪声驱动的任意两个适应 Walsh 积分算子在每个 $H in cal(P)_T$ 上几乎处处相等。]

#proof[在简单被积函数上构造积分并用阶梯函数的稠密性取极限；唯一性由等距性推出。]

这套积分的演算规则与 Itô 积分平行。乘积公式 $J(psi dot Y) = Y dot W(psi)$ 对支撑在 $(a, b] times bb(R)$ 上的 $psi in L^2(nu)$ 与 $cal(F)_a$-可测的 $Y in L^2(mu)$ 成立，并可延拓到无界的 $L^2$ 乘子；未来局部化 $J(1_(s > r) Y H) = Y J(1_(s > r) H)$ 与事件局部化给出条件零均值与相应的鞅结构。随机 Fubini 定理允许对任意 σ-有限参数空间上的 Bochner 积分与 $J$ 交换次序。连续适应过程给出的被积函数自动可预测；时间平移 $cal(F)_t^((t_0)) = cal(F)_(t + t_0)$ 与 $(tau_(t_0) H)(s, y, omega) = 1_(s > t_0) H(s - t_0, y, omega)$ 保持可预测性。

#lemma[奇异 Volterra 核的 Gronwall 不等式][对标准核 $K(t, s) = (t - s)^(-1/2)$ 与窄楔核 $tilde(K)(t, s) = ((t - s) s)^(-1/2)$，相应的 Volterra–Gronwall 不等式成立：若非负函数 $f$ 满足 $f(t) <= a(t) + c integral_0^t K(t, s) f(s) dif s$，则 $f$ 被 $a$ 与核 $K$ 的二重迭代卷积所控制。]

#proof[对核作 Abel 变换，用 Tonelli 定理交换积分次序，并对所得不等式再迭代一次。]

#theorem[Walsh 积分的 BDG 不等式][对每个 $m >= 1$，存在只依赖于 $m$ 的常数 $C_m > 0$，使对一切 $H in cal(P)_T$ 都有
$ bb(E)[abs(J(H))^(2m)] <= C_m bb(E)[lr(( integral H^2 dif nu ))^m]. $]

#proof[先对正交的有限程阶梯被积函数展开 $2m$ 次矩，并用中心高斯偶次矩 $bb(E)[Z^(2j)] = 2^j Gamma(j + 1/2) / sqrt(pi)$ 估计二项式系数和；再用位移二进胞腔平均与截断量子化逼近一般可预测被积函数，借助依测度收敛取极限。]

离散化框架如下。取 $Delta t = T / (N + 1)$，$h = sqrt(Delta t)$，$t_k = k Delta t$，空间胞腔 $I_j = (a_j, a_j + h]$，$a_j = (j - (N + 1)) h$，$j$ 遍历 $2 (N + 1)$ 个指标，胞腔上的噪声方差参数为 $sigma^2 = lambda^2 h$。指数 Trotter 分裂格式为
$ U_(k+1)(omega, x) = integral_(bb(R)) G_alpha(Delta t, x - y) M_k(omega, y) U_k(omega, y) dif y, $
其中 $G_alpha$ 为热核，$M_k(omega, y) = op("exp")((lambda / h) W_(k, j)(omega) - sigma^2 / 2)$ 当 $y in I_j$。

#theorem[指数 Trotter 分裂格式的一致估计][设初值 $U_0$ 关于 $cal(F)_0$ 与空间变量联合可测、非负，并满足 $bb(E)[U_0(y)^2] <= C_0 op("exp")(c abs(y))$。则存在与 $N$ 无关的常数，使离散解与离散 Walsh 被积函数的加权二阶矩一致有界；并且当 $N -> infinity$ 时，胞腔平均的离散 Trotter 被积函数在加权时空 $L^2$ 中关于 $(m, x)$ 一致收敛到 mild 方程的 Duhamel 被积函数。]

#proof[逐步估计使用离散 Volterra 和的界 $sum_(r=1)^m (Delta t) / sqrt(r Delta t) <= 2 sqrt(m Delta t)$ 及其指数加权形式 $sum_(r=1)^m Delta t op("exp")(- beta r Delta t) / sqrt(r Delta t) <= 5 / sqrt(beta)$，误差项用 $(a - b)^2 <= 2 a^2 + 2 b^2$ 拆分后按时间层分解求和。]

mild 解的先验估计同样来自 BDG 不等式：整条直线上的 Walsh 卷积具有加权 $L^(2m)$ 矩界；取 $m = 7$、指数 $q = 3$ 时得到二维 Kolmogorov 增量界，而加权 $L^2$ 差分估计是压缩的。这些界与上述 Gronwall 引理一起构成 mild 解构造和离散误差估计的输入。

#theorem[鞅问题解与 mild 解的等价性][整条直线上的 Bertini–Giacomin 鞅问题的解与整条直线随机热方程的 mild 解相互对应，并且路径分布唯一。]

#proof[在磨光的 Duhamel 恒等式中令下截断 $a_n$ 递减趋于 $0$、末端磨光尺度 $delta_n$ 递减趋于 $0$ 取极限。]

正时间上的鞅解接口由整条直线与窄楔两种情形共同满足，其生成元内积等距把鞅问题与 Dirichlet 型算子联系起来；全时间因果白噪声可提升到乘积空间上的滤流。
