== 正定序列、傅里叶反演与 Bochner 空间中的紧性

#definition[正定序列与主 Toeplitz 矩阵][设 $phi : bb(Z) -> bb(C)$ 为双侧复序列。对 $N in bb(N)$，称
$ T_N (phi) = lr(( phi(j-k) ))_(j,k<N) $
为 $phi$ 的 $N$ 阶主 Toeplitz 矩阵。若对任意 $N$ 与 $v in bb(C)^N$ 都有
$ sum_(j,k<N) overline(v_j) phi(j-k) v_k >= 0 , $
则称 $phi$ 在 $bb(Z)$ 上正定；这等价于每个 $T_N(phi)$ 半正定。]

圆周 $bb(T)$ 上有限 Borel 测度 $mu$ 的 Herglotz 变换
$ H_mu (w) = integral_(bb(T)) frac(z+w, z-w) dif mu (z) $
在单位圆盘内全纯，其实部为 Poisson 核的积分
$ op("Re") H_mu (w) = integral_(bb(T)) frac(1 - abs(w)^2, abs(z-w)^2) dif mu (z) , $
其幂级数系数由 $mu$ 的整数矩给出。

#theorem[Herglotz 表示定理与 Carathéodory–Toeplitz 定理][
（1）序列 $phi$ 正定当且仅当存在 $bb(T)$ 上唯一的有限 Borel 测度 $mu$，使 $phi(n) = integral z^n dif mu(z)$ 对一切 $n in bb(Z)$ 成立；当 $phi(0) = 1$ 时 $mu$ 为概率测度。\
（2）设 $c : bb(N) -> bb(C)$，$tilde(c)$ 为其 Carathéodory Hermite 延拓，即 $tilde(c)(0) = 2 op("Re") c_0$、$tilde(c)(n) = overline(c_n)$、$tilde(c)(-n) = c_n$。则下列条件等价：$tilde(c)$ 正定；存在 $bb(T)$ 上表示 $tilde(c)$ 的有限 Borel 测度；幂级数 $sum_(n>=0) c_n w^n$ 在单位圆盘内收敛且实部非负。]

#proof[有限维矩问题给出相容的有限测度族，紧性与弱极限给出表示测度；三角多项式在圆周上稠密，故整数矩或 Herglotz 变换相同的两个有限测度必相等。将 Herglotz 变换展开为幂级数并比较系数，即得（2）中各项的等价性。]

例如 $phi(n) = r^(abs(n))$（$0 <= r < 1$）正定；而 $phi(n) = 2^(abs(n))$ 的二阶主矩阵 $mat(delim: "(", 1, 2; 2, 1)$ 不是半正定的，可见 Hermite 对称性与原点处的严格正性并不足以保证正定性。

反演理论始于特征函数 $hat(mu)(t) = integral e^(i t x) dif mu(x)$。对 $a<b$ 与 $T>0$ 置
$ psi_(a,b)(t) = integral_a^b e^(- i t u) dif u , quad I_T (mu; a,b) = frac(1, 2 pi) integral_(-T)^T psi_(a,b)(t) hat(mu)(t) dif t . $

#theorem[Lévy 傅里叶–Stieltjes 反演定理][设 $mu$ 为 $bb(R)$ 上有限 Borel 测度，$a<b$。则当 $T -> infinity$ 时
$ I_T (mu; a,b) -> mu((a,b)) + frac(1,2) mu({a}) + frac(1,2) mu({b}) . $
若 $hat(mu)$ 在 $bb(R)$ 上可积，则 $mu$ 无原子，且
$ mu((a,b]) = frac(1, 2 pi) integral_(bb(R)) psi_(a,b)(t) hat(mu)(t) dif t , $
此时右端是绝对收敛的积分。]

#proof[由 Fubini 定理，$I_T (mu;a,b) = integral K_T (x) dif mu(x)$，其中 $K_T (x) = pi^(-1) integral_(T(x-b))^(T(x-a)) "sinc" v dif v$。Dirichlet 积分的一致有界性与 $K_T$ 逐点收敛到带半权端点的区间示性函数，使控制收敛定理适用。]

令左端点趋于负无穷，即得 Gil-Pelaez 反演：概率测度 $mu$ 的分布函数为
$ F_mu (x) = frac(1,2) + frac(1, pi) integral_0^infinity op("Im")(e^(- i omega x) hat(mu)(omega)) / omega dif omega , $
在 $x$ 处的原子只计一半权重。对两个无原子概率测度之差应用同一公式，若 $norm(hat(mu)(t) - hat(nu)(t)) / t$ 在 $(0,infinity)$ 上可积，则
$ op("sup")_x abs(F_mu (x) - F_nu (x)) <= frac(1, pi) integral_0^infinity norm(hat(mu)(t) - hat(nu)(t)) / t dif t . $

把频率窗口换成对称区间并作调制平均
$ A_T (mu; x_0) = frac(1, 2T) integral_(-T)^T e^(- i t x_0) hat(mu)(t) dif t , $
则 $A_T$ 等于扩张 sinc 核的空间积分，故 $A_T (mu;x_0) -> mu({x_0})$。记 $mu^*$ 为 $mu$ 与其反射测度的卷积。

#theorem[Wiener 原子质量定理][设 $mu$ 为 $bb(R)$ 上有限 Borel 测度。则 $mu^*$ 在原点处的质量为 $sum_x mu({x})^2$，并且
$ frac(1, 2T) integral_(-T)^T norm(hat(mu)(t))^2 dif t -> sum_x mu({x})^2 quad (T -> infinity) . $
特别地，$mu$ 无原子当且仅当左端的二次平均趋于 $0$。]

#proof[对 $mu^*$ 在原点处应用点质量恢复公式，并用 $hat(mu^*) = abs(hat(mu))^2$。]

在 $L^2$ 层面，有限测度 $mu$ 的特征函数属于 $L^2(bb(R))$ 当且仅当 $mu$ 关于 Lebesgue 测度绝对连续且密度 $f$ 属于 $L^2(bb(R))$；此时
$ integral abs(f(x))^2 dif x = frac(1, 2 pi) integral abs(hat(mu)(xi))^2 dif xi . $
特别地，$norm(hat(mu)(xi)) <= C (1 + abs(xi))^(-M)$（$M > 1/2$）蕴含这一结论。

在 $d$ 维实内积空间 $E$ 上，谱密度变换与协方差变换逐元定义。

#theorem[Cramér 谱密度定理][设 $C : E -> M_n (bb(C))$ 逐元连续且逐元可积。则 $C$ 是矩阵值正定核，即对任意有限组 $s_k in E$ 与 $a_k in bb(C)^n$ 有
$ sum_(k,l) lr(chevron.l a_k, C(s_k - s_l) a_l chevron.r) >= 0 , $
当且仅当存在逐元可积、几乎处处半正定的矩阵值函数 $f$，使
$ C(h) = integral_E e^(i lr(chevron.l omega, h chevron.r)) f(omega) dif omega . $
此时 $f$ 由
$ f(omega) = frac(1, (2 pi)^d) integral_E e^(- i lr(chevron.l omega, h chevron.r)) C(h) dif h $
唯一确定。]

#proof[充分性由逐元积分得到；必要性对每个矩阵元应用标量的傅里叶反演与唯一性，再由正定核的逐元性质推出密度几乎处处半正定。]

一维情形中，三角帐篷核 $Lambda_a (t) = max(0, 1 - abs(t)/a)$ 正定。由二进帐篷函数的凸组合逼近可得 Pólya 判据：偶函数 $f$ 若在 $[0,infinity)$ 上凸、非负、有界且在 $0$ 处连续，则连续且正定，因而是某个唯一有限测度的特征函数；对称 $alpha$-稳定分布（$0 < alpha <= 1$）的特征函数即属此列。

在局部紧 Hausdorff 交换群 $G$ 上，连续特征标分离点，故有限 Borel 测度由其 Fourier–Stieltjes 变换唯一确定；该变换对卷积相乘，并可经 Jordan 分解线性延拓到有限符号测度。在实内积空间 $E$ 上，沿方向 $v$ 的边缘测度 $pi_v (mu)$ 满足 $hat(pi_v (mu))(s) = hat(mu)(s v)$，于是 Cramér–Wold 定理断言：完备可分 Borel 实内积空间上两个有限 Borel 测度相等，当且仅当沿每个方向的一维边缘测度都相等。逐射线正定却不足以推出联合正定：$bb(R)^3$ 上的 $Psi(x) = max(0, 1 - sum_i abs(x_i))$ 的每个一维切片都正定，但取七个点与权 $-2,1,1,1,1,1,1$ 所得的二次型为负。

紧性部分以规范锥为框架。设 $B$ 为实赋范空间，$X subset B$ 为对非负数乘封闭的锥，配有非负正齐次的规范 $p$。若 $lr(\{ x in X | p(x) <= 1 \})$ 的闭包紧，则称 $X$ 紧规范；此时 $norm(x) <= C p(x)$。由单射线性算子诱导的锥紧规范，当且仅当该算子为紧算子。

#theorem[Kolmogorov–Riesz–Aubin–Simon 紧性判据][设 $E$ 为有限维实赋范空间，$mu$ 为其加法 Haar 测度，$B$ 为实 Banach 空间，$1 <= p < infinity$。子集 $F subset L^p (E, mu; B)$ 全有界，当且仅当 $F$ 有界、$L^p$-等度消失（球外的 $L^p$ 质量在 $F$ 上一致趋于零）且 $L^p$-等度连续（平移在 $F$ 上一致趋于零）。]

#proof[必要性由连续映射保持全有界得到。充分性先截断到有界可测集，再以平移平均逼近，最后由 Bochner 积分值的全有界性与度量逼近引理拼出有限 $epsilon$-网。]

若 $F$ 的成员几乎处处取值于紧规范锥 $X$ 且规范范数一致有界，则全有界；结合 Rellich–Kondrachov 嵌入，这给出 $W_0^(1,2)(0,1) arrow.r.hook L^2(0,1)$ 这一无限维例子。相容嵌入的 Ehrling 型不等式给出 $norm(iota_B x) <= eta p(x) + c norm(iota_Y x)$，其中 $eta > 0$ 任意。在 $(0,T)$ 上，有界且区间 $L^p$-等度连续的族经零延拓后仍全直线等度连续，有界性不可省略；同一区间上由 $L^infinity$ 控制可得尖锐的 $L^2$ 估计，并推出逐点、$L^infinity$ 与 $L^2$ 三种形式的 Bochner 时间型 Poincaré 不等式。
