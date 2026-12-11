== 带限函数、几乎周期函数与傅里叶逼近

设 $E$ 为有限维实内积空间，$H$ 为复希尔伯特空间。角频率 Bochner–傅里叶变换由 $(cal(F)_B f)(xi) = (2 pi)^(-d/2) integral_E e^(-i lr(chevron.l x, xi chevron.r)) f(x) dif x$ 给出，它在 $L^2(E; H)$ 上延拓为酉等价，并在 $L^1 inter L^2$ 上几乎处处与此积分一致；相应的 Parseval 恒等式、反射反演公式与高斯不动点性质随之成立。

#definition[带限函数][设 $sigma >= 0$。若 $f in L^2(E; H)$ 的傅里叶变换在 $lr(\{ xi in E | norm(xi) > sigma \})$ 上几乎处处为零，则称 $f$ 为 $sigma$-带限的。]

带限函数属于所有阶的 Sobolev 空间，因而几乎处处等于光滑函数；其平方可积谱支集有界，故逆变换可写成显式积分。在实直线上，核 $k_sigma (t) = (sigma / pi) "sinc" (sigma t)$ 是 $sigma$-带限的，满足再生性质 $integral f(t) k_sigma (t - s) dif t = f(s)$（$f$ 连续且 $sigma$-带限）与 $integral k_sigma (t)^2 dif t = sigma / pi$；而高斯函数对任何带宽都不带限。

#theorem[Bernstein 不等式][设整函数 $F$ 满足 $norm(F(z)) <= M e^(sigma abs("Im" z))$，$sigma >= 0$。则对任意 $x in bb(R)$ 有 $norm(F'(x)) <= sigma M$；若 $f$ 为连续 $sigma$-带限函数且 $norm(f) <= M$，则 $norm(f^((N))(x)) <= sigma^N M$。]
#proof[由 Phragmén–Lindelöf 原理把实轴上的界延拓到半平面，再用半径 $N / sigma$ 圆上的 Cauchy 估计；带限情形经整延拓化归。迭代差分给出样本收缩界 $norm((Delta_T^N f)(x)) <= (T sigma e)^N M$。]

对有界连续函数，若其缓增分布的傅里叶变换在支集与 $I$ 不交的一切 Schwartz 函数上为零，则称它分布带限于 $I$。当 $I$ 紧时，范数不超过 $1$ 的此类函数在局部一致度量下构成紧空间，其中元素满足只依赖于 $I$ 的一致 Lipschitz 界；平移保持谱支集，复共轭把谱支集反射为 $-I$。若 $2 a d < 1$，带限于 $[-a, a]$ 的有界连续函数由其在格点 $d bb(Z)$ 上的取值唯一确定；临界情形 $2 a d = 1$ 失效，$x |-> sin(pi x / d)$ 即为反例。

在周期为 $T$ 的加法圆周上，用归一化 Haar 概率测度定义傅里叶系数 $hat(f)(n)$。

#theorem[Hausdorff–Young 不等式][设 $1 <= p <= 2$，$q$ 为其共轭指数。则 $f |-> hat(f)$ 是 $L^p$ 到 $ell^q(bb(Z))$ 的压缩算子，范数恰为 $1$；$p = 2$ 时为等距。]
#proof[端点 $p = 1$ 来自逐点界 $norm(hat(f)(n)) <= integral norm(f(theta)) dif theta$，$p = 2$ 即 Parseval 恒等式，中间情形由插值得到；单模特征给出等号。]

Bernstein 定理断言，圆周上指数 $alpha > 1 / 2$ 的 Hölder 函数具有绝对收敛的傅里叶级数，并逐点无条件收敛到自身；Lipschitz 情形是其特例，偶函数则化为余弦级数。圆周上的 Sobolev 乘子按符号逐频作用，绝对导数 $|D|$ 以 $2 pi abs(n) / T$ 为符号，正频与负频投影给出 Hardy 分解；光滑实函数乘法与 Hardy 投影的交换子在高频处按任意幂次衰减。

#definition[Bohr 几乎周期函数][设 $E$ 为半赋范加法交换群。连续函数 $f : E -> F$ 称为 Bohr 几乎周期的，如果对每个 $epsilon > 0$，其 $epsilon$-几乎周期集 $lr(\{ tau in E | forall x, norm(f(x + tau) - f(x)) < epsilon \})$ 相对稠密。]

#theorem[Bochner 定理][设 $E$ 为真空间，$f$ 有界连续。则 $f$ 几乎周期当且仅当其平移族在有界连续函数空间中完全有界；若 $F$ 完备，则等价于平移族的闭包紧。]
#proof[正向由几乎周期集的相对稠密性构造有限 $epsilon$-网；反向由完全有界性提取相对稠密的几乎周期。]

实直线的 Bohr 紧化实现为 $bb(T)^bb(R)$ 中全体（不必连续）同态构成的闭子群，其上赋归一化 Haar 概率测度；特征 $chi_lambda$ 给出它的全部连续特征，并生成一致稠密的 $*$-子代数。Besicovitch 空间 $"AP"^2(bb(R))$ 是三角多项式在平均内积下的完备化，它与 $L^2(bb(R)_B)$ 及 $ell^2(bb(R))$ 酉同构；Bochner–Fejér 核给出保持 Bohr 谱包含关系的三角多项式一致逼近。几乎周期函数对有限乘积、和与一致极限封闭，有限族共享相对稠密的几乎周期集，而在无穷远处消失的几乎周期函数只有零。

其余方向各有一个明确结论。Carleman 唯一性定理说，满足指数型增长界并在一列正实数 $lambda_n$ 上消失的整函数，在 $liminf_(n -> infinity) n / lambda_n > sigma / pi$ 时恒为零，由此得到非谐指数族在 $[-sigma, sigma]$ 上的完备性，以及 Nyquist 间距下的双边正交基；临界密度下结论失效。Chang 的大谱定理断言，有限交换群上子集 $A$ 的 $alpha$-大谱中，离解子集的大小受 $alpha^(-2) log(abs(G) / abs(A))$ 控制，且存在少量特征生成其大谱。Sahasrabudhe 的有界复杂度定理指出，整系数取自有限集且零点个数有界的三角多项式，其频率区间可分成少于 $D$ 段，使系数在每段上以 $D$ 为周期；两个假设都不可去。坐标盒上的傅里叶模式关于归一化体积正交归一，并满足 Parseval 恒等式、卷积公式与逐点反演；欧氏球与环的示性函数的傅里叶变换由 Bessel 函数给出。单位圆上，等距配置对系数在 $1 + X$ 中非负的多项式势是普遍最优的。此外还有交错对数与锯齿级数的逐点收敛与可积控制、块状卷积与分块离散傅里叶变换的反演和 Parseval 恒等式、Abel 正则化的尾矩反演，以及实解析函数次水平集的非集中估计。
