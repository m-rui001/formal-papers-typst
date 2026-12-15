== 区间交换、Rauzy–Veech 归纳与平直曲面测度

#definition[区间交换与 Rauzy–Veech 归纳][
设 $cal(A)$ 为有限字母表，$pi=(pi_t,pi_b)$ 是顶、底两个排序，$lambda=(lambda_alpha)$ 为严格正长度向量。记
$
I_alpha^t = [sum_(pi_t(beta)<pi_t(alpha)) lambda_beta,\ sum_(pi_t(beta)<=pi_t(alpha)) lambda_beta),quad
I_alpha^b = [sum_(pi_b(beta)<pi_b(alpha)) lambda_beta,\ sum_(pi_b(beta)<=pi_b(alpha)) lambda_beta).
$
若顶、底排序无共同前缀，则称 $pi$ 不可约。令 $Omega^pi_(alpha,beta)$ 在 $pi_t(alpha)<pi_t(beta)$ 且 $pi_b(alpha)>pi_b(beta)$ 时为 $1$，在反向时为 $-1$，其余为 $0$，并置 $w(pi,lambda)=Omega^pi lambda$。变换 $T_(pi,lambda)$ 在每个 $I_alpha^t$ 上平移 $w(pi,lambda)_alpha$。记 α_t=π_t^{-1}(m−1), α_b=π_b^{-1}(m−1)。一步 Rauzy–Veech 归纳比较 $lambda_(alpha_b)$ 与 $lambda_(alpha_t)$，按较短者循环更新排序并剪切长度（另一情形由顶底交换共轭得到），同时配以初等整数矩阵 $B(pi,lambda)$。
]

#theorem[区间交换与 Rauzy–Veech 动力学][
顶子区间互不相交且并为 $J(lambda)=[0,abs(lambda))$，故 $T_(pi,lambda)$ 是 $J(lambda)$ 上的双射，Borel 可测且保持 Lebesgue 测度。一步归纳保持不可约性与长度正性，满足 $B(pi,lambda)lambda'=lambda$、$op("det") B(pi,lambda)=1$ 及总长收缩公式，并给出辛同余 $B^T Omega^pi B=Omega^(pi')$。迭代矩阵构成乘性余循环；对不可约 $pi$，除可数多个真线性子空间外，几乎所有正长度向量都可无限归纳。若互不相交的余循环块上反复出现各项至少为 $1$ 的正整数矩阵，则迭代总长趋于 $0$，变换无周期点且唯一遍历，唯一不变概率为归一化 Lebesgue 测度。归一化归纳在 Rauzy 类与单纯形之积上具有无限遍历不变测度，它与计数测度乘单纯形测度的乘积相互绝对连续，并推出几乎处处轨道稠密。
]

#definition[周期坐标与正锥][
闭曲面的三角剖分满足 $|F|=2(2g-2+|V|)$ 与离散 Gauss–Bonnet 恒等式 $sum_v kappa_v=2g-2$；相对同调商去边界后，其秩为 $2g+|V|-1$。对有向边类 $e_(f,0),e_(f,1),e_(f,2)$，在 $xi in op("Hom")(H,bb(C))$ 上定义三角面积
$
A_f(xi)=1/2 op("Im")(overline(xi(e_(f,0))) xi(e_(f,1))),
$
并令正周期锥为所有 $A_f(xi)>0$ 的 $xi$ 所成集合。取同调群的整数基即得周期坐标。
]

上述锥在周期映射空间中开且在正伸缩下不变；面积按 $r^2$ 缩放，而每个非零边周期在面关系和为零时仍不为零。相应的 Riemann 双线性面积 $sum_j op("Im")(overline(A_j) B_j)$ 被 $"SL"_2(bb(R))$ 保持，并在 $bb(R)$ 矩阵作用时按行列式缩放。特别地，周期空间 $bb(C)^d$ 上的标记变换 $ "GL"_d(bb(Z))$ 保持 Lebesgue 测度，而 $g in "GL"_2^+(bb(R))$ 将其缩放 $(op("det") g)^d$ 倍。

设连续正面积函数 $A$ 满足 $A(r dot x)=r^2 A(x)$，记单位截面为 $Sigma={A=1}$，截断锥为 $C_R(B)=\{r dot y | 0<r<=R,\ y in B\}$。以径向权 $sigma_m(dif r)=2m r^(2m-1) dif r$ 与 $Sigma$ 上的测度 $nu$ 作乘积像，得到 $2m$-齐次锥测度 $Upsilon_(m,nu)$。

#theorem[锥测度、归一化与环面层体积][
齐次锥测度满足 $Upsilon_(m,nu)(C_R(B))=R^(2m) nu(B)$，其支撑是径向映射下整个正半轴与 $nu$ 的支撑之乘积。反过来，任一在正伸缩下 $2m$-齐次且单位截断锥测度有限的非零 Borel 测度，都等于该测度单位截面质量乘以某个 $Upsilon_(m,nu)$。当 $m>=1$ 且 $ "SL"_2(bb(R))$ 作用与径向伸缩交换并保持 $A$ 时，截面概率测度 $nu$ 不变当且仅当 $Upsilon_(m,nu)$ 不变。对于单位面积环面层，$m=2$，其单位锥体积为 $pi^2/12$，相应曲面体积为 $pi^2/3$。
]

称 $y|-> cal(S)(y)subset.eq bb(R)^2 without \{0\}$ 为 $ "SL"_2(bb(R))$-等变和乐配置，若它可数且随群作用协变。记 $hat f_cal(S)(y)=sum_(v in cal(S)(y)) f(v)$，并记球内点数为 $N_cal(S)(y,R)$。

#theorem[Siegel–Veech 公式与格点计数][
若群作用保持概率测度 $nu$，则存在唯一常数 $c_cal(S)(nu)>=0$，使所有非负 Borel 函数 $f$ 满足
$
integral_Y hat f_cal(S) dif nu
= c_cal(S)(nu) integral_(bb(R)^2) f dif lambda,
$
且公式对 $f in L^1(bb(R)^2)$ 成立。由此球计数平均为 $pi c_cal(S)(nu) R^2$；若配置对跖对称，则短向量尾集测度至多为 $pi c_cal(S)(nu) epsilon^2/2$。在单位面积环面层上，全体非零和乐配置与本源和乐配置的 Siegel–Veech 常数分别为 $1$ 与 $6/pi^2$，逐点计数比值 $N_cal(S)(x,R)/(pi R^2)$ 分别趋于 $1$ 与 $6/pi^2$。其归一化 Masur–Veech 概率下，短和乐尾集精确为 $nu_0\{l_min<=epsilon\}=3 epsilon^2/pi$（$0<epsilon<1$）。一般地，余体积为 $1$ 的平面格满足 $N_(norm)(R)/(pi R^2) arrow.r 1$，原始格点计数经 Möbius 反演满足 $N_(p r im)(R)/(pi R^2) arrow.r 6/pi^2$。
]

令 $P$ 为连通上三角抛物子群，记 $g_t=upright("diag")(e^t,e^(-t))$、$u_s$ 为上平移单参数群，并定义抛物 Følner 平均
$
I_(mu_0,S_0,T)(phi)
= T^(-1) integral_0^T (2S_0)^(-1) integral_(-S_0)^(S_0) integral_Y
phi(g_t u_s dot y) dif mu_0(y) dif s dif t .
$

#theorem[抛物平均与等分布][
对任意 Borel 概率测度 $mu_0$，抛物 Følner 平均的弱星极限是 $P$-不变概率测度；当 $mu_0$ 为单位质量 $delta_x$ 时，极限的支撑包含于闭轨道 $overline(P dot x)$。在阿贝尔微分分层上，单位面积概率测度沿 $T arrow.r +infinity$ 的抛物 Cesàro 平均对连续观测量收敛到该概率测度上的积分，且这一等分布具有一致的收敛性。
]
