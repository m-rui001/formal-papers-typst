== 作用角坐标、小分母同调与约束约化

以作用角坐标 $(theta, I)$ 描述具有 $n$ 个自由度的哈密顿系统，其中角变量与作用量均取自 $bb(R)^n$。关于 $2 pi bb(Z)^n$ 平移不变的性质称为角周期性。

#definition[作用角模型][
设 $h:bb(R)^n -> bb(R)$。可积作用角哈密顿量定义为
$ H_0(theta, I)=h(I), $
受扰模型为
$ H_epsilon(theta, I)=h(I)+epsilon f(theta, I), $
其中 $f$ 关于角变量周期；若周期性只要求在作用域 $D$ 上成立，则称 $f$ 在 $D$ 上角周期。
]

#theorem[可积流与不变环面][
对 $H_0$，标准辛形式下的哈密顿向量场为 $(nabla h(I), 0)$，其通过 $(theta_0, I_0)$ 的积分曲线是
$ s mapsto (theta_0 + s nabla h(I_0), I_0). $
故作用量沿轨道守恒，且当频率映射 $nabla h$ 在 $I_0$ 处局部可逆时轨道唯一。$h$ 在 $I_0$ 满足 Kolmogorov 非退化，是指它在该点邻域可微且 $nabla h$ 在 $I_0$ 处局部微分同胚。若 $h$ 在 $D$ 上以 $mu>0$ 一致强凸，即
$ mu norm(J-I)^2 <= chevron.l nabla h(J)-nabla h(I) , J-I chevron.r , $
则它在梯度有正下界的集合上是 Nekhoroshev 陡的，常数 $C=mu$、指数 $alpha=1$。又若变形环面
$ Phi(phi)=(phi+u(phi), I_0+v(phi)) $
为 $delta$-接近的准周期拉格朗日不变环面且 $delta <= 1$，则其角度映射与嵌入均全局单射；$u=v=0$ 时即为频率 $nabla h(I_0)$ 的平环面。
]

#proof[
向量场由 $H_0$ 不含角度直接求导得到，常速度积分给出线性轨道与作用量守恒。频率映射局部可逆时，轨道由初值唯一确定。变形环面的单射性来自小扰动下角度映射的全局反函数估计，拉格朗日条件保证作用量沿轨道不变。
]

小分母来自角变量的 Fourier 展开。称 $omega in bb(R)^n$ 为 $(gamma, tau)$-丢番图频率，若 $gamma>0$、$tau>=0$，且对一切非零 $k in bb(Z)^n$ 有
$ abs(sum_i k_i omega_i) >= gamma abs(k)_1^(-tau). $
各坐标因而在 $bb(Z)$ 上线性无关；例如 $(1, sqrt(2))$ 是参数 $(1/2,1)$ 的丢番图频率，而 $(1,1)$ 不是任何丢番图频率。

#theorem[小分母同调方程][
设 $omega$ 满足上述丢番图条件，$g$ 是在条带 $abs(op("Im") z_i)<s$ 上全纯、$2 pi$-周期且有界 $M$ 的函数。对 Fourier 系数 $hat(g)_k$，线性同调方程 $(i sum_i k_i omega_i)hat(u)_k=hat(g)_k$ 的零均值解为 $hat(u)_0=0$，且当 $k != 0$ 时
$ hat(u)_k = frac(hat(g)_k, i sum_i k_i omega_i). $
该解在所有缩窄条带 $abs(op("Im") z_i)<s-sigma$ 上全纯，其加权 $ell^1$ 范数不超过
$ gamma^(-1) M (frac(2 tau, e sigma))^tau (1+frac(4, sigma))^n, $
并在零均值周期全纯函数中唯一。对 $lambda>0$，拉普拉斯预解
$ w(theta)=integral_0^infinity exp(-lambda t) g(theta-t omega) dif t $
满足 $(partial_omega+lambda)w=g$，且 $norm(w)_infinity<=lambda^(-1) norm(g)_infinity$，并保持周期。
]

#example[Andoyer 共振模型][
在作用角变量 $gamma,Gamma$ 上，$k$ 阶 Andoyer 哈密顿量为
$ cal(H)_(k delta) = -(1+2 delta)Gamma+2 Gamma^2+Gamma^(k/2) cos(k gamma). $
当 $k=2$ 时，经坐标变换 $(u,p_u)=(sqrt(2 Gamma)sin gamma, sqrt(2 Gamma)cos gamma)$，其笛卡尔形式为
$ H_delta = -(1+delta)u^2-delta p_u^2+frac(1,2)(u^2+p_u^2)^2. $
临界点由 $(u^2+p_u^2-(1+delta))u=0$ 与 $(u^2+p_u^2-delta)p_u=0$ 刻画；原点非退化当且仅当 $delta != -1$ 且 $delta != 0$，而 $u^2=1+delta$ 的赤道点 $(u,0)$ 均非退化。能级 $H_delta = -frac(delta^2, 2)$ 是两圆之并，其圆心为 $(plus.minus 1/sqrt(2), 0)$，半径为 $sqrt(delta+1/2)$；它给出 $delta<-1$、$-1<delta<0$ 与 $delta>0$ 三类相图的分界。当 $delta>=0$ 时两圆仅在 $(0, plus.minus sqrt(delta))$ 相交。归一化 Chirikov–Taylor 标准映射则是二维环面的同胚并保持 Haar 测度；$K=0$ 时每个水平圆严格不变，故映射不遍历。
]

其余结果围绕坐标变换、约束与解析估计展开。辛映射的行列式为 $1$ 并保持 Haar 测度，Poincaré 辛性说明 Hamilton 流的时间片为辛映射；两族流复合的生成哈密顿量为 $H_2+H_1$ 经 $phi_2^(-1)$ 拉回，并在相差时间相关空间常数下唯一。高阶拉格朗日量的欧拉–拉格朗日算子为
$ cal(E)_n(L)(phi)=sum_(k=0)^n (-1)^k frac(d^k, d t^k) D_k L(j^n phi(t)). $
当最高 Legendre 映射 $P_m=D_(m+1)L$ 可逆时，Ostrogradsky 哈密顿量中的逆映射导数在总微分里消去，Hamilton 方程与 $(m+1)$ 阶欧拉–拉格朗日方程等价且能量守恒；若 $m>=1$ 且 $Q_1 != 0$，则出现局部不稳定。退化拉格朗日量以动能 Hessian $K$ 写成 $K q''=M$，其零向量与残差正交，奇异 $2 times 2$ 情形由 Schur 补的常值性处理。

在约束力学中，Dirac 总哈密顿量 $H_T=H+sum_s mu_s psi_s$ 的一致性条件为
$ \{ psi_r , H_T \} = \{ psi_r , H \} + sum_s D_(r s) mu_s, $
其中 $D_(r s)=\{ psi_r , psi_s \}$。$D$ 可逆时乘子唯一，其左零向量产生次级约束。Udwadia–Kalaba 理论在正定质量矩阵 $M$ 与约束 $A a=b$ 下，以加权最小范数修正给出约束力 $F$，使 $M a=Q+F$、$A a=b$，并唯一最小化高斯强迫；全行满秩时
$ F=A^T (A M^(-1) A^T)^(-1)(b-A M^(-1) Q). $

解析带上的 Cauchy 估计与实切片恒等定理保证周期解析函数的复化；Landau–Kolmogorov 插值与 Moser 乘积、复合估计给出驯服 $C^k$ 界。超可积系统在 $2n$ 维辛流形上至多有 $2n-1$ 个独立第一积分；Sundman 共形乘子给出泊松括号恒等式。最后，任意 $N>=2$ 个正质量的牛顿中心构型均存在且重心在原点，共线情形由 Moulton 解给出。
