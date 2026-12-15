== 非自治线性系统的二分、谱与光滑线性化

设 $I subset bb(R)$，$X$ 为巴拿赫空间。半直线增长率是连续双射 $mu:[0,infinity)->[1,infinity)$，满足 $mu(0)=1$；全直线增长率是连续严格递增的 $mu:bb(R)->(0,infinity)$，满足 $mu(0)=1$、$mu(-infinity)=0$ 与 $mu(infinity)=infinity$。其逆记作 $mu^{-1}$，指数时间变换为 $phi(z)=mu^{-1}(e^z)$。$I$ 上的线性演化族 $T$ 满足
$ T(t,t)="Id", quad T(t,s) T(s,r)=T(t,r) quad (r<=s<=t) $
且 $t mapsto T(t,s)v$ 连续；沿投影核限制的逆给出反向演化 $T_("back")$。

#definition[连续非一致二分][称 $T$ 在 $I$ 上具有非一致 $mu$-二分，若存在投影族 $P(t)$、$nu>0$、$epsilon>=0$ 与 $N>=1$，使 $P(t) T(t,s)=T(t,s) P(s)$，且对 $s<=t$，$T(t,s)$ 在像 $P(s)$ 上按 $mu(t)^(-nu)mu(s)^epsilon$ 衰减，而 $T_("back")(t,s)$ 在核 $("Id"-P(s))$ 上沿反向按 $mu(s)^(-nu)mu(t)^epsilon$ 增长。取 $epsilon=0$ 即得一致二分。]

令 $T^{(mu,eta)}(t,s)=T(mu^{-1}(eta(t)),mu^{-1}(eta(s)))$，其中 $eta$ 是另一增长率。

#theorem[时间重标定与谱不变性][$T$ 的非一致 $mu$-二分等价于 $T^{(mu,eta)}$ 的非一致 $eta$-二分；相应地，非一致 Sacker–Sell $mu$-二分谱在 $mu$ 与 $eta$ 的广义时间重标定下不变。]
#proof[重标定是保序双射，保持区间次序以及投影的像与核，并把 $mu$ 的幂估计逐点换成 $eta$ 的幂估计。谱只由“某个加权移位是否具有二分”决定，故等价性直接给出谱不变。]

离散增长率是序列 $nu:bb(N)->(0,infinity)$，满足 $nu(0)=1$、严格递增且趋于无穷。其分段线性插值 $tilde nu$ 是 $[0,infinity)->[1,infinity)$ 的连续双射，逆也连续；由此定义离散时间重标定的指标。系统 $x_(k+1)=A_k x_k$ 的演化算子为 $Phi_A(m,k)$。双向情形则以 $mu:bb(Z)->(0,infinity)$ 的非减增长率、双向非一致二分与慢二分替代，相应的双向谱具有同样的协变规则。

#theorem[离散 Maizel–Perron 准则][设 $S=(S_n)_(n in bb(Z))$ 是与范数等价的范数序列，$Y_infinity(S)$ 为满足 $sup_n S_n(x_n)<infinity$ 的双向序列空间，移位定义为 $(B^*x)_n=B_(n-1)x_(n-1)$。则 $1-B^*$ 在 $Y_infinity(S)$ 上可逆当且仅当系统 $x_(n+1)=B_n x_n$ 关于 $S$ 具有双向强指数二分；此时复化移位的模谱
$ lr(\{ abs(z) | z in sigma_(bb(C))(B^*_(bb(C))) \}) $
恰等于该系统的指数二分谱。]
#proof[可逆性使每个有界强迫方程有唯一有界解；对截断强迫取极限得到 Green 函数及其指数界，从而构造不变投影。反向则由二分投影把有界解写成前后两个绝对收敛积分。谱等式来自移位与复标量的交换关系：复参数 $z$ 在谱中，当且仅当模长 $abs(z)$ 的实缩放失去二分。]

若 $E=E_("cs") plus E_u$，适配范数取 $\|w\|_("max")=max(\|P_("cs")w\|,\|P_u w\|)$；正交分解下
$ \|w\|_("max")<=\|w\|<=sqrt(2)\|w\|_("max") $
且两侧界均锐。称时变映射 $h_k$ 的原点为非一致伪双曲不稳定不动点，若每步固定原点，并存在适应于轨道的互补分解，使线性部分在不稳定方向扩张、在中心稳定方向收缩，而非线性余项满足给定的 Lipschitz 容差；允许常数随时间的非一致因子。该性质在时间平移及修改有限个初始步后保持。例如 $h_k(x,y)=(x,(1+1/(k+1))y)$ 的原点由调和级数发散而是非一致伪双曲不稳定的，而收缩 $(x,y) mapsto (x/2,y/2)$ 不是。

#theorem[中心稳定避让][设 $E$ 为有限维实赋范空间并配加法 Haar 测度，$h_k:E->E$ 为非自治系统，每步为 $C^1$ 且导数双射。若 $S$ 为其非一致伪双曲不稳定不动点集，则轨道趋近于 $S$ 的初值集合测度为零；对任意起始时刻及时间平移后的系统结论相同。]
#proof[每个非一致伪双曲不稳定点附近都有一个余维至少为一的光滑中心稳定图；沿轨道作可数次局部化，吸引集包含于可数个低维光滑子流形的饱和之中。光滑子流形在 Haar 测度下为零测集，可数并仍为零测。零维情形不存在此类不动点，结论平凡成立。]

#theorem[Sacker–Sell 谱分解][设 $E$ 为非平凡有限维实赋范空间，$T$ 为满足 $\|T(t,s)\|<=K e^(a abs(t-s))$ 的全直线可逆演化族。令 $T_lambda(t,s)=e^(-lambda(t-s))T(t,s)$，前向有界子空间
$ S_lambda(t)=lr(\{ v in E | exists C>0, forall tau>=t, \|T_lambda(tau,t)v\|<=C \}) . $
则 $dim S_lambda(t)$ 关于 $lambda$ 单调不降且与 $t$ 无关；若 $lambda_1<lambda_2$ 均不在谱中而维数相等，则 $[lambda_1,lambda_2]$ 不含谱。因而谱分解为至多 $dim E$ 个互不相交的闭区间，每个谱段对应的谱子丛具有尖锐的指数块增长估计。]
#proof[稳定子空间随 $lambda$ 增大而单调扩大；维数不变时包含关系成为同构，相应投影在区间内恒定，故区间无谱。每跨过一个谱段维数严格增加，最多增加 $dim E$ 次。谱子丛投影由稳定子空间及其补空间给出，块增长界由定义与补空间估计得到。双向离散情形有完全平行的结论。]

非一致二分的 Lyapunov–Perron 理论以自适应范数
$ \|x\|_t=sup_{tau>=t}e^{nu(tau-t)}\|T(tau,t)P(t)x\|+sup_{tau<=t}e^{nu(t-tau)}\|T_("back")(tau,t)("Id"-P(t))x\| $
为核心。它满足 $\|x\|<=\|x\|_t<=2N e^{epsilon|t|}\|x\|$、投影的精确分裂以及前后向收缩估计。由此前后 Lyapunov–Perron 积分算子在相应连续有界函数空间上为压缩，Neumann 级数给出唯一固定点族；小扰动保持非一致二分的量化条件亦由此得到，而扰动过大时结论失效。对于 $C^k$ 的 Carathéodory 非线性，时间重标定
$ f_mu(z,x)=frac(e^z,mu'(mu^(-1)(e^z))) f(mu^(-1)(e^z),x) $
把 $mu$-增长类化为指数增长类；全局 Lipschitz 条件保证温和流的存在唯一，径向截断与局部 $C^ell$ 等价则用于消去低阶项。

#theorem[非共振块的同调方程][设 $T$ 具有 Sacker–Sell 指数块界，$Q_i(t)$ 为谱子丛投影，$R(t)$ 为有界连续多重线性核，其拉回核 $K_(i,alpha)(tau)$ 由 $T(0,tau)Q_i(tau)$、$R(tau)$ 与 $Q_(alpha_r)(tau)T(tau,0)$ 复合而成。若 $b_i<sum_r a_(alpha_r)$，则 $J_(i,alpha)(t)=-integral_(-infinity)^t K_(i,alpha)(tau) dif tau$ 绝对收敛；若 $sum_r b_(alpha_r)<a_i$，则 $J_(i,alpha)(t)=integral_t^infinity K_(i,alpha)(tau) dif tau$ 绝对收敛。相应的 $H_(i,alpha)$ 有界并解块同调方程。]
#proof[指数块界使所选单侧积分在无穷远按指数衰减，非共振条件正是保证该侧可积的条件。把积分代入并利用演化族的复合律，边界项相互抵消，即得所求同调方程。]
