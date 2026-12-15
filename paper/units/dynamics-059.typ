== 热力学压力、变分原理与零温极限

设 $X$ 为紧致非空度量空间，$T:X->X$ 为连续映射，$phi:X->bb(R)$ 为连续势。有限可测划分及其公共加细是度量熵与压力的共同起点。

#definition[可测划分熵][
给定 $T$-不变 Borel 概率测度 $mu$ 与有限可测划分 $cal(P),cal(Q)$，令
$ H_mu(cal(P)) = -sum_(A in cal(P)) mu(A) log mu(A), $
$ H_mu(cal(P) | cal(Q)) = sum_(B in cal(Q)) mu(B) sum_(A in cal(P)) - frac(mu(A inter B), mu(B)) log frac(mu(A inter B), mu(B)). $
约定 $0 log 0=0$。令 $cal(P)_T^n$ 为 $cal(P), T^(-1)cal(P),..., T^(-(n-1))cal(P)$ 的公共加细，则
$ h_mu(T,cal(P)) = op("inf")_(n>=1) frac(1,n) H_mu(cal(P)_T^n), quad h_mu(T) = op("sup")_(cal(P)) h_mu(T,cal(P)). $
]
这些量满足链式法则、条件熵对加细的反单调性与强次可加性，故 $h_mu(T^k)=k h_mu(T)$，且在可测共轭下不变；公平伯努利移位的划分熵率为 $log 2$。

在 $T$-不变集合 $F$ 上，取一致结构中的尺度 $U$，以 $(U,n)$-分离集和覆叠集分别定义配分和，取 $frac(1,n) log$ 的上下极限，得到下、上 Bowen–Walters 压力。当 $phi$ 在 $F$ 上一致连续且有下界时二者相等，记为 $P(T,phi,F)$；零势时还原为拓扑熵。该压力关于集合与势单调，加常数 $c$ 后增加 $c$，对余边界 $u(T(x))-u(x)$ 不变，满足迭代幂公式，并在一致半共轭下不增。

#theorem[Walters 变分原理][
设 $cal(M)_T(X)$ 为 $X$ 上 $T$-不变 Borel 概率测度全体。对连续映射 $T$ 与连续势 $phi$，有
$ P(T,phi,X) = op("sup")_(mu in cal(M)_T(X)) (h_mu(T) + integral_X phi dif mu), $
右端在扩展实数中理解。达到上确界的测度称为平衡态；势加常数或有界余边界不改变平衡态。零势时此式即拓扑熵的变分原理。
]

有限状态情形可显式表示。对非负不可约矩阵 $M=(M_(i j))$ 与双变量势 $phi$，令 $L_(i j)=M_(i j) exp(phi(i,j))$，则 $L$ 不可约，且 $M$ 本原时 $L$ 亦本原。其正 Perron 根 $lambda$ 给出谱压力
$ P_("spec")(M,phi) = log lambda = lim_(n -> infinity) frac(1,n) log sum_(i,j) (L^n)_(i j). $
取正右、左特征向量 $r,v$，则 Doob 归一化
$ Q_(i j)=frac(L_(i j) r_j, lambda r_i), quad pi_i=v_i r_i $
为行随机矩阵与平稳 Parry–Gibbs 分布。

设 $F,I$ 为概率测度空间上的实值函数，记约束压力 $R(a)=op("sup") lr(\{ F(mu) | I(mu)=a \})$。

#theorem[局部勒让德对偶][
设压力函数 $p$ 在 $0$ 处为 $C^2$，且 $sigma_2:=p''(0)>0$。若局部变分不等式在 $0$ 附近给出 $F(mu)+t I(mu)<=p(t)$，且等号由 $m_t$ 达到，则 $R$ 在 $a_0=p'(0)$ 附近为 $C^2$（$p$ 实解析时亦为实解析），并满足
$ R(a_0)=p(0), quad R''(a_0)=-frac(1,sigma_2)<0. $
此外，对任意 $epsilon>0$，当 $p(0)-F(mu)$ 充分小时，
$ abs(I(mu)-a_0) <= (1+epsilon) sqrt(2 sigma_2 (p(0)-F(mu))). $
]

#proof[
等号条件给出 $I(m_t)=p'(t)$，从而 $R(p'(t))=F(m_t)=p(t)-t p'(t)$。对 $t$ 求导得 $R'(p'(t))=-t$ 与 $R''(a_0)=-frac(1,sigma_2)$。再将 $t=(I(mu)-a_0)/sigma_2+o(I(mu)-a_0)$ 代入变分不等式，便得平方根界；Bernoulli 参数族上的 Shannon 熵给出尖锐常数。
]

在 $bb(Z)^d$ 符号系统中，移位不变概率测度集弱星紧且凸，熵弱星上半连续；因此任意非空子移位均有最大熵测度，且 $h_("top")(X_0)=op("sup")_mu h_mu$。对满移位上的连续势 $phi$，变分压力 $op("sup")_mu (h_mu+integral phi dif mu)$ 的平衡态存在，压力函数 $P(beta phi)$ 关于 $beta$ 凸且 Lipschitz，并产生非空的零温平衡态积累点。

#theorem[连续时间遍历优化][
设 $g$ 为 $X$ 上的连续时间动力系统，$K$ 紧致非空且向前不变；记 $cal(M)_g(K)$ 为支撑在 $K$ 上的 $g$-不变概率测度全体。对连续势 $phi$，遍历最大值
$ beta(phi)=op("sup")_(mu in cal(M)_g(K)) integral_X phi dif mu $
由某不变测度达到。记 $M_T(phi)=op("sup")_(x in K) integral_0^T phi(g(t,x)) dif t$，则
$ lim_(T -> infinity) frac(M_T(phi),T)=beta(phi), quad op("inf")_(T>0) frac(M_T(phi),T)=beta(phi). $
时间余边界不改变不变积分；对圆周旋转流与余弦观测，遍历最大值严格小于观测的空间上确界。
]

最后考虑单边有限型移位的零温极限。设 $sigma$ 为单边移位。对本原有限型移位与 $rho$-Hölder 势 $phi$，Mañé–Conze–Guivarc'h 校准子作用定理给出 $rho$-Hölder 函数 $u$，使校准势
$ tilde phi(x)=phi(x)+u(x)-u(sigma(x))-beta(phi) $
成为非正函数。记其基态子移位为
$ Z_0 = lr(\{ x | forall k>=0, tilde phi(sigma^k(x))=0 \}), quad h_0=h_("top")(Z_0). $
对非正 $rho$-Hölder 势 $psi$ 且 $Z_0(psi)$ 非空时，$P(t psi) -> h_("top")(Z_0(psi))$ 随 $t -> infinity$。

#theorem[零温压力二分][
对本原单边有限型移位，当上述校准势对应的 $Z_0$ 为真子集时，压力间隙 $P(t phi)-t beta(phi)-h_0$ 至少为 $c exp(-alpha t)$；一般地，$P(t phi)$ 要么最终恒等于 $t beta(phi)+h_0$，要么最终超过该线性项至少 $c exp(-alpha t)$。对不可约有限型移位，Frobenius 循环类分解将其化为本原块，故同一二分仍成立。
]
