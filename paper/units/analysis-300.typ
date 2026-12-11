== 多指标正交多项式、矩投影与抛物双角形上的乘积公式

两扇多指标 $D=(d^I,d^{II})$ 记录 I 型与 II 型扇区中有限个非负整数种子次数。对有限集 $S$ 记 $ell_S=sum_(d in S)d-abs(S)(abs(S)-1)/2$，并令 $ell_D=ell_(d^I)+ell_(d^{II})+abs(d^I)abs(d^{II})$。非空正多指标满足 $ell_D>=1$；删去 $d$ 时有 $ell_(S without {d})+d=ell_S+abs(S)-1$，把 $d$ 换成更小的 $epsilon$ 则使 $ell_S$ 严格下降。扭曲导数 $p mapsto p+p'$ 是算子 $e^(-t)(d/(d t))e^t$ 在多项式上的对应，仿射幂扭曲导数 $cal(D)_(s,c,a)^k$ 满足 $ (d/(d t))^k((s t+c)^a p(t))=(s t+c)^(a-k)(cal(D)_(s,c,a)^k p)(t) $。两者都不提高次数，并按二项式 Leibniz 公式展开。

#definition[清除的 Wronskian 子式][设 $R$ 为交换环，$r_1,dots,r_N$ 为多项式，$j_1,dots,j_N$ 为求导阶数。清除的 Wronskian 子式是把函数 $(s x+c)^a r_k(x)$ 的解析 Wronskian 子式乘以 $(s x+c)^(M N-a N)$ 后得到的多项式，它按单射多重指标 $u_t<=j_t$ 的 Leibniz 展开求和定义。]

#theorem[清除子式的求值与次数界][若 $s eta+c>0$，则上述多项式在 $eta$ 处的值等于解析 Wronskian 子式乘以 $(s eta+c)^(M N-a N)$；若 $j$ 单射且 $j_t<M+N$，则其次数不超过 $M N+sum_k op("deg") r_k-sum_t j_t$。对指数扭曲的情形，行列式 $op("det")((1+(d)/(d t))^(i_t) q_k)$ 的次数不超过 $sum_k op("deg") q_k-sum_t i_t$。]

#proof[把 Leibniz 展开代入子式并逐项比较 $(s x+c)$ 的指数即得求值恒等式；次数界由每行求导使次数减少 $i_t$、而清除因子只补回 $M N$ 次得到。]

沿前 $M$ 列与后 $N$ 列的分块 Laplace 展开以及末列展开，把这些行列式化为清除子式之和，是下列两类构造的共同基础。在 Pöschl–Teller 势 $U(x)=g(g-1)/sin^2 x+h(h-1)/cos^2 x-(g+h)^2$（$0<x<pi/2$）中，基态 $phi_0=(sin x)^g(cos x)^h$ 的本征函数为 $phi_n=phi_0 P_n^{(g-1/2,h-1/2)}(cos 2x)$。以 I、II 型虚态种子构造分母多项式 $Xi_D$，形变势 $U_D=U-2(log abs(W(tilde(phi)_D)))''$ 与原势等谱，多指标 Jacobi 多项式无条件满足清除后的 Fuchs 型本征方程。对谐振子，取偶分拆 $lambda$（各部分成对相等），种子次数 $k_j=lambda_j+j$，分母多项式 $H_lambda$ 为物理 Hermite 多项式的 Wronskian。例外 Hermite 多项式 $H_(lambda,n)$ 满足清除微分方程 $H_lambda P''-2(X H_lambda+H_lambda')P'+(H_lambda''+2X H_lambda'+(2m-2r)H_lambda)P=0$，并在权 $e^(-x^2)/H_lambda(x)^2$ 下正交，只要 $H_lambda$ 无实根；对二部分偶分拆 $[a,a]$，恒有 $H_([a,a])(x)>=2^(a+1)a!$，故该条件自动成立。

#theorem[正交投影与矩][设 $s subset bb(R)$，$w$ 为权，$lr(\{p_j\}_(j>=0))$ 为 $s$ 上关于 $w$ 的标准正交多项式系。对满足 $Psi^2/w$ 可积的 $Psi$，记 $c_j=integral_s p_j Psi$，则 Bessel 不等式 $sum_j c_j^2<=integral_s Psi^2/w$ 成立，故 $c_j->0$；若 $integral_s e^(a abs(x))w(x)dif x<infinity$，则等号成立。若 $Psi=Q w$ 且 $op("deg")Q<=d$，则 $j>d$ 时 $c_j=0$，此时各阶矩由低阶矩递推确定。]

首一正交多项式系经 $h_j^(-1/2)$ 归一化即得标准正交系，并满足三项递推。记矩 $m_k=integral_s x^k w(x)dif x$，Hankel 矩阵 $H_i^{(j)}=(m_(i+r+c))_(0<=r,c<j)$，$Delta_i^{(j)}=op("det")H_i^{(j)}$。Heine 公式表明加边 Hankel 行列式等于 $Delta_0^{(j)}P_j(x)$，且 $Delta_0^{(j+1)}=Delta_0^{(j)}h_j$；当 $s subset (0,infinity)$ 且 $w>=0$ 时各阶 $Delta_1^{(j)}$ 严格为正。把投影系数按矩方程矩阵展开，其行列式为零刻画量子化条件：若 $c_N,dots,c_(N+m_s)$ 全为零，则 $(m_s+1)$ 阶矩方程行列式为零；对 $2times 2$ 的多项式环情形，该行列式被准精确可解多项式整除。

Laguerre 部分。设 $alpha>-1$，$w_alpha(t)=t^alpha e^(-t)$，$ell_k^{(alpha)}=sqrt(k!/Gamma(k+alpha+1))L_k^{(alpha)}$。则 $lr(\{ell_k^{(alpha)}\})$ 是 $L^2((0,infinity),w_alpha)$ 的一组完备标准正交基，且 $(d/(d t))^r ell_k^{(alpha)}=(-1)^r sqrt(k!/(k-r)!) ell_(k-r)^(alpha+r)$。令 $phi_k^{(alpha)}(t)=ell_k^{(alpha)}(t)t^(alpha/2)e^(-t/2)$，则 $phi_m^{(beta)}$ 满足 $(t phi')'+(nu/4-t/4-beta^2/(4t))phi=0$，其中 $nu=4m+2beta+2$。小自变量估计用到 Wendel 型界 $m^beta<=Gamma(m+beta+1)/m!$；大自变量估计基于 Sonine–Hankel 积分表示与 Hille–Hardy 双线性生成公式，并辅以 Bessel 函数 $J_1$ 的最佳包络 $abs(sqrt(z)J_1(z))<825031/1000000$（$z>=0$）。

#theorem[Muckenhoupt 一致界][设 $beta>=0$。存在只依赖于 $beta$ 的常数 $C$，使对一切 $m$ 与 $t>0$ 有 $abs(phi_m^{(beta)}(t))<=C(t nu)^(beta/2)$，特别地 $abs(phi_m^{(beta)}(t))<=C$；在 $t<=R/nu$ 的范围内常数可显式取为 $I_0(2 sqrt(R))/Gamma(beta+1)$。]

#proof[在 $[0,nu/2]$ 上用级数展开与 Sturm–Liouville 能量论证，在 $[nu/2,infinity)$ 上用 Hille–Hardy 公式给出的对角大自变量界，两端在 $nu/2$ 处拼接。条件 $beta>=0$ 是尖锐的，$beta=-1/2$ 时零次函数在原点附近无界。]

Laguerre 变换 $c_n^nu=integral_0^infinity x^nu e^(-x)L_n^{(nu)}(x)f(x)dif x$ 对多项式与 $x mapsto e^(s x)$（$op("Re")s<1$）收敛，并在有限 Laguerre 展开上由 $n!/Gamma(nu+n+1)$ 精确反演；相应的生成函数为 $sum_(n>=0)L_n^{(nu)}(x)t^n=(1-t)^(-(nu+1))exp(-x t/(1-t))$。

抛物双角形 $Pi=lr(\{x in bb(R)^2 | x_1^2<=x_2<=1\})$ 带权 $(1-x_2)^a(x_2-x_1^2)^(b-1/2)$。Koornwinder 基 $P_(k,n)^(a,b)$ 由 Jacobi 多项式给出，其平方范数有显式表达式，由此得到 $n$ 次再生核、部分和核与 Cesàro $(C,delta)$ 核。四个变量 $(r,psi_1,psi_2,psi_3)$ 的乘积映射把 $Pi$ 映入自身；当 $0<=b<=a$ 时相应的乘积测度是概率测度，由此定义广义平移。

#theorem[乘积公式与 Cesàro 求和][设 $0<=b<=a$，$k<=n$，$x,y in Pi$，则 $P_(k,n)^(a,b)(x)P_(k,n)^(a,b)(y)$ 等于 $P_(k,n)^(a,b)$ 在乘积映射下的像点处关于乘积测度的积分。广义平移在 $L^p$ 上是压缩，卷积满足 Young 不等式；若 $delta>0$，则 Cesàro $(C,delta)$ 平均对二元多项式一致收敛；当 $delta>a+b+3/2$ 时角点 Cesàro 核的 $L^1$ 范数一致有界，而 $delta>=a+2b+4$ 时核非负。]

#proof[先在球面上对调和 Gegenbauer 多项式作旋转平均，得到半整数参数 $b=p/2-1$、$a=r/2-1$（$4<=p<r$）的径向–极角乘积公式，再用径向–极角矩与球面平均的匹配把参数延拓到实数 $0<=b<=a$；角点核的 $L^1$ 界由其单变量 Jacobi 积分表示与推前密度控制得到。]

条件 $b<=a$ 是尖锐的：$a=0$、$b=1$ 时不存在实现乘积公式的概率测度。
