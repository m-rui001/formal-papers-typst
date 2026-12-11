== 黎曼 zeta 函数在水平直线上的光滑近似函数方程

设 $t>0$，并记 $X(t)=sqrt(t/(2 pi))$。本节在水平带 $1/2<=sigma<=B$ 上给出 zeta 函数实部的显式光滑近似函数方程：先建立 Gamma 商核在水平直线上的显式 Stirling 估计，再把它转成轮廓积分的误差包络，最后利用和式关于 $sigma$ 的单调性把逐点估计化为有限个网格点上的验证。整个叙述对参数 $A$（控制光滑有理权的宽度）与 $B$（控制水平带的右端）是一致的。

#definition[Gamma 商核与对数余项][设 $t>0$。对 $z,w in bb(C)$，定义规范化的 Gamma 商核
  $ H_t(z,w) = frac(Gamma(z+w), Gamma(z)) exp(- i frac(pi,4) w) X(t)^{-w}, quad X(t) = sqrt(frac(t, 2 pi)), $
  以及它的对数余项
  $ R_t(z,w) = log Gamma(lr((z+w)/2)) - log Gamma(z/2) - frac(w,2) log lr((frac(t,2) i)). $
  记 $K_A$ 为与参数 $A$ 相应的有理权核，它在垂直直线上的取值由 $H_t$ 的规范因子给出。]

对核的估计全部归结为对 $R_t$ 的估计。

#lemma[核的带状估计与 Stirling 近似][若 $t>0$，且 $(z+w)/2$ 与 $z/2$ 均位于切开的复平面内，则 $H_t(z,w)=exp(R_t(z,w))$。设 $A>=6$ 且 $1/2<=a<=A-1/2$，则
  $ norm(K_A(a+i v))<=frac(12,5) $
  对一切实数 $v$ 成立，而在 $abs(v)>=A/pi$ 时有指数衰减
  $ norm(K_A(a+i v)) <= 3 frac(pi, A) exp(- frac(pi, A) abs(v)). $
  对 $H_t$ 本身，在垂直带 $a_0<=op("Re") z<=b_0$ 上有一致的多项式增长界，在中段 $abs(v)<=t/2$ 上有更精细的指数界；相应的 $R_t$ 在 $abs(v)<=t/5$ 上满足二次余项估计。又设 $B>=1$：当 $t>=max(4 B, 32)$ 且 $-B<=x<=B$ 时，$norm(Gamma(x+i t))$ 有一致的下界；当 $0<=sigma<=B$ 且 $t>=max(4 B, C_chi(B))$ 时，函数方程的前置因子
  $ frac(overline(Gamma(1-overline(s))), Gamma(s)), quad s = sigma + i t, $
  可由显式 Stirling 公式一致地近似，而极点项 $norm((K_A(-s)-K_A(1-s))/Gamma(s))$ 在 $t>=max(4 B, max(32, A/pi))$ 时亦有一致界。]

#theorem[水平直线上的光滑近似函数方程][设 $1<=B$，$6<=A$，$B+2<=A$，$8 A^2<=t$，且 $1<=N<=t/(2 pi)$。记
  $ S_N(sigma) = sum_(k=1)^N k^{-sigma} w_A(log(X(t)/k)) c_k(t), $
  其中 $w_A$ 是光滑的有理权，$c_k(t)$ 是第 $k$ 项中的余弦振荡因子。则对一切 $1/2<=sigma<=B$，
  $ abs(op("Re") zeta(sigma+i t) - S_N(sigma)) <= E(t,A,B,N), $
  其中 $E(t,A,B,N)$ 是由直线 $op("Re") w=a$ 上的主余项积分界与直线 $op("Re") w=A-1$ 上的尾项积分界显式组合而成的误差包络。]

#proof[把积分表示的轮廓移到直线 $op("Re") w=a$ 与 $op("Re") w=A-1$ 上。水平直线上的显式 Stirling 公式给出前置因子的一致近似，$Gamma$ 模的下界与核的带状估计控制被积函数，极点项由有理权核在 $-s$ 与 $1-s$ 处的差给出另一显式界；二次余项估计处理中段 $abs(v)<=t/5$，多项式增长界处理两端。求和按 $X(t)$ 截断到前 $N$ 项，两条直线上的积分界合并为 $E(t,A,B,N)$。]

误差包络由两部分组成。直线 $op("Re") w=a$ 上的主余项界以 $R=sqrt(t)/3$ 为截断半径、以 $c=pi/A$ 为衰减率，其主项形如 $frac(1+frac(3,2) q_max, pi t/2)$ 乘以核的常数因子，其中 $q_max$ 由 $R^2/2$、$a_1 R$ 与 $a_0$ 的一次组合除以 $t/2$ 给出；直线 $op("Re") w=A-1$ 上的尾项界形如 $frac(12,5) frac(A, pi^2) exp(delta_1)$ 再加上一个由极点项贡献的 $4/pi$ 阶项，其中 $delta_1$ 是由 $A$ 与 $B$ 的一次、二次组合除以 $t$ 得到的指数小量。两者都是参数的显式初等函数，不含未定的隐含常数，因而可以直接用于数值验证。

和式 $S_N(sigma)$ 关于 $sigma$ 具有单调性，因而只需在区间端点处求值即可得到整段上的下界。

#proposition[单调端点下界][设 $t>0$，$N<=t/(2 pi)$，且 $a<=sigma<=b$。由和式在 $a$ 与 $b$ 两端处的项显式组合而成的量 $L(t,A,N,a,b)$ 满足
  $ L(t,A,N,a,b) <= S_N(sigma). $]

#corollary[一致网格的正性归约][设在区间 $[sigma_1,sigma_2]$ 上有 $abs(op("Re") zeta(sigma+i t)-S_N(sigma))<=E$，并把该区间等分为 $K$ 个子区间。若在每个子区间 $[a_j,b_j]$ 上都有 $E<L(t,A,N,a_j,b_j)$，则对一切 $sigma in [sigma_1,sigma_2]$ 均有 $op("Re") zeta(sigma+i t)>0$。特别地，取 $E=E(t,A,B,N)$ 即得适用于上述显式误差包络的版本。]

#remark[定点求值与零点隔离的验证][上述估计所需的核求值可以在纯整数的有符号定点表示（以 $10^9$ 为单位）下进行，其结果与基于整数环的求值器一致；求和时把实部与虚部的正负部分分别累加，以避免有符号进位。配合交错符号网格与倒数纵坐标和的通用验证子，这些估计可用于 Turing 方法的零点隔离以及 Backlund 技巧的认证。]
