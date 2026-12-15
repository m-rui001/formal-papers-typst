== 中心流形约化

设 $E_c,E_h$ 为实 Banach 空间，考察耦合系统
$ u' = A_c u + f_c(u,v), quad v' = A_h v + f_h(u,v), $
其中 $A_c,A_h$ 有界，$f_c,f_h$ 局部 Lipschitz。若图 $v=h(u)$ 不变，其上的限制给出约化场 $u'=A_c u+f_c(u,h(u))$；刻画 $h$ 的关键量是不变缺陷
$ cal(D)(h)(x)=D h(x)(A_c x+f_c(x,h(x)))-A_h h(x)-f_h(x,h(x)). $

#definition[指数三分性][
实 Banach 空间 $E$ 上的算子 $A$ 具有指数三分性，若存在幂等投影 $P_c,P_s,P_u$，两两乘积为零且 $P_c+P_s+P_u=I$，$A$ 保持各值域，并有常数 $K_c,K_h>0$、$0<=gamma<alpha$ 使
$ norm(e^(t A)P_c)<=K_c e^(gamma abs(t)), quad norm(e^(t A)P_s)<=K_h e^(-alpha t) thin (t>=0), quad norm(e^(t A)P_u)<=K_h e^(alpha t) thin (t<=0). $
中心投影对应虚轴上的谱，稳定与不稳定投影分别对应左、右半平面。]
对非零实多项式 $p$，可按根的实部将它分解为两两互素因子 $p=p_c p_s p_u$，并存在贝祖余因子使
$ e_c p_s p_u+e_s p_c p_u+e_u p_c p_s=1. $
虚轴谱上的指数流仅次指数增长：对每个 $gamma>0$ 均有 $K_c$ 使 $norm(e^(t A_c))<=K_c e^(gamma abs(t))$。有限维空间上每个算子都具有指数三分性；以 $-A$ 代替 $A$ 会交换稳定与不稳定投影。

取 $eta in bb(R)$，记 $C_eta(bb(R),X)$ 为满足
$ norm(gamma)_eta=sup_(t in bb(R)) e^(-eta abs(t)) norm(gamma(t))<infinity $
的连续曲线所成 Banach 空间。它关于乘积分解与取值连续，且 $eta_1<=eta_2$ 时有连续包含；在非负权下平移也保持该空间。

#lemma[加权解算子][
设 $A_c$ 满足虚轴次指数增长且 $gamma<eta$。中心杜哈梅算子
$ (cal(K)_c g)(t)=integral_0^t e^((t-s)A_c)g(s) dif s $
在 $C_eta$ 上连续线性，范数不超过 $K_c/(eta-gamma)$，且 $u=cal(K)_c g$ 解 $u'=A_c u+g$。又设 $eta>=0$、$eta<alpha$，$P_s$ 与 $A_h$ 交换，则双曲格林算子
$ (cal(K)_h g)(t)=integral_(-infinity)^t e^((t-s)A_h)P_s g(s) dif s - integral_t^infinity e^((t-s)A_h)(I-P_s)g(s) dif s $
的范数不超过 $2K_h/(alpha-eta)$，并给出 $v'=A_h v+g$ 在 $C_eta$ 中的唯一解。]

#theorem[中心流形的存在性与不变性][
设 $f_c,f_h$ 分别全局 $L_c$、$L_h$-Lipschitz，选取 $0<=gamma<eta<alpha$ 使
$ theta="max"(K_c L_c/(eta-gamma), 2K_h L_h/(alpha-eta))<1. $
对 $xi in E_c$，在 $C_eta(bb(R),E_c times E_h)$ 上定义
$ (cal(T)_xi(u,v))(t)=lr((e^(t A_c)xi+(cal(K)_c(f_c compose z))(t), (cal(K)_h(f_h compose z))(t))), $
其中 $z=(u,v)$。压缩映射原理给出唯一不动点 $z_xi^*$；令 $h(xi)=(z_xi^*(0))_2$。则每个 $z_xi^*$ 是耦合系统在全直线上的解，其轨道始终位于图 $v=h(u)$ 中；中心坐标满足约化方程，时间平移与不动点族相容。图映射满足 Lipschitz 估计
$ norm(h(xi)-h(xi'))<=frac(2K_h L_h, alpha-eta) frac(K_c,1-theta) norm(xi-xi'). $
若 $f_c(0)=f_h(0)=0$，则 $h(0)=0$；若再设 $f_h$ 在原点可微且导数为零，则 $h$ 在原点也可微且导数为零。此外，任一 $C_eta$ 中的完整解都由其初始中心坐标唯一确定。]

#proof[
关键是把系统改写为两条积分方程并作压缩映射。完整有界轨道必须满足
$u=e^(t A_c)xi+cal(K)_c(f_c compose z)$ 与 $v=cal(K)_h(f_h compose z)$，这正是不动点方程。由加权估计，两分量对应的 Lipschitz 常数分别为 $K_c L_c/(eta-gamma)$ 与 $2K_h L_h/(alpha-eta)$，故 $theta<1$ 时为压缩。固定点自动满足原微分方程，其图在流下不变；唯一性同时给出完整轨迹的刻画。]

为进一步得到正则性，令 $0<=gamma<eta<eta'<alpha$ 且两个权下的压缩常数均小于 $1$，并设 $f_c,f_h$ 为 $C^1$ 且导数一致有界。对截断非线性作径向化，使用三次 Hermite 截断
$ chi(s)=cases(1 & s<=1, ((4-s)^2(2s+1))/27 & 1<s and s<4, 0 & s>=4), $
它属于 $C^1(bb(R))$，满足 $0<=chi<=1$ 与 $abs(chi'(s))<=1/2$，从而可把局部问题化为全局 Lipschitz 问题而不改变原点附近的动力学。

#theorem[正则性、不变方程与射流逼近][
在上述严格权分离下，$xi |-> z_xi^*$ 是从 $E_c$ 到 $C_(eta')$ 的 $C^1$ 映射，且与权包含相容；因此 $h$ 全局 $C^1$，并处处满足不变方程
$ D h(x)(A_c x+f_c(x,h(x)))-A_h h(x)-f_h(x,h(x))=0. $
当 $f_c(0)=f_h(0)=0$、$A_h$ 与 $P_s$ 交换，且固定轨道中心坐标满足 $norm((z_xi^*t)_1)<=2K_c norm(xi)e^(nu abs(t))$ 时，卡尔逼近定理表明：候选图的加权不变缺陷不超过 $epsilon$ 时，它与真实中心流形之差受常数倍的 $epsilon$ 控制；选取 $q>=1$ 及 $q nu<eta_q<alpha$ 可得到相应的 $q$ 阶射流误差估计。最后，在实 Hilbert 空间上以径截断处理局部数据后，对每个满足 $q gamma<alpha$ 的 $q$，原点邻域内存在局部 $C^1$ 中心流形，且具有任意指定阶的射流逼近；对任意局部 $C^1$ 候选图，只要候选图在原点取零而不必假设其导数为零，小不变缺陷同样给出相应的局部误差界。]

#proof[
径向截断把球外非线性改为全局 Lipschitz，而在原点邻域内保持原向量场不变。两尺度 Neumann 展开证明不动点族对 $xi$ 可微；对不动点方程求导并令 $t=0$，即得不变方程。卡尔估计把候选图的缺陷与真实中心流形之差相比较，加权积分算子的范数给出误差常数；截断只改变球外动力学，故局部结论回到原系统。]
