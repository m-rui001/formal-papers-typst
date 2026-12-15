== 自然梯度：Fenchel 对偶、Sobolev 空间与谱预条件

#definition[配对共轭与镜像映射][
设 $X,Y$ 为实赋范空间，$B: X times Y -> RR$ 为连续双线性配对。对 $Phi:X->RR$，定义
$ Phi^*(y) = sup_(x in X) (B(x,y)-Phi(x)), $
称为 $Phi$ 关于 $B$ 的扩展实值 Fenchel–Legendre 共轭；上确界有限时取其实值。若 $m:X->Y$ 为镜像映射、$n:Y->X$ 为其逆映射，则步长为 $alpha$、方向为 $g in Y$ 的镜像下降步为
$ x^+ = n(m(x)-alpha g). $
]

由定义立即得到 Fenchel–Young 不等式 $B(x,y) <= Phi(x)+Phi^*(y)$；当 $B(chevron.l dot,y chevron.r)$ 恰为 $Phi$ 在 $x$ 处的 Fréchet 导数时取等。严格凸函数的 Fréchet 导数单射，这保证镜像映射可逆。若 $A:X->Y$ 是连续线性同构且 $B(u,A v)=B(v,A u)$，则修正势
$ Phi_A(x)=frac(1,2) B(x,A x) $
的实值共轭为 $Phi_A^*(y)=frac(1,2) B(A^(-1)y,y)$，并满足
$ D Phi_A^*(y)(v)=B(A^(-1)y,v) quad (v in Y). $

#theorem[逆镜像映射][
设 $Phi$ 为 $mu$-强凸，$0<mu$，且在 $y_0$ 的邻域 $U$ 上 $g:Y->X$ 满足
$ D Phi(g(y))(v)=B(v,y) quad (v in X, y in U). $
则 $Phi^*$ 在 $U$ 上可微，且
$ Phi^*(y)=B(g(y),y)-Phi(g(y)), quad D Phi^*(y)(v)=B(g(y),v). $
因此 $g$ 正是共轭函数的逆镜像映射。
]

记 $Phi$ 的 Bregman 散度为 $D_Phi(x,z)=Phi(x)-Phi(z)-B(x-z,op("grad")Phi(z))$。若 $n$ 是 $op("grad")Phi$ 的右逆，则镜像步 $x^+=n(op("grad")Phi(x)-alpha g)$ 极小化泛函
$ z arrow.r D_Phi(z,x)+alpha B(z-x,g). $
这正是镜像下降的变分含义；当镜像映射取线性同构 $A$ 时，它退化为预条件梯度步 $x-alpha A^(-1)g$。

#theorem[实阶 Sobolev 空间与 Bessel 位势][
设 $E$ 为有限维实内积空间。对任意 $s in RR$，全空间 $H^s(E)$ 由 Fourier 变换满足
$ norm(u)_(H^s(E))^2 = integral_E (1+norm(xi)^2)^s abs(hat u(xi))^2 dif xi < infinity $
的函数组成。周期情形则在模长为 $L$ 的 $d$ 维环面上，以波向量 $k in bb(Z)^d$、频率 $omega_k=2 pi k \/ L$ 的 Fourier 系数刻画：
$ norm(u)_(H^s_(upright("per")))^2 = L^d sum_(k in bb(Z)^d) (1+abs(omega_k)^2)^s abs(hat u(k))^2. $
两类空间均为 Hilbert 空间。Bessel 位势算子 $(I-Delta)^r$ 分别按乘子 $(1+norm(xi)^2)^r$ 与 $(1+abs(omega_k)^2)^r$ 作用，并给出等距同构 $H^s -> H^(s-2r)$；当 $s_1 <= s_2$ 时有连续嵌入 $H^(s_2)->H^(s_1)$。更一般地，若正偶乘子 $sigma$ 满足
$ c(1+norm(xi)^2)^((s_1-s_2)\/2) <= sigma(xi) <= C(1+norm(xi)^2)^((s_1-s_2)\/2), $
则它诱导从 $H^(s_1)$ 到 $H^(s_2)$ 的连续线性同构；周期情形以 $(1+abs(omega_k)^2)$ 替换 $(1+norm(xi)^2)$。
]

$H^s$ 与 $H^(-s)$ 之间有连续对偶配对，Plancherel 公式将其写成 Fourier 变换的积分或级数，并满足 Cauchy–Schwarz 估计。算子
$ J_s=(I-Delta)^s : H^s -> H^(-s) $
是 Riesz–Bessel 对偶同构，且有余强制性恒等式
$ chevron.l u,J_s u chevron.r = norm(u)_(H^s)^2. $
对 $K >= 0$，令 $P_(<= K)$ 为保留 $norm(xi)<= K$（周期情形为 $abs(omega_k)<= K$）的谱截断。若 $s_1 <= s_2$，全空间中有
$ norm(u-P_(<= K)u)_(H^(s_1)) <= (1+K^2)^((s_1-s_2)\/2) norm(u)_(H^(s_2)), $
周期情形有对应的谱截断估计。对 $s >= 0$，将 $(I-Delta)^(-s):L^2->H^(2s)$ 作带限截断产生 $O(K^(-2s))$ 的 $L^2$ 尾项误差。此外，$H^1(E)$ 与弱导数空间 $W^(1,2)(E)$ 等距同构；$bb(R)$ 上具高斯谱的元在任意实阶空间中均非零。

在周期与全空间两种情形中，令
$ Phi_s(u)=frac(1,2) chevron.l u,J_s u chevron.r=frac(1,2)norm(u)_(H^s)^2. $
该势严格凸，其导数为 $D Phi_s(u)(v)=chevron.l v,J_s u chevron.r$，共轭为 $Phi_s^*(y)=frac(1,2)norm(y)_(H^(-s))^2$，且共轭的导数由逆镜像映射 $(I-Delta)^(-s)$ 给出。因此 Sobolev 镜像下降退化为
$ u_(t+1)=u_t-alpha (I-Delta)^(-s) g_t. $
在 Fourier 侧，更新先把模态乘以 $(1+lambda^2)^s$ 后减去 $alpha hat g_t$，再除以同一因子；合并后
$ hat u_(t+1)=hat u_t-alpha(1+lambda^2)^(-s)hat g_t, $
其中 $lambda=norm(xi)$ 或 $abs(omega_k)$。乘子 $r arrow.r (1+r^2)^(-s)$ 是低通滤波：当 $s>0$ 时它在 $[0,infinity)$ 上严格递减，在 $r->0$ 时趋于 $1$，在 $r->infinity$ 时趋于 $0$，故高频模态受到更强阻尼。

#example[循环矩阵的谱求解][
在模 $N$ 的循环群上，设 $C_c$ 为以 $c$ 生成的循环矩阵，$u$ 为向量。矩阵乘法等于循环卷积，且离散 Fourier 变换 $cal(F)$ 将其对角化：
$ hat(C_c u)(k)=hat c(k)hat u(k). $
共轭转置对应核 $m arrow.r overline(x(-m))$，故 $C_x^dagger C_x$ 仍为循环矩阵。若所有 $hat c(k)!=0$，方程 $C_c d=g$ 的解由逐点除法 $hat d(k)=hat g(k)\/hat c(k)$ 给出，且 $C_c$ 可逆。对正则化正规矩阵
$ H_epsilon=C_x^dagger C_x+epsilon I, $
只要 $abs(hat x(k))^2+epsilon>0$，便有
$ hat(H_epsilon^(-1)g)(k)=frac(hat g(k),abs(hat x(k))^2+epsilon). $
这是逐点谱除法与谱预条件在有限维循环群上的实现。
]
