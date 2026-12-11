== 分析中的正则性、耗散与逼近结构

设 $R$ 为环，$x,lambda in R$，$n in bb(N)$。定义退化下降阶乘
$ (x)_(n,lambda) = product_(k=0)^(n-1) (x-k lambda). $
它满足 $(x)_(0,lambda)=1$ 以及
$ (x)_(n+1,lambda)=(x)_(n,lambda)(x-n lambda)=x(x-lambda)_(n,lambda). $
在域 $F$ 中，若 $lambda != 0$，则 $(x)_(n,lambda)=lambda^n(x/lambda)_n$；而 $(x)_(n,0)=x^n$，$(x)_(n,1)$ 是经典下降阶乘。对实参数 $lambda != 0$，定义
$ e_lambda(u)=(1+lambda u)^(1/lambda). $

#theorem[退化指数与平方根正则性][
设 $lambda>0$，并令 $I_lambda=(-1/lambda,infinity)$。函数 $e_lambda$ 在 $I_lambda$ 上正值且属于 $C^infinity$；对任意 $x in bb(R)$，
$ frac(upright("d")^k,upright("d")u^k)(1+lambda u)^(x/lambda) = (x)_(k,lambda)(1+lambda u)^(x/lambda-k). $
特别地，$e_lambda^((k))(0)=(1)_(k,lambda)$。当 $abs(lambda u)<1$ 时，
$ sum_(j=0)^infinity frac((x)_(j,lambda),j!)u^j=(1+lambda u)^(x/lambda), $
且 $lim_(lambda -> 0^+)e_lambda(u)=upright("e")^u$。

另一方面，设 $K$ 在 $[a,b]$ 上非负且绝对连续，$g$ 在该区间上可积，并在 $K$ 的零集上几乎处处非负。若几乎处处有
$ K'(t)<=2sqrt(K(t))g(t), $
则 $sqrt(K)$ 也在 $[a,b]$ 上绝对连续，且几乎处处有 $(sqrt(K))'(t)<=g(t)$。若 $m>0$ 且右端换成 $sqrt(2m K(t))g(t)$，则相应结论为 $(sqrt(2K/m))'(t)<=g(t)$。
]
#proof[
在正底数区间上，实幂函数由指数与对数复合而成，故其光滑性和导数公式可由归纳得到，级数则是带余项的广义二项式展开。平方根情形中，先取 $w_n(t)=sqrt(K(t)+(n+1)^(-2))$；在 $K=0$ 处利用内部极小值原理控制导数，再以 $max(g,0)$ 控制负部并应用控制收敛定理。缩放形式由同一论证直接得到。
]

在伪度量空间 $X$ 中，称 $T:X arrow.r X$ 在 $C subset X$ 上为副压缩算子，如果对每个 $z in C inter op("Fix")(T)$，都有
$ op("dist")(z,T x)<=op("dist")(z,x) $
对所有 $x in C$ 成立，并在 $x in C without op("Fix")(T)$ 时严格小于。若有限选择映射 $phi$ 局部满足 $phi(y) subset.eq phi(x)$，则它定义并集算子
$ T(x)=lr(\{T_i(x) | i in phi(x)\}). $
相应的 Krasnoselskii–Mann 更新为 $lr(\{(1-t)x+t T_i(x) | i in phi(x)\})$；在凸集上且 $t in [0,1]$ 时，它保持该集合。

设 $s(rho,e)$ 为比熵，记其偏导数为 $s_rho$、$s_e$ 等。在 $s_e != 0$ 处定义温度和压强
$ T=(s_e)^(-1), quad p=-frac(rho^2s_rho,s_e), $
并令 $tilde(s)(tau,e)=-s(tau^(-1),e)$。置
$ A=2rho s_rho+rho^2s_(rho rho), quad B=rho s_(rho e), quad C=s_(e e). $
容许热力学状态是指 $rho>0$、$s$ 在该点二阶连续可微、$s_e>0$、$A<0$、$C<0$ 且 $A C-B^2>0$。定义
$ K_M=mat(delim: "(", -A/rho, -B; -B, -rho C), quad g=mat(delim: "(", s_rho; s_e), $
以及 $H_(a,b)=a K_M-b rho g g^upright("T")}$；定压比热满足 $c_p=rho g^upright("T")K_M^(-1)g$。

#theorem[压缩下降与热力学耗散][
设 $(T_i)_(i in iota)$ 是 $C$ 上连续的有限族副压缩算子，$K subset C$ 紧，$z_*$ 是它们的共同固定点。对每个 $epsilon>0$，存在 $delta>0$，使得只要 $x in K$ 且 $op("dist")(x,T_i(x))>=epsilon$，便有
$ op("dist")(z_*,T_i(x))<=op("dist")(z_*,x)-delta. $

在每个容许状态上，$tilde(s)$ 的 Hessian 正定；若开凸集 $U subset (0,infinity) times bb(R)$ 的每一点均为容许状态，则 $tilde(s)$ 在 $U$ 上严格凸。此外，$K_M$ 正定，$c_p>0$，并且
$ H_(a,b) "正定" <=> a>0 "且" frac(a,c_p)-b>0. $
临界误差矩阵 $E=-H_(1,c_p^(-1))$ 不正定，而 $-E$ 半正定并以 $K_M^(-1)g$ 为非零核向量。
]
#proof[
紧性把逐点严格下降转化为统一下降余量。热力学部分先由变量替换计算 $tilde(s)$ 的二阶导数，再用二阶对称矩阵的行列式判据；$H_(a,b)$ 的结论来自秩一修正公式及 $c_p$ 的双线性表示。理想气体以及满足 $b rho<1$ 的余体积气体给出容许状态的具体例子。
]

设 $H$ 为实或复 Hilbert 空间，以 $0<=S<=T$ 表示正算子的 Loewner 序。记 $norm(T)_("nuc")$ 为核范数，$op("tr")(T)$ 为算子迹。

#theorem[正迹类算子的谱展开][
若 $0<=S<=T$，则 $norm(S)_("nuc")<=norm(T)_("nuc")$；若 $T$ 为迹类算子，则 $S$ 也是迹类且紧。正迹类算子的迹是实非负数，并满足
$ op("tr")(T)=sum_i op("Re")lr(chevron.l b_i,T b_i chevron.r)=norm(T)_("nuc"), $
其中右端与 Hilbert 基的选取无关；迹为零当且仅当 $T=0$。若正算子列 $R_n$ 递减、强算子收敛于 $R_infinity$，且 $R_0$ 为迹类，则 $op("tr")(R_n) -> op("tr")(R_infinity)$。

紧正算子 $T$ 具有算子范数意义下的展开
$ T=sum_r mu_r P_(u_r), $
其中 $(u_r)$ 是值域中的正交规范族，$mu_r>0$ 且沿余有限滤子趋于零，$P_(u_r)$ 是秩一正交投影。若 $T$ 为迹类，则 $sum_r mu_r=op("tr")(T)$。此外，若有界算子 $A$ 在 $overline(op("ran")(T^(1/2)))$ 上满足
$ alpha norm(v)^2<=op("Re")lr(chevron.l v,A v chevron.r), $
则 $alpha op("tr")(T)<=op("Re")op("tr")(T^(1/2)A T^(1/2))$。
]
#proof[
核范数单调性由正算子的核分解得到，迹的基无关性则由 Hilbert–Schmidt 判据和 Parseval 恒等式推出。单调强收敛下的迹收敛是 Tannery 型控制收敛定理的应用。紧正算子的谱分解给出秩一展开，而平方根共轭估计由相应二次型不等式逐项求和得到。
]

设 $X$ 为非空紧度量 Borel 空间。连续函数 $sigma:bb(R) arrow.r bb(R)$ 称为 sigmoidal，若 $sigma(t)->0$ 当 $t->-infinity$，且 $sigma(t)->1$ 当 $t->infinity$。给定 $cal(F) subset C(X,bb(R))$，浅层网络空间 $cal(N)_sigma(cal(F))$ 由所有形如
$ g(x)=sum_(j=1)^N a_j sigma(f_j(x)+theta_j), quad N>=1, $
的函数组成。称 $cal(F)$ 分离有符号测度，如果所有推前 $f_*mu$ 均为零便推出 $mu=0$；称 $sigma$ 对 $cal(F)$ 有判别性，如果所有原子函数 $sigma(f+theta)$ 对 $mu$ 的积分均为零便推出 $mu=0$。

设 $cal(S)$ 是集合半格。一个有界复值乘法函数 $psi$ 称为半特征函数，其 Laplace 变换为
$ cal(L)_mu(psi)=integral_(cal(S)) psi dif mu. $
在开紧集半格的命中—遗漏拓扑中，半特征函数的支撑是开集，且函数本身等于其支撑指示函数。

#theorem[测度判据与拉普拉斯反演][
若 $sigma$ 连续且对非空族 $cal(F)$ 有判别性，则 $cal(N)_sigma(cal(F))$ 在 $C(X,bb(R))$ 中一致稠密。若 $sigma$ 连续且为 sigmoidal，而 $cal(F)$ 对实数倍封闭并分离有符号测度，则同一稠密性结论成立。因此，在可分 Banach 空间的任意非空紧子集上，由连续线性泛函限制生成的浅层网络对每个连续 sigmoidal 激活函数均一致稠密。

有限测度下，可测半特征函数自动可积。对有限集半格上的函数 $Phi$，变换
$ cal(L)Phi(X)=sum_(A subset.eq X)Phi(A) $
可由幂集上的交错求和反演；在开紧集半格上，有限 Borel 测度在基本命中—遗漏集上的值可由 Laplace 变换的迭代差分恢复。故有限正则 Borel 测度由其 Laplace 变换唯一确定。
]
#proof[
网络稠密性由 Hahn–Banach 定理和 Riesz 表示定理化为有符号测度的消失判据，sigmoidal 情形则通过尺度变换及两端渐近极限证明判别性。半特征函数的支撑表示给出 Borel 可测性。离散反演是幂集上的容斥原理，拓扑反演则对基本集族反复取差；正则性最终把基本集上的相等延拓为测度相等。
]

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$。对矩阵 $A=(a_(i j))$，其诱导算子 $A:ell_infinity^n(bb(K)) arrow.r ell_infinity^m(bb(K))$ 满足
$ norm(A)=op("max")_i sum_j abs(a_(i j)). $
记 $lambda(E)$ 为 $E$ 的绝对投影常数，即所有包含 $E$ 的等距副本上投影范数的下确界；相对投影常数则只在给定环境中取下确界。

#theorem[有限维投影常数][
有限维空间中的相对投影常数可由某个投影达到；在有限维 $ell_infinity$ 空间中，子空间的绝对投影常数等于其相对投影常数。若 $op("dim")E=m$，则
$ lambda(E)<=d_"BM"(E,ell_infinity^m(bb(K))). $
对任意有限维实赋范空间 $E$ 和 $epsilon>0$，存在 $N$ 及 $E$ 到 $ell_infinity^N(bb(R))$ 的线性嵌入，其 Banach–Mazur 距离小于 $1+epsilon$。
]
#proof[
行和公式通过逐行选取模长为一且与矩阵元同相位的坐标达到。有限维性使有界投影集合紧，从而投影常数可达。嵌入则取对偶单位球面的有限网，并由该网上的赋值映射构造。
]

小投影猜想断言：若非平凡有限维实空间 $E$ 满足 $lambda(E)<4/3$，则
$ d_"BM"(E,ell_infinity^m(bb(R)))<=frac(lambda(E),4-3lambda(E)). $
该猜想对有限 $ell_infinity$ 子空间的形式与一般形式等价，一维情形无条件成立。阈值不可放宽：$ell_infinity^3(bb(R))$ 中的零和超平面
$ V=lr(\{x in ell_infinity^3(bb(R)) | x_1+x_2+x_3=0\}) $
满足 $lambda(V)=4/3$。
