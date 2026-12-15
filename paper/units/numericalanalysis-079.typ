== 置乱数字网、Walsh 分析与随机化求积

#definition[初等区间与数字网][设 $b>=2$，$s,m in bb(N)$。对精度向量 $d in bb(N)^s$ 及整数向量 $a$（$0<=a_j<b^(d_j)$），定义 $b$ 进制初等区间
$ E_(d,a) = product_(j=1)^s [a_j/b^(d_j), (a_j+1)/b^(d_j)). $
称 $[0,1)^s$ 中的 $b^m$ 点集 $P$ 为 $(t,m,s)$-网，如果每个满足 $sum_(j=1)^s d_j = m-t$ 的初等区间 $E_(d,a)$ 恰含 $b^t$ 个 $P$ 中的点。]

这些区间具有相容性：若 $d_j<=d'_j$ 且 $a'_j=b^(d'_j-d_j)a_j$，则 $E_(d',a') subset.eq E_(d,a)$；同一精度向量下的不同区间互不相交，而给定 $d$ 的全部区间构成 $[0,1)^s$ 的一个分割。由此，$(t,m,s)$-网的较粗区间（$sum d_j<=m-t$）恰含 $b^(m-sum d_j)$ 个点，较细区间则至多含 $b^t$ 个点。若以 $xi_r(i)$ 表示 $i$ 的第 $r$ 个 $b$ 进制数字，并令
$ Phi_(b,m)(i)=sum_(r=0)^(m-1) xi_r(i)/b^(r+1), $
则一维 van der Corput 点集与二维 Hammersley 点集 $(i/b^m,Phi_(b,m)(i))$ 分别给出 $(0,m,1)$-网与 $(0,m,2)$-网。

#definition[Owen 嵌套均匀置乱][对坐标 $j$、深度 $a$ 及前缀 $v in \{0,...,b-1\}^a$，记节点 $(j,a,v)$，并在每个节点独立赋予一个 $\{0,...,b-1\}$ 上的均匀随机置换。给定 $x=(x_1,...,x_s) in [0,1)^s$，设 $xi_(j,a)$ 为其坐标 $j$ 的第 $a$ 个 $b$ 进制数字；置乱规则是把 $xi_(j,a)$ 替换为节点 $(j,a,(xi_(j,0),...,xi_(j,a-1)))$ 处置换的像，再由新数字展开得到 $Y_omega(x)$。所有节点置换上的乘积概率测度称为 Owen 置乱测度。]

#theorem[单点均匀性][设 $b>1$。对任意 $x in [0,1)^s$，在 Owen 置乱测度下，映射 $omega |-> Y_omega(x)$ 的推前测度等于 $[0,1]^s$ 上的 Lebesgue 测度；因而该映射保测，并且几乎必然 $Y_omega(x)$ 落在 $[0,1)^s$ 中，其数字与逐位置乱所得数字一致。]

#proof[关键想法是逐层条件化。给定前若干位数字后，下一位置换仍均匀且独立，故各坐标的置乱数字序列构成独立的均匀 $b$ 进制数字序列；由此每个小方柱的概率等于其体积，推前测度即 Lebesgue 测度。出现全为 $b-1$ 的无穷尾的概率为零。]

记 $w_(b,k_j)$ 为 $b$ 进制第 $k_j$ 个 Walsh 函数，并令 $w_k(x)=product_j w_(b,k_j)(x_j)$。定义一维置乱核
$ kappa_(b,ell)(x,y) = cases(
1 & ell = 0,
1 & ell > 0 "且前" ell "位数字相同",
-1/(b-1) & ell > 0 "且前" ell - 1 "位相同而第" ell "位不同",
0 & "其他情形"
). $

#proposition[两 Walsh 协方差][设 $b>1$，$x,y in [0,1)^s$，$k,k' in bb(N)^s$。在 Owen 置乱测度下，
$ bb(E)[w_k(Y_omega(x)) overline(w_(k')(Y_omega(y)))] = cases(
0 & k != k',
product_(j=1)^s kappa_(b,k_j)(x_j,y_j) & k = k'.
) $]

对点集 $P=(P_1,...,P_(b^m))$ 与精度向量 $ell in bb(N)^s$，定义 Owen 增益系数
$ Gamma_ell(P)=1/b^(2m) sum_(i_1=1)^(b^m) sum_(i_2=1)^(b^m) product_(j=1)^s kappa_(b,ell_j)(P_(i_1,j),P_(i_2,j)). $

#theorem[增益系数界][设 $P$ 为 $b>1$ 进制的 $(t,m,s)$-网。则对任意 $ell$，$Gamma_ell(P)>=0$；若 $ell != 0$ 且 $sum_(j=1)^s ell_j <= m-t$，则 $Gamma_ell(P)=0$；并且对任意 $ell != 0$，
$ Gamma_ell(P) <= ((b+1)/(b-1))^s b^t/b^m. $
当 $b>=2$ 时，右端可放宽为 $3^s b^t/b^m$。]

对 $f in L^2([0,1]^s)$，记其 Walsh 系数为
$ hat(f)(k)=integral_([0,1]^s) f(x) overline(w_k(x)) dif x. $
$b$ 进制 Walsh 函数族构成 $L^2([0,1]^s,bb(C))$ 的 Hilbert 基，故有 Parseval 恒等式 $sum_k abs(hat(f)(k))^2 = integral_([0,1]^s) abs(f(x))^2 dif x$；对实值 $f$，除去 $k=0$ 后的和等于 $integral f^2-(integral f)^2$。按各坐标的 $b$ 进制数字长度分组，令 $K_ell$ 为满足 $ell_j=0 => k_j=0$、$ell_j>0 => b^(ell_j-1)<=k_j<b^(ell_j)$ 的频率集合，并令
$ sigma_ell^2(f)=sum_(k in K_ell) abs(hat(f)(k))^2. $
给定 $P$，置乱求积估计为
$ I_omega=1/b^m sum_(i=1)^(b^m) f(Y_omega(P_i)). $

#theorem[置乱网的方差][设 $b>1$，$P$ 为 $(t,m,s)$-网，$f in L^2([0,1]^s)$。则 $I_omega$ 无偏，且
$ op("Var")(I_omega)=sum_(ell != 0) Gamma_ell(P) sigma_ell^2(f) <= ((b+1)/(b-1))^s b^t/b^m op("Var")(f), $
其中和式按任意次序收敛。]

#proof[单点均匀性给出无偏性。将 $f$ 按 Walsh 基展开并代入二阶矩，不同频率的交叉项由 Walsh 协方差消失；同频项按频率壳层分组求和即得 $sum Gamma_ell(P) sigma_ell^2(f)$。最后逐项应用增益系数界，便得到关于 $op("Var")(f)$ 的估计。]
