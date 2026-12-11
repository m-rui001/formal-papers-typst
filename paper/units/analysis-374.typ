== 差分算子、Kaluza 序列、树空间与缺项统计收敛

设 $G$ 为交换群。把双序列 $x:bb(N) times bb(N) -> G$ 沿两条坐标轴零延拓为 $tilde(x)$，定义二元差分
$ (Delta_(11)x)(m,n)=tilde(x)(m+1,n+1)-tilde(x)(m,n+1)-tilde(x)(m+1,n)+tilde(x)(m,n) $
以及矩形前缀和
$ (Sigma_(11)w)(m,n)=sum_(i=0)^m sum_(j=0)^n w(i,j). $
二者互为逆，因而都是单射，并给出双序列空间上的线性自同构。

若实双序列 $x$ 满足 $sum_p abs((Delta_(11)x)(p))<infinity$，称它具有绝对可和的有界变差；全体这样的 $x$ 构成空间 $"bv"_(11)$，其范数为 $norm(x)=sum_p abs((Delta_(11)x)(p))$。

#theorem[差分给出的等距同构][
$Delta_(11):"bv"_(11) -> ell^1(bb(N) times bb(N))$ 是满射线性等距同构，其逆为 $Sigma_(11)$。此外，每个 $x in "bv"_(11)$ 满足 $abs(x(p))<=norm(x)$，因而每个坐标泛函都是 1-Lipschitz 的。
]
两次伸缩求和给出 $Delta_(11)Sigma_(11)=id$ 与 $Sigma_(11)Delta_(11)=id$，等距性则由范数的定义直接得到。

常值双序列 $1$ 的范数为 $1$，而棋盘序列 $(m,n) |-> (-1)^(m+n)$ 不属于 $"bv"_(11)$。

设 $M>0$。实序列 $c$ 称为界为 $M$ 的 Kaluza 序列，如果 $c_0=1$，$c_n>0$，并且相邻比 $c_(n+1)/c_n$ 单调不减、以 $M$ 为上界。此时 $c_n<=M^n$，且
$ c_(n+1)^2<=c_n c_(n+2), $
即 $c$ 离散对数凸。递归定义更新系数
$ q_0=0, quad q_(n+1)=c_(n+1)-sum_(k=0)^n c_(n+1-k)q_k. $
它正是离散更新方程 $c_n=delta_(n,0)+sum_(k=0)^n c_(n-k)q_k$ 的唯一解，并且只要相邻比单调不减便有 $q_n>=0$。

#theorem[Kaluza 引理][
设 $c$ 为界为 $M$ 的 Kaluza 序列，$q$ 为其更新系数。则对 $abs(z)<1/M$，
$ sum_(n=0)^infinity c_n z^n = lr((1-sum_(n=0)^infinity q_n z^n)^(-1)), $
而且两级数均绝对收敛，$sum_(n=0)^infinity q_n abs(z)^n<1$。
]
#proof[
绝对收敛由 $c_n<=M^n$ 得到。把两个幂级数逐项相乘，更新方程使 $n>0$ 的系数全部消去；系数的非负性保证分母不为零。
]
几何序列 $n |-> r^n$（$0<r<=M$）与 $n |-> 1/(n+1)$ 都是 Kaluza 序列。

设 $cal(T)=2^{<omega}$ 为二进树，节点按前缀序比较。子集 $S$ 称为段，若其中任意两个节点可比且 $S$ 序凸；极大的段称为分支，恰由无穷二进制序列给出；序凸子集称为完备子树，向上锥 $lr(\{v | u<=v\})$ 及其补、与 $u$ 不可比的节点之集都是完备子树。树分割是 $cal(T)$ 的两两不交非空段族；全体树分割可嵌入为 $lr(\{0,1\})^(cal(T) times cal(T))$ 的闭子集，故为紧 Hausdorff 空间。对有限支撑函数 $f:cal(T)->bb(R)$，令
$ norm(f)^2=sup_P sum_(S in P) lr((sum_(u in S) f(u))^2), $
其中上确界取遍一切树分割 $P$。James 树空间 $"JT"$ 是该赋范空间的完备化。

#theorem[James 树空间的性质][
每个 $x in "JT"$ 的坐标满足 $abs(x(u))<=norm(x)$，并沿余有限滤子趋于零；其范数在某个树分割上达到。若 $x$ 支撑在完备子树 $K$ 中，则可在各段均含于 $K$ 的分割上达到。限制到完备子树的坐标投影是压缩线性映射，且 $ell^2$ 范数不超过 $"JT"$ 范数。
]
有限支撑情形由段和的平方和估计得到，再由稠密性传给完备化；范数的可达性来自分割空间的紧性与分割范数对分割的连续性。
经典段范数 James 空间实现为支撑在最左分支上的闭子空间，并与 $"JT"$ 的相应闭分支子模线性等距。

设 $X$ 为伪度量空间。缺项指标序列是严格递增的 $theta:bb(N)->bb(N)$，$theta_0=0$，其块长 $h_r=theta_r-theta_(r-1)$ 趋于无穷；第 $r$ 个缺项块为 $(theta_(r-1),theta_r]$，块比为 $q_r=theta_r/theta_(r-1)$（$r>=2$）。对 $beta in bb(R)$，$beta$ 阶统计收敛要求对每个 $epsilon>0$，区间 $[1,n]$ 中使 $op("dist")(x_k,a)>=epsilon$ 的指标数除以 $n^beta$ 趋于零；把区间换成缺项块得缺项统计收敛，把计数换成 $sum_k op("dist")(x_k,a)^p$ 得强 $p$-Cesàro 可和与强缺项可和。Nakano 模函数是 $[0,infinity)$ 上非负、仅在 $0$ 处为零、次可加、单调并在 $0$ 处右连续的函数；它满足 $abs(f(x)-f(y))<=f(abs(x-y))$，因而一致连续；恒等函数、$x |-> x^p$（$0<p<=1$）、$x/(1+x)$ 与截断函数 $min(x,1)$ 都是例子。把距离换成 $f(op("dist")(x_k,a))^(p_k)$，即得模意义下的强缺项可和。

#theorem[包含关系与比较判据][
设 $0<alpha<=beta<=gamma$，$p>0$。则强缺项可和关于阶单调，且 $N_theta^beta(p) subset S_theta^gamma$、$w_p^beta subset S^gamma$，极限保持。若 $liminf_r q_r>1$，则 $S^beta subset S_theta^beta$ 且 $w_p^beta subset N_theta^beta(p)$；若 $0<beta<=1$ 且 $limsup_r q_r<infinity$，则 $S_theta^beta subset S$。对二进序列 $theta_r=2^r$ 与 $0<beta<=1$，有 $S_(2^r)^beta=S^beta$ 与 $N_(2^r)^beta(p)=w_p^beta$。当 $0<beta<gamma<=1$ 时，在至少含两个点的度量空间中 $S_theta^beta$ 真包含于 $S_theta^gamma$；而当 $beta>1$ 时极限不再唯一。
]
块长趋于无穷使 $h_r^beta$ 控制异常指标的计数，强可和情形用逐项比较化为计数型估计；块比条件给出缺项块与整段之间的双向控制，严格性则由稀疏子列构造。

设 $bb(K)$ 为 $bb(R)$ 或 $bb(C)$，$p:bb(N)->bb(R)$ 为正指数序列，并记 $M=max(1,sup_k p_k)$。Maddox 空间由 $ell_infinity(p)$、$c_0(p)$、$c(p)$ 与 $ell(p)$ 组成，它们分别要求 $norm(x_k)^(p_k)$ 有界、趋于零、存在 $l$ 使 $norm(x_k-l)^(p_k) -> 0$，以及 $sum_k norm(x_k)^(p_k)<infinity$。函数 $g:X->bb(R)$ 称为准范数，若它非负、$g(0)=0$、$g(-x)=g(x)$、次可加，且标量乘法关于它连续；再要求 $g(x)=0$ 蕴含 $x=0$ 时称为全准范数，它诱导平移不变度量 $op("dist")(x,y)=g(x-y)$。Maddox 泛函为
$ g_p(x)=sup_k norm(x_k)^(p_k/M). $
在半赋范加法群上，$0<r<=1$ 时 $x |-> norm(x)^r$ 次可加，故 $abs(x)^(1/2)$ 是 $bb(R)$ 上的全准范数，而 $abs(x)^2$ 不是。

#theorem[Maddox 泛函、对偶与矩阵刻画][
若 $p$ 有正上界，则 $g_p$ 在 $c_0(p)$ 上是全准范数；若还有 $inf_k p_k>0$，在 $c(p)$ 上亦然。$c_0(p)$ 是 $ell_infinity(p)$ 中的闭线性子空间，其坐标单位向量构成度量 Schauder 基。$ell_infinity(p)$ 的 $alpha$-对偶为
$ M_infinity(p)=lr(\{a | forall N>=2, sum_k norm(a_k) N^(1/p_k)<infinity\}), $
而 $c(p)$ 的 $alpha$-对偶为 $ell_1$，其 $beta$-对偶为 $M_0(p)$ 与条件收敛序列的交，其中 $M_0(p)$ 由存在 $B>1$ 使 $sum_k norm(a_k) B^(-1/p_k)<infinity$ 的序列组成。无穷矩阵变换把 $ell_infinity(p)$、$c_0(p)$、$c(p)$ 映入 $ell_infinity(q)$、$c_0(q)$、$c(q)$、$ell(q)$ 的 Grosse–Erdmann 型刻画，其统一形式为：每行以 $N^(1/p_k)$ 或 $N^(-1/p_k)$ 为权绝对可和，且相应的行和上确界一致有界（对 $c_0(p)$ 型源空间只需存在一个这样的 $N$）；以 $ell(q)$ 为目标时，还要求有限列集上的列和的 $q_n$ 次幂之和关于列集一致有界。
]
准范数的各条性质由指数的正规化与 $p_k>0$ 时幂函数的单调性得到；对偶刻画取坐标单位向量与块指示函数为试验序列，再交换求和次序。矩阵情形用有限截断与一致有界性逼近。
