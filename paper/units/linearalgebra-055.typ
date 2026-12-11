== Jordan 标准形：存在性、唯一性与实形式

设 $R$ 为交换环，$n in bb(N)$。记 $N_r$ 为 $r times r$ 矩阵，其第一上对角线上的元全为 $1$，其余元全为 $0$；于是 $N_r$ 幂零，且在域上 $N_r^d$ 的秩为 $r-op("min")(r,d)$。

#definition[上 Jordan 块与 Jordan 矩阵][对 $mu in R$ 与 $r in bb(N)$，令
$ J_r(mu)=mu I_r+N_r $，
称为参数为 $mu$、大小为 $r$ 的上 Jordan 块。给定正整数 $r_1,dots,r_p$ 与 $mu_1,dots,mu_p$，$sum_i r_i=n$，把各 $J_(r_i)(mu_i)$ 沿对角线排成的 $n times n$ 分块对角矩阵称为 Jordan 矩阵。]

Jordan 块是上三角矩阵，其行列式为 $mu^r$，特征多项式为 $(X-mu)^r$；在域上，当 $r>0$ 时其极小多项式也是 $(X-mu)^r$。当 $mu$ 为单位时 $J_r(mu)$ 可逆，而当 $r>0$ 时可逆性等价于 $mu$ 为单位；在域上且 $mu!=0$ 时，其逆可写成截断的 Neumann 级数
$ mu^(-1) sum_(d=0)^(r-1)(-mu^(-1)N_r)^d $。
对任意 $m$ 有二项式展开 $(mu I_r+N_r)^m=sum_d binom(m,d) mu^(m-d)N_r^d$。若 $p$ 为多项式，则 $p(J_r(mu))$ 仍为上三角矩阵，对角元为 $p(mu)$，第一上对角元为 $p'(mu)$，此式在任意特征下成立；对角线以上的元一般由 Hasse 导数给出，特征零时为 $p$ 的各阶导数除以相应阶乘。

称两个方阵 $A,B$ 相似，若存在可逆矩阵 $P$ 使 $B=P^(-1)A P$。相似是等价关系，并对取幂、平移 $A mapsto A+c I$、多项式取值封闭；相似的矩阵有相同的迹、行列式、特征多项式、特征值与各次平移幂的核维数。在域 $K$ 上，$J_r(mu)-nu I_r$ 在 $mu!=nu$ 时可逆，而
$ op("dim") op("ker")(J_r(mu)-nu I_r)^d=cases(op("min")(d,r) & "若" mu=nu, 0 & "若" mu!=nu) $。
对 Jordan 矩阵，相应幂的核维数等于各块核维数之和；特别地，当各块大小为正时，$nu$ 的几何重数等于以 $nu$ 为参数的块的个数。

#lemma[单个 Jordan 块的刻画][设 $K$ 为域，$n>0$，$A$ 为 $n times n$ 矩阵。则 $A$ 与 $J_n(mu)$ 相似，当且仅当
$ (A-mu I_n)^n=0 $ 且 $ op("dim") op("ker")(A-mu I_n)=1 $。]

#proof[必要性由 $N_n^n=0$ 及 $N_n$ 的核是一维得出。反之，令 $N=A-mu I_n$，则 $N$ 幂零且核为一维；取 $v$ 使 $N^(n-1)v!=0$，向量 $v,N v,dots,N^(n-1)v$ 构成一组基，$N$ 在此基下即第一上对角线为 $1$ 的移位矩阵。]

#theorem[Jordan 标准形的存在性][设 $K$ 为域。若 $n times n$ 矩阵 $A$ 的特征多项式在 $K$ 上完全分裂（特别地，当 $K$ 代数闭时对任意 $A$ 成立），则 $A$ 与某个 Jordan 矩阵相似。]

#proof[由广义特征空间分解，向量空间分解为各特征值 $mu$ 的广义特征空间 $V_mu$ 的直和，且 $A-mu I$ 在 $V_mu$ 上幂零。在每个 $V_mu$ 上取 Jordan 基，即一串满足 $(A-mu I)v_(i+1)=v_i$ 的链；把各链按长度排成块并依特征值分组，便得到与 $A$ 相似的 Jordan 矩阵。]

把每个特征值对应的块大小按降序排成表，再对所有特征值取多重集，得到矩阵的 Segre 特征；Segre 特征相同的矩阵构成一个 Jordan 束，它是若干相似轨道的并。在代数闭域上，束中每个矩阵都共轭于替换标准形的特征值后所得的矩阵。

#theorem[唯一性与共轭完备性][设 $K$ 为域，$A,B$ 为特征多项式完全分裂的 $n times n$ 矩阵。则 $A$ 与 $B$ 相似，当且仅当对一切 $mu in K$ 与 $d in bb(N)$ 有
$ op("rank")(A-mu I_n)^d=op("rank")(B-mu I_n)^d $。
等价地，$A$ 与 $B$ 相似当且仅当二者具有相同的 Jordan 块多重集，即存在块指标之间的双射，同时保持块大小与特征值。]

#proof[相似变换保持各平移幂的秩，故条件必要。反之，对 Jordan 矩阵有 $op("rank")(J-mu I)^d=sum_(mu_i=mu)(r_i-op("min")(d,r_i))$（其余块的贡献为 $0$），于是核维数的二阶差分给出大小为 $d+1$ 的块的个数，从而秩相等决定了每个特征值处的块大小多重集；按块重排即得相似。]

由同一判据可知：一个完全分裂的线性变换半单，当且仅当它的全部 Jordan 块大小为 $1$，也当且仅当其极小多项式无重因子；在代数闭域上，$op("SL")(n,K)$ 与 $op("GL")(n,K)$ 的共轭轨道重合。

现在转向实矩阵。给定 $alpha,beta in R$，令
$ R(alpha,beta)=mat(delim: "(", alpha,-beta;beta,alpha) $，
它表示 $alpha+i beta$ 在 $bb(R)^2$ 上的作用；其迹为 $2 alpha$，行列式为 $alpha^2+beta^2$，且乘法遵循复数乘法。相应的大小为 $2s$ 的实 Jordan 块是以 $R(alpha,beta)$ 为对角块、以 $2 times 2$ 单位矩阵为第一上对角块的分块上双对角矩阵。把实 Jordan 块与上 Jordan 块沿对角线排成的矩阵称为实 Jordan 矩阵。

#theorem[实 Jordan 标准形][每个 $n times n$ 实矩阵都与某个实 Jordan 矩阵相似，其中各块大小为正，各共轭对的虚部参数 $beta$ 亦为正。两个这样的实 Jordan 矩阵相似，当且仅当存在块指标之间的双射，同时保持块大小、实特征值与参数 $alpha,beta$。]

#proof[把矩阵复化并在 $bb(C)$ 上取 Jordan 标准形，把属于共轭特征值对 $alpha plus.minus i beta$ 的两串块配对，每对实化给出大小为 $2s$ 的实 Jordan 块。唯一性由复化后的唯一性以及 $beta$ 与 $-beta$ 给出相似矩阵推出，并蕴含复相似向实相似的下降。]

实 Jordan 块的特征多项式为 $((X-alpha)^2+beta^2)^s$，实 Jordan 矩阵的特征多项式是各实块因子 $(X-lambda_i)^(r_i)$ 与各共轭对因子之积。

#remark[中心化子与换位子像][对 $m times n$ 矩阵 $M$，定义位置 $(i,j)$ 的臂长为 $j-i$（$n<=m$）或 $j-i-(n-m)$。则 $N_m M=M N_n$ 当且仅当 $M$ 在臂长相同的位置取相同的值，且臂长为负的位置为零；这类矩阵对加法、数乘、乘法与取负封闭。与分块对角幂零 Jordan 矩阵可交换的矩阵，恰为各子块都是这种矩阵的矩阵。更一般地，矩形算子 $Y mapsto Y J_r(mu)-J_m(lambda)Y$ 在 $lambda!=mu$ 时可逆，在 $lambda=mu$ 时其核由上 Toeplitz 型稀疏矩阵组成；此时最后一行（$r<=m$）或第一列（$m<=r$）上的稀疏子空间是换位子像的直和补，其维数等于中心化子的维数。]