== 矩阵结构、对角化与加速共识

设 $R$ 为交换环，$K$ 为域。
#definition[相似与合同对角化][对指标集 $iota$ 上的方阵族 $(M_j)_(j in iota)$，若存在可逆矩阵 $P$ 及对角元族 $d_j$，使 $P^(-1)M_j P="diag"(d_j)$ 对所有 $j$ 成立，称该族可同时相似对角化；若改为 $P^(upright("T"))M_j P="diag"(d_j)$，则称其可同时合同对角化。]
#theorem[同时对角化判据][在域 $K$ 上，方阵族可同时相似对角化，当且仅当每个成员均可对角化且两两交换；等价地，存在由所有成员的共同特征向量组成的基。若 $2$ 在 $K$ 中可逆，则每个对称矩阵均合同于对角矩阵；无限域上的有限对称族，其秩亏情形可按线性束的最大秩及公共核约化为非退化块。]
#proof[必要性来自对角矩阵的交换性；充分性逐个分解特征空间，并以交换性保证相容。合同情形由合同消元及公共核分离得到。]
相似对角化对分块直和逐块成立，在代数闭域上等价于相应自同态半单；在约化交换环上，可对角化的幂零矩阵必为零。代数闭域且特征不为二时，二阶情形由特征判别式判定，纯量矩阵除外。

令 $J_m$ 为反序置换矩阵。Cauchy 矩阵由 $C(x,y)_(i j)=(x_i+y_j)^(-1)$ 定义；块 Toeplitz 矩阵的各块只依赖块指标差，块循环矩阵只依赖其模 $N$ 的差；中心对称矩阵满足 $J_m C J_n=C$。
#theorem[结构矩阵的精确公式][若 $x_i+y_j != 0$，则
$ op("det") C(x,y) = frac(product_(i<j)(x_j-x_i)(y_j-y_i), product_(i,j)(x_i+y_j)) $。
若 $omega$ 是域中的本原 $N$ 次单位根，$F_(r j)=omega^(r j)$，且 $L(c)$ 是由 $c$ 生成的循环矩阵，则
$ L(c)F=F"diag"(lambda), quad lambda_j=sum_r c(-r)omega^(r j) $。
实中心对称矩阵
$ C=mat(delim: "(", A, J_m B J_m; B, J_m A J_m) $
经正交矩阵
$ Q=frac(1,sqrt(2))mat(delim: "(", I_m,I_m; J_m,-J_m) $
化为
$ Q^(upright("T")) C Q=mat(delim: "(", A+J_m B,0; 0,A-J_m B) $，
故其特征多项式分解为两个块特征多项式之积。]
#proof[Cauchy 公式由交替性和次数比较得到；Fourier 模态给出特征向量，本原性使 Vandermonde 矩阵可逆；反序置换则分离对称与反对称子空间。]
矩形差分 Cauchy 矩阵适当选取 $r$ 行并补以 $n-r$ 个标准基行，可得满秩方阵。$N$ 块 Toeplitz 矩阵可嵌入 $2N$ 块循环矩阵的左上块，乘法遂化为循环卷积。奇数阶中心对称矩阵正交约化为一个加边块与 $A-J_m B$ 的直和；非负时 Perron 根约化到加边块，非负三阶矩阵的谱全为实数。

对 $W subset.eq bb(R)^n$，称非零且支撑在 $W$ 中极小的向量为初等向量；若 $y_i != 0$ 时 $x_i y_i>0$，则称 $y$ 符合 $x$。令 $kappa(W)$ 为初等向量非零坐标比绝对值的上确界，并与 $1$ 取最大；矩阵情形定义为 $kappa(A)=kappa(op("ker")A)$。
#theorem[共形回路分解][每个 $z in W$ 都是至多 $n$ 个符合 $z$ 的初等向量之和，且这些向量可排列使其尾部支撑严格递减。]
#proof[每步减去一个同号初等向量的适当倍数并使支撑减小，迭代即得结论。]
同一支撑的初等向量互为非零倍数，$op("ker")A$ 的初等向量支撑至多 $m+1$；$kappa$ 对非零行缩放和列重复不变。若这些初等向量均可整数化，记相应最大整数失衡为 $bar(kappa)(A)$，则添入整数行 $d$ 后
$ kappa(mat(delim: "(", A; d)) <= 2(m+1)norm(d)_infinity bar(kappa)(A)^2 $。
任意矩阵均可由左右可逆矩阵化为秩标准形，等维子空间有公共补；只要域元数大于二或阶数不为一，每个方阵都是两个可逆矩阵之和。设 $bb(F)_q$ 上 $B$ 为 $m times n$ 矩阵、$S$ 为 $m times m$ 矩阵，且二者按列拼接后满行秩，则对均匀随机 $Z$，
$ op("Pr")(op("rank")(B+S Z)=m)>1-frac(q^m,q^n(q-1)) $；
若 $q>2$ 或 $m<n$，该概率大于 $1/2$，两个此类事件可由同一 $Z$ 同时实现。

对域上方阵 $A$，记 $A^D$ 为 Drazin 逆，$k=op("ind")(A)$ 为使 $op("rank")A^k=op("rank")A^(k+1)$ 的最小非负整数。
#theorem[核心—幂零分解][每个域上方阵均有 Drazin 逆；$op("range")A^k$ 与 $op("ker")A^k$ 互为补空间。令 $C_A=A A^D A$、$N_A=A-C_A$，则 $C_A$ 群可逆，$N_A$ 幂零，$C_A N_A=N_A C_A=0$，且 $A=C_A+N_A$ 是核心部分指标至多一、幂零部分与核心部分双向零化的唯一分解。]
#proof[Fitting 直和给出可逆核心块与幂零核块；它们上的投影唯一。]
在带星序的域上，以 $A^dagger$ 表示 Moore–Penrose 逆。若 $k<=m$，Greville 公式为
$ A^D=A^m(A^(2m+1))^dagger A^m $。
EP 矩阵等价于 $A$ 与 $A^*$ 的列空间相同，此时 $A^D=A^dagger$。Core–EP 条件 $A^dagger C_A=C_A A^dagger$ 与 $k$-EP 条件 $A^k A^dagger=A^dagger A^k$ 等价。令
$ E_A=A^D A^k(A^k)^dagger,quad D_A=A^D A A^dagger,quad M_A=A^dagger A A^D,quad P_A=A^dagger C_A A^dagger $，
它们分别是 Core–EP、DMP、MPD、CMP 逆，均由三方程或给定值域与零空间唯一刻画；Core–EP 时 $D_A=M_A=P_A=A^D$。

对 $n>0$ 个节点，令 $J=n^(-1)1 1^(upright("T"))$、$Pi=I-J$。行和列均为 $1$ 的实方阵称为平衡共识矩阵；其 Kronecker 提升保持共识分量，分歧分量的演化由 $W-J$ 控制。任意多项式满足
$ P(W)=Pi P(W-J)+P(1)J $，
故 $P(1)=1$ 保持平衡性。令 $r=sqrt(rho)$，$Q_t(X)=T_t(X/r)/T_t(1/r)$；当 $r=0$ 时取 $Q_0=1$、$Q_t=X$。Liu–Morse 多项式满足 $P_0=1$、$P_1=(1+eta)X-eta$ 及 $P_(t+2)=(1+eta)X P_(t+1)-eta P_t$。
#theorem[加速共识的收缩率][设 $W$ 为对称平衡共识矩阵，$rho=norm(W-J)^2<1$。则
$ norm(Q_t(W)-J)<=2(1-sqrt(1-sqrt(rho)))^t $。
若 $W$ 半正定，取 $eta=(1-sqrt(1-rho))/(1+sqrt(1-rho))$，则
$ norm(P_t(W)-J)<=((1-sqrt(eta))t+2)(sqrt(eta))^t $。
相应地，$T>=log(4/epsilon)/(2sqrt(1-sqrt(rho)))$ 或 $T>=op("max")(2/sqrt(1-sqrt(rho)),log(4/epsilon)/sqrt(1-sqrt(rho)))$ 分别保证两种协议的算子范数平方不超过 $epsilon$。]
#proof[谱定理把范数化为分歧子空间上的多项式最大值；Chebyshev 极小极大界与 Liu–Morse 的第二类 Chebyshev 闭式分别给出两项估计。]
在 $mat(delim: "(", 4/5,1/5;1/5,4/5)$ 上，Liu–Morse 一步把分歧范数从 $3/5$ 降至 $5/9$；而在 $mat(delim: "(", 1/100,99/100;99/100,1/100)$ 上，虽 $norm(W-J)=0.98$，Liu–Morse 一步却放大分歧，说明半正定条件不可删去。
