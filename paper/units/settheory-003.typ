== 强紧致性、弱幂与组合基数

#definition[精细超滤子、乌拉姆矩阵与点质量表示][
把基数视为初始序数，令
$ cal(P)_kappa(lambda)=lr(\{x subset.eq lambda | |x|<kappa\}) $。
其上的滤子称为 $kappa$-完备的，如果少于 $kappa$ 个成员之交仍属于该滤子；超滤子称为精细的，如果对每个 $alpha in lambda$，锥
$ C_alpha=lr(\{x in cal(P)_kappa(lambda) | alpha in x\}) $
都属于它。若 $aleph_0<=kappa<=lambda$ 且存在 $cal(P)_kappa(lambda)$ 上的 $kappa$-完备精细超滤子，则称 $kappa$ 为 $lambda$-强紧致基数；若对每个 $lambda>=kappa$ 上述条件均成立，则称 $kappa$ 为强紧致基数。乌拉姆矩阵是子集族 $A_(n,i)subset.eq Omega$（$n in bb(N)$、$i in I$），每一行中的集合两两不交，而每一列满足
$ Omega without union.big_(n in bb(N)) A_(n,i) $
可数。测度 $mu$ 的可数狄拉克概率表示由点列 $(omega_n)$ 和非负权重 $(w_n)$ 组成，满足
$ sum_(n=0)^infinity w_n=1, quad mu=sum_(n=0)^infinity w_n delta_(omega_n) $。
]

#theorem[强紧致性、乌拉姆消没与可数支撑][
基数 $aleph_0$ 对每个无限 $lambda$ 都是 $lambda$-强紧致的，因而是强紧致基数；若 $kappa$ 是 $lambda_2$-强紧致的且 $kappa<=lambda_1<=lambda_2$，则 $kappa$ 也是 $lambda_1$-强紧致的。若 $|Omega|<=aleph_1$，则 $Omega$ 上不存在包含所有余单点集的可数完备超滤子，特别是不存在 $aleph_1$-完备的非主超滤子。若 $Omega$ 的每个子集都可测，则每个在单点上为零的 $s$-有限测度均为零。每个概率测度都有可数狄拉克概率表示：对有界函数 $f:Omega->bb(R)$，有
$ integral f dif mu = sum_(n=0)^infinity w_n f(omega_n) $。
]

#proof[
$cal(P)_(aleph_0)(lambda)$ 是有限子集族，各精细锥具有有限交性质，故可扩张为超滤子，而 $aleph_0$-完备性只要求有限交封闭；限制单调性由沿 $x mapsto x inter lambda_1$ 推前超滤子得到。以 $aleph_1$ 为列指标，在可数载体上取全空矩阵，在不可数且大小至多 $aleph_1$ 的载体上搬运标准乌拉姆矩阵；行的不交性给出测度消没，而可数完备性将迫使同一行中两个不交集合同时属于超滤子。概率测度的正质量点集可数，其补集上的限制由消没定理为零，故枚举正质量点即得所需表示。
]

#definition[弱幂、不可达性与塔][
对基数 $gamma,delta$ 定义弱幂
$ gamma^{<delta}=sup_(nu<delta) gamma^nu $。
不可数、正则且为极限基数的 $kappa$ 称为弱不可达基数；若对每个 $rho<kappa$ 都有 $2^rho<kappa$，则称 $kappa$ 为强极限基数，而强不可达基数恰是强极限的弱不可达基数。对无限基数 $mu$，局部奇异基数假设是
$ mu^{op("cf")(mu)}=op("max")(mu^+,2^{op("cf")(mu)}) $，
全局奇异基数假设要求每个奇异基数 $mu$ 都满足这一等式。对 $A,B subset.eq bb(N)$，记 $A subset^* B$，如果 $A without B$ 有限；无限集合 $D$ 是族 $cal(A)$ 的伪交，如果对每个 $A in cal(A)$ 都有 $D subset^* A$。一个 $alpha$-塔是无限集合的 $subset^*$-下降族 $(A_i)_(i<alpha)$，且其值域没有无限伪交。塔数 $frak(t)$ 是所有塔的最小长度基数；有界数 $frak(b)$ 是没有共同最终上界的函数族的最小基数，连续统记为 $frak(c)=2^(aleph_0)$。
]

#theorem[弱幂恒等式、奇异基数假设与塔数][
若 $delta$ 是正则无限基数且 $1<alpha<=delta$，则
$ (gamma^{<delta})^{<alpha}=gamma^{<delta} $。
若 $kappa$ 不可数且正则，则 $kappa^{<kappa}=2^{<kappa}$；对每个无限基数 $mu$，
$ (mu^+)^{<mu^+}=2^mu, quad 2^mu=(2^{<mu})^{op("cf")(mu)} $。
全局奇异基数假设等价于：凡满足 $2^{op("cf")(kappa)}<kappa$ 的奇异基数 $kappa$，均有 $kappa^{op("cf")(kappa)}=kappa^+$；广义连续统假设推出全局奇异基数假设。塔数与有界数满足
$ aleph_1<=frak(t)<=frak(b)<=frak(c) $；
若马丁公理 $"MA"(kappa)$ 成立，则 $kappa<frak(t)$；完全马丁公理给出 $frak(t)=frak(b)=frak(c)$。
]

#proof[
弱幂的幂等式以及正则基数和后继基数的恒等式，由按指数指标取余终子族、指数的分段估计及 König 不等式得到；连续统的余终数恒等式由沿 $op("cf")(mu)$ 的共尾序列取上确界得到，而广义连续统假设使每个局部等式直接成立。用超限递归不断把当前伪交分成两个不交的无限部分并选取其中之一，可在至多 $frak(c)$ 步后得到无伪交的下降族，可数对角化则给出 $aleph_1<=frak(t)$；把塔的有限差异编码为最终无界函数可得 $frak(t)<=frak(b)$，马丁公理下的结论分别由 Booth 引理及对相应稠密集族的选取得到。
]
