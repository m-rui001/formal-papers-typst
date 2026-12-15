== 编码缓存与有限维量子信息

设用户集与文件集有限，文件字母表为 $cal(W)$，每用户归一化缓存容量为 $M$。对需求 $d$，记消息字母表为 $cal(M)_d$，定义归一化投递率与峰值率
$ R(d) = frac(log abs(cal(M)_d), log abs(cal(W))), quad R_("max") = sup_(d in cal(D)) R(d). $
对需求分布 $p$ 取平均率 $sum_d p(d) R(d)$；均匀平均率则取需求集乘积上的均匀平均，均匀独立文件库为各文件上的独立均匀分布。

#theorem[熵割集界][
设用户子集 $U$、允许需求 $d_1,...,d_q$ 及文件子集 $V$ 满足覆盖条件。在均匀独立文件库下，
$ abs(V) <= abs(U) M + sum_(j=1)^q R(d_j). $
于是 $abs(V) <= abs(U) M + q R_("max")$。当用户数为 $K$、文件数为 $N$ 且允许全部需求时，对 $1 <= s <= op("min") (K,N)$ 有
$ s - frac(s M, floor(N/s)) <= R_("max"). $
允许每用户失效概率至多 $epsilon$ 时，以 Fano 修正因子乘 $abs(V)$ 即得相应的 $epsilon$-误差界。
]
#proof[
对每个需求使用 Fano 不等式，再对共享缓存与消息变量用熵的次模性合并 $q$ 个需求；覆盖条件给出文件熵下界，消去对数即得。
]

Maddah-Ali–Niesen 方案以 $t$-子集索引子文件：每个用户缓存所有含其指标的子文件，并对每个 $(t+1)$-子集广播异或包。对每个被需求文件选一名领袖，只广播与领袖集相交的包，其余包由冗余需求消去关系恢复，从而实现零误差解码。

#theorem[Maddah–Ali–Niesen 率][
设用户数为 $K$，不同需求文件数为 $m$，文件数为 $N$，子集大小为 $t$。该方案的精确投递率为
$ R_t(d) = frac(binom(K, t+1) - binom(K-m, t+1), binom(K, t)). $
峰值率在 $m = op("min") (K,N)$ 处取得；当 $K <= N$ 时为 $(K-t)/(t+1)$。连续插值在整数点与上式一致，关于 $m$ 单调不减，在整数参数下关于 $t$ 单调不增，并满足双曲下界 $(K-t)/(t+1) <= R_t(K,K,t)$（$0 <= t <= K$）。
]
#proof[
异或广播使每个非领袖用户从其缓存与一个含它的包恢复所缺子文件；冗余需求消去把交于同一文件的用户替换为对应领袖，从而消去重复广播。逐个 $(t+1)$-子集计数即得组合式。
]

转向有限维量子信息。密度矩阵为正半定且迹一的复矩阵，冯·诺依曼熵为 $S(rho) = -op("Tr") rho log rho$。等谱 Hermite 系综与谱主序受控系综的凸几何给出 Gross–Oliveira–Kohn 变分原理及熵的 Schur 凹性。

正算子值测度是满足 $M_v >= 0$、$sum_v M_v = 1$ 的有限算子族，测得 $v$ 的概率为 $op("Tr") (M_v rho)$，沿函数粗化把结果分布推前。若各 $M_v$ 幂等则为锐测度，此时不同算子正交且对易；一族测度兼容当且仅当其所有算子两两对易，此时乘积联合测量的边缘恢复各分量分布。

#theorem[泡利串对易][
相位无关 Pauli 串由 $I,X,Z,Y$ 组成，并与二元支撑向量 $(x(P),z(P))$ 双射。其辛内积为
$ omega_("sp") (P,Q) = x(P) dot z(Q) + z(P) dot x(Q) in bb(F)_2. $
在量子比特寄存器上，两串对易当且仅当该辛内积为零，否则反对易。
]

#theorem[两比特纯态并发度][
对两比特纯态 $psi$，Wootters 并发度为
$ C(psi) = 2 abs(psi_(0 1) psi_(1 0) - psi_(0 0) psi_(1 1)). $
若 $rho_A$ 为单比特约化密度矩阵，则 $C(psi)^2 = 4 op("Re") op("det") rho_A$；当 $norm(psi)=1$ 时，它等于约化态线性熵的两倍。并发度为零当且仅当 $psi$ 为乘积态，等于一当且仅当约化态为最大混合态；局部酉变换不改变 $C$。
]

正且单位的复线性映射满足 Russo–Dye 收缩 $norm(Phi Y) <= norm(Y)$；Hilbert–Schmidt 伴随保持正性，并把保迹对偶为单位性。正定矩阵的复幂由酉谱分解定义，满足指数加法并具有相应的范数带估计。

#theorem[相对熵不等式][
记 $D(rho,sigma) = op("Re") op("Tr") (rho(log rho - log sigma))$。对二分密度矩阵 $rho_(A B)$ 有 Araki–Lieb 不等式
$ abs(S(rho_A)-S(rho_B)) <= S(rho_(A B)). $
在支撑条件下，量子 Bhattacharyya 界与 Pinsker 不等式为
$ -2 log op("Re") op("Tr") (sqrt(rho) sqrt(sigma)) <= D(rho,sigma), quad frac(1,2) norm(rho-sigma)_1^2 <= D(rho,sigma). $
对正且保迹的线性映射 $Phi$，相对熵与 $p>1$ 的夹逼 Rényi 熵均不增；$-S$ 关于 Schatten-1 范数一强凸。若 $Phi$ 单位，则熵不减；若保持某一 Gibbs 态，则相应自由能不增。
]
#proof[
Araki–Lieb 界由纯化与 Schmidt 对偶得到；Bhattacharyya 与 Pinsker 界分别来自正定性判别和相对熵的严格凸性。数据加工由 Hadamard 三线定理先证正定情形，再以谱逼近延拓到半正定情形；单位或保 Gibbs 态时结合熵与相对熵恒等式得到末两结论。
]

最后进入 qudit 误差群。设 $F$ 为有限域，$p$ 为素数，$J$ 为 qudit 指标集；误差群由相位无关 Pauli 算子与 $p$ 次单位根标量生成。每个元素唯一写成 $c op("Pauli") (a,b)$，投影 $g arrow.r (a,b)$ 是到 $(J -> F) times (J -> F)$ 的满同态，群阶为 $p abs(F)^(2 abs(J))$。迹辛形式
$ omega((a,b),(a',b')) = chevron.l b, a' chevron.r - chevron.l b', a chevron.r $
非退化且交替，故群对易等价于坐标辛正交，中心化子对应辛对偶，并且 $abs(C) abs(C^(perp)) = abs(F)^(2 abs(J))$、双对偶为 $C$。算子支撑为两分量支撑之并；对偏序取支撑下闭包的大小得到辛偏序权重，并由此定义平移不变的最小距离。对二次扩张 $E/F$，取 $gamma in E without F$，则 $(a,b)$ 送为 $a+b gamma$ 把辛坐标等距识别为 $J -> E$，并把 $omega$ 对应到迹交替形式；$E$-线性码的 Hermitian 对偶即迹交替对偶。

#theorem[稳定子码与错误检测][
设 $S$ 为 qudit 误差群的子群，稳定子码 $Q(S)$ 为 $S$ 的公共 $+1$ 特征空间。若 $Q(S)$ 非零，则 $S$ 交换、与群中心交平凡、在辛坐标投影下同构于自正交码，且
$ op("dim")_(bb(C)) Q(S) dot abs(S) = abs(F)^(abs(J)). $
误差 $g$ 被 $Q(S)$ 检测，当且仅当 $g$ 属于中心与 $S$ 生成的子群，或存在 $h in S$ 与 $g$ 反对易；未被检测则当且仅当 $g$ 中心化 $S$ 但不属于该生成子群。若辛对偶码中不属于原码的非零向量权至少为 $d$，则所有权严格小于 $d$ 的误差均可被检测。
]
#proof[
辛投影把算子对易关系化为坐标正交关系；稳定子条件迫使 $S$ 的坐标像自正交，维数公式来自正交补的基数恒等式。Knill–Laflamme 条件再把检测性化为在 $S$ 上恒等或全部反对易的二分判别。
]
