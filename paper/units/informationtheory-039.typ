== 量子纠错码、辛稳定子与循环提升乘积

#definition[酉基与正规误差基][
设 $cal(H)=bb(C)^alpha$ 为有限维复希尔伯特空间。若一族酉算子 $(U_i)_(i in I)$ 含恒等元，共有 $abs(I)=abs(alpha)^2$ 个元素，并在希尔伯特–施密特内积下两两正交，从而构成 $"End"(cal(H))$ 的一组基，则称其为酉基。若进一步存在相位函数 $omega:I times I -> bb(C)$ 及整数 $m>0$，使乘积 $U_i U_j$ 等于相位与某个基元的乘积，且所有相位均为 $m$ 次单位根，则称之为正规误差基。
]

#theorem[外尔–泡利误差基][
设 $q>=1$，$zeta$ 为 $q$ 次本原单位根。在 $bb(C)^q$ 上取标准基 $(e_j)$，令
$ X e_j = e_(j+1), quad Z e_j = zeta^j e_j, quad E_p = X^(p_1) Z^(p_2), $
其中 $p=(p_1,p_2) in (bb(Z)_q)^2$，$bb(Z)_q$ 为模 $q$ 剩余类环。则
$ E_p E_r = zeta^(p_2 r_1 - p_1 r_2) E_r E_p, quad E_p E_r = zeta^(p_2 r_1) E_(p+r). $
因此 $(E_p)$ 构成酉基与 $q$ 级正规误差基，其共轭转置对应指标 $-p$，标量为 $zeta^(p_1 p_2)$。多个格点的张量积仍为正规误差基；当 $q=2$ 时即单量子比特泡利基。
]
#proof[由 $Z X=zeta X Z$ 及 $E_p$ 的定义直接相乘，指数相加即得两条乘积公式；正交性由特征标求和得到，而共轭转置公式来自 $X^*=X^(-1)$、$Z^*=Z^(-1)$。张量积情形逐格点相乘并合并相位。]

#definition[二元辛稳定子码][
设 $iota$ 为有限物理比特集，$n=abs(iota)$。在 $V=bb(F)_2^iota times bb(F)_2^iota$ 上，对 $v=(a,b)$ 与 $v'=(a',b')$ 定义辛内积 $s(v,v')=a dot b'+b dot a'$；$v$ 的泡利权 $w_P(v)$ 是使 $(a_i,b_i)!=(0,0)$ 的格点数。设 $H_X,H_Z$ 为 $r times n$ 二元矩阵，若
$ H_X H_Z^T + H_Z H_X^T = 0, $
则称其为辛校验对。记合并矩阵为 $H$，其行张成稳定子空间 $S$，辛正交补 $N=S^(perp)$ 为正规化子空间。相应稳定子码取 $S$ 中所有泡利算子的公共 $+1$ 特征空间，编码比特数为 $k=n-"rank" H$，最小距离为
$ d = min lr(\{ w_P(v) | v in N without S \}). $
]

#theorem[稳定子码的维数与 CSS 特化][
若上述辛校验矩阵的行线性无关，则稳定子群阶为 $2^r$，码空间维数为 $2^(n-r)$；一个错误属于正规化子当且仅当它与所有校验行辛正交，亦即具有零综合征。若进一步 $H_X H_Z^T=0$，则得 CSS 码，等价地，$H_X$ 的行空间包含于 $"ker" H_Z$，且 $H_Z$ 的行空间包含于 $"ker" H_X$。此时 $X$ 型逻辑空间为 $"ker" H_Z$ 模去 $"row" H_X$，故逻辑比特数为
$ k=n-"rank" H_X-"rank" H_Z, $
而最小距离 $d=min(d_X,d_Z)$，其中
$ d_X = min lr(\{ w(x) | x in "ker" H_Z without "row" H_X \}), $
$w$ 为汉明权，$d_Z$ 定义对称；特别有 $"rank" H_X+"rank" H_Z<=n$。经典码表述则等价于 $C_X^(perp) subset.eq C_Z$。
]
#proof[辛正交条件保证校验算子两两交换，故可同时对角化；行的线性无关性给出稳定子群阶与码空间维数。零综合征恰等价于与所有校验行辛正交，因而刻画正规化子。CSS 情形中 $"ker" H_Z$ 与 $"row" H_X$ 分别给出逻辑候选与稳定子，商空间维数由秩–零化度公式得到；矩阵乘积为零又给出秩和不超过 $n$。]

#definition[循环商环与提升乘积][
设 $L>=1$，$R_L=bb(F)_2[D]/(D^L+1)$，于是 $D^L=1$。令共轭 $sigma$ 将 $D$ 映到 $D^(L-1)$，它是 $R_L$ 的对合。标准循环提升 $Lambda_L:R_L -> M_L(bb(F)_2)$ 把 $D$ 映到循环移位矩阵 $S$，即 $S_(i j)=1$ 当且仅当 $j equiv i+1$（模 $L$）。对 $L!=0$，$Lambda_L$ 为单射且满足 $Lambda_L(sigma(p))=Lambda_L(p)^T$；一般称满足
$ Phi(sigma(p))=Phi(p)^T, quad p in R_L $
的环同态 $Phi:R_L -> M_L(bb(F)_2)$ 为与共轭相容。给定条目在 $R_L$ 中的 $m_1 times n_1$ 矩阵 $B_1$ 与 $m_2 times n_2$ 矩阵 $B_2$，以 $B^dagger$ 记转置后逐项施加 $sigma$，考察分块矩阵
$ B_X = lr([ B_1 times.o I_(n_2) quad I_(m_1) times.o B_2^dagger ]), $
$ B_Z = lr([ I_(n_1) times.o B_2 quad B_1^dagger times.o I_(m_2) ]). $
将各条目经 $Phi$ 替换，并分别按对应的块规模展平，即得二元校验矩阵 $H_X^(Phi),H_Z^(Phi)$。
]

#theorem[提升乘积的 CSS 正交性][
在 $R_L$ 中恒有 $B_X B_Z^dagger=0$。因此，对任意与共轭相容的 $Phi$，展平后的二元校验矩阵满足
$ H_X^(Phi) (H_Z^(Phi))^T = 0, $
从而构成 CSS 校验对并给出 CSS 量子码。取标准循环提升 $Phi=Lambda_L$，所得码有 $(n_1 n_2+m_1 m_2)L$ 个物理比特，逻辑比特数等于该数减去两校验矩阵秩之和。若去掉共轭相容性，正交性可能失效。
]
#proof[把两个分块行相乘，$B_X B_Z^dagger$ 的两个分块均为 $B_1 B_2^dagger$；因底域特征为 $2$，两项相加为零。与共轭相容保证 $Phi$ 把共轭转置变为矩阵转置，故提升后仍保持正交；标准循环提升显然满足这一条件。]

例如在 $L=3$ 时取 $1 times 2$ 底矩阵 $(1+D,1+D^2)$ 与一个 $2 times 1$ 底矩阵，所得 $12$ 比特非对称提升乘积码至少编码一个逻辑比特。
