== 有限维线性动力系统的循环子模与轨道终止

#definition[转移图与循环][
设 $K$ 为域，$V$ 为 $N$ 维 $K$-向量空间，$f in op("End")_K(V)$，考察离散系统 $x(t+1)=f(x(t))$。在 $V$ 上定义转移有向图 $cal(G)_f$：顶点为状态，有向边 $u -> v$ 当且仅当 $f(v)=u$。称 $v$ 位于长度为 $k>0$ 的简单有向回路上，若 $f^k(v)=v$ 且 $v,f(v)$ 直至 $f^(k-1)(v)$ 两两不同；这等价于存在 $k>0$ 使 $f^k(v)=v$。所有这样的状态组成循环集 $cal(C)_f$。对 $A in M_n(K)$，令 $f(v)=A v$，同样得到 $cal(G)_A$ 与 $cal(C)_A$。
]

#theorem[稳定循环子模与 Fitting 分解][
令 $N=op("dim")_K V$。对任意 $f in op("End")_K(V)$，像的降链 $f^k(V)$ 在 $k=N$ 处稳定。记
$ bb(C)_f = f^N(V) $
为稳定循环子模。则 $op("ker") f^N$ 与 $bb(C)_f$ 直和构成 $V$，二者均为 $f$-不变子空间；每条轨道至迟在 $N$ 步进入 $bb(C)_f$，此后不再离开。对 $A in M_n(K)$，循环子模 $bb(C)_A$ 给出同样的分解，轨道至迟在 $n$ 步进入并在所有 $t >= n$ 时停留其中。
]

#proof[
关键是像链稳定后限制映射成为满射。由 $f^N(V)=f^(N+1)(V)$，$f$ 在 $bb(C)_f$ 上满射，有限维性又推出其单射；而 $op("ker") f^N$ 中元素经 $N$ 步归零，且 $f$ 保持两子空间。秩零化度公式结合两子空间交为零给出直和分解；当 $t>=N$ 时 $f^t(V) subset f^N(V)$，遂得进入与停留。
]

#theorem[有限域上的周期刻画][
设 $K$ 为有限域。对 $v in V$，$v in bb(C)_f$ 当且仅当 $v$ 位于 $cal(G)_f$ 的某条简单有向回路上，也当且仅当存在 $k>0$ 使 $f^k(v)=v$。对 $A in M_n(K)$，同样有 $v in bb(C)_A$ 等价于 $v in cal(C)_A$，即等价于存在 $k>0$ 使 $A^k v=v$。
]

#proof[
若 $f^k(v)=v$，则对任意 $m$ 有 $v=f^(m k)(v) in f^(m k)(V)$，取 $m k>=N$ 即得 $v in bb(C)_f$。反向由 $f$ 在 $bb(C)_f$ 上可逆，而有限域上的有限维空间只有有限多个向量，故该限制是有限置换，每个向量的轨道都周期返回。
]

#theorem[Toledo 公式][
设 $d=op("dim")_K bb(C)_f$，记 $chi_f$ 为 $f$ 的特征多项式。则
$ chi_f(lambda) = lambda^(N-d) chi_(f|_(bb(C)_f))(lambda) . $
等价地，若 $chi_f(lambda)=lambda^kappa g(lambda)$ 且 $g(0) != 0$，则 $d=op("deg") g$、$kappa=N-d$。对 $A in M_n(K)$，只需以 $n$ 代替 $N$，便有完全相同的分解与维数公式。
]

#proof[
由 Fitting 分解，特征多项式等于两个不变子空间上限制的特征多项式之积。在 $op("ker") f^N$ 上 $f$ 幂零，故特征多项式为 $lambda^(N-d)$；在 $bb(C)_f$ 上 $f$ 可逆，故该因子的常数项非零。比较 $lambda$ 在零点的阶即得维数公式。
]

#theorem[轨道终止判据][
对任意初值，轨道最终成为常向量，当且仅当极小多项式 $mu_(K,f)$ 满足
$ mu_(K,f)(lambda) divides lambda^N(lambda-1) . $
等价地，$f$ 或为幂零，或存在 $s<N$ 使 $mu_(K,f)(lambda)=lambda^s(lambda-1)$。特别地，所有轨道终止于 $0$ 当且仅当 $f$ 幂零，也等价于 $chi_f(lambda)=lambda^N$。矩阵情形相同：$M$ 幂零、$chi_A(lambda)=lambda^n$、所有轨道终止于 $0$ 三者等价，常值判据则以 $mu_(K,A)$ 代入。
]

#proof[
若所有轨道最终常值，则在 $bb(C)_f$ 上轨道既周期又最终固定，故立刻固定；在其补空间上 $f^N$ 已为零。因此 $f$ 满足 $f^N(f-op("id"))=0$，即极小多项式整除 $lambda^N(lambda-1)$。反之该关系给出同一算子方程，故 $t>=N$ 后 $f^(t+1)(v)=f^t(v)$；按是否含因子 $lambda-1$，便分成幂零与 $lambda^s(lambda-1)$ 两种情形。所有轨道趋于零时，取基向量的终止步数最大值即得幂零性，而幂零性等价于特征多项式为 $lambda^N$。
]

例如，在 $bb(F)_2$ 上，$2 times 2$ 零矩阵的所有轨道终止于 $0$，但其极小多项式为 $lambda$，不存在 $s$ 使极小多项式等于 $lambda^s(lambda-1)$；这说明判据中的幂零分支不可省略。又如在 $bb(F)_3$ 上取
$ C = mat(delim: "(", 1, 1; 1, 2) , $
则 $chi_C(lambda)=lambda^2+1$，常数项非零，故由维数公式 $bb(C)_C$ 满维；并且 $C^2=-I$、$C^4=I$，所有状态都在有限周期轨道上。
