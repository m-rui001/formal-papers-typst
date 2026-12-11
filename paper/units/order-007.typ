== 滤子、理想与超滤子的精细结构

#definition[滤子与理想的对偶][
设 $cal(F)$ 为 $alpha$ 上的滤子。若它为真滤子并细化余有限滤子，则称自由；$X$ 称为 $cal(F)$-正的，若 $X^c in.not cal(F)$。令
$ cal(I)_cal(F)=lr(\{A subset alpha | A^c in cal(F)\}) $。
对应 $cal(F) arrow.r cal(I)_cal(F)$ 给出滤子与 $cal(P)(alpha)$ 上理想对偶之间的保序同构，并把超滤子送到极大理想。
]

在闭球紧致的度量空间上，有界函数沿每个超滤子收敛到唯一极限：闭球紧致性给出聚点，Hausdorff 性给出唯一性。对正则拓扑空间，若 $f:I times J->X$ 沿 $cal(F) times cal(G)$ 收敛到 $L$，且对 $cal(G)$-最终所有 $j$ 有
$ op("lim")_(i -> cal(F)) f(i,j)=g(j) $，
则把乘积滤子的邻域条件限制到最终成立的截面并用正则性分离闭包，即得 $g$ 沿 $cal(G)$ 收敛到 $L$；交换坐标亦然。

#theorem[Hausdorff 独立族与 Isbell 滤子][
对互不相交的有限指标集 $K^+,K^-$，若布尔原子
$ inter.big_(i in K^+) E_i inter inter.big_(j in K^-) E_j^c $
非空，则称族 $E$ 弱独立；若该原子无限，则称强独立。每个无限集合 $alpha$ 上存在由 $cal(P)(alpha)$ 指标化的强独立族。由各 $E_i$ 及无限多个 $E_i$ 之交的补集生成的 Isbell 滤子，在弱独立时为真滤子；强独立时，它与余有限滤子的交仍为真，并可扩张为自由超滤子。
]
#proof[
把 $alpha$ 编码为可数多个有限布尔模式的无穷拷贝，按模式定义集合即可得到强独立性。Isbell 滤子的有限基刻画给出非空性，再由超滤子引理取得细化余有限滤子的扩张。
]

称映射 $pi$ 模 $cal(F)$ 单射，若它在 $cal(F)$ 的某个成员上单射；若该成员与每个纤维的交均有限，则称几乎单射。对超滤子定义 $U <=_("RK") V$，若存在 $f:beta->alpha$ 使 $U=f_*V$。若 $U <=_("RK") V$ 且 $V <=_("RK") U$，则由 Katětov 对函数图的三染色，存在在 $V$ 的某个成员上单射的映射实现二者的 Rudin–Keisler 等价；在 $bb(N)$ 上，这又等价于存在置换 $e$ 使 $U=e_*V$。对 $I,J$ 上的超滤子 $U,W$，Fubini 乘积 $U dot W$ 满足
$ A times B in U dot W arrow.l.r.double (A in U and B in W) $，
两个坐标投影分别恢复 $U,W$；若 $U$ 自由，则 $W <_("RK") U dot W$，因为第二投影在乘积的每个成员上都有无限纤维，故模 $U dot W$ 不单射。

滤子成员按反向包含组成的偏序是 Dedekind 完备的，Tukey 支配可由单调共终映射刻画；与有限子集偏序 Tukey 等价的滤子称为 Tukey 顶端，支配所有超滤子的超滤子称为顶端超滤子。$bb(N)$ 上的 $p$ 点要求每个映射模超滤子有界或几乎单射；自由超滤子称为 $kappa$-OK，若每列成员均可由 $kappa$ 个成员作模有限的有限交细化；弱 $p$ 点要求某个成员避开任意给定的可数多个其他自由超滤子。

#theorem[Tukey 顶端与 Kunen–Milovich 构造][
每个无限集合上分别存在反向包含意义下和模有限反向包含意义下的自由 Tukey 顶端超滤子。在 $bb(N)$ 上存在同时为 $frak(c)$-OK、弱 $p$ 点而非 $p$ 点，并对两种序均为 Tukey 顶端的超滤子。每个自由超滤子都是 $aleph_0$-OK；每个 $p$ 点都是任意 $kappa$-OK，而 $kappa >= aleph_1$ 时，$kappa$-OK 超滤子必为弱 $p$ 点。
]
#proof[
Hausdorff 独立族给出 Isbell 滤子，其自由超滤子扩张由 Isbell 判据成为顶端；Fubini 提升给出模有限顶端。Kunen 构造出非 $p$ 点的 $frak(c)$-OK 超滤子，Milovich 的 Tukey 支配定理再给出两种顶端性。
]

真理想若包含所有有限集则称自由；它若包含每个无限集的一个无限子集则称高，若可数子族有模有限公共扩张则称 $P$-理想，若有可数共终基则称可数生成。

#example[自然数上的经典理想][
有限集理想自由、非高、是 $P$-理想且可数生成。调和可和理想
$ cal(I)_(1/n)=lr(\{A subset bb(N) | sum_(n in A) 1/(n+1)<infinity\}) $
自由、高、是 $P$-理想而非可数生成。在由 Cantor 空间测度为 $1/2$ 的开闭集组成的可数载体上，由点值集生成的 Solecki 理想自由、高、不是 $P$-理想，也不可数生成。
]
