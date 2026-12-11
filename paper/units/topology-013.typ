== 紧开拓扑与紧化

设 $X$、$Y$ 为拓扑空间。$C(X,Y)$ 上的紧开拓扑以 $lr(\{ f | f(K) subset.eq W \})$ 为子基，其中 $K$ 取遍 $X$ 的紧子集，$W$ 取遍 $Y$ 的开集。它细于逐点收敛拓扑；当 $X$ 的每个紧子集都是有限集时两者相同。

#theorem[Jackson 子基定理][设 $X$ 局部紧或正则，$cal(S)$ 生成 $Y$ 的拓扑。则 $lr(\{ f | f(K) subset.eq S \})$（$K$ 紧，$S in cal(S)$）生成 $C(X,Y)$ 上的紧开拓扑。]

#proof[取由紧集组成的族，使它在每点附近都与给定的紧集相交，再对子基开覆盖取有限子族，即得所需的基本开集。]

此时坐标投影给出同胚 $C(X, product_(i in I) Y_i) tilde.eq product_(i in I) C(X,Y_i)$。连续映射 $phi : X -> Y$ 称为紧覆盖的，若 $Y$ 的每个紧子集都是 $X$ 的某个紧子集的像。紧覆盖映射必为满射并对复合封闭；满射的 Bourbaki 恰当映射，以及弱局部紧空间到 Hausdorff 空间的连续开满射，都是紧覆盖的。

#theorem[紧覆盖映射的刻画][设 $Y$ 为 Tychonoff 空间。连续映射 $phi : X -> Y$ 紧覆盖，当且仅当预复合 $C(Y, bb(R)) -> C(X, bb(R))$ 诱导拓扑。此时对每个拓扑空间 $Z$，$C(Y,Z) -> C(X,Z)$ 都是拓扑嵌入；若 $phi$ 还是商映射而 $Z$ 为 Hausdorff 空间，则它是闭嵌入。]

#proof[紧覆盖性使紧集上的取值由定义域上的紧集控制，从而把子基开集拉回；反向则用实值函数分离闭集与点。]

拓扑 $tau$ 称为分裂的，若对任意空间 $T$，由求值映射 $T times X -> Y$ 连续可推出 $T -> (C(X,Y), tau)$ 连续；称为汇合的，若求值映射 $(C(X,Y), tau) times X -> Y$ 连续。任何 汇合 拓扑都细于任何 分裂 拓扑，故兼具二者的拓扑至多一个。局部紧对上紧开拓扑正是最细的 分裂 拓扑。称 $X$ 为 核紧 的，若其开集格在包含序下是连续预序；在正则空间中这等价于局部紧。Isbell 拓扑以 $lr(\{ f | f^(-1)(W) in H \})$ 为子基，其中 $H$ 取遍开集格中的 Scott 开集；它总是分裂的，并细于紧开拓扑。

#theorem[Day–Kelly–Isbell 定理][空间 $X$ 是核紧的，当且仅当对每个 $Y$，Isbell 拓扑在 $C(X,Y)$ 上是汇合的；此时它是 $C(X,Y)$ 上唯一的分裂且汇合的拓扑，并且 $X times -$ 保持商映射。]

#proof[Scott 开性保证 Isbell 拓扑是分裂的，而核紧性使逐点连续与联合连续等价。]

#theorem[逆 Ascoli 定理][设 $S subset.eq C(X,Y)$ 在紧收敛一致结构下全有界。则 $S$ 在 $X$ 的每个紧子集上等度连续；若 $X$ 弱局部紧，则 $S$ 在 $X$ 上等度连续。特别地，紧开拓扑下的紧子集与相对紧子集都等度连续。]

对紧子集 $K$，$p_K (f) = sup_(x in K) norm(f(x))$ 是 $C(X,E)$ 上的半范数，且这些半范数生成紧开拓扑；$X$ 半紧时取可数的紧穷竭列即得 Fréchet 空间。在 Tychonoff 空间 $X$ 上，$C(X,E)$ 可赋范当且仅当 $X$ 紧。若 $G$ 为拓扑群，则 $C(B,G)$ 的逐点运算在 $B$ 正则或 $G$ 交换时给出拓扑群结构，取值映射是开映射，路径分支分裂为 $pi_0(G)$ 与基于映射空间的路径分支之积。

#definition[Hausdorff 紧化][设 $iota : X -> Y$ 连续。若 $Y$ 紧且为 Hausdorff 空间，而 $iota$ 是稠密嵌入，则称 $(Y, iota)$ 为 $X$ 的 Hausdorff 紧化；$Y without iota(X)$ 称为它的余集。]

$X$ 有 Hausdorff 紧化当且仅当 $X$ 是 Tychonoff 空间，此时 $abs(Y) <= 2^(2^(abs(X)))$。紧化之间的态射唯一，且必为恰当的商映射。$X$ 局部紧当且仅当 $iota(X)$ 在 $Y$ 中开，也当且仅当余集闭。按支配关系取等价类，Hausdorff 紧化构成偏序 $cal(K)(X)$。Stone–Čech 紧化 $beta X$ 是其最大元：每个连续映射 $X -> [0,1]$ 都沿紧化连续延拓，等价于该紧化同胚于 $beta X$。对非紧的弱局部紧 Hausdorff 空间，Alexandroff 一点紧化 $X^+$ 是最小元。$cal(K)(X)$ 的非空子集总有上确界（对角嵌入后取闭包），有下界的子集总有下确界，故局部紧 Hausdorff 空间上 $cal(K)(X)$ 是完备格。实直线上有严格链 $[bb(R)^+] < [hat(bb(R))] < [beta bb(R)]$。

本节还构造了几种具体的紧化。Wallman 紧化 $w X$ 由闭集格上的极大真滤子组成，对任意 $X$ 它拟紧且为 $T_1$ 空间，而 $w X$ 为 Hausdorff 空间当且仅当 $X$ 正规；正规 $T_1$ 空间上它与 $beta X$ 同胚。Banaschewski 紧化是 $X$ 经闭开集的特征映射进入 Cantor 立方体后取闭包所得，对零维 $T_0$ 空间是 Hausdorff 紧化，并具有到紧 Hausdorff 零维空间的泛延拓性质。Freudenthal 端紧化把 $X$ 与其端空间并起来，其基本邻域由紧集 $K$ 与 $X without K$ 中相对闭开的分支给出；实直线的端紧化同胚于扩充实直线。Samuel 紧化由预紧副本一致结构的完备化得到；在拓扑群上取左、右平移皆一致连续的极大等变一致结构，即得 Roelcke 紧化，它在双等变紧化中最大。

#theorem[Parovichenko 定理][每个权不超过 $aleph_1$ 的非空紧 Hausdorff 空间都是 $beta bb(N) without bb(N)$ 的连续像，因而同胚于 $bb(N)$ 的某个 Hausdorff 紧化的余集。]

Gleason 覆盖 $hat(X)$ 是正则开集格的 Stone 谱，它以不可约连续满射 $pi_X$ 映到 $X$，而 $X$ 极端不连通时 $pi_X$ 是同胚。在紧 Hausdorff 的 Baire 空间上，有界 Borel 函数模稀疏集构成的 Banach 格等距同构于 $C(hat(X), bb(R))$。Hewitt 实紧化 $upsilon X$ 是 $beta X$ 中包含 $X$ 的所有余零集的交，Dieudonné 完备化 $gamma X$ 是最细一致结构的完备化在 $beta X$ 中的像，二者之间还夹着 $mu$-完备化，故 $X subset.eq mu X subset.eq gamma X subset.eq upsilon X subset.eq beta X$。Tychonoff 空间是 Čech 完备的，当且仅当它在每个 Hausdorff 紧化中的像都是 $"G"_delta$ 集；局部紧 Hausdorff 空间与完全可度量空间都是 Čech 完备的，而有理数空间不是。非紧的可分可度量空间在其 Stone–Čech 余集中都有 远点。
