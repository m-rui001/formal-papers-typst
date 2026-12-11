== 双曲投影层级：投影复形、紧测地线与相对双曲群

设 $(X_i)_(i in iota)$ 为一族度量空间。对每对不同指标指定子集 $pi_i(j) subset X_i$，并令 $d_y^pi(x,z)=op("diam")(pi_y(x) union pi_y(z))$。

#definition[投影系统与阈值图][
称 $pi$ 为常数 $theta$ 的投影系统，若 $theta>0$，每个 $pi_i(j)$ 非空、有界且直径不超过 $theta$，对两两不同的 $x,y,z$ 有 $min(d_y^pi(x,z),d_z^pi(x,y)) <= theta$，并且满足三角型投影不等式。令
$ cal(I)_K(x,z)=lr(\{ y in iota | x != z, y != x, y != z, K < d_y^pi(x,z) \}), $
并定义阈值图 $cal(P)_K(iota)$：不同顶点 $x,z$ 相邻当且仅当 $cal(I)_K(x,z)=emptyset$。
]

投影距离满足对角界与尖锐三角不等式。当 $theta <= K$ 时投影区间有限；当 $K >= 3 theta$ 时区间具有分裂性：
$ cal(I)_K(x,z) subset cal(I)_theta(x,w) union lr(\{w\}) union cal(I)_theta(w,z), $
且若 $w in cal(I)_K(x,z)$，则两侧的子区间互不相交。沿阈值图的边粘上长为 $L$ 的区间，得空间拟树 $cal(C)_(K,L)(X,pi)$，每个 $X_i$ 典范地嵌入其中。

#theorem[投影图连通性与拟树距离公式][
设 $pi$ 为常数 $theta$ 的投影系统，$iota$ 非空。若 $K >= 5 theta$，则阈值图 $cal(P)_K(iota)$ 连通；对 $L>0$ 拟树 $cal(C)_(K,L)$ 是测地度量空间，每条粘入的边是长为 $L$ 的测地段，同一 $X_i$ 中距离不超过 $2L$ 的两点在其中距离不变。若投影均为单点且 $5 theta <= K <= L$，则向任一 $X_y$ 的投影是 $1$-Lipschitz 的，且
$ frac(1,4) sum_(y in cal(I)_(K+4 theta)(x,z)) d_y^pi(x,z) <= op("dist")(iota_x(p),iota_z(q)). $
]
#proof[连通性来自 $cal(I)_(3 theta)(x,z)$ 上的典范严格全序；距离下界先在单个空间上作投影，再沿投影区间求和。]

紧环面上的 Dehn 扭转给出单射 $bb(Z) arrow.r.hook "Mod"(bb(A),partial bb(A))$，环面张弧按内部不交构成的图同构于整数直线。

设 $Gamma$ 为连通简单图，顶点集上取最短路度量 $d_Gamma$。称图为 $delta$-Rips 双曲，若每个测地三角形的每边都落在另两边并集的 $delta$-邻域中。紧测地线族为每对顶点选定测地线，使所选三角形一致瘦，且任一边附近只有有限多条被选测地线经过。

#theorem[组合双曲性与紧测地线][
连通简单图的组合 Rips 双曲性与其最短路度量的 Gromov 双曲性定量等价：$delta$-Rips 双曲推出 $(3 delta+1)$-Gromov 双曲，反之 $delta$-Gromov 双曲推出 $floor(4 delta)$-Rips 双曲。带紧测地线族的图是 Rips 双曲的，因而是 Gromov 双曲的。每棵组合树都带紧测地线族，无需局部有限。
]
#proof[瘦性与四点条件的互推给出第一部分；对所选三角形作二进细分并归纳控制各层瘦性常数，即得紧测地线的情形。]

精细图指每条边两端之间长度有界的简单路径只有有限条的图；该性质对取子图与同构封闭，无环图与局部有限图均精细。平面整数格连通且精细，却非 Rips 双曲，故不带紧测地线族。

对群 $G$、生成集 $S$ 与子群族 $(H_k)_(k in kappa)$，锥化 Cayley 图 $hat(Gamma)(G,S,(H_k))$ 的顶点集为 $G union.sq.big_(k in kappa) G/H_k$：$G$ 内按 Cayley 图连边，每个左陪集与其所有元素连边。称 $(G,(H_k))$ 相对双曲，若 $kappa$ 有限且存在有限生成集 $S$ 使 $hat(Gamma)$ 连通、Rips 双曲而精细。有限指数子群总是无畸变的，而二进仿射群 $chevron.l A,T chevron.r subset "GL"_2(bb(Q))$ 中的 $chevron.l A chevron.r$ 不是，因 $T^n A T^(-n)=A^(2^n)$。

#theorem[相对双曲对的结构性质][
设 $(G,(H_k)_(k in kappa))$ 相对双曲。则每个 $H_k$ 有限生成，且在 $G$ 中无畸变；若 $k != m$，或 $k=m$ 且 $g in.not H_k$，则 $H_k inter g H_m g^(-1)$ 有限。对任意有限生成集 $X$，相对 Cayley 图的每个测地三角形在字度量下一致瘦，故该图是 Rips 双曲的。锥顶点的链环上有最近点投影；避开该锥顶点的测地线，其两端投影的外围字距离有只依赖双曲常数的上界。
]
#proof[精细性使绕开锥顶点的短路径只有有限多条，从而外围字长度有统一界；无畸变与有界测地像由此推出，几乎正规性由路径有限性得到。]

连通 Rips 双曲图中，从同一顶点出发趋于同一边界点的组合测地射线彼此一致 $2nu$-伴随，扇形 $Q(x,xi)$ 由 $xi(y)-xi(x)=-d_Gamma(x,y)$ 刻画。设 $K$ 为可数、连通、Rips 双曲且精细的简单图。对顶点 $v$ 与有限集 $F$，令 $M(v,F)$ 为 $Delta K=V(K) union.sq partial K$ 中从 $v$ 出发的每条测地线都避开 $F$ 的点。

#theorem[Bowditch 紧化][
诸 $M(v,F)$ 生成的拓扑使 $Delta K$ 成为紧致、可度量的 Polish 空间，Gromov 边界拓扑嵌入其中；删去有限度顶点所得的图边界仍紧，图同构诱导两者的同胚。
]
#proof[路径有限性给出基本邻域的分离性；可数性给出第二可数性，逐列紧性给出紧致性。]

度量树指测地的 $0$-Gromov 双曲度量空间；实直线、任意分支的星树与组合树的实树化都是度量树。给定深度函数与对称超度量重叠可构造有根实树，嵌入点满足 $op("dist")(x,y)="depth"(x)+"depth"(y)-2 op("overlap")(x,y)$。对 $delta_G$-双曲图，由 $2^(-(x|y)_o/A)$（$A=2 delta_G+1$）生成的链度量与视觉度量相差常数倍，并带一致的多尺度有色覆盖。

#theorem[树乘积嵌入][
带紧测地线族的简单图拟等距嵌入有限棵度量树的乘积。秩是尖锐的：非有界空间无秩 $0$ 的嵌入，整数直线等距嵌入 $bb(R)$，平面整数格不能拟等距嵌入一棵度量树，却可嵌入两棵实直线的乘积。
]
#proof[有色覆盖的每个色类经层状闭包给出一棵超度量树，其乘积即所求嵌入；秩的尖锐性由平面中的正方形与树的四点条件得到。]
