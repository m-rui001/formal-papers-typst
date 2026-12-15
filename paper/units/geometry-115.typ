== $C$-伪锥与平面凸位置

设 $E$ 为有限维实内积空间，$C subset E$ 为显著闭凸真锥，即 $C inter (-C)=\{0\}$ 且 $op("int") C != emptyset$。记极锥
$ C^* = lr(\{ x in E | chevron.l x, y chevron.r <= 0, forall y in C \}) $，
并对集合 $K$ 记余极
$ K^o = lr(\{ x in E | chevron.l x, y chevron.r <= -1, forall y in K \}) $。
若非空闭凸集 $K$ 不含原点且对每个 $r >= 1$ 有 $r K subset K$，称 $K$ 为伪锥；若其退锥恰为 $C$，则称 $K$ 为 $C$-伪锥。于是 $C$-伪锥含于 $C$，且对 $y in K$、$c in C$ 有 $y+c in K$。记 $b(K)=inf_(y in K) norm(y)$，并记支撑函数 $h_K(x)=sup_(y in K) chevron.l x, y chevron.r$。令 $S$ 为单位球面，$Omega_C=op("int") C inter S$，$Omega^*=op("int") C^* inter S$。

固定 $v$ 使 $-v in op("int") C^*$，记高度切片 $C(t)=\{y in C | chevron.l y, v chevron.r=t\}$。称 $K_j$ 沿 $v$ 收敛到 $K$，若存在 $t_0>0$，使各 $K_j$ 与 $K$ 在 $C(t_0)$ 上非空，且对所有 $t>=t_0$，紧帽 $K_j inter C(t)$ 按 Hausdorff 距离收敛到 $K inter C(t)$。

#theorem[对偶与收敛][
$(C^*)^*=C$。对 $C$-伪锥 $K$，$K^o$ 是 $C^*$-伪锥且 $(K^o)^o=K$，并有 $b(r K)=r b(K)$；上述收敛与 $v$ 无关，且极限唯一。若 $0<b_0<=b(K_j)<=B_0$，则 $K_j$ 有收敛子列，其极限仍为 $C$-伪锥，且余极序列按对偶意义收敛。此外，支撑函数等于径向函数在 $Omega_C$ 上的上确界，反向对偶由相应商的下确界给出。
]
#proof[双极关系由分离定理给出。方向无关性来自锥帽随高度的单调包含与 Hausdorff 距离的单调性；极限唯一性由紧帽上的 Hausdorff 极限唯一性得到。Blaschke 选择拼接各紧帽的收敛，距离上下界保证极限不退化且不逃向无穷远；倒数关系给出对偶收敛。]

记内边界 $partial_i K=partial K inter op("int") C$，奇异边界 $sigma_K$ 为外法向不唯一的边界点集。令径向函数 $rho_K(v)=inf \{r>0 | r v in K\}$，径向映射 $r_K(v)=rho_K(v) v$，而径向 Gauss 映射 $alpha_K(v)$ 在径向像点选取唯一外法向。对偶奇异集 $omega_K$ 由逆球面像含多于一点的方向组成。

#theorem[奇点与 Wulff 形][
设 $n=op("dim") E$。对 $C$-伪锥 $K$，$sigma_K$ 的 $(n-1)$ 维 Hausdorff 测度为零；$omega_K$ 的球面测度与 $(n-1)$ 维 Hausdorff 测度均为零，且当 $n>=2$ 时其 Hausdorff 维数不超过 $n-2$。球面像、逆球面像与径向 Gauss 映射在各自奇点集外连续。若 $omega subset Omega^*$ 非空紧，$h: omega -> (0, infinity)$ 连续，则锥 Wulff 形
$ W_h=C inter inter.big_(u in omega) \{ y in E | chevron.l y, u chevron.r <= -h(u) \} $
是 $C$-伪锥，并对一切非零 $v in C$ 满足
$ inf \{ r | r v in W_h \}=lr((inf_(u in omega) frac(-(chevron.l v, u chevron.r), h(u)))^(-1)) $。
对可测 $F: E -> [0, infinity]$，有径向积分变换
$ integral_(partial_i K) F(y) dif cal(H)^(n-1) = integral_(Omega_C) F(r_K(v)) thin frac(rho_K(v)^(n-1), -(chevron.l v, alpha_K(v) chevron.r)) dif sigma(v) $。
]
#proof[凸函数几乎处处可微，故 $sigma_K$ 落在不可微轨迹上而零测；Anderson–Klee 维数估计给出 $n-2$ 界。对偶奇异集由球面像的临界方向与紧帽逼近处理。Wulff 形的径向公式由半空间不等式改写为比值下确界；积分公式以径向映射参数化内边界，面积伸缩因子即公式中的商，奇点集零测使变量替换成立。]

最后转向平面凸位置。有限点集 $P subset bb(R)^2$ 在凸位置，若其每点都是 $op("conv") P$ 的极点；称 $P$ 为 $x$-互异一般位置，若无三点共线且第一坐标互异。对第一坐标递增的 $p,q$，记 $op("slope")(p,q)=(q_1-p_1)/(q_0-p_0)$。位于全局严格凹函数图像上的子集称为平面帽，严格凸者称为平面杯；帽等价于任意第一坐标递增三点满足 $op("slope")(q,r)<op("slope")(p,q)$，杯的不等号反向，且只需检查连续三点。每个帽都在凸位置；$x$-互异凸位置点集恰为共享左右端点的一帽与一杯之并。

#theorem[杯帽定理与极值数][
对 $a,b>=2$，若 $x$-互异一般位置点集 $P$ 满足 $abs(P)>binom(a+b-4,a-2)$，则 $P$ 含 $a$-帽或 $b$-杯，且该二项式数可达到。记 $N(n)$ 为不含凸 $n$ 边形的最大点数，$N(n,a,b)$ 为同时不含 $a$-帽与 $b$-杯的最大点数；则 $N(n,n)=N(n)$，$N(3)=2$，$N(4)=4$。两个猜想分别断言 $N(n)=2^(n-2)$，以及在 $2 <= a <= n$、$2 <= b <= n$、$n <= a+b-2$ 时
$ N(n,a,b)=sum_(i=n-b)^(a-2) binom(n-2,i) $；
二者等价。
]
#proof[杯帽定理对点数归纳：比较最大与次大第一坐标点处的斜率，若既不能延长为所需帽也不能延长为所需杯，则按两类划分并得二项式递推。构造性下界给出尖锐配置；对角特化 $N(n,n)=N(n)$ 将一般凸位置问题嵌入杯帽语言，故两个猜想互相推出。]
