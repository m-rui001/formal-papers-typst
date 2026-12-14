== 圆周动力系统中的向量场、平移数与转移算子

#definition[圆向量场与双曲零点][
设 $bb(S)^1$ 为单位圆周。一个 $C^1$ 圆向量场是 $1$-周期连续可微函数 $f:bb(R)->bb(R)$，赋以范数 $norm(f)_1 = op("sup")_(x in [0,1]) abs(f(x)) + op("sup")_(x in [0,1]) abs(f'(x))$。记其下降到圆周上的函数为 $bar(f)$，导数为 $bar(f')$。点 $p in bb(S)^1$ 称为 $f$ 的双曲零点，若 $bar(f)(p)=0$ 且 $bar(f')(p)!=0$；相应零点集为 $\{p | bar(f)(p)=0\}$。此外，$1$-周期函数在 $bb(R)$ 上属于 $C^k$ 当且仅当它在 $[0,1]$ 上属于 $C^k$ 且各阶单侧导数在两端匹配；$k=1$ 时即得圆向量场的端点拼接判据。
]

#definition[圆周微分同胚提升与 Virasoro 作用][
设 $T>0$。一个 $T$-周期光滑微分同胚提升是 $C^infinity$ 映射 $f:bb(R)->bb(R)$，满足 $f(x+T)=f(x)+T$ 且 $f'(x)>0$；它们在复合下构成群。$T$-周期光滑向量场 $v$ 满足 $v(x+T)=v(x)$，其 Witt 括号为 $[v,w](x)=v(x)w'(x)-v'(x)w(x)$。对势 $L$ 与常数 $c$，定义 Virasoro 余伴随作用 $ f star_c L = (f')^2 L(f) + c S(f) $，其中 $S(f)$ 为 Schwarz 导数；无穷小算子为 $ delta_c(v)L = 2 v' L + v L' + c v''' $。
]
上述作用满足余循环律，且无穷小算子满足与 Witt 括号相容的交换子恒等式；当 $c=0$ 时，它直接给出二次微分上的李代数表示。

#theorem[平移数作为齐性拟同态][
设 $G$ 为保向圆周同胚的双射、单调、一次提升所成之群。第 $n$ 次迭代记为 $f^n$，并定义波加莱平移数 $tau(f)=lim_(n->infinity) f^n(x)/n$；此极限与 $x in bb(R)$ 无关。则 $tau$ 是 $G$ 上的齐性拟同态，且其精确缺陷为 $1$：$abs(tau(f g)-tau(f)-tau(g))<=1$。又 $tau(f) in bb(Z)$ 当且仅当存在 $x$ 使 $f(x)=x+tau(f)$。整数平移给出中心嵌入 $bb(Z)->G$，与下降到保向圆周同胚的映射一起构成正合列 $0 -> bb(Z) -> G -> "Homeo"^+(bb(S)^1) -> 1$。
]

#theorem[三距离定理][
设 $alpha$ 为无理数，$P_n$ 为 $j alpha$ 的小数部分（$0<=j<=n$）所成的集合，将其点按圆周顺序排列所得的间隙长度称为轨道间隙。记 $D_k(alpha)$ 为第 $k$ 个连分数收敛分母 $q_k(alpha)$ 所对应的逼近误差。则 $P_n$ 的轨道间隙至多取三种长度；在一个 Ostrowski 表示 $(k,mu,r)$ 下，这三种长度可显式写成 $D_k(alpha)$、$D_(k-1)(alpha)-mu D_k(alpha)$ 及由表示确定的一种，其前两种的出现次数分别为 $n+1-q_k(alpha)$ 和 $r+1$。例如 $alpha=sqrt(2)$、$n=1$ 时，间隙恰为 $sqrt(2)-1$ 与 $2-sqrt(2)$，各出现一次。证明的核心是一般有限圆划分的后继置换原则：按同一置换推进且步长总和为 $1$ 的点族，其排序共轭把该置换化为循环后继，从而识别相邻间隙。
]

#theorem[扭曲转移算子的谱分解][
设 $f$ 为次数 $K>=2$ 的 $C^2$ 扩张圆周映射，$eta$ 为 $C^1$ 实观测函数，$L_f$ 为相应的 Ruelle 转移算子。对 $t in bb(R)$ 定义复函数空间上的扭曲算子 $hat(cal(L))_(t,eta)(phi)=K^(-1) L_f(e^(i t eta) phi)$。则存在 $delta(f,eta)>0$，使当 $abs(t)<=delta(f,eta)$ 时，存在简单主特征值 $kappa(t)$、特征函数 $v_t$、满足 $ell_t(v_t)!=0$ 的对偶特征泛函 $ell_t$，以及秩一投影 $hat(Pi)_t(phi)=frac(ell_t(phi),ell_t(v_t)) v_t$。余项 $hat(Q)_t=hat(cal(L))_(t,eta)-kappa(t)hat(Pi)_t$ 满足 $hat(cal(L))_(t,eta)^n phi = kappa(t)^n hat(Pi)_t phi + hat(Q)_t^n phi$，且存在 $xi in (0,1)$ 与常数 $C_t$ 使 $norm(hat(Q)_t^n phi)_1 <= C_t xi^n norm(phi)_1$。当 $integral eta dif mu_f = 0$ 时，$kappa(t)$ 有 Green–Kubo 二次渐近展开；特别地，对倍增映射与观测 $sin(2 pi x)$，$kappa(t)=1 - t^2/4 + O(t^3)$。
]

#proof[先利用 $t=0$ 时的未扰动谱分解，再以小扰动半径控制投影、对偶泛函与余项算子；扩张性与显式衰减步长给出余项幂的一致几何衰减，积分条件消去一次项并留下 Green–Kubo 二次项。]
