== 格点变换、离散均值不等式与 $L_p$ 凸几何

#definition[半开单纯锥][设 $v_1, dots, v_k in bb(Z)^d$ 线性无关，$a in bb(R)^d$，并给定 $epsilon_j in \{0,1\}$。集合
$ C = lr(\{ a + sum_(j=1)^k lambda_j v_j | forall j, epsilon_j = 1 => lambda_j > 0 and epsilon_j = 0 => lambda_j >= 0 \}) $
称为以 $a$ 为顶点、$v_j$ 为射线生成元的半开单纯锥。将 $lambda_j$ 分别限制在 $(0,1]$ 或 $[0,1)$ 中，所得集合称为基本平行体 $Pi(C)$。记 $C_Z=C inter bb(Z)^d$，$Pi(C)_Z=Pi(C) inter bb(Z)^d$。当 $k=d$ 且生成矩阵行列式绝对值为 $1$ 时，称 $C$ 为单模锥。]

#theorem[基本镶嵌与有理生成函数][设 $C$ 为半开单纯锥。映射 $p + sum_j n_j v_j$ 给出双射
$ C_Z ≃ Pi(C)_Z times bb(N)^k, $
且 $Pi(C)_Z$ 有限；对任意 $P subset Pi(C)_Z$，由 $P$ 平移所得的格点集也与之同理双射。由此，若 $Phi(S)=sum_(m in S) w(m) z^(deg(m))$ 是带分次 $deg:bb(Z)^d -> bb(N)^r$ 和权 $w$ 的整数点级数，且各射线步长次数 $e_j=deg(v_j)$ 非零，则乘以 $product_j (1-w_j z^(e_j))$ 后，$Phi(C_Z)$ 化为 $Pi(C)_Z$ 上的有限和；限制于子集 $P$ 时右端取 $P$。若各 $v_j$ 的第 $i$ 坐标为偶数，则只保留第 $i$ 坐标为偶数的格点作同样筛选。]

#proof[由线性无关性，$C$ 中每点有唯一实坐标 $lambda_j$。按开闭条件选取整数部分 $n_j in bb(N)$ 与小数部分，使剩余部分落在基本平行体中，即得镶嵌双射。基本平行体有界，故其中格点有限；沿各射线平移求和得到几何级数，约去分母便得有理恒等式。]

在 $bb(R)^n$ 中记 $G_n(A)=abs(A inter bb(Z)^n)$，并称 $C_n=(-1,1)^n$ 为开对称单位立方体。若 $f$ 定义在 $K subset bb(R)^n$ 上，以 $tilde(f)$ 表示其向 $K$ 外取零的延拓，定义菱形包络
$ f^diamond(x) = op("sup")_(u in C_n) tilde(f)(x+u). $
其非零区域包含于 $K+C_n$。

#theorem[离散 Brunn–Minkowski 与 Berwald 不等式][设 $n >= 1$，$K,L subset bb(R)^n$ 非空有界，$0 < lambda < 1$。则
$ (1-lambda) G_n(K)^(1/n) + lambda G_n(L)^(1/n) <= G_n((1-lambda)K+lambda L+C_n)^(1/n). $
同一不等式对端点和有限族凸组合成立。进一步，若 $K$ 为含原点的凸有界集，$f$ 为 $K$ 上非负凹函数，则 $f$ 的离散矩受菱形包络的格点矩控制，此即离散 Berwald 不等式。]

#proof[将 $K$ 与 $L$ 的格点各自分解为整数部分和 $C_n$ 中的小数部分，把两份小数部分的加权组合与 $C_n$ 中的平移配对，得到右侧格点集的注入；有限族情形迭代应用即可。Berwald 不等式对凹函数的超水平集应用前式，并用菱形包络把连续切片上界换成相邻格点的上确界。]

转向实内积空间 $E$ 中的凸体。内支撑函数为 $h_K(u)=op("sup")_(x in K) chevron.l x, u chevron.r$。对 $1 <= p <= infinity$，令 $h_p(u)=op("max")(h_K(u),h_L(u))$（$p=infinity$）或 $(h_K(u)^p+h_L(u)^p)^(1/p)$（有限 $p$），并定义
$ K +_p L = \{ x in E | forall u in E, chevron.l x, u chevron.r <= h_p(u) \}. $
当 $p=1$ 时这就是通常的 Minkowski 和，$p=infinity$ 时为凸包；$1<p<infinity$ 时可用共轭指数作切片刻画。对含原点于内部的凸体 $K$，其 $L_p$ 投影体 $Pi_p K$ 由边界法向积分所定义的支撑函数确定，相应的 $L_p$ 表面积测度满足 $S_p(K,u)=h_K(u)^(1-p) S_1(K,u)$。

#theorem[$L_p$ 投影体与表面积测度][设 $K,L$ 为含原点的凸体，$1<=p<=infinity$。则 $K+_p L$ 的支撑函数为 $h_p$，且 $L_p$ 投影体满足 $h_{Pi_p K}(u)$ 等于边界法向的 $L_p$ 积分；$p=1$ 时该值化为超平面投影面积。体积变分给出上述 $S_p$ 与 $S_1$ 的关系及
$ frac(1, op("dim") E) integral_(S_E) h_K(u)^p dif S_p(K,u) = op("vol")(K). $
对多面体，投影支撑函数是各面贡献之和；特别在 $B_infinity^n=[-1,1]^n$ 上有 $h_{Pi_p B_infinity^n}^p(a)=2^(n-1) sum_(i=1)^n abs(a_i)^p$，而 $B_1^n$ 与中心正则单形则给出相应的对称和公式。]

#proof[切片刻画由共轭指数的极值性质得到，$p=1$ 与 $p=infinity$ 为极限情形。对边界法向求和得 $S_p$ 的 Radon–Nikodym 密度，代入支撑函数即得体积恒等式；多面体情形只需将边界积分分解为各面之和。]

对正定矩阵 $A$ 及中心 $c$，令 $norm_A(z)^2=z^T A z$，并定义闭 Mahalanobis 球 $B_A(c,r)=\{x | norm_A(x-c)<=r\}$。

#theorem[Mahalanobis 椭球][设 $A$ 正定，$r>=0$。则 $B_A(c,r)$ 为闭凸集；$r>0$ 时它是仿射椭球，且
$ op("vol") B_A(c,r) = frac(r^m, sqrt(op("det") A)) op("vol") B_2^m. $
若 $A=H H^T$，则 $norm_A(z)=norm(H^T z)_2$，且 $\{ (r,x) | r>=0, x in B_A(c,r) \}$ 为凸锥。]

#proof[由分解 $A=H H^T$ 作线性白化，$B_A(c,r)$ 变为以 $c$ 为中心、半径 $r$ 的欧氏球；线性变换的体积缩放因子为 $abs(op("det") H)^(-1)=sqrt(op("det") A)^(-1)$。凸性由 Mahalanobis 范数的三角不等式得到，截锥的凸性则由该范数的正齐次性直接推出。]

最后，在波兰概率空间上可定义测度网络：强同构由保测双射给出，弱同构由共同概率空间上的保测映射给出，Monge $p$-距离则是所有保测映射所诱导图测度的 $L^p$ 距离之下确界。
