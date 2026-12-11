== 连分数的连乘式、逼近与分形维数

设 $R$ 为交换半环。

#definition[欧拉连乘式与转移矩阵][
对有限表 $l$ 定义欧拉连乘式 $K(l)$：空表取 $1$，单元素表取该元素；若前两项为 $a,b$，余表为 $l$，则
$ K(a,b,l)=a K(b,l)+K(l). $
若 $l$ 的各项依次为 $b_1$ 至 $b_m$，令
$ S(b)=mat(delim: "(", b, 1; 1, 0), quad M(l)=product_(i=1)^m S(b_i), $
其中矩阵乘积按表中次序排列。
]

#theorem[连乘式定律][
以 $l_1l_2$ 表示表的拼接，则
$ M(l_1l_2)=M(l_1)M(l_2), quad K(l^"rev")=K(l), quad op("det")M(l)=(-1)^m. $
Muir 分解、右端递推及 Euler–Cassini 恒等式均由这些矩阵关系推出；交换环上相邻连乘式 Bézout 互素。非负项满足
$ product_(i=1)^m b_i<=K(l)<=product_(i=1)^m(b_i+1). $
若各项至少为 $1$，则拼接满足
$ K(u)K(v)<=K(u v)<=2K(u)K(v), $
而在有序域中，插入单项 $a$ 有
$ frac(a+1,2)<=frac(K(u,a,v),K(u,v))<=a+1. $
全为 $1$ 的连乘式给出 Fibonacci 数。
]

将偶、奇阶 Hankel 行列式交错排成 $(H_n)$，并令
$ e_0=H_0, quad e_1=frac(H_1,H_0), quad e_2=frac(H_2,H_1H_0), quad e_(n+3)=frac(H_(n+3)H_n,H_(n+2)H_(n+1)). $
相应的形式 Stieltjes 连分数以 $-e_n X$ 为部分分子、以 $1$ 为部分分母，其多项式连乘式满足
$ A_(k+1)B_k-A_k B_(k+1)=lr((product_(j=0)^k e_j))X^k. $
若所有 $H_n$ 非零，该连分数恢复原形式幂级数；若所有 $e_n$ 非零，则表示唯一。

固定严格递增的正数字及其重数，Ramharter 字在所有排列中使连乘式最大，等号仅在反序意义下成立。将有限字按反序等同后，连乘式下降到反序商；交换重排类上的连乘式重数可由鸽巢原则估计。Ramharter–Zamboni 猜想断言，对至少两个正数字组成的任意严格递增字母表及每个重数 $mu>=2$，存在无穷多个字恰好达到该重数。

等价规范变换逐层缩放部分分子与部分分母，非零缩放保持递归及直接渐近分数，并可把活动部分分子全部化为 $1$。块转移矩阵的 Plücker 恒等式给出 Seidel 收缩；同一矩阵演算还给出零部分商的消去、末项分裂以及 van der Poorten–Shallit 折叠恒等式。

#definition[正则连分数与基本柱集][
设首项 $a_0 in bb(Z)$，其余各项为正整数。定义
$ p_(-1)=1, quad p_0=a_0, quad q_(-1)=0, quad q_0=1, $
$ p_n=a_n p_(n-1)+p_(n-2), quad q_n=a_n q_(n-1)+q_(n-2), quad C_n=frac(p_n,q_n). $
无限连分数的值定义为 $C_n$ 的极限。对 $0<x<1$，高斯映射
$ T(x)=frac(1,x)-floor(frac(1,x)) $
逐次给出数字 $a_n(x)$；有理数的数字序列终止后补零。令
$ F_n(t)=frac(p_n+t p_(n-1),q_n+t q_(n-1)), quad I_n(a)=F_n(lr(\{t in bb(R) | 0<=t<1\})). $
称 $I_n(a)$ 为 $n$ 阶半开基本柱集；将参数范围改为闭区间或开区间即得到相应的闭、开柱集。
]

对 $v$ 及整数对 $(p,q)$，第一类最佳有理逼近要求 $q>0$、$p,q$ 互素，并在分母不超过 $q$ 的有理数中使 $abs(v-p/q)$ 严格最小；第二类最佳逼近要求在所有不同的整数对 $(p',q')$、$0<q'<=q$ 中使线性误差 $abs(q v-p)$ 严格最小。

#theorem[求值与最佳逼近][
相邻渐近式满足
$ p_(n-1)q_n-p_n q_(n-1)=(-1)^n, quad abs(C_n-C_(n+1))=frac(1,q_n q_(n+1)). $
对非终止的正整数正则连分数，偶数阶渐近分数严格递增，奇数阶渐近分数严格递减；若其值为 $x$，则
$ C_(2k)<x<C_(2k+1), quad abs(x-C_n)<frac(1,q_n q_(n+1)). $
分母比 $q_n/q_(n-1)$ 及相应的分子比由反序有限连分数表示。在具有向下取整的严格有序域上，每个未终止的正指标渐近分数都是第二类最佳逼近，反之亦然；第二类最佳逼近必为第一类，但反之一般不成立。

任意两个相邻渐近分数中至少一个满足 Vahlen 界
$ abs(v-C_k)<frac(1,2q_k^2), $
而对实数，任意三个相邻渐近分数中至少一个满足 Borel 界
$ abs(v-C_k)<frac(1,sqrt(5)q_k^2). $
若既约有理数 $p/q$ 满足 $abs(x-p/q)<1/(2q^2)$，则它是渐近分数；对无理数 $x$，无穷多个有理数满足 $abs(x-p/q)<1/(sqrt(5)q^2)$。常数 $1/2$ 与 $1/sqrt(5)$ 均最优。
]

有限展开末端恒有 $[a_0;dots,c,1]=[a_0;dots,c+1]$，而有理数的规范展开要求尾项为正且末项至少为 $2$，故规范展开唯一。共享前缀的有限或无限连分数按前缀长度的奇偶性交替比较，其精确差值由 Möbius 行列式给出。实无理谱的幺模整数矩阵在 $"PGL"(2,bb(Z))$ 共轭下可化为正整数项转移矩阵之积，约化矩阵的共轭关系由字的循环移位刻画。对纯周期二次无理数 $z$，乘子环
$ cal(O)_z=lr(\{x in bb(Z)+bb(Z)z | x z in bb(Z)+bb(Z)z\}) $
中的周期单位 $u=q_(N-1)z+q_(N-2)$ 大于 $1$，生成所有大于 $1$ 的单位，其范数为 $(-1)^N$。

若非终止正则连分数的部分分母为正实数 $b_n$，则它收敛当且仅当 $sum_(n=0)^infinity b_n$ 发散；若该级数收敛，则偶、奇子列极限 $L_e,L_o$ 满足
$ op("exp")(-2sum_(n=0)^infinity b_n)<=L_o-L_e. $
在完备赋范域上，若广义连分数的部分对 $(u_n,v_n)$ 满足 $norm(u_n)+1<=norm(v_n)$，则 Euler 级数绝对收敛且极限距首项不超过 $1$；若 $v_n=1$ 且 $norm(u_n)<=1/4$，则极限距首项不超过 $1/2$。

#theorem[柱集度量与 Borel–Bernstein 定律][
设 $m$ 为 Lebesgue 测度，$g$ 为 Gauss 测度。则
$ m(I_n(a))=op("diam")(I_n(a))=frac(1,q_n(q_n+q_(n-1))), $
从而
$ frac(1,2q_n^2)<=op("diam")(I_n(a))<=frac(1,q_n^2). $
不同的 $n$ 位数字字给出两两不交的半开柱集，并且对 $n>=1$、$M>=1$，
$ frac(1,M)<=m(lr(\{x in bb(R) | 0<=x<1 and M<=a_n(x)\}))<=frac(2,M+1). $
对区间和基本柱集有
$ frac(1,2op("log")2)m(S)<=g(S)<=frac(1,op("log")2)m(S). $
若阈值序列 $(r_n)$ 最终为正，并令 $E_r$ 表示 $r_n<=a_n(x)$ 对无穷多个 $n$ 成立的点集，则 $sum_n_1/r_n$ 收敛时 $m(E_r)=0$，发散时 $m(E_r)=1$。特别地，几乎每个数的部分商无界。
]

闭柱集的嵌套交恰为相应无限连分数的单点，数字由柱集刻画，但边界点须另行处理。若 $s=q_(n-1)/q_n$，则把下一位改为 $i$ 所得子柱集满足 Kraaikamp–Iosifescu 公式
$ frac(m(I_(n+1)(a,i)),m(I_n(a)))=frac(s+1,(s+i)(s+i+1)). $
Minkowski 问号函数记为 $Q$；对无理数 $0<x<1$，
$ Q(x)=sum_(k=0)^infinity frac((-1)^k,2^(sum_(i=1)^(k+1)a_i(x)-1)). $
它在 $[0,1]$ 上连续且严格递增，并满足
$ Q(frac(1,x+1))=1-frac(Q(x),2), quad Q(frac(x,x+1))=frac(Q(x),2). $

令 $N_k(M)$ 为乘积不超过 $M$ 的 $k$ 元正整数组数目，$L_k(M)$ 为长度介于 $1$ 与 $k$ 之间的正整数表数目。Łuczak 计数给出
$ N_k(M)<=M(1+op("log")M)^(k-1), quad L_k(M)<=M(2+op("log")M)^(k-1), $
其加权版本控制乘积负幂之和。为描述连续部分商乘积，定义
$ f_0(s)=0, quad f_1(s)=s, quad f_(j+1)(s)=frac(s f_j(s),1-s+f_j(s)), $
以及势函数
$ V_(m,B,s)(x)=2s op("log")x-f_m(s)op("log")B. $
以 $P_A$ 表示字母表 $A$ 上高斯子系统的压力，并令
$ s_c(m,A,B)=op("inf")lr(\{s>=0 | P_A(V_(m,B,s))<=0\}). $

#theorem[分形维数公式][
若 $b,c>1$，令 $E_(b,c)^"io"$ 与 $E_(b,c)^"all"$ 分别表示 $c^(b^n)<=a_n(x)$ 无穷多次成立和处处成立的集合，则
$ op("dim")_H E_(b,c)^"io"=op("dim")_H E_(b,c)^"all"=frac(1,b+1). $
若 $d_n>=3$、$d_n->infinity$ 且 $N>=2$，则带状集合 $d_n<=a_n(x)<N d_n$ 的 Hausdorff 维数为
$ op("liminf")_(n->infinity) frac(op("log")(product_(k=1)^n d_k),2op("log")(product_(k=1)^n d_k)+op("log")d_(n+1)). $
以前缀平均严格小于、非严格不超过以及上极限平均严格小于 $r$ 定义的三个集合具有相同的 Hausdorff 维数；该维数在 $(1,infinity)$ 上连续，并在 $r->infinity$ 时趋于 $1$。

若 $h$ 正、单调不减且 $h(n)/n->infinity$，则快速 Khintchine 集合满足
$ op("dim")_H lr(\{x | frac(sum_(k=1)^n op("log")a_k(x),h(n))->1\})
=frac(1,1+op("limsup")_(n->infinity)frac(h(n+1),h(n))). $
对 $m>=1$、$B>=1$，若 $G_m(B)$ 表示
$ B^n<=product_(i=1)^m a_(n+i)(x) $
对无穷多个 $n$ 成立的集合，则
$ op("dim")_H G_m(B)=s_c(m,bb(N)_(>=1),B). $
其中 $m=1$ 恢复单个部分商的 Wang–Wu 维数定理及其超指数情形。
]

#proof[
连乘式恒等式由转移矩阵乘法、转置与行列式得到；最佳逼近结论则比较线性误差并利用相邻渐近式的交错性。柱集长度由 Cassini 恒等式计算，Borel–Bernstein 定律分别由尾柱集测度与 Borel–Cantelli 引理证明。维数上界来自柱集覆盖、有限层配分和及 Łuczak 加权计数；下界在余有限指标集中选取稀疏阶段，构造紧 Cantor 子集并赋予 Frostman 测度。
]
