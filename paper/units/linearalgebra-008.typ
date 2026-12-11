== 行列式的差商、循环与三对角结构

设 $R$ 为交换环，$s$ 为有限指标集，$x=(x_i)_(i in s)$。记 $cal(M)_d(s)$ 为支撑在 $s$ 上、大小为 $d$ 的多重集族，定义完全齐次对称函数
$ h_d(x;s)=sum_(M in cal(M)_d(s)) product_(i in M) x_i, $
其中乘积按重数计算。插入新节点时它满足 Pascal 型递推。在域 $K$ 上，对非空 $s$ 和非零节点，记 $x^(-1)=(x_i^(-1))_(i in s)$，可将次数延拓至整数：
$ overline(h)_d(x;s)=cases(h_d(x;s) & d>=0, (-1)^(abs(s)+1) product_(i in s)x_i^(-1) h_(-d-abs(s))(x^(-1);s) & d<=-abs(s), 0 & -abs(s)<d<0). $
该延拓满足倒数律
$ overline(h)_d(x;s)=(-1)^(abs(s)+1) product_(i in s)x_i^(-1) overline(h)_(-d-abs(s))(x^(-1);s). $
若节点两两不同，其 Lagrange 差商定义为
$ Delta_s(f;x)=sum_(k in s) frac(f(x_k), product_(l in s without \{k\})(x_k-x_l)). $

#lemma[差幂行列式][设 $x_0,dots,x_(n-1),y_0,dots,y_(n-1) in R$，并令 $M_(i j)=x_i^(j+1)-y_i^(j+1)$。则
$ op("det")(M)=sum_(sigma in S_n) op("sgn")(sigma) product_(i=0)^(n-1) product_(j=i)^(n-1)(x_(sigma(j))-y_(sigma(i))). $]

#proof[以基本对称函数作列组合，再沿末列展开；组合系数由插入节点时的 Pascal 递推给出。整个论证只使用交换环中的加法、乘法和符号，故不需要整环条件。]

对单项式有
$ Delta_s(t^m;x)=overline(h)_(m-abs(s)+1)(x;s). $
自然数指数的情形在 $m+1<abs(s)$ 时取零；整数指数的情形要求所有节点非零。多项式与 Laurent 多项式的差商随即按系数线性展开。

#theorem[Vandermonde 商恒等式][设 $x_0,dots,x_(n-1) in K$ 两两不同，$f_0,dots,f_(n-1):K->K$。记 $Delta_i$ 为节点 $x_0,dots,x_i$ 上的差商，并令
$ V(x)=(x_i^j)_(0<=i,j<n), quad D_(i j)=Delta_i(f_j;x), quad F_(i j)=f_j(x_i). $
则
$ op("det")(V(x)) op("det")(D)=op("det")(F). $
由于两两不同的节点使 Vandermonde 行列式非零，亦可将 $op("det")(D)$ 写成 $op("det")(F)/op("det")(V(x))$。]

#proof[对函数值矩阵逐列作差商消元，并利用差商关于节点的递推；所得消元矩阵与 Vandermonde 矩阵的乘积正是差商矩阵。]

对 $m>=1$，令 $W_m$ 为首行依次为 $binom(m,0),dots,binom(m,m-1)$ 的 $m$ 阶整数行循环矩阵的行列式。

#theorem[Wendt 行列式与 Lehmer 定理][若整环 $L$ 含有本原 $m$ 次单位根 $zeta$，则 $W_m$ 在 $L$ 中的像满足
$ W_m=product_(j=0)^(m-1)((1+zeta^j)^m-1). $
特别地，$W_m=0$ 当且仅当 $6 divides m$。]

#proof[循环行列式的谱分解把行列式化为各循环特征值上的多项式值，而二项式和等于 $(1+z)^m-1$。考察所得根的阶，分别得到 $2$ 与 $3$ 的整除条件。]

仍设 $R$ 为交换环。由上三角列参数 $p(j,i)$ 和次对角参数 $d_j$ 定义
$ H_n(p,d)_(i j)=cases(p(j,i) & i<=j, -d_j & i=j+1, 0 & "其他"). $
三对角矩阵记为
$ T_n(a,b,c)_(i j)=cases(b_i & i=j, c_i & i+1=j, a_j & i=j+1, 0 & "其他"). $
每个三对角矩阵都是上 Hessenberg 矩阵。

#theorem[Hessenberg 与三对角递推][若序列 $u$ 对所有 $0<=j<n$ 满足
$ u_(j+1)=sum_(i=0)^j product_(r=i)^(j-1)d_r p(j,i)u_i, $
其中空乘积取 $1$，则
$ op("det")(H_n(p,d))u_0=u_n. $
特别地，
$ op("det")(T_(n+2))=b_(n+1)op("det")(T_(n+1))-a_n c_n op("det")(T_n), $
初值为 $op("det")(T_0)=1$ 与 $op("det")(T_1)=b_0$。]

#proof[沿末列展开并归纳追踪各子式即得一般递推；三对角情形中展开式只剩两个非零项。]

次对角线恒为 $-1$ 时，上述三项递推给出 Euler 连分式连乘式，并在适当选取对角元与上对角元后给出两类 Lucas 序列。若 $a_s=sum_(r=0)^(m-1)p(s,r)a_(s-m+r)$，则前 $m$ 列在首行取初值、其余列取递推系数的单位次对角 Hessenberg 矩阵，其 $k$ 阶行列式等于 $a_(k-1)$。

定义对称最大指标矩阵
$ A_n(alpha)_(i j)=cases(0 & i=j, alpha_(op("max")(i,j)) & i!=j), $
并令 $C_n$ 为对角元为 $1$、第一条上对角线为 $-1$ 的单位上双对角矩阵。对三对角矩阵定义主元
$ d_0=b_0, quad d_(i+1)=b_(i+1)-frac(a_i c_i,d_i). $

#theorem[Bapat–Mikkawy 分解][令 $B_n(alpha)$ 为满足 $a_j=c_j=alpha_(j+1)$、对角元在 $i+1<n$ 时为 $-2alpha_(i+1)$ 且末项为 $0$ 的三对角矩阵。则
$ C_n A_n(alpha) C_n^T=B_n(alpha), quad op("det")(A_n(alpha))=op("det")(B_n(alpha)). $
若 $B_n(alpha)$ 的非末项主元均非零，则其行列式等于全部主元之积。在线性有序域上，若 $abs(beta_(i+1))=1$ 对所有 $i+1<n$ 成立，则相应非末项主元均满足 $abs(d_i)>1$，故该乘积公式无条件适用于 $A_n(beta)$。]

#proof[合同等式由相邻行、列作差直接验证，且 $op("det")(C_n)=1$。主元乘积来自逐次消元；单位非对角元情形则对主元递推作归纳估计。]

当 $d_i!=0$ 对所有 $i+1<n$ 成立时，令 $L_D$ 为次对角元 $a_j/d_j$ 的单位下双对角矩阵，$U_D$ 为对角元 $d_i$、上对角元 $c_i$ 的上双对角矩阵；类似地定义 Crout 因子 $L_C,U_C$。直接相乘得到
$ T_n=L_D U_D=L_C U_C=L_D D U_C, $
其中 $D$ 为对角元 $d_0,dots,d_(n-1)$ 的对角矩阵。对称情形遂有 $T_n=L_D D L_D^T$。

#theorem[三对角正定性判别][实对称三对角矩阵 $T_n(a,b,a)$ 正定，当且仅当其全部主元均为正，即 $d_i>0$ 对所有 $0<=i<n$ 成立。]

#proof[非零主元给出 $op("det")(T_(i+1))=d_i op("det")(T_i)$。正定矩阵的各阶顺序主子式均为正，故主元为正；反之，正主元给出对称 $L_D D L_D^T$ 分解，并由 Sylvester 判别推出正定性。]
