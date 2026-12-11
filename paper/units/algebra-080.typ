== Temperley–Lieb 代数、T-拟群、张量积与转置 Poisson 结构

#definition[Temperley–Lieb 代数与量子整数][设 $R$ 为交换环，$delta in R$。对 $n>=2$，$n$ 股 Temperley–Lieb 代数 $cal(T)_n(R,delta)$ 由 $e_i$（$0<=i<=n-2$）生成，并满足
$ e_i^2=delta e_i, quad e_i e_j=e_j e_i quad (abs(i-j)>=2), quad e_i e_(i+1)e_i=e_i, quad e_(i+1)e_i e_(i+1)=e_(i+1). $
量子整数由 $q_0(delta)=0$、$q_1(delta)=1$ 及 $q_(r+1)(delta)=delta q_r(delta)-q_(r-1)(delta)$ 定义；特别地，
$ q_3(delta)=delta^2-1, quad q_r(-delta)=(-1)^(r+1)q_r(delta). $]

以 $cal(H)_(n,k)$ 表示 $n$ 个点上恰有 $k$ 个缺陷的非交叉部分配对。胞腔模 $C_(n,k)(R,delta)$ 是以 $cal(H)_(n,k)$ 为标准基的自由 $R$-模，生成元按封顶手术作用。在 $m+1$ 股代数中，令
$ U_(r,s)=product_(j=r)^s e_(j-1); $
由端点均严格递减的区间列给出的标准约化单项式张成整个代数，其数目为第 $m+1$ 个 Catalan 数。环同态诱导换底同态；若 $S$ 为交换 $R$-代数且 $delta_S$ 是 $delta$ 的像，则标量扩张满足
$ S times.o_R cal(T)_n(R,delta) tilde.eq cal(T)_n(S,delta_S). $
词反向给出到反代数的同构，水平反射给出自反代数自同构，圈符号对偶给出 $cal(T)_n(R,-delta)$ 与 $cal(T)_n(R,delta)$ 的同构。词反向和圈符号对偶无条件保持 Jones–Wenzl 元。

#theorem[Wedderburn–Artin 分解][设 $K$ 为域，且 $q_r(delta)!=0$ 对所有 $1<=r<=n$ 成立。令 $cal(D)_n$ 为满足 $k<=n$ 且 $n-k$ 为偶数的缺陷数所成集合，则
$ cal(T)_n(K,delta) tilde.eq product_(k in cal(D)_n) op("Mat")_(cal(H)_(n,k))(K). $
各容许胞腔模均为单模，不同缺陷数的胞腔模互不同构；特别地，该代数半单，且其维数恰为第 $n$ 个 Catalan 数。]

#proof[约化单项式给出 Catalan 维数上界。非零量子整数保证胞腔模不可约、其自同态空间为一维，并使块同态满射。比较矩阵代数乘积与原代数的维数，即得所述同构。]

二股代数是以 $1,e_0$ 为基的自由模，其二维矩阵表示忠实；股数不超过 $2$ 时代数交换。对相邻杯帽元对 $(e_1,e_2)$，若 $q r=1$ 且 $delta=-(q^2+r^2)$，则
$ sigma(e)=q 1+r e, quad sigma^(-1)(e)=r 1+q e $
满足辫关系，并给出三股辫群表示。若量子整数均为单位，则在 $m+1$ 股 Jones–Wenzl 元的约化单项式展开中，
$ c(U_(1,k))=(-1)^k q_(m+1-k)(delta)q_(m+1)(delta)^(-1). $
在特征零域中取 $delta=2epsilon$、$epsilon^2=1$，该系数化为
$ (-epsilon)^k frac(m+1-k,m+1). $
在相应非零条件下，$cal(T)_(m+2)$ 中由 $delta^(-1)e_m$ 与 $delta^(-1)e_0$ 给出的边界幂等元，其角代数均同构于 $cal(T)_m$；角定位保持胞腔模的重数。

若每个右平移均为双射，则称左拟群；若每个左平移均为双射，则称右拟群，二者合起来给出拟群，Birkhoff 的六条除法恒等式给出其等式刻画。设 $Q$ 为阿贝尔群，$phi,psi$ 为加法自同构，$a in Q$。乘法
$ x dot y=phi(x)+psi(y)+a $
自动给出 T-拟群。若 $(x dot y) dot (u dot v)=(x dot u) dot (y dot v)$，则称乘法中结合。Toyoda–Bruck 判别表明，这种乘法中结合当且仅当 $phi$ 与 $psi$ 逐点交换；它幂等当且仅当 $a=0$ 且 $phi(x)+psi(x)=x$。具有双侧单位的 T-拟群必为结合的。例如 $bb(Z)/3bb(Z)$ 上的 $x dot y=x+2y$ 是非结合的中结合 T-拟群，有右单位而无左单位。

设 $k$ 为交换环，$A,B$ 为 $k$-代数。与 $k$ 相容的 $A times.o_k B$-模结构，恰好对应于一对逐点交换且分别与 $k$ 相容的 $A$-作用和 $B$-作用；限制到两个因子再重组互为逆过程。若 $M,N$ 分别为 $A$-模、$B$-模，则外张量积上的作用为
$ (a times.o b) dot (m times.o n)=(a dot m) times.o (b dot n). $
与两个因子嵌入相容的 $k$-线性同构可提升为张量积代数上的线性同构。若两个因子中各有一对反交换元，则相应纯张量彼此交换。

#definition[转置 Poisson 括号][设 $A$ 为不必有单位的交换结合 $R$-代数。若 $R$-双线性映射 $B$ 是 Lie 括号，并满足
$ 2(z B(x,y))=B(z x,y)+B(x,z y), $
则称其为转置 Poisson 括号。若 $A$ 为整数分级代数，且 $x in cal(A)_p$、$y in cal(A)_q$、$z in cal(A)_r$，则次数为 $k$ 的分级转置 Leibniz 规则为
$ 2(z B(x,y))=B(z x,y)+(-1)^(r(p+k))B(x,z y). $
Koszul 分级交换乘法还满足 $a b=(-1)^(p q)b a$。]

转置 Leibniz 规则给出混合乘积恒等式
$ B(x u,y v)+B(x v,y u)=2u v B(x,y), $
以及相应的循环恒等式；用任意元缩放括号仍得到转置 Poisson 括号。令
$ P_x(y,z)=B(x,y z)-B(x,y)z-y B(x,z). $
若 $2$ 在 $R$ 中可逆，则每个转置 Poisson 代数均为 $F$-流形代数，而每个 Poisson 代数在任意特征下均如此；有单位情形的转置 Poisson 结构对张量积封闭。

#theorem[有单位情形的分类][设 $A$ 为有单位的交换 $R$-代数，且 $2$ 在 $R$ 中可逆。记转置 Poisson 括号构成的 $R$-模为 $cal(P)(A)$，则
$ op("Der")_R(A) tilde.eq cal(P)(A), quad B_D(x,y)=x D(y)-y D(x), quad D_B(x)=B(1,x). $
在有单位的 Koszul 分级交换整数分级代数中，偶次数 $k$ 的括号由次数为 $k$ 的分级导子按 $B_D(x,y)=x D(y)-D(x)y$ 分类；奇次数 $k$ 的括号由 $theta in cal(A)_k$ 按
$ B_theta(x,y)=(x epsilon(y))theta, quad epsilon(y)=(-1)^q y quad (y in cal(A)_q) $
分类。两种情形的逆分别由 $B mapsto B(1,-)$ 和 $B mapsto B(1,1)$ 给出。]

#proof[反对称性与转置 Leibniz 规则迫使 $D_B(x)=B(1,x)$ 为导子，反向代入即恢复 $B$。分级情形按齐次次数展开；偶次数时 Koszul 符号化为导子条件，奇次数时全部括号由 $B(1,1)$ 决定。]

特别地，非负分级代数上的转置 Gerstenhaber 括号必为零；任何同时为 Gerstenhaber 与转置 Gerstenhaber 的有单位括号也恒为零。在固定 Lie 代数上，交换结合乘法为转置 Poisson 结构，当且仅当每个左乘为 $1/2$-导子；缺少非标量 $1/2$-导子时产生刚性。Filippov 定理把参数不等于 $0,1$ 的 $delta$-导子转化为 Hom-Lie 结构。对交替 Filippov $n$ 元括号，若 $x^(i)$ 表示把第 $i$ 个变元换成 $h x_i$ 所得的元组，则转置规则为
$ n h mu(x)=sum_(i=1)^n mu(x^(i)); $
三元情形等价于左乘为 $1/3$-导子，域上三维非平凡 $3$-Lie 代数在同构意义下唯一。外代数上，Atiyah 导子分类零次括号，负次数括号在 $2$ 可逆时消失；Lie–Rinehart 结构则在外代数上唯一确定 Schouten–Rinehart Gerstenhaber 括号。
