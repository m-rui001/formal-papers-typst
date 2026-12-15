== 数值分析中的外推、卷积与伪逆条件数

#definition[几何比 Richardson 权][
设 $m>=1$，$r>0$ 且 $r != 1$；更一般地，只需 $r^k$ 在 $k=0, ..., m-1$ 上两两不同。令 $x_k=r^k$，定义 $m times m$ 矩阵 $V_m(r)$ 的 $(i,j)$ 元为 $r^(i j)$，并令
$ alpha_k = product_(j != k) frac(r^j, r^j - r^k), quad R_m(r,N,h)=sum_(k=0)^(m-1) alpha_k N(r^k h). $
称 $alpha_k$ 为几何比 Richardson 权，$R_m$ 为其 $m$ 点外推组合；$r=1/2$ 时即二进情形。
]

#theorem[Vandermonde 系统与矩恒等式][
当 $r^k$ 两两不同时，$V_m(r)$ 对称且非奇异，权向量满足
$ V_m(r) alpha = e_0, quad sum_(k=0)^(m-1) alpha_k = 1, quad sum_(k=0)^(m-1) alpha_k r^(k j)=0 quad (1<=j<m). $
该线性系统的解唯一，且第 $m$ 阶矩为
$ sum_(k=0)^(m-1) alpha_k r^(k m) = (-1)^(m-1) r^(m(m-1)/2). $
]

#proof[
把 $alpha_k$ 看成节点 $x_k=r^k$ 的 Lagrange 基多项式在 $0$ 处的值。于是对任意次数小于 $m$ 的多项式 $p$，有 $sum_k alpha_k p(x_k)=p(0)$，依次取 $p(t)=1,t,...,t^(m-1)$ 即得所述系统，节点互异则保证解唯一。余项公式 $t^m-P(t)=product_(j=0)^(m-1)(t-x_j)$ 在 $t=0$ 处取值，给出第 $m$ 阶矩恒等式。对称性与非奇异性分别来自 $r^(i j)=r^(j i)$ 与节点互异。
]

由矩恒等式，对任意 $P(t)=M+sum_(j=1)^(m-1) K_j t^j$ 均有 $R_m(r,P,h)=M$。若在每个节点 $t=r^k h$ 上 $|N(t)-P(t)|<=C|t|^m$，则
$ |R_m(r,N,h)-M| <= lr(sum_(k=0)^(m-1) abs(alpha_k) r^(k m)) C |h|^m, $
故 $N(h)-P(h)=O(h^m)$ 时外推后的误差仍为 $O(h^m)$。同一权系还给出 Neville--Richardson 递推
$ R_(m+1)(r,N,h)=frac(R_m(r,N,r h)-r^m R_m(r,N,h), 1-r^m), $
取 $r=1/2$ 即为二进递推。

下面转向离散序列上的循环算子。设 $X in bb(R)^(T times C)$，$T,K,S>0$。循环填充的总宽度为 $K-1$，左、右宽度分别为 $floor((K-1)/2)$ 与其余部分，越界下标按模 $T$ 回绕；记填充序列为 $tilde X in bb(R)^((T+K-1) times C)$。令 $T_S=ceil(T/S)$，核 $W in bb(R)^(N_f times K times C)$ 给出的步长 $S$ 一维循环卷积为
$ (cal(C)_W X)_(i,n)=sum_(k=0)^(K-1) sum_(c=0)^(C-1) W_(n,k,c) tilde X_(i S+k,c)+b_n, quad 0<=i<T_S, 1<=n<=N_f. $
逐点作用 $phi$ 即得激活循环卷积；$K=S=1$ 时退化为逐点 $1 times 1$ 卷积。取 Swish 激活 $phi(z)=z sigma(z)$，其中 $sigma$ 为 Sigmoid。通道注意力先作步长 $1$ 的激活卷积，再对每个时刻的通道向量作层归一化
$ "LN"_(epsilon,gamma,beta)(x)_c=gamma_c frac(x_c-bar x, sqrt(v(x)+epsilon))+beta_c, $
其中 $bar x$ 与 $v(x)$ 分别为该向量的均值与方差；随后经全局平均池化、两层带 Swish 的全连接网络和 Sigmoid 生成权重 $a_c$，最后令输出为归一化张量与 $a_c$ 的逐通道乘积。

#theorem[循环算子的正则性与等变性][
若 $phi$ 为 $C^k$，则循环填充、上述卷积及其激活版本、逐点 $1 times 1$ 卷积，以及 $epsilon>0$ 时的层归一化和完整通道注意力均为 $C^k$。Swish 对任意阶光滑，并满足
$ abs("swish" z)<=abs(z), quad "swish" z - "swish"(-z)=z. $
步长为 $1$ 的循环卷积与循环平移交换；全局平均池化与通道注意力权重 $a_c$ 均在循环平移下不变，且 $0<a_c<1$；层归一化在常值平移下不变，完整通道注意力输出亦与循环平移交换。
]

这些正则性结论由线性映射和光滑函数的复合保持 $C^k$ 直接得到；等变性则来自模 $T$ 回绕下标在整体平移后的重排，而滑动窗口的宽度不随平移改变。

对 $A in bb(R)^(m times n)$，记 $A^+$ 为其 Moore--Penrose 伪逆，定义
$ kappa_2^+(A)=norm(A)_2 norm(A^+)_2. $
对映射 $f:E -> F$ 及 $x in E$，令其相对条件数为比值 $frac(norm(f(y)-f(x)), norm(y-x)) frac(norm(x), norm(f(x)))$ 沿 $y -> x$、$y != x$ 的上极限，并在 $f(x)=0$ 时规定为 $infinity$。当 $f$ 在 $x$ 处可微且 $f(x)!=0$ 时，该数等于 $norm(D f(x)) norm(x)/norm(f(x))$。

#theorem[伪逆条件数与相对条件界][
若 $A in bb(R)^(m times n)$，$x in (op("ker") A)^perp$ 且 $A x != 0$，则
$ kappa_("rel")(A,x) <= kappa_2^+(A). $
当 $A$ 列满秩时该不等式对所有 $x != 0$ 成立；当 $A$ 非零且核非平凡时，存在 $x$ 使 $kappa_("rel")(A,x)>kappa_2^+(A)$。此外，$kappa_2^+(A)$ 对零矩阵取 $0$，对非奇异方阵等于通常的谱条件数，并在正秩时等于最大与最小正奇异值之比。
]

#proof[
记 $sigma_("min")^+$ 为 $A$ 的最小正奇异值，则 $norm(A^+)_2=1/sigma_("min")^+$。若 $x perp op("ker") A$，则 $x=A^+ A x$，从而 $norm(x)<=norm(A^+)_2 norm(A x)$，于是
$ frac(norm(A) norm(x), norm(A x)) <= norm(A) norm(A^+)_2 = kappa_2^+(A). $
线性映射的相对条件数正是该比值，故得正交补上的界。若 $x=u+v$，其中 $u in op("ker") A$、$v perp op("ker") A$，则 $A x=A v$ 与 $u$ 无关而 $norm(x)$ 可任意增大，故核非平凡时严格上界可被超越。奇异值之比及零矩阵、非奇异方阵的表述由谱分解直接得到。
]
