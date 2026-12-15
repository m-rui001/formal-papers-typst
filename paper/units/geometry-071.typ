== Haantjes 算子、Jacobi 括号与射流几何

#definition[算子场与 Haantjes 挠率][
设 $M$ 为光滑流形，$K$ 为光滑 $(1,1)$ 算子场。对光滑向量场 $X,Y$，令
$ tau_K(X,Y)=K^2[X,Y]+[K X,K Y]-K([X,K Y]+[K X,Y]), $
$ cal(H)_K(X,Y)=K^2 tau_K(X,Y)+tau_K(K X,K Y)-K(tau_K(X,K Y)+tau_K(K X,Y)). $
若 $tau_K=0$，称 $K$ 为 Nijenhuis 算子；若 $cal(H)_K=0$，称 $K$ 为 Haantjes 算子。也可只要求在开集 $U$ 上相应恒等式逐点成立。
]

#theorem[Haantjes 判别与挠率消去][
若 $K$ 在开集 $U$ 上可对角化于两两交换且张成的光滑标架，或可对角化于 $U$ 上的可积标架，则 $K$ 在 $U$ 上是 Haantjes 算子。对 $A=K-f I$、$B=K-g I$，有移位恒等式
$ cal(H)_K(X,Y)=A B tau_K(X,Y)-A tau_K(X,B Y)-B tau_K(A X,Y)+tau_K(A X,B Y). $
若 $K$ 为 Haantjes 算子且 $A^p X=0$、$B^q Y=0$ 在 $U$ 上成立，则 $A^p B^q tau_K(X,Y)=0$ 在 $U$ 上成立。
]

#proof[
在交换标架中把 $X,Y$ 按特征方向展开；$A$ 与 $B$ 分别消去相应特征分量，移位恒等式中的各项按分量配对抵消，故 $cal(H)_K=0$。最后一式同样由移位恒等式直接展开，代入 $A^p X=B^q Y=0$ 即得。
]

该包含是严格的：在 $bb(R)^2$ 上取 $K(x_0,x_1)=op("diag")(x_1,0)$，则 $K$ 为 Haantjes 算子而 $tau_K != 0$。

若 $C^infinity(M)$-子代数 $cal(A)$ 中每个元素都是 Haantjes 算子，则称其为 Haantjes 代数；其中元素两两交换者为交换 Haantjes 代数。在辛形式 $omega$ 下自伴的交换 Haantjes 代数构成辛-Haantjes 结构，其算子的每个广义特征空间维数均为偶数；在 $2n$ 维辛流形上，非平凡广义特征值至多有 $n$ 个。由 $cal(A)$ 与函数 $H$ 生成的 Haantjes 余分布在每个转置 $K^T$ 下不变，其零化分布相应不变。广义特征分布 $ker((K-lambda I)^rho)$ 在谱分解下可积且局部光滑，Frobenius 定理给出块对角 Haantjes 坐标。

#definition[Jacobi 括号][
设 $A$ 为交换环 $R$ 上的交换代数。交错 $R$-双线性映射 $J$ 若满足循环 Jacobi 恒等式，且对每个 $f$ 有
$ J(f,g h)=g J(f,h)+h J(f,g)-g h J(f,1), $
则称 $J$ 为 Kirillov–Lichnerowicz Jacobi 括号。令
$ E_J(g)=J(1,g), quad X_f(g)=J(f,g)-J(f,1)g. $
前者是 Reeb 导子，后者是 $f$ 的 Jacobi Hamilton 导子；$J$ 为 Poisson 括号当且仅当 $E_J=0$。共形规范变换 $J^u(f,g)=u^(-1)J(u f,u g)$（$u$ 为可逆元）仍为 Jacobi 括号，且为 Poisson 括号当且仅当 $X_u=0$。
]

#theorem[Jacobi 结构、接触例与 Poisson 化][
在光滑流形上，$J$ 决定 Reeb 向量场与 Jacobi Hamilton 向量场，且
$ [X_f,X_g]=X_(J(f,g)), quad E_J(J(f,g))=X_f(E_J g)-X_g(E_J f). $
三维欧氏空间上的标准接触括号满足 $J(1,x_2)=1$，故为 Jacobi 括号但非 Poisson 括号。对任意交错双导子 $Lambda$ 与向量场导子 $E$，令 $J_(Lambda,E)(f,g)=Lambda(f,g)+f E(g)-g E(f)$；则 $M times bb(R)$ 上的 Lichnerowicz Poisson 化括号为 Poisson 括号当且仅当 $J_(Lambda,E)$ 为 Jacobi 括号。
]

#proof[
由一阶算子的分解写出 $J(f,g)=X_f(g)+J(f,1)g$，代入循环 Jacobi 恒等式并令一个变元为 $1$，即得两个结构恒等式。接触坐标中 $J(1,x_2)=1$ 是 Reeb 项的直接值。Poisson 化括号在指数提升上满足 $lr(\{ e^t f,e^t g \})=e^t J_(Lambda,E)(f,g)$，而 $e^t$ 可逆，故其 Poisson 恒等式与原括号的 Jacobi 恒等式等价。
]

射流部分统一描述映射的高阶接触。两条光滑曲线若对每个光滑函数及其各阶不超过 $r$ 的导数在 $0$ 处相同，称为 $r$ 阶接触；其等价类给出 $r$ 阶射流空间 $J_x^r(M,N)$。零值射流组成 $r$ 阶余速度空间 $T_x^(r*) M=(J_x^r(M,bb(R)))_0$，其代数对偶为 $r$ 阶切空间 $T_x^((r)) M$。光滑映射拉回余速度并诱导线性映射 $D_x^((r))phi:T_x^((r))M -> T_(phi(x))^((r))N$，它满足恒等律与复合链式法则。

一阶射流空间 $J^1(X,F)$ 中线性部分余秩为 $k$ 的点组成层 $S^k(X,F)$。当模型空间维数为 $n,ell$ 时，其预期余维为
$ (n-min(n,ell)+k)(ell-min(n,ell)+k), $
Schur 补给出局部切片坐标，层的切空间由保持余秩的一阶扰动刻画。$1$-射流延拓与这些层的横截性在二维模型情形等价于 Morse 非退化临界点，从而给出映射横向于 $S^1$ 的判据。

在坐标射流空间 $J^r(bb(R)^m,bb(R)^n)$ 上，全导数 $D_i F(w)=d F_(pi(w))(e_i,sigma_i(w))$ 由截断与坐标移位定义，满足 Schwarz 交换律及沿 $j^r u$ 的链式法则。点向量场 $V=sum_i xi^i partial_(x^i)+sum_alpha phi^alpha partial_(u^alpha)$ 的延拓系数按
$ phi^((r+1)alpha)_(J+e_i)=D_i phi^((r)alpha)_J - sum_k u^alpha_(J+e_k) D_i xi^k $
递归给出；在方程解集 $Delta(w)=0$ 上要求 $op("pr")^((r))V(Delta)(w)=0$ 即得 Lie 点对称。该判据统一适用于常微分方程、标量偏微分方程与多分量系统；热方程和 Airy 方程的平移与振幅缩放、自治方程的平移及二次喷射的伸缩均为对称性例证，而单独的缩放一般不能保持耦合项。
