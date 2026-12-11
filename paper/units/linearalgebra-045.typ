== 有限维量子信息中的算子演算

设 $H$ 为有限维复希尔伯特空间，$d=op("dim")_bb(C) H$。$n$ 比特空间取 $cal(H)_n=ell^2(lr(\{0,1\}^n),bb(C))$，计算基记为 $e_x$，范数为一的向量称为纯态。单比特 Pauli 矩阵 $X,Y,Z$ 的张量积给出无相位 Pauli 串 $P_(x,z)$；纯态的秩一投影 $psi psi^dagger$ 是其密度算子。

#definition[量子态与测量][半正定算子 $rho$ 满足 $op("tr")(rho)=1$ 时称为密度算子。有限结果集 $iota$ 上的 POVM 是满足 $sum_(i in iota) A_i=I$ 的半正定算子族；若各 $A_i$ 是两两正交的投影，则称投影测量。Born 概率为 $p_rho(i)=op("tr")(rho A_i)$。]

#theorem[Pauli 基与群][在 $cal(H)_n$ 的矩阵代数上，归一化 Hilbert–Schmidt 内积及相应展开为
$ lr(chevron.l A,B chevron.r)_("HS")=2^(-n)op("tr")(A^dagger B), quad A=2^(-n)sum_(x,z)op("tr")(P_(x,z)A)P_(x,z). $
$4^n$ 个 Pauli 串构成正交归一基；系数全为实数当且仅当矩阵为 Hermitian，系数全为纯虚数当且仅当矩阵为斜 Hermitian。加入四次单位相位得到 Pauli 群，其阶及投影群的阶分别为
$ abs(cal(P)_n)=4^(n+1), quad abs(overline(cal(P))_n)=4^n, quad overline(cal(P))_n arrow.l.r.double bb(F)_2^(2n). $
其换位关系由 $bb(F)_2^(2n)$ 上的辛配对决定。]

#proof[由单比特乘法表与张量积得到迹正交性；正交性和维数计数给出基及展开，四次相位参数与辛配对给出群阶、投影群同构及换位律。]

Pauli、Hadamard、$S$、$T$ 及其嵌入、张量积和控制门均为酉门，且 $T^2=S$；在目标位以 Hadamard 共轭三比特多控制 $Z$ 门得到 Toffoli 门。矩阵作用与算子复合相容，酉作用保范数；秩一投影按 $M(psi psi^dagger)M^dagger=(M p s i)(M p s i)^dagger$ 变换，张量态与张量门相容，最大纠缠态 $2^(-n/2)sum_x e_x times.o e_x$ 归一化。

若 $A$ 为 Hermitian 矩阵，则 $U_A(t)=op("exp")(-i t A)$ 满足
$ U_A(t+s)=U_A(t)U_A(s), quad U_A(t)^dagger=U_A(-t), quad norm(U_A(t)psi)=norm(psi). $
谱范数满足次乘性及 $norm(U_A(t)-U_A(s))_2<=norm(A)_2abs(t-s)$，酉矩阵的模平方矩阵是双随机矩阵。斜 Hermitian 矩阵组成实 Lie 代数，切 Lie 子代数由指数轨道始终留在给定闭包中的元素组成。Lie–Trotter 公式及其交换子形式为
$ lim_(k->infinity)(op("exp")(t X/k)op("exp")(t Y/k))^k=op("exp")(t(X+Y)), $
$ lim_(k->infinity)(op("exp")(sqrt(t/k)X)op("exp")(sqrt(t/k)Y)op("exp")(-sqrt(t/k)X)op("exp")(-sqrt(t/k)Y))^k=op("exp")(t[X,Y]). $
Pauli 向量满足乘法恒等式及闭式指数公式；零平方和的例外情形退化为线性多项式，两段常值 Floquet 单值矩阵可显式写出且行列式为一。

正收缩满足 $T^2<=T$，而任意正算子满足 $T<=norm(T)I$。投影测量沿经典映射合并结果仍为投影测量，Born 分布相应推前。秩一测量信道 $cal(P)[rho]=sum_i P_i rho P_i$ 保持密度算子，并满足选择型 Procrustes 恒等式。互无偏基的内积模均为 $d^(-1/2)$，$d+1$ 个两两互无偏的基组成完全集；$bb(C)^2$ 的计算基、Hadamard 基和 $Y$ 基即为一例。限制到 $r$ 维子空间的秩一测量最优值定义比值 $R(n,r)$，有 $R(2,1)=R(2,2)=1$，其统一有界性仍是待证猜想。

完全正性要求所有有限块扩张均保持正性；Kraus 形式 $rho arrow.r sum_s L_s rho L_s^dagger$ 总是完全正的。量子信道是完全正且保迹的超算子，其 Hilbert–Schmidt 对偶保单位元当且仅当原映射保迹，并可拉回 POVM。退极化信道为 $Gamma_t(rho)=t rho+(1-t)op("tr")(rho)I/d$，在量子比特情形可取 $t in [-1/3,1]$。量子仪器是总和为信道的完全正超算子族，Lüders 仪器 $rho arrow.r A_i^(1/2)rho A_i^(1/2)$ 与原 POVM 相容。

对归一化态 $psi$ 和对称算子 $A,B$，记
$ "Cov"_psi(A,B)=frac(1,2)lr(chevron.l psi,(A B+B A)psi chevron.r)-lr(chevron.l psi,A p s i chevron.r)lr(chevron.l psi,B p s i chevron.r). $

#theorem[Robertson–Schrödinger 不等式][令 $"Var"_psi(A)="Cov"_psi(A,A)$，则
$ "Var"_psi(A)"Var"_psi(B)>="Cov"_psi(A,B)^2+frac(1,4)abs(lr(chevron.l psi,[A,B]psi chevron.r))^2, $
并且 $abs("Cov"_psi(A,B))<=sqrt("Var"_psi(A)"Var"_psi(B))$。]

#proof[将偏差向量的内积分解为对称协方差与交换子虚部，再应用 Cauchy–Schwarz 不等式。]

同址 Pauli 算子满足 $[Z_i,X_i]=2i Y_i$，从而给出相应的标准差不等式。一般 Ising 哈密顿量是 $sum_(i,j)J_(i j)Z_i Z_j+sum_i h_i Z_i+c I$；对角哈密顿量的期望是计算基概率的加权和，最小值在某个计算基态达到。QAOA 混合器为 $H_M=sum_i X_i$，相位酉算子、逐位 $X$ 旋转及深度 $p$ 电路均保持范数，且其能量满足 $F_p>=op("min")_x f(x)$。

#corollary[量子一次一密][对密钥 $K=((a_i,b_i))_i$，加密算子为 $E_K=times.o.big_(i=1)^n X^(b_i)Z^(a_i)$，解密算子为其伴随。均匀平均满足
$ 4^(-n)sum_K E_K rho E_K^dagger=op("tr")(rho)2^(-n)I. $
因此任意两个密度算子的均匀加密结果都等于最大混合态。]

Pauli 二阶矩恒等式为 $sum_(x,z)P_(x,z)times.o P_(x,z)=2^n cal(S)$，其中 $cal(S)$ 为交换算子；Bell 基 POVM 因而把 $P_(x,z)times.o P_(x,z)$ 的期望化为 $(op("Re")op("tr")(P_(x,z)rho))^2$。六个单比特稳定子态的经典阴影满足 $3^(-1)sum_s op("tr")(A rho_s)hat(rho)_s=A$，其张量积版本同样成立。Clifford 可制备态均为稳定子态；$W_2$ 是稳定子态，而 $n>=3$ 时 $W_n$ 的 Pauli 稳定子仅有 $I$ 与 $-Z^(times.o n)$，故它既非稳定子态，也非 Clifford 可制备态。

近似块编码由 $norm(A-alpha U_(a_0,a_0))_2<=epsilon$ 定义，稀疏预言机给出精确编码。量子信号处理在相应奇偶约束下以相位序列实现矩阵 $mat(delim: "(", p(t), -q(t)sqrt(1-t^2); overline(q)(t)sqrt(1-t^2), overline(p)(t))$。参数化电路的期望只依赖过去光锥中的参数，并满足 $abs(partial_i f_k(theta))<=2N_i$。正、负控制 $X$ 门以及量子位形的 SUM、DFT 均为酉算子；$k$ 位行波进位加法器正确存储 $(a+b) mod 2^k$，其 Toffoli 门数和 CX 门数分别为 $3k-2$ 与 $2k-1$。单热子空间在块局部算子下不变，完全图 XY 混合器保持该空间，其匹配分层的 Trotter 乘积按算子范数收敛。
