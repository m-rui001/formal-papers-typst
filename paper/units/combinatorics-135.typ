== 周期整铺砌的掩模多项式与分圆判别

设 $M$ 为正整数，记 $G = bb(Z)/M bb(Z)$，并以 $upright("val")(x) in {0, dots, M-1}$ 表示 $x$ 的标准代表。整铺砌的代数方法把有限集与整数赋权的多重集都编码成多项式，再把铺砌条件翻译成分圆多项式的整除条件；平移、卷积与取子群等结构则由掩模多项式的乘法、代入以及模 $X^M - 1$ 的同余反映。

#definition[掩模多项式与循环铺砌][整数赋权函数 $w : G -> bb(Z)$ 的掩模多项式定义为 $W(X) = sum_(x in G) w(x) X^(upright("val")(x)) in bb(Z)[X]$；有限集 $A subset G$ 的掩模多项式是 $A(X) = sum_(a in A) X^(upright("val")(a))$。循环卷积 $(w_1 * w_2)(x) = sum_(y in G) w_1(x - y) w_2(y)$ 的掩模多项式与 $W_1(X) W_2(X)$ 模 $X^M - 1$ 同余。若加法 $(a, b) mapsto a + b$ 是 $A times B$ 到 $G$ 的双射，则称 $A$ 与 $B$ 构成 $G$ 的循环铺砌，记作 $A ⊕ B = G$。]

记 $Phi_s(X)$ 为第 $s$ 个分圆多项式。设 $p$ 为素数且 $p^alpha divides M$，则 $Phi_(p^alpha)(X) divides A(X)$ 当且仅当 $A$ 在每个 $p^alpha$-平面 $Pi(x, p^alpha) = {x + p^alpha y : y in G}$ 上均匀分布，即对一切 $x$ 有 $p abs(A inter Pi(x, p^alpha)) = abs(A inter Pi(x, p^(alpha - 1)))$。平面、直线与网格都可以用主中国剩余定理给出的阵列坐标 $pi_p(x)$ 及其 $p$ 进数位来刻画，赋权函数也有相应的带权版本。

#theorem[循环铺砌的分圆刻画][设 $M != 0$。则 $A ⊕ B = G$ 当且仅当 $abs(A) abs(B) = M$，且对每个满足 $s divides M$、$s != 1$ 的 $s$ 都有 $Phi_s(X) divides A(X) B(X)$。特别地，此时对每个这样的 $s$，$Phi_s(X)$ 整除 $A(X)$ 或整除 $B(X)$，并且没有素数幂分圆多项式同时整除二者。]

#proof[在 $M$ 次单位根上取值：铺砌条件等价于 $A(X) B(X)$ 在每个非平凡单位根处消失，再由 $Phi_s$ 的不可约性与 $A(1) B(1) = M$ 推出整除关系在两个因子之间的归属。]

#definition[Coven–Meyerowitz 条件][令 $S_A$ 为满足 $s divides M$、$s$ 为素数幂且 $Phi_s(X) divides A(X)$ 的 $s$ 所成的集合。称 $A$ 满足计数条件 (T1)，若 $abs(A) = product_(s in S_A) Phi_s(1)$；称 $A$ 满足组合条件 (T2)，若对每个非空的两两互素的子集 $S subset S_A$，都有 $Phi_(product_(s in S) s)(X) divides A(X)$。]

借助主剩余类分解，可以由谱 $S_A$ 构造标准集 $A^flat subset G$：它的元素在 $p$ 方向上只允许那些使 $p^alpha in S_A$ 的数位非零。标准集保持 $S_A$ 与基数不变，其掩模多项式模 $X^M - 1$ 是若干纤维多项式的乘积，并且总是满足 (T1)。

#theorem[Coven–Meyerowitz 定理][循环铺砌 $A ⊕ B = G$ 中的 $A$ 必满足 (T1)；若 $abs(A)$ 至多有一个素因子，则 $A$ 还满足 (T2)。反之，若 $A$ 同时满足 (T1) 与 (T2)，则 $A$ 与由补谱构造的标准集 $B^flat$ 构成 $G$ 的循环铺砌。]

#proof[必要性由分圆刻画以及 $Phi_s(1) = p$（$s$ 为 $p$ 的幂）计数得到；充分性先把 $A$ 换成标准集 $A^flat$，用除子集与盒乘积判据验证 $A^flat ⊕ B^flat = G$，再由 (T2) 的替换判据回到原来的 $A$。]

整铺砌还带有一个与分圆方法互补的 Fourier 理论。对 $N divides M$，在 $N$-盒上定义内积 $chevron.l u, v chevron.r_N = sum_(m divides N) frac(u_m v_m, phi(N/m))$，并令 $cal(E)_d(P) = sum_(zeta in mu_d^*) abs(P(zeta))^2$ 为本原 $d$ 次根处的分圆能量；$cal(E)_d(P) = 0$ 当且仅当 $Phi_d(X) divides P(X)$。由此得到以盒内积取值恒为 $1$ 表述的铺砌判据，其证明依赖精确最大公因数层的 Ramanujan 和正交性。

#theorem[Sands 除子排斥定理][设 $M != 0$，$A, B subset G$。则 $A ⊕ B = G$ 当且仅当 $abs(A) abs(B) = M$ 且 $op("Div")(A) inter op("Div")(B) = {M}$，其中 $op("Div")(A) = { op("gcd")(upright("val")(a - a'), M) : a, a' in A }$。]

#proof[盒张成空间上的双线性恒等式把内积化为两个盒的求和之积，于是铺砌迫使两个除子集只交于 $M$；反方向则由计数与除子集的乘积结构恢复卷积条件。]

#corollary[两素数情形][若 $M$ 至多有两个不同的素因子，则任何循环铺砌 $A ⊕ B = G$ 的两个因子都满足 (T2)；更一般地，只要 $op("gcd")(abs(A), abs(B))$ 至多有两个不同的素因子，结论仍然成立。]

这一结论借助子群约化：若 $A$ 落在乘以 $p$ 的像子群中，则 $A$ 的收缩与 $B$ 的每个模 $p$ 陪集切片在 $bb(Z)/(M/p)bb(Z)$ 中仍构成铺砌，并且 (T2) 在收缩下不变；配合 Tijdeman 的伸缩定理（与 $abs(A)$ 互素的整数倍乘保持铺砌与 $S_A$），可把一般情形约化到两个素数的情形。

循环铺砌与整数直线上的平移铺砌可以互相转换：$A ⊕ B = G$ 提升为 $tilde(A) ⊕ T = bb(Z)$，其中 $T$ 是 $B$ 的 $M$-周期延拓，其基本周期等于 $M$ 除以 $B$ 的平移稳定子的大小。反过来，Newman 定理断言有限集 $A subset bb(Z)$ 的任何平移铺砌 $A ⊕ T = bb(Z)$ 都是周期的，而且 $A$ 的掩模多项式的每个素数幂分圆因子都整除 $T$ 的基本周期。于是整数上的 (T1)、(T2) 与循环版本相互对应：平移铺砌的砖必满足 (T1)，(T1) 与 (T2) 合起来保证存在周期补集，而 $abs(A)$ 至多有两个素因子时 (T2) 无条件成立。例如 $M = 6$ 时，${0, 3}$ 与 ${0, 1, 2}$ 构成循环铺砌并满足两个条件，而 ${0, 2}$ 不满足 (T1)，因而不能铺砌 $G$。

平面情形则呈现出另一种可计算性图景。对有限支撑的整数核 $f$ 与格点周期的目标 $g$，卷积方程 $f * a = g$ 在 $bb(Z)^2$ 上的解的存在性由 Wang 紧致性定理化为任意有限窗口的可满足性；无解实例是半可判定的，而若每个可解实例都有周期解，则可解性可以判定。
