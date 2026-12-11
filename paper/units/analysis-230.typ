== 非阿贝尔 Radon 变换与非紧性测度

设 $E$ 为实赋范空间，$A : E times E -> M_n(bb(R))$ 为矩阵势。沿定向射线 $tau |-> x + tau xi$ 由 Dyson 级数定义传播子 $T_(A,x,xi)(t,s)$，它满足 $partial_t T = A(x+t xi, xi) T$、Volterra 积分方程与乘法上闭链律 $T(t,r) T(r,s) = T(t,s)$，故 $T(t,s)^(-1) = T(s,t)$；此外有平移协变性与 Grönwall 型范数界。记入射基本矩阵 $Sigma_A(x,xi) = lim_(s_0 -> -infinity) T_(A,x,xi)(0,s_0)$，并定义非阿贝尔 Radon 变换
$ S(A)(x,xi) = lim_(s -> infinity) Sigma_A(x+s xi, xi) . $
势沿射线紧支时，$S(A)(x,xi)$ 就是传播子在有限区间两端的值；反对称势的传播子恒为特殊正交矩阵。把势扩充为分块上三角矩阵 $tilde(A)^(f) = mat(delim: "(", A(x,xi), f(x); 0, 0)$，其非阿贝尔 Radon 变换由 $S(A)$ 与矩阵衰减 X 射线变换
$ I_A(f)(x,xi) = integral_(-infinity)^(infinity) Sigma_A(x+tau xi,xi)^(-1) f(x+tau xi) dif tau $
显式给出。

在平面情形 $E = bb(R)^2$，取连接加 Higgs 势 $A(x,xi) = xi_1 A_1(x) + xi_2 A_2(x) + A_0(x)$。若光滑映射 $g : bb(R)^2 -> "GL"_n(bb(R))$ 在某球外恒为 $I_n$，并满足
$ B(x,xi) = g(x) A(x,xi) g(x)^(-1) + ((xi dot nabla_x) g(x)) g(x)^(-1) , $
则称 $g$ 为从 $(A_1,A_2,A_0)$ 到 $(B_1,B_2,B_0)$ 的交织规范变换。此时 $Sigma_B(x,xi) = g(x) Sigma_A(x,xi)$，故非阿贝尔 Radon 变换在规范变换下不变，而 $g$ 可由 $Sigma_B Sigma_A^(-1)$ 重构，在紧支三元组之间唯一。

#theorem[平面非阿贝尔 Radon 变换的唯一性][对任意阶数 $n$，两个光滑紧支的平面三元组在 $bb(R)^2 times bb(S)^1$ 上具有相同的非阿贝尔 Radon 变换，当且仅当它们平面规范等价。]
#proof[充分性即规范不变性。必要性沿各方向求解传输方程，由散射数据构造规范变换，并验证其光滑性与唯一性。]

纯 Higgs 势的规范变换必满足 $D g = 0$，故散射数据相同当且仅当 $A_0 = B_0$；矩阵衰减 X 射线变换在光滑紧支向量源上单射。

#definition[非紧性测度][设 $X$ 为伪度量空间，$Q subset X$ 为有界集。以 $chi(Q)$ 记使 $Q$ 具有有限 $epsilon$-网的正半径的下确界，$alpha(Q)$ 记覆盖 $Q$ 的有限个集合的直径下确界，$beta(Q)$ 记 $Q$ 中两两距离至少为 $r$ 的无限序列所给出的 $r$ 的上确界，$nu(Q)$ 记使 $Q$ 具有可数闭 $epsilon$-网的正半径下确界；依次称为 Hausdorff、Kuratowski、Istrăţescu 非紧性测度与不可分性测度。]

它们满足 $chi(Q) <= beta(Q) <= alpha(Q) <= 2 chi(Q)$。$chi(Q) = 0$ 当且仅当 $Q$ 全有界，$X$ 完备时等价于闭包紧；$chi$ 对取闭包与取凸包不变，对有限并取最大值，在 $K$-Lipschitz 映射下不超过 $K$ 倍。无限维赋范空间中 $chi(Q + t overline(B)) = chi(Q) + t$，半径 $r$ 的球面满足 $chi = r$。另有 $nu(Q) <= chi(Q)$，且 $nu(Q) = 0$ 当且仅当 $Q$ 可分；$ell^1$ 的闭单位球 $nu = 0$ 而 $chi = 1$。

弱非紧性测度借助双对偶定义：$omega(A)$ 是 $A$ 在双对偶中的弱星闭包到典则像的定向 Hausdorff 距离，$op("wk")(A)$ 是 $A$ 中序列的弱星聚点集到典则像的集合间下确界距离的上确界。

#theorem[弱非紧性测度的比较][对实或复赋范空间的有界集 $A$，有 $op("wk")(A) <= omega(A) <= 2 op("wk")(A)$。在 Banach 空间中，$omega(A) = 0$ 当且仅当 $A$ 相对弱紧；若空间非自反，则闭单位球上 $omega = op("wk") = 1$，空间自反时二者均为零。]
#proof[聚点集包含于闭包给出第一个不等式；对角选取并估计定向 Hausdorff 距离给出第二个。零值刻画由弱紧性与弱星紧性的对应得到，单位球的情形再用零一择一性。]

设 $(p_i)_(i in I)$ 为 $E$ 上定向的赋范半范数族，即 $norm(x) = op("sup")_i p_i(x)$。集合 $A$ 称为等赋范的，若对每个 $epsilon > 0$ 存在 $k$ 使 $norm(x) <= epsilon + p_k(x)$ 对所有 $x in A$ 成立。若每个 $p_i$ 都能从有界序列中抽出 Cauchy 子列，则 $A$ 全有界当且仅当 $A$ 有界且 $A - A$ 等赋范，$E$ 完备时等价于闭包紧。坐标半范数族给出 $ell^1$、$c_0$ 中相对紧性的尾消失刻画，以及 $ell^infinity(K)$ 与有界连续函数空间中的点态有界加振幅一致小刻画。

在 $ell^p(bb(N), bb(R))$（$1 <= p < infinity$）中，逐点有界序列可由对角法抽取收敛子列，Brezis–Lieb 恒等式给出范数分解，且 $beta(Q) <= 2^(1/p) chi(Q)$ 在有界 $alpha$-极小集上取等号。Goebel–Sękowski 模
$ Delta_(E,phi)(epsilon) = op("inf") lr(\{ 1 - op("dist")(0, op("conv") A) | A subset overline(B)_E, phi(A) > epsilon \}) $
满足 $delta_E <= Delta_(E,alpha) <= Delta_(E,beta) <= Delta_(E,chi)$，$delta_E$ 为 Clarkson 凸性模；在 $ell^p$（$1 < p < infinity$）上三模均有精确闭式。Bothe 归约给出 $Q$ 中的序列 $u$ 使 $chi(Q) <= 2 chi(lr(\{ u_n : n in bb(N) \}))$。

#proposition[等度连续族的非紧性][设 $Phi$ 为 $C([a,b], E)$ 中的有界等度连续族，$a <= b$。则 $chi(Phi) = op("sup")_(t in [a,b]) chi(Phi(t))$，且上确界可取到，$t |-> chi(Phi(t))$ 连续；对 $t in [a,b]$，
$ chi lr(\{ integral_a^t f(s) dif s : f in Phi \}) <= integral_a^t chi lr(\{ f(s) : f in Phi \}) dif s . $
右端为点态非紧性测度的 Bochner 积分，一般 Banach 空间上需带因子 $2$。]
#proof[等度连续性把各截面的有限网提升为函数族的有限网，得到逐点公式；积分不等式先对简单函数用凸包不变性，再取极限。]

单位指示函数给出 $alpha = 1$ 而 $chi = 1/2$。完备伪度量空间中，非空有界闭集的递降列若 $chi$ 趋于零，则其交非空且紧。对非空有界闭凸集 $C$ 与自映射 $f$，令 $C_0 = C$，$C_(n+1) = overline(op("conv") f(C_n))$。

#theorem[Darbo 不动点定理][设 $C$ 为实 Banach 空间的非空有界闭凸集，$f : C -> C$ 连续。若对 $C$ 的任意子集 $B$ 有 $chi(f(B)) <= k chi(B)$，其中 $0 <= k < 1$，则 $f$ 在 $C$ 中有不动点。]
#proof[由凸包不变性，$chi(C_(n+1)) = chi(f(C_n)) <= k^(n+1) chi(C_n)$，故 $chi(C_n) -> 0$。嵌套交定理给出非空紧凸的 $f$-不变集，再在紧集上应用不动点定理。]

若存在 $n_0 >= 1$、$0 <= p < 1$，使每个非空闭凸子集 $B subset C$ 满足 $chi(C_(n_0)(B)) <= p chi(B)$，亦有不动点。$k < 1$ 不可放宽：$c_0$ 闭单位球上的 Kakutani 位移是无不动点的连续 $1$-集压缩自映射。

对有界线性算子 $L$，令 $chi(L) = chi(L(overline(B)_E))$；值域完备时，$chi(L) = 0$ 当且仅当 $L$ 紧。若强连续半群 $S$ 对所有 $t >= 0$ 满足 $chi(S(t)) <= M e^(omega t)$，则称 $(omega, M)$ 为本质增长界，并令 $omega_(upright("ess"))(S)$ 为一切此类 $omega$ 的下确界；半群在某个时刻为紧算子时取 $-infinity$。

#theorem[紧扰动下的本质增长界][设 $S, T$ 为 Banach 空间上的强连续半群。若 $B$ 为紧算子，且 $T$ 的生成元是 $S$ 的生成元与 $B$ 之和，则 $omega_(upright("ess"))(T) = omega_(upright("ess"))(S)$。]
#proof[Duhamel 公式表明 $T(t) - S(t)$ 为紧算子，故二者在每个时刻的算子非紧性测度相同，本质增长界随之相同。]
