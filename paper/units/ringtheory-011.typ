== 局部 étale 序的 zeta 函数与 Motzkin 欧几里得函数

#definition[étale 序][设 $Z arrow.r K arrow.r A$ 为交换环的标量塔，且 $A$ 是 $K$ 上的 étale 代数。若 $Z$-子代数 $S subset A$ 是 $A$ 中的 $Z$-序，则称它为 étale $Z$-序；这等价于 $S$ 是通常的 $Z$-序且 $A$ 对 $K$ 为 étale。]

若 $cal(O)_A$ 是 $S$ 在 $A$ 中的整闭包，则满足 $S subset.eq R subset.eq cal(O)_A$ 的子代数 $R$ 称为上序。当 $Z$ 为诺特环时，两个 $Z$-序之间的上序仍是 $Z$-序。导子
$ frak(f)(S,cal(O))=lr(\{a in cal(O) | forall b in cal(O), a b in S\}) $
是 $cal(O)$ 中包含于 $S$ 的最大理想。若素理想 $frak(P)$ 不含导子且位于 $S$ 的素理想 $frak(p)$ 之上，则包含映射诱导环同构 $S_(frak(p)) tilde.eq cal(O)_(frak(P))$；若理想 $J$ 与导子互素，则 $S/(J inter S) tilde.eq cal(O)/J$。正则分式 $S$-理想是含有 $A$ 的单位且可由某个单位乘入 $S$ 的 $S$-子模；这类理想对乘法和子模商封闭。其左序的底层模是自商 $I/I$；若 $Z$ 是具有分式域 $K$ 的诺特环，则满 $Z$-格点的左序仍为 $Z$-序。

现设 $K$ 为非阿基米德局部域，$q=abs(kappa_K)$，并令 $(L_i)_(i in iota)$ 为有限族局部域扩张。记
$ cal(O)_L = product_(i in iota) cal(O)_(L_i) $，
它是 $cal(O)_K$ 在 $product_i L_i$ 中的整闭包。每个 $cal(O)_L$-稳定的满 $cal(O)_K$-格点均由一个可逆元生成。关于非退化双线性型，夹在两个满格点之间的格点商与其对偶商同构；相对指数满足 Chasles 加法与对偶公式。$Lambda$-格点的同伦类只有有限多个。在自对偶配对下，各同伦纤维的 zeta 函数由有理 Laurent 多项式给出。对有限指数子模定义
$ zeta_(Lambda,M)(s)=sum_(J subset.eq M, abs(M/J)<infinity) abs(M/J)^(-s) $，
理想情形取 $M=Lambda$。

对局部域扩张 $F/K$，记剩余次数为 $f$，$F$ 的剩余域基数为 $Q=q^f$。在 $cal(O)_F/frak(m)_F^D$ 上定义截断赋值 $v_(F,D)(z)=op("min")(v_F(a),D)$，其中 $a$ 是任意代表元；当 $m<D$ 时，赋值壳的基数为 $(Q-1)Q^(D-1-m)$。有限 Tate 核是相应的整系数多项式值函数 $K_(F/K,D)$，其次数不超过 $f D$，并满足
$ sum_(z in frak(m)_F^t/frak(m)_F^D) K_(F/K,D)(z)(X)=(Q-1)Q^(D-1)X^(f t) $。
在非零剩余类
$ cal(C)_(F,D)(z)=lr(\{w in cal(O)_F | w!=0, w+frak(m)_F^D=z\}) $
中，主单位群 $U_F^(D)=1+frak(m)_F^D$ 的轨道由同余 $w_2-w_1 in frak(m)_F^(D+v_F(w_1))$ 刻画，且当 $op("Re")(s)>0$ 时
$ (1-q^(-f s)) sum_(w in cal(C)_(F,D)(z)/U_F^(D)) Q^(-v_F(w)s)=K_(F/K,D)(z)(q^(-s)) $。
本原加性特征总是存在，并检测模 $frak(m)_F^D$ 的理想；其离散 Fourier 变换给出核多项式的对偶恒等式。这些公式由赋值壳计数、轨道上的几何级数及 Fourier 反演得到。

若 $Lambda=cal(O)_K[delta]$ 张成 $product_i L_i$，则顶幂坐标泛函给出的配对使 $Lambda$ 自对偶，并使 $cal(O)_L$ 的对偶等于导子 $frak(f)(Lambda,cal(O)_L)$。若 $abs(cal(O)_L/Lambda)=q^n$，则 $Lambda$ 与导子的指数等于 $cal(O)_L$ 与 $Lambda$ 的指数，而导子在 $cal(O)_L$ 中的指数为 $q^(2n)$。

#theorem[单生成序 zeta 函数的有理性与函数方程][在上述记号下，设 $Lambda=cal(O)_K[delta] subset cal(O)_L$ 张成 $product_i L_i$，且 $abs(cal(O)_L/Lambda)=q^n$。令
$ Delta_(L/K)(s)=product_(i in iota)(1-q^(-f_i s)) $。
则 $zeta_Lambda(s)$ 在 $op("Re")(s)>0$ 时绝对收敛，并存在唯一的 $P_Lambda in bb(Z)[X]$ 使
$ Delta_(L/K)(s)zeta_Lambda(s)=P_Lambda(q^(-s)) $。
此外 $P_Lambda(0)=1$，$op("deg")P_Lambda=2n$，其系数具有 $q$-幂倒数对称性；对任意域中的非零 $q,x$，有
$ (q x^2)^n P_Lambda((q x)^(-1))=P_Lambda(x) $。
令 $Xi_(Lambda,n)(s)=q^(n s)Delta_(L/K)(s)zeta_Lambda(s)$，则其亚纯延拓满足 $Xi_(Lambda,n)(s)=Xi_(Lambda,n)(1-s)$。]

#proof[乘积序的整闭包刻画和稳定格点的单位生成把局部计数化为有限个同伦纤维；相对指数的加法与对偶给出 Laurent 有理性。单生成序的顶坐标自对偶把最大序的对偶识别为导子，再由指数公式得到整数多项式及其倒数对称性。]

设 $R$ 为交换环。函数 $f:R->bb(N)$ 称为欧几里得函数，如果对任意非零 $a,b in R$，存在 $q,r in R$ 使 $a=q b+r$，且 $r=0$ 或 $f(r)<f(b)$。乘法归一化在无零因子环上仍为欧几里得函数。

#definition[Motzkin 滤过][令 $A_0=\{0\}$，并递归定义
$ A_(n+1)=lr(\{b in R | b=0 or forall a in R, exists q in R, exists r in A_n, a=q b+r\}) $。
若 $R$ 存在欧几里得函数，则令 $phi_R(x)$ 为所有欧几里得函数在 $x$ 处取值的下确界。]

该滤过单调，并在环同构、单位乘法与取负下保持；第一层恰由零元和单位组成。

#theorem[Motzkin 滤过与最小欧几里得函数][交换环 $R$ 存在欧几里得函数，当且仅当 $union.big_(n in bb(N))A_n=R$。此时 $phi_R$ 本身是欧几里得函数。对非零 $b$，$phi_R(b)=0$ 当且仅当 $b in R^times$；对每个 $n$，
$ lr(\{x in R | phi_R(x)<=n\})=A_(n+1) $，
从而 $phi_R(x)=op("inf")\{n in bb(N) | x in A_(n+1)\}$。其递推刻画是：$phi_R(b)<=n$ 当且仅当任意 $a$ 均可除以 $b$，余数为零或满足 $phi_R(r)<n$。若 $R$ 无零因子，则对非零 $a,b$ 及非单位 $b$，有 $phi_R(a)<phi_R(a b)$。]

#proof[由欧几里得函数的值作归纳可得 $x in A_(f(x)+1)$；反之，首次进入滤过的层数直接给出带余除法。极小性随后识别各子水平集，而零层由单位刻画；无零因子情形中的严格增长由除数下降得到。]

作为例子，取 $R=bb(Z)[i]$。令
$ B_n=lr(\{sum_(j=0)^n v_j(1+i)^j | v_j in \{0,1,-1,i,-i\}\}) $。
八边形半径满足 $w_(2k)=2^(k+1)+2^k$ 与 $w_(2k+1)=2^(k+2)$；由 $ell_infinity$、$ell_1$ 范数界定义相应的雪花层 $S_n$ 和 doily 层 $D_n$。Graves 分解给出
$ B_n without \{0\}=union.sq.big_(j=0)^floor(n/2)2^j S_(n-2j)=union.sq.big_(j=0)^n(1+i)^j D_(n-j) $。
余数包含与除数下降分别给出两个相反包含，故 Lenstra 滤过定理为 $A_(n+1)=B_n$。因此
$ phi_R(z)=op("inf")\{n in bb(N) | z in B_n\} $；
特别地，$phi_R(5)=3$，$phi_R(90+44i)=11$。
