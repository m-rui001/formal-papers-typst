== 局部环的结构与局部上同调

设 $R$ 为交换局部环，记其极大理想、剩余域、余切空间与切空间分别为 $m_R$、$kappa(R)$、$c_R=m_R/m_R^2$ 与 $T_R=op("Hom")_(kappa(R))(c_R,kappa(R))$。局部同态函子地诱导余切映射；若有剩余域的截面，切空间同构于从 $R$ 到 $kappa(R)$ 的导子空间。

对结合含幺环，局部性等价于存在唯一极大左理想；此时 Jacobson 根为非单位元集，根商为除环，而局部环之间的同态为局部同态当且仅当它把根映入根。半局部性等价于根商半单，也等价于根商左或右阿廷；交换情形则等价于极大理想有限。有限链环是根为主左理想的有限局部环，其左右理想均为根的幂，并且是拟 Frobenius 环。简单环的左右奇异理想均为零；其左正则模含一致左理想时即为左 Goldie 环。半幂环要求每个不含于根的右理想含非零幂等元，有界幂零指数的简单半幂环必半单。漂白环要求对单位 $a$ 与根元 $b$，加法映射 $x arrow.r a x-x b$ 与 $x arrow.r b x-x a$ 均满射；剩余除环为 $bb(F)_2$ 的漂白局部环保证上三角矩阵有强 $J$-清洁分解。

#theorem[局部满射判别][设 $f:R arrow.r S$ 为交换局部环的局部同态，且 $S$ 为有限生成的 $R$-模。则 $f$ 满射当且仅当其剩余域映射与余切映射均满射。若 $m_S$ 有限生成，则 $m_R S=m_S$ 当且仅当余切空间沿剩余域扩张所得的映射满射。]
#proof[对相应余核应用不需 Noetherian 假设的 Nakayama 引理；极大理想有限生成时，再对 $m_S/(m_R S)$ 作同一论证。]

称局部代数 $R arrow.r S$ 支配 $R$，若结构映射单射且为局部同态；这等价于 $m_S inter R=m_R$。局部子环的有向并仍为局部子环，并给出支配偏序中的最小上界。若支配且 $R$ 的极大理想进拓扑由 $S$ 诱导，则称 $R$ 为 $S$ 的 Krull 子空间；等价地，对每个 $n$ 存在 $k$ 使 $m_S^k inter R subset.eq m_R^n$。

#theorem[Krull 子空间与完备化][设 $R arrow.r S$ 为 Noetherian 局部环之间的局部代数。则 $R$ 是 $S$ 的 Krull 子空间，当且仅当诱导的极大理想进完备化同态为单射。]
#proof[Chevalley 定理表明交为零的递降理想链在极大理想幂中余终；结合完备化的分离性即可得到两种条件等价。]

称局部环解析不可约或解析约化，若其极大理想进完备化分别为整环或约化环；解析不可约蕴含解析约化。等特征是指环与其剩余域特征相同。

#theorem[Cohen 结构定理][每个完备 Noetherian 等特征局部环均有剩余映射的截面，并作为剩余域代数同构于剩余域上 $e$ 个变量的形式幂级数环的商，其中 $e$ 为余切空间维数。若该环正则且维数为 $d$，则它同构于剩余域上 $d$ 个变量的形式幂级数环。]
#proof[先构造系数域，再提升余切空间的一组基；Noetherian 局部环中理想在进拓扑下闭，完备性遂给出所需商表示，正则情形再由维数比较得到。]

维数至多一的解析约化 Noetherian 局部环具有模有限整闭包；该整闭包为 Noetherian、约化、半局部环，在其极大理想处的局部化为离散赋值环，并存在含于整闭包的典范分式理想以及导子与典范理想的长度对偶。若 Noetherian 局部整环的支配扩张中，小环解析不可约、相对超越次数有限，且小环维数加相对超越次数等于大环维数加剩余超越次数，则小环是 Krull 子空间。

对理想 $I$ 与 $R$-模 $M$，令 $Gamma_I(M)=lr(\{ m in M | exists n, I^n m=0 \})$，并以右导函子定义 $H_I^i(M)$。其零次等于 $Gamma_I(M)$，正次数在内射模上消失；Noetherian 情形有 $H_I^(i+1)(M) tilde.eq H_I^(i+1)(M/Gamma_I(M))$。理想变换定义为 $D_I(M)=op("colim")_n op("Hom")_R(I^n,M)$。自然映射 $M arrow.r D_I(M)$ 的核为 $Gamma_I(M)$，且有正合列 $0 arrow.r Gamma_I(M) arrow.r M arrow.r D_I(M) arrow.r H_I^1(M) arrow.r 0$；对 $x in I$，局部化映射 $M_x arrow.r (D_I(M))_x$ 为同构。若 $x$ 为非零因子，则 $D_((x))(M)$ 同构于 $M_x$。这些结论由内射分解与直接极限得到。

称 $R$ 对 $f$ 有有界幂挠，若存在 $k_0$，使每个 $f^n$-挠子模均包含于 $f^(k_0)$-挠子模；Noetherian 环满足此条件。

#theorem[主理想局部上同调][对任意交换环，$H_((f))^0(M) tilde.eq op("ker")(M arrow.r M_f)$，且自然映射 $H_((f))^1(M) arrow.r.hook op("coker")(M arrow.r M_f)$ 为单射。若 $R$ 对 $f$ 有有界幂挠，则 $0 arrow.r H_((f))^0(M) arrow.r M arrow.r M_f arrow.r H_((f))^1(M) arrow.r 0$ 为正合列，并且 $H_((f))^(i+2)(M)=0$。]
#proof[对 $R/(f^n)$ 的显式投射分解作拼接；有界幂挠使局部化余核稳定，从而得到一次上同调的识别及高次消失。]

设 $J$ 为有限线性有序集，$f:J arrow.r R$。对 $p$ 元子集 $S$ 令 $f_S=product_(j in S) f_j$，$p$ 次链为 $cal(C)^p(f;M)=product_(S in cal(P)_p(J)) M_(f_S)$，边界由交替限制给出。它在零次等于 $Gamma_((f_j))(M)$，在 $abs(J)$ 次以上消失，并把短正合列变为长正合列。

#theorem[Grothendieck–Čech 比较][若 $R$ 为 Noetherian 环，且 $I$ 与 $(f_j)$ 有相同根，则有自然同构 $H_I^i(M) tilde.eq cal(H)^i(f;M)$；Noetherian 环上的内射模对 Čech 复形消没。]
#proof[按生成元个数归纳，使用短正合列 $0 arrow.r cal(C)^bullet(f';M_(f_r)) arrow.r cal(C)^bullet(f;M) arrow.r cal(C)^bullet(f';M) arrow.r 0$；局部化保持内射性，故 Čech 复形对内射模消没，再由泛 $delta$-函子性质得到比较。]

#theorem[平坦基变换][设 $R,S$ 为 Noetherian 交换环，$S$ 为平坦 $R$-代数。则有自然 $S$-线性同构 $S ⊗_R H_I^i(M) tilde.eq H_(I S)^i(S ⊗_R M)$。若 $S$ 忠实平坦，则基变换后的上同调非零当且仅当原上同调非零，且零化子可沿结构映射收缩。]
#proof[张量与局部化交换，平坦性保持核与余核；先对 Čech 复形比较，再用 Grothendieck–Čech 同构。]

例如 $H_((2))^1(bb(Z)) tilde.eq bb(Z)[1/2]/bb(Z)$ 非零，而 $bb(Q) ⊗_(bb(Z)) H_((2))^1(bb(Z))=0$，说明平坦性本身不能检测消失。
