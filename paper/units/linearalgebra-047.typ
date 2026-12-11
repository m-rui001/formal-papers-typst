== 四元数矩阵的表示、谱理论与标准形

记 $bb(H)$ 为实四元数除环，$overline(q)$ 与 $abs(q)^2=q o v e r l i n e(q)$ 分别表示共轭与约化范数平方；$Q^*$ 表示共轭转置。

#definition[坐标表示][每个四元数唯一写成 $q=z+w u p r i g h t("j")$，其中 $z,w in bb(C)$。若 $Q^(1),Q^(2)$ 是四元数矩阵 $Q$ 的两个右复坐标矩阵，$Q_1,Q_2,Q_3,Q_4$ 是其四个实坐标矩阵，则
$ chi_(m,n)(Q)=mat(delim: "(", Q^(1), Q^(2); -overline(Q^(2)), overline(Q^(1))) $
称为复伴随表示，而
$ Phi_R(Q)=mat(delim: "(", Q_1, -Q_2, -Q_3, -Q_4; Q_2, Q_1, -Q_4, Q_3; Q_3, Q_4, Q_1, -Q_2; Q_4, -Q_3, Q_2, Q_1) $
是四维块实表示。列向量按 $Phi_n(x)=(c_1(x),-overline(c_2(x)))$ 展开，并记
$ J_n=mat(delim: "(", 0, I_n; -I_n, 0). $
]

复向量空间 $V$ 上的四元数结构是满足 $cal(J)(cal(J)v)=-v$ 的共轭线性算子 $cal(J)$。Hermitian 型 $H$ 称为与 $cal(J)$ 相容，若 $H(cal(J)v,cal(J)w)=overline(H(v,w))$；此时令 $Omega(v,w)=H(cal(J)v,w)$。对 $A in M_n(bb(H))$，左、右特征对分别满足 $A x=mu x$ 与 $A y=y mu$，向量均非零，其谱记作 $sigma_L(A)$、$sigma_R(A)$。酉矩阵满足 $U^*U=UU^*=I$。规定 $q>=0$ 当且仅当 $q$ 是非负实数；正半定矩阵是使所有 $x^*H x>=0$ 的 Hermitian 矩阵。再定义
$ op("Sdet")(Q)=op("Re")(op("det")_(bb(C))chi_(n,n)(Q)), quad op("det")_D(Q)=sqrt(op("Sdet")(Q)). $

#lemma[基本表示与偶维性][$chi_(m,n)$ 与 $Phi_R$ 均为线性嵌入；方阵情形下保持乘法，$chi$ 保持共轭转置，而实数情形下 $Phi_R$ 把共轭转置送到转置。复块矩阵 $M$ 位于 $chi_(m,n)$ 的像中，当且仅当
$ M J_n=J_m overline(M). $
实表示的像由四元数左乘块关系刻画。Chevalley 的紧致辛群同构给出
$ op("U")_n(bb(H)) tilde.eq op("U")(2n,bb(C)) inter op("Sp")(2n,bb(C)). $
此外，
$ norm(chi_(m,n)(Q))_F^2=2thin norm(Q)_F^2, quad norm(Phi_R(Q))_F^2=4thin norm(Q)_F^2, quad norm(chi_(m,n)(A))_2=norm(A)_2, $
且 $op("rank")_(bb(R))Phi_R(Q)=4op("rank")_(bb(H))Q$。若有限维复空间 $V$ 带有四元数结构，则存在正定相容 Hermitian 型，相应的 $Omega$ 是非退化交替型；每个非零 $v$ 与 $cal(J)v$ 复线性无关，不存在 $cal(J)$-不变复直线，故 $op("dim")_(bb(C))V$ 为偶数，$op("dim")_(bb(R))V$ 被 $4$ 整除。若复线性算子 $f$ 与 $cal(J)$ 交换，则其特征多项式在逐项共轭下不变，$op("det")f$ 是非负实数，并在 $f$ 可逆时为正数。]

#theorem[谱分解、奇异值与 Study 行列式][每个 Hermitian 矩阵可酉对角化为实对角矩阵；每个斜 Hermitian 矩阵可酉对角化，其对角元为 $s_r upright("i")$，其中 $s_r>=0$。每个矩形四元数矩阵都有分解
$ A=U Sigma V^*, $
其中 $U,V$ 为四元数酉矩阵，$Sigma$ 为非负实数的矩形对角矩阵，且奇异值按非增序排列。复伴随矩阵的奇异值成对出现，每个四元数奇异值对应一对。正半定矩阵恰可写成 $B^*B$，并具有 Hermitian 正半定平方根。对任意方阵 $Q$，复行列式 $op("det")chi_(n,n)(Q)$ 为实数，且
$ 0<=op("Sdet")(Q), quad op("Sdet")(P Q)=op("Sdet")(P)op("Sdet")(Q), quad op("Sdet")(Q^*)=op("Sdet")(Q). $
若 $Q=mat(delim: "(", A, B; C, D)$ 且 $A$ 可逆，则
$ op("Sdet")(Q)=op("Sdet")(A)op("Sdet")(D-C A^(-1)B). $
矩阵 $Q$ 可逆当且仅当 $op("Sdet")(Q)>0$；酉矩阵的 Study 行列式为 $1$，并且 $op("det")Phi_R(Q)=op("Sdet")(Q)^2$。]

#proof[将复谱定理经 $chi$ 与 $Phi_n$ 拉回，并利用四元数酉群在单位球上的传递性归纳；对 $A^*A$ 作同一分解即得奇异值分解。辛现实条件迫使复行列式等于其共轭，分块消元给出 Schur 公式与非负性，乘法性则来自 $chi$ 的代数同态性质。]

#theorem[右谱与 Jordan 标准形][每个非空有限阶四元数方阵都有右特征值，并可取为虚部非负的复数。右谱在一般四元数相似下不变，并对四元数共轭封闭；由二次束定义的代数 $S$ 谱与右谱重合。Wiegmann 定理断言，每个方阵均可由可逆四元数矩阵相似化为嵌入的复块对角 Jordan 矩阵，其特征值位于闭上半平面。另一方面，Wood 定理保证每个非空有限阶方阵的左谱非空，但左谱一般不具有相似不变性。]

#proof[右特征对与 $chi(A)$ 的复特征对相对应，故存在性由复特征多项式得到。Brenner 酉上三角化后，将共轭线性 Jordan 链按 $cal(J)$ 成对即可得到 Wiegmann 标准形；连续右 Gram–Schmidt 收缩则用于排除左谱为空。]

作为推论，实多项式与自然数幂满足右谱映射，可逆矩阵的整数幂亦然；Hermitian 特征值连续依赖于矩阵，并满足 Cauchy 交错。截断奇异值分解给出
$ op("min")_(op("rank")_(bb(H))B<=k) norm(A-B)_F^2=sum_(r=k+1)^(op("min")(m,n))sigma_r^2, $
有谱间隙时截断唯一。四元数 Moore–Penrose 伪逆存在且唯一，可由倒置非零奇异值得到。

在 $bb(H)[bb(R)[epsilon]]$ 上取字典序后，Hermitian 对偶四元数矩阵仍可酉对角化，矩形矩阵仍有奇异值分解；Moore–Penrose 逆存在当且仅当每个非零奇异值的原始部分非零。对分裂四元数，实表示的像由与两个正交右乘算子交换来刻画，伪逆、CUR 分解及 Ben-Israel 迭代由此归约到实矩阵。
