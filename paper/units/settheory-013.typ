== 广义 Baire 空间与 Arsenin–Kunugui 选择定理

#definition[组合概念与基数不变量][
设 $kappa$ 为正则基数并与序数代表等同。记
$ lr([kappa])^{<kappa}=lr(\{x subset.eq kappa | abs(x)<kappa\}), quad lr([kappa])^kappa=lr(\{x subset.eq kappa | abs(x)=kappa\}), quad cal(M)_kappa=lr(\{f:kappa->kappa | f "严格递增"\}), $
并定义
$ f <=_(kappa)^* g arrow.l.r.double abs(lr(\{alpha<kappa | g(alpha)<f(alpha)\}))<kappa, quad a subset.eq_(kappa)^* b arrow.l.r.double abs(a without b)<kappa. $
函数族有界、支配分别是指存在函数最终控制其全体成员、对每个函数都有族中成员最终控制它；大子集族的相应概念经严格递增枚举定义。称 $cal(A) subset.eq lr([kappa])^kappa$ 为 $kappa$-中心族，若每个非空且基数小于 $kappa$ 的子族之交给出基数 $kappa$ 的集合；集合 $b$ 是其 $kappa$-伪交，若 $abs(b)=kappa$ 且对所有 $a in cal(A)$ 均有 $b subset.eq_(kappa)^* a$。$kappa$-塔是按 $subset.eq_(kappa)^*$ 递减、值域为中心族且没有伪交的大子集序列。$frak(b)_kappa$、$frak(d)_kappa$、$frak(p)_kappa$、$frak(t)_kappa$ 分别为无界函数族、支配函数族、无伪交中心族及 $kappa$-塔的最小基数。
]

#definition[广义乘积拓扑与选择原理][
对拓扑空间族 $(X_i)_(i in I)$，$kappa$-乘积拓扑由盒 $product_(i in S) U_i$ 生成，其中 $S subset.eq I$、$abs(S)<kappa$ 且各 $U_i$ 开。广义 Cantor 空间、幂集空间、Baire 空间分别记为 $2^kappa$、$cal(P)(kappa)$、$kappa^kappa$，初段柱为 $C(s,alpha)=lr(\{x subset.eq kappa | x inter alpha=s\})$。空间称为 $P_kappa$-空间，若少于 $kappa$ 个开集之交仍为开集；$kappa$-紧、$K_kappa$、$kappa$-Lindelöf 分别是指每个开覆盖有基数小于 $kappa$ 的子覆盖、可表为至多 $kappa$ 个 $kappa$-紧子空间之并、或每个开覆盖有基数至多 $kappa$ 的子覆盖。$kappa$-覆盖是没有成员等于全空间且每个小于 $kappa$ 的集合含于某成员的开覆盖，$gamma_kappa$-覆盖还要求基数为 $kappa$ 且每点被少于 $kappa$ 个成员遗漏；$Omega_kappa(X)$、$Gamma_kappa(X)$ 表示基数为 $kappa$ 的开 $kappa$-覆盖与开 $gamma_kappa$-覆盖。
选择原理 $S_1^kappa$、$S_(<kappa)^kappa$、$U_(<kappa)^kappa$ 依次从每个覆盖选一个成员、少于 $kappa$ 个成员，并考察各次选取之并；$kappa$-Hurewicz、$kappa$-Menger、$gamma_kappa$-空间依次由 $U_(<kappa)^kappa$ 作用于开覆盖与 $Gamma_kappa(X)$、$S_(<kappa)^kappa$ 作用于开覆盖、以及每个开 $kappa$-覆盖具有 $gamma_kappa$-子覆盖来定义。不可数 $kappa$ 若使 $2^kappa$ 为 $kappa$-紧则称为弱紧基数。
]

#definition[矩形闭截面类与选择关系][
设 $X$ 可测、$Y$ 拓扑。可数矩形闭截面类 $cal(R)(X,Y)$ 由形如
$ C=inter.big_(m<omega) lr(((D_m times Y) union (X times F_m))) $
的关系组成，其中各 $D_m$ 可测、各 $F_m$ 闭；$M$ 在 $E$ 内被矩形 $sigma$-覆盖，是指存在 $C_n in cal(R)(X,Y)$ 使 $C_n subset.eq E$ 且 $M subset.eq union.big_(n<omega) C_n$。$(P,N)$ 在 $B$ 上局部矩形可分，是指存在可测集 $A_m subset.eq X$ 使每个 $P inter (A_m times V_m)$ 在 $E$ 内被矩形 $sigma$-覆盖，且 $N inter (B times Y) subset.eq union.big_(m<omega)(A_m times V_m)$；有限目标组与比较对称为链式不可分离，若对任意可测集 $D_i,B_l$ 满足 $lr((inter.big_(i<r) D_i) inter (inter.big_(l<q) B_l))=emptyset$，就不能同时使各 $M_i inter (D_i^c times Y)$ 被矩形 $sigma$-覆盖并使各 $(P_l,N_l)$ 在 $B_l^c$ 上局部可分。
关系 $E subset.eq X times Y$ 的均匀化是满足 $S subset.eq E$ 且每个非空竖截面恰含 $S$ 中一点的集合；闭关系称为沿收敛基列纤维序列紧，若 $u_n -> u$ 且 $(u_n,v_n) in E$ 时 $(v_n)$ 有收敛子列。
]

#lemma[组合、拓扑与闭图选择][
若 $kappa$ 正则，子集有界当且仅当其基数小于 $kappa$，共尾当且仅当其基数为 $kappa$，且少于 $kappa$ 个 club 的交仍为 club；大子集的唯一严格递增枚举给出 $lr([kappa])^kappa$ 与 $cal(M)_kappa$ 的典范双射。正则时 $kappa$-乘积盒构成拓扑基，离散纤维时该拓扑为零维 Hausdorff 的 $P_kappa$-空间；幂集空间同胚于 $2^kappa$，大子集子空间同胚于 $cal(M)_kappa$。
若 $U$ 可度量 Borel、$V$ 波兰 Borel，闭关系 $E subset.eq U times V$ 沿收敛基列纤维序列紧，则对闭集 $F subset.eq V$ 投影 $pi_U(E inter (U times F))$ 闭，竖截面紧且 Effros 可测，故有 Borel 均匀化。
]
#proof[
有界性、共尾性及 club 交的性质来自正则性，典范同胚由特征函数及递增枚举给出。闭图选择先由序列紧性得到闭投影、紧截面和 Effros 可测性，再应用 Kuratowski–Ryll-Nardzewski 选择定理。
]

#theorem[广义不变量与选择特征][
$cal(M)_kappa$ 既无界又支配，故 $frak(b)_kappa$ 与 $frak(d)_kappa$ 可在 $cal(M)_kappa$ 或 $lr([kappa])^kappa$ 上计算；$frak(b)_kappa$ 正则且严格大于 $kappa$，存在基数为 $frak(d)_kappa$ 的支配大子集族。于是
$ kappa^+ <= frak(p)_kappa <= frak(t)_kappa <= frak(b)_kappa <= frak(d)_kappa <= 2^kappa. $
若 $kappa$ 弱紧，则 $cal(P)(kappa)$ 为 $kappa$-紧且 $kappa$ 强不可达。选择性质满足
$ K_kappa arrow.r.double.long kappa"-Hurewicz" arrow.r.double.long kappa"-Menger" arrow.r.double.long kappa"-Lindelöf". $
对零维 $P_kappa$-空间，$kappa$-Hurewicz（相应地 $kappa$-Menger）等价于 $kappa$-Lindelöf 且到 $cal(M)_kappa$ 的每个连续像有界（相应地无一支配）；把 $cal(M)_kappa$ 换成 $lr([kappa])^kappa$ 结论不变。基数小于 $frak(b)_kappa$ 的空间满足 $S_1^kappa(Gamma_kappa,Gamma_kappa)$。若 $kappa$ 强不可达，非 Hurewicz、非 Menger、非 $gamma_kappa$ 性质的临界基数分别为 $frak(b)_kappa$、$frak(d)_kappa$、$frak(p)_kappa$。对 $S subset.eq cal(P)(kappa)$ 且 $kappa<=abs(S)$，Korch–Weiss 定理给出
$ S "为" gamma_kappa"-空间" arrow.l.r.double S "满足" S_1^kappa(Omega_kappa,Gamma_kappa), $
且这等价于每个到 $lr([kappa])^kappa$ 的连续 $kappa$-中心像都有 $kappa$-伪交。
]
#proof[
严格递增主函数及大子集的典范枚举把函数族与集合族的有界性、支配性互相转化，中心族、塔与伪交的阈值给出不变量链。正则性、闭开不交细化及连续严格递增主函数给出 Hurewicz 与 Menger 的组合刻画；弱紧性推出强不可达性，临界基数等式由相应的选择阈值和反例构造得到。
]

#theorem[Saint Raymond 分解与 Arsenin–Kunugui 定理][
设 $X$ 波兰 Borel、$Y$ 紧波兰 Borel，$E subset.eq X times Y$ 为 Borel 集，其每个竖截面
$ E_x=lr(\{y in Y | (x,y) in E\}) $
均为 $sigma$-紧集。则存在 Borel 集 $C_n subset.eq X times Y$，使
$ E=union.big_(n<omega) C_n, $
且每个 $(C_n)_x$ 紧；特别地，$pi_X(E)$ 为 Borel 集，$E$ 具有 Borel 均匀化。更一般地，若 $U,V$ 为任意波兰 Borel 空间，$E subset.eq U times V$ 为 Borel 集且竖截面皆 $sigma$-紧，则 $pi_U(E)$ 为 Borel 集，并存在 Borel 均匀化 $S subset.eq E$；其图像为 $S$ 的 Borel 选择子在 $pi_U(E)$ 上唯一。
]
#proof[
Hurewicz 树对角化表明满足逐层逼近条件的集合非 $sigma$-紧。若 $E$ 不能在自身内被矩形 $sigma$-覆盖，则从链式不可分系统出发逐层分裂并以 Baire 柱细化，得与截面皆 $sigma$-紧相矛盾的构造；故 $E$ 被可数个矩形闭截面关系覆盖，紧值域给出分解与均匀化。一般情形将 $U$ 嵌入实直线、$V$ 嵌入 Hilbert 立方体，应用紧值域情形后沿单射乘积 Borel 嵌入拉回；投影可测性由 Lusin–Souslin 定理得到。
]
