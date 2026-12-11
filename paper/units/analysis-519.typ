== 有限维 C⋆-代数的包含、遍历理论与极大张量幂

设 $A$ 为有限维含单位复 C⋆-代数。Wedderburn–Artin 定理给出等距 $*$-同构 $A tilde.eq plus.o.big_(i<l) M_(n_i)(bb(C))$，而 $A$ 的每个含单位 $*$-子代数自动范数闭，故有限维时代数包含与闭包含一致。

#theorem[理想的中心投影][$A$ 的每个双边理想 $J$ 由唯一的中心 $*$-投影 $p$ 生成：$x in J$ 当且仅当存在 $y in A$ 使 $x = p y$，等价于 $p x = x$。]

左理想与遗传子代数具有同样的投影刻画：每个左理想 $L$ 自动闭，并由唯一的 $*$-投影 $q$ 右生成，$x in L$ 当且仅当 $x = x q$；于是每个遗传 C⋆-子代数恰为唯一投影 $p$ 的角 $p A p$。对正泛函 $omega$，其左零理想 $N_omega = lr(\{ x : omega(x^* x) = 0 \})$ 是闭左理想，$p_omega = 1 - q_(N_omega)$ 是 $omega$ 的支撑投影：$omega(x p_omega) = omega(x)$，$omega(x^* x) = 0$ 当且仅当 $x p_omega = 0$，且 $omega$ 忠实当且仅当 $p_omega = 1$。正泛函满足 Cauchy–Schwarz 不等式 $norm(omega(y^* z))^2 <= op("Re") omega(y^* y) dot op("Re") omega(z^* z)$，而任何非平凡的有限维 $A$ 上都存在忠实态。

设 $B$ 为 $A$ 的含单位 $*$-子代数。条件期望是限制在 $B$ 上为恒等的酉完全正映射 $E : A -> B$。有限维时它总存在：对 $A$ 上任意忠实迹 $tau$，存在保 $tau$ 的条件期望；特别地总存在忠实的条件期望。忠实性有内在刻画：$E$ 忠实当且仅当对每个非零 $a$ 有 $0 < E(a^* a)$；在有限维情形，这又等价于 $E$ 具有有限右 Pimsner–Popa 拟基，而拟基存在时，Watatani 定理在相对换位子 $B' inter A subset.eq B$ 的条件下给出唯一性。

#definition[酉 Schwarz 映射][$bb(C)$-线性映射 $Phi : A -> A$ 称为酉 Schwarz 映射，若 $Phi(1) = 1$、保持正性，且对一切 $x$ 有 $Phi(x)^* Phi(x) <= Phi(x^* x)$。由 Kadison–Schwarz 不等式，酉完全正映射都是酉 Schwarz 映射。]

设 $Phi$ 保持忠实态 $phi$。在内积 $lr(chevron.l x, y chevron.r)_phi = phi(x^* y)$ 下 $Phi$ 是压缩，即 $phi(Phi(x)^* Phi(x)) <= phi(x^* x)$；其特征值都满足 $norm(mu) <= 1$，模为 $1$ 的特征值是半单的，并具有乘法刚性：若 $x in op("ker")(Phi - mu op("id"))$，则对一切 $y$ 有 $Phi(y x) = mu Phi(y) x$。不动点空间 $op("ker")(Phi - op("id"))$ 是含单位 $*$-子代数，而 Cesàro 平均 $frac(1, n) sum_(k=1)^n Phi^k(x)$ 依范数收敛到 $L^2(phi)$-正交投影。称 $Phi$ 遗传不可约，若 $Phi$-不变的遗传子代数只有 $0$ 与 $A$。此时 $Phi$-调和投影只有平凡者，$op("ker")(Phi - op("id")) = bb(C) 1$，对每个非零正元 $a$ 有 $sum_(k=1)^(op("dim") A) Phi^k(a)$ 可逆，且 $(op("id") + Phi)^(op("dim") A - 1)(a)$ 是单位；这些条件彼此等价。周边谱 $sigma(Phi) inter bb(T)$ 是 $bb(C)^times$ 的 $d$ 阶有限循环群，每个周边特征值有一维特征空间并由酉元张成。循环投影单位分解的周期整除 $d$，且周期 $d$ 的循环分割总存在。遍历二分断言：$Phi^k(x) -> phi(x) 1$ 对一切 $x$ 成立，当且仅当 $Phi$ 遗传不可约且 $sigma(Phi) inter bb(T) = lr(\{ 1 \})$。

#example[非交换信道][在 $M_2(bb(C))$ 上，交换退相干信道把 $T$ 送到 $lr(chevron.l e_1, T e_1 chevron.r) e_0 e_0^* + lr(chevron.l e_0, T e_0 chevron.r) e_1 e_1^*$，它以 $lr(\{ e_0 e_0^*, e_1 e_1^* \})$ 为周期 $2$ 的循环分割；严格退极化信道则把 $T$ 送到 $frac(1, 2) T + frac(1, 2) tau(T) 1$，其中 $tau$ 为归一化迹。]

转向张量幂。设 $D$ 为含单位复 C⋆-代数，$iota$ 为指标集。极大 C⋆-张量幂 $D^(times.o.big iota)$ 是由两两交换的 $D$ 的拷贝 $eta_i$ 生成的 C⋆-代数：到任意含单位 C⋆-代数 $E$ 的酉 $*$-同态，与两两交换的同态族 $iota -> op("Hom")(D, E)$ 一一对应。指标集的单射重排诱导等距同态，置换诱导自同构，并有典范同构 $D^(times.o.big (kappa times iota)) tilde.eq (D^(times.o.big iota))^(times.o.big kappa)$ 与 $D^(times.o.big (m k)) tilde.eq (D^(times.o.big m))^(times.o.big k)$。对态 $sigma in cal(K)(D)$，对称乘积态 $Pi_sigma^iota$ 满足 $Pi_sigma^iota(product_(i in s) eta_i(a_i)) = product_(i in s) sigma(a_i)$，因而在指标置换下不变。可数无穷情形 $D^(times.o.big infinity)$ 是有限幂沿前缀嵌入的 C⋆-归纳极限：这些嵌入在 $n >= 1$ 或 $D$ 非平凡时等距，其像的并范数稠密，且与相容的同态锥一一对应。对称态集合是弱 $*$ 紧凸集，而函数 $sigma mapsto Pi_sigma^infinity(x)$ 生成的 $*$-子代数在 $C(cal(K)(D), bb(C))$ 中依范数稠密。

#theorem[极大张量的量子 de Finetti 定理][每个置换对称态 $rho$ 都有 $cal(K)(D)$ 上唯一的正则 Borel 概率测度 $mu$，使 $rho(x) = integral_(cal(K)(D)) Pi_sigma^infinity(x) dif mu(sigma)$ 对一切 $x$ 成立；对称态集合的极值点恰为对称乘积态。]

最后考虑投影和代数。Kruglyak–Rabanovich–Samoilenko 递推由 $b_0 = 0$、$b_(l+1) = n d_l - b_l$、$d_0 = 1$、$d_(l+1) = (n-1) d_l - b_l$ 给出，并令 $x_l = b_l / d_l$；离散谱集为 $Lambda_3 = lr(\{ 3/2 \})$，而 $n >= 4$ 时 $Lambda_n = lr(\{ x_l : l in bb(N) \})$。$cal(P)_(n, x)$ 是由 $n$ 个两两正交的投影 $p_v$ 生成并满足 $sum_v p_v = x 1$ 的泛 C⋆-代数。反射函子把标量 $alpha > 1$ 的投影和族映为标量 $n - frac(alpha, alpha - 1)$ 的投影和族，其空间维数满足 $op("dim") cal(H)'' = (alpha - 1) op("dim") cal(H)'$；向上反射把 $y < n-1$ 映为 $1 + frac(1, n-1-y)$。两者往返酉等价，并与张量因子分解相容。

#corollary[投影和代数的分类][对 $n >= 3$ 与 $x in Lambda_n$，$cal(P)_(n, x)$ 等距 $*$-同构于某个 $M_(d_l)(bb(C))$，其不可约酉表示在酉等价下由标准模型唯一确定；例如 $cal(P)_(3, 3/2) tilde.eq M_2(bb(C))$，$cal(P)_(4, 4/3) tilde.eq M_3(bb(C))$。]
