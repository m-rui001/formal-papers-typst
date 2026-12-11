== 有界 $C^{1,alpha}$ 区域上层位势的 Schauder 理论

设 $Omega subset.eq bb(R)^n$（$n >= 2$）为有界 $C^{1,alpha}$ 区域，$0 <= alpha <= 1$，记 $nu_Omega$ 为外单位法向，$sigma$ 为 $partial Omega$ 上的欧氏曲面测度。局部地，$partial Omega$ 由图卡给出；每个图卡决定一个刚性仿射等距 $bb(R)^n tilde.eq bb(R) times bb(R)^(n-1)$，它把图卡的图像点等同于标准的法向图嵌入，并在该片上把 $nu_Omega$ 与图卡的外法向一致起来。有界性给出 $overline(Omega) subset.eq B(0,R)$，而 $C^{1,alpha}$ 性保证 $sigma(partial Omega) < infinity$。对有界 Lipschitz 区域，曲面测度满足一致的球估计 $sigma(B(x,r) inter partial Omega) <= C r^(n-1)$；由此得到弱奇异核在曲面上的可积性：当 $0 <= beta < n-1$ 时，

$ integral_(partial Omega inter B(x,delta)) norm(x-y)^(-beta) dif sigma(y) <= C delta^(n-1-beta) $

而当 $gamma > n-1$ 时，在球外有

$ integral_(partial Omega without B(x,r)) norm(x-y)^(-gamma) dif sigma(y) <= C r^(n-1-gamma) $

图卡上的变量替换把这些积分化为 $bb(R)^(n-1)$ 上的积分，紧集上有限的光滑单位分解则把它们拼接成整体结论。

#lemma[法向弦估计][对任意 $x, y in partial Omega$，有 $abs(lr(chevron.l x - y, nu_Omega(y) chevron.r)) <= C norm(x-y)^(1+alpha)$；交换 $x, y$ 的对称形式同样成立。]
#proof[在图卡坐标下把弦向量分解为切向与法向分量，切向分量与法向的一阶项相消，余下的误差由法向的 $alpha$-Hölder 连续性控制；再用有限覆盖取一致的常数。]

法向弦估计是层位势核估计的核心输入。有界 $C^{1,alpha}$ 区域及其外部 $overline(Omega)^c$ 各只有有限多个连通分支，每个分支仍是边界包含于 $partial Omega$ 的有界 $C^{1,alpha}$ 区域，外法向与曲面测度由限制或取负得到，因此下述结论可对各分支分别应用。

#theorem[Gauss–Green 公式与 Green 恒等式][设向量场 $F$ 在 $overline(Omega)$ 上连续、在 $Omega$ 内为 $C^1$ 且散度有界，则

$ integral_Omega op("div") F dif x = integral_(partial Omega) lr(chevron.l F(x), nu_Omega(x) chevron.r) dif sigma(x) $

对在 $Omega$ 内 $C^2$、在 $overline(Omega)$ 上 $C^1$ 的函数 $u, v$，相应的极化 Green 第一恒等式成立。]
#proof[先在平移后的上图上对紧支向量场证明散度公式，此时积分化为竖直边界迹的积分；再用图卡与单位分解把它搬到 $partial Omega$ 上。Green 恒等式是对 $u nabla v - v nabla u$ 应用散度公式的结果。]

把 Green 恒等式用于调和函数，即得内、外区域的 Green 表示公式：$Omega$ 内的调和函数由其边界值与法向导数表示，$overline(Omega)^c$ 上在无穷远调和的函数有相应的外部表示。

为把位势的梯度化为切向运算，引入 Maue 切向旋度算子：对常向量 $v, w in bb(R)^n$ 与 $mu in C^{1,alpha}(partial Omega)$，

$ M_(v,w) mu(z) = lr(chevron.l nu_Omega(z), v chevron.r) lr(chevron.l nabla_T mu(z), w chevron.r) - lr(chevron.l nu_Omega(z), w chevron.r) lr(chevron.l nabla_T mu(z), v chevron.r) $

它线性连续地作用于 $C^{1,alpha}(partial Omega)$，切向梯度满足乘积法则，并且

$ integral_(partial Omega) M_(v,w) mu dif sigma = 0, quad integral_(partial Omega) phi M_(v,w) mu dif sigma = - integral_(partial Omega) (M_(v,w) phi) mu dif sigma $

这是 Gauss–Green 公式在曲面上的分部积分形式。

设 $S_n$ 为 $bb(R)^n$ 的基本解，单层位势与双层位势分别为 $v_Omega[mu](x) = integral_(partial Omega) S_n(x-y) mu(y) dif sigma(y)$ 与 $w_Omega[mu](x) = integral_(partial Omega) partial_(nu_Omega(y)) S_n(x-y) mu(y) dif sigma(y)$。

#theorem[层位势的正则性与跳跃关系][设 $n >= 3$，$0 < alpha < 1$。对 $mu in C^{0,alpha}(partial Omega)$，位势 $v_Omega[mu]$ 在 $bb(R)^n$ 上连续、在 $partial Omega$ 外调和且在无穷远调和，$w_Omega[mu]$ 在 $partial Omega$ 外调和且在无穷远调和；两者在 $Omega$ 内以及在任一包围 $overline(Omega)$ 的壳层内都满足 $C^{1,alpha}$ 估计，其范数由 $norm(mu)_(C^{0,alpha})$ 控制。$v_Omega[mu]$ 的梯度在 $partial Omega$ 两侧都有 $C^{0,alpha}$ 极限，法向导数满足跳跃关系；$w_Omega[mu]$ 的法向导数在穿过 $partial Omega$ 时连续。]
#proof[用 Maue 分解把梯度写成单层位势对切向核的导数，法向弦估计给出切向换位核的弱奇异性以及 $C^{0,alpha}$/$C^0$ 插值估计，从而得到梯度的一致 Hölder 估计；在图卡上把核分为主部与余项，主部给出跳跃，余项由法向弦估计控制。]

以 $W_(partial Omega)$、$W^*_(partial Omega)$、$V_Omega$ 分别记双层、伴随双层与单层边界算子。弱奇异核估计给出 $W_(partial Omega): C^0(partial Omega) -> C^{0,alpha}(partial Omega)$ 的连续线性性，$W^*_(partial Omega)$ 在 $C^{0,alpha}(partial Omega)$ 上有界，且二者关于 $L^2(partial Omega)$ 配对互为伴随；常密度情形下 $w_Omega[1] = 1$ 于 $Omega$ 内。

#theorem[紧性与 Fredholm 性质][$W^*_(partial Omega)$ 作为 $C^{0,alpha}(partial Omega)$ 的自同态是紧算子，$V_Omega$ 作为 $C^{0,alpha}(partial Omega)$ 的自同态、$W_(partial Omega)$ 作为 $C^{1,alpha}(partial Omega)$ 的自同态也都是紧算子；对任意 $c != 0$ 与 $tau in bb(R)$，算子 $c "id" + tau W^*_(partial Omega)$ 是指标为 $0$ 的 Fredholm 算子。]
#proof[由 $C^{0,alpha}$ 到 $C^0$ 的定量插值估计，对每个 $eta > 0$ 用紧嵌入把算子范数压到 $eta$ 量级，再应用抽象的 $epsilon$-插值紧性判据；Fredholm 结论是紧扰动的标准结果。]

#theorem[Dirichlet 问题的可解性][对任意有界 $C^{1,alpha}$ 区域（不要求 $Omega$ 或 $overline(Omega)^c$ 连通），内、外 Dirichlet 问题在 $C^{1,alpha}$ 类中整体可解：给定边界值，存在唯一的 $u in C^{1,alpha}(overline(Omega))$ 在 $Omega$ 内调和并取该边界值；外部问题同样可解，其解在无穷远调和。]
#proof[在 $C^{1,alpha}(partial Omega)$ 上对 $plus.minus (1/2) "id" + W_(partial Omega)$ 作有限秩紧扰动，由 Fredholm 理论得到可解性；唯一性则由连通分支分解以及法向导数消失的调和函数必为常数这一事实得到。]

#corollary[单层位势的同构定理][$V_Omega: C^{0,alpha}(partial Omega) arrow.l.r.double C^{1,alpha}(partial Omega)$ 是连续线性同构。若 $Omega$ 连通，则 $(1/2) "id" - W^*_(partial Omega)$ 的核是一维的，由平衡密度 $mu_"eq" = V_Omega^(-1) 1$ 张成，且 $integral_(partial Omega) mu_"eq" dif sigma < 0$。]
#proof[同构性由内、外 Dirichlet 可解性与跳跃关系给出；核的刻画由伴随关系与常值函数的单层位势表示得到。]
