== 分圆整数环、循环陪集与高斯周期

设 $Phi_e(X)$ 为 $e$ 次分圆多项式，$phi(e)$ 为欧拉函数。

#definition[分圆整数环][设 $e >= 1$。分圆整数环定义为 $cal(O)_e = bb(Z)[X] slash (Phi_e(X))$，记 $zeta_e$ 为 $X$ 的像。则 $zeta_e$ 是本原 $e$ 次单位根，每个元素唯一地写成 $sum_(i < phi(e)) a_i zeta_e^i$（$a_i in bb(Z)$），因而 $1, zeta_e, dots, zeta_e^(phi(e)-1)$ 是 $cal(O)_e$ 作为自由 $bb(Z)$-模的基，其秩为 $phi(e)$。]

#theorem[自同构的刚性][对每个 $e >= 1$，对应 $u mapsto (zeta_e mapsto zeta_e^u)$ 给出群同构 $(bb(Z) slash e bb(Z))^times tilde.eq "Aut"(cal(O)_e)$。特别地，$cal(O)_e$ 的每个环自同态都是自同构，自同构群的阶为 $phi(e)$。若 $d divides e$，则 $zeta_e^(e/d)$ 是 $cal(O)_e$ 中的本原 $d$ 次单位根，由此得到的嵌入 $cal(O)_d arrow.r.hook cal(O)_e$ 沿整除链相容，并与复共轭及自同构作用交换。]

#proof[与 $e$ 互素的幂代换保持 $Phi_e$ 不变，故给出良定义的自同态；幂基的坐标刻画说明自同态由 $zeta_e$ 的像唯一确定，从而对应唯一的单位。整除链上的相容性由 $(zeta_e^(e/d))^(d/d') = zeta_e^(e/d')$ 直接得到。]

#definition[$l$-循环陪集][设 $n >= 1$，$l in bb(N)$，$gamma in bb(Z) slash n bb(Z)$，定义 $C_(l,n)(gamma) = lr(\{ gamma l^k : 0 <= k < n \})$，其中指数按模 $n$ 理解。当 $op("gcd")(l,n) = 1$ 时，它是循环子群 $lr(chevron.l l chevron.r)$ 作用下的轨道，任意两个这样的陪集或者相等或者不交。]

#theorem[有限域上的分圆分解][设 $F$ 为 $q$ 元有限域，$E slash F$ 为代数扩张，$alpha in E$ 为本原 $n$ 次单位根。则 $alpha^gamma$ 的 $F$-Frobenius 轨道是 $C_(q,n)(gamma)$ 在 $alpha^(-)$ 下的像，其极小多项式的次数等于 $abs(C_(q,n)(gamma))$。特别地，$Phi_n$ 在 $F$ 上不可约当且仅当 $q$ 模 $n$ 的乘法阶等于 $phi(n)$；模 $p^m - 1$ 而言，$p$ 的乘法阶恰为 $m$，而 $1 + p^i$ 的 $p$-循环陪集在模 $p^(2t+1) - 1$ 下的大小为 $2t + 1$（$0 <= i <= t$）。]

#proof[Frobenius 作用于单位根的幂指数即乘以 $q$，故轨道由指数的循环陪集参数化；极小多项式的次数等于轨道的基数。]

#theorem[高斯周期与循环子域][设 $r$ 为素数，$k divides r - 1$，$K = bb(Q)(zeta_r)$，$m$ 为模 $r$ 的原根，$sigma(zeta_r) = zeta_r^m$。令 $delta_k(r) = sum_(u in lr(chevron.l m^k chevron.r)) zeta_r^u$。则 $bb(Q)(delta_k(r)) = K^(lr(chevron.l sigma^k chevron.r))$，其 Galois 群是 $k$ 阶循环群，$[bb(Q)(delta_k(r)) : bb(Q)] = k$，且 $zeta_r$ 到该子域的相对迹就是 $delta_k(r)$。有理素数 $q != r$ 在其中完全分裂当且仅当 $r divides q^((r - 1)/k) - 1$。]

#proof[周期 $delta_k(r)$ 的稳定子恰为 $lr(chevron.l sigma^k chevron.r)$，由 Galois 对应得到不动域的刻画；分裂判据是 Frobenius 落在该子群中的条件。]

#theorem[实子域的余弦生成元][设 $m >= 3$，$zeta$ 为本原 $m$ 次单位根。则 $zeta + zeta^(-1)$ 的极小多项式次数为 $phi(m) / 2$，极大实子域 $bb(Q)(zeta + zeta^(-1))$ 的次数也是 $phi(m) / 2$，而 $zeta$ 不属于该实子域。记 $Psi_n$ 为 $2 op("cos")(2 pi / n)$ 在 $bb(Q)$ 上的极小多项式，则对任意非零复数 $z$ 有 $Psi_n(z + z^(-1)) = z^(-phi(n) / 2) Phi_n(z)$。]

#proof[映射 $z mapsto (z + z^(-1)) / 2$ 在本原单位根的 Galois 轨道上二对一，故实子域的次数减半；所述恒等式由 $Phi_n$ 的根成对出现得到。]

其余结果沿同一思路展开。分圆多项式的取值由默比乌斯反演控制：对 $a >= 1$ 有 $product_(d divides n) abs(Phi_d(a)) = a^n - 1$；若素数 $ell$ 整除 $Phi_n(a)$ 而不整除 $n$，则 $a$ 模 $ell$ 的乘法阶恰为 $n$，若 $ell divides n$ 且 $n >= 3$ 则 $v_ell(abs(Phi_n(a))) <= 1$；在阿基米德方面有 $(a - 1)^(phi(n)) < abs(Phi_n(a))$。Ramanujan 和同时具有算术形式 $c_m(r) = sum_(d divides op("gcd")(m,r)) d mu(m / d)$ 与指数和形式 $sum_(1 <= a <= m, op("gcd")(a,m) = 1) e^(2 pi i a r / m)$，取整数值，且 $sum_(d divides m) c_d(r)$ 在 $m divides r$ 时等于 $m$、否则为零。二次周期 $cal(R)_p(zeta) = sum_(x in R_p) zeta^x$ 满足 $cal(R)_p + cal(N)_p = -1$，其极小多项式为 $X^2 + X + (1 - (-1)^((p - 1) / 2) p) / 4$；模奇素数幂的单位二次剩余性由模 $p$ 的剩余性决定，且 $|R_(p^k)| = phi(p^k) / 2$。取值的 $ell$-进部分则由指数提升引理控制：若 $r$ 为素数，$t >= 2$，且 $r$（当 $r = 2$ 时改取 $4$）整除 $t - 1$，则 $v_r(t^f - 1) = v_r(t - 1) + v_r(f)$。若 $u = zeta + c zeta^(-1)$（$c in bb(Z)$）生成 $bb(Q)(zeta)$ 的真子域，则该子域的整数环恰为 $bb(Z)[u]$；特别地，分圆域的极大实子域是单生成的。在零点集方面，$n$ 项极小零和经旋转后可落入前 $n$ 个素数之积阶的挠部分。在范数方面，若 $z in bb(Q)(zeta_n)$ 满足 $norm(z)^2 = m in bb(Z)$，则与 $n$ 互素且 $v_p(m)$ 为奇数的素数 $p$ 不可能满足 $n divides p^k + 1$。三次分圆域的整数环同构于 Eisenstein 整环，其范数是欧几里得的，并由此得到三次互反律。
