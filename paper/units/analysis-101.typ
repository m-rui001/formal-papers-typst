== 椭圆边值系统的变分与函数空间基础

设 $E$ 为实 Hilbert 空间，$a$ 为其上的连续双线性型，$gamma : E -> T$ 为到实 Banach 空间 $T$ 的连续线性满射。记 $E_0 = op("ker") gamma$，并设 $a$ 在 $E_0$ 上强制，即存在 $c_0 > 0$ 使 $a(v_0, v_0) >= c_0 norm(v_0)^2$ 对一切 $v_0 in E_0$ 成立。

#definition[调和子空间与调和提升][向量 $u in E$ 称为 $a$-调和的，若对一切 $v_0 in E_0$ 有 $a(u, v_0) = 0$；全体 $a$-调和向量构成闭子空间 $cal(H)_a$。由 Lax–Milgram 定理，存在唯一的连续线性投影 $P_0 : E -> E_0$ 使 $a(P_0 w, v_0) = a(w, v_0)$；其补投影 $Pi_a = "id" - P_0$ 以 $cal(H)_a$ 为像、以 $E_0$ 为核。]

#theorem[Dirichlet–Neumann 算子][在上述假设下 $E = cal(H)_a plus.o E_0$ 是拓扑直和，$Pi_a$ 经 $gamma$ 下降为连续线性右逆 $H_(a,gamma) : T -> E$。若 $w in E$ 满足 $gamma w = phi$，则 $norm(H_(a,gamma) phi - w) <= norm(a)/c_0 norm(w)$。对任意 $phi in T$ 与 $E_0$ 上的连续线性泛函 $ell$，边值问题 $gamma u = phi$、$a(u, v_0) = ell(v_0)$ 有唯一解。定义 $Lambda_(a,gamma) : T -> T^*$ 为 $(Lambda_(a,gamma) phi)(psi) = a(H_(a,gamma) phi, v)$，其中 $gamma v = psi$；此定义与延拓 $v$ 的选取无关。]

#proof[强制性与 Lax–Milgram 定理给出 $P_0$ 的存在、唯一与连续性，投影的幂等性给出直和分解；右逆性质由 $gamma$ 的满射性得到，逼近界是同一估计的直接推论。Green 恒等式 $(Lambda_(a,gamma) phi)(gamma v) = a(H_(a,gamma) phi, v)$ 说明该算子与延拓无关。]

当 $a$ 对称时，$Lambda_(a,gamma)$ 也对称，且调和提升在所有同迹延拓中极小化能量，取等号仅当它就是该提升；转置形式满足 $(Lambda_(a^T,gamma) psi)(phi) = (Lambda_(a,gamma) phi)(psi)$。若 $a$ 在整个 $E$ 上强制，则 $c norm(phi)^2 <= norm(gamma)^2 (Lambda_(a,gamma) phi)(phi)$，因而 Dirichlet–Neumann 形式无条件强制。把 $Lambda_(a,gamma) + b$ 的强制性与 Lax–Milgram 定理结合，即得耦合 Robin 与非齐次 Neumann 问题的唯一可解性。转向区域情形。坐标分裂等距把 $bb(R)^d$ 与 $bb(R) times bb(R)^(d-1)$ 等同并保持体积，Lipschitz 区域在该模型表述下仍为 Lipschitz 区域；有界开凸集与正交盒自动是有界 Lipschitz 区域，无界半空间则不是。

#theorem[分数阶迹与提升][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。边界迹 $W^(1,2)(Omega) -> L^2(partial Omega)$ 的值域含于 $H^(1/2)(partial Omega)$ 且连续，其核恰为 $W^(1,2)_0(Omega)$。当 $d >= 2$ 时存在有界右逆 $H^(1/2)(partial Omega) -> W^(1,2)(Omega)$，向量值情形同样成立。对任意阶 $k$，存在保迹的连续线性幂等投影 $W^(k+1,2)(Omega) -> W^(k+1,2)(Omega)$，其像为迹核的 Hilbert 补。]

#proof[模型半空间上的 Gagliardo–Slobodeckij 半范数可写成乘积型积分，再用二进壳层分解控制奇异核；右逆由紧支磨光核的 $C^1$ 延拓给出。局部化到边界图卡后用有限光滑单位分解粘合，高阶情形由 Hilbert 空间嵌入与正交分解得到。]

在有界 Lipschitz 区域上，$W^(m,2)(Omega) -> W^(k,2)(Omega)$（$k < m$）是紧嵌入，部分边界迹的核给出闭的混合 Dirichlet 空间。

记 $epsilon(u) = (nabla u + (nabla u)^T)/2$ 为对称应变。全空间上有 $norm(nabla v)^2 <= 2 norm(epsilon(v))^2$。为把它限制到弯曲边界，对 $L$-Lipschitz 图 $t = phi(y)$ 引入光滑正则化距离 $delta$，满足 $2/3 (phi(y) - t) <= delta(t, y) <= 2 (phi(y) - t)$ 且 $norm(nabla delta) <= 2 + 2L$。沿纤维的反射延拓保持应变，误差由一维 Hardy 不等式控制，由此得到光滑上图上的 Korn 估计。

#theorem[Korn 不等式][设 $Omega subset bb(R)^d$ 为有界 Lipschitz 区域。则存在只依赖于 $Omega$ 的 $C > 0$，使 $norm(u)_(H^1) <= C (norm(epsilon(u))_(L^2) + norm(u)_(L^2))$ 对一切 $u in H^1(Omega; bb(R)^d)$ 成立。若 $Omega$ 连通且 $Gamma_D subset partial Omega$ 具有正的 $(d-1)$ 维表面测度，则对一切 $u in H^1_(Gamma_D)(Omega; bb(R)^d)$ 有 $norm(u)_(H^1) <= C norm(epsilon(u))_(L^2)$。]

#proof[光滑上图上的估计经边界图卡与单位分解局部化到区域上，全空间不等式处理内部支集，再配合 Rellich–Kondrachov 紧性作反证。第二式由第一式、迹的提升与 Poincaré 型论证得到。]

夹持条件不可去：纯 Neumann 情形下非零刚体平移属于应变算子的核，$d >= 2$ 时斜对称线性位移场给出 $norm(nabla u)$ 不受 $norm(epsilon(u))$ 控制的反例。

散度方程的求解依赖 Bogovskii 算子。其核由紧区间上的双线性算子 $A(f, w)$ 反对称化得到，即 $B_w f = A(f, w) - A(w, f)$，并满足精确恒等式 $op("div") B_w f = f integral w - w integral f$。

#theorem[散度右逆与 Stokes 适定性][设 $Omega subset bb(R)^d$ 为连通有界 Lipschitz 区域。则存在连续线性右逆 $B : L^2_0(Omega) -> H^1_0(Omega; bb(R)^d)$ 使 $op("div") B f = f$，并有各阶 $W^(k,2)_0(Omega) -> H^(k+1)_0(Omega; bb(R)^d)$ 的版本。于是压力–散度耦合形式满足 Babuška–Brezzi inf–sup 条件，且 $C norm(p)_(L^2) <= norm(nabla p)_(H^(-1))$ 对一切 $p in L^2_0(Omega)$ 成立。对任意 $nu > 0$、$f in L^2$ 与 $g in L^2_0$，齐次 Dirichlet Stokes 问题有唯一弱解 $(u, p) in H^1_0 times L^2_0$，并满足 $H^1 times L^2$ 稳定性；在 $C^(k+2,gamma)$ 区域上解具有 $H^(k+2) times H^(k+1)$ 正则性。]

#proof[在关于开球星形的区域上，反对称核配合磨光核的加权 Fourier–Sobolev 估计给出 $H^k -> H^(k+1)$ 估计与余项的 $L^2$ 界；再用有限星形开覆盖、光滑单位分解与连通性图上的质量转移粘合为全局右逆。inf–sup 条件与负范数不等式由右逆直接推出，再由鞍点问题理论得到解的存在唯一与稳定性，高阶正则性由局部模型估计迭代得到。]

零均值条件与连通性都不可去：常数函数与非连通区域上两个分支的示性函数之差均不在散度算子的值域中。若存在净散度通量非零的出流场，则无需零均值约束的混合出流压力形式仍满足 inf–sup 条件。

最后考虑各向同性线性弹性；梯度与各向同性弹性双线性型在正交变换下不变。

#theorem[混合边值线性弹性][设 $mu > 0$ 且 $2 mu + d lambda > 0$。在连通有界 Lipschitz 区域上，各向同性 Hooke–Lamé 双线性型在 $H^1_(Gamma_D)(Omega; bb(R)^d)$ 上强制，齐次与非齐次混合 Dirichlet–Neumann 边值问题有唯一弱解，并具有只依赖于区域、夹持集与材料参数的稳定性估计。若区域为 $C^(k+2,gamma)$ 的，则弱解具有 $H^(k+2)$ 正则性。]

#proof[在 $H^1_0$ 上有恒等式 $2 norm(epsilon(u))^2 = norm(nabla u)^2 + norm(op("div") u)^2$，结合夹持第一 Korn 不等式得到强制性，再用 Lax–Milgram 定理得到齐次问题的适定性，非齐次情形先提升边界数据。高阶正则性由展平的 Lamé 模型在原点的局部 $H^2$ 估计以及内部球与边界图卡上的逐阶提升得到。]
