== Hom-代数的扭曲、扩张与对偶

设 $bb(R)$ 为交换环。以下乘法与括号均为 $bb(R)$-双线性映射，不要求单位、结合性或有限维；仅在需要消去 $2$ 时另加假设。

#definition[Hom-结构与表示][
Hom-模是带有 $bb(R)$-线性自同态 $alpha_M$ 的 $bb(R)$-模，其态射满足 $f∘alpha_M=alpha_N∘f$。乘法 Hom-代数由双线性乘法 $mu$ 和满足 $alpha(mu(x,y))=mu(alpha(x),alpha(y))$ 的自同态组成。Hom-结合子为
$ op("as")_alpha(x,y,z)=mu(mu(x,y),alpha(z))-mu(alpha(x),mu(y,z)) $。
它恒零定义 Hom-结合；条件 $op("as")_alpha(x,x,y)=op("as")_alpha(x,y,y)=0$ 定义 Hom-交错；交换且 $op("as")_alpha(mu(x,x),alpha(y),alpha(x))=0$ 定义 Hom-Jordan。对反对称括号令
$ J_alpha(x,y,z)=lr([alpha(x),lr([y,z])])+lr([alpha(y),lr([z,x])])+lr([alpha(z),lr([x,y])]) $，
其恒零定义 Hom-Lie；在交错括号下，恒等式
$ J_alpha(alpha(x),alpha(y),lr([x,z]))=lr([J_alpha(x,y,z),alpha^2(x)]) $
定义 Hom-Malcev。Hom-Novikov 要求
$ mu(mu(x,y),alpha(z))=mu(mu(x,z),alpha(y)) $，
且 $op("as")_alpha(x,y,z)=op("as")_alpha(y,x,z)$。

若 $mu$ 为交换 Hom-结合乘法，$nu$ 为 Hom-Novikov 乘法，并满足
$ nu(mu(x,y),alpha(z))=mu(alpha(x),nu(y,z)) $，
$ mu(nu(x,y),alpha(z))-nu(alpha(x),mu(y,z))=mu(nu(y,x),alpha(z))-nu(alpha(y),mu(x,z)) $，
则称 $(mu,nu,alpha)$ 为 Hom-Novikov–Poisson 代数。若 $mu$ 交换且 Hom-结合，括号为 Hom-Lie，并满足
$ 2mu(alpha(z),lr([x,y]))=lr([mu(z,x),alpha(y)])+lr([alpha(x),mu(z,y)]) $，
则称 $(mu,lr([\,,\,]),alpha)$ 为转置 Hom-Poisson 代数。

交换 Hom-结合代数的双模作用 $s:A->op("End")_(bb(R))(V)$ 满足
$ beta∘s(x)=s(alpha(x))∘beta $，$s(mu(x,y))∘beta=s(alpha(x))∘s(y)$；Hom-Lie 表示 $rho$ 满足
$ rho(lr([x,y]))∘beta=rho(alpha(x))∘rho(y)-rho(alpha(y))∘rho(x) $。
若线性映射 $T:V->A$ 满足 $alpha∘T=T∘beta$ 以及
$ mu(T u,T v)=T(s(T u)v+s(T v)u) $，$lr([T u,T v])=T(rho(T u)v-rho(T v)u)$，
则称 $T$ 为相应结构的 O-算子。
]

普通非结合代数取 $alpha=1$ 即得到未扭曲结构。左右结构映射分别诱导 $A⊗_(bb(R))V->V$ 与 $V⊗_(bb(R))A->V$；三个模块 Hom-结合子消失时得到 Hom-结合双模，并在 $A×V$ 上给出分裂零扩张。相互表示连同相容恒等式构成匹配对；表示给出半直积，匹配对给出双交叉积。

#proposition[Yau 扭曲、换位子与缺陷][
若 $beta$ 保持相应乘法或括号，令 $mu^beta=beta∘mu$、$lr([x,y])^beta=beta(lr([x,y]))$ 及 $alpha^beta=beta∘alpha$，则 Hom-结合、Hom-Lie、Hom-Novikov 与 Hom-Novikov–Poisson 结构均被保持；Hom-Malcev 情形以及所得结构的乘法性还要求 $beta$ 与 $alpha$ 交换。对普通 Malcev 代数，若态射缺陷 $Phi_beta(x,y)=beta(lr([x,y]))-lr([beta(x),beta(y)])$ 的循环和为零，则扭曲后的 Hom-Jacobiator 为 $-beta^2(J)$。Hom-交错代数的反交换子给出 Hom-Jordan；Hom-结合代数与 Hom-Novikov 代数的换位子均给出 Hom-Lie。
]

在交换 Hom-结合代数上，与 $alpha$ 交换的导数 $d$ 通过 $x⋆y=mu(x,d(y))$ 给出 Hom-Novikov 乘法；右算子乘法再加 $lambda mu$ 给出 Hom-Novikov–Poisson 结构。正则二次 Hom-Novikov 代数的伴随 Hom-Lie 括号是二步幂零的。

#proposition[O-算子的诱导结构][
设 $T$ 是转置 Hom-Poisson 代数的 O-算子。在 $V$ 上定义
$ u⋄v=s(T u)v+s(T v)u $，$u∗v=rho(T u)v$。
则 $⋄$ 与换位括号 $u∗v-v∗u$ 构成转置 Hom-Poisson 结构，$T$ 是相应态射，其核为理想、像为子代数。仅取 Hom-Lie 部分时，$∗$ 是 Hom-pre-Lie 乘法；仅取交换 Hom-结合部分时，$⋄$ 仍为交换 Hom-结合乘法。
]

#definition[Hom-余代数与 Manin 三元组][
设 $Delta,delta:A->A⊗_(bb(R))A$。以 $tau$ 表示张量翻转，$xi$ 表示三重张量的循环置换，$sigma$ 表示左二交换，$a$ 表示结合置换。Hom-余结合、Hom-余交换与 Hom-coLie 条件分别为
$ (alpha⊗Delta)∘Delta=a∘(Delta⊗alpha)∘Delta $，$tau∘Delta=Delta$，
$ tau∘delta=-delta $，$(1+xi+xi^2)∘(alpha⊗delta)∘delta=0$。
余代数转置 Hom-Leibniz 恒等式为
$ 2((alpha⊗delta)∘Delta)=a∘(Delta⊗alpha)∘delta+sigma∘(alpha⊗Delta)∘delta $。
同时满足这些条件的 $(Delta,delta,alpha)$ 称为转置 Hom-Poisson 余代数；它与同型代数再满足十组对偶化匹配条件时称为转置 Hom-Poisson 双代数。Manin 三元组由一个转置 Hom-Poisson 代数、对称非退化且对两种运算均扭曲不变的双线性型，以及一对互补、各自迷向的 Hom-子代数组成。标准模型位于 $A×A^*$，其配对为
$ B_d((x,a),(y,b))=a(y)+b(x) $。
]

#theorem[有限维对偶定理][
设 $A$ 为有限自由 $bb(R)$-模。对偶乘法由
$ Delta^*(f,g)(x)=(f⊗g)(Delta(x))$，$delta^*(f,g)(x)=(f⊗g)(delta(x))$
给出。则 $(Delta^*,alpha^*)$ 为交换 Hom-结合代数当且仅当 $(Delta,alpha)$ 为 Hom-余交换且 Hom-余结合；$(delta^*,alpha^*)$ 为 Hom-Lie 代数当且仅当 $(delta,alpha)$ 为 Hom-coLie；混合转置恒等式也彼此对应。因此对偶代数是转置 Hom-Poisson 代数当且仅当原结构是转置 Hom-Poisson 余代数。进一步，$(mu,lr([\,,\,]),Delta,delta,alpha)$ 为双代数，当且仅当由 $Delta^*,delta^*$ 的转置及其负号给出的余伴随作用构成匹配对；在形心相容条件下，这又等价于余伴随双交叉积给出标准 Manin 三元组。若 $2$ 可逆、$alpha$ 满射且形心条件成立，则标准 Manin 三元组强制
$ 3mu(alpha(z),lr([x,y]))=0 $，$3lr([mu(alpha(x),v),y])=0$。
]

#proof[在纯张量上逐项求值，余代数恒等式分别化为对偶乘法的 Hom-结合、Hom-Jacobi 与转置 Leibniz 恒等式。有限自由性使求值映射成为同构，故匹配条件与双代数相容条件等价；非退化配对再把它们识别为标准 Manin 三元组的条件。]

#example[低维见证与尖锐性][
在 $bb(R)^3$ 上取基乘法 $mu(e_0,e_1)=e_1$、$mu(e_1,e_2)=e_2$，其余基乘积为零，并令 $alpha(x_0,x_1,x_2)=(0,x_0,x_2)$。它在任意交换环上为 Hom-结合代数；在非平凡环上不结合，其换位子为 Hom-Lie 但不满足未扭曲 Jacobi 恒等式，包括特征 $2$ 的情形。四维 Sagle Malcev 代数上的对角扭曲 $(-1,2,1,1)$ 具有零循环缺陷，却不产生 Hom-Malcev 代数。三维未扭曲与四维对合扭曲的见证给出转置 Hom-Poisson 双代数；特征 $3$ 的三维见证还给出标准 Manin 三元组，并具有非零的三挠项。
]
