== Leibniz 代数的结构、表示与分解

设 $R$ 为交换环。以下同时讨论左、右 Leibniz 代数。

#definition[左右 Leibniz 代数][
左 Leibniz $R$-代数是带 $R$-双线性括号的 $R$-模，满足
$ lr([x, lr([y,z])]) = lr([lr([x,y]), z]) + lr([y, lr([x,z])]) . $
右 Leibniz $R$-代数则满足
$ lr([x, lr([y,z])]) = lr([lr([x,y]), z]) - lr([lr([x,z]), y]) . $
对任一代数 $A$，$op("Leib")(A)=op("span")_R lr(\{lr([x,x]) | x in A\})$ 称为 Leibniz 核。
]

对角括号全为零时，括号反对称，代数成为 Lie 代数。更一般地有如下泛性质。

#theorem[泛 Lie-化][
对左或右 Leibniz $R$-代数 $A$，$op("Leib")(A)$ 是双边理想，$q:A arrow.r.twohead A/op("Leib")(A)$ 是典范商同态，且商是 Lie $R$-代数。对任意 Lie $R$-代数 $H$，按 $A$ 的约定取 Leibniz 同态，则
$ op("Hom")_"Lie"(A/op("Leib")(A),H) tilde.eq op("Hom")_"Leib"(A,H) . $
]
#proof[
核在两侧乘法下稳定，故商中的对角括号消失。到 Lie 代数的同态必消去所有对角括号，因而唯一穿过 $q$；反之，Lie 同态与 $q$ 复合即给出 Leibniz 同态。
]

子代数是括号封闭的子模，双边理想还对两侧乘法封闭。对左代数，
$ zeta^l(L)=lr(\{x in L | forall y in L, lr([x,y])=0\}), quad zeta^r(L)=lr(\{x in L | forall y in L, lr([y,x])=0\}), quad zeta(L)=zeta^l(L) inter zeta^r(L) $
分别称为左、右及双中心；右代数相应使用左、右零化子。反复取括号给出导出列与下中心列，有限步达到零分别定义可解与幂零。左代数的超中心若为全代数，则代数局部幂零；核、导出理想、中心及中心列均为特征对象。

若 $F$ 为域，左 Leibniz $F$-代数的 Schur 型估计为：若 $L/zeta^l(L)$ 与 $L/zeta^r(L)$ 有限维，则
$ op("dim")_F lr([L,L]) <= op("dim")_F (L/zeta^l(L)) op("dim")_F (L/zeta^r(L)) . $
若 $L/zeta(L)$ 的维数为 $t$，则 $op("dim")_F lr([L,L])<=t^2$；当 $L$ 为 Lie 代数时，界改进为 $t(t-1)/2$。

导子是满足
$ D lr([x,y])=lr([D x,y])+lr([x,D y]) $
的线性自同态。左代数的导子在交换子括号下组成 Lie 代数，内左乘 $l_a(x)=lr([a,x])$ 构成理想；右代数中内右乘 $r_a(x)=lr([x,a])$ 是导子并构成理想。Loday 反导子满足 $D lr([x,y])=lr([D x,y])-lr([D y,x])$，并在 Leibniz 核上为零；两类双导子均组成右 Leibniz 代数。有限基下，结构常数把导子条件化为齐次线性方程组，域上解空间维数为 $n^2$ 减去系数矩阵的秩。Nijenhuis 算子由括号挠率消失定义，并对标量倍、幂等代数自同态及同构共轭封闭。

左双模由两个 $R$-双线性作用 $lambda$、$rho$ 及三条 Loday–Pirashvili 恒等式组成。在 $L times M$ 上令
$ lr([(x,m),(y,n)])=(lr([x,y]),lambda(x)n+rho(m)y), $
该括号满足左 Leibniz 恒等式当且仅当这些作用构成双模。对称性为 $lambda(x)m+rho(m)x=0$，反对称性为 $rho(m)x=0$。对称化作用生成子双模，故不可约双模必为对称或反对称。右代数的双作用表示也由相应的半直积恒等式刻画。

低阶上同调由 $delta^0,delta^1,delta^2$ 给出，其中
$ (delta^1 f)(x,y)=lambda(x)f(y)+rho(f(x))y-f(lr([x,y])), $
且 $H^1=op("ker")delta^1/op("im")delta^0$、$H^2=op("ker")delta^2/op("im")delta^1$。二闭上链恰好使分裂阿贝尔扩张成为 Leibniz 代数；剪切 $(x,m) arrow.r (x,m+h(x))$ 保持括号当且仅当 $omega_1-omega_2=delta^1h$。右代数的相应复形满足 $d^1d^0=0$。

对右代数，$op("rad")(A)$ 定义为 Lie-化的可解根在典范商映射下的原像；称 $A$ 半单，是指其 Lie-化半单。

#theorem[Barnes–Levi 分解][
设 $K$ 为特征零的域，$A$ 为有限维右 Leibniz $K$-代数。则 $A$ 是 $op("rad")(A)$ 与某个右 Leibniz 子代数 $S$ 的直和；$S$ 上所有对角括号均为零，因而 $S$ 是半单 Lie 代数。若 $A$ 的 Lie-化具有非退化 Killing 型，则 $op("Leib")(A)$ 有补子代数；半单情形下，$A$ 同构于由 $S$ 作用于 $op("Leib")(A)$ 所得的右 Leibniz 半直积。
]
#proof[
先对 Lie-化作 Levi 分解，再沿典范商映射提升到 $A$。Killing 情形先证明 Leibniz 核可分裂，最后由补子代数在核上的作用识别半直积括号。
]

Leibniz 三重系统是带三线性括号 $lr(\{x,y,z\})$ 并满足右、中五元恒等式的 $R$-模。任意右 Leibniz 代数通过 $lr(\{x,y,z\})=lr([lr([x,y]),z])$ 给出三重系统，Lie 三重系统也是其特例。

#proposition[三重表示的半直积判别][
设 $cal(T)$ 为 Leibniz 三重系统。三个 $R$-双线性作用 $l,m,r$ 构成 $cal(T)$ 在 $V$ 上的表示，当且仅当它们与 $cal(T)$ 在 $L times V$ 上组成的半直积三元括号满足 Leibniz 三重系统的右、中恒等式。
]

其低阶上同调以一阶与三阶为主；伴随表示的一阶闭上链恰好是三重系统的导子。另一路向是左 Leibniz $3$-代数：Filippov $3$-Lie 代数都是其特例；在无 $2$-挠时，$S_3$-反对称的三加性括号若满足左 Leibniz $3$-恒等式，便定义 Filippov $3$-Lie 代数。
