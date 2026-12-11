== 预李代数、Novikov 代数与置换代数

设 $R$ 为交换环，以下乘法均为 $R$-双线性，代数不必有单位。记
$ op("assoc")(x,y,z)=(x dot y) dot z-x dot (y dot z) $。
结合子对前两个变量对称的乘法称为左预李；再满足
$ (x dot y) dot z=(x dot z) dot y $
时称为左 Novikov；结合且满足
$ x dot (y dot z)=x dot (z dot y) $
时称为置换代数。统一记对称化乘法为 $a star b=a dot b+b dot a$。

对左预李代数，表示由线性映射
$ rho,mu:frak(g) -> op("End")_R(V) $
组成，并满足
$ rho(lr([x,y]))=rho(x)rho(y)-rho(y)rho(x), quad mu(y)mu(x)-mu(x dot y)=mu(y)rho(x)-rho(x)mu(y) $，
其中 $lr([x,y])=x dot y-y dot x$。相应的半直积乘法为
$ (x,u) dot (y,v)=(x dot y,rho(x)v+mu(y)u) $。
线性自同态 $N$ 称为 Nijenhuis 算子，若
$ N(x) dot N(y)=N(N(x) dot y+x dot N(y)-N(x dot y)) $；
相应形变乘法为
$ x dot_N y=N(x) dot y+x dot N(y)-N(x dot y) $。
另一方面，$C^(p+1)(frak(g);frak(g))$ 由前 $p$ 个变量交替、末变量线性的映射组成。以分块非洗牌的带符号求和定义两种部分插入 $P ast_1 Q$、$P ast_2 Q$，并令
$ P ast Q=P ast_1 Q+(-1)^(p q)(P ast_2 Q), quad lr([P,Q])=P ast Q-(-1)^(p q)(Q ast P) $。

#theorem[预李表示与分次上链][半直积为左预李代数，当且仅当原乘法为左预李且 $(rho,mu)$ 为其表示；此时 $rho-mu$ 是交换子 Lie 代数的表示。若 $N$ 为 Nijenhuis 算子，则 $dot_N$ 仍为左预李乘法，且 $N$ 是从形变乘法到原乘法的同态。圈乘积满足分次右对称性
$ (P ast Q) ast S-P ast (Q ast S)=(-1)^(q r)((P ast S) ast Q-P ast (S ast Q)) $，
故其分次交换子给出分次 Lie 代数。若次数为 $1$ 的 $pi$ 满足 $pi ast pi=0$，则一般有
$ 2 dot lr([pi,lr([pi,S])])=0 $；
当 $frak(g)$ 无 $2$-挠或 $2$ 在 $R$ 中可逆时，伴随作用给出微分分次 Lie 代数。由双线性乘法给出的次数 $1$ 上链与 $P$ 的括号，逐点展开为 Chevalley–Eilenberg 上边缘公式，差一个分次符号。]

#proof[半直积结合子逐项展开后恰好重组为两条表示恒等式，Nijenhuis 恒等式则消去形变结合子中的交叉项。上链情形将嵌套插入按首元素及二、三块非洗牌分解；块交换产生符号 $(-1)^(a b)$，由此得到分次右对称性及 Jacobi 恒等式。同一展开与双线性上链的逐点计算给出上边缘公式。]

对左 Novikov 代数，Osborn 双模由线性映射
$ l,r:A -> op("End")_R(V) $
及四条表示恒等式组成。权为 $lambda$ 的 $cal(O)$-算子是一个线性映射 $alpha:M -> A$，满足
$ alpha(u) dot alpha(v)=alpha(l_(alpha(u))v+r_(alpha(v))u+lambda dot (u dot v)) $。
在负转置约定下，对偶作用为 $((l+r)^ast,-r^ast)$。双线性型的不变性由
$ B(a dot b,c)=-B(b,a star c) $
定义；非退化、对称且不变的型称为二次型，若其 Riesz 映射为双射，则称幺模。对二张量 $r$，令
$ r diamond r=r_(13) dot r_(23)+r_(12) star r_(23)+r_(13) dot r_(12) $，
其中下标标明张量腿；$r diamond r=0$ 称为 Novikov Yang–Baxter 方程。由 $r$ 的两个张量因子分别施加左乘与对称化左乘，可定义上边缘余乘积及对偶乘法；广义方程要求两个相应的三张量对每个 $a in A$ 同时消失。

#theorem[Novikov 表示、二次型与 Yang–Baxter 方程][纯双模半直积为左 Novikov 代数，当且仅当 $(l,r)$ 为 Osborn 双模；双模代数版本同样由其半直积刻画，且负转置对偶仍为 Osborn 双模。$alpha$ 为权 $lambda$ 的 $cal(O)$-算子，当且仅当其图像是权缩放后半直积中不含单位元的子代数。对称不变型自动满足循环恒等式
$ B(x dot y,z)=B(x,z dot y) $；
其 Riesz 映射是正则双模到余伴随双模的同态，幺模时为同构。在任意域上无需有限维假设，$r$ 满足 Novikov Yang–Baxter 方程当且仅当其收缩映射满足相应的对偶算子恒等式；斜对称时，该条件等价于收缩映射为纯双模 $cal(O)$-算子。]

#proof[四条表示恒等式与半直积的 Novikov 恒等式逐项对应，而 $cal(O)$-算子等式正是图像对乘法封闭的条件。对偶及二次型结论由负转置和配对计算得到；Yang–Baxter 等价则由腿乘积展开及线性函数子对张量的分离性推出。]

例如，在 $bb(Q)$ 上，三维乘法
$ (a_1,a_2,a_3) dot (b_1,b_2,b_3)=(0,a_1 b_1,-2a_1 b_2+a_2 b_1) $
连同
$ B(a,b)=a_1 b_3+a_2 b_2+a_3 b_1 $
给出非结合、非交换的二次 Novikov 代数；该型在任意交换环上均为幺模。若 $3$ 不是零因子，则交换的二次 Novikov 代数乘法必平凡；在特征不为 $3$ 的域上，非平凡二次 Novikov 代数必非交换且没有左单位元。

置换代数的表示由左右作用 $(l,r)$ 组成，满足
$ r(x dot y)=r(y)r(x)=r(x)r(y), quad l(x dot y)=l(x)l(y)=l(x)r(y)=r(y)l(x) $。
两个互相表示并满足交叉兼容条件的置换代数构成匹配对，其双交叉积定义在直和上。双线性型的不变性为
$ B(x dot y,z)=B(y,z dot x)-B(y,x dot z) $；
非退化不变型给出 Frobenius 置换代数。置换余代数要求余乘积余结合且右余交换；置换双代数还要求乘法与余乘积满足两条兼容恒等式。对二张量 $r$，令
$ op("PYBE")(r)=r_(13)r_(12)-r_(13)r_(23)+r_(23)r_(12)-r_(12)r_(23) $，
其为零即置换 Yang–Baxter 方程。相应的 $cal(O)$-算子是满足
$ T(u) dot T(v)=T(l(T(u))v+r(T(v))u) $
的线性映射 $T:V -> A$。

#theorem[置换表示、匹配对与上边缘双代数][半直积为置换代数当且仅当 $(l,r)$ 为表示；双交叉积为置换代数当且仅当两组作用构成匹配对。通常转置给出对偶表示 $(r^ast-l^ast,r^ast)$。反对称 Frobenius 置换代数上伴随作用与余伴随作用等价；沿给定对偶等价构造的标准 Manin 三元组存在，当且仅当余伴随作用构成匹配对，其中 reflexivity 条件用于识别 $A$ 与其双对偶。自由模上，置换余代数的对偶乘法为置换乘法；有限自由模上，置换双代数与相应匹配对等价。任意对称的置换 Yang–Baxter 解诱导上边缘置换双代数；自由模上，对称张量满足该方程当且仅当其收缩映射为相应 $cal(O)$-算子。有限自由模上的半直积还满足对称化提升张量满足方程当且仅当 $T$ 为 $cal(O)$-算子。]

#proof[半直积与双交叉积的结合性及右因子交换性逐项展开，分别归约为表示恒等式和匹配条件。对偶结论由自由模上的坐标函数子分离张量得到；Manin 三元组与匹配对的等价则将 Frobenius 配对转写为余伴随作用。最后，上边缘条件与 Yang–Baxter 张量通过腿乘积展开直接对应。]

在非平凡交换环上，二维乘法
$ (x_1,x_2) dot (y_1,y_2)=(x_1 y_1,x_2 y_1) $
分别给出非平凡的对称 Yang–Baxter 解、上边缘置换双代数、匹配对及 $cal(O)$-算子，并可用其他张量区分这些条件。
