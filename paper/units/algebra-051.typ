== 非结合代数与 Hom-超代数

设 $R$ 为交换环。交换非结合 $R$-代数 $A$ 若满足循环 Jacobi 恒等式
$ (x y) z+(y z) x+(z x) y=0 $，则称为 Jacobi–Jordan 代数。线性化还给出 $ 2((x y)x)+(x x)y=0 $，并推出三次幂恒等式 $3((x x)x)=0$。线性映射 $rho:A->op("End")_R(V)$ 称为表示，若
$ rho(x y)=-rho(x)rho(y)-rho(y)rho(x) $。
伴随作用、对偶作用及右复合作用均给出表示，而 $A times V$ 上的半直积是 Jacobi–Jordan 代数当且仅当 $A$ 是 Jacobi–Jordan 代数且作用为表示。之字形上同调的一次闭链正是反导子，一次上边界则是内反导子。

辛结构要求双线性型交替、非退化并满足循环上闭条件。反导子 $phi$ 与元素 $a$ 组成可容许对，若 $phi(a)=0$ 且 $2phi(phi(x))=-a x$。在 $K times H times K$ 上，典范辛形式为
$ Omega((c_1,x,c_2),(d_1,y,d_2))=omega(x,y)+c_1d_2-d_1c_2 $。

#theorem[辛 Jacobi–Jordan 代数的分类][
设 $K$ 为特征不为 $2,3$ 的域。每个非平凡有限维辛 Jacobi–Jordan 代数均辛同构于某个余维数为 $2$ 的辛 Jacobi–Jordan 代数关于可容许对的辛双扩张。二维辛 Jacobi–Jordan 代数必为阿贝尔代数；每个非阿贝尔的四维情形均辛同构于 $H_4$，其非零乘积为
$ e_0e_0=e_1, quad e_0e_2=e_2e_0=e_3 $，
标准辛形式为
$ omega(u,v)=u_0v_3-u_3v_0+2(u_1v_2-u_2v_1) $。
]
#proof[
利用 Engel 定理取得非零零化元，并对维数归纳；双扩张的 Jacobi–Jordan 条件恰好化为可容许条件。低维情形再直接比较乘法表与辛形式。
]

在交换 Jordan 代数 $J$ 中，记 $L_x$ 为左乘算子。McCrimmon 二次算子与 Jordan 三重积分别为
$ U_x=2L_x^2-L_(x^2), quad lr(\{x,y,z\})=(U_(x+z)-U_x-U_z)y $。
在有单位的情形，$y$ 是 $x$ 的 Jordan 逆元，当且仅当 $U_x(y)=x$ 且 $U_x(y^2)=1$。当 $2$ 可逆时，线性化恒等式给出循环换位公式和五项算子公式。对幂等元 $e$，有
$ 2L_e^3-3L_e^2+L_e=0 $；
若 $2$ 可逆，则
$ J=J_1(e) plus.o J_(1/2)(e) plus.o J_0(e) $，
且各 Peirce 分量满足全部 Albert 乘法规则。

对对称双线性型 $B$，二次自旋因子 $"Spin"(V,B)=R plus.o V$ 是有单位的交换 Jordan 代数。元素 $x=(alpha,u)$ 满足
$ x^2=2alpha x-(alpha^2-B(u,u))1 $。
其范数为 $Delta(x)=alpha^2-B(u,u)$，且 $Delta(U_x(y))=Delta(x)^2Delta(y)$。元素 Jordan 可逆当且仅当 $Delta(x)$ 是 $R$ 的单位，此时逆元唯一并等于 $Delta(x)^(-1)(alpha,-u)$。在域上，若 $B$ 对称、左分离且 $V$ 含有两个线性无关向量，则该自旋因子非结合且简单。

对 $R$-双线性运算 $mu$，左 Alia 恒等式等价于对称 Jacobi 子消失：
$ mu(mu(x,y)-mu(y,x))z+mu(mu(y,z)-mu(z,y))x+mu(mu(z,x)-mu(x,z))y=0 $。
右 Alia 结构与左 Alia 结构互为相反运算。Lie 括号、交换运算、交换结合代数上的特殊括号以及扭曲导子括号均给出左 Alia 代数。表示由一对作用 $l,r$ 给出，并满足
$ l(mu(x,y))v-l(mu(y,x))v=r(x)r(y)v-r(y)r(x)v+r(y)l(x)v-r(x)l(y)v $。
伴随表示、余伴随表示及负对偶作用均属于这一框架；半直积为左 Alia 代数当且仅当相应作用构成表示。

令 $tau$ 交换两个张量因子，$xi$ 循环三个张量因子。线性余乘法 $delta$ 定义左 Alia 余代数，当且仅当
$ (1+xi+xi^2)(tau times.o 1-1)(delta times.o 1)delta=0 $。
张量配对将这一算子送到对偶括号的对称 Jacobi 子；有限生成自由模上，线性对偶给出左 Alia 余代数与对偶模上左 Alia 代数之间的等价。双线性型的不变性条件为
$ B(mu(x,y),z)=B(x,mu(z,y)-mu(y,z)) $。
对称、非退化且不变的型给出二次左 Alia 代数，而 $A plus.o A^*$ 上的双曲配对为
$ chevron.l (x,a),(y,b) chevron.r=b(x)+a(y) $。

#theorem[左 Alia 双代数与 Manin 三元组][
设 $A$ 为有限生成自由 $R$-模，$mu$ 与 $mu_*$ 分别为 $A$ 和 $A^*$ 上的左 Alia 运算，并令 $delta$ 为 $mu_*$ 的线性对偶余乘法。则以下条件等价：$(A,mu,delta)$ 是左 Alia 双代数；相应的余伴随作用构成匹配对；余伴随双括号给出 Manin 三元组；双曲配对使 $A plus.o A^*$ 成为二次左 Alia 代数。
]
#proof[
二重与三重张量配对把余代数算子送到对称 Jacobi 子的负值，有限自由性保证配对分离点。双曲配对的不变性给出二次性，而 Manin 三元组的双括号由其在两个分量上的限制唯一确定。
]

设 $A=cal(A)_0 plus.o cal(A)_1$ 为超空间。若偶双线性乘法与偶线性映射 $alpha$ 满足 $alpha(x y)=alpha(x)alpha(y)$，则称其为乘法 Hom-超代数。其 Hom-结合子为
$ (x,y,z)_alpha=(x y)alpha(z)-alpha(x)(y z) $。
超反对称括号连同带 Koszul 符号的循环 Jacobi 恒等式定义 Hom-Lie 超代数；若超交换子
$ [x,y]_s=x y-(-1)^(i j)y x $
满足该恒等式，则原乘法称为 Hom-Lie-可容许的。左 Hom-Leibniz 恒等式为
$ alpha(x)(y z)=(x y)alpha(z)+(-1)^(i j)alpha(y)(x z) $，右型由相反乘法得到。Hom-Akivis 超代数由超反对称括号及满足带符号六项交替式的三元运算组成；Hom-Lie-Yamaguti 超代数则满足相应的二元—三元恒等式组。

#theorem[标准 Hom-超代数构造][
在直和超空间上，每个乘法 Hom-超代数都以超交换子为括号、以 Hom-结合子为三元运算构成 Hom-Akivis 超代数。每个乘法左 Hom-Leibniz 超代数还以
$ T(x,y,z)=-(x y)alpha(z) $
为三元运算构成 Hom-Lie-Yamaguti 超代数；当 $2$ 可逆时，
$ T(x,y,z)=-2^(-1)[x,y]_s alpha(z) $。
取 $alpha$ 为恒等映射即恢复通常的 Akivis、Leibniz 与 Lie–Yamaguti 结构。
]
#proof[
将乘法展开后，超交换子的带符号循环和恰为 Hom-结合子的六项交替式。左 Hom-Leibniz 恒等式进一步把该交替式化为 Hom-Lie-Yamaguti 恒等式；特殊化 $alpha$ 即得通常情形。
]
