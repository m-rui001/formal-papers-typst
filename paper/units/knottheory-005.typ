== Seifert 矩阵、切片障碍与相关不变量

设 $R$ 为交换环，$I$ 为有限指标集，$V=(v_(i j))$ 为 $I$ 上的方阵。Seifert 交矩阵 $B_V=V-V^T$ 总是交替的；奇数阶时其行列式为零，偶数阶时为平方。若 $V$ 是结 Seifert 矩阵，则 $|I|$ 为偶数且 $B_V$ 具有标准辛形。

#definition[结 Seifert 矩阵与代谢性][
若 $op("det") B_V=1$，称 $V$ 为结 Seifert 矩阵。若存在 $g$、把 $I$ 分成两个 $g$ 元部分的双射以及可逆矩阵 $P$，使 $P V P^T$ 的左上块为零，则称 $V$ 为代谢 Seifert 矩阵。整数方阵 $X$ 若 S-等价于某个代谢矩阵，则称代数可切片；$X$ 与 $Y$ 代数协和，若 $X$ 与 $-Y$ 的正交块和代数可切片。
]

#theorem[模 $2$ 二次型与 Arf 不变量][
对 $x in bb(F)_2^I$ 定义
$ q_V(x)=sum_(i,j in I) x_i bar(v)_(i j) x_j, $
其中 $bar(v)_(i j)$ 是 $v_(i j)$ 模 $2$ 的像。其极化由 $B_V$ 模 $2$ 给出。若 $op("det") B_V$ 为奇数，则该交替型非退化并存在辛基；此时
$ op("Arf")(V)=sum_(r=1)^g q_V(e_r)q_V(f_r) in bb(F)_2, $
且 Gauss 和 $G(V)=sum_x (-1)^(q_V(x))$ 满足 $G(V)=(-1)^(op("Arf")(V)) 2^g$。Arf 不变量在 S-等价下不变，并在非退化正交和上可加。对结 Seifert 矩阵有 Levine–Robertello 公式
$ Δ_V(-1) equiv 1+4 op("Arf")(V) quad (mod 8), $
并且 $op("Arf")(V)$ 等于 Conway 多项式二次项系数模 $2$；故代数可切片时 $op("Arf")(V)=0$。
]

#proof[
关键是把非退化交替空间分解为双曲平面。每个双曲平面上的 Gauss 和只取 $plus.minus 2$，其符号由 $q_V(e)q_V(f)$ 决定，乘起来即得 Gauss 和公式。列扩张使 Gauss 和乘 $2$，因而 Arf 不变量不变；块和则由二次型的直和直接因子化。最后比较 $Δ_V(-1)$ 与模 $8$ 的二次型 Gauss 和，即得 Levine–Robertello 同余。
]

#theorem[Fox–Milnor 与 signature 障碍][
若整方阵 $V$ 代谢，或其 S-等价类代数可切片，则其归一化 Alexander 多项式具有形式
$ Δ_V(T)=f(T)f(T^(-1)) $
（差一个 Laurent 单位）；因此 $Δ_V(-1)$ 是平方，且在交形式行列式为 $plus.minus 1$ 时罗伯特洛同余给出 $Δ_V(-1) equiv 1 (mod 8)$。对实矩阵 $V$，记单位圆参数 $omega$ 处的左右 Tristram–Levine signature 极限为 $sigma_omega^plus.minus(V)$，并令 $j_omega=sigma_omega^+-sigma_omega^-$，$sigma_omega^upright("avg")=(sigma_omega^++sigma_omega^-)/2$。若 $V$ 在有序域上代谢且 $V+V^T$ 非奇异，则 $op("signature")(V)=0$；更一般地，若 $X$ 代数可切片且 $Δ_X(omega)!=0$，则 $sigma_omega^upright("avg")(X)=0$。该平均 signature 在非零 Alexander 多项式的代数协和类上不变；相应零度在 $omega!=1$ 时由 Alexander 矩阵刻画，并被 S-等价保持。
]

#theorem[Conway 系数与 Levine 实现][
Conway 多项式的常数项等于 $op("det") B_V$，二次项系数 $c_2(V)$ 称为 Casson–Conway 不变量，满足
$ c_2(V,W)=op("det") B_V c_2(W)+c_2(V)op("det") B_W $
（其中 $V,W$ 表示取正交块和），且被 S-等价保持。对任意偶数阶方阵有
$ 16 divides Δ_V(-1)-lr((op("det") B_V-4c_2(V))); $
当 $op("det") B_V=1$ 时它给出模 $16$ 同余。最后，多项式 $p$ 是某个偶数阶结 Seifert 矩阵的 Conway 多项式，当且仅当 $p$ 的常数项为 $1$ 且所有奇次项为零；这种多项式可由 $2g times 2g$ 块三对角 Seifert 矩阵实现。
]

#proposition[Trotter 约化与代数单值化][
若整方阵 $V$ 的交形式行列式为 $plus.minus 1$ 而 $op("det") V=0$，则 $V$ 可由一个 $(m-2)$ 阶方阵经列扩张得到；故这类 S-等价类含有非奇异偶阶代表。两个 S-等价非奇异方阵必有相同的阶数和行列式；在交形式为单位的类中，最小 S-等价阶数等于 Conway 多项式的次数。对可逆矩阵，代数单值化 $M_V=V^(-1)V^T$ 的特征多项式在 S-等价下不变，并与 Alexander 矩阵的行列式相差由 $op("det") V$ 给出的显然归一化。
]

这些不变量在两桥结中有直接组合表达：正首偶连分数经管状拼接给出 Seifert 矩阵，其 signature 等于各输入符号之和，连续子控制 $V+V^T$ 的行列式，并与 Schubert 参数构成双射。射影斜率距离
$ Δ(alpha,beta)=|N(alpha)D(beta)-N(beta)D(alpha)| $
在 $"GL"_2(bb(Z))$ 的 Möbius 作用下不变。环面 $T^2$ 的 Kauffman 括号 skein 代数由曲线生成元按 Frohman–Gelca 乘积生成，$"SL"_2(bb(Z))$ 的作用经中心 $-I$ 因子化。最后，圆嵌入的重新参数化与径向领变换保证可切片性、拓扑可切片性和切片亏格在光滑同痕下不变。
