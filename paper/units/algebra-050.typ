== 轴代数、双导子、右 Bol 乘法与循环集

#definition[融合律、轴与 Miyamoto 对合][设 $K$ 为域，$A$ 为交换非结合 $K$-代数。融合律由子集 $S$ 及对称规则 $"fus"(mu,nu) subset.eq S$ 组成；若 $S$ 分成不交部分 $S_+$、$S_-$，则称分级融合律。对 $a in A$ 记 $A_mu(a)=lr(\{x in A | a x=mu x\})$。若 $1 in S$，$a$ 为非零幂等元，$A$ 是各 $A_mu(a)$ 的直和，且 $A_mu(a) A_nu(a) subset.eq sum_(rho in "fus"(mu,nu)) A_rho(a)$，则称 $a$ 为 $cal(F)$-轴；若 $A_1(a)=K a$，则称本原轴。此时有唯一线性泛函 $phi_a$，使 $x-phi_a(x)a$ 属于其余特征空间之和。对分级融合律，本原轴给出 Miyamoto 对合 $tau_a$，它在正、负特征空间上分别作用为 $+1$、$-1$。对称双线性型 $B$ 若满足 $B(x y,z)=B(x,y z)$，称为 Frobenius 型式。]

由一组 $cal(F)$-轴生成的交换代数称为 $cal(F)$-轴代数，生成元皆本原时称为本原轴代数。Frobenius 型式的根为理想，不同特征空间彼此正交，而 Miyamoto 对合保持该型式。Jordan 型融合律 $cal(J)(eta)$ 的正、负部分分别为 $lr(\{1,0\})$ 与 $lr(\{eta\})$，其中 $eta in K without lr(\{0,1\})$。若 $0 in S$ 且对所有 $mu in S$ 有 $"fus"(0,mu) subset.eq lr(\{mu\})$，则 Seress 引理给出 $a(x_0 y)=x_0(a y)$，其中 $x_0 in A_0(a)$。

#theorem[Hall–Segev–Shpectorov 定理][设 $A$ 是由 $X$ 生成的本原 $cal(J)(eta)$-轴代数，不限制域的特征。则存在唯一 Frobenius 型式 $B$，使每个 $a in X$ 满足 $B(a,a)=1$。对 $A$ 中任一本原轴 $d$，有 $B(d,x)=phi_d(x)$，特别地 $B(d,d)=1$。]
#proof[利用本原轴的特征空间分解及投影对称性，在生成元上相容地规定配对，再沿生成关系延拓；结合性及生成性分别给出存在性与唯一性。]

对两个相异本原 $cal(J)(eta)$-轴 $a,b$，令 $sigma=a b-eta(a+b)$，则 $op("span")_K lr(\{a,b,sigma\})$ 维数至多 $3$ 且对乘法封闭，并有 $phi_a(b)=phi_b(a)$ 及 $tau_a(sigma)=sigma$。若 $eta != frac(1,2)$，则或 $a b=0$，或 $c=a+b-2 eta^(-1)a b$ 是本原轴且 $tau_a(b)=tau_b(a)=c$。三特征值融合律 $cal(J)(alpha,beta)$ 给出分解 $x=phi_a(x)a+P_alpha(x)+P_beta(x)$ 及 $tau_a(x)=phi_a(x)a+P_alpha(x)-P_beta(x)$；由本原生成轴反复作用得到的 Miyamoto 闭包仍由本原轴组成，其词张成序列一旦稳定便保持不变。若存在代数同态 $w:A -> K$ 在所有本原轴上取值 $1$，则称 $A$ 为负重轴代数。

Monster 型融合律 $cal(M)(alpha,beta)$ 中，本原 $cal(J)(alpha)$-轴的 $beta$-特征空间为零，故其 Monster Miyamoto 对合为恒等。实数域上的 $cal(M)(frac(1,4),frac(1,32))$ 配合正定 Frobenius 型式给出 Majorana 代数。特征不为 $2$ 时，三维 Matsuo–Norton–Sakuma 代数 $M_eta$ 的标准型式的 Gram 行列式为 $4^(-1)(eta-2)^2(eta+1)$，故它非退化当且仅当 $eta != 2$ 且 $eta != -1$；$M_eta$ 单当且仅当 $eta$ 不属于 $lr(\{0,1,2,-1\})$。代数 $M_(frac(1,4))(bb(R))$ 是正定的 Majorana 代数，并满足 Norton 不等式 $B(x y,x y)<=B(x^2,y^2)$。

#definition[双导子与局部导子][设 $R$ 为交换环，$A$ 为不必有单位或结合的 $R$-代数。双线性映射 $delta$ 称为双导子，若 $delta(x y,z)=x delta(y,z)+delta(x,z)y$ 且 $delta(x,y z)=delta(x,y)z+y delta(x,z)$。对称与反对称双导子分别还满足 $delta(x,y)=delta(y,x)$ 与 $delta(x,y)=-delta(y,x)$。线性自同态 $phi$ 称为局部导子，若对每个 $x$ 存在导子 $D$ 使 $D(x)=phi(x)$；映射 $Delta$ 称为 $2$-局部导子，若对每对 $x,y$ 存在导子同时在二者上与 $Delta$ 相等。交换映射满足 $phi(x)x=x phi(x)$，拟形心映射满足 $phi(x)y=x phi(y)$。]

若 $2$ 在 $R$ 中可逆，则每个双导子唯一分解为对称与反对称双导子之和。在结合代数上，交换子 $(x,y) mapsto x y-y x$ 是反对称双导子；若 $phi$ 是交换映射，Brešar 桥给出反对称双导子 $delta_phi(x,y)=phi(x)y-y phi(x)$。形心映射满足 $phi(x y)=phi(x)y=x phi(y)$，且有形心映射、拟形心映射、交换映射的包含链；在有单位结合代数中，前两者相同并通过 $phi mapsto phi(1)$ 同构于中心。局部导子构成线性子模，$2$-局部导子为一次齐次并满足平方的 Leibniz 规则，形心映射与导子或局部导子的后复合仍保持相应性质。在 $bb(Q) times bb(Q)$ 上局部导子与双导子均为零，而 $M_2(bb(Q))$ 给出拟形心映射严格包含于交换映射的分离例；平方零扩张上存在非加性的 $2$-局部导子。

右 Bol 幂等集满足 $((x y)z)y=x((y z)y)$；右备择且满足该恒等式者称为强右备择。环是 Moufang 环当且仅当它是柔性的右 Bol 环。在有单位的右 Bol 幂等集中，双侧逆元唯一，双侧可逆元的右平移为双射；若该集合是挠的或柔性的，则它对乘法封闭并成为右 Bol 环，柔性时进一步成为 Moufang 环。对非单位非结合环定义圆乘法，其乘积为 $x+y+x y$、单位为 $0$；右备择性、柔性和右 Bol 恒等式均传递到圆乘法。元素 $x$ 拟正则，是指存在 $y$ 使 $x+y+x y=0$ 且 $y+x+y x=0$；圆乘法的双侧单位恰对应拟正则元。

循环集是带有运算 $x ⋅ y$ 的集合，使每个左平移 $sigma_x(y)=x ⋅ y$ 均为双射，并满足 $(x ⋅ y)⋅(x ⋅ z)=(y ⋅ z)⋅(y ⋅ x)$。平方自由循环集满足 $x ⋅ x=x$；置换循环集的所有 $sigma_x$ 相同；转置循环集的反向运算仍构成循环集。关系 $x tilde.eq y$ 当且仅当 $sigma_x=sigma_y$ 给出收缩，相应商记为 $op("Ret")(X)$。循环集结构沿双射共轭运输，直积逐坐标定义；满同态诱导核商同构，而置换循环集的自同构群同构于其公共置换在 $op("Sym")(X)$ 中的中心化子。

#theorem[迭代收缩与多重置换层级][设 $X$ 为有限循环集。序列 $abs(op("Ret")^r(X))$ 单调不增，且 $abs(op("Ret")^(r+1)(X))=abs(op("Ret")^r(X))$ 当且仅当 $op("Ret")^r(X)$ 不可收缩；不可收缩的 $X$ 与 $op("Ret")(X)$ 典范同构。若某个迭代收缩为单点集，则称 $X$ 为多重置换循环集，其层级是最小的正整数 $r$ 使 $op("Ret")^r(X)$ 为单点集。非平凡循环集的层级为 $1$ 当且仅当它是置换循环集。转置循环集均不可收缩。]
#proof[收缩关系由左平移相等定义并给出循环集商；函子性允许逐次迭代，而每一步的基数保持当且仅当左平移赋值仍为单射。层级刻画随即由最小稳定步骤及单点商得到。]

循环移位循环集具有层级 $1$；Rump 的一个四元循环集具有层级 $2$，而其四元转置例不可收缩，因而不是多重置换循环集。
