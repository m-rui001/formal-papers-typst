== 刚体动力学与耗散动力半群

#definition[惯性张量与刚体运动][
设有限质点系的质量为 $m_i$，位置为 $q_i in bb(R)^3$。令 $C(u)$ 为向量 $u$ 的叉乘矩阵，则系统的惯性张量为
$ I(m,q) = sum_i m_i lr( norm(q_i)^2 I_3 - q_i q_i^t ) = sum_i m_i C(q_i)^t C(q_i). $
对密度为 $rho$ 的区域 $S$ 与基点 $c$，连续惯性张量由
$ I_(a b)(rho,S,c) = rho integral_S lr( delta_(a b) norm(x-c)^2 - (x_a-c_a)(x_b-c_b) ) dif x $
给出。两者皆对称，且相应二次型可写成 $sum_i m_i norm(Omega times q_i)^2$ 或 $rho integral_S norm(Omega times (x-c))^2 dif x$；故在非负质量或密度下均为半正定。关于质心的平移服从 Steiner 平行轴公式。特别地，半径为 $r$、质量为 $M$ 的均匀实心球关于球心各向同性，其张量为 $frac(2,5) M r^2 I_3$。刚体运动由 $q_i(t)=R(t)Q_i$（$R(t) in upright("SO")(3)$，$Q_i$ 为常体向量）刻画，等价于所有 Gram 内积 $q_i(t) dot q_j(t)$ 不随时间变化。
]

#theorem[主轴表示与欧拉方程][
对称惯性张量可经正向正交标架对角化：
$ R^t I(m,q) R = "diag"(I_0,I_1,I_2), quad 0 <= I_0 <= I_1 <= I_2. $
在主轴上，体角速度 $Omega$ 与空间角速度 $omega$ 满足 $C(Omega)=R^t R'$ 和 $omega=R Omega$。欧拉方程取形式
$ (I Omega)' + Omega times (I Omega) = 0; $
当 $I="diag"(I_0,I_1,I_2)$ 时，其分量为
$ dot(Omega) = lr( frac(I_1-I_2,I_0) Omega_1 Omega_2, frac(I_2-I_0,I_1) Omega_2 Omega_0, frac(I_0-I_1,I_2) Omega_0 Omega_1 ). $
解保持转动动能 $2K=sum_i I_i Omega_i^2$ 与角动量平方 $|C|^2=sum_i I_i^2 Omega_i^2$ 不变；常轴转动由矩阵指数 $exp(t C(omega))$ 给出，而 Z–X–Z 欧拉角全局覆盖 $upright("SO")(3)$ 并给出相应的角速度运动学公式。
]

#definition[连续动力半群与吸引子][
设 $H$ 为伪度量空间。族 $S_t:H-> H$（$t>=0$）称为连续动力半群，若 $S_0$ 为恒等映射、$S_(t+s)=S_t compose S_s$，且每个 $S_t$ 连续。对 $A,B subset H$，定义有向 Hausdorff 半距离
$ rho_H(A,B) = sup_(x in A) inf_(y in B) d(x,y) in [0, infinity]. $
称 $K$ 一致吸引 $D$，若 $rho_H(S_t(D),K) -> 0$ $(t->infinity)$。有界吸收集 $B_0$ 满足：每个有界集 $B$ 经有限时间后被映入 $B_0$；存在这样的 $B_0$ 时称系统最终耗散。闭、有界、严格不变且一致吸引所有有界集的集合称为全局吸引子。指数吸引子则是紧致非空、具有限上盒维数、前向不变，并以某统一正速率指数吸引所有有界集的集合。还记
$ omega(B) = inter.big_(t>=0) overline(union.big_(tau>=t) S_tau(B)). $
]

#theorem[全局吸引子的刻画][
设 $(S_t,H)$ 是度量空间上的连续动力半群，具有有界吸收集 $B_0$。则以下三条等价：存在紧致全局吸引子；存在紧致吸引集；系统渐近光滑，即每个有界前向不变集均被某个位于其闭包中的紧集一致吸引。此时紧致全局吸引子唯一，并由
$ A = omega(B_0) = inter.big_(t>=0) overline(union.big_(tau>=t) S_tau(B_0)) $
给出。
]

#proof[
关键是渐近光滑所提供的一致序列紧性：对 $t_n->infinity$ 及 $x_n in S_(t_n)(B_0)$，总可抽取收敛子列，因而 $omega(B_0)$ 紧。若它不一致吸引 $B_0$，则可取 $t_n->infinity$ 与点到 $omega(B_0)$ 的距离始终大于某正数的点列；其收敛子列的极限应属于 $omega(B_0)$，矛盾。半群律与尾轨道刻画给出严格不变性。最后，任意两个全局吸引子互相一致吸引，结合闭性即得彼此包含，故唯一。
]

对全有界集 $K$，以 $N_r(K)$ 表示直径不超过 $r$ 的有限覆盖的最小基数，并定义上盒维数
$ overline("dim")_B K = limsup_(r -> 0^+) frac(log N_r(K), -log r). $
若在充分大的时刻，系统在某个有限维映射方向上压缩，则可由覆盖数的迭代得到幂律增长，从而控制吸引子的维数。

#theorem[挤压与指数吸引子][
设连续半群在完备度量空间中有界闭的最终自吸收集 $X$ 上作用，且对某 $T>0$ 存在 $theta in [0,1)$、$L>=0$ 及映入有限维实赋范空间 $F$ 的映射 $Psi$，使
$ d(S_T z_1,S_T z_2) <= theta d(z_1,z_2) + L norm(Psi(z_1)-Psi(z_2)). $
则 $omega(X)$ 是紧致全局吸引子并具有有限上盒维数；记 $d=dim F$，有显式界
$ overline("dim")_B omega(X) <= d frac(log lr( 1 + frac(8L,1-theta) ), -log lr( frac(1+theta,2) )). $
同样的压缩估计给出 $X$ 中吸引子的有限维数界。若离散时刻的吸引集可由 Banach 平滑–压缩分解构造，并关于时间具有 Hölder 正则性，则可提升为连续指数吸引子，其维数同受此界控制。
]

此外，渐近光滑还可由两类判据得到：一是 Khanmamedov–Chueshov–Lasiecka 型 $Psi$ 判据，二是“压缩加序列预紧”判据。严格 Lyapunov 函数沿轨道单调不增，LaSalle 不变性原理断言其极限集中只含常点。Koopman 算子 $K_t g=g compose S_t$ 把半群作用转置为函数空间上的作用；生成元特征函数按 $e^(lambda t)$ 演化，而 $L^2(mu)$ 拉回有界当且仅当推前测度满足 $mu compose T^(-1) <= C^2 mu$。持久性理论用正集 $X_+=\{x in X: rho(x)>0\}$ 与“偏移–恢复”估计，在紧性条件下把弱持久提升为一致持久。可逆性则迫使可逆概率测度集中于常点集：平移半群没有可逆概率测度，平面旋转的圆周均匀测度虽不变却不可逆。线性指数收缩流 $S_t(x)=e^(-gamma t)x$（$gamma>0$）以 $\{0\}$ 为全局及指数吸引子；平稳流在非平凡空间中则没有紧致吸引集。
