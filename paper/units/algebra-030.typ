== 仿射超代数 $hat(A)(1,1)$、Bianchi 分类与 Lie 双导子

在 $M_4(bb(C))$ 上取 $(2,2)$ 分块奇偶，并令
$ op("str")(A)=A_(0 0)+A_(1 1)-A_(2 2)-A_(3 3) $。
超迹为零的矩阵构成 $frak("sl")(2|2)$，其标量中心为 $bb(C)I$，故
$ frak("psl")(2|2)=frak("sl")(2|2)/bb(C)I $。
令 $hat(A)(1,1)$ 为 $frak("psl")(2|2)$ 的 Laurent 环部分与中心元 $K$、伸缩导子 $d$ 的线性直和。它具有由负幂零部分、Cartan 部分和正幂零部分组成的标准三角分解。其 Cartan 子代数是四维的，以 $(Lambda_0,theta,alpha_2,delta)$ 为基；有限 Cartan 子代数是对角超迹零矩阵模去标量直线所得的二维空间。在坐标 $u=(u_0,u_theta,u_2,u_delta)$ 下，不变对称非退化形式为
$ B(u,v)=u_0v_delta+u_d e l t a v_0+2u_t h e t a v_theta-2u_2v_2 $。
简单根与 Weyl 向量取为
$ alpha_0=delta-theta, quad alpha_1=alpha_3=frac(theta-alpha_2,2), quad rho=-frac(alpha_1+alpha_3,2) $，
其 Gram 矩阵正是对称化 Cartan 矩阵。

对非迷向根 $alpha$，权 $u$ 称为在 $alpha$ 处可积，若
$ B(alpha,alpha)!=0, quad frac(2B(u,alpha),B(alpha,alpha))in bb(N) $。
在 $alpha_0$ 处，这等价于 $B(u+rho,alpha_0)$ 为正整数。基准权为
$ Lambda^{[K(m),m_2]}=-m L a m b d a_0-frac(m_2,2)(alpha_1+alpha_3) $；
主可容许权由四类简单子集 I–IV 及点作用给出，其级为 $-m/M$。谱流扭曲为
$ w_0=r_(alpha_2)t_(alpha_2/2) $。
取 $x_(upright("QHR"))=theta/2$，量子约化的中心荷、荷与共形权分别为
$ c_lambda=-6(B(lambda,delta)+1), quad s_lambda=-B(lambda,alpha_2) $，
$ h_lambda=frac(B(lambda_(upright("fin")),lambda_(upright("fin"))+2rho),2B(lambda,delta))-B(lambda_(upright("fin")),x_(upright("QHR"))) $，
而 $s_lambda^(upright("tw"))=-B(w_0lambda,alpha_2)-1$、$h_lambda^(upright("tw"))=h_lambda-s_lambda/2+c_lambda/24$。

以 $B(lambda,-)$ 定义权泛函。对权 $lambda$ 与奇偶 $p_0$，记相应不可约最高权模为 $L(lambda;p_0)$。其正、负特征标及 Weyl–Kac 分母分别记作 $op("ch")^(+)$、$op("ch")^(-)$ 与 $hat(R)^(+)$、$hat(R)^(-)$；分母由 $eta$ 函数和 Jacobi theta 函数给出。收敛域 $cal(W)$ 由
$ 0<op("Im")z_1, quad op("Im")(z_1+z_2)<0, quad op("Im")(z_1-z_2)<op("Im")tau $
确定。相应 Appell 函数记为 $Phi_(m,s)$，其椭圆变量 $w_1,w_2,t$ 由可容许类型确定。

#theorem[最高权模、特征标与最小量子约化][
每个 $L(lambda;p_0)$ 的权空间均有限维；在 $cal(W)$ 上，两个分母均非零，且每个最高权模的特征标权级数绝对收敛。若 $lambda$ 在 $alpha_0$ 处可积，则沿正则化量子约化射线趋于该墙时，特征标具有有限径向边界极限。

在 $M=1$、$m>0$ 且 $m_2<=m$ 时，整数级相对可积非典型模满足
$ hat(R)^(+)op("ch")^(+)_(L(Lambda^{[K(m),m_2]};0))=(-1)^(m_2+1)Phi_(m,m_2+1)(tau,w_1+1/2,w_2+1/2,t) $，
$ hat(R)^(-)op("ch")^(-)(L(Lambda^{[K(m),m_2]};0))=Phi_(m,m_2+1)(tau,w_1,w_2,t) $。

若 $lambda_0!=0$ 且 $B(lambda+rho,lambda+rho)=0$，则对 NS 与 R 两个扇区，最小量子约化模 $H(L(lambda;p_0))$ 存在，并具有正能权分解及 Euler–Poincaré 特征标特化。主可容许权在 $alpha_0$ 处不可积时，约化模不可约；在 $alpha_0$ 处可积时，两个扇区的约化模均为零。正能、有限权空间且正特征标可和的模，若其正特征标在 $(i,-i/4)$ 处为零，也必为零。
]

#proof[
以 $alpha_0$ 对应的 $frak("sl")_2$ 三元组和抛物幂零理想的根向量族构造 PBW 张成集；对固定权仅出现有限多个单项式指标。分母的 theta 乘积表示给出收敛域上的非零性与绝对收敛，而 $alpha_0$ 可积性保证根子代数局部有限，从而得到墙上的有限极限。量子约化部分使用 Euler–Poincaré 特征标特化；沿正则化射线分母趋于零，再结合正特征标消失判据即可推出约化模消失。
]

对一般 $M>=1$，四类主可容许权的相应特征标公式仍是猜想；离开 $cal(W)$ 时，即使在可积情形，特征标等式也会失效。

三维实 Lie 代数的 Behr 参数为 $(a,n_1,n_2,n_3)$，并满足 Jacobi 条件 $a n_1=0$。在标准基下，
$ lr([e_1,e_2])=n_3e_3-a e_2, quad lr([e_2,e_3])=n_1e_1, quad lr([e_3,e_1])=n_2e_2+a e_3 $。
参数 $a=0$ 给出幺模的 A 类：I、II、VI₀、VII₀、VIII、IX；$a!=0$ 给出非幺模的 B 类：III、IV、V、VIₕ、VIIₕ。另一套模型采用伴随算子的 Jordan 标准形参数化。

#theorem[Bianchi–Behr 分类][
每个三维实 Lie 代数均同构于某个 Bianchi–Behr 型代数，而且该型唯一；不同型给出的 Lie 代数互不同构。其导出理想的维数在 I 型为 $0$，在 II、III 型为 $1$，在 IV、V、VI₀、VII₀、VIₕ、VIIₕ 型为 $2$，在 VIII、IX 型为 $3$。相应代数阿贝尔当且仅当类型为 I，幂零当且仅当类型为 I 或 II，可解当且仅当类型不是 VIII 或 IX。Jordan 标准形参数化中的每个模型均同构于一个 Bianchi–Behr 模型。
]

#proof[
取适配导出理想及伴随算子的基，将问题化为二维算子的 Jordan 标准形分类。导出理想维数、幂零性、可解性以及伴随算子在导出理想上的迹和行列式分离了其余类型。
]

其中 II 型是三维 Heisenberg 代数，III 型是一维仿射代数与一维交换代数的直积，IV 型是三维 Jordan 可解代数，VIII 型同构于 $frak("sl")_2(bb(R))$，IX 型同构于 $frak("so")(3)$。

设 $R$ 为交换环，$L$ 为 Lie $R$-代数，$M$ 为 $L$-模。$R$-双线性映射 $phi:L times L -> M$ 称为双导子，若
$ phi(x,lr([y,z]))=lr([y,phi(x,z)])-lr([z,phi(x,y)]) $，
$ phi(lr([y,z]),x)=lr([y,phi(z,x)])-lr([z,phi(y,x)]) $。
对称双导子满足 $phi(x,y)=phi(y,x)$。伴随值对称双导子等价于 $A_(upright("BD"))$ 结构，即交换双线性乘积满足
$ phi(x,lr([y,z]))=lr([phi(x,y),z])+lr([y,phi(x,z)]) $。
若还满足
$ phi(lr([x,y]),z)=phi(x,phi(y,z))-phi(y,phi(x,z)) $，
则称为交换后 Lie 结构。Lie 括号本身给出典范双导子；对称性、$A_(upright("BD"))$ 结构在标量扩张以及 Lie 代数与模的同构搬运下均保持。

#theorem[半单代数上的消失与根包含][
设 $K$ 为特征零域。若 $S$ 是有限维半单 Lie 代数，$M$ 是有限维 $S$-模，则从 $S$ 到 $M$ 的每个对称双导子均为零；特别地，$S$ 上的每个 $A_(upright("BD"))$ 结构和交换后 Lie 结构均为零。若 $L$ 是有限维 Lie 代数，则每个伴随值对称双导子以及每个 $A_(upright("BD"))$ 结构都取值于可解根；更一般地，双导子只要有一个变元属于可解根，其值便属于幂零根。
]

#proof[
将有限维模分解为换位子模与不变子模，并利用分裂 Cartan 子代数由余根生成、半单代数由 $frak("sl")_2$ 三元组生成。满足交换作用关系的线性映射在标准不可约 $frak("sl")_2$ 模上消失，由此得到半单情形。根包含结论则由可解根、幂零根与 Levi 分解推出。
]

例如，$frak("sl")_2(bb(Q))$ 上的括号是非零但非对称的双导子；一维交换 Lie 代数上的域乘法则给出非零的交换后 Lie 结构。
