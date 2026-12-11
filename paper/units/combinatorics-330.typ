== 基于度的拓扑指标：一般框架、界与树的极值

设 $G$ 为有限简单图，顶点集为 $V$，边集为 $E(G)$，记 $d_u$ 为顶点 $u$ 的度，$n=|V|$，$m=|E(G)|$。化学图论中的绝大多数指标都是对边求和或求积，权重只依赖边两端的度。

#definition[基于度的加性指标与乘法指标][设 $w:bb(N) times bb(N) -> bb(R)$ 对两个变元对称。称
$ X_w(G) = sum_(u v in E(G)) w(d_u, d_v) $
为 $G$ 的基于度的加性拓扑指标；把右端的求和换成求积，即得相应的乘法型指标。]

这一框架囊括了第一 Zagreb 指标 $M_1(G)=sum_(u v in E(G))(d_u+d_v)$、遗忘指标 $F(G)=sum_(u v in E(G))(d_u^2+d_v^2)$、Sombor 指标 $"SO"(G)=sum_(u v in E(G))sqrt(d_u^2+d_v^2)$，以及第一超 Zagreb 指标 $"HM"_1(G)=sum_(u v in E(G))(d_u+d_v)^2$ 与约化第二 Zagreb 指标 $"RM"_2(G)=sum_(u v in E(G))(d_u-1)(d_v-1)$，后两者满足 $"HM"_1(G)=F(G)+2M_2(G)$ 与 $"RM"_2(G)=M_2(G)-M_1(G)+m$。同属这一框架的还有原子键连通性指标 $"ABC"(G)$、原子键和连通性指标 $"ABS"(G)=sum_(u v in E(G))sqrt((d_u+d_v-2)/(d_u+d_v))$、增广 Sombor 指标 $"ASO"(G)=sum_(u v in E(G))sqrt((d_u^2+d_v^2)/(d_u+d_v-2))$、广义 Randić 指标 $R_alpha(G)=sum_(u v in E(G))(d_u d_v)^alpha$（经典情形取 $alpha=-1/2$）、广义和连通性指标 $chi_alpha(G)=sum_(u v in E(G))(d_u+d_v)^alpha$、几何-算术指标 $"GA"(G)=sum_(u v in E(G))(2sqrt(d_u d_v))/(d_u+d_v)$，以及对称除度指标 $"SDD"(G)$、其倒数 $"ISDD"(G)$ 与双曲 Sombor 指标等。这些指标在图同构下不变；核非负的指标（如 $"ABS"$、$"HM"_1$、$"RM"_2$）对生成子图单调，而 $"ABS"$ 在连通图上对加边严格递增。在 $d$-正则图上它们都有闭式，例如 $R(G)=n/2$（$d>=1$），$"ASO"(C_n)=2n$。

#lemma[端点求和与端点乘积恒等式][对任意函数 $f:V -> bb(R)$，
$ sum_(u v in E(G))(f(u)+f(v)) = sum_(u in V) d_u f(u), quad product_(u v in E(G)) f(u)f(v) = product_(u in V) f(u)^(d_u). $
]

#proof[每条边恰在其两个端点处各贡献一次，故按顶点归并即可；乘积情形同样按顶点收集因子。]

取 $f(u)=d_u$ 得经典恒等式 $M_1(G)=sum_(u in V)d_u^2$；乘法型指标满足 $"SO"_Pi(G)=sqrt("F"_Pi(G))$ 与 $Pi_2(G)=product_(u in V)d_u^(d_u)$。在补图上重复这一论证，得到余指标的基本公式：第一 Zagreb 余指标满足 $overline(M)_1(G)=2m(n-1)-M_1(G)$，从而它在取补图时不变；遗忘余指标满足 $overline(F)(G)=(n-1)M_1(G)-F(G)$。注意 Sombor 余指标一般不等于补图的 Sombor 指标，例如 $overline("SO")(C_4)=4sqrt(2)$，而 $"SO"(overline(C)_4)=2sqrt(2)$。

记平均度 $bar(d)(G)=2m/n$。由 Cauchy–Schwarz 不等式得到
$ 4m^2 <= n M_1(G), quad M_1(G)^2 <= m "HM"_1(G), quad "SO"(G) <= M_1(G) <= sqrt(2)"SO"(G). $
第一个不等式取等当且仅当 $G$ 正则。精确的上界由下述定理给出。

#theorem[de Caen 上界][若 $n>=2$，则
$ M_1(G) <= (2m^2)/(n-1)+m n-2m. $
等号成立当且仅当 $G$ 是空图、完全图、星图或星图的补图；在连通图上，等号成立当且仅当 $G$ 是星图或完全图。]

#proof[令松弛量 $Delta_("dC")(G)=2m^2+m(n-1)(n-2)-(n-1)M_1(G)$，则不等式等价于其非负性。论证的关键是删点恒等式 $sum_(v in V)M_1(G-v)=(n-3)M_1(G)+2m$ 以及松弛量的相应关系 $sum_(v in V)Delta_("dC")(G-v)=(n-4)Delta_("dC")(G)$；松弛量在空图、完全图与星图上为零，且在取补图时不变。]

图的度离散程度由若干不规则度量刻画：Albertson 不规则度 $"irr"(G)=sum_(u v in E(G))abs(d_u-d_v)$，$sigma$-不规则度 $sigma(G)=sum_(u v in E(G))(d_u-d_v)^2$，全不规则度 $sigma_t(G)$ 对所有无序顶点对求和，度方差为 $"Var"(G)=1/n sum_(u in V)(d_u-bar(d)(G))^2$。

#proposition[不规则度量之间的比较][有 $"irr"(G)<=sigma(G)<=sigma_t(G)$，并且 $sigma(G)=sigma_t(G)$ 当且仅当任意两个不相邻的顶点度数相等。此外 $sigma_t(G)=n^2"Var"(G)$，故 $sigma_t(G)=0$ 当且仅当 $G$ 正则；对树，$sigma(G)=sigma_t(G)$ 当且仅当该树是星图。]

#proof[前两个不等式逐项比较即可；把全不规则度按有序对重写并展开平方即得方差恒等式。]

互补第二 Zagreb 指标 $"cM"_2(G)=sum_(u v in E(G))abs(d_u^2-d_v^2)$ 与这些度量紧密相关：$3"irr"(G)<="cM"_2(G)<=2Delta(G)"irr"(G)$，且 $"cM"_2(G)<=F(G)$；在路 $P_n$（$n>=3$）上有 $"irr"(P_n)=2$。若按度对给边分类，记 $m_(i,j)(G)$ 为度对为 $lr(\{i,j\})$ 的边数，则对至少有两个顶点的连通图有 $sum_(i<=j)(1/i+1/j)m_(i,j)(G)=n$，其中求和取遍 $1<=i<=j<=Delta(G)$；连通性不可省略。

另一类指标依赖顶点间的距离。给定 $alpha in bb(R)$，顶点 $u$ 的广义接近度为 $C_alpha(u)=sum_(v!=u,\ d_G(u,v)<infinity) alpha^(d_G(u,v))$，图指标为 $C_alpha(G)=sum_(u in V)C_alpha(u)$；取 $alpha=1/2$ 得到接近度 $C(G)$。Gutman 的成对距离不变量为 $phi_f(G)=1/2 sum_(u!=v,\ d_G(u,v)<infinity) f(d_G(u,v))$，当 $alpha>0$ 时有 $C_alpha(G)=2phi_f(G)$，其中 $f(x)=alpha^x$。同一类的指标还有超 Wiener 指标 $"WW"(G)=1/4 sum_(u,v)(d_G(u,v)+d_G(u,v)^2)$ 与 Harary 指标 $H(G)=1/2 sum_(u,v)d_G(u,v)^(-1)$。

#theorem[树的极值：路、贪心树与交替贪心树][设 $f$ 在 $[1,n-1]$ 上反单调，则在 $n$ 个顶点的所有树中，路 $P_n$ 使 $phi_f$ 最小；特别地，当 $0<alpha<=1$ 时路使 $C_alpha$ 最小。另一方面，设 $d$ 为给定的内部度序列（各分量至少为 $2$），$f$ 为交叉核，则在具有内部度序列 $d$ 的所有树中，贪心树使 $sum_(u v in E(G))f(d_u,d_v)$ 最大，交替贪心树使其最小。]

#proof[距离情形的证明是树的极值变换，核心在于 $f$ 的反单调性。贪心树的情形依赖以顶点识别方式把一棵子树嫁接到另一棵树的叶上，并沿广度优先的层作交换；交替贪心树的情形则把树逐步化归为两层星形结构再作比较。]

贪心树按广度优先次序实现给定的内部度序列，其阶为 $2+sum_i (d_i-1)$，内部顶点的度沿该次序不增。交替贪心树一般不唯一，但它们有相同的边度重数，因而对任何对称核给出相同的边权和；例如内部度序列 $[4,3,3,3,2,2]$ 就有两棵不同构的交替贪心树。沿用同样的嫁接与分解手法还可得到：以 $1/d_u$ 为顶点权时，$(r,s)$-双正则图的 Randić 指标为 $R(G)=sqrt(r s)/(r+s) n$。

模糊图 $Gamma=(V,nu,mu)$ 把顶点隶属度 $nu$ 与边隶属度 $mu$ 结合起来。顶点 $u$ 的模糊度为 $mu_u=sum_(v in V)mu(u,v)$，模糊规模为 $m_mu=1/2 sum_(u,v)mu(u,v)$，并满足模糊握手恒等式 $sum_(u in V)mu_u=2m_mu$。相应的模糊指标包括模糊 Sombor 指标 $"SO"^mu(Gamma)$、模糊第一与第二 Zagreb 指标、模糊 Randić 指标与模糊 Nirmala 指标；若给清晰图的每条边赋隶属度 $p$，则 $"SO"^mu(G_p)=p^2"SO"(G)$。模糊补图、不交并、模糊联、笛卡尔积、张量积与字典合成下的模糊度公式也都齐备。
