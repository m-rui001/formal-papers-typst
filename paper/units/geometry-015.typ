== 接触流形上的殆切触结构、辛化与曲率

#definition[殆拟切触度量与基本形式][
设 $V$ 为实向量空间。殆切触结构由线性自同态 $phi$、向量 $xi$ 与线性函数 $eta$ 组成，满足
$
eta(xi)=1, quad phi^2(v)=v-eta(v)xi, quad phi(xi)=0, quad eta(phi(v))=0.
$
于是 $"ker" eta=V^(+1)+V^(-1)$，其中 $V^(+1)$、$V^(-1)$ 为 $phi$ 的 $+1$、$-1$ 特征子空间。若非退化对称双线性型 $g$ 满足
$
g(phi u,phi v)=-g(u,v)+eta(u)eta(v),
$
则 $(phi,xi,eta,g)$ 称为殆拟切触度量结构，其基本 $2$-形式为 $Phi(u,v)=g(u,phi v)$。若 $g$ 正定且满足
$
g(phi u,phi v)=g(u,v)-eta(u)eta(v),
$
则称相应的结构为殆拟切触 Riemann 结构。
]

有限维非退化情形下，$V^(+1)$ 与 $V^(-1)$ 由 $g$ 对偶而等维，故 $op("dim") V=2n+1$。取基使 $g(E_i^+,E_j^-)=delta_(i j)$，并与 $xi$ 共同张成 $V$，即得 Artin 标架；此时
$
(eta and Phi^n)(xi,E_0^+,E_0^-,dots,E_(n-1)^+,E_(n-1)^- )=(-1)^n n!,
$
故顶形式 $eta and Phi^n$ 不为零。Riemann 情形下，置 $F(u,v,w)=g((nabla_u phi)v,w)$，则 $F$ 对后两变量对称，并恒有 11 个分量的分解 $F=sum_(k=1)^(11)F^k$；三维时仅七个分量可能出现，平坦模型属于全零类。双曲 Heisenberg 群 $bb(R)^n times bb(R)^n times bb(R)$ 上的标准左不变接触形式在每点切空间给出典范殆切触结构，其 Reeb 向量为 $(0,0,-1)$，并与外微分相容；相应左不变度量的符号为 $(n,n+1)$。

#definition[辛化与 SFT 型殆复结构][
设 $M$ 为光滑流形，$alpha$ 为其上光滑 $1$-形式。在辛化 $bb(R) times M$ 上，令 $partial_r$ 为径向平移生成元，$R_alpha$ 为 Reeb 向量场，并置
$
omega_alpha = upright("d")(e^r alpha).
$
若殆复结构 $J$ 与 $r$ 平移无关、$J partial_r=R_alpha$、保持由 $"ker" alpha$ 给出的水平子分布，且在 $"ker" alpha$ 上与 $upright("d")alpha$ 相容，则称 $J$ 为 $alpha$ 的 SFT 型殆复结构；它诱导双线性型 $g_J(u,v)=omega_alpha(u,J v)$。
]

#theorem[辛化判定与相容性][
$omega_alpha$ 为辛形式当且仅当 $alpha$ 是接触形式。若 $alpha$ 为接触形式，则任一 SFT 型殆复结构 $J$ 都与 $omega_alpha$ 相容，且 $g_J$ 为正定 Riemann 度量。$S^3$ 上标准接触形式诱导的 $J$ 即为例；取 $-J$ 会破坏 $J partial_r=R_alpha$ 与水平相容性。
]

#proof[
外微分给出
$
upright("d")omega_alpha=e^r upright("d")r and alpha+e^r upright("d")alpha,
$
故最高外幂非零等价于接触条件。将 $J$ 按径向与水平部分分解代入 $omega_alpha(v,J v)$，即得相容性；取 $-J$ 时两部分的符号同时反转，故失败。
]

对光滑 $1$-形式 $alpha$，定义
$
Upsilon_(alpha,n)=alpha and (upright("d")alpha)^n, quad Omega_(alpha,n)=1/(n!) Upsilon_(alpha,n).
$

#theorem[接触体积形式与刘维尔散度][
在 $2n+1$ 维流形上，$alpha$ 为接触形式当且仅当 $Omega_(alpha,n)$ 处处非零。若 $beta=f alpha$，则 $Upsilon_(beta,n)=f^(n+1)Upsilon_(alpha,n)$，$Omega_(beta,n)$ 同式变换。若 $X_f$ 为 $f$ 的接触 Hamilton 向量场，则
$
cal(L)_(X_f) Omega_(alpha,n)=(n+1)(R_alpha f)Omega_(alpha,n).
$
因此 Reeb 流保持 $Omega_(alpha,n)$；在无边流形上，$cal(L)_(X_f)Omega_(alpha,n)=0$ 当且仅当 $R_alpha f=0$。在 $(bb(R)^3,upright("d")z-x upright("d")y)$ 上，$f=z$ 给出 $cal(L)_(X_f)Omega=2Omega$，而 $f=x$ 给出零。
]

#proof[
用 Cartan 公式展开 $cal(L)_(X_f)$ 在 $alpha$ 与 $(upright("d")alpha)^n$ 乘积上的作用，水平交叉项相消，Reeb 方向留下 $(R_alpha f)alpha$，楔积的 $n+1$ 个位置给出系数 $n+1$。Reeb 场的收缩为零，故其流保持体积。
]

另以 $psi$ 记几乎接触结构的自同态，要求 $psi^2(v)=-v+eta(v)xi$ 且 $g(psi u,psi v)=g(u,v)-eta(u)eta(v)$；基本形式仍记 $Phi(u,v)=g(u,psi v)$。若 $upright("d")eta=Phi$，称接触度量；若关联锥殆复结构的 Nijenhuis 张量为零，称正规。

#theorem[Sasakian 刻画与曲率恒等式][
有限维 Hausdorff 流形上的殆切触度量结构为 Sasakian（接触度量且正规）当且仅当对任意光滑向量场 $X,Y$ 有
$
(nabla_X psi)Y = chevron.l X,Y chevron.r xi - eta(Y)X,
$
也等价于 $1$-Sasakian。此时 $nabla_u xi=-psi u$，$xi$ 为 Killing 场，且任意维有
$
R(u,v)xi=eta(v)u-eta(u)v, quad "Ric"(u,xi)=(op("dim") M-1)eta(u),
$
$
"Ric"(psi u,psi v)="Ric"(u,v)-(op("dim") M-1)eta(u)eta(v).
$
奇数维圆球面 $S^(2n+1)$ 上由环境空间正交复结构诱导的典范结构即为 Sasakian。
]

三维 trans-Sasakian 流形以结构函数 $(alpha,beta)$ 表示；相容条件为 $xi(alpha)+2alpha beta=0$，常类型 $(a,b)$ 时 Ricci 与曲率张量具有标准形式，Nil 几何的标量曲率为 $-1/2$。对于 Sasaki-like 几乎接触 B-度量，相伴度量的标量曲率满足 $tilde(tau)=-tau^*+2n$，接触位似变换
$
g_(p,q)(u,v)=p g(u,v)+q tilde(g)(u,v)+(1-p-q)eta(u)eta(v), quad p^2+q^2!=0,
$
保持 Sasaki-like 性且不改变 Ricci 张量。

最后，广义接触结构的正规性可表述为相应极大各向同性子丛在 Courant 括号下封闭。

#theorem[乘积广义接触结构的可积性][
设 $cal(P)_1,cal(P)_2$ 为 $M_1,M_2$ 上的正规广义接触结构，则其在 $M_1 times M_2$ 上诱导的乘积广义殆复结构是 Courant 可积的；其 $+i$ 特征子丛由两因子的 $+i$ 子丛的外直和提升给出，并在 Courant 括号下封闭。
]
