== 伪黎曼流形的标架与坐标微积分

伪黎曼几何的局部计算以带符号的内积和适应标架为基础。

#definition[伪欧氏空间与伪正交标架][
设 $epsilon_i in \{1,-1\}$，在 $bb(R)^m$ 上定义
$ chevron.l u,v chevron.r_epsilon = sum_i epsilon_i u_i v_i. $
该双线性型对称且非退化，映射 $u mapsto chevron.l u,dot chevron.r_epsilon$ 是到对偶空间的双射。若 $eta_a^2=1$ 且向量族 $e_a$ 满足
$ chevron.l e_a,e_b chevron.r_epsilon = eta_a delta_(a b), $
则称 $e_a$ 为伪正交标架。此时任一 $v$ 唯一展开为
$ v = sum_a eta_a chevron.l v,e_a chevron.r_epsilon e_a. $
]

沿非退化子流形选取适应标架，可将环境联络分解为切向联络、第二基本形式和形状算子。

#theorem[移动标架结构方程][
设 $M^n$ 非退化地浸入伪欧氏空间，$e_1,...,e_n$ 切向、$e_(n+1),...,e_(n+k)$ 法向组成伪正交标架，环境联络记为 $D$。则存在切向 Levi-Civita 联络 $nabla$、法联络 $nabla^perp$、第二基本形式 $h$ 与形状算子 $A$，使
$ D_(e_ell)e_i = nabla_(e_ell)e_i + h(e_i,e_ell), quad D_(e_ell)e_r = -A_(e_r)e_ell + nabla^perp_(e_ell)e_r. $
第二基本形式对称，并满足 Gauss 方程
$ chevron.l R(X,Y)Z,W chevron.r = chevron.l h(X,W),h(Y,Z) chevron.r - chevron.l h(X,Z),h(Y,W) chevron.r $
及 Codazzi 方程 $(nabla^perp_X h)(Y,Z)=(nabla^perp_Y h)(X,Z)$。
]

坐标微积分由度量矩阵及其 Christoffel 映射给出，并直接产生 Laplace--Beltrami 算子。

#definition[坐标度量与 Laplace--Beltrami 算子][
设 $U subset bb(R)^n$ 开，$g=(g_(i j))$ 为光滑对称非退化矩阵场。其 Levi-Civita 联络的 Christoffel 映射 $Gamma_x(u,v)$ 由 Koszul 恒等式
$ 2 g_x(Gamma_x(u,v),w) = d(g(v,w))_x(u)+d(g(u,w))_x(v)-d(g(u,v))_x(w) $
确定。取几何分析中的负号约定，坐标 Laplace--Beltrami 算子为
$ Delta_g f = -frac(1, sqrt(abs(op("det")(g)))) sum_i partial_i (sqrt(abs(op("det")(g))) sum_j g^(i j) partial_j f). $
对参数映射 $Psi$，将 $g$ 取为第一基本形式 $g_(i j)=chevron.l partial_i Psi,partial_j Psi chevron.r_epsilon$，即得相应的 Laplace 算子；法向量场的导数给出第三基本形式 $"III"_(i j)=chevron.l partial_i N,partial_j N chevron.r_epsilon$，它与第二基本形式通过 Weingarten 关系相联系。
]

体积密度与散度公式把局部坐标计算提升为整体测度论结论。

#theorem[体积密度与散度定理][
设 $(M,g)$ 为任意符号的光滑伪黎曼流形，$G=(g_(i j))$ 为坐标 Gram 矩阵，$rho=sqrt(abs(op("det")(G)))$。换标架时 $rho$ 乘以换基矩阵行列式的绝对值；在坐标卡中
$ rho op("div") X = sum_i partial_i (rho X^i). $
这些局部测度在重叠处相容，因而拼成局部有限且严格正的 Borel 体积测度 $mu_g$。对无边紧流形上的光滑向量场 $X$，有
$ integral_M op("div") X dif mu_g = 0. $
]

#proof[
在坐标卡中由 $rho op("div")X=sum_i partial_i(rho X^i)$ 将散度写成通量散度，再用单位分解把各卡上的等式拼合起来。无边紧流形上每个坐标块的边界通量相互抵消，故积分恒为零。
]

光速超曲面上的主要困难是切空间退化；引入零横截方向后仍可得到稳定的切向分解。

#theorem[光速超曲面的零横截图分解][
设 $L^n$ 是光滑光速超曲面，每点根子空间 $"rad" T_x L$ 为一维，屏幕子空间 $S_x$ 非退化。给定无处为零的局部根方向截面 $xi$，存在唯一归一化零横截 rigging $(xi,N)$。令
$ eta_x(u) = g_N(d iota_x u,N(x)), $
则每个切向量分解为
$ u = P_x(u) + eta_x(u) xi(x), quad ker eta_x = S_x, $
其中 $P_x$ 是沿根方向的屏幕投影。进一步，环境切向量 $w$ 属于 $d iota_x(T_x L)$ 当且仅当 $g_N(w,d iota_x xi(x))=0$，且
$ w - g_N(w,d iota_x xi(x)) N(x) $
落于 $d iota_x(T_x L)$。
]

最后一类具有代表性的几何是中性四维 Walker 度量与 pp-wave 度量。

#example[Walker 度量与 pp-wave 度量][
四维 Walker 流形是符号为 $(2,2)$ 且带光滑秩 $2$ 全零平行分布的伪黎曼流形。局部严格 Walker 度量由一度函数 $f(x^2,x^3)$ 给出，其矩阵的非零元素为 $g_(02)=g_(20)=g_(13)=g_(31)=1$ 与 $g_(23)=g_(32)=f(x^2,x^3)$；该度量每点具有中性标架。另一方面，具有 Brinkmann 坐标的四维 Ricci 平坦 Lorentz 度量局部可写成 pp-wave 标准形
$ -2 dif u dif v + H(u,x) dif u^2 + dif x_0^2 + dif x_1^2. $
作为平坦性的对照，四维 Ricci 平坦伪黎曼流形若存在处处非零的平行向量场或平行 $1$-形式，则必平坦；二维 Ricci 平坦度量也必平坦。
]
