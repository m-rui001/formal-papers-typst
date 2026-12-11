== 芬斯勒几何：闵可夫斯基范数、曲率与针分解

#definition[闵可夫斯基范数与基本张量][设 $E$ 为有限维实内积空间。函数 $F:E->bb(R)$ 称为闵可夫斯基范数，若它非负、在 $0$ 处取零、在非零向量上严格为正、在 $E without lr(\{0\})$ 上正 $1$-齐次且光滑，并且平方能量的 Hessian
$ g_y(u,v)=frac(1,2) D_y^2 lr((F^2))(y)(u,v) $
正定；$g_y$ 称为 $F$ 的基本张量。族 $F(x,y)$ 逐点为闵可夫斯基范数且在 $U times (E without lr(\{0\}))$ 上光滑时，称为开集 $U$ 上的光滑 Finsler 度量。]

基本张量在平方能量二阶可微处对称，并在线性映射的预复合下按双线性方式拉回；沿浸入拉回闵可夫斯基范数与光滑 Finsler 度量，仍得到相应对象。内积空间上的范数是闵可夫斯基范数，常值度量光滑当且仅当其纤维是闵可夫斯基范数。两个闵可夫斯基范数线性等价，当且仅当某个线性等价把一个的示性集 $lr(\{y | F(y)=1\})$ 映到另一个的示性集。

#theorem[剖面正则性与强凸性][设 $A$ 为正定对称矩阵，$b$ 为余向量，记 $alpha(y)=sqrt(lr((chevron.l y,A y chevron.r)))$，$q=chevron.l b,A^(-1)b chevron.r$。若剖面函数 $phi$ 在 $lr([-sqrt(q),sqrt(q)])$ 上光滑，且
$ phi>0, quad phi-s phi'>0, quad phi-s phi'+(q-s^2)phi''>0, $
则 $F(y)=alpha(y)phi(lr((chevron.l b,y chevron.r))/alpha(y))$ 是闵可夫斯基范数。取 $phi(s)=(1-s)^(-1)$ 得 Matsumoto 斜率度量 $alpha^2/(alpha-beta)$；维数 $n>=2$ 时它是闵可夫斯基范数当且仅当 $q<1/4$，此界精确。Randers 剖面 $phi(s)=1+s$ 对 $q<1$ 正则，并具有闭式的对偶剖面。]

强凸性判据由基本张量的显式公式与剖面函数的正则性直接得到；Matsumoto 度量在 $b=0$ 时退化为黎曼范数，在 $b=1/4$ 的三维模型上不可逆且 Cartan 张量非零，故与欧氏范数不等价。

#theorem[喷射、联络、曲率与 S-曲率][设 $F$ 为开集 $U subset bb(R)^n$ 上的光滑 Finsler 度量。由 Euler–Lagrange 方程确定测地喷射 $G(x,y)$，并令 $N=D_y G$、$Gamma=D_y N$、$B=D_y Gamma$ 依次为非线性联络、Berwald 联络与 Berwald 曲率。Riemann 曲率自同态 $R_xi$ 关于速度正 $2$-齐次，满足 $R_xi(xi)=0$ 与 $g_xi(R_xi u,xi)=0$；旗曲率
$ K(x,xi,u)=frac(g_xi(R_xi u,u), g_xi(xi,xi)g_xi(u,u)-g_xi(xi,u)^2) $
的分母在 $xi$ 与 $u$ 不共线时为正。标量旗曲率为 $K$ 时
$ op("Ric")(x,xi)=(n-1)K(x,xi)F(x,xi)^2, $
二维时恒有 $K=op("Ric")/F^2$。相对体积密度 $sigma$ 的畸变
$ tau_sigma(x,y)=op("log") frac(sqrt(op("det")g(x,y)),sigma(x)) $
的竖直微分是 Cartan $1$-形式，而 $S$-曲率满足 Chern–Shen 恒等式
$ S_sigma(x,y)=op("div")_y G(x,y)-d(op("log") sigma)_x(y). $
各向同性 $S$-曲率推出各向同性平均 Berwald 曲率；在光滑黎曼度量下二者连同畸变一并恒为零。]

#proof[曲率的齐次性与径向零化来自 Euler 恒等式对速度求导，旗曲率分母的正性即角张量的正定性。Chern–Shen 恒等式把 $S$-曲率展开为喷射的竖直散度与体积密度的对数导数之差，再对速度求二阶导数即得平均 Berwald 曲率的相应刻画。]

对偶一侧，$F^*(xi)=op("sup")_(y!=0)lr((chevron.l xi,y chevron.r))/F(y)$ 非负、次可加、正齐次并与欧氏范数等价，满足 $chevron.l xi,y chevron.r<=F^*(xi)F(y)$。当 $F^2$ 严格凸时，Legendre 映射 $cal(L)_F(y)=F(y)nabla F(y)$ 在非零向量上单射，满足 $F^*(cal(L)_F(y))=F(y)$，其逆连续且
$ D lr((frac(1,2)(F^*)^2))(xi)(v)=chevron.l cal(L)_F^(-1)(xi),v chevron.r, $
特别地 $F(nabla F^*(x))=1$。可逆常数 $lambda_F=op("sup")_(y!=0)F(-y)/F(y)$ 等于 $1$ 当且仅当 $F$ 可逆，而函数 $f$ 的 Finsler 梯度 $nabla_F f(x)=cal(L)_(F_x)^(-1)(nabla f(x))$ 满足 $chevron.l nabla f(x),v chevron.r<=F_x(nabla_F f(x))F_x(v)$。与规范 $N$ 相伴的极对偶体 $cal(B)_N=lr(\{y | abs(lr((chevron.l x,y chevron.r)))<=N(x) "对所有" x\})$ 是紧凸体，原点为其内点；在其上积分得到的二阶矩内积对称正定，并为保 $N$ 的线性自同构所保持。

对 Randers 度量 $F=alpha+beta$，刚性结果尤为简洁：它是 Berwald 度量当且仅当 $beta$ 平行，是 Douglas 度量当且仅当 $beta$ 闭，维数 $n>=2$ 时是 Landsberg 度量当且仅当它是 Berwald 度量；闭 $beta$ 情形下 Riemann 曲率与 Ricci 曲率具有射影变换形式的显式分解。

#theorem[针分解与 Bakry–Ledoux 不等式][设 $(M,F,frak(m))$ 为 $n>=1$ 维前向完备的光滑 Finsler 测度空间，$op("Ric")_infinity>=K>0$。若每个有界可测、紧支、零均值函数都容许 Klartag–Ohta 平衡针分解，则对任意可测集 $E$ 有
$ frak(m)^+(E)>=sqrt(K) I lr((frac(frak(m)(E),frak(m)(M)))), $
其中 $I$ 为高斯等周剖面；对反向度量有相应版本。单根针的参数密度 $h(t)=op("exp")(-tau(t))J(t)$ 满足
$ op("log")h(t)-op("log")h(t_0)<=m(t_0)(t-t_0)-frac(K,2)(t-t_0)^2, $
从而得到 Caffarelli 型分位数收缩；在畸变有界时，沿针的体积密度与双曲比较函数之幂的比单调。]

#proof[一维针上的对数凹性由 $op("Ric")_infinity$ 的下界经 Riccati 型比较导出，再与高斯分布的等周剖面及分位数函数的凹性结合即得收缩不等式；流形层面的结论由平衡针分解逐针积分得到。]
