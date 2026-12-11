== 左支集分布的因果卷积、齐次分布与周期分布

设 $T$ 是直线上的复值分布。若存在 $a in bb(R)$ 使其分布支集含于 $[a, infinity)$，则称 $T$ 左支有界；这样的分布构成复线性空间 $cal(D)'_+(bb(R), bb(C))$，并自然地嵌入全直线上的分布空间。点质量 $delta_c$ 属于其中，平移算子由 $(S_tau T)(phi) = T(x mapsto phi(x + tau))$ 给出，满足 $S_(tau_1 + tau_2) = S_(tau_1) S_(tau_2)$。局部可积函数 $f$ 所确定的正则分布左支有界，当且仅当 $f$ 在某个 $(-infinity, a)$ 上几乎处处为零；若 $f, g$ 分别在 $(-infinity, a)$、$(-infinity, b)$ 上几乎处处为零，则其卷积在 $(-infinity, a + b)$ 上恒为零。

#definition[因果卷积][设 $T, S in cal(D)'_+$，其分布支集分别含于 $[a, infinity)$ 与 $[b, infinity)$。取在 $(-infinity, b - 2]$ 上为零、在 $[b - 1, infinity)$ 上为一的光滑函数 $chi_b$，令
$ (T * S)(phi) = S ( y mapsto chi_b (y) T ( x mapsto phi (x - y) ) ) . $
此定义与截断函数 $chi_b$ 的选取无关，并且 $T * S$ 的分布支集仍含于 $[a + b, infinity)$。]

#theorem[因果卷积的代数结构][因果卷积使 $cal(D)'_+$ 成为交换复代数，单位元为 $delta_0$，且 $delta_a * delta_b = delta_(a + b)$，故每个 $delta_c$ 都是可逆元。又若 $T * S = 0$，则 $T = 0$ 或 $S = 0$，即 $cal(D)'_+$ 是整环。]

#proof[支集的下有界性保证截断只改变一个有界区间上的值，结合律、交换律与截断无关性遂可逐项验证。整环性用光滑磨光核逼近：取支于 $[0, 1/(n+1)]$、质量为一的非负光滑函数 $rho_n$，则 $T * rho_n$ 是光滑函数且逐点趋于 $T$；若 $T * S = 0$，则 $(T * rho_n) * S = 0$，由此推出 $T * rho_n = 0$，再令 $n -> infinity$。]

更具体地，$T$ 与检验函数 $rho$ 的因果卷积是由光滑函数 $x mapsto T(y mapsto rho(x - y))$ 给出的正则分布；若 $rho$ 支于 $[c, infinity)$，则该函数支于 $[a + c, infinity)$。空间 $cal(D)'_+$ 带有由各固定阈值子空间诱导的局部凸 Hausdorff 归纳极限拓扑；在此拓扑下平移与左、右卷积算子均连续，且每个有界集有统一的左支界。光滑因果磨光 $T * rho_n -> T$ 在该拓扑中成立，有限阶梯函数也在其中序列稠密。

转向齐次性。设 $E$ 为有限维实赋范空间，记其维数为 $d$。对非零实数 $r$，分布的伸缩由 $(D_r^* T)(phi) = T(x mapsto phi(r^(-1) x))$ 定义，并满足 $D_(r s)^* = D_r^* D_s^*$ 与 $partial_v D_r^* T = r D_r^* partial_v T$；当 $r > 0$ 时几何拉回为 $sigma_r^* T = r^(-d) D_r^* T$。反射 $R^* T$ 与 $T(x mapsto phi(-x))$ 配对，由此得到偶部与奇部，且每个分布的偶奇分解唯一。径向欧拉算子由转置给出：$(cal(E) T)(phi) = -T(x mapsto D phi(x)(x) + d phi(x))$，在任一基下它等于 $sum_i b_i^* partial_(b_i) T$。

#definition[正齐次分布][设 $Omega subset E$ 为开集，且对一切 $r > 0$ 有 $r Omega subset Omega$。若对每个 $r > 0$ 都有 $D_r^* T = r^(d + lambda) T$，则称 $T$ 在 $Omega$ 上是 $lambda$ 次正齐次的；等价地，$sigma_r^* T = r^lambda T$。]

#theorem[欧拉齐次分布定理][开锥上的分布 $T$ 是 $lambda$ 次正齐次的，当且仅当 $cal(E) T = lambda T$。方向导数使齐次次数降低一，乘以 $mu$ 次正齐次的光滑函数使次数升高 $mu$。]

#proof[在 $r > 0$ 处对 $s mapsto (D_s^* T)(phi)$ 求导，得 $r^(-1) (D_r^* (d T + cal(E) T))(phi)$；把正齐次关系代入即得必要性，反向由沿 $r$ 积分得到。]

于是 $delta_0$ 是 $-d$ 次正齐次的偶分布，其 $k$ 阶方向导数是 $-d - k$ 次正齐次的，奇偶性为 $(-1)^k$。在一维实直线上，零次正齐次实分布恰为正、负半轴特征函数所给分布的线性组合。在非平凡有限维空间上，支于原点且零次正齐次的分布必为零。

最后考虑周期情形。周期为 $T$ 的 $d$ 维环面上的光滑函数在 $C^k$ 半范数族下构成完备的复 Fréchet 代数，并可与单位周期的情形线性同胚地等同；光滑乘法与微分算子由对偶转移到其连续对偶上。

#theorem[周期分布的傅里叶对偶][设周期分布为上述光滑函数空间上的连续复线性泛函，频率 $n$ 的傅里叶指数模记作 $e_n$，并令 $hat(u)(n) = u(e_(-n))$。光滑环面函数的傅里叶系数比 $norm(n)$ 的任意幂衰减得都快，其傅里叶级数在 Fréchet 拓扑中无条件收敛到它本身；反之，任意速降系数序列唯一确定一个光滑环面函数。周期分布的傅里叶系数至多多项式增长，恒有 $u(f) = sum_n hat(u)(-n) hat(f)(n)$，因而傅里叶系数唯一确定周期分布；一个周期分布由光滑函数给出，当且仅当其傅里叶系数速降。]

算子 $P$ 称为全局次椭圆的，如果 $P u$ 光滑总推出 $u$ 光滑；这一性质在可逆光滑指数乘子的共轭下不变。

#theorem[Greenfield–Wallach 判别法][设 $P$ 在傅里叶系数上为乘子，即 $hat(P u)(n) = sigma(n) hat(u)(n)$。则 $P$ 全局次椭圆，当且仅当 $norm(sigma(n))$ 有多项式下界。特别地，二维环面上的实向量场 $D_t + alpha D_x$ 全局次椭圆，当且仅当 $alpha$ 是非刘维尔无理数。]
