== 浮点舍入、消去与精确算术

#definition[标准相对舍入][
设 $u >= 0$。若存在实数 $delta$ 使
$ abs(delta) <= u, quad x_hat = x (1 + delta), $
则称 $x_hat$ 为 $x$ 的 $u$-相对舍入，并记作 $op("fl")(x)$。对 $0 <= n u < 1$，定义误差因子
$ gamma_n(u) = frac(n u, 1 - n u), quad gamma(t,u)=frac(t u, 1-t u). $
]

#theorem[乘积扰动与前向误差][
设 $0 <= u$、$n u < 1$，且 $abs(delta_i) <= u$。则
$ abs(product_(i=1)^n (1+delta_i)-1) <= gamma_n(u). $
若从左至右以每步相对误差不超过 $u$ 的舍入计算和与内积，记结果为 $hat S$、$hat P$，则
$ abs(sum_(i=1)^n x_i - hat S) <= gamma_(n-1)(u) sum_(i=1)^n abs(x_i), $
$ abs(sum_(i=1)^n x_i y_i - hat P) <= gamma_n(u) sum_(i=1)^n abs(x_i) abs(y_i). $
又有 $(1+u)^n -1 <= gamma_n(u)$，且它减去 $n u$ 后为 $O(u^2)$。
]
#proof[
关键是把每个因子展开，并以 $(1+u)^n-1$ 控制所有一阶及高阶项；该式不超过 $gamma_n(u)$。求和时第一个加数没有加法误差，其后每步至多引入一个相对误差，故把 $n$ 换成 $n-1$；内积先对每个乘积舍入，再作累加，共 $n$ 层。二项余项由 $(1+u)^n$ 的展开式直接得到。
]

对不全为零的 $a,b$，定义消去比
$ rho(a,b) = frac(abs(a-b), abs(a)+abs(b)), $
并约定 $rho(0,0)=0$。它落在 $[0,1]$ 内，对称且在非零数乘下不变。若 $a != b$、$abs(Delta a) <= eta abs(a)$、$abs(Delta b) <= eta abs(b)$，则减法相对误差满足
$ frac(abs((a+Delta a)-(b+Delta b)-(a-b)), abs(a-b)) <= frac(eta, rho(a,b)). $
对一般乘性扰动，在任一赋范环中有
$ norm((A+Delta A)(B+Delta B)-A B) <= norm(A)norm(Delta B)+norm(Delta A)norm(B)+norm(Delta A)norm(Delta B). $
若 $A B != 0$、$norm(Delta A) <= eta chi_A norm(A)$、$norm(Delta B) <= eta chi_B norm(B)$，右端除以 $norm(A B)$ 即得到含因子 $norm(A)norm(B)/norm(A B)$ 的相对扰动界。

#definition[二进浮点网格与最近偶数舍入][
固定精度 $p>=1$，置 $u_p=2^(-p)$、$epsilon_p=2^(1-p)$。对 $x!=0$ 令
$ e(x)=floor(log_2 abs(x)), quad Delta_p(x)=2^(e(x)+1-p), $
并令 $Delta_p(0)=0$。若 $x=0$，或存在整数 $k,m$ 使
$ 2^(p-1) <= abs(m) < 2^p, quad x = m 2^(k+1-p), $
则称 $x$ 属于精度 $p$ 的二进浮点网格。最近偶数舍入 $op("RN")_p$ 定义为
$ op("RN")_p(x) = Delta_p(x) op("roundEven")(x / Delta_p(x)) quad (x != 0), $
其中 $op("roundEven")$ 取最接近整数，恰在半整数时取偶数。
]

#theorem[舍入界与吸收阈值][
设 $p>=1$。对任意实数 $x$，$op("RN")_p(x)$ 属于二进浮点网格；它等于 $x$ 当且仅当 $x$ 本身在网格上。并且
$ abs(op("RN")_p(x)-x) <= frac(Delta_p(x),2), $
故非零时相对误差不超过 $u_p$。当 $p>=2$ 且 $0<=delta<=u_p$ 时，
$ op("RN")_p(1+delta)=1, $
而 $delta>u_p$ 时严格大于 $1$；$epsilon_p$ 是使 $1+epsilon$ 恰为网格点的最小正数。更一般地，若 $x$ 是位于 $[2^k,2^(k+1))$ 内的网格点且 $0<=epsilon<2^(k-p)$，则 $op("RN")_p(x+epsilon)=x$。
]

#theorem[精确减法与无误差变换][
设 $p>=1$，$x,y$ 为精度 $p$ 的二进浮点数。若 $y/2 <= x <= 2y$，则 $x-y$ 仍在网格上（Sterbenz 定理）。在 $abs(b)<=abs(a)$ 时，令 $s=op("RN")_p(a+b)$、$t=op("RN")_p(b-op("RN")_p(s-a))$，则 $s+t=a+b$；去掉大小次序假设时，六步加减的 TwoSum 仍能恢复精确和。当 $p>=2$ 时，对网格数 $a,b$，其乘积舍入残差 $a b-op("RN")_p(a b)$ 本身是网格数，并可由融合乘加无误差地算出。Kahan 补偿求和进一步消去误差中的 $n u$ 主项，只留下 $O(u)+O(nu^2)$ 量级（在 $n u<=1/2$ 下）。
]

对矩阵，逐元素绝对值具有子加性与子乘性，矩阵乘积的范数误差与上述乘性界同形。内积长度为 $n$ 时，矩阵乘法的 Frobenius 范数误差由 $gamma_n(u) norm(A)_F norm(B)_F$ 控制，谱范数界再乘维数平方根。混合精度中令
$ eta_("mix") = ((1-u_h)^p (1-u_l)^q)^(-1) -1, quad mu_("mix") = p u_h + q u_l. $
由 $p$ 个高精度因子与 $q$ 个低精度因子的有符号相对扰动合成的 $theta$ 满足 $abs(theta)<=eta_("mix")$，且 $eta_("mix")=mu_("mix")+O(u^2)$。
