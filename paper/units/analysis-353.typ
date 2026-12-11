== q-超几何级数的求和、变换与乘积恒等式

记 $(a; q)_n = product_(k=0)^(n-1) (1 - a q^k)$，并以 $(a; q)_infinity$ 表示相应的无穷乘积；当 $norm(q) < 1$ 时后者对任意 $a$ 收敛。整数指标的版本由 $(a; q)_n = (a; q)_infinity / (a q^n; q)_infinity$ 给出，它满足移位律 $(a; q)_(m+n) = (a; q)_m (a q^m; q)_n$ 以及负指标的反演公式。

#definition[基本超几何级数][设 $r, s in bb(N)$。基本超几何级数是
$ {}_r phi_s (a_1, dots, a_r; b_1, dots, b_s; q, z) = sum_(n=0)^infinity frac((a_1; q)_n dots (a_r; q)_n, (b_1; q)_n dots (b_s; q)_n (q; q)_n) ((-1)^n q^(binom(n, 2)))^(s - r) z^n. $
把求和范围换成 $n in bb(Z)$ 并保持同一通项，即得双边级数 ${}_r psi_s$。]

终止型求和来自有限卷积恒等式。

#theorem[终止型求和][设 $n in bb(N)$，且所出现的分母均不为零。则
$ sum_(m=0)^n frac((a; q)_m (b; q)_(n - m) b^m, (q; q)_m (q; q)_(n - m)) = frac((a b; q)_n, (q; q)_n), $
并且平衡的终止型 ${}_3 phi_2$ 满足 Pfaff–Saalschütz 求和，其值是若干有限 $q$-Pochhammer 乘积之比。]
#proof[两式都是 $q$-二项式卷积恒等式在特定参数下的特殊化；后一情形中取一个参数为终止参数即可。]

非终止情形须附加收敛条件。Heine 的五个 ${}_2 phi_1$ 变换把级数写成无穷乘积与另一个 ${}_2 phi_1$ 之积，Sears–Hall 与 Gasper–Rahman 的 ${}_3 phi_2$ 变换是其平衡型推广，Watson 的连接公式则把一般的 ${}_(N+1) phi_N$ 表示为 $N + 1$ 个 ${}_(M+1) phi_N$ 级数与 $q$-theta 乘积的组合。很良平衡的 ${}_6 phi_5$ 有三种求和：Jackson 的终止型、Rogers 的三参数非终止型，以及 Gasper–Rahman 的非终止型；令部分下参数趋于无穷即得合流的 ${}_5 phi_5$ 求和。

#theorem[Ramanujan 的 ${}_1 psi_1$ 求和][设 $0 < norm(q) < 1$，$a != 0$，$norm(b/a) < norm(z) < 1$，且 $(b; q)_infinity != 0$。则
$ {}_1 psi_1 (a; b; q, z) = frac((q; q)_infinity (b/a; q)_infinity (a z; q)_infinity (q/(a z); q)_infinity, (b; q)_infinity (q/a; q)_infinity (z; q)_infinity (b/(a z); q)_infinity). $]
#proof[先在极点已清除的形式下对正负指标两部分分别求和，再由解析延拓过渡到一般参数。]

收敛圆环的两条边界都是精确的，越界时级数不可和。同一双边机制还给出 Lambert 级数的求和。

#theorem[$q$-theta 级数与三重积][设 $norm(q) < 1$，$q != 0$，$x != 0$。则
$ theta_q (x) = sum_(n in bb(Z)) x^n q^(n(n-1)/2) = (q; q)_infinity (-x; q)_infinity (-q/x; q)_infinity, $
它满足拟周期性 $theta_q (x q^k) = x^(-k) q^(-k(k-1)/2) theta_q (x)$，且其零点恰为 $-q^k$（$k in bb(Z)$）。]
#proof[乘积分解即 Jacobi 三重积；拟周期性与零点刻画由乘积表示直接读出。]

在双边 Lambert 级数方面，Jordan–Kronecker 求和给出 $sum_(n in bb(Z)) frac(z^n, 1 - a q^n)$ 在圆环 $norm(q) < norm(z) < 1$ 上的闭式，其值同样是无穷乘积之比；该圆环的两条边界都是精确的，越界时级数不可和。Andrews–Subbarao–Vidyasagar、Chan–Mao 与 Dixit–Goswami 的求和以及 Ramanujan 的二次—线性变换，都由同一类有限裂项恒等式经极限得到。

#remark[收敛区域][上述非终止求和与变换都在完备赋范域上陈述，级数的绝对可和性由参数的范数条件保证；终止型恒等式则只须在任意域上要求所出现的分母不为零。]

Riemann 的四项 theta 恒等式给出四个 theta 乘积之间的线性关系，Watson 的五重积恒等式则把一个双边级数写成五个无穷乘积之积。取特殊参数即得 Rogers–Ramanujan 恒等式，例如
$ sum_(n=0)^infinity frac(q^(n^2), (q; q)_n) = frac(1, (q; q^5)_infinity (q^4; q^5)_infinity). $
Rogers–Fine 恒等式把一个 ${}_2 phi_1$ 型级数变换为单重级数；Ramanujan 的一般连分数的收敛子趋于两个 $q$-级数之比。

令 $0 < q < 1$。Jackson 的 $q$-Gamma 函数 $Gamma_q (z) = (1 - q)^(1 - z) (q; q)_infinity / (q^z; q)_infinity$ 在右半平面全纯且无零点，满足函数方程 $Gamma_q (z + 1) = frac(1 - q^z, 1 - q) Gamma_q (z)$，并在 $q -> 1^-$ 时在紧集上一致收敛于经典 Gamma 函数。两个 Jackson $q$-指数函数分别等于 $((1 - q) z; q)_infinity^(-1)$ 与 $(- (1 - q) z; q)_infinity$，因而满足 $e_q (z) E_q (-z) = 1$ 与 $D_q e_q = e_q$。左端 Riemann–Liouville $q$-分数阶积分满足半群律与实幂公式，其 Caputo 型导数满足 $I_q^alpha (upright("C") D_q^alpha f)(t) = f(t) - f(0)$；对称 $(q, q^(-1))$ 演算与双基 $(p, q)$ 数则给出相应的导数、积分与 Gauss–Cauchy 乘积公式。

#theorem[$S^2 times S^1$ 三角 beta 积分][设 $q != 0$，$norm(q) < 1$，$a in (bb(C) without {0})^4$ 且 $norm(q) < norm(product_j a_j)$，$u in bb(Z)^4$。去奇异化的单位圆周积分的双边和等于一个由 $q$-Pochhammer 无穷乘积组成的闭式。]
#proof[把每个周道积分项展开为单位圆盘内简单极点留数的收敛级数，用有限反射恒等式消去半整数共振处的分母零点；零磁通和的情形由此直接得到，一般情形再由三项邻接关系归纳。]
