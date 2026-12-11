== Volkenborn 积分与 Mahler 展开

设 $p$ 为素数（不排除 $p=2$），$E$ 为完备的超度量赋范 $bb(Q)_p$-向量空间。连续映射 $f:bb(Z)_p->E$ 称为 $C^1$ 的，如果差商 $frac(f(x)-f(y),x-y)$ 可以连续地延拓到对角线 $x=y$；记延拓为 $Phi(x,y)$，并称 $f'(x)=Phi(x,x)$ 为 $f$ 在 $x$ 处的 $p$-进导数。

#definition[Volkenborn 积分][对 $f:bb(Z)_p->E$ 与自然数 $N$，令
$ S_N(f) = p^(-N) sum_(k=0)^(p^N-1) f(k) $
并称之为 $f$ 的第 $N$ 个 Volkenborn 部分平均。若 $S_N(f)$ 在 $E$ 中收敛，则称其极限为 $f$ 在 $bb(Z)_p$ 上的 Volkenborn 积分，记作
$ integral_(bb(Z)_p) f(x) dif x. $]

未归一化的和总是消失：若 $E$ 是超度量赋范 $bb(Z)_p$-模，或更一般地是赋范 $bb(Q)_p$-向量空间，而 $g:bb(Z)_p->E$ 连续，则
$ lim_(N->infinity) sum_(k=0)^(p^N-1) g(k) = 0. $
这是超度量不等式与连续函数在紧集 $bb(Z)_p$ 上一致性的直接推论，也是部分平均得以收敛的原因。

#theorem[可积性与范数界][设 $f in C^1(bb(Z)_p,E)$。则部分平均 $S_N(f)$ 构成 Cauchy 列，因而 Volkenborn 积分存在；若 $Phi$ 是差商的任一连续延拓，则
$ norm(integral_(bb(Z)_p) f(x) dif x) <= max(norm(f(0)), p norm(Phi)). $
此外，对任意正整数 $d$（不必与 $p$ 互素），仍有
$ frac(1, d p^N) sum_(k=0)^(d p^N-1) f(k) -> integral_(bb(Z)_p) f(x) dif x. $]

#proof[把相邻两级部分平均之差按 $p$ 个子块展开，用差商的连续性逐块估计，超度量性使余项随 $N$ 趋于零；范数界由部分平均的显式估计取极限得到，分块收敛则由同一估计对 $d$ 个子块求和得出。]

积分与连续 $bb(Q)_p$-线性映射交换，因而也与任意赋范 $bb(Q)_p$-代数的结构映射交换。$C^1$ 函数项级数可以逐项积分并逐项求导，仿射复合 $x |-> f(a+c x)$ 仍属于 $C^1(bb(Z)_p,E)$，平移所引起的积分偏差则由逐点形式的平移亏损律给出。

#theorem[Mahler 矩][对每个自然数 $n$，
$ integral_(bb(Z)_p) binom(x,n) dif x = frac((-1)^n, n+1). $
特别地，设 $K$ 为 $bb(Q)_p$ 的赋范域扩张，$B_k$ 为 Witt–Carlitz–Bernoulli 数，$B_k(y)$ 为其平移，则
$ integral_(bb(Z)_p) x^k dif x = B_k, quad integral_(bb(Z)_p) (y+x)^k dif x = B_k(y). $]

#proof[把 $x^k$ 与 $(y+x)^k$ 展开成下降阶乘（即 Mahler 二项式函数）的线性组合，再用上一公式逐项积分。]

记 $x_(n)=x(x-1)dots.c(x-n+1)$。在任意交换环上有对角型的 Chu–Vandermonde 展开
$ x_(n) x_(m) = sum_(k=0)^m binom(n,k) binom(m,k) k! x_(n+m-k), $
于是 $integral_(bb(Z)_p) x_(n) x_(m) dif x$ 展开为相应的交错对角和。对多个变量可递归地定义迭代 Volkenborn 积分：先对最后一个变量积分，再对余下变量积分；它对乘积函数有分解性质，对有限个乘积的线性组合有线性性，并给出 $integral_(bb(Z)_p) dots.c integral_(bb(Z)_p) (y+x_1+dots.c+x_r)^k dif x_r dots.c dif x_1$ 的递推公式。

#definition[Mahler 原函数][对连续 $f:bb(Z)_p->E$，令
$ F_f(x) = sum_(n=0)^infinity binom(x,n+1) Delta^n f(0), $
其中 $Delta$ 为前向差分。在自然数 $m$ 处有有限和求值 $F_f(m)=sum_(k<m) f(k)$。]

#theorem[Schikhof 定理][设 $f in C^1(bb(Z)_p,E)$。则 $F_f$ 在 $0$ 处的逐点 $p$-进导数存在且等于 Volkenborn 积分；等价地，
$ integral_(bb(Z)_p) f(x) dif x = sum_(n=0)^infinity frac((-1)^n, n+1) Delta^n f(0), $
并且通项 $frac(Delta^n f(0),n+1)$ 随 $n$ 趋于零。]

#proof[逐项求导并代入 $binom(x,n+1)$ 在 $0$ 处的 $p$-进导数的显式公式；$C^1$ 条件保证所得交错级数的可和性以及通项的消失。]

由于自然数在 $bb(Z)_p$ 中稠密，有限和求值表明 $F_f$ 是由 $f$ 唯一确定的连续函数，其 Mahler 展开中的系数正是差分 $Delta^n f(0)$。

#theorem[二项式指数的积分与导数][设 $K$ 为 $bb(Q)_p$ 的赋范域扩张，$v in K$ 且 $norm(v)<1$，对 $x in bb(Z)_p$ 令
$ (1+v)^x = sum_(n=0)^infinity binom(x,n) v^n. $
则 $x |-> (1+v)^x$ 属于 $C^1(bb(Z)_p,K)$，其 $p$-进导数为 $op("log")(1+v)(1+v)^x$，且
$ integral_(bb(Z)_p) (1+v)^x dif x = sum_(n=0)^infinity frac((-1)^n, n+1) v^n = frac(op("log")(1+v), v) quad (v != 0). $]

#proof[级数在 $norm(v)<1$ 时绝对收敛，逐项积分并代入 Mahler 矩公式即可；导数公式由二项式函数在 $0$ 处的导数与 $op("log")(1+v)$ 的级数展开比较得到。]

该指数函数满足连续性、加法定律 $(1+v)^(x+y)=(1+v)^x (1+v)^y$、移位律 $(1+v)^(x+1)=(1+v)(1+v)^x$ 以及底数乘法律 $(1+u)^x (1+w)^x=(1+u+w+u w)^x$。条件 $norm(v)<1$ 不可放宽：在 $bb(Q)_3$ 中取 $v=1$ 与 $x=-1$，定义级数的通项已不可和。

#remark[范数的角色][以上各处对 $E$ 的完备性与超度量性的要求都是本质的：完备性用于保证 Cauchy 列有极限，超度量性则使未归一化的 $p$-幂和消失，并给出不含常数因子的范数界。取 $p=2$ 时无需另作处理，全部论证沿用同一套估计。]
