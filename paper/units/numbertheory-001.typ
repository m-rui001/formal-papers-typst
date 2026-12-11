== 卡迈克尔数与 Korselt 判别法

#definition[卡迈克尔数与通用指数][
设 $n$ 为正整数。若 $n>1$，$n$ 不是素数，并且对每个满足 $op("gcd")(a,n)=1$ 的整数 $a$ 都有 $a^(n-1) equiv 1 quad (mod n)$，则称 $n$ 为卡迈克尔数，也称绝对 Fermat 伪素数。记 $U_n=(bb(Z)/(n bb(Z)))^times$。群 $U_n$ 的指数称为 Carmichael 通用指数，记作 $lambda(n)$；它是使所有 $u in U_n$ 都满足 $u^m=1$ 的最小正整数 $m$。以 $phi(n)$ 表示欧拉函数。
]

#theorem[四种等价刻画][
对正整数 $n$，下列条件等价：$n$ 是卡迈克尔数；$n>1$ 不是素数，且对商环 $bb(Z)/(n bb(Z))$ 中每个 $x$ 都有 $x^n=x$；$n>1$ 不是素数，且 $lambda(n) divides n-1$；$n>1$ 不是素数、无平方因子，并且对每个素因子 $p$ 都有 $p-1 divides n-1$。其中互素底数的 Fermat 同余也可写成对所有单位 $u in U_n$ 有 $u^(n-1)=1$；无限制的等式 $x^n=x$ 则等价于对所有自然数或所有整数 $a$ 都有 $a^n equiv a quad (mod n)$。
]

#proof[
若 $p^e parallel n$ 且 $e>=2$，则 $a=1+n/p$ 与 $n$ 互素；在模 $p^e$ 下作二项式展开，卡迈克尔条件将迫使 $p divides n-1$，这与 $p divides n$ 矛盾。排除平方因子后，可将 $bb(F)_p^times$ 的每个剩余类提升为 $n$ 的单位，再由 $bb(F)_p^times$ 的循环性得到 $p-1 divides n-1$。反过来，无平方因子与上述整除条件使中国剩余定理可将 $a^n equiv a$ 归约到每个素因子模下；单位情形随即给出 $lambda(n) divides n-1$，而对非单位则逐素因子验证。
]

#theorem[素因子结构][
设 $n$ 为卡迈克尔数。则 $n$ 是奇数、无平方因子，并且至少有三个互异素因子，因而等于其全部互异素因子之积。若 $p,q$ 为 $n$ 的素因子，则 $p-1 divides n/p-1$，且 $p divides.not (q-1)$。此外，
$ op("gcd")(n,lambda(n))=op("gcd")(n,phi(n))=1, $
并且 $8 divides phi(n)$，单位群 $U_n$ 不是循环群，$lambda(n)<phi(n)$。特别地，偶数、素数幂以及两个素数之积都不是卡迈克尔数。
]

#proof[
由 Korselt 判别法，$n$ 无平方因子；若 $2 divides n$，任一奇素因子 $q$ 将使偶数 $q-1$ 整除奇数 $n-1$，而两个互异素因子之积又会使较大素因子减一整除较小素因子减一，故 $n$ 必为奇数且至少含三个素因子。由 $n-1=p(n/p-1)+(p-1)$ 及 $op("gcd")(p,p-1)=1$ 得余因子整除关系；若 $p!=q$ 且 $p divides q-1$，则 $q-1 divides n/q-1$ 将导致 $p$ 同时整除 $n/q$ 与 $n/q-1$，矛盾。由于 $phi(n)=product_(r divides n)(r-1)$，上述禁整除关系给出 $op("gcd")(n,phi(n))=1$，再由 $lambda(n) divides phi(n)$ 得另一互素性。最后，至少三个奇素因子使 $8 divides phi(n)$；中国剩余定理把 $U_n$ 分解为至少三个偶数阶循环群之积，故它不是循环群，其指数严格小于群阶。
]

#theorem[三素因子判据与 Chernick 构造][
设 $p,q,r$ 是两两不同的素数。则 $p q r$ 是卡迈克尔数，当且仅当
$ p-1 divides q r-1, quad q-1 divides p r-1, quad r-1 divides p q-1. $
对每个正整数 $k$，若 $6k+1$、$12k+1$ 与 $18k+1$ 均为素数，则 $(6k+1)(12k+1)(18k+1)$ 是卡迈克尔数。特别地，$1729=7 times 13 times 19$ 是 $k=1$ 时的实例。
]

#proof[
在三素因子情形，模 $p-1$ 有 $p equiv 1$，故 $p-1 divides p q r-1$ 等价于 $p-1 divides q r-1$，其余两式同理。对 Chernick 构造，直接计算得 $(12k+1)(18k+1)-1=6k(36k+5)$、$(6k+1)(18k+1)-1=12k(9k+2)$ 以及 $(6k+1)(12k+1)-1=18k(4k+1)$，恰为三素因子判据所需的整除关系。
]

#theorem[最小卡迈克尔数][
整数 $561=3 times 11 times 17$ 是最小的卡迈克尔数，并且
$ lambda(561)=op("lcm")(2,10,16)=80, quad phi(561)=2 times 10 times 16=320. $
因此 $lambda(561) divides 560$，而 $phi(561) divides.not 560$。
]

#proof[
三个整除关系 $2 divides 560$、$10 divides 560$ 与 $16 divides 560$ 表明 $561$ 是卡迈克尔数，并给出所述指数与欧拉函数值。若 $m<561$ 也是卡迈克尔数，则它为奇数且无平方因子；四个素因子的最小可能乘积为 $3 times 5 times 7 times 11=1155$，故 $m=p q r$，其中 $p<q<r$。若 $p>=7$，则 $m>=7 times 11 times 13>561$；若 $p=5$，则只能有 $q=7$，但 $r-1 divides 34$ 不可能给出素数 $r>7$。若 $p=3$，则 $q=5$ 时 $r-1 divides 14$ 不可能，$q=7$ 时只能有 $r=11$，但 $6 divides.not 32$；$q=11$ 时得到唯一候选 $r=17$，即 $561$，而 $q>=13$ 时乘积已超过 $561$。
]

#example[Korselt 条件的锐性][
Korselt 判别法中的四个条件均不能删去。删去无平方因子条件时，$9$ 满足 $9>1$、不是素数且 $3-1 divides 8$，却不是卡迈克尔数；删去整除条件时，$15=3 times 5$ 无平方因子，但 $5-1 divides.not 14$，而 $105=3 times 5 times 7$ 给出具有三个互异奇素因子的同类反例。删去非素数条件时，素数 $7$ 满足其余条件；删去 $n>1$ 时，$1$ 不是素数、无平方因子，并空泛地满足素因子整除条件。
]
