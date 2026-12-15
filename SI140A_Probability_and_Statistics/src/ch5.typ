#import "template.typ": *

= 第 6 章 不等式、大数定律与蒙特卡洛（Inequalities, LLN and Monte Carlo）

#block(width: 100%, fill: bg-blue, radius: 4pt, inset: 12pt, stroke: 0.8pt + rgb("#BBD4EA"))[
  *本章一句话*：前面五章都在"把概率算准"；这一章反过来，教你*不算也能说出一个界*。
  手里只有均值就用 Markov，再多知道方差就用 Chebyshev，知道 MGF 就用 Chernoff，知道取值范围又相互独立就用 Hoeffding。
  大数定律把"样本一多、平均就准"变成定理；蒙特卡洛把这句口号变成算法；接受-拒绝和重要性采样是这台机器的两个零件。
  本章*一行代码都不写*——考场上只会问你"用哪个不等式、算一个界、算一个接受率、这个估计准不准"。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 14pt, row-gutter: 3.5pt,
  [#tag[必考]], [2023 Q8（Hoeffding 置信区间，10 分）与 Q9（Chernoff 尾界 + 单边 Chebyshev，10 分）],
  [#tag[必考]], [四个不等式的*适用前提*与"界的算法"；Chernoff 的 $t$ 求导那一步],
  [#tag[常考]], [Chebyshev 反解样本量 $n$；接受-拒绝的接受率 $1\/C$；用样本均值估积分/概率],
  [#tag[了解]], [重要性采样的无偏性与方差、Jensen 的三个推论、KL 非负、最大熵 $log_2 n$],
)

*本章地图。* 先用一张表把"知道多少信息 → 能换多紧的界"排好（6.2 开头），再逐个推：Markov（6.2.1）→ Chebyshev（6.2.2）→ 单边版本与 2023 Q9(b)（6.2.3）→ Chernoff（6.2.4）→ Hoeffding（6.2.5）；然后把三个"由 Jensen 一句话推出"的结论打包（6.3）；接着用一张表把 WLLN / SLLN / CLT 分开（6.4）；最后进蒙特卡洛四件套：逆变换（6.5）、接受-拒绝（6.6）、样本均值估积分（6.7）、重要性采样（6.8），再用作业 9 的两道原题收口（6.9）。

和前后章的关系：Markov / Chebyshev 的证明只用期望与方差（第 2、4 章）；Chernoff 要 MGF（第 3 章）；Hoeffding 的置信区间是第 7 章"频率派区间"的唯一非渐近工具；接受-拒绝里"给定 $Y=y$ 的接受概率"是一次条件概率（第 2 章）；重要性采样的 $f\/g$ 就是第 4 章的变量替换。

// 本章表格多，统一收紧，防止公式把表格撑破
#show table: set text(size: 9.1pt)
#show table: set table(inset: (x: 4.5pt, y: 3.2pt))

== 6.1 考什么、怎么考

2023 期末卷在本章出了 *20 分*（Q8 + Q9），是"必拿分"的两题：它们的共同点是*不需要灵感，只需要按固定流程走*。

#table(
  columns: (auto, 1.15fr, auto, 1.55fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*题号*], [*考什么*], [*分值*], [*你要交出的东西*]),
  [Q8], [Hoeffding 造二项比例的置信区间], [10], [写出 $2e^(-2N epsilon^2)=delta$，解出 $epsilon$，给 $[hat(p)-epsilon, hat(p)+epsilon]$，再讨论 $delta$、$N$ 的影响],
  [Q9(a)], [Poisson 的 Chernoff 尾界], [5], [$M_X (t)=e^(lambda(e^t-1))$ → 对 $t$ 求最小值 → 代回化简成 $e^(-lambda)(e lambda)^a \/ a^a$],
  [Q9(b)], [由单边 Chebyshev 推 $2 sigma^2\/(sigma^2+a^2)$], [5], [对 $Y=X-E[X]$ 用 $(Y+t)^2$ 放大，对 $t$ 求最优，再对 $-Y$ 用一次],
  [变体], [Chebyshev 反解样本量、接受率、MC 估 $pi$ 的误差], [5–10], [套公式 + 一步算术（见 6.2.2、6.6、6.7）],
)

*必须背下来的五条*（其余都能现场推）：

#fx[$"Pr"(|X| >= a) <= (E|X|)\/a, quad "Pr"(|X-mu| >= a) <= sigma^2\/a^2, quad "Pr"(X >= a) <= inf_(t > 0) e^(-t a) M_X (t)$]

#fx[$"Pr"(|overline(X)_n - mu| >= epsilon) <= 2 exp(-2 n epsilon^2\/(b-a)^2), quad "接受率" = 1\/C, quad C = sup_x f(x)\/g(x)$]

#warn[这一章的分*不在算得准，在写得全*。三个地方最容易被扣过程分：① 没写"$a>0$、$t>0$"这类前提；② Chernoff 只写"对某个 $t$"而不写"取 $inf$"；③ 求导找到驻点后不说"这是最小值"（补一句二阶导或"两端趋于无穷"）。]

== 6.2 五个不等式：知道多少信息，换多紧的界

五个不等式不是五条孤立公式，而是*同一条思路的五次升级*：把"事件"放大成一个非负随机变量，再用 Markov 收口。你掌握的信息越多，能选的放大函数越巧，界就越紧。

#table(
  columns: (1.35fr, auto, 1.6fr, auto),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*你手里的信息*], [*用哪个*], [*界*], [*随 $a$ 的衰减*]),
  [只知 $X >= 0$ 与 $E[X]$], [Markov], [$"Pr"(X >= a) <= E[X]\/a$], [$1\/a$],
  [还知道 $sigma^2$], [Chebyshev], [$"Pr"(|X-mu| >= a) <= sigma^2\/a^2$], [$1\/a^2$],
  [只知道单边、且想对*小* $a$ 也有效], [Cantelli], [$"Pr"(X-mu >= a) <= sigma^2\/(sigma^2+a^2)$], [$tilde 1\/a^2$，但永远 $<= 1$],
  [还知道 MGF $M_X (t)$], [Chernoff], [$"Pr"(X >= a) <= inf_(t > 0) e^(-t a) M_X (t)$], [$e^(-c a)$],
  [独立且 $a <= X_i <= b$], [Hoeffding], [$"Pr"(|overline(X)_n - mu| >= epsilon) <= 2e^(-2 n epsilon^2\/(b-a)^2)$], [$e^(-c n)$],
)

*考场选型口诀*（按这个顺序问自己）：

+ 题干出现 *"bounded"、"between $a$ and $b$"、"proportion / coin toss"*，又要"保证（guarantee）"→ *Hoeffding*；
+ 题干给了 *MGF* 或分布是 Poisson / Normal / Binomial，又要"tail bound"→ *Chernoff*；
+ 只给 *$mu$ 和 $sigma$*，问 *$P(|X-mu| >= a)$* → *Chebyshev*；若问的是单边 $P(X-mu >= a)$，用 *Cantelli*（6.2.3）；
+ 只给 *非负* 和 *均值* → *Markov*；
+ 要 *精确值* → 一个不等式都不要用，回去算分布。

=== 6.2.1 Markov 不等式：只要非负，只要均值

#term("马尔可夫不等式", "Markov's inequality")：若 $X >= 0$，则对任意 $a > 0$

#fx[$"Pr"(X >= a) <= (E[X])\/a, quad "对一般的" X "（可负）" quad "Pr"(|X| >= a) <= (E|X|)\/a$]

*证明（一行，考场上可以直接写）*：在事件 $\{X >= a\}$ 上恒有 $1 <= X\/a$，在事件外有 $0 <= X\/a$，所以逐个样本点都有

$I\{X >= a\} <= X\/a$

两边取期望：左边是 $"Pr"(X >= a)$，右边是 $E[X]\/a$。证毕。

*什么时候用*：题目只给你"非负"和"期望"，别的什么都没有——这是最粗的界，通常只用来"证明某个概率很小"或"证明极限为 0"（WLLN 的证明就靠它和 Chebyshev）。

#ex("Markov 有多松：指数分布")[
设 $X tilde "Expo"(1)$，用 Markov 估 $"Pr"(X >= 10)$，并与精确值比较。

#eng[
Since $X >= 0$ and $E[X] = 1$, Markov's inequality gives
$ "Pr"(X >= 10) <= (E[X])\/10 = 0.1. $
The exact value is $integral_10^infinity e^(-x) dif x = e^(-10) approx 4.54 times 10^(-5)$.
]

#cn[差了 2000 多倍。这不是算错，而是 Markov *只用了均值*这一个信息：它必须对"取 $10^6$ 的概率为 $10^(-6)$"这种极端分布也成立，所以只能给这么松的界。考场上如果题目说"use Markov"，你就老老实实写 $0.1$，*不要*去算 $e^(-10)$ 显摆——那是另一问的答案。]
]

=== 6.2.2 Chebyshev 不等式：多知道一个方差

#term("切比雪夫不等式", "Chebyshev's inequality")：设 $E[X]=mu$、$"Var"(X)=sigma^2$，则对任意 $a > 0$

#fx[$"Pr"(|X-mu| >= a) <= sigma^2\/a^2, quad "等价地" quad "Pr"(|X-mu| >= k sigma) <= 1\/k^2$]

*证明*：$|X-mu| >= a$ 与 $(X-mu)^2 >= a^2$ 是同一个事件；对非负的 $(X-mu)^2$ 用 Markov：

$"Pr"((X-mu)^2 >= a^2) <= E[(X-mu)^2]\/a^2 = sigma^2\/a^2.$

*什么时候用*：题目给了均值和方差、问"偏离均值超过某个量"的概率。第二个形式（$k sigma$）是考场最常用的：$k=2$ 时 $<= 1\/4$，$k=3$ 时 $<= 1\/9$。*注意它是双向的*，所以你只能得到"不超过"，永远得不到"至少"。

#ex("Chebyshev 反解样本量（最高频的考法）")[
某传感器的读数 $X$ 标准差为 $sigma = 10$（均值未知）。独立读 $n$ 次，问 $n$ 至少要多大，才能保证
$"Pr"(|overline(X)_n - mu| >= 2) <= 0.05$？

#eng[
Let $overline(X)_n$ be the sample mean of $n$ independent readings. Then $E[overline(X)_n] = mu$ and
$ "Var"(overline(X)_n) = sigma^2\/n = 100\/n. $
By Chebyshev's inequality,
$ "Pr"(|overline(X)_n - mu| >= 2) <= ("Var"(overline(X)_n))\/2^2 = (100\/n)\/4 = 25\/n. $
Setting $25\/n <= 0.05$ gives $n >= 500$. Hence $500$ independent readings suffice.
]

#cn[套路固定成三步：① 写出 $"Var"(overline(X)_n)=sigma^2\/n$（这一步错了全错）；② 代 Chebyshev；③ 令右边 $<= delta$ 解 $n$，最后向上取整。若题目给的是"$plus.minus epsilon$ 内"而不是"$>= a$"，$a$ 就取 $epsilon$。]
]

=== 6.2.3 单边 Chebyshev（Cantelli）与 2023 Q9(b)

2023 Q9(b) 要证的是*双边*界，但工具是*单边*界。思路只有一句：*先把一边压住，再对 $-Y$ 用一次，两边相加*。

#ex([2023 Q9(b)：$P(|X-E[X]| >= a) <= 2 sigma^2\/(sigma^2+a^2)$])[
设 $X$ 的方差为 $sigma^2$，$a > 0$。证明 $P(|X-E[X]| >= a) <= 2 sigma^2\/(sigma^2+a^2)$。

*读题*：右边分母是 $sigma^2+a^2$ 而不是 $a^2$，说明不是直接套 Chebyshev，而是"先对 $(Y+t)^2$ 用 Markov，再对 $t$ 求最优"——$t$ 的最优值会把 $a^2$ 变成 $sigma^2+a^2$。

#eng[
Let $Y = X - E[X]$. Then $E[Y] = 0$ and $"Var"(Y) = sigma^2$.

*Step 1 (one-sided bound).* For any $t > 0$, on the event $\{Y >= a\}$ we have $Y + t >= a + t > 0$, hence $(Y+t)^2 >= (a+t)^2$ and therefore
$ "Pr"(Y >= a) <= "Pr"((Y+t)^2 >= (a+t)^2) <= E[(Y+t)^2]\/(a+t)^2 = (sigma^2 + t^2)\/(a+t)^2, $
where the second inequality is Markov's inequality applied to the nonnegative random variable $(Y+t)^2$.

*Step 2 (optimize $t$).* Let $g(t) = (sigma^2+t^2)\/(a+t)^2$. Then
$ g'(t) = (2t(a+t)^2 - 2(a+t)(sigma^2+t^2))\/(a+t)^4 = (2(t a - sigma^2))\/(a+t)^3, $
so $g'(t) = 0$ iff $t = sigma^2\/a > 0$. Since the denominator is positive and the numerator changes sign from negative to positive at this point, $t^* = sigma^2\/a$ gives the minimum. Substituting,
$ g(t^*) = (sigma^2 + sigma^4\/a^2)\/((a + sigma^2\/a)^2) = (sigma^2(a^2+sigma^2)\/a^2)/((a^2+sigma^2)^2\/a^2) = (sigma^2)\/(sigma^2 + a^2). $

*Step 3 (both sides).* Applying the same argument to $-Y$ (whose mean is also $0$ and variance also $sigma^2$) gives $"Pr"(Y <= -a) <= sigma^2\/(sigma^2+a^2)$. Adding the two one-sided bounds,
$ "Pr"(|Y| >= a) = "Pr"(Y >= a) + "Pr"(Y <= -a) <= (2sigma^2)\/(sigma^2 + a^2). $
]

#cn[三个细节决定这题能不能满分：① 一定要把 $X$ 换成 $Y=X-E[X]$，否则 $E[(X+t)^2]$ 里会多出 $mu$；② 求导后要说明 $t^*>0$（因为 $sigma^2\/a>0$），否则 $inf_(t>0)$ 不成立；③ 最后一步是"两个单边相加"，$Y >= a$ 与 $Y <= -a$ 互斥，可以直接加。]
]

#tip[这个界为什么值得单独考？因为 Chebyshev 在 $a$ 很小时给出 $sigma^2\/a^2 > 1$，等于没说；而 $2sigma^2\/(sigma^2+a^2)$ *永远不超过 2*，在 $a$ 小时仍有意义。代价是 $a$ 很大时它约为 $2sigma^2\/a^2$，比 Chebyshev 松一倍——天下没有免费的午餐。]

=== 6.2.4 Chernoff 界：把 MGF 搬进来

#term("切尔诺夫界", "Chernoff bound")：对任意 $a$ 与任意 $t > 0$

#fx[$"Pr"(X >= a) <= inf_(t > 0) (E[e^(t X)])\/(e^(t a)) = inf_(t > 0) e^(-t a) M_X (t), quad "Pr"(X <= a) <= inf_(t < 0) e^(-t a) M_X (t)$]

*推导只有两步*（这就是"完整推一遍"的全部内容）：

+ 对任意固定的 $t > 0$，事件 $\{X >= a\}$ 与事件 $\{e^(t X) >= e^(t a)\}$ 完全相同（$x |-> e^(t x)$ 单调增）；
+ 对*非负*的 $e^(t X)$ 用 Markov：$"Pr"(e^(t X) >= e^(t a)) <= E[e^(t X)]\/e^(t a) = e^(-t a)M_X (t)$。

因为上式对每个 $t > 0$ 都成立，取最小值就是最好的界。*下尾*同理，只是 $t < 0$ 时不等号方向翻转，公式里的 $t$ 取负值。

常用的三个 MGF（第 3 章背过，这里直接用）：

#table(
  columns: (auto, 1.3fr, 1.2fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*分布*], [*$M_X (t)$*], [*Chernoff 结果*]),
  [$"Pois"(lambda)$], [$exp(lambda(e^t - 1))$], [$"Pr"(X >= a) <= e^(-lambda)(e lambda)^a\/a^a$],
  [$N(mu, sigma^2)$], [$exp(mu t + sigma^2 t^2\/2)$], [$"Pr"(X >= mu + epsilon) <= e^(-epsilon^2\/(2sigma^2))$],
  [$"Bern"(p)$], [$1 - p + p e^t$], [$"Pr"(overline(X)_n >= p + epsilon) <= e^(-n D(p+epsilon upright("||") p))$],
)

#ex("2023 Q9(a)：Poisson 的 Chernoff 尾界")[
设 $X tilde "Pois"(lambda)$，$a > lambda$。证明 $P(X >= a) <= e^(-lambda)(e lambda)^a\/a^a$。

#eng[
For any $t > 0$, Markov's inequality applied to $e^(t X)$ gives
$ "Pr"(X >= a) = "Pr"(e^(t X) >= e^(t a)) <= e^(-t a) M_X (t). $
Since $X tilde "Pois"(lambda)$, $M_X (t) = exp(lambda(e^t - 1))$, so
$ "Pr"(X >= a) <= exp(lambda(e^t - 1) - t a) =: exp(h(t)). $
Differentiating, $h'(t) = lambda e^t - a$, so $h'(t) = 0$ iff $e^t = a\/lambda$, i.e. $t^* = ln(a\/lambda) > 0$ (here we use $a > lambda$). Since $h''(t) = lambda e^t > 0$, $t^*$ is the global minimizer. Therefore
$ "Pr"(X >= a) <= exp(h(t^*)) = exp(lambda(a\/lambda - 1) - a ln(a\/lambda)) = e^(a - lambda)(lambda\/a)^a = e^(-lambda)(e lambda)^a\/a^a. $
]

#cn[这题的所有难点都在"求 $t^*$"：$h'(t)=0$ 给出 $e^t=a\/lambda$，取对数得 $t^*$；$a>lambda$ 保证 $t^*>0$（若 $a<=lambda$，最小值在 $t=0$ 边界，界退化成 1）。代回时先把 $lambda(e^(t^*)-1)$ 写成 $a-lambda$，再合并 $e^a$ 与 $(lambda\/a)^a$，最后一步 $e^(-lambda)(e lambda)^a\/a^a$ 是题目要的形式，*别停在上一步*。]
]

#ex("同一套路的变体：正态的 Chernoff 界")[
设 $X tilde N(mu, sigma^2)$，$epsilon > 0$。求 $"Pr"(X >= mu + epsilon)$ 的 Chernoff 界。

#eng[
$"Pr"(X >= mu+epsilon) <= inf_(t>0) exp(mu t + sigma^2 t^2\/2 - t(mu+epsilon)) = inf_(t>0) exp(sigma^2 t^2\/2 - epsilon t).$
The exponent is a convex parabola in $t$ with minimum at $t^* = epsilon\/sigma^2 > 0$, giving
$ "Pr"(X >= mu + epsilon) <= exp(-epsilon^2\/(2sigma^2)). $
]

#cn[把这个结果和 CLT 的尾概率对比：CLT 说这个概率约为 $1-Phi(epsilon\/sigma)$，量级是 $e^(-epsilon^2\/(2sigma^2))\/("常数" dot epsilon\/sigma)$，两者*指数部分完全一致*——Chernoff 在正态上几乎不松。]
]

#ex([作业 12 · P2：指数和的下尾 Chernoff 界（$S_n <= n\/2$）])[
  设 $X_1, dots, X_n$ iid $tilde "Expo"(1)$，$S_n = sum_(i=1)^n X_i$。
  用 Chernoff 不等式求 $Pr(S_n <= n\/2)$ 的最紧上界：写出 $M_(S_n)(t)$，求出使界最小的 $t$，并把最终答案写成关于 $n$ 的形式。
  #cn[读题：这是*下尾*（$S_n <= n/2$），所以要用 $t < 0$ 的 Chernoff 公式 $Pr(S_n <= a) <= e^(-t a) M_(S_n)(t)$；
  本题不需要写 Gamma 密度，只要 $M_X(t) = 1\/(1-t)$（$t<1$）然后乘 $n$ 次。目标是"求最小"，所以求导、解 $t$、再代回。]
  #eng[
    For $t < 1$, $M_X (t) = 1\/(1-t)$, so by independence $M_(S_n)(t) = (M_X (t))^n = (1-t)^(-n)$.
    For $t < 0$, the event $\{S_n <= n\/2\}$ implies $\{e^(t S_n) >= e^(t n\/2)\}$, so
    $Pr(S_n <= n\/2) <= e^(-t n\/2) M_(S_n)(t) = e^(-t n\/2) (1-t)^(-n) =: g(t)$.
    Let $h(t) = ln g(t) = -t n\/2 - n ln(1-t)$. Then $h'(t) = -n\/2 + n\/(1-t)$, which is zero when
    $1-t = 2$, i.e. $t = -1 < 0$. Since $h''(t) = n\/(1-t)^2 > 0$, $t = -1$ minimizes the bound. Therefore
    $Pr(S_n <= n\/2) <= e^(n\/2) 2^(-n) = (e^(1\/2)\/2)^n = (sqrt(e)\/2)^n approx e^(-0.193 n)$.
  ]
  #cn[三个检查：① 下尾用 $t<0$，不要照抄上尾的 $t>0$；② 指数分布的 MGF 只在 $t<1$ 存在，写积分前先限定 $t<1$；
  ③ 最终写成 $((sqrt(e))\/2)^n$ 或 $e^(-0.193n)$，并记住它比 Markov/Chebyshev 的 $1\/n$ 衰减快。]
]

=== 6.2.5 Hoeffding 界：有界 + 独立，换成 $n$ 的指数

#term("霍夫丁不等式", "Hoeffding's inequality")：设 $X_1, dots, X_n$ 相互独立，$E[X_i]=mu$，且 $a <= X_i <= b$，则对任意 $epsilon > 0$

#fx[$"Pr"(|overline(X)_n - mu| >= epsilon) <= 2 exp(-2 n epsilon^2\/(b-a)^2)$]

*它比 Chebyshev 强在哪*：Chebyshev 只给 $sigma^2\/(n epsilon^2)$（$1\/n$ 的衰减），Hoeffding 给 $e^(-c n)$（指数衰减）。代价是*必须知道取值范围*（$b-a$ 出现分母），而方差不必知道。

*名字里的 $(b-a)^2$ 怎么记*：区间越宽，单次观测越"野"，需要越多才能平均准——所以 $(b-a)^2$ 在分母；$n$ 在分子的指数上。

#table(
  columns: (1fr, 1.25fr, 1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*同一个问题*], [*Chebyshev*], [*Hoeffding*]),
  [$n = 1000$，$epsilon = 0.05$，$X_i in [0,1]$], [$sigma^2 <= 1\/4$，故界 $<= 0.25\/(1000 dot 0.0025) = 0.1$], [$2e^(-2 dot 1000 dot 0.0025) = 2e^(-5) approx 0.0135$],
  [要 $<= delta$ 需要的 $n$], [$n >= sigma^2\/(delta epsilon^2)$], [$n >= (ln(2\/delta))\/(2 epsilon^2)$（取 $b-a=1$）],
)

#block(breakable: false)[#ex("2023 Q8：用 Hoeffding 造硬币比例的置信区间")[
掷一枚正面概率为 $p$ 的硬币 $N$ 次，$X_i = 1$ 表示第 $i$ 次正面。用 $hat(p) = (X_1 + dots + X_N)\/N$ 估 $p$。
(a) 求 $1-delta$ 置信区间；(b) 讨论 $delta$ 与 $N$ 的影响。

#eng[
(a) Each $X_i$ satisfies $0 <= X_i <= 1$ and $E[X_i] = p$, so Hoeffding's inequality with $b-a = 1$ gives
$ "Pr"(|hat(p) - p| >= epsilon) <= 2 exp(-2N epsilon^2). $
Setting the right-hand side equal to $delta$ and solving for $epsilon$,
$ epsilon = sqrt((ln(2\/delta))\/(2N)), $
so $[hat(p) - epsilon, hat(p) + epsilon]$ is a $(1-delta)$ confidence interval for $p$.

(b) For fixed $N$, a larger $delta$ (i.e. lower confidence) makes $ln(2\/delta)$ smaller, hence the interval is *narrower*; a smaller $delta$ widens it. For fixed $delta$, the width is proportional to $1\/sqrt(N)$, so quadrupling $N$ halves the width, and the width goes to $0$ as $N -> infinity$. Numerically, with $N = 1000$ and $delta = 0.05$, $epsilon = sqrt(ln 40 \/ 2000) approx 0.043$, i.e. $hat(p) plus.minus 0.043$.
]

#cn[两个坑：① $X_i$ 是示性变量，取值范围是 $[0,1]$，所以 $b-a = 1$，*不要*代成 $p(1-p)$；② 题目问的是 $p$ 的区间，而 $hat(p)$ 是随机的，所以说的是"$p$ 落在随机区间里的概率 $>= 1-delta$"，*不能说*"$p$ 有 $1-delta$ 的概率落在 $[hat(p)-epsilon, hat(p)+epsilon]$"（第 7 章会专门讲这个禁忌）。]
]]

#phrase([By Hoeffding's inequality, with probability at least $1-delta$ the sample mean lies within $epsilon$ of its expectation, where $epsilon = sqrt(ln(2\/delta)\/(2 n))$.], [考场上先写这句话，再代数字——过程分就在这里。])

#ex([作业 12 · P1：同一个事件，Markov / Chebyshev / Hoeffding 三个界])[
  设 $X_1, dots, X_n$ iid $tilde "Unif"(0,2)$，$overline(X)_n$ 是样本均值。
  (a) 取 $n = 100$，分别用 Markov 不等式与 Chebyshev 不等式给 $P(overline(X)_(100) >= 5\/4)$ 的上界，哪一个更小？
  (b) 用 Hoeffding 不等式求最小的正整数 $n$，使 Hoeffding 界能保证 $P(|overline(X)_n - 1| >= 1\/4) <= 0.05$。
  #cn[读题：$X_i tilde "Unif"(0,2)$ 给出 $mu = 1$ 与 $sigma^2 = (2-0)^2\/12 = 1\/3$。
  (a) 对 $overline(X)_(100)$ 用 Markov 只需要期望 $1$；用 Chebyshev 需要 $"Var"(overline(X)_(100)) = (1\/3)\/100 = 1\/300$。
  (b) Hoeffding 里范围是 $b-a = 2$，指数里要除以 $(b-a)^2 = 4$——这是常见的漏项。]
  #eng[
    (a) $E[overline(X)_(100)] = 1$ and $op("Var")(overline(X)_(100)) = (1\/3)\/100 = 1\/300$.
    Markov: $P(overline(X)_(100) >= 5\/4) <= frac(1, 5\/4) = 4\/5 = 0.8$.
    Chebyshev: $P(overline(X)_(100) - 1 >= 1\/4) <= P(|overline(X)_(100) - 1| >= 1\/4) <= frac(1\/300, (1\/4)^2) = frac(16,300) = frac(4,75) approx 0.0533$.
    Chebyshev gives the smaller upper bound.
    (b) By Hoeffding's inequality with $b-a = 2$ and $epsilon = 1\/4$,
    $P(|overline(X)_n - 1| >= 1\/4) <= 2 exp(-frac(2n(1\/4)^2, 2^2)) = 2 e^(-n\/32)$.
    We need $2 e^(-n\/32) <= 0.05$, i.e. $e^(-n\/32) <= 0.025$, so $n >= 32 ln 40 approx 118.0$.
    The smallest positive integer is $n = 119$.
  ]
  #cn[*中文要点：*① 三个界的信息量不同：Markov 只用均值（0.8）、Chebyshev 用方差（0.0533）、Hoeffding 用范围（指数衰减）；
  ② Hoeffding 指数 $= 2n epsilon^2\/(b-a)^2 = 2n(1\/16)\/4 = n\/32$，不是 $n\/8$；③ 边界检查：$n=118$ 时 $2e^(-118\/32) approx 0.0501 > 0.05$，$n=119$ 时约 $0.0486 <= 0.05$。]
]

== 6.3 Jensen、Cauchy–Schwarz 与 KL：三条一句话结论

#term("詹森不等式", "Jensen's inequality")：若 $g$ 是凸函数，则 $E[g(X)] >= g(E[X])$；若 $g$ 凹，不等号反向。等号成立当且仅当 $g$ 在 $X$ 的支撑上是仿射的（或 $X$ 几乎必然是常数）。

*一行证明*：凸函数在 $mu = E[X]$ 处有一条支撑直线 $g(x) >= g(mu) + g'(mu)(x-mu)$。两边取期望，$(x-mu)$ 那项期望为 0，得 $E[g(X)] >= g(mu)$。

三个必会的特例（看到 $log$、$sqrt$、$1\/x$ 就想 Jensen）：

#table(
  columns: (auto, 1.2fr, 1.5fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*$g(x)$*], [*convex / concave*], [*结论与用途*]),
  [$x^2$], [convex], [$E[X^2] >= (E[X])^2$，即 $"Var"(X) >= 0$——这是"方差非负"的根源],
  [$1\/x$（$x>0$）], [convex], [$E[1\/X] >= 1\/E[X]$——估计倒数时"先平均再取倒数"会偏小],
  [$log x$（$x>0$）], [concave], [$E[log X] <= log E[X]$——最大熵与 KL 非负都靠它],
)

#term("柯西–施瓦茨不等式", "Cauchy–Schwarz inequality")：$|E[X Y]| <= sqrt(E[X^2] E[Y^2])$。

*一句话用途*：取 $X - mu_X$ 与 $Y - mu_Y$，立刻得到 $|"Cov"(X,Y)| <= sigma_X sigma_Y$，也就是 $|rho| <= 1$——相关系数永远在 $[-1,1]$ 里，这条结论考证明题时可以直接引用。

#term("KL 散度", "Kullback–Leibler divergence")：对两个概率向量 $p$、$r$，

#fx[$D(p upright("||") r) = sum_j p_j log_2 (p_j\/r_j) >= 0, quad "等号成立" <=> p = r$]

*一句话证明*（就是用一次 Jensen，考到了照抄）：

$D(p upright("||") r) = -sum_j p_j log_2 (r_j\/p_j) = -E_p [log_2 Y] >= -log_2 E_p [Y] = -log_2 1 = 0,$

其中 $Y = r_J\/p_J$（$J$ 以 $p_J$ 的概率取 $j$），所以 $E_p [Y] = sum_j r_j = 1$。它衡量"用 $r$ 去近似 $p$ 要付多少信息代价"，$D>=0$ 就是说"近似总有代价"。

#tip[*顺带一个必考小结论*：$n$ 个取值的离散分布，熵最大为 $log_2 n$，在均匀分布取到。证明同样是 Jensen：令 $Y = 1\/p_J$，则 $E[Y] = sum_j p_j dot (1\/p_j) = n$，于是
$H(X) = sum_j p_j log_2 (1\/p_j) = E[log_2 Y] <= log_2 E[Y] = log_2 n.$]

=== 6.3.1 熵：Jensen 的另一个考场脸

#term("熵", "entropy")：离散型 $X$ 取 $n$ 个不同值、概率 $p_1,dots,p_n$ 时
$H(X) = sum_(j=1)^n p_j log_2 (1\/p_j)$。它衡量"平均信息量"，是纯 Jensen 题：
$H <= log_2 n$（在均匀分布取到），因为 $Y = 1\/p_J$ 时 $E[Y] = sum p_j (1\/p_j) = n$，而 $log_2$ 是凹函数。

*固定一个概率后的最大熵*（作业 11 P5 的考试版）：若 $p_1 = p$ 固定，其余概率在 $1-p$ 上分配，则用 Jensen 得
$H_max(p) = -p log_2 p - (1-p)log_2(1-p) + (1-p)log_2 3$，等号在 $p_2=p_3=p_4=(1-p)\/3$ 取到。

#ex([作业 11 · P5：固定 $p_1=p$，证明 $p_2=p_3=p_4$ 时熵最大])[
  设 $X$ 取四个不同值，概率 $p_1,p_2,p_3,p_4 > 0$，$sum p_i = 1$，且 $p_1 = p$ 固定（$0<p<1$）。
  用 Jensen 不等式证明 $H(X)$ 在 $p_2 = p_3 = p_4 = (1-p)\/3$ 时最大，并写出最大值 $H_max(p)$。
  #cn[读题：把 $p_2,p_3,p_4$ 的部分写成"剩余概率 $(1-p)$ 乘以一个三值分布 $q_i = p_i\/(1-p)$ 的熵"，这样 $sum q_i = 1$，才能用 Jensen。
  $log_2 x$ 是凹函数，Jensen 给 $E[log_2 Y] <= log_2 E[Y]$；等号条件是 $Y$ 为常数，即 $q_2=q_3=q_4$。]
  #eng[
    Write $H(X) = -p log_2 p + sum_(i=2)^4 p_i log_2 (1\/p_i)$. Let $q_i = p_i\/(1-p)$, so $q_i > 0$ and $sum_(i=2)^4 q_i = 1$. Then
    $sum_(i=2)^4 p_i log_2 (1\/p_i) = (1-p) sum_(i=2)^4 q_i log_2 frac(1, (1-p) q_i)$.
    Since $x |-> log_2 x$ is concave, Jensen's inequality gives
    $sum_(i=2)^4 q_i log_2 frac(1,(1-p)q_i) <= log_2 sum_(i=2)^4 q_i frac(1,(1-p)q_i) = log_2 frac(3,1-p)$,
    with equality iff $q_2 = q_3 = q_4 = 1\/3$, i.e. $p_2 = p_3 = p_4 = (1-p)\/3$. Therefore
    $H_max (p) = -p log_2 p - (1-p) log_2 (1-p) + (1-p) log_2 3$.
  ]
  #cn[*中文要点：*① 凹函数的 Jensen 方向是 $E[f(Y)] <= f(E[Y])$，这里 $Y = 1\/((1-p)q_I)$；
  ② 最后一项 $(1-p)log_2 3$ 来自"剩余概率均分给 3 个值"——均分给 $m$ 个值就是 $(1-p)log_2 m$；
  ③ 特别地 $p=1\/4$ 时 $H_max = log_2 4 = 2$（四项均匀），可用来验算。]
]

== 6.4 大数定律与 CLT：三句话的区别

三个定理说的都是"$n -> infinity$ 时样本均值的行为"，但回答的是*三个不同的问题*：

#table(
  columns: (auto, 1.55fr, auto, 1.1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*定理*], [*一句话*], [*收敛类型*], [*给你什么*]),
  [WLLN], [$overline(X)_n -> mu$，即 $"Pr"(|overline(X)_n - mu| >= epsilon) -> 0$（$forall epsilon > 0$）], [依概率收敛], [一个*上界*：$sigma^2\/(n epsilon^2)$，可以反解 $n$],
  [SLLN], [$overline(X)_n -> mu$ 几乎必然（概率 1）], [几乎必然收敛], [一个*事实*：轨道最终会落在 $mu$ 附近，但不给速率],
  [CLT], [$(sqrt(n)(overline(X)_n - mu))\/sigma -> N(0,1)$], [依分布收敛], [一个*近似分布*：可以算 $overline(X)_n$ 落在某区间的概率],
)

*WLLN 的证明就是 Chebyshev*（三行，考到直接写）：

$"Pr"(|overline(X)_n - mu| >= epsilon) <= ("Var"(overline(X)_n))\/epsilon^2 = sigma^2\/(n epsilon^2) -> 0.$

*三者最实用的区别*：LLN 说"平均*趋于* $mu$"——给的是一个*数*；CLT 说"平均的*误差*长什么样"——给的是一个*分布*，而且告诉你误差是 $1\/sqrt(n)$ 量级。所以"要多大的 $n$"用 CLT 或 Hoeffding 算，"这个估计一定对吗"用 LLN 说。

*同一个问题，三种工具给出的 $n$*（$p = 0.5$，$epsilon = 0.02$，$delta = 0.05$）：

#table(
  columns: (auto, 1.2fr, 1.4fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*工具*], [*方程*], [*结果*]),
  [CLT], [$(1.96 dot 0.5 \/ 0.02)^2$], [$n >= 2401$（最紧，但是近似）],
  [Hoeffding], [$ln(2\/0.05)\/(2 dot 0.02^2)$], [$n >= 4612$（非渐近，有保证）],
  [Chebyshev], [$0.25\/(0.05 dot 0.02^2)$], [$n >= 12500$（只用了方差，最松）],
)

#warn[两个不能混的说法：① CLT 是*渐近*结论，$n$ 小时不保证；Hoeffding 是*非渐近*结论，对每个有限 $n$ 都成立——题目问 "which bound holds for finite $n$" 时应答 Hoeffding。② "依概率收敛"与"几乎必然收敛"不是一回事：SLLN 更强，但它不给速率，所以算 $n$ 时用不上。]

== 6.5 蒙特卡洛（一）：逆变换法

核心事实只有一条：*把 CDF 倒过来，就能把均匀分布变成任何分布*。

#term("逆变换法", "inverse transform method")：设 $F$ 连续且严格增，$U tilde "Unif"(0,1)$，则 $X = F^(-1)(U)$ 的 CDF 恰为 $F$；反过来 $F(X) tilde "Unif"(0,1)$。

*证明（两行，考试爱考）*：

$"Pr"(X <= x) = "Pr"(F^(-1)(U) <= x) = "Pr"(U <= F(x)) = F(x).$

*操作步骤*：

+ 写出 $F(x)$，确认它在支撑上从 $0$ 涨到 $1$；
+ 令 $U = F(x)$，解出 $x$，得到 $x = F^(-1)(U)$；
+ 把 $U$ 的取值区间按 $F$ 的分段点切开（$F$ 在哪里换表达式，$U$ 就在对应的 $F$ 值处换分支）；
+ 需要多少个样本，就独立生成多少个 $U$ 代进去。

三个必须会手算的例子：

#table(
  columns: (auto, 1.4fr, 1fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*目标分布*], [*解 $U = F(x)$*], [*采样公式*]),
  [$"Expo"(lambda)$], [$U = 1 - e^(-lambda x)$], [$X = -ln(1-U)\/lambda$，也可写 $-ln U\/lambda$],
  [$"Unif"(a,b)$], [$U = (x-a)\/(b-a)$], [$X = a + (b-a)U$],
  [$F(x) = x^2$，$0<x<1$], [$U = x^2$], [$X = sqrt(U)$],
)

*离散情形*：把 $[0,1]$ 按累积概率切成若干段，$U$ 落在第 $j$ 段就取 $x_j$。例如 $p = (0.2, 0.5, 0.3)$ 对应 $x = 1, 2, 3$，则 $(0,0.2]$ 取 1、$(0.2,0.7]$ 取 2、$(0.7,1]$ 取 3；若 $U = 0.4$，答案是 $X = 2$。

#tip[期末若考，只会这样问：给一个*分段* CDF（像作业 9 第 2 题那样），要你写出 $F^(-1)(U)$ 的*分段表达式*；或者给一张 PMF 表和一个具体的 $U$ 值，问取哪个 $x_j$。不会让你证明收敛性，也不会考高维。]

#warn[分段 CDF 最容易错在*断点*：$F$ 在 $x=1$ 处从 $x^2\/2$ 换到 $1-(2-x)^2\/2$，对应 $U = F(1) = 1\/2$，所以 $F^(-1)$ 的分支点是 $U = 1\/2$，不是 $U = 1$。写完代一个端点验算：$U=1\/2$ 应给出 $x=1$。]

== 6.6 蒙特卡洛（二）：接受-拒绝法

问题：$f$ 采样不了（没有显式 $F^(-1)$），但另一个密度 $g$ 很好采样。办法：*从 $g$ 采样，再按比例把"不像 $f$"的样本扔掉*。

*前提*：找常数 $C$ 使

#fx[$f(x) <= C g(x) quad "对所有" x, quad "即" C >= sup_x f(x)\/g(x)$]

*四步操作*：

+ 从 $g$ 生成 $Y$；
+ 生成 $U tilde "Unif"(0,1)$（与 $Y$ 独立）；
+ 若 $U <= f(Y)\/(C g(Y))$，令 $X = Y$ 并输出；否则扔掉，回到第 1 步；
+ 重复直到拿到足够多的样本。

*为什么对*（三条结论，考试可以直接背）：

#fx[$"Pr"("accept" | Y=y) = (f(y))\/(C g(y)), quad "Pr"("accept") = 1\/C, quad f_(Y|"accept")(y) = f(y)$]

中间那条是 LOTP：$integral (f(y)\/(C g(y))) g(y) dif y = (1\/C) integral f = 1\/C$；最后一条是 Bayes：
$f_(Y|"accept")(y) = (f(y)\/(C g(y))) g(y) \/ (1\/C) = f(y)$。

*效率*：接受率 $= 1\/C$，平均尝试次数 $= C$。所以 $C$ 越接近 $sup f\/g$ 越好——$C$ 取大了不会错，只是浪费样本。

#ex([Beta(2,4)：算 $C$、算接受率])[
用 $g = "Unif"(0,1)$ 作提议分布，生成 $"Beta"(2,4)$ 的样本。求 $C$、接受率与平均尝试次数。

#eng[
For $"Beta"(2,4)$, $B(2,4) = Gamma(2)Gamma(4)\/Gamma(6) = 1\/20$, so $f(x) = 20x(1-x)^3$ on $(0,1)$, and $g(x) = 1$.
$ C = sup_(0<x<1) f(x)\/g(x) = sup_(0<x<1) 20x(1-x)^3. $
Differentiating $20x(1-x)^3$ gives $20(1-x)^2(1-4x)$, which vanishes at $x = 1\/4$; hence
$ C = 20 dot (1\/4) dot (3\/4)^3 = 135\/64 approx 2.11. $
The acceptance probability is $1\/C = 64\/135 approx 0.474$, so on average $135\/64 approx 2.11$ proposals are needed per accepted sample.
]

#cn[三步拿满分：*求导找最大值*（不要凭感觉说"在 $x=1\/4$ 最大"）→ 代回得 $C$ → 接受率 $1\/C$。注意 $C$ 是 $f\/g$ 的上确界，$g$ 归一化过，所以 $C >= 1$ 永远成立；若算出 $C<1$，说明你 $f$ 或 $g$ 写错了。]
]

#ex([用指数分布生成标准正态（$|Z|$ 的技巧）])[
设 $Z tilde N(0,1)$。用 $g(x) = e^(-x)$（$x>0$）生成 $X = |Z|$，求 $C$ 与接受率。

#eng[
For $x>0$, $f_X (x) = sqrt(2\/pi) e^(-x^2\/2)$, and $g(x) = e^(-x)$. Then
$ (f_X (x))\/(g(x)) = sqrt(2\/pi) e^(-x^2\/2 + x) = sqrt(2e\/pi) e^(-(x-1)^2\/2), $
whose maximum is attained at $x = 1$. Hence $C = sqrt(2e\/pi) approx 1.316$, the acceptance probability is $1\/C = sqrt(pi\/(2e)) approx 0.760$, and the acceptance condition is
$ U <= e^(-(Y-1)^2\/2). $
Finally, take $Z = X$ with probability $1\/2$ and $Z = -X$ otherwise.
]

#cn[这题的价值在于"*用对称性把双边变单边*"：先只生成 $|Z|$（支撑在 $(0,infinity)$，才好用指数分布盖住），再随机加负号。考试若问"为什么不能直接用指数分布盖住整个正态"，答案就是：正态支撑是 $(-infinity,infinity)$，指数分布只在 $x>0$ 有质量，概率比无定义。]
]

#tip[期末若考，只会这样问：① 给 $f$ 和 $g$，求 $C$；② 求接受率或"平均要试几次"；③ 问"被接受的样本服从什么分布"（答：$f$）；④ 给一个具体的 $Y$ 和 $U$，问接不接受。不会让你写循环，也不会考多维。]

#ex([作业 11 · P2：两个提议分布 $g_1, g_2$ 的 $C$ 与接受率])[
  目标 PDF $f(x) = 12x(1-x)^2$（$0<x<1$），两个提议：$g_1(x)=1$ 与 $g_2(x)=2(1-x)$（都在 $0<x<1$）。
  (a) 分别求满足 $f(x) <= C_i g_i(x)$ 的最小 $C_i$、单次接受概率 $1\/C_i$，判断哪个更高效；
  (b) 选 $g_2$：用逆变换法生成提议、写出接受条件，并给出获得一个样本的期望尝试次数。
  #cn[读题：(a) 求 $f\/g$ 的最大值（上确界），用求导；$g_1$ 的 $f\/g_1=12x(1-x)^2$ 在 $x=1\/3$ 取最大，$g_2$ 的 $f\/g_2 = 6x(1-x)$ 在 $x=1\/2$ 取最大。
  (b) $g_2$ 的 CDF 是 $G_2(x)=2x-x^2$，反解 $U=2X-X^2$ 得 $X=1 - sqrt(1-U)$，由于 $1-U$ 与 $U$ 同分布，写成 $1 - sqrt(U)$ 也可。
  接受条件就是 $V <= f(X)\/(C_2 g_2(X))$。]
  #eng[
    (a) For $g_1$: $f(x)\/g_1(x) = 12x(1-x)^2$. Differentiating gives $12(1-x)(1-3x)$, so the maximum is at $x=1\/3$ and
    $C_1 = 12 dot (1\/3)(2\/3)^2 = 16\/9$, hence $1\/C_1 = 9\/16 = 0.5625$.
    For $g_2$: $f(x)\/g_2(x) = 6x(1-x)$, maximized at $x = 1\/2$, so $C_2 = 6 dot (1\/2)(1\/2) = 3\/2$ and $1\/C_2 = 2\/3 approx 0.667$.
    Since $1\/C_2 > 1\/C_1$, $g_2$ is the more efficient proposal.
    (b) The CDF of $g_2$ is $G_2(x) = integral_0^x 2(1-t) dif t = 2x - x^2$. Drawing $U tilde "Unif"(0,1)$, solve $U = 2X - X^2$:
    $X = 1 - sqrt(1-U)$ (the branch in $(0,1)$), which has the same distribution as $1 - sqrt(U)$.
    Draw $V tilde "Unif"(0,1)$ independently and accept $X$ if
    $V <= frac(f(X), C_2 g_2(X)) = frac(12X(1-X)^2, (3\/2) dot 2(1-X)) = 4X(1-X)$.
    Each acceptance probability is $1\/C_2 = 2\/3$, and the number of attempts is geometric with mean $C_2 = 3\/2$.
  ]
  #cn[别把"效率"和"尝试次数"写反：接受概率是 $1\/C$，平均尝试次数是 $C$。$C_1 = 16\/9 approx 1.78$ 次、$C_2 = 3\/2 = 1.5$ 次。]
]

== 6.7 蒙特卡洛（三）：用样本均值估积分、概率与 $pi$

一切从这一行开始（它就是 SLLN 的工程版）：

#fx[$E[g(X)] approx (1\/n) sum_(i=1)^n g(X_i), quad X_i "iid" tilde F$]

对积分只需一步换元：$U tilde "Unif"(a,b)$ 时 $E[g(U)] = (1\/(b-a)) integral_a^b g(x) dif x$，于是

#fx[$integral_a^b g(x) dif x = (b-a) E[g(U)] approx (b-a)(1\/n) sum_(i=1)^n g(U_i)$]

*估概率*就用示性变量：$"Pr"(X in A) = E[I_A(X)] approx (1\/n) sum_i I_A(X_i)$，也就是"落在 $A$ 里的样本比例"。

#ex([用 MC 估 $pi$：两种写法，方差差 6 倍])[
(a) 在正方形 $[-1,1]^2$ 里均匀撒 $n$ 个点，数落在单位圆内的个数 $K$，用 $hat(pi)_1 = 4K\/n$ 估 $pi$。
(b) 用 $integral_0^1 4\/(1+x^2) dif x = pi$，取 $U_i tilde "Unif"(0,1)$，用 $hat(pi)_2 = (1\/n) sum_i 4\/(1+U_i^2)$ 估 $pi$。
比较 $n = 10^4$ 时两者的标准差。

#eng[
(a) Let $Z_i = I\{X_i^2 + Y_i^2 <= 1\}$. Then $Z_i tilde "Bern"(pi\/4)$, so $E[hat(pi)_1] = pi$ and
$ "Var"(hat(pi)_1) = 16 dot (pi\/4)(1 - pi\/4)\/n = (16 dot 0.7854 dot 0.2146)\/n = 2.697\/n. $
With $n = 10^4$ the standard deviation is $1.642\/100 approx 0.0164$.

(b) Here $g(x) = 4\/(1+x^2)$, $E[g(U)] = pi$, and
$ E[g(U)^2] = integral_0^1 (16)\/((1+x^2)^2) dif x = 8 [x\/(1+x^2) + arctan x]_0^1 = 4 + 2pi approx 10.283, $
so $"Var"(g(U)) = 10.283 - pi^2 approx 0.414$ and $"Var"(hat(pi)_2) = 0.414\/n$. With $n = 10^4$ the standard deviation is $0.643\/100 approx 0.0064$.
]

#cn[两个估计都无偏，但 (b) 的方差只有 (a) 的 $0.414\/2.697 approx 15%$，同样 $n$ 下误差小 2.5 倍。原因：示性变量把"圆内/圆外"压成 0/1，信息损失大；(b) 每个样本都带着"离 $pi$ 多近"的连续信息。这就是*方差缩减*最朴素的一课。]
]

*误差的量级*：$"Var"(hat(mu)_n) = "Var"(g(X))\/n$，所以标准差是 $sigma_g\/sqrt(n)$。

#warn[*"准不准"只有三句话*：① 误差按 $1\/sqrt(n)$ 缩小，*精度提高 10 倍要 100 倍样本*；② 想给"保证"（有限 $n$ 也成立）就用 Hoeffding，想给"典型误差"就用 $sigma_g\/sqrt(n)$；③ 报告结果时永远写"估计值 $plus.minus$ 一个标准差"，只写一个数是不完整的。]

#ex([Hoeffding 界用在 $hat(pi)_1$ 上：为什么"3 位小数"要三千万次])[
接着上题：$hat(pi)_1 = 4K\/N$ 落在 $[0,4]$ 内，$E[hat(pi)_1] = pi$，各次独立，所以 $b - a = 4$。Hoeffding 给
#fx[$"Pr"(|hat(pi)_1 - pi| >= epsilon) <= 2 exp(-(2 N epsilon^2)\/(4^2)) = 2 exp(-N epsilon^2\/8)$]
令右边 $<= delta$ 并解 $N$：
#fx[$N >= (8 ln(2\/delta))\/(epsilon^2)$]
取 $delta = 0.05$（$ln 40 approx 3.69$）：$epsilon = 0.05$ 要 $N >= 11 800$；$epsilon = 0.01$ 要 $N >= 295 000$；$epsilon = 0.001$ 要 $N >= 2.95 times 10^7$。
]

#cn[对照上题 (a) 的实际标准差：$sigma = 1.64\/sqrt(N)$，$N = 10^4$ 时典型误差约 $0.016$，而 Hoeffding 在同一个 $N$ 只保证 $epsilon = sqrt(8 ln 40 \/ 10^4) approx 0.054$——松了 3 倍多，因为 Hoeffding 要在 $[0,4]$ 上*所有*分布里同时成立。两者的收敛速度都是 $1\/sqrt(N)$，差别只在常数：Hoeffding 是 $sqrt(8 ln(2\/delta)) approx 5.43$，$sigma$ 型是 $1.64$（$delta = 0.05$）。*问"典型误差"用 $sigma\/sqrt(N)$，问"保证"用 Hoeffding。*]

#ex([作业 11 · P3：两个无偏 MC 估计量的方差与所需样本量])[
  要估 $I = integral_0^1 x^2 dif x = 1\/3$，$U_1,dots,U_n "iid" tilde "Unif"(0,1)$。
  Method A：$hat(I)_A = (1\/n) sum_(i=1)^n U_i^2$；Method B：$hat(I)_B = frac(1, 2n) sum_(i=1)^n [U_i^2 + (1-U_i)^2]$。
  (a) 求 $E[hat(I)_A]$、$E[hat(I)_B]$，是否都无偏？
  (b) 求 $op("Var")(hat(I)_A)$、$op("Var")(hat(I)_B)$（关于 $n$）；若要求方差不超过 $1\/1800$，各自最少需要多少样本？哪个方差更小？
  #cn[读题：Method B 里令 $Y_i = U_i^2 + (1-U_i)^2 = 2U_i^2 - 2U_i + 1$，先求 $E[Y_i] = 2\/3$ 与 $E[Y_i^2] = 7\/15$，再算方差。
  最外面的 $1\/n$ 或 $1\/(2n)$ 在平方时不要漏掉。]
  #eng[
    (a) $E[U_i^2] = 1\/3$, so $E[hat(I)_A] = 1\/3 = I$.
    $E[Y_i] = 2 E[U_i^2] - 2 E[U_i] + 1 = 2\/3$, so $E[hat(I)_B] = (1\/2) dot (2\/3) = 1\/3 = I$. Both are unbiased.
    (b) $op("Var")(U_i^2) = E[U_i^4] - (E[U_i^2])^2 = 1\/5 - 1\/9 = 4\/45$, so $op("Var")(hat(I)_A) = frac(4, 45n)$.
    $E[Y_i^2] = E[(2U_i^2 - 2U_i + 1)^2] = 4 E[U_i^4] + 4 E[U_i^2] + 1 - 8 E[U_i^3] + 4 E[U_i^2] - 4 E[U_i] = 7\/15$,
    so $op("Var")(Y_i) = 7\/15 - (2\/3)^2 = 1\/45$ and $op("Var")(hat(I)_B) = frac(1, 4n) dot op("Var")(Y_i) = frac(1, 180n)$.
    $frac(4, 45n) <= frac(1, 1800)$ requires $n >= 160$; $frac(1, 180n) <= frac(1, 1800)$ requires $n >= 10$.
    Since $1\/(180n) < 4\/(45n)$, Method B has smaller variance.
  ]
  #cn[$E[Y_i^2]$ 的展开要逐项配对：$(2U^2 - 2U + 1)^2 = 4U^4 + 4U^2 + 1 - 8U^3 + 4U^2 - 4U$；常数项 $E[1] = 1$、$E[U] = 1\/2$、$E[U^2]=1\/3$、$E[U^3]=1\/4$、$E[U^4]=1\/5$。]
]

== 6.8 蒙特卡洛（四）：重要性采样

两个动机：$f$ 采样不了；或事件太稀有，普通 MC 撒 $10^15$ 个点才中一个（全是 0，方差 0，答案也是 0）。

*推导只有一行*（把 $1$ 写成 $g\/g$）：

#fx[$H = E_f [h(Y)] = integral h(y) f(y) dif y = integral h(y) (f(y)\/(g(y))) g(y) dif y = E_g [ h(Y) w(Y) ], quad w(y) = (f(y))\/(g(y))$]

于是估计量

#fx[$hat(H) = (1\/n) sum_(j=1)^n h(Y_j) (f(Y_j))\/(g(Y_j)), quad Y_j tilde g "独立同分布"$]

*三条必须会说的性质*：

+ *无偏*：$E_g [hat(H)] = E_g [h(Y)w(Y)] = H$，对任何满足支撑条件的 $g$ 都成立；
+ *方差*：$"Var"(hat(H)) = (1\/n)(E_g [h^2 w^2] - H^2)$——$w$ 波动越大方差越大，所以 $g$ 要"长得像 $|h| f$"；
+ *条件*：$g(y) > 0$ 在一切 $h(y)f(y) != 0$ 的地方成立，否则会有样本被漏掉（有偏）。

#ex([稀有事件：估 $P(Y > 8)$、$Y tilde N(0,1)$])[
直接用 MC：$hat(p) = (1\/n) sum_j I\{Y_j > 8\}$，$Y_j tilde N(0,1)$。改用 $g = N(8,1)$ 的重要性采样，写出权重并说明为什么这样更好。

#eng[
The target is $p = "Pr"(Y > 8) = E_f [I\{Y > 8\}]$ with $f = phi$. Take $g$ to be the $N(8,1)$ density. Then for $y > 8$,
$ w(y) = (f(y))\/(g(y)) = exp(-(y^2 - (y-8)^2)\/2) = exp(-8y + 32), $
and the importance-sampling estimator is
$ hat(p) = (1\/n) sum_(j=1)^n I\{Y_j > 8\} e^(-8Y_j + 32), quad Y_j tilde N(8,1). $
]

#cn[为什么非要换？$p approx 6.2 times 10^(-16)$，普通 MC 要*一次*命中期望约 $1\/p approx 1.6 times 10^(15)$ 个样本；换成 $N(8,1)$ 后约一半样本落在 $y>8$，权重 $e^(-8y+32)$ 把"采样太密"的部分除回去。这就是重要性采样的全部思想：*在你关心的区域多采样，再用 $w$ 纠正回来*。]
]

#warn[重要性采样最反直觉的一点：*无偏不等于低方差*。若 $g$ 的尾巴比 $f$ 薄（比如用 $N(0,1)$ 去估 $N(0,1)$ 的 $10 sigma$ 尾），少数样本的 $w$ 会巨大，方差可能无穷大，估出来的数忽大忽小。选择 $g$ 的原则是"$f\/g$ 有界、且尽量平"；理论最优是 $g prop |h| f$（此时方差为 0），但那个 $g$ 往往也采样不了。]

#ex([作业 11 · P4：重要性采样估尾部概率，$g$ 的支撑必须盖住目标])[
  设 $X tilde "Unif"(0,1)$，要估 $p = P(X > 7\/8)$。提议分布
  $g(y) = cases(4\/7 & quad 0 < y <= 7\/8, 4 & quad 7\/8 < y < 1, 0 & quad "otherwise")$，
  取 $Y_1,dots,Y_n "iid" tilde g$。
  (a) 验证 $g$ 是合法 PDF；构造 $p$ 的重要性采样估计量并证明其期望等于 $p$（无偏）；若改用 "$Y_i > 7\/8$ 的比例" 来估，正确吗？算出其期望。
  (b) 8 个独立样本全都不满足 $X > 7\/8$（标准 MC）与全都不满足 $Y > 7\/8$（用 $g$ 的重要性采样）的概率各是多少？
  再考虑提议 $h(y) = 8$（$0<y<1\/8$）：它能用于标准的重要性采样公式吗？说明理由。
  #cn[读题：$g$ 在 $7\/8$ 处跳变，积分分两段；权重大小 $(1\/g)$ 在尾部是 $1\/4$、在 $(0,7\/8]$ 是 $7\/4$。
  若直接用比例 $\hat q = (1\/n)sum I(Y_i>7\/8)$，那是"把 $g$ 的样本当成均匀样本"，期望为 $P_g(Y>7\/8)=1\/2$，不是 $p=1\/8$。
  (b) 的 $h$ 支撑只在 $(0,1\/8)$，尾部一个样本都不可能有。]
  #eng[
    (a) $integral_(-oo)^(oo) g(y) dif y = (4\/7)(7\/8) + 4(1\/8) = 1\/2 + 1\/2 = 1$, so $g$ is a valid PDF.
    The importance-sampling estimator is $hat(p) = (1\/n) sum_(i=1)^n I(Y_i > 7\/8) \/ g(Y_i)$, with $Y_i "iid" tilde g$.
    Its expectation is
    $E[hat(p)] = integral I(y > 7\/8) frac(1,g(y)) g(y) dif y = integral_(7\/8)^1 dif y = 1\/8 = p$,
    so $hat(p)$ is unbiased.
    If instead $hat(q) = (1\/n) sum_(i=1)^n I(Y_i > 7\/8)$, then $E[hat(q)] = P_g(Y > 7\/8) = integral_(7\/8)^1 4 dif y = 1\/2 != 1\/8$, so it is biased.
    (b) Under standard MC, $P(X <= 7\/8) = 7\/8$, so the probability that all 8 samples miss is $(7\/8)^8$.
    Under $g$, $P_g(Y <= 7\/8) = integral_0^(7\/8) 4\/7 dif y = 1\/2$, so the probability that all 8 miss is $(1\/2)^8 = 1\/256$.
    The proposal $h$ has support $(0,1\/8)$, where $I(y > 7\/8) = 0$ for every sample; hence $hat(p) = 0$ with probability 1,
    and the support condition ($g>0$ wherever $h dot f != 0$) fails, so $h$ cannot be used.
  ]
  #cn[*中文要点：*① 重要性采样的正确写法是 $I(Y>7\/8)\/g(Y)$，不是只有 $I$；② $g$ 的尾部密度 4 是均匀密度 1 的 4 倍，样本更多地落在尾部，这正是重要性采样的目的；
  ③ 支撑条件 $g(y)>0$ wherever $h(y)f(y)>0$ 不能违背；④ 标准 MC 全是 0 的概率 $(7\/8)^8 approx 0.3436$，重要性采样改进到 $1\/256 approx 0.0039$。]
]

== 6.9 作业原题精讲

#hwtag(9) 作业 9 前三题把本章三种"手算"各考了一遍：逆变换（第 2 题）、接受概率（第 3 题）、CLT 定 $n$（第 4 题）。下面两题是期末最可能改一改就上的原型。

#tip[2026 年 12 月新布置的作业 11（P2–P5）与作业 12（P1、P2）已并入本章正文：接受-拒绝的两种提议（6.6）、MC 估计量的方差与样本量（6.7）、重要性采样的支撑条件（6.8）、固定 $p_1$ 的最大熵（6.3.1）、Markov / Chebyshev / Hoeffding 比较与指数和的下尾 Chernoff（6.2.5、6.2.4）。本章末尾 6.9.3 有索引表。]

#block(breakable: false)[
=== 6.9.1 作业 9 第 2 题：分段 CDF 的逆变换

#ex([Piecewise CDF → $F^(-1)(U)$])[
$F(x) = 0$（$x <= 0$）；$F(x) = x^2\/2$（$0 < x <= 1$）；$F(x) = 1 - (2-x)^2\/2$（$1 < x < 2$）；$F(x) = 1$（$x >= 2$）。
设 $U tilde "Unif"(0,1)$，用逆变换法把 $X = F^(-1)(U)$ 写成 $U$ 的函数。

#eng[
On $0 < x <= 1$: $U = x^2\/2$, so $x = sqrt(2U)$. This branch covers $0 < U <= F(1) = 1\/2$.

On $1 < x < 2$: $U = 1 - (2-x)^2\/2$, so $(2-x)^2 = 2(1-U)$ and, since $x < 2$, $x = 2 - sqrt(2(1-U))$. This branch covers $1\/2 < U < 1$.

Therefore
$ X = F^(-1)(U) = cases(sqrt(2U) & quad 0 < U <= 1\/2, 2 - sqrt(2(1-U)) & quad 1\/2 < U < 1) $
As a check, $U = 1\/2$ gives $x = 1$ from both branches, and $U -> 1$ gives $x -> 2$.
]

#cn[这题的唯一考点是*分支点*：先算 $F$ 在分段点处的值（$F(1) = 1\/2$），它把 $U$ 的区间切成 $(0,1\/2]$ 与 $(1\/2,1)$。写完后*一定代端点验算*——这是阅卷人最想看到的一句话。]
]
]

=== 6.9.2 作业 9 第 3 题：一次伪装的接受-拒绝

#block(breakable: false)[#ex([$A = \{U < e^(-lambda X)\}$：接受概率与条件分布])[
设 $X tilde "Expo"(lambda)$，$U tilde "Unif"(0,1)$ 且与 $X$ 独立，$A = \{U < e^(-lambda X)\}$。
求 $"Pr"(A)$ 与 $"Pr"(X <= t | A)$，并指出条件分布。

#eng[
By the law of total probability, conditioning on $X = x$,
$ "Pr"(A) = integral_0^infinity "Pr"(U < e^(-lambda x)) lambda e^(-lambda x) dif x = integral_0^infinity e^(-lambda x) lambda e^(-lambda x) dif x = lambda integral_0^infinity e^(-2lambda x) dif x = 1\/2. $
Similarly, for $t >= 0$,
$ "Pr"(X <= t, A) = integral_0^t e^(-2lambda x) lambda dif x = (1 - e^(-2lambda t))\/2, $
so
$ "Pr"(X <= t | A) = ("Pr"(X <= t, A))\/( "Pr"(A)) = 1 - e^(-2lambda t), quad t >= 0. $
Hence $X | A tilde "Expo"(2lambda)$.
]

#cn[把这件事翻译成本章的语言：目标密度 $f(x) = 2lambda e^(-2lambda x)$，提议密度 $g(x) = lambda e^(-lambda x)$，$f\/g = 2e^(-lambda x) <= 2$，所以 $C = 2$；接受概率 $f\/(C g) = e^(-lambda x)$ 正好就是题里的 $e^(-lambda X)$，而 $"Pr"(A) = 1\/C = 1\/2$——*作业题就是接受-拒绝的一个特例*。看懂这一层，6.6 的三条结论就不用背了。]
]]

=== 6.9.3 作业 11/12 在本章的落点（索引）

#table(columns: (auto, auto, 1fr), inset: (x: 6pt, y: 3pt),
  [作业], [本节], [原型 / 动作],
  [11 P2], [6.6], [两个提议 $g_1,g_2$：求 $C$、接受率、逆变换与接受条件],
  [11 P3], [6.7], [两个无偏估计量的方差与样本量（对称性方差缩减）],
  [11 P4], [6.8], [重要性采样：权重、无偏性、支撑条件],
  [11 P5], [6.3.1], [固定 $p_1$ 的最大熵（Jensen，凹函数方向）],
  [12 P1], [6.2.5], [Markov / Chebyshev / Hoeffding 三个界比较],
  [12 P2], [6.2.4], [指数和的下尾 Chernoff 界（$t<0$）],
)

== 6.10 本章易错点

#warn[Chebyshev 管的是*双边*——$"Pr"(|X-mu| >= a)$。若题目问 $"Pr"(X - mu >= a)$（单边），套 Chebyshev 会得到 $sigma^2\/a^2$ 这个"合法但很松"的答案；标准做法是 6.2.3 的 Cantelli，或者直接用 Chernoff。]

#warn[Markov 要求*非负*。对一般的 $X$ 必须写成 $|X|$：$"Pr"(|X| >= a) <= E|X|\/a$。忘了绝对值是这一章最常见的硬伤。]

#warn[Chernoff 的 $t$ 有方向。上尾 $P(X >= a)$ 取 $t > 0$，下尾 $P(X <= a)$ 取 $t < 0$；两处都要求 $M_X (t)$ 在该侧存在。写解答时把 $"for any" t > 0$ 写在最前面，别只写"for some $t$"。]

#warn[求导得到驻点后，必须说明它是最小值（$h'' > 0$，或"两端趋于 $infinity$"）。另外 $t^*$ 必须落在允许的区间里：Poisson 那题 $t^* = ln(a\/lambda)$，只有 $a > lambda$ 时才是正的。]

#warn[Hoeffding 里 $b-a$ 是*单个* $X_i$ 的取值范围，不是 $overline(X)_n$ 的，也不是 $sigma$。伯努利题里 $b-a = 1$，不要代 $p(1-p)$。]

#warn[接受率是 $1\/C$，不是 $1\/sup f$，也不是 $integral f\/g$。$C$ 必须取 $sup f\/g$：取小了不等式不成立（采样分布错），取大了只是浪费样本（接受率变低但结果仍对）。]

#warn[逆变换的分段点按 $F$ 的值切，不按 $x$ 切。$F(1) = 1\/2$ 就意味着 $U$ 在 $1\/2$ 处换分支；写反了整题零分。]

== 6.11 本章自测清单

#chk[能不看书写出 Markov 的证明（用 $I\{X >= a\} <= X\/a$ 取期望）]
#chk[能默写 Chebyshev 的两种形式，并说出 $k=2,3$ 时界是多少]
#chk[能独立推出 $P(|X-E[X]| >= a) <= 2sigma^2\/(sigma^2+a^2)$（含对 $t$ 求最优那一步）]
#chk[能写出 Poisson 的 $M_X (t)$，并求出 Chernoff 界里的 $t^* = ln(a\/lambda)$]
#chk[能说明为什么 Hoeffding 比 Chebyshev 强、代价是什么（要知取值范围）]
#chk[看到 $log$、$1\/x$、$x^2$ 能立刻说出 Jensen 的方向与等号条件]
#chk[能用一句话证明 $D(p upright("||") r) >= 0$，并说出最大熵是 $log_2 n$]
#chk[能用三行证 WLLN，并说清 WLLN / SLLN / CLT 各给什么]
#chk[能给 Bernstein 型问题选工具：只给 $mu,sigma$ 用哪个？给区间又独立用哪个？]
#chk[能对分段 CDF 写出 $F^(-1)(U)$ 并代端点验算]
#chk[能算 $C = sup f\/g$、接受率 $1\/C$、平均尝试次数 $C$]
#chk[能算 MC 估计的标准差 $sigma_g\/sqrt(n)$，并说"精度 10 倍要 100 倍样本"]
#chk[能写出重要性采样的 $w = f\/g$、说明无偏、说出方差何时会爆炸]

== 6.12 本章术语表

#table(
  columns: (auto, 1.15fr, 1.7fr),
  stroke: 0.5pt + rgb("#D5DEE7"),
  table.header([*中文*], [*English*], [*一句话*]),
  [马尔可夫不等式], [Markov's inequality], [非负 + 均值，$P(X>=a) <= E[X]\/a$，最粗但前提最少],
  [切比雪夫不等式], [Chebyshev's inequality], [均值 + 方差，$P(|X-mu|>=a) <= sigma^2\/a^2$],
  [单边切比雪夫], [Cantelli / one-sided Chebyshev], [$P(X-mu>=a) <= sigma^2\/(sigma^2+a^2)$，对小 $a$ 也有意义],
  [切尔诺夫界], [Chernoff bound], [用 MGF 放大：$inf_(t>0) e^(-t a)M_X (t)$，指数级尾界],
  [霍夫丁不等式], [Hoeffding's inequality], [独立 + 有界，$2e^(-2 n epsilon^2\/(b-a)^2)$，非渐近],
  [詹森不等式], [Jensen's inequality], [convex：$E[g(X)] >= g(E[X])$；concave 则反向],
  [KL 散度], [Kullback–Leibler divergence], [$sum p log(p\/r) >= 0$，衡量两个分布的差异],
  [弱大数定律], [weak law of large numbers], [$overline(X)_n$ 依概率收敛到 $mu$],
  [强大数定律], [strong law of large numbers], [$overline(X)_n$ 几乎必然收敛到 $mu$],
  [中心极限定理], [central limit theorem], [标准化后的 $overline(X)_n$ 趋于 $N(0,1)$],
  [逆变换法], [inverse transform method], [$X = F^(-1)(U)$，把均匀分布变成任意分布],
  [接受-拒绝法], [acceptance-rejection method], [从 $g$ 采样、以概率 $f\/(C g)$ 接受，接受率 $1\/C$],
  [提议分布], [proposal distribution], [接受-拒绝与重要性采样里那个"好采样"的 $g$],
  [重要性采样], [importance sampling], [用 $w = f\/g$ 加权，把 $g$ 的样本折算成 $f$ 下的期望],
  [蒙特卡洛积分], [Monte Carlo integration], [用样本均值代替积分/期望，误差 $prop 1\/sqrt(n)$],
)

#text(size: 8.5pt, fill: gray)[来源：Lecture 7（Monte Carlo Methods，p1–p104）、Homework 9 Problem 2–4、Homework 11 P2–P5、Homework 12 P1–P2、2023 Spring 期末 Q8、Q9]
