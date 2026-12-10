#import "template.typ": *

// 图 7-1：Uniform(0,theta) 的似然函数（不新建 SVG，用 Typst 直接画）
#let likplot() = align(center, block(
  width: 350pt, height: 136pt, fill: rgb("#FBFCFD"),
  stroke: 0.5pt + rgb("#D5DEE7"), radius: 2pt, inset: 0pt,
)[
  #place(dx: 44pt, dy: 106pt, line(start: (0pt, 0pt), end: (290pt, 0pt), stroke: 0.9pt))
  #place(dx: 44pt, dy: 20pt, line(start: (0pt, 0pt), end: (0pt, 86pt), stroke: 0.9pt))
  #place(dx: 8pt, dy: 14pt, text(size: 8.5pt)[$L(theta)$])
  #place(dx: 338pt, dy: 100pt, text(size: 8.5pt)[$theta$])
  #place(dx: 37pt, dy: 107pt, text(size: 8pt)[$0$])
  #place(dx: 170pt, dy: 106pt, line(start: (0pt, 0pt), end: (0pt, -86pt),
    stroke: (paint: rgb("#C0392B"), thickness: 0.7pt, dash: "dashed")))
  #place(dx: 174pt, dy: 109pt, text(size: 8pt, fill: rgb("#C0392B"))[$hat(theta) = x_((n))$])
  #place(dx: 44pt, dy: 106pt, curve(stroke: 1.5pt + rgb("#1F6FB2"),
    curve.move((0pt, 0pt)), curve.line((126pt, 0pt)), curve.line((126pt, -86pt)),
    curve.line((150pt, -50pt)), curve.line((184pt, -23pt)), curve.line((228pt, -10pt)),
    curve.line((286pt, -4pt))))
  #place(dx: 58pt, dy: 52pt, text(size: 7.6pt, fill: rgb("#666666"))[这里 $L = 0$])
  #place(dx: 196pt, dy: 30pt, text(size: 7.6pt, fill: rgb("#666666"))[$L(theta) prop theta^(-n)$，递减])
]
)

= 第 7 章 统计推断：估计、MLE、贝叶斯与置信区间（Statistical Inference）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*统计推断就是"只看得见样本，反推看不见的参数"。经典（频率）派问
  "*如果我把这个实验重复很多次，我的方法长期靠不靠得住*"；贝叶斯派问"*看到这批数据之后，参数应该是多少*"。
  两条路在期末各出一小题：一条考 MLE 与置信区间，一条考后验与 MAP。

  #v(0.25em)
  *本章内容老师尚未讲完*（截至 L8 只讲到条件期望），以下按 Blitzstein & Hwang 第 13 章的标准内容整理，
  *以老师课堂补充为准*；但 2023 期末卷第 1、5、8 题全出自这一章（合计 25 分），*期末很可能仍出 1 题*，不能空着。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt,
  [#tag[必考]], [MSE 分解、MLE 四步（含 Uniform 的边界）、Normal-Normal 后验、Hoeffding 置信区间],
  [#tag[常考]], [Beta-Bernoulli 与 Gamma-Poisson 的共轭后验、后验均值 / MAP / 可信区间],
  [#tag[常考]], [贝叶斯 vs 频率派各 3 条优缺点、共轭先验为什么重要（2023 Q1 原题）],
  [#tag[了解]], [假设检验的 p 值与势、MLE 的渐近正态（只需知道名字，不考推导）],
)

*本章地图。* 先把"估计量"这个词和它的三把尺子（无偏、方差、MSE）立起来（7.2）；*再*学两种造估计量的办法——
矩估计（7.3）与最大似然（7.4），后者是期末计算题的主角；*然后*换一套哲学：把参数看成随机变量，
用先验加数据得到后验（7.5），并顺手拿到后验均值 / 中位数 / MAP / 可信区间 / 后验预测；
*再*回到经典派，用枢轴量与 Hoeffding 造置信区间（7.6），补一段假设检验（7.7）；
*最后*用 2023 的 Q1、Q5、Q8 把三种问法各走一遍（7.8–7.9）。

和前后章的关系：7.2 的期望方差全部来自第 4 章；7.5 的后验 $X|macron(Y)$ 就是第 5 章条件期望的直接应用
（MMSE 那一条甚至是同一句话）；7.6 的区间靠第 3 章的 CLT 与第 6 章的 Hoeffding。*本章没有新工具，只有新问法。*

== 7.1 考什么、怎么考

2023 卷里这一章占 25 分，三块考点互不重叠，题型极其固定：

#table(columns: (auto, auto, auto, 1.5fr, 1.5fr), inset: (x: 5pt, y: 4pt),
  [*题*], [*2023*], [*分值*], [*考什么*], [*必须背下来的东西*],
  [概念], [Q1], [5], [贝叶斯 vs 经典、共轭先验], [各 3 条优缺点；共轭 3 条理由],
  [后验], [Q5], [10], [Normal-Normal 后验、MAP、MMSE], [后验均值与方差两个公式],
  [区间], [Q8], [10], [比例的 $1 - delta$ 置信区间], [Hoeffding 的 $epsilon$、$delta$ 与 $N$ 的影响],
  [备选], [—], [10], [MLE（含 Uniform 边界）], [四步流程；$hat(theta) = X_((n))$],
)

命题人换汤不换药：Q5 只要你会"正态先验 + 正态似然 ⇒ 正态后验"，Q8 只要你会"把 Hoeffding 的右边设成 $delta$ 反解 $epsilon$"。
真正拉开差距的是*概念题的英文表述*和*MLE 的边界情形*——这两处丢分最冤。

*必须背下来的六个公式*（本章其余内容都可以现推，这六个不行）：

+ $op("MSE")(hat(theta)) = op("Var")(hat(theta)) + (op("Bias")(hat(theta)))^2$；
+ 后验 $pi(theta | bold(x)) prop f(bold(x) | theta) pi(theta)$（贝叶斯的一切都从这一行出发）；
+ Beta-Bernoulli：$p | X tilde.op "Beta"(a + X, thin b + n - X)$；
+ Gamma-Poisson：$lambda | bold(X) tilde.op "Gamma"(a + S, thin b + n)$，$S = sum X_i$；
+ Normal-Normal：$tau_n^2 = 1/(1\/tau^2 + n\/sigma^2)$，$mu_n = tau_n^2 (mu\/tau^2 + n macron(y)\/sigma^2)$；
+ Hoeffding：$Pr(|hat(p) - p| >= epsilon) <= 2 e^(-2 n epsilon^2)$。

#tip[如果只剩一小时：把 7.5.2 的三对共轭后验、7.6.3 的 $epsilon = sqrt(ln(2\/delta)\/(2n))$、7.2.2 的 MSE 分解抄三遍。
2023 的 25 分里有 20 分直接落在这三处。]

== 7.2 估计量：无偏、方差、MSE、相合

=== 7.2.1 三个词：统计量、估计量、估计值

#term("统计量", "statistic")是*只由样本决定、不含任何未知参数*的函数 $T = g(X_1, dots, X_n)$。
样本均值 $macron(X)$、样本方差 $S^2$、最大值 $X_((n))$ 都是统计量；$macron(X) - mu$ 不是（含未知的 $mu$）。

#term("估计量", "estimator")是用来估计参数的统计量，记作 $hat(theta)$。它是*随机变量*——换一批样本就换一个数。
把具体数据代进去算出的那个数叫 #term("估计值", "estimate")，是一个普通数字。

三个词的区别就是一句话：*估计量是公式（随机），估计值是算出来的结果（确定），统计量是更广的叫法*。

=== 7.2.2 无偏性：平均而言打不打得准

#term("无偏", "unbiased")：若对*所有*可能的 $theta$ 都有 $E[hat(theta)] = theta$，则称 $hat(theta)$ 是 $theta$ 的无偏估计。
偏差定义为 $op("Bias")(hat(theta)) = E[hat(theta)] - theta$；无偏就是偏差恒为 0。

#fx[$E[hat(theta)] = theta quad <==> quad op("Bias")(hat(theta)) = 0 quad "(对一切 " theta ")"$]

注意"无偏"说的是*多次抽样的平均*等于真值，不是"这一次估得准"。单个估计值可以离真值很远，只要偏高与偏低在平均意义上抵消。

#table(columns: (auto, 1.6fr, 1fr, auto), inset: (x: 5pt, y: 3.5pt),
  [*参数*], [*常用估计量*], [*期望*], [*是否无偏*],
  [$mu$], [$macron(X) = 1/n sum X_i$], [$mu$], [是],
  [$sigma^2$], [$S^2 = 1/(n-1) sum (X_i - macron(X))^2$], [$sigma^2$], [是],
  [$p$（Bernoulli）], [$hat(p) = macron(X)$], [$p$], [是],
  [$theta$（$U(0, theta)$）], [$2 macron(X)$], [$theta$], [是],
  [$theta$（$U(0, theta)$）], [$X_((n)) = max X_i$], [$n/(n+1) theta$], [*否*，偏低],
)

最后一行是本章最重要的"有偏"例子：最大值永远小于 $theta$，所以 $X_((n))$ 系统性偏低，偏差为 $-theta\/(n+1)$。
乘上 $(n+1)\/n$ 就修成无偏：$E[(n+1)\/n X_((n))] = theta$。

=== 7.2.3 方差与 MSE：准与稳的总账

无偏只保证"平均对准"，没管"抖不抖"。把这两件事合成一个数，就是 #term("均方误差", "mean squared error, MSE")：

#fx[$op("MSE")(hat(theta)) = E[(hat(theta) - theta)^2] = op("Var")(hat(theta)) + (op("Bias")(hat(theta)))^2$]

*三行证明（考试可直接写）*：令 $b = E[hat(theta)] - theta$，则 $hat(theta) - theta = (hat(theta) - E[hat(theta)]) + b$，展开平方取期望，
交叉项 $2 b E[hat(theta) - E[hat(theta)]] = 0$，于是 $op("MSE") = op("Var") + b^2$。

#fig("bias_variance", [偏差–方差靶图：十字中心是真值，每个点是一批样本算出的估计值。无偏只保证点云中心落在靶心；MSE 还要求点云别太散], w: 64%)

这张图就是全部直觉：*无偏 + 小方差 = 又准又稳*；有偏但方差极小，总账（MSE）也可能赢。
统计里"拿一点点偏差换一大截方差"的做法叫收缩（shrinkage），岭回归、$hat(p)$ 的 Laplace 修正都是这个思路。

#warn[无偏 ≠ 好。$X_1$（只用一个样本）对 $mu$ 是无偏的，但方差是 $sigma^2$，而 $macron(X)$ 的方差只有 $sigma^2\/n$。
所以"哪个估计量更好"永远看 MSE，不看"是否无偏"这一条。]

=== 7.2.4 相合性：样本越来越多，会不会收敛

#term("相合", "consistent")：若对任意 $epsilon > 0$，有 $lim_(n -> oo) Pr(|hat(theta)_n - theta| >= epsilon) = 0$，
则称 $hat(theta)_n$ 是 $theta$ 的相合估计（即 $hat(theta)_n$ 依概率收敛到 $theta$）。

考场不需要证相合，只需要记住一条*充分条件*：

#fx[$op("Bias")(hat(theta)_n) -> 0 quad "且" quad op("Var")(hat(theta)_n) -> 0 quad ==> quad hat(theta)_n "相合"$]

因为此时 $op("MSE") -> 0$，再由 Markov 不等式 $Pr(|hat(theta) - theta| >= epsilon) <= op("MSE")\/epsilon^2 -> 0$。
$macron(X)$、$S^2$、$hat(p)$、$2 macron(X)$ 都相合；$X_1$ 无偏但不相合（方差恒为 $sigma^2$，不随 $n$ 变小）；
$X_((n))$ 有偏但相合（偏差与方差都趋于 0）。

=== 7.2.5 为什么样本方差要除以 $n - 1$

这是"无偏"最经典的一道推导题，三步就能写完：

+ 关键恒等式：$sum_(i=1)^n (X_i - macron(X))^2 = sum_(i=1)^n (X_i - mu)^2 - n(macron(X) - mu)^2$（把 $X_i - macron(X) = (X_i - mu) - (macron(X) - mu)$ 展开，交叉项求和为 0）。
+ 取期望：$E[sum (X_i - mu)^2] = n sigma^2$，而 $E[n(macron(X) - mu)^2] = n dot op("Var")(macron(X)) = n dot sigma^2\/n = sigma^2$。
+ 相减得 $E[sum (X_i - macron(X))^2] = (n - 1) sigma^2$，所以 $E[S^2] = sigma^2$。

顺带得到分母为 $n$ 的那个版本 $S_u^2 = 1/n sum (X_i - macron(X))^2$ 的偏差：$E[S_u^2] = (n-1)\/n sigma^2$，偏差为 $-sigma^2\/n$。
$n$ 大时两者几乎一样，但小样本（$n <= 10$）用 $n$ 会系统性低估方差，这就是 $n-1$ 存在的全部理由。

=== 7.2.6 相对效率：两个无偏估计量怎么比

两个都无偏时，用*相对效率*（relative efficiency）排序。若 $"eff" = op("Var")(hat(theta)_2) \/ op("Var")(hat(theta)_1) > 1$，
说明第一个估计量方差更小、更省数据；换个说法，第一个估计量只要 $1\/"eff"$ 倍的样本就能达到第二个的精度。

最经典的对比是正态均值：$macron(X)$ 与样本中位数 $M$。

#fx[$ op("Var")(macron(X)) = frac(sigma^2, n), quad op("Var")(M) approx frac(pi, 2) dot frac(sigma^2, n) quad ==> quad frac(op("Var")(macron(X)), op("Var")(M)) approx frac(2, pi) approx 0.637 $]

也就是说*中位数只用到 $macron(X)$ 约 64% 的信息*，要 $1.57 n$ 个样本才打平（$2\/pi$ 是大样本近似）。但中位数对离群值稳健：
数据里混进一个离谱的记录，$macron(X)$ 会被拖走，中位数几乎不动。*没有免费的午餐，只有场景的取舍*。

无偏估计量里方差最小的那个叫 UMVUE（一致最小方差无偏估计）。$macron(X)$ 是 $mu$ 的 UMVUE，$S^2$ 是 $sigma^2$ 的 UMVUE（记结论即可）。
MLE 不保证无偏，但大样本下达到 Cramér–Rao 下界，所以*渐近意义下没有估计量能稳定赢过它*——这是"MLE 是默认选择"的真正理由。

#ex("例 7.1：Uniform(0, θ) 的两个估计量，谁更好？")[
  设 $X_1, dots, X_n$ iid $tilde.op U(0, theta)$，$theta > 0$ 未知。比较 $hat(theta)_1 = 2 macron(X)$ 与 $hat(theta)_2 = X_((n))$ 的无偏性与 MSE。
  #cn[读题：$E[X] = theta/2$ 给出 $2 macron(X)$；最大值的分布要靠次序统计量。先把两个估计量的期望、方差各算出来，再套 MSE 分解。]
  #eng[
    For $X tilde.op U(0, theta)$ we have $E[X] = theta/2$ and $op("Var")(X) = theta^2/12$, hence $E[hat(theta)_1] = 2 E[macron(X)] = theta$ and $op("Var")(hat(theta)_1) = 4 op("Var")(macron(X)) = 4 dot theta^2/(12 n) = theta^2/(3n)$. So $hat(theta)_1$ is unbiased and $op("MSE")(hat(theta)_1) = theta^2/(3n)$.

    For the maximum, $F_(X_((n)))(t) = (t/theta)^n$ on $[0, theta]$, so $E[X_((n))] = n theta/(n+1)$ and $E[X_((n))^2] = n theta^2/(n+2)$. Therefore
    $op("Var")(X_((n))) = n theta^2/(n+2) - n^2 theta^2/(n+1)^2 = n theta^2/((n+1)^2 (n+2))$, $op("Bias")(X_((n))) = -theta/(n+1)$, and
    $op("MSE")(X_((n))) = n theta^2/((n+1)^2 (n+2)) + theta^2/(n+1)^2 = (2 theta^2)/((n+1)(n+2))$.

    Comparing, $op("MSE")(X_((n))) < op("MSE")(hat(theta)_1)$ iff $6n < (n+1)(n+2)$, i.e. $n^2 - 3n + 2 > 0$, i.e. $n >= 3$. Thus for $n >= 3$ the biased maximum has the smaller MSE; for $n = 1, 2$ the unbiased estimator is better.
  ]
  #cn[要点：$n = 1$ 时 $2X_1$ 与 $X_((1))$ 是同一个估计量，MSE 都是 $theta^2\/3$，与 $n >= 3$ 的结论不矛盾。
  另外把 $X_((n))$ 修正成无偏的 $(n+1)\/n X_((n))$ 之后，方差变成 $theta^2\/(n(n+2))$，*比有偏的 MLE 还小*——所以"有偏"既不必要也不充分，只看 MSE。]
]

== 7.3 矩估计（Method of Moments）

=== 7.3.1 思路与四步

#term("矩估计", "method of moments, MOM")的想法很朴素：*样本矩收敛到总体矩，那就让它们相等，反解参数*。

+ 写出前 $k$ 个总体矩 $E[X], E[X^2], dots$（含未知参数），需要几个参数就写到几阶；
+ 写出对应的样本矩 $m_1 = macron(X)$、$m_2 = 1/n sum X_i^2$、$dots$；
+ 令 $E[X^j] = m_j$（$j = 1, dots, k$），得到 $k$ 个方程；
+ 解方程组，把解记作 $hat(theta)_("MOM")$。

一阶矩不够时（比如 Normal 有两个参数、Gamma 有两个参数）就加二阶矩。*用二阶中心矩还是二阶原点矩都可以*，解出来等价，但算起来中心矩更省事。

#table(columns: (auto, 1.3fr, 1.5fr, 1.3fr), inset: (x: 5pt, y: 3.5pt),
  [*分布*], [*总体矩*], [*方程*], [*MOM 估计*],
  [$"Bernoulli"(p)$], [$E[X] = p$], [$p = macron(X)$], [$hat(p) = macron(X)$],
  [$N(mu, sigma^2)$], [$E[X] = mu$, $op("Var")(X) = sigma^2$], [$mu = macron(X)$, $sigma^2 = m_2$], [$hat(mu) = macron(X)$, $hat(sigma)^2 = 1/n sum (X_i - macron(X))^2$],
  [$U(0, theta)$], [$E[X] = theta/2$], [$theta/2 = macron(X)$], [$hat(theta) = 2 macron(X)$],
  [$"Gamma"(alpha, lambda)$（rate）], [$E[X] = alpha/lambda$, $op("Var")(X) = alpha/lambda^2$], [$alpha/lambda = macron(X)$, $alpha/lambda^2 = m_2$], [$hat(lambda) = macron(X)/m_2$, $hat(alpha) = macron(X)^2/m_2$],
)

其中 $m_2 = 1/n sum (X_i - macron(X))^2$。Gamma 那一行值得自己推一遍：两式相除消掉 $alpha$，得 $1/lambda = m_2\/macron(X)$。

#warn[矩估计有两个天生缺陷，考概念题时常拿来对比 MLE：① 可能给出*非法值*——$U(0, theta)$ 的 $2 macron(X)$ 完全可能小于观察到的最大值 $X_((n))$，而 $theta$ 必须 $>= X_((n))$；
② 可能*不唯一*（用一阶矩还是二阶矩、用中心矩还是原点矩，解可能不同），且通常不如 MLE 有效（方差更大）。]

#ex("例 7.2：Gamma 分布的矩估计")[
  设 $X_1, dots, X_n$ iid $tilde.op "Gamma"(alpha, lambda)$，密度 $f(x) = lambda^alpha x^(alpha-1) e^(-lambda x)\/Gamma(alpha)$，$x > 0$，$alpha, lambda > 0$ 均未知。求 $alpha, lambda$ 的矩估计。
  #cn[读题：两个参数 → 两个方程。Gamma 的均值和方差都是 $\/lambda$ 的整齐形式，用"均值 + 方差"最省力（等价于用 $E[X]$ 与 $E[X^2]$）。]
  #eng[
    Since $E[X] = alpha/lambda$ and $op("Var")(X) = alpha/lambda^2$, the method of moments sets
    $alpha/lambda = macron(X)$, $alpha/lambda^2 = m_2 = 1/n sum_(i=1)^n (X_i - macron(X))^2$.
    Dividing the first equation by the second gives $lambda = macron(X)/m_2$, and substituting back gives $alpha = macron(X)^2/m_2$.
    Hence $hat(lambda) = macron(X)/m_2$ and $hat(alpha) = macron(X)^2/m_2$. Both are consistent by the weak law of large numbers, since $macron(X) -> alpha/lambda$ and $m_2 -> alpha/lambda^2$.
  ]
  #cn[验算：若数据近似指数分布（$alpha = 1$），则 $hat(alpha) = macron(X)^2\/m_2 approx 1$，符合直觉。
  另一个常见写法是解出 $hat(alpha) = macron(X)^2\/(m_2' - macron(X)^2)$，其中 $m_2' = 1/n sum X_i^2$——两式恒等，别被不同答案吓到。]
]

=== 7.3.2 矩估计的坑：一个数值例子

设 $X_1, dots, X_4$ iid $tilde.op U(0, theta)$，观测到 $0.4, 0.9, 0.3, 0.7$。矩估计立刻给出

#fx[$hat(theta)_("MOM") = 2 macron(x) = 2 dot frac(0.4 + 0.9 + 0.3 + 0.7, 4) = 1.15$]

这次是合法的（$1.15 > x_((4)) = 0.9$）。把最后一个观测从 $0.7$ 改成 $0.1$，其余不变：

#fx[$2 macron(x) = 2 dot frac(1.7, 4) = 0.85 < 0.9 = x_((4))$]

区间 $(0, 0.85]$ 根本装不下已经观察到的 $0.9$，*矩估计给出了一个物理上不可能的答案*。MLE 因为把支撑约束写进了似然，
永远落在参数空间的"合法侧"：$hat(theta)_("MLE") = 0.9$。这个对比就是"矩估计好用但不可靠"的全部含义。

#table(columns: (auto, 1.5fr, 1.5fr), inset: (x: 5pt, y: 3.5pt),
  [*对比项*], [*矩估计*], [*MLE*],
  [怎么算], [令总体矩 = 样本矩，解代数方程], [写似然、求导或判单调，边界情形单独处理],
  [会不会越界], [可能落在参数空间之外（如上）], [不会，最大化是在支撑上做的],
  [唯不唯一], [可能不唯一（用几阶矩可自选）], [似然单峰时唯一],
  [大样本], [相合，但通常方差更大], [相合且渐近有效],
  [什么时候用], [只要一阶 / 二阶矩好算], [只要写得似然就能用，是默认选择],
)

== 7.4 最大似然估计（MLE）

=== 7.4.1 定义与四步流程

#term("似然函数", "likelihood function")：把观察到的数据 $bold(x) = (x_1, dots, x_n)$ 固定，把联合密度看成参数 $theta$ 的函数

#fx[$L(theta) = f(bold(x) | theta) = product_(i=1)^n f(x_i | theta) quad "(离散时把 " f " 换成 " p ")"$]

#term("最大似然估计", "maximum likelihood estimate, MLE")就是让 $L(theta)$ 最大的那个 $theta$：$hat(theta)_("MLE") = arg max_theta L(theta)$。

*为什么是"最像"*：$L(theta)$ 是"参数取 $theta$ 时，刚好看到这批数据的概率（密度）"。数据已经发生了，那就选一个"让这件事最可能发生"的参数。

四步流程（考场上一步都不要跳）：

+ *写似然*：$L(theta) = product f(x_i | theta)$，*并写清支撑*（$x$ 的取值范围可能依赖 $theta$，这是边界情形的关键）；
+ *取对数*：$ell(theta) = ln L(theta) = sum ln f(x_i | theta)$（乘积变求和，单调变换不改变最大点）；
+ *求导置零*：$ell'(theta) = 0$，解出驻点；
+ *确认最大*：二阶导 $ell'' < 0$，或说明 $ell$ 单调，或比较边界。最后把数据代回，写成 $hat(theta) = dots$。

#warn[第 1 步的"支撑"和第 4 步的"确认"是 MLE 题的两大扣分点。$U(0, theta)$ 的似然在 $theta < X_((n))$ 时恒为 0，
根本不能求导；只写 $ell' = 0$ 会得到荒谬答案。*先看支撑是否含 $theta$，再决定要不要用导数。*]

=== 7.4.2 例：Bernoulli / Binomial 的 MLE

设 $X_1, dots, X_n$ iid $"Bernoulli"(p)$，观测到 $X = sum X_i = k$ 次成功。则

#fx[$L(p) = p^k (1-p)^(n-k), quad ell(p) = k ln p + (n-k) ln(1-p), quad ell'(p) = k/p - (n-k)/(1-p) = 0$]

解得 $hat(p) = k/n = macron(X)$，且 $ell''(p) = -k/p^2 - (n-k)/(1-p)^2 < 0$，故为最大值。
和矩估计答案一样，但 MLE 的推导适用于任何"成功概率是 $p$ 的某个函数"的变形（比如 $p = theta^2$ 时，由不变性得 $hat(theta) = sqrt(macron(X))$）。

=== 7.4.3 例：Normal 的 MLE（两个参数）

#ex("例 7.3：N(μ, σ²) 的 MLE")[
  设 $X_1, dots, X_n$ iid $tilde.op N(mu, sigma^2)$，$mu in RR$、$sigma^2 > 0$ 均未知。求 $hat(mu)$ 与 $hat(sigma)^2$。
  #cn[读题：两个参数要两个偏导。先对 $mu$ 求偏导（干净），再对 $sigma^2$ 求偏导（把 $sigma^2$ 整体当一个变量，别对 $sigma$ 求）。]
  #eng[
    The log-likelihood is
    $ell(mu, sigma^2) = -n/2 ln(2 pi) - n/2 ln(sigma^2) - 1/(2 sigma^2) sum_(i=1)^n (x_i - mu)^2$.
    Taking the partial derivative with respect to $mu$ and setting it to zero,
    $(partial ell)/(partial mu) = 1/(sigma^2) sum_(i=1)^n (x_i - mu) = 0$, which gives $hat(mu) = macron(x)$.
    Taking the partial derivative with respect to $sigma^2$,
    $(partial ell)/(partial sigma^2) = -n/(2 sigma^2) + 1/(2 sigma^4) sum_(i=1)^n (x_i - mu)^2 = 0$, which gives $hat(sigma)^2 = 1/n sum_(i=1)^n (x_i - hat(mu))^2$.
    The Hessian is negative definite at this point, so it is the maximizer.
  ]
  #cn[注意 $hat(sigma)^2$ 的分母是 $n$，所以它*有偏*（$E[hat(sigma)^2] = (n-1)\/n sigma^2$）；无偏的是 $S^2$（分母 $n-1$）。
  这是" MLE 不一定无偏"的标准例子，也是 7.2.5 的直接应用。]
]

=== 7.4.4 例：Uniform(0, θ) 的 MLE——不能求导的边界情形

这是本章*最容易被考、也最容易错*的一道。设 $X_1, dots, X_n$ iid $tilde.op U(0, theta)$，密度 $f(x) = 1/theta$（$0 <= x <= theta$）。似然为

#fx[$L(theta) = product_(i=1)^n 1/theta dot bold(1){0 <= x_i <= theta} = cases(theta^(-n) quad & theta >= x_((n)), 0 & theta < x_((n)))$]

其中 $x_((n)) = max_i x_i$。*关键*：只要有一个 $x_i > theta$，这批数据在 $theta$ 下就是"不可能事件"，似然为 0。

#likplot()

#align(center)[#text(size: 8.6pt, fill: gray)[图 7-1　$U(0, theta)$ 的似然函数：$theta < x_((n))$ 时恒为 0，越过 $x_((n))$ 后按 $theta^(-n)$ 单调下降，所以最大值在左端点 $x_((n))$ 取到]]

看图就明白为什么不能求导：$L$ 在 $x_((n))$ 处有一个*跳跃*，右半边 $theta^(-n)$ 是严格递减的，$ell'(theta) = -n/theta < 0$ 永远不为 0。
所以最大值只能在"边界"取到：

#fx[$hat(theta)_("MLE") = X_((n)) = max(X_1, dots, X_n)$]

*三句话总结这个例子*：① 支撑依赖参数时，先写指示函数、再分段；② 单调的似然没有驻点，最大点在端点；③ 直观上"$theta$ 必须至少等于最大的观察值，而似然又希望 $theta$ 越小越好"，两头一夹就是 $X_((n))$。

顺带把它的性质记全：$E[X_((n))] = n theta\/(n+1)$（有偏、偏低），$op("Var")(X_((n))) = n theta^2\/((n+1)^2 (n+2))$，相合，且 MSE 比 $2 macron(X)$ 小（$n >= 3$，见例 7.1）。

=== 7.4.5 不变性（invariance）

#term("不变性", "invariance property")：若 $hat(theta)$ 是 $theta$ 的 MLE，$g$ 是任意函数（不必一一对应），则 $g(hat(theta))$ 是 $g(theta)$ 的 MLE。

这条性质让 MLE 比矩估计好用得多：求出 $hat(sigma)^2$ 后，$hat(sigma) = sqrt(hat(sigma)^2)$ 直接就是 $sigma$ 的 MLE；
求出 $hat(lambda)$ 后，$1\/hat(lambda)$ 就是"平均间隔"的 MLE。*不需要重新做一遍最大化*。

#warn[MAP *没有*不变性。$theta$ 的 MAP 是后验密度的最大点，但把 $theta$ 换成 $theta^3$ 之后，密度的形状被拉伸，
最大点的位置会变（还要乘雅可比）。所以"$g(hat(theta)_("MAP"))$ 是 $g(theta)$ 的 MAP"这句话是*错的*，而 MLE 的对应说法是对的。
这是概念题的高频陷阱。]

=== 7.4.6 MLE 的性质与"该不该用"

#table(columns: (auto, 1fr), inset: (x: 5pt, y: 3.5pt),
  [*性质*], [*一句话*],
  [相合], [$n -> oo$ 时 $hat(theta)_("MLE") -> theta$（依概率），只要模型正则],
  [渐近正态], [$sqrt(n)(hat(theta) - theta) -> N(0, 1/I(theta))$，$I$ 是 Fisher 信息],
  [渐近有效], [大样本下方差达到 Cramér–Rao 下界，没有更好的相合估计],
  [不变性], [$g(hat(theta))$ 自动是 $g(theta)$ 的 MLE],
  [不一定无偏], [$hat(sigma)^2$、$X_((n))$ 都是有偏的，但可以修正],
)

*期末只需要知道"名字 + 一句结论"*：MLE 相合、渐近正态、渐近有效；小样本可能有偏；边界情形要单独处理。
不会考 Fisher 信息的推导，但可能让你写一句"the MLE is consistent and asymptotically normal"。

=== 7.4.7 常见分布的 MLE 总表（考前扫一眼）

#table(columns: (auto, auto, 1.25fr, 1.15fr), inset: (x: 5pt, y: 3.5pt),
  [*模型*], [*参数*], [*MLE*], [*备注*],
  [$"Bernoulli"(p)$], [$p$], [$hat(p) = macron(X) = k/n$], [就是样本比例],
  [$"Binomial"(m, p)$], [$p$（$m$ 已知）], [$hat(p) = k/m$], [$m$ 未知时两个参数一起估],
  [$"Poisson"(lambda)$], [$lambda$], [$hat(lambda) = macron(X)$], [平均计数],
  [$N(mu, sigma^2)$], [$mu, thin sigma^2$], [$hat(mu) = macron(X)$, $hat(sigma)^2 = 1/n sum (X_i - macron(X))^2$], [分母是 $n$，不是 $n-1$],
  [$U(0, theta)$], [$theta$], [$hat(theta) = X_((n))$], [边界，不能求导],
  [$"Expo"(lambda)$（rate）], [$lambda$], [$hat(lambda) = 1\/macron(X)$], [用不变性取倒数],
  [$"Gamma"(alpha, lambda)$], [$alpha, lambda$], [无闭式，$alpha$ 要解 digamma 方程], [期末只考它的矩估计],
)

这张表覆盖了期末能出的 90%：*求导型*（Bernoulli、Poisson、Normal、Exponential）、*边界型*（Uniform、移位指数）、
*多参数型*（Normal 的 $mu$ 与 $sigma^2$ 要分开最大化）。多参数时先对每个参数求偏导、联立，一般就能解出。

#ex("随堂练 1：Poisson 的 MLE 与无偏性检查")[
  某路口 1 分钟内通过的车辆数 $X_i$（$i = 1, dots, 60$）iid $tilde.op "Poisson"(lambda)$，观测到总计数 $S = sum X_i = 180$。
  求 $lambda$ 的 MLE，并说明它是否无偏。
  #cn[读题：Poisson 的似然里 $X_i!$ 与 $lambda$ 无关，乘起来只剩 $lambda^S e^(-n lambda)$，取对数就是一道送分题。]
  #eng[
    The likelihood is $L(lambda) = product_(i=1)^n e^(-lambda) lambda^(X_i)/(X_i!) prop e^(-n lambda) lambda^S$, hence
    $ell(lambda) = S ln lambda - n lambda + "const"$ and $ell'(lambda) = S/lambda - n$. Setting $ell'(lambda) = 0$ gives
    $hat(lambda)_("MLE") = S/n = 180/60 = 3$ (vehicles per minute). Since $ell''(lambda) = -S/lambda^2 < 0$, this is a maximum.

    Because $E[S/n] = (n lambda)/n = lambda$, the estimator is unbiased, with $op("Var")(hat(lambda)) = lambda/n = 3/60 = 0.05$.
  ]
  #cn[Poisson 的 MLE 恰好无偏是"运气好"：指数族 + 一阶矩就是参数本身。一般 MLE 不必无偏，
  $hat(sigma)^2$（除以 $n$）与 $X_((n))$ 都有偏。答题时别顺手写"the MLE is unbiased"，除非你真的验算过。]
]

=== 7.4.8 为什么大样本下 MLE 就是最好的（只要一句话）

#term("Fisher 信息", "Fisher information") $I(theta) = -E[ell''(theta)]$ 衡量"对数似然在峰值附近有多尖"：越尖，数据对 $theta$ 越敏感，估得越准。

#fx[$op("Cramér–Rao 下界：") quad op("Var")(hat(theta)) >= frac(1, n I(theta)) quad "(任何无偏估计量)"$]

MLE 在 $n -> oo$ 时*恰好达到这个下界*，且 $sqrt(n)(hat(theta) - theta) -> N(0, thin 1\/I(theta))$。这就是"渐近有效"的全部含义。

#table(columns: (auto, auto, auto), inset: (x: 5pt, y: 3.5pt),
  [*模型*], [*$I(theta)$*], [*渐近方差 $1\/(n I)$*],
  [$"Bernoulli"(p)$], [$1\/(p(1-p))$], [$p(1-p)\/n$],
  [$"Poisson"(lambda)$], [$1\/lambda$], [$lambda\/n$],
  [$N(mu, sigma^2)$，$mu$ 未知], [$1\/sigma^2$], [$sigma^2\/n$],
)

*不用背 $I$ 的推导*，但要能说出这句："the MLE is consistent, asymptotically normal and asymptotically efficient, attaining the Cramér–Rao bound"。
期末最多考这句话本身，或者让你用 Delta 方法把 $g(hat(theta))$ 的方差写出来（$op("Var")(g(hat(theta))) approx (g'(theta))^2 op("Var")(hat(theta))$）。

== 7.5 贝叶斯推断：先验、后验、共轭

=== 7.5.1 三件套与贝叶斯公式

贝叶斯派把未知参数 $theta$ 看成*随机变量*，于是有三样东西：

- #term("先验分布", "prior distribution") $pi(theta)$：看数据*之前*你认为 $theta$ 在哪；
- #term("似然", "likelihood") $f(bold(x) | theta)$：参数取 $theta$ 时，这批数据出现的可能性；
- #term("后验分布", "posterior distribution") $pi(theta | bold(x))$：看数据*之后*的更新版信念。

三者由贝叶斯公式连起来（分母 $m(bold(x)) = integral f(bold(x) | theta) pi(theta) dif theta$ 只是归一化常数，通常不用算）：

#fx[$pi(theta | bold(x)) = frac(f(bold(x) | theta) pi(theta), integral f(bold(x) | t) pi(t) dif t) quad prop quad f(bold(x) | theta) pi(theta)$]

*考场口诀：后验 ∝ 似然 × 先验。* 把两个关于 $theta$ 的因子相乘，凑成某个已知分布的核心（kernel），归一化常数自动对上。

先验怎么选：无信息时用均匀先验或 Jeffreys 先验；有历史数据时用共轭先验（下一节）；想让结果偏向 0 时用"稀疏"先验。
*考试只考共轭先验*，因为只有它能手算。

=== 7.5.2 三对共轭：后验参数要背准

#term("共轭先验", "conjugate prior")：若先验与后验属于同一个分布族，就称该先验是似然的共轭先验。
共轭的好处是*后验有闭式解*，只要更新参数，不用做积分。

*（1）Beta–Bernoulli。* 先验 $p tilde.op "Beta"(a, b)$，即 $pi(p) prop p^(a-1)(1-p)^(b-1)$；数据是 $n$ 次试验中 $X$ 次成功，似然 $prop p^X (1-p)^(n-X)$。相乘：

#fx[$pi(p | X) prop p^(a+X-1) (1-p)^(b+n-X-1) quad ==> quad p | X tilde.op "Beta"(a + X, thin b + n - X)$]

后验均值 $E[p | X] = (a+X)\/(a+b+n)$；后验众数（MAP）为 $((a+X-1))/((a+b+n-2))$（当 $a+X > 1$、$b+n-X > 1$）。
*读法*：先把 $a, b$ 看成"先验里的假想成功 / 失败次数"，后验就是把真实数据加上去。$"Beta"(1,1)$ 是均匀先验，此时 MAP $= X\/n$，与 MLE 一致。

*（2）Gamma–Poisson。* 先验 $lambda tilde.op "Gamma"(a, b)$（*rate* 参数化，$E[lambda] = a/b$），密度 $prop lambda^(a-1) e^(-b lambda)$；
数据 $X_i$ iid $tilde.op "Poisson"(lambda)$，$S = sum X_i$，似然 $prop lambda^S e^(-n lambda)$。相乘：

#fx[$pi(lambda | bold(X)) prop lambda^(a+S-1) e^(-(b+n) lambda) quad ==> quad lambda | bold(X) tilde.op "Gamma"(a + S, thin b + n)$]

后验均值 $(a+S)\/(b+n)$，MAP $(a+S-1)\/(b+n)$。*读法*：$a$ 是"假想的总计数"、$b$ 是"假想的观测次数"，后验把真实的 $S$ 与 $n$ 加上去。
注意区分：若教材用 scale 参数 $theta$（$E = a theta$），后验写成 $"Gamma"(a+S, theta\/(1+n theta))$ 之类，*先确认参数化再代公式*。

*（3）Normal–Normal。* 先验 $X tilde.op N(mu, tau^2)$；数据 $Y_i | X = x tilde.op N(x, sigma^2)$ iid，等价于 $macron(Y) | x tilde.op N(x, sigma^2\/n)$。相乘并在指数上配方：

#fx[$X | macron(Y) = macron(y) quad tilde.op quad N(mu_n, tau_n^2), quad tau_n^2 = frac(1, 1/tau^2 + n/sigma^2), quad mu_n = tau_n^2 (mu/tau^2 + n macron(y)/sigma^2)$]

把 $mu_n$ 写成加权平均更直观：$mu_n = (1-w) mu + w macron(y)$，权重 $w = (n\/sigma^2)\/(1\/tau^2 + n\/sigma^2)$。
*读法*：精度（方差的倒数）相加——先验精度 $1\/tau^2$ 加数据精度 $n\/sigma^2$；谁精度高，后验就更听谁的。

#table(columns: (auto, 1.2fr, 1.2fr, 1.2fr, 1fr), inset: (x: 4.5pt, y: 3.5pt),
  [*先验*], [*数据 / 似然*], [*后验*], [*后验均值*], [*MAP*],
  [$"Beta"(a,b)$], [$X$ 次成功 / $n$], [$"Beta"(a+X, b+n-X)$], [$(a+X)/(a+b+n)$], [$(a+X-1)/(a+b+n-2)$],
  [$"Gamma"(a,b)$], [$S = sum X_i$ / $n$], [$"Gamma"(a+S, b+n)$], [$(a+S)/(b+n)$], [$(a+S-1)/(b+n)$],
  [$N(mu, tau^2)$], [$macron(y) tilde.op N(x, sigma^2\/n)$], [$N(mu_n, tau_n^2)$], [$mu_n$], [$mu_n$],
)

#tip[三对共轭的记忆法：*先验的参数 = "假想数据"，后验的参数 = 假想 + 真实*。
Beta 的两个参数是假想的成功 / 失败数；Gamma 的两个参数是假想的总计数 / 观测次数；Normal 是把精度相加。
考试时先把这句话写出来，再代公式，几乎不会错。]

=== 7.5.3 点估计：后验均值、中位数、MAP

有了后验，报一个数的方法有三种，各自对应一种损失函数：

#table(columns: (auto, 1.2fr, 1.5fr), inset: (x: 5pt, y: 3.5pt),
  [*报法*], [*定义*], [*它最小化什么*],
  [后验均值], [$E[theta | bold(x)]$], [后验均方误差（MMSE）——平方损失],
  [后验中位数], [$pi(theta | bold(x))$ 的 $0.5$ 分位数], [后验绝对误差——对离群值更稳],
  [后验众数 MAP], [$arg max_theta pi(theta | bold(x))$], [0-1 损失——"猜中最可能的值"],
)

三条结论要记牢：① *后验均值就是 MMSE*（第 5 章的原话："条件期望是最优预测"）；② 后验对称（如正态）时三者重合；
③ *MAP 依赖参数化*、不满足不变性，后验均值则在换参数时要乘雅可比、也不能直接变换——但 MAP 的"不变性缺失"最常被考。

#warn[别把 MAP 和 MLE 混为一谈。均匀先验下 MAP = MLE，这是特例；有信息先验时 MAP 会被先验"拉走"。
$n$ 很大时先验被数据淹没，MAP $approx$ MLE，这也解释了"大样本下贝叶斯与频率派结论一致"。]

=== 7.5.4 可信区间（credible interval）

#term("可信区间", "credible interval")：满足 $Pr(L <= theta <= U | bold(x)) = 1 - alpha$ 的区间。
它直接说"*给定数据，参数落在这个区间里的概率是 $1-alpha$*"——这正是置信区间不敢说的话。

两种造法：*等尾区间*取后验的 $alpha\/2$ 与 $1 - alpha\/2$ 分位数；*HPD（最短）区间*取后验密度最高的一段，
后验单峰对称时两者相同。正态后验直接写 $mu_n plus.minus z_(alpha\/2) tau_n$；Beta 后验查 Beta 分位数（考场上可能让你只写分位数记号）。

=== 7.5.5 后验预测（posterior predictive）

#term("后验预测分布", "posterior predictive distribution")：已经看了数据，问"下一个观测 $X_(n+1)$ 会是什么"。
把参数的不确定性积分掉：

#fx[$p(x_(n+1) | bold(x)) = integral f(x_(n+1) | theta) pi(theta | bold(x)) dif theta$]

两个常用结果（直接背）：Beta–Bernoulli 下 $Pr(X_(n+1) = 1 | bold(x)) = E[p | bold(x)] = (a+X)\/(a+b+n)$——*就是后验均值*；
Gamma–Poisson 下预测分布是负二项：$Pr(X_(n+1) = k | bold(x)) = binom(k + a' - 1, k) (b'/(b'+1))^(a') (1/(b'+1))^k$，其中 $a' = a+S$、$b' = b+n$。

#ex("例 7.4：Beta–Bernoulli 全套（后验、MAP、可信区间、预测）")[
  一枚硬币正面概率 $p$ 未知。先验取 $p tilde.op "Beta"(2, 2)$（认为硬币大致公平）。掷 $n = 10$ 次，出现 $X = 7$ 次正面。
  求后验分布、后验均值、MAP、95% 可信区间，以及下一次抛出正面的概率。
  #cn[读题：共轭三件套直接套表。注意 MAP 的分子分母都减 2（Beta 的指数各减 1），且要检查 $a+X > 1$、$b+n-X > 1$ 是否成立。]
  #eng[
    With prior $p tilde.op "Beta"(2,2)$ and likelihood $p^7 (1-p)^3$, the posterior is
    $p | X=7 tilde.op "Beta"(2+7, thin 2+3) = "Beta"(9, 5)$, whose density is proportional to $p^8 (1-p)^4$.
    The posterior mean is $9/(9+5) = 9/14 approx 0.643$, and the MAP is $(9-1)/(14-2) = 8/12 = 2/3 approx 0.667$ (both exponents exceed 1, so the mode is interior).
    The equal-tailed 95% credible interval is $[q_(0.025), q_(0.975)]$ of $"Beta"(9,5)$, which is approximately $[0.386, 0.861]$.
    Finally, the posterior predictive probability of heads is $E[p | X=7] = 9/14 approx 0.643$.
  ]
  #cn[三个数放一起看：MLE $= 0.7$、后验均值 $0.643$、MAP $0.667$。先验把估计往 $0.5$ 拉了一点，数据越多拉得越轻。
  可信区间 $[0.386, 0.861]$ 可以直接说"$p$ 有 95% 的概率落在这里"，这是贝叶斯的语言优势。]
]

=== 7.5.6 先验怎么选、会不会"带节奏"

概念题按这三句答就够：

- *无信息先验*：$pi(theta) prop 1$（或尺度不变的 $1\/theta$），表达"我事先什么都不知道"，此时后验形状 ≈ 似然；
- *共轭先验*：挑与似然同族的分布，好处是后验闭式、可递推，坏处是"算得动"不等于"选得对"；
- *有信息先验*：来自历史数据或专家判断，参数设成"假想数据量"，量越小越容易被真实数据推翻。

*敏感性分析*（sensitivity analysis）：同一批数据换几个先验，看结论稳不稳。$n$ 大时后验被似然主导，先验几乎不影响；
$n$ 小或先验很尖（$tau^2$ 小）时结论会跟着先验走——这正是学者批评贝叶斯"主观"的地方，也是 Q1 答案里最该出现的一句。

#ex("随堂练 2：Gamma–Poisson 全流程（后验、MAP、区间、预测）")[
  某放射源的计数服从 $"Poisson"(lambda)$。先验取 $lambda tilde.op "Gamma"(3, 1)$（rate 参数化，均值 $3$）。
  观测 $n = 10$ 分钟，总计数 $S = 45$。求后验、后验均值、MAP、近似 95% 可信区间，以及下一分钟计数的期望。
  #cn[读题：Gamma 的 rate 参数化下，后验是 $"Gamma"(a + S, b + n)$。$a$ 是"假想总计数"、$b$ 是"假想观测分钟数"，
  所以后验是 $"Gamma"(48, 11)$。MAP 要把两个指数各减 1，均值不用。]
  #eng[
    The likelihood is $lambda^S e^(-n lambda)$, so the posterior is $lambda | bold(x) tilde.op "Gamma"(3 + 45, thin 1 + 10) = "Gamma"(48, 11)$, i.e.
    $pi(lambda | bold(x)) prop lambda^(47) e^(-11 lambda)$.

    Posterior mean $= 48/11 approx 4.36$; MAP $= (48 - 1)/11 = 47/11 approx 4.27$; the MLE is $45/10 = 4.5$.
    Since $op("Var")(lambda | bold(x)) = 48/11^2 = 0.397$, the posterior standard deviation is $0.63$, and the equal-tailed 95% credible interval is approximately
    $4.36 plus.minus 1.96 dot 0.63 approx [3.13, 5.60]$.

    The posterior predictive mean of the next count is $E[lambda | bold(x)] = 48/11 approx 4.36$ (law of total expectation).
  ]
  #cn[三个数排一排：MLE $4.5$ > 后验均值 $4.36$ > MAP $4.27$。先验均值只有 $3$，所以把估计往下拉了一点，拉得不多因为数据量 $S = 45$ 已经很大。
  这正好演示"数据多时先验被淹没"。]
]

=== 7.5.8 序贯更新：先验可以一批一批地喂

贝叶斯更新是*可结合的*：把第一批数据的后验当作第二批数据的先验，结果与一次性用全部数据完全相同。
例：$"Beta"(1,1)$ 先验，先掷 $5$ 次得 $3$ 正 → 后验 $"Beta"(4, 3)$；再掷 $5$ 次得 $2$ 正 → 后验 $"Beta"(6, 6)$。
一次性用 $10$ 次里的 $5$ 正：$"Beta"(1 + 5, thin 1 + 5) = "Beta"(6, 6)$，一模一样。

这条叫"贝叶斯更新的结合律"，也是共轭先验在在线学习里好用的原因：*只要存两个参数*，来一条数据更新一次，不需要保留原始样本。

=== 7.5.9 先验"有多硬"：一张权重表

共轭先验的参数可以直接读成"假想样本量"。以 Beta–Bernoulli 为例，后验均值可以写成先验均值与数据比例（MLE）的加权平均：

#fx[$E[p | X] = w dot frac(X, n) + (1 - w) dot frac(a, a + b), quad w = frac(n, n + a + b)$]

$w$ 就是"数据的投票权重"。下表看得最清楚（$a + b$ 是先验的"假想试验次数"）：

#table(columns: (auto, auto, auto, auto), inset: (x: 6pt, y: 3.5pt),
  [*先验强度 $a+b$*], [*$n = 10$*], [*$n = 100$*], [*含义*],
  [$2$（很弱）], [$w = 0.83$], [$w = 0.98$], [数据说了算，先验几乎不参与],
  [$10$（中等）], [$w = 0.50$], [$w = 0.91$], [$n$ 与先验"票数相当"时各占一半],
  [$50$（很强）], [$w = 0.17$], [$w = 0.67$], [$n$ 小的时候先验主导，$n$ 大了也会被压下去],
)

*一句话结论*：先验再强，只要 $n -> oo$，$w -> 1$，后验趋于 MLE。这就是"贝叶斯与频率派在大样本下和解"的定量版本。

== 7.6 频率派置信区间

=== 7.6.1 枢轴量与构造三步

#term("置信区间", "confidence interval")：由样本算出的区间 $[L(bold(X)), U(bold(X))]$，使得*重复抽样*时有 $Pr(L <= theta <= U) >= 1 - delta$。
$1 - delta$ 叫置信水平（confidence level），$delta$ 是"允许失手"的概率。

构造的标准套路是找 #term("枢轴量", "pivotal quantity")：一个同时含数据与 $theta$、但*分布完全不依赖 $theta$* 的量 $Q$。

+ 找枢轴量 $Q(bold(X), theta)$，写出它的分布（$N(0,1)$、$t_(n-1)$、$chi^2$ 等）；
+ 用分位数写出 $Pr(a <= Q <= b) = 1 - delta$；
+ 把不等式*反解*成 $theta$ 的形式，得到 $[L, U]$。

#tip[枢轴量的标志：分布已知、且不含未知参数。$Z = (macron(X) - mu)\/(sigma\/sqrt(n))$ 在 $sigma$ 已知时是枢轴量；
$sigma$ 未知时换成 $T = (macron(X) - mu)\/(S\/sqrt(n)) tilde.op t_(n-1)$，仍是枢轴量。*认准分布，就能反解。*]

=== 7.6.2 正态均值：CLT 区间与 t 区间

$sigma$ 已知时，由 CLT（或正态性）$Z = (macron(X) - mu)\/(sigma\/sqrt(n)) approx N(0,1)$，反解得

#fx[$macron(X) plus.minus z_(delta/2) frac(sigma, sqrt(n)) quad "(两侧对称，覆盖 " 1 - delta ")"$]

常用分位数：$z_(0.025) = 1.96$（95%）、$z_(0.005) = 2.576$（99%）、$z_(0.05) = 1.645$（90%）。
$sigma$ 未知且 $n$ 小：把 $sigma$ 换成 $S$、把 $z$ 换成 $t_(n-1)$ 分位数；$n > 30$ 时 $t$ 与 $z$ 几乎一样，可以直接用 $1.96$。

#ex("例 7.5：平均成绩的 95% 置信区间")[
  某课程成绩近似正态，已知标准差 $sigma = 10$。随机抽 $n = 36$ 人，样本均值 $macron(x) = 72$。求总体均值 $mu$ 的 95% 置信区间。
  #cn[读题：$sigma$ 已知 → 用 $z$，不用 $t$。95% 对应 $z_(0.025) = 1.96$。]
  #eng[
    Since $sigma$ is known, $Z = (macron(X) - mu)/(sigma/sqrt(n)) tilde.op N(0,1)$ is a pivot. Hence
    $Pr(macron(X) - 1.96 sigma/sqrt(n) <= mu <= macron(X) + 1.96 sigma/sqrt(n)) = 0.95$,
    and with $macron(x) = 72$, $sigma = 10$, $n = 36$ the interval is $72 plus.minus 1.96 dot 10/6 = 72 plus.minus 3.27$, i.e. $[68.73, 75.27]$.
  ]
  #cn[解释只能说："*若重复抽样很多次，用这个方法造出的区间约有 95% 会盖住 $mu$*。"不能说"$mu$ 有 95% 的概率落在 $[68.73, 75.27]$"——见 7.6.5。]
]

=== 7.6.3 比例的区间：CLT 版与 Hoeffding 版

设 $X_i tilde.op "Bernoulli"(p)$，$hat(p) = macron(X)$，$E[hat(p)] = p$，$op("Var")(hat(p)) = p(1-p)\/n$。

*CLT 版（Wald 区间）*：$hat(p) plus.minus z_(delta\/2) sqrt(hat(p)(1-hat(p))\/n)$。
好写，但 $hat(p)$ 接近 0 或 1、或 $n$ 很小时会失效（区间可能越界、覆盖率不足）。

*Hoeffding 版（2023 Q8 要的）*：因为 $X_i in [0,1]$，Hoeffding 不等式给出

#fx[$Pr(|hat(p) - p| >= epsilon) <= 2 e^(-2 n epsilon^2)$]

令右边等于 $delta$，解出 $epsilon$：

#fx[$epsilon = sqrt(frac(ln(2\/delta), 2n)) quad ==> quad "CI" = [hat(p) - epsilon, thin hat(p) + epsilon]$]

这个区间*对任意 $n$、任意 $p$ 都有效*（非渐近），代价是比 CLT 区间宽。区间端点可能超出 $[0,1]$，截断到 $[0,1]$ 只会让覆盖率更高。

*$delta$ 与 $N$ 的影响*（Q8 最后一句必答）：$delta$ 越小（置信度越高）$arrow$ $ln(2\/delta)$ 越大 $arrow$ 区间越宽；
$n$ 越大 $arrow$ $epsilon prop 1\/sqrt(n)$ $arrow$ 区间按 $1\/sqrt(n)$ 收窄，*宽度减半需要样本量翻四倍*。

=== 7.6.4 三种区间的选择

#table(columns: (auto, 1fr, auto), inset: (x: 5pt, y: 3.5pt),
  [*场景*], [*用什么*], [*宽度*],
  [正态均值，$sigma$ 已知], [$macron(X) plus.minus z_(delta\/2) sigma\/sqrt(n)$], [$prop 1\/sqrt(n)$],
  [正态均值，$sigma$ 未知、$n$ 小], [$macron(X) plus.minus t_(n-1, delta\/2) S\/sqrt(n)$], [略宽于 $z$ 版],
  [比例，$n$ 大且 $hat(p)$ 不极端], [Wald：$hat(p) plus.minus z sqrt(hat(p)(1-hat(p))\/n)$], [最窄],
  [比例，要严格保证或 $n$ 小], [Hoeffding：$hat(p) plus.minus sqrt(ln(2\/delta)\/(2n))$], [最宽但最稳],
)

=== 7.6.5 解释的禁忌（概念题必考）

#warn[*三种错误说法*：① "$mu$ 有 95% 的概率落在 $[68.73, 75.27]$ 内"——错，$mu$ 是常数，区间算完后要么盖住要么没盖住；
② "这个区间盖住真值的概率是 95%"——错，概率属于*造区间的方法*，不属于某一个具体区间；
③ "95% 的样本均值落在这个区间里"——错，混淆了"参数"与"样本均值"。
*正确说法*："如果重复抽样很多次，并按同样方法造区间，大约 95% 的区间会包含 $mu$。"]

贝叶斯可信区间则*可以*说"$theta$ 落在这个区间的概率是 95%"——因为 $theta$ 被当成随机变量。这句话是两派最本质的区别，Q1 与 Q8 都会用到。

=== 7.6.6 反问题：要这么窄的区间，得抽多少样本

区间半宽 $h = z_(delta\/2) sigma\/sqrt(n)$，反解就得到样本量公式：

#fx[$n >= (frac(z_(delta\/2) sigma, h))^2 quad "(均值)" quad n >= frac(z_(delta\/2)^2, 4 h^2) quad "(比例)"$]

算两个数（$1 - delta = 0.95$，即 $z = 1.96$）：

- 均值、$h <= 0.02$、$sigma = 1$：$n >= (1.96\/0.02)^2 = 9604$；
- 比例、$h <= 0.02$：$n >= 1.96^2\/(4 dot 0.02^2) = 2401$。所以"误差 $plus.minus 2$ 个百分点"的民调至少 $2400$ 人，这是常识数字。

用 Hoeffding 会保守得多：$2 e^(-2 n h^2) <= delta$ 给出 $n >= ln(2\/delta)\/(2 h^2)$，$h = 0.02$、$delta = 0.05$ 时
$n >= ln 40 \/ (2 dot 0.0004) = 3.689\/0.0008 = 4611.3$，取整数 $n = 4612$，*比 CLT 版多一倍*。原因是 Hoeffding 不利用 $p(1-p) <= 1/4$ 之外的信息，也不利用正态近似。

=== 7.6.7 小样本、$sigma$ 未知：t 区间

$sigma$ 未知时把 $sigma$ 换成样本标准差 $S$，$Z$ 就变成

#fx[$T = frac(macron(X) - mu, S\/sqrt(n)) quad tilde.op quad t(n - 1) quad ==> quad "CI" = macron(x) plus.minus t_(n-1, delta\/2) frac(s, sqrt(n))$]

$t$ 分布尾巴比正态厚，所以区间更宽；$n >= 30$ 时 $t_(n-1)$ 与 $z$ 的差别小于 $5%$，很多场面直接换用 $z$。
例：$n = 10$、$macron(x) = 12.4$、$s = 1.8$，$95%$ 区间。查表 $t_(9, 0.025) = 2.262$，半宽 $= 2.262 dot 1.8\/sqrt(10) = 1.29$，区间 $[11.11, 13.69]$。

#tip[怎么选区间，一句话：$sigma$ 已知用 $z$；$sigma$ 未知且 $n$ 小用 $t$；$n$ 大用 $z$ 或 $t$ 都行（几乎一样）。
比例题用 Wald（CLT）还是 Hoeffding，看题目给了什么提示：*给了不等式就用不等式*。]

=== 7.6.8 枢轴量的进阶用法：Uniform(0, θ) 的精确区间

CLT 区间要求 $n$ 大，但有时我们能找到*精确*的枢轴量。$U(0, theta)$ 就是经典例子：

#fx[$"CDF of " frac(X_((n)), theta) "：" quad Pr(frac(X_((n)), theta) <= u) = u^n, quad u in [0, 1]$]

于是 $Pr(frac(X_((n)), theta) >= c) = 1 - c^n$。令它等于 $delta$，得 $c = delta^(1\/n)$，反解出

#fx[$Pr(theta <= frac(X_((n)), delta^(1\/n))) = 1 - delta quad ==> quad "单侧 " 1 - delta " 区间 " [X_((n)), thin X_((n))\/delta^(1\/n)]$]

数例：$n = 10$、$delta = 0.05$、$x_((10)) = 2.9$。$delta^(1\/n) = 0.05^0.1 approx 0.741$，上界 $= 2.9\/0.741 approx 3.91$，
所以 $95%$ 的区间是 $[2.9, thin 3.91]$——*下界必须等于样本最大值*，因为 $theta$ 不可能比它小。

#cn[这题的价值在于"示范怎么找枢轴量"：把估计量除以参数，看得到的量分布是否与参数无关。
$X_((n))\/theta$ 的分布只依赖 $n$，所以它是枢轴量；而 $2 macron(X)\/theta$ 的分布还依赖 $n$ 之外的东西，不是枢轴量（$n$ 大时才近似正态）。]

== 7.7 假设检验（简述）

=== 7.7.1 四个零件

#term("假设检验", "hypothesis testing")：把关于参数的两种说法摆出来，用样本判断该信哪一个。

- *原假设* $H_0$：默认成立的"无事发生"版本（如 $p = 0.5$）；
- *备择假设* $H_1$：你想证明的版本（如 $p > 0.5$，单侧；或 $p != 0.5$，双侧）；
- *检验统计量*与*拒绝域*：样本落在拒绝域就拒绝 $H_0$；
- *显著性水平* $alpha$：允许"冤枉好人"的概率。

#table(columns: (auto, 1fr, 1fr), inset: (x: 5pt, y: 4pt),
  [], [*$H_0$ 为真*], [*$H_1$ 为真*],
  [*拒绝 $H_0$*], [第一类错误（弃真），概率 $alpha$], [正确（功效 $1 - beta$）],
  [*不拒绝 $H_0$*], [正确（置信水平 $1 - alpha$）], [第二类错误（取伪），概率 $beta$],
)

#term("势函数", "power function")：$pi(theta) = Pr_theta("拒绝" H_0)$。在 $H_1$ 上，$pi(theta) = 1 - beta$ 叫*功效*（power）。
样本量越大、效应越大，功效越高；固定 $n$ 时，$alpha$ 调小会让 $beta$ 变大（两类错误此消彼长）。

=== 7.7.2 p 值

#term("p 值", "p-value")：*在 $H_0$ 成立的前提下*，出现"当前观测这么极端或更极端"结果的概率。

#fx[$p = Pr_theta_0 (T(bold(X)) >= T(bold(x))_"obs") quad "(右侧检验；双侧则取两倍或按定义)"$]

判据：$p <= alpha$ 就拒绝 $H_0$。$p$ 值*不是*"$H_0$ 为真的概率"，也不是"结论错误的概率"——这是最高频的误读。

#ex("例 7.6：硬币检验的显著性水平、功效与 p 值")[
  检验 $H_0: p = 0.5$ 对 $H_1: p > 0.5$，掷 $n = 100$ 次，规则是"正面数 $X >= 60$ 就拒绝 $H_0$"。
  (a) 求 $alpha$；(b) 求 $p = 0.6$ 时的功效；(c) 若实际观察到 $X = 57$，求 p 值。
  #cn[读题：$X tilde.op "Bin"(100, p)$，用正态近似（CLT）算尾概率；连续性修正可提一句，不算也不扣分。]
  #eng[
    (a) Under $H_0$, $X tilde.op "Bin"(100, 0.5)$ with mean $50$ and standard deviation $5$. Hence
    $alpha = Pr(X >= 60 | p = 0.5) approx Pr(Z >= (60 - 50)/5) = Pr(Z >= 2) = 0.0228$.
    (b) Under $p = 0.6$, $X$ has mean $60$ and standard deviation $sqrt(100 dot 0.6 dot 0.4) = 4.899$, so the power is
    $pi(0.6) = Pr(X >= 60 | p = 0.6) approx Pr(Z >= (60 - 60)/4.899) = 0.5$.
    (c) The p-value is $Pr(X >= 57 | p = 0.5) approx Pr(Z >= (57 - 50)/5) = Pr(Z >= 1.4) = 0.0808$, so at $alpha = 0.05$ we do not reject $H_0$.
  ]
  #cn[功效只有 0.5 说明这个检验"对 $p = 0.6$ 这种中等偏离基本无力"——想提高功效只能加样本量或放宽 $alpha$。
  另外，(c) 与 (a) 用的是同一套尾概率，只是阈值换成观测值，这就是 p 值的定义。]
]

#tip[置信区间与检验是一枚硬币的两面：$theta_0$ 落在 $1 - delta$ 置信区间之外 $<==>$ 在水平 $delta$ 下拒绝 $H_0: theta = theta_0$。
所以会造区间就等于会做双侧检验，反之亦然。]

=== 7.7.4 一个完整的 z 检验（照这个格式写）

某零件长度标称 $mu_0 = 50$ mm，历史标准差 $sigma = 2$ mm。抽 $n = 25$ 件，测得 $macron(x) = 50.8$ mm。
检验 $H_0: mu = 50$ 对 $H_1: mu > 50$，取 $alpha = 0.05$。

+ *统计量*：$Z = (macron(X) - 50)\/(sigma\/sqrt(n))$，$H_0$ 成立时 $Z tilde.op N(0, 1)$；
+ *拒绝域*：$Z >= z_(0.05) = 1.645$；
+ *代入*：$z = 0.8\/(2\/5) = 2.0$；
+ *结论*：$2.0 > 1.645$，拒绝 $H_0$；等价地，p 值 $= Pr(Z >= 2.0) = 0.0228 < 0.05$。

#cn[结论句要写全："在 $5%$ 显著性水平下拒绝原假设，认为平均长度大于 $50$ mm"。只写"拒绝"会被扣分。
另外注意 $sigma = 2$ 是*历史已知*才能用 $z$；如果 $sigma$ 也是这 $25$ 个样本估出来的，就得换成 $t(24)$。]

=== 7.7.5 势函数：这张图决定"要多少样本"

固定真值 $theta$，把"拒绝 $H_0$"的概率画成 $theta$ 的函数，就是*势函数*（power function）$pi(theta)$。
它在 $theta = theta_0$ 处等于 $alpha$（设计时定好的），离开 $theta_0$ 越远越大，最终趋近 $1$。
两条实用结论：① 想让势更高，可以加 $n$、也可以加大 $alpha$（此消彼长）；② 想"$alpha$ 小且势高"，只能加样本量。

#warn[把"势"和"p 值"混起来是常见错误。*势是设计阶段的量*（$H_1$ 为真时拒绝的概率，越大越好，考前无法从数据算出）；
*p 值是算出来的量*（$H_0$ 为真时出现这么极端结果的概率，越小越支持 $H_1$）。题目问 "power" 时别去算 p 值。]

=== 7.7.6 两类错误的数值：为什么"加大 n"是唯一出路

接 7.7.4 的零件例子（$n = 25$、$sigma = 2$，$H_0: mu = 50$，$H_1: mu > 50$，$alpha = 0.05$）。拒绝条件是

#fx[$macron(X) >= 50 + 1.645 dot frac(2, sqrt(25)) = 50 + 0.658 = 50.658$]

现在问：若真实均值是 $mu = 51$，第二类错误 $beta$ 有多大？

#fx[$beta = Pr(macron(X) < 50.658 | mu = 51) = Pr(Z < frac(50.658 - 51, 0.4)) = Pr(Z < -0.855) approx 0.196 quad ==> quad "势" = 1 - beta approx 0.80$]

也就是说，*真有 $1$ mm 的偏移时，这个检验只有八成能发现*。把样本量提到 $n = 100$：临界值变成 $50 + 0.329 = 50.329$，
标准误变 $0.2$，于是 $beta = Pr(Z < (50.329 - 51)\/0.2) = Pr(Z < -3.36) approx 0.0004$。看，*$n$ 一加，同样 $alpha$ 下 $beta$ 塌下去*。
这就是"$alpha$ 与 $beta$ 不能同时压下去，除非加样本量"的算术版本。

== 7.8 贝叶斯 vs 频率派（2023 Q1 原题）

=== 7.8.1 一张表看清分歧

#table(columns: (auto, 1.1fr, 1.2fr), inset: (x: 5pt, y: 3.5pt),
  [], [*频率派（经典）*], [*贝叶斯派*],
  [参数], [固定但未知的常数], [随机变量，有先验],
  [推断依据], [估计量的抽样分布], [后验分布],
  [概率的含义], ["重复实验"的频率], ["信念"的程度],
  [区间], [置信区间：方法的覆盖率], [可信区间：后验概率],
  [典型方法], [MLE、矩估计、CLT、$t$ 检验], [共轭后验、MCMC、后验预测],
)

=== 7.8.2 各 3 条优点、3 条缺点

#table(columns: (auto, 1fr, 1fr), inset: (x: 5pt, y: 4pt),
  [], [*频率派*], [*贝叶斯派*],
  [*优点*], [① 客观：不需要先验，同一批数据人人得出同一结论；② 有长期保证：95% 区间确实覆盖 95%，检验的 $alpha$ 是真的 $alpha$；③ 大样本方法成熟简单（MLE、CLT、$t$、$chi^2$），工程标准都用它],
  [① 直接回答想问的问题：$Pr(theta in A | bold(x))$、可信区间、假设的后验概率；② 能利用先验与历史数据，小样本也能工作，且更新是递推的（今天的后验 = 明天的先验）；③ 决策论上自洽：后验均值 = MMSE，MAP = 0-1 损失最优],
  [*缺点*], [① 答非所问：不能说"参数落在区间里的概率"，只能谈"重复抽样的覆盖率"；② 依赖大样本或分布假设，小样本区间很宽；③ 结果依赖停止规则（可选停止问题），p 值极易被误读],
  [① 先验主观，数据少时结论可能随先验变；② 计算重（积分 / MCMC），没有共轭就得数值方法；③ 先验设错时后验会过度自信，MAP 还依赖参数化],
)

=== 7.8.3 共轭先验为什么重要

+ *算得出来*：后验有闭式解，只需更新参数，不用数值积分或 MCMC。考场上这是唯一能手算的贝叶斯路线。
+ *可解释、可递推*：后验参数 = "先验假想数据 + 真实数据"。今天算出的后验可以直接当明天的先验，序贯更新零成本。
+ *稳定与正则化*：先验相当于加伪计数，避免 $hat(p) = 0$ 或 $1$ 这类极端估计（Beta 先验把估计往中间拉），
  小样本时提供 shrinkage；同时后验均值、方差、可信区间、后验预测全都有解析式。

=== 7.8.4 考场范文（2023 Q1，5 分，可直接照抄）

#eng(title: "Model answer (Q1)")[
  Classical (frequentist) inference treats the parameter $theta$ as a fixed unknown constant, and all statements are based on the sampling distribution of the estimator over repeated experiments. Its advantages are: (i) it is objective, since no prior is required and two analysts with the same data reach the same conclusion; (ii) it provides long-run guarantees — a 95% confidence interval covers $theta$ in 95% of repeated samples, and a level-$alpha$ test has type-I error exactly $alpha$; (iii) the methods are simple and well understood in large samples (MLE, CLT, $t$ and $chi^2$ procedures). Its disadvantages are: (i) it does not answer the question we actually ask, because it cannot say that $theta$ lies in the computed interval with probability 0.95; (ii) the guarantees are asymptotic or require distributional assumptions, and small-sample intervals can be very wide; (iii) the conclusion may depend on the stopping rule, and p-values are easily misinterpreted.

  Bayesian inference treats $theta$ as a random variable with a prior distribution and updates it to the posterior by Bayes' rule. Its advantages are: (i) it directly answers the question of interest, since the posterior gives $Pr(theta in A | bold(x))$ and hence credible intervals; (ii) prior knowledge and small samples are handled naturally, and updating is sequential because today's posterior can serve as tomorrow's prior; (iii) it is decision-theoretically coherent — the posterior mean minimizes the posterior mean squared error, and hierarchical models are easy to formulate. Its disadvantages are: (i) the prior is subjective, and with little data the conclusion may depend on it; (ii) computation requires integration or MCMC unless the prior is conjugate; (iii) a misspecified prior can make the posterior overconfident, and the MAP is not invariant under reparametrization.

  Conjugate priors are important because the posterior then belongs to the same family as the prior, so it has a closed form obtained by simply updating the parameters. This makes Bayesian inference computationally trivial, interpretable as "prior pseudo-counts plus data", and suitable for sequential updating; it also yields analytic posterior means, variances, credible intervals and predictive distributions, and acts as a regularizer that prevents degenerate estimates.
]

== 7.9 2023 真题精讲

=== 7.9.1 Q5（10 分）：Normal–Normal 后验、MAP、MMSE

#ex("2023 期末 · Q5：X ~ N(μ, τ²)，Yi | X = x ~ N(x, σ²)")[
  Let $X tilde.op N(mu, tau^2)$. Given $X = x$, $Y_1, dots, Y_n$ are iid with $Y_i | X = x tilde.op N(x, sigma^2)$. Let $macron(Y) = (Y_1 + dots + Y_n)\/n$.
  (a) Find the posterior PDF of $X$ given $macron(Y)$. (b) Find the MAP estimate of $X$ given $macron(Y)$. (c) Find the MMSE estimate of $X$ given $macron(Y)$.
  #cn[读题：这是"正态先验 + 正态似然"的标准共轭题。关键是先把 $macron(Y) | X = x$ 的边缘化到一维：$macron(Y) | x tilde.op N(x, sigma^2\/n)$，
  这样配方只有一个变量，不会乱。(b)(c) 在正态后验下答案相同，但要分别写清理由：正态单峰对称 $arrow$ MAP = 均值；MMSE = 条件期望。]
  #eng[
    (a) Given $X = x$, $macron(Y)$ is an average of $n$ independent $N(x, sigma^2)$ variables, so $macron(Y) | X = x tilde.op N(x, sigma^2/n)$. Hence
    $pi(x | macron(y)) prop exp(-(x - mu)^2/(2 tau^2)) dot exp(-n (x - macron(y))^2/(2 sigma^2))$.
    Expanding the exponent, it is a quadratic in $x$ with coefficient
    $A = 1/tau^2 + n/sigma^2$ and linear coefficient $B = mu/tau^2 + n macron(y)/sigma^2$. Completing the square,
    $pi(x | macron(y)) prop exp(-A/2 (x - B/A)^2)$, so the posterior is normal:
    $X | macron(Y) = macron(y) tilde.op N(mu_n, tau_n^2)$, with
    $tau_n^2 = 1/(1/tau^2 + n/sigma^2) = (tau^2 sigma^2)/(sigma^2 + n tau^2)$, and
    $mu_n = tau_n^2 (mu/tau^2 + n macron(y)/sigma^2) = (mu sigma^2 + n tau^2 macron(y))/(sigma^2 + n tau^2)$.

    (b) Since the posterior density is normal, it is symmetric and unimodal, so its maximum is attained at its mean:
    $hat(x)_("MAP") = mu_n = (mu sigma^2 + n tau^2 macron(y))/(sigma^2 + n tau^2)$.

    (c) The MMSE estimate is the conditional expectation:
    $hat(x)_("MMSE") = E[X | macron(Y) = macron(y)] = mu_n$, which coincides with the MAP estimate because the posterior is normal.
  ]
  #cn[检查三个极限：$n -> oo$ 时 $mu_n -> macron(y)$、$tau_n^2 -> 0$（数据淹没先验）；$tau -> oo$（无信息先验）时 $mu_n -> macron(y)$、$tau_n^2 -> sigma^2\/n$；
  $sigma -> 0$ 时 $mu_n -> macron(y)$。这三个极限写出来，等于向阅卷人证明你真的理解公式。]
]

*如果 Q5 再加一问"预测下一个观测"，答案只有一行*：$Y_("new") | macron(y) tilde.op N(mu_n, thin tau_n^2 + sigma^2)$。
把参数的不确定性（$tau_n^2$）与观测噪声（$sigma^2$）相加，就是后验预测的方差——这也是 7.5.5 的公式在正态情形下的具体化：
预测的方差*一定大于*估计的方差，因为除了不知道 $theta$，还多了一层抽样噪声。

=== 7.9.2 Q8（10 分）：比例的 Hoeffding 置信区间

#ex("2023 期末 · Q8：硬币概率 p 的 1 − δ 置信区间")[
  A $1 - delta$ confidence interval for a parameter $p$ is an interval $[hat(p) - epsilon, hat(p) + epsilon]$ such that $Pr(p in [hat(p) - epsilon, hat(p) + epsilon]) >= 1 - delta$.
  Toss a coin with unknown head probability $p$ for $N$ times; let $X_i = 1$ if the $i$-th toss is a head and $0$ otherwise, and estimate $p$ by $hat(p) = (X_1 + dots + X_N)\/N$.
  Find the $1 - delta$ confidence interval for $p$, then discuss the impacts of $delta$ and $N$.
  #cn[读题：$X_i in [0,1]$、$E[X_i] = p$，正好套 Hoeffding（题目已给）。唯一的技术动作是"令上界等于 $delta$ 反解 $epsilon$"。
  最后一段要分别说 $delta$ 与 $N$，并点出 $epsilon prop 1\/sqrt(N)$。]
  #eng[
    The variables $X_1, dots, X_N$ are independent, $E[X_i] = p$, and $0 <= X_i <= 1$. By Hoeffding's inequality, for every $epsilon > 0$,
    $Pr(|hat(p) - p| >= epsilon) <= 2 exp(-2 N epsilon^2)$.
    Setting the right-hand side equal to $delta$ gives $epsilon = sqrt(ln(2/delta)/(2N))$, and therefore
    $Pr(p in [hat(p) - epsilon, hat(p) + epsilon]) >= 1 - delta$, i.e. $[hat(p) - epsilon, hat(p) + epsilon]$ is a $1 - delta$ confidence interval with $epsilon = sqrt(ln(2/delta)/(2N))$.

    Impacts: as $delta$ decreases (a higher confidence level is required), $ln(2/delta)$ increases, so $epsilon$ increases and the interval becomes wider. As $N$ increases, $epsilon$ decreases like $1/sqrt(N)$, so the interval shrinks; halving the width requires four times as many tosses. The interval may extend outside $[0,1]$, in which case intersecting it with $[0,1]$ keeps the coverage at least $1 - delta$.
  ]
  #cn[与 CLT 区间对比：CLT 给 $hat(p) plus.minus z_(delta\/2) sqrt(hat(p)(1-hat(p))\/N)$，通常更窄但是渐近的；Hoeffding 对每个 $N$ 都严格成立，
  所以更宽。题目给 Hoeffding 的提示，就是要你用"非渐近"这条路线。]
]

=== 7.9.3 同一批数据：两种区间的数字对比

沿用 Q8 的数据（$N = 100$、$hat(p) = 0.6$、$1 - delta = 0.95$），把三条路线摆在一起：

#table(columns: (auto, auto, auto, 1.6fr), inset: (x: 5pt, y: 3.5pt),
  [*方法*], [*半宽 $epsilon$*], [*区间*], [*代价 / 前提*],
  [Hoeffding], [$sqrt(ln 40 \/ 200) = 0.136$], [$[0.464, 0.736]$], [最宽，但对每个 $N$ 都严格成立，且不需要 $hat(p)$ 参与定宽],
  [CLT（Wald）], [$1.96 sqrt(0.6 dot 0.4 \/ 100) = 0.096$], [$[0.504, 0.696]$], [最窄，但是渐近的；$p$ 接近 $0$ 或 $1$、$n$ 小时不可靠],
  [Clopper–Pearson], [—], [$approx [0.497, 0.697]$], [精确解，数值反解 Beta 分位数，考试不要求手算],
)

*读表要点*：Hoeffding 比 CLT 宽约 $41%$，但它"一个不等式打天下"——不需要正态近似、不需要 $hat(p)$、对任意 $N$ 都成立。
Q8 给 10 分正是因为要你写这段"非渐近"的推导，而不是背一个区间公式：*题目给的提示决定用哪条路*。

== 7.10 教材原题精讲（BH Ch.13 一类题）

教材第 13 章的习题风格与期末高度一致：*给一个密度、问 MOM 与 MLE、再问一个边界或不变性的小问*。下面这道"移位指数"是 Uniform 边界题的对偶版本，专治"只会求导"。

#ex("教材型综合题：移位指数分布的 MLE")[
  设 $X_1, dots, X_n$ iid，密度 $f(x | theta) = e^(-(x - theta))$，$x >= theta$，$theta in RR$ 未知（即 $X = theta + "Expo"(1)$）。
  (a) 求 $theta$ 的 MLE；(b) 求 $theta$ 的矩估计；(c) 求 $e^(-theta)$ 的 MLE。
  #cn[读题：支撑 $x >= theta$ 依赖参数——和 $U(0, theta)$ 同一类，不能直接求导。先写指示函数，再看 $theta$ 往哪个方向让似然变大。
  (b) 用 $E[X] = theta + 1$，一阶矩就够。(c) 不变性直接给答案，不用重做。]
  #eng[
    (a) The likelihood is $L(theta) = product_(i=1)^n e^(-(x_i - theta)) bold(1){x_i >= theta} = e^(-sum x_i) e^(n theta) bold(1){theta <= x_((1))}$, where $x_((1)) = min_i x_i$. For $theta <= x_((1))$ the likelihood is increasing in $theta$ (its derivative is $n e^(-sum x_i) e^(n theta) > 0$), and for $theta > x_((1))$ it is zero. Hence the maximum is at the boundary $hat(theta)_("MLE") = X_((1)) = min(X_1, dots, X_n)$.

    (b) Since $E[X] = theta + 1$, the method of moments sets $theta + 1 = macron(X)$, giving $hat(theta)_("MOM") = macron(X) - 1$.

    (c) By the invariance property of the MLE, the MLE of $g(theta) = e^(-theta)$ is $g(hat(theta)_("MLE")) = e^(-X_((1)))$.
  ]
  #cn[对照记忆：$U(0, theta)$ 的 MLE 是*最大值*（$theta$ 是上界），移位指数的 MLE 是*最小值*（$theta$ 是下界）。
  两者都不能求导，都要"先看支撑、再判单调"。而矩估计在这两个例子里都可能给出非法值（$macron(X) - 1$ 可能大于 $X_((1))$）。]
]

=== 7.10.2 综合题 2：一个比例的四连问

这是本章最容易出成"一题 15 分"的形态：*MLE、区间、检验、贝叶斯* 四问共用同一批数据。

#ex("综合题：候选人的得票率（MLE / CI / 检验 / 后验）")[
  某候选人在 $n = 400$ 人的随机样本中获得 $220$ 人支持，记真实得票率为 $p$。
  (a) 求 $p$ 的 MLE 与标准误；(b) 求 $95%$ 的 Wald 置信区间；(c) 检验 $H_0: p = 0.5$ 对 $H_1: p != 0.5$，$alpha = 0.05$；
  (d) 若取 $"Beta"(1,1)$ 先验，求后验均值与近似的 $95%$ 可信区间，并与 (b) 比较。
  #cn[读题：四问其实是四套标准动作，数据只算一次。$hat(p) = 220\/400 = 0.55$，标准误 $sqrt(hat(p)(1-hat(p))\/n) approx 0.0249$。
  (c) 与 (d) 都要拿 $0.5$ 做参照，注意区分"$0.5$ 是否落在区间内"与"检验是否拒绝"。]
  #eng[
    (a) The likelihood is $p^(220)(1-p)^(180)$, so $hat(p)_("MLE") = 0.55$ and $op("SE") = sqrt(hat(p)(1 - hat(p))/n) = sqrt(0.2475/400) approx 0.0249$.

    (b) The Wald interval is $0.55 plus.minus 1.96 dot 0.0249$, i.e. approximately $[0.501, 0.599]$.

    (c) $z = (0.55 - 0.5)/0.0249 approx 2.01$ against $z_(0.025) = 1.96$, so we reject $H_0$; the two-sided p-value is about $0.044$. Equivalently, $0.5$ lies just outside the interval in (b).

    (d) With $p tilde.op "Beta"(1,1)$ the posterior is $p | bold(x) tilde.op "Beta"(221, 181)$, with mean $221/402 approx 0.550$ and standard deviation $sqrt(0.550 dot 0.450/403) approx 0.0248$, giving the approximate credible interval $[0.501, 0.598]$.
    The posterior mean is almost identical to the MLE because the uniform prior carries essentially no information at $n = 400$.
  ]
  #cn[四问的数字非常接近，这不是巧合：*大样本下三种路线收敛到同一个答案*。（a）与（d）的差别就是先验的那点"假想数据"。
  考场上如果只来得及做一问，做 (a) 与 (b)，因为它们是 (c)(d) 的地基。]
]

=== 7.10.3 六道 5 分钟快练（每题只看一个动作）

#ex("快练 1：两个观测的加权平均，怎么配权重最优")[
  设 $X_1, X_2$ iid，$E[X_i] = mu$、$op("Var")(X_i) = sigma^2$。考虑 $hat(mu)_a = a X_1 + (1 - a) X_2$。
  (a) $a$ 取什么值时无偏？(b) 在无偏的约束下，$a$ 取什么值使 MSE 最小？
  #eng[
    (a) $E[hat(mu)_a] = a mu + (1-a) mu = mu$ for every $a$, so every $a$ gives an unbiased estimator.
    (b) $op("Var")(hat(mu)_a) = sigma^2 (a^2 + (1-a)^2)$, minimized at $a = 1/2$: the minimizer satisfies $2a - 2(1-a) = 0$. The minimum MSE is $sigma^2/2$, i.e. $macron(X)$.
  ]
  #cn[这道题说明"无偏"只是第一道筛子：所有 $a$ 都无偏，但只有 $a = 1\/2$ 是最优的。等权不是约定俗成，是算出来的。]
]

#ex("快练 2：指数分布的 MLE 有偏吗")[
  设 $X_1, dots, X_n$ iid $tilde.op "Expo"(lambda)$（rate），求 $lambda$ 的 MLE，并判断它是否无偏。
  #eng[
    $L(lambda) = lambda^n e^(-lambda sum x_i)$, so $ell(lambda) = n ln lambda - lambda sum x_i$ and $ell'(lambda) = n/lambda - sum x_i = 0$ gives
    $hat(lambda)_("MLE") = n/(sum X_i) = 1/macron(X)$.
    It is *not* unbiased: by Jensen's inequality, $E[1/macron(X)] > 1/E[macron(X)] = lambda$ (since $1/x$ is strictly convex), so the MLE overestimates $lambda$ on average.
  ]
  #cn[这是"不变性 + 有偏"的经典组合：MLE 的 $1\/macron(X)$ 自动是 $1\/lambda$（均值）的 MLE，但 $E[1\/macron(X)] != 1\/E[macron(X)]$。
  只有线性函数才允许把期望搬进搬出。$n$ 大时偏差趋于 0，所以它仍然相合。]
]

#ex("快练 3：Beta 后验，一次成功都没有")[
  先验 $p tilde.op "Beta"(2, 3)$，做 $4$ 次试验，$X = 0$ 次成功。求后验、后验均值与 MAP。
  #cn[读题：$X = 0$ 时后验是 $"Beta"(2, 7)$，两个指数都 $> 1$，众数在内部，公式照用。]
  #eng[
    The posterior is $p | X = 0 tilde.op "Beta"(2 + 0, thin 3 + 4) = "Beta"(2, 7)$, with mean $2/9 approx 0.222$ and
    MAP $= (2-1)/(2+7-2) = 1/7 approx 0.143$. Note that the MLE would be $0/4 = 0$, which sits on the boundary of the parameter space;
    the prior keeps the answer strictly positive.
  ]
  #cn[这个例子专门说明先验的用处：*数据说"绝不可能"，先验说"别这么快下结论"*。$n$ 越大，先验被压得越低。]
]

#ex("快练 4：Normal–Normal 的 30 秒版")[
  先验 $X tilde.op N(0, 1)$，数据 $Y_i | X = x tilde.op N(x, 4)$，$n = 4$，$macron(y) = 3$。求后验均值与方差。
  #eng[
    Precision adds: $1/tau_n^2 = 1/1 + 4/4 = 2$, so $tau_n^2 = 1/2$. Then
    $mu_n = tau_n^2 (mu/tau^2 + n macron(y)/sigma^2) = 1/2 dot (0 + 4 dot 3 \/ 4) = 1.5$.
    Equivalently $w = (n/sigma^2)/(1/tau^2 + n/sigma^2) = 1/2$, and $mu_n = (1-w) dot 0 + w dot 3 = 1.5$.
  ]
  #cn[数字设计得刚好：先验精度 1、数据精度 1，权重各半。考场上先用"精度相加"写方差，再用加权平均写均值，两步都很快。]
]

#ex("快练 5：Hoeffding 区间的半宽")[
  掷 $n = 1000$ 次硬币，要 $95%$ 的 $1 - delta$ 置信区间，$epsilon$ 取多大？
  #eng[
    Solve $2 e^(-2 n epsilon^2) = delta$: with $n = 1000$ and $delta = 0.05$, $epsilon = sqrt(ln(40)/(2 dot 1000)) = sqrt(3.689/2000) approx 0.043$.
    So the interval is $hat(p) plus.minus 0.043$.
  ]
  #cn[记住手感：$n = 100$ 时 $epsilon approx 0.14$，$n = 1000$ 时 $approx 0.043$，正好是 $1\/sqrt(10)$ 倍。$epsilon prop 1\/sqrt(n)$ 这句话可以当场验证。]
]

#ex("快练 6：置信区间与检验的对偶")[
  某正态均值 $mu$ 的 $95%$ 置信区间为 $[10.2, 12.8]$（$sigma$ 已知）。判断：(a) 检验 $H_0: mu = 10$ 对双侧 $H_1$，$alpha = 0.05$；
  (b) 检验 $H_0: mu = 11$，同样水平。
  #eng[
    By duality, $H_0: mu = mu_0$ is rejected at level $alpha$ iff $mu_0$ lies outside the $1 - alpha$ confidence interval.
    (a) $10 < 10.2$, so $mu_0 = 10$ is outside the interval and we reject $H_0$.
    (b) $11 in [10.2, 12.8]$, so we do not reject $H_0: mu = 11$.
  ]
  #cn[这题把 7.6 与 7.7 缝在一起，是最常出的"概念 + 计算"混合题。答题时先写对偶那句话，再对照区间，两行就完事。]
]

== 7.11 考场 30 秒判断表

拿到题先看动宾结构，对号入座，别一上来就积分：

#table(columns: (1.25fr, 1.15fr, 1.5fr), inset: (x: 5pt, y: 3.5pt),
  [*题目问法*], [*用什么*], [*必须写出来的关键句*],
  ["find the MLE" / "maximum likelihood" ], [写 $L$ → 取 $ln$ → 求导 / 看支撑], [支撑含参数时最大在边界，答案含 $X_((n))$ 或 $X_((1))$],
  ["method of moments"], [令 $E[X^j] = m_j$ 解方程], [矩估计可能给出非法值 / 不唯一],
  ["posterior" / "MAP" / "credible interval"], [后验 $prop$ 先验 $times$ 似然，凑核], [先确认参数化（Beta 两参数、Gamma 的 rate 还是 scale）],
  ["confidence interval" / "coverage"], [找枢轴量，或直接套 $z$、$t$、Hoeffding], [不能写"参数落在这个区间的概率是 $95%$" ],
  ["$1 - delta$ CI" + 给了 Hoeffding], [令 $2 e^(-2 n epsilon^2) = delta$ 反解], [$epsilon = sqrt(ln(2\/delta)\/(2n))$，且 $epsilon prop 1\/sqrt(n)$],
  ["test" / "p-value" / "power"], [拒绝域 → 观测值 → 比较；势是 $H_1$ 为真时拒绝的概率], [p 值是 $H_0$ 下"这么极端或更极端"的概率],
  ["unbiased" / "MSE" / "consistent"], [$E$、$op("Var")$、$op("MSE") = op("Var") + op("Bias")^2$], [无偏 + 方差趋于 0 $==>$ 相合],
  ["Bayes vs classical" / "conjugate"], [各 3 条优缺点 + 共轭 3 条理由], [conjugate prior $==>$ closed-form posterior],
)

== 7.12 本章易错点

#warn[① *MSE 分解写反*：是 $op("Var") + op("Bias")^2$，不是 $op("Var") + op("Bias")$；偏差要平方。]
#warn[② *$S^2$ 的分母*：无偏用 $n-1$，MLE 用 $n$。题目问"unbiased estimate of $sigma^2$"就写 $n-1$；问"MLE"就写 $n$。]
#warn[③ *Uniform 的 MLE 去求导*：$ell' = -n/theta$ 永远不为 0，正确答案是 $X_((n))$。看到支撑含参数，先停手。]
#warn[④ *Beta 后验参数写错*：是 $"Beta"(a + X, b + n - X)$，第二个参数里是*失败次数* $n - X$，不是 $n$。]
#warn[⑤ *Gamma 后验的第二个参数*：rate 参数化下是 $b + n$（不是 $b + S$）。先验的 $b$ 是"假想观测次数"，数据的 $n$ 加上去。]
#warn[⑥ *Normal 后验方差*：是 $1\/(1\/tau^2 + n\/sigma^2)$，*精度相加再取倒数*；写成 $tau^2 + sigma^2\/n$ 是最常见的错。]
#warn[⑦ *置信区间的解释*：不能说"参数有 95% 概率落在区间内"，只能说"方法有 95% 的覆盖率"。可信区间才可以说概率。]
#warn[⑧ *MAP 与 MLE 混淆*：均匀先验下才相等；MAP 还不满足不变性，$g(hat(theta)_("MAP"))$ 一般不是 $g(theta)$ 的 MAP。]

#warn[⑨ *"相合"与"无偏"混用*：无偏讲一次抽样的平均，相合讲 $n -> oo$ 的极限。$X_1$ 无偏但不相合，$X_((n))$ 相合但有偏。]
#warn[⑩ *$M$（中位数）与 $mu$ 的符号*：中位数是统计量 $M$，$mu$ 是参数；两者近似相等不是"相等"。]
#warn[⑪ *Beta 的 MAP 忘记检查边界*：当 $a + X <= 1$ 时众数落在 $0$，公式 $(a+X-1)\/(a+b+n-2)$ 不再适用（会给出负数）。]

== 7.13 本章自测清单

#chk[能写出估计量、估计值、统计量的区别，并各举一例。]
#chk[能不看资料写出 $op("MSE") = op("Var") + op("Bias")^2$ 的三行证明。]
#chk[能推出 $E[S^2] = sigma^2$，并说出分母用 $n$ 时的偏差是多少。]
#chk[能给 $U(0, theta)$ 写出 MOM 与 MLE 两个估计量，并比较它们的 MSE。]
#chk[能默写 MLE 四步，并在 $U(0, theta)$ 与移位指数两个例子里指出"不能求导"的原因。]
#chk[能写出三对共轭的后验参数、后验均值与 MAP。]
#chk[能解释后验均值、中位数、MAP 分别最小化什么损失。]
#chk[能由 Normal–Normal 后验直接写出 2023 Q5 的 (a)(b)(c)。]
#chk[能由 Hoeffding 反解 $epsilon$，并说清 $delta$ 与 $N$ 对宽度的影响。]
#chk[能默写贝叶斯与频率派各 3 条优缺点，以及共轭先验的 3 条重要性。]
#chk[能说出置信区间解释的三种错误说法，并给出正确说法。]
#chk[能写出假设检验的两类错误表格、势的定义与 p 值的定义。]
#chk[能用枢轴量给出 $U(0, theta)$ 的精确置信区间，并解释为什么下界是 $X_((n))$。]
#chk[能说出先验强度 $a+b$ 与数据量 $n$ 如何决定后验均值的权重 $w$。]
#chk[能解释为什么"加样本量"是同时压低 $alpha$ 与 $beta$ 的唯一办法。]

== 7.14 英文作答句型小抄

期末是英文卷，判分看关键词。下面这些句子可以直接套（*斜体部分按题目替换*）：

#table(columns: (0.62fr, 2.6fr), inset: (x: 5pt, y: 3.5pt),
  [*场景*], [*句型*],
  [求 MLE], [The log-likelihood is $ell(theta) = dots$; setting $ell'(theta) = 0$ gives $hat(theta)_("MLE") = dots$; since $ell'' < 0$, this is a maximum.],
  [边界情形], [The support depends on $theta$, so the likelihood is zero for $theta < X_((n))$ and decreasing afterwards; hence the maximum is at the boundary $hat(theta) = X_((n))$.],
  [无偏性], [Since $E[hat(theta)] = theta$, the estimator is unbiased.],
  [MSE], [By the bias–variance decomposition, $op("MSE") = op("Var") + op("Bias")^2$.],
  [后验], [Multiplying the prior by the likelihood, the posterior is proportional to $dots$, which is the kernel of a $"Beta"(a + X, b + n - X)$ distribution.],
  [MAP], [The posterior mode is obtained by maximizing $pi(theta | bold(x))$, giving $hat(theta)_("MAP") = dots$.],
  [MMSE], [The posterior mean minimizes the posterior mean squared error, so the MMSE estimate is $E[theta | bold(x)] = dots$.],
  [置信区间], [Since $Z = (macron(X) - mu)/(sigma\/sqrt(n))$ is a pivot, $Pr(-z <= Z <= z) = 1 - delta$ yields the interval $macron(x) plus.minus z sigma\/sqrt(n)$.],
  [区间解释], [The interval is random and the procedure covers the true parameter with probability $1 - delta$; we cannot say that $mu$ lies in this interval with probability $1 - delta$.],
  [检验], [We reject $H_0$ at level $alpha$ if $Z >= z_alpha$; here $z = dots > z_alpha$, so $H_0$ is rejected.],
  [p 值与势], [The p-value is the probability, under $H_0$, of a result at least as extreme as the observed one; the power is the probability of rejecting $H_0$ when $H_1$ is true.],
  [贝叶斯 vs 频率派], [Bayesian inference treats $theta$ as random and reports a posterior; frequentist inference treats $theta$ as fixed and reports procedures with guaranteed long-run coverage.],
  [共轭], [A conjugate prior yields a posterior in the same family, so updating reduces to updating hyperparameters and no integration is required.],
)

*常用分位数（$1 - delta = 0.95$ 时）*：$z_(0.025) = 1.96$、$z_(0.05) = 1.645$、$z_(0.005) = 2.576$；
$t_(9, 0.025) = 2.262$、$t_(15, 0.025) = 2.131$、$t_(29, 0.025) = 2.045$。表一般随卷给出，这里的数字用来估量级。

*本章英文术语表（背这一列就够应付英文题）*

#table(columns: (auto, 1fr, 1.55fr), inset: (x: 5pt, y: 2.6pt),
  [中文], [English], [一句话解释],
  [统计量], [statistic], [只由样本决定、不含未知参数的函数],
  [估计量], [estimator], [用来估计参数的统计量，是随机变量],
  [无偏], [unbiased], [$E[hat(theta)] = theta$],
  [偏差], [bias], [$E[hat(theta)] - theta$],
  [均方误差], [mean squared error (MSE)], [$op("Var") + op("Bias")^2$],
  [相合], [consistent], [依概率收敛到真值],
  [矩估计], [method of moments], [令样本矩等于总体矩],
  [似然函数], [likelihood function], [$L(theta) = product f(x_i | theta)$],
  [最大似然估计], [maximum likelihood estimate (MLE)], [$arg max L(theta)$],
  [不变性], [invariance], [$g(hat(theta))$ 是 $g(theta)$ 的 MLE],
  [先验分布], [prior distribution], [看数据前的信念],
  [后验分布], [posterior distribution], [看数据后的信念，$prop$ 似然 $times$ 先验],
  [共轭先验], [conjugate prior], [后验与先验同族],
  [可信区间], [credible interval], [后验概率为 $1 - alpha$ 的区间],
  [后验预测], [posterior predictive], [积分掉参数后的新观测分布],
  [置信区间], [confidence interval], [重复抽样下覆盖率为 $1 - delta$],
  [枢轴量], [pivotal quantity], [分布不依赖未知参数的量],
  [p 值], [p-value], [$H_0$ 下出现当前或更极端结果的概率],
  [功效], [power], [$1 - beta$，$H_1$ 为真时拒绝 $H_0$ 的概率],
)

#v(-0.2em)
#text(size: 8.5pt, fill: gray)[来源：Blitzstein & Hwang《Introduction to Probability》第 13 章（老师未讲，按标准内容整理）；2023 Spring 期末 Q1、Q5、Q8；第 4 章期望方差与第 5 章条件期望（MMSE）、第 6 章 Hoeffding 不等式。]
