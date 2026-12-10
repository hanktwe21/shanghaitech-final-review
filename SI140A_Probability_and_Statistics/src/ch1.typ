#import "template.typ": *

// 本文件私有的小宏：每节结尾的"期末还会怎么用"
#let useit(body) = block(
  width: 100%, fill: rgb("#F1F6FB"), stroke: (left: 2.5pt + accent),
  inset: (x: 8pt, top: 3pt, bottom: 3pt), radius: 2pt,
  above: 5pt, below: 7pt,
)[#text(size: 9pt)[*▸ 期末还会怎么用：*#body]]

= 第 2 章 前半学期速通：计数、条件概率、离散分布与 PGF（Probability and Counting, Conditional Probability, Discrete RVs, PGF）

#block(width: 100%, fill: bg-blue, stroke: (left: 3pt + accent), inset: (x: 10pt, y: 8pt), radius: 2pt)[
  #set text(size: 9.8pt)
  *本章一句话：*前半学期真正要带进考场的只有三件手艺——把一道题翻译成"数什么、怎么数"（计数），把已知信息翻译成"在什么条件下"（LOTP / Bayes），把一个"数出来的量"拆成 0/1 之和再取期望（指示变量）。而 PGF 是把这三件串起来的那根线：*一个函数装下整个 PMF*，还把"独立之和"这种最麻烦的运算变成"乘积"。
]

#v(-0.1em)
#grid(columns: (auto, 1fr), column-gutter: 8pt, row-gutter: 3pt,
  [#tag[必考]], [LOTP 与 Bayes 的选路、$E[I_A] = Pr(A)$、$G'_X (1) = E[X]$ 与 $G''_X (1) = E[X(X-1)]$、七个分布的均值方差],
  [#tag[常考]], [故事证明、几何分布的无记忆性、条件独立（与独立不是一回事）、随机和的 $G_S = G_N compose G_X$],
  [#tag[了解]], [Zipf 分布、Coupon Collector 的方差、Poisson 稀疏化的完整证明（第 4 章再展开）],
  [#tag[英文题]], [本章所有例题解答都用英文写，句式可直接照抄],
)

*本章地图。* 先把"数得清"这件事标准化：四格表 + 故事证明（2.2）；再把"已知"变成"条件"，走通 LOTP → Bayes → 条件独立（2.3）；然后把事件折算成数，建立 PMF / CDF / 期望 / 方差这套记法（2.4）；接着是本章第一个真正的分水岭——*指示变量*，它让"求期望"退化成"加概率"（2.5）；再用一张表把七个离散分布的故事、PMF、均值、方差、PGF 一次认全（2.6）；最后压轴讲 PGF：为什么它能求矩、为什么"乘起来就对应相加"、随机和怎么算（2.7）。2.8 拿四道作业原题把套路走一遍。

*和前后章的关系。* 本章是全书的地基：第 3 章的联合分布要用本章的计数与条件化，第 5 章的条件期望是"指示变量 + LOTP"的升级版，第 6 章的 MGF 与本章 PGF 只差一个代换 $s = e^t$，第 7 章的 Bayes 后验就是 2.3 节的连续版。所以本章不是"复习旧知识"，是*先把后面四章要反复调用的工具磨快*。

== 2.1 考什么、怎么考

先说一句可能反直觉的话：*2023 期末卷 9 道题里，没有一道是纯粹的计数题或纯粹的条件概率题*。本章在期末卷上的存在方式是"渗在别人的题里"：

#block(width: 100%)[
  #set par(justify: false)
  #table(columns: (auto, 1fr, 2.1fr), inset: (x: 5pt, y: 3.5pt),
  [*题号*], [*表面考什么*], [*本章的哪件工具在底下撑着*],
  [Q3（15 分）], [联合 PMF $p (x,y) prop 2^(-min(x,y))$ 求边缘、求 $P(X=Y)$], [等比级数求和 + 把"多条路径"加起来（2.2 的计数、2.4 的 PMF）],
  [Q5（10 分）], [正态先验 + 正态似然求后验], [Bayes 的"先验 × 似然 $\/$ 归一化"骨架（2.3）],
  [Q9(a)（5 分）], [Poisson 的 Chernoff 尾界], [Poisson 的 PMF 与 $e^lambda$ 的展开，以及 MGF 与 PGF 的换算（2.6、2.7）],
  [Q6、Q7], [指数分布的条件期望], [$E[X] = integral S (x) dif x$ 与 LOTUS 的连续版，思路同 2.4],
  )
]

*结论：* 本章不直接给你分数，但它决定你能不能在 Q3 那种"求和算错就全错"的题上稳住。粗略地说，期末卷上*至少 25 分要用到本章的手艺*。所以复习策略不是"背定义"，而是"把手算练到不出错"。

*必须背下来的六条*（其余都可以考场现推）：

#fx[$Pr(A) = sum_i Pr(A | B_i) Pr(B_i), quad Pr(B | A) = frac(Pr(A | B) Pr(B), Pr(A)), quad E[I_A] = Pr(A)$]

#fx[$op("Var")(X) = E[X^2] - (E[X])^2, quad G'_X (1) = E[X], quad G''_X (1) = E[X(X-1)]$]

外加七个分布的均值与方差（2.6 那张表）。*PGF 的"和的相乘"与"随机和"两条性质也要能默写*，因为它们是唯一"不背就推不出来"的东西。

#useit[期末不会问"什么是条件概率"，而会在 Q5 里默认你会写 $p (x | y) prop p (y | x) p (x)$。这一节练的是*条件化这个动作本身*。]

== 2.2 计数：会数，还要会"讲"

=== 2.2.1 四格表：先问"顺序"和"放回"

所有计数题都先回答两个问题：*顺序算不算不同*？*取完放不放回*？两问交叉就是一张四格表，背这张表比背公式有用。

#table(columns: (auto, 1fr, 1fr), inset: (x: 6pt, y: 5pt),
  [], [*有序*（order matters）], [*无序*（order does not matter）],
  [*有放回*], [$n^k$], [$binom(n+k-1, k)$　（隔板法）],
  [*无放回*], [$n (n-1) dots.c (n-k+1) = frac(n!, (n-k)!)$], [$binom(n, k) = frac(n!, (k!) (n-k)!)$],
)

*为什么"无序有放回"是 $binom(n+k-1,k)$。* 取 $k$ 次、只记每种取了几次，等价于把 $k$ 个相同的球放进 $n$ 个有标号的盒子：把 $k$ 个球排成一行，用 $n-1$ 块隔板把它们分成 $n$ 段，一共 $k + n - 1$ 个位置里选 $n-1$ 个放隔板，所以是 $binom(n+k-1, n-1) = binom(n+k-1,k)$。*这个数在期末基本不单独考*，但"隔板法"的思想（把"分配个数"变成"选位置"）在第 3 章的多项分布里还会出现。

#warn["有序无放回"的公式容易记成 $n^k$。区别只在"取过的不能再用"：第一位 $n$ 种，第二位 $n-1$ 种……第 $k$ 位 $n-k+1$ 种。一旦题目说"不放回"，指数就变成了连乘。]

=== 2.2.2 故事证明：两边数同一个集合

#term("故事证明", "story proof")（也叫组合证明）的意思是：要证 $L = R$，就*构造一个集合*，用两种方法数它，左边是一种数法、右边是另一种。它比代数变形更不容易错，也是本课程明确要求的写法。

三个必须会的：

+ *选队长。* $n binom(n-1, k-1) = k binom(n,k)$。左边：先选队长（$n$ 种），再从剩下 $n-1$ 人里选 $k-1$ 个队员。右边：先选 $k$ 人队伍（$binom(n,k)$），再从队里选队长（$k$ 种）。同一个集合（"$k$ 人队 + 1 名队长"），两种数法。
+ *Vandermonde。* $binom(m+n, k) = sum_(j=0)^k binom(m, j) binom(n, k-j)$。左边：从 $m+n$ 人里选 $k$ 人。右边：按"从 $m$ 人里选了几个"分类，选 $j$ 个就还要从 $n$ 人里选 $k-j$ 个，$j$ 从 $0$ 到 $k$ 扫一遍。这是*按一个变量分类再相加*的原型，后面 LOTP 是同一招。
+ *对称。* $binom(n,k) = binom(n, n-k)$。选进来的 $k$ 个人，与留在外面的 $n-k$ 个人一一对应。

#tip[考场上写故事证明的三句话模板：*"Consider a group of $n$ people …"* → *"Count the same set in two ways:"* → *"Method 1 … Method 2 … Since both count the same objects, they are equal."* 这三句写全，过程分就拿到了。]

#useit[故事证明在期末通常是"证明恒等式"的小题（5 分），或者藏在 Q3 里当"这个 PMF 为什么归一化到 1"的解释。判卷看的是"两边数的是同一个东西"这句话有没有说出来。]

=== 2.2.3 抽样与独立性：放回才独立，不放回靠对称

这是本章最容易被低估的一节。考虑从 $n$ 个对象里抽 $k$ 个：

- *有放回*：每次抽取独立，第 $i$ 次抽到某对象的概率永远是 $1\/n$。
- *无放回*：两次抽取*不独立*（第一次抽走了，第二次的池子变了），但*每一次的边缘分布都是 $1\/n$*——因为"第 $i$ 个位置放的是谁"在全部排列里是对称的。

第二条是考试的常用捷径。例如"$n$ 个人随机坐成一圈，第 1 个人与第 2 个人相邻的概率"，不必管别人怎么坐，只看第 2 个人落在第 1 个人左右两个位置之一：$2\/(n-1)$。这类题一旦去算联合分布就输了。

*生日问题*是"用补事件 + 独立相乘"的标准范本：$k$ 个人生日各不相同的概率是

#fx[$Pr("all distinct") = product_(i=1)^(k-1) (1 - frac(i, 365)), quad Pr("at least one match") = 1 - product_(i=1)^(k-1) (1 - frac(i, 365))$]

$k = 23$ 时第二个式子约等于 $0.507$——*23 个人就有一半概率撞生日*。这个数字要记住，因为它是"独立相乘"反直觉的经典例子（$binom(23,2) = 253$ 对，每对 $1\/365$，$253\/365 approx 0.69$，粗略估已经过半）。

#fig("counting_tree", [计数树：每一层是一次选择，路径数相乘；"至少一个"这类问法通常改数补事件], w: 45%)

#warn["不放回所以每次概率变小"是错的。不放回改变的是*联合*分布，不是*边缘*分布：第 2 个人是红球的概率与第 1 个人一样是 $w\/(w+b)$（对称性）。考场上凡看到"第 $k$ 个抽到什么"，先想对称性，不要列树。]

=== 2.2.4 例题：从计数到概率

#ex("计数 → 概率：委员会与捆绑法")[
  10 人中有 6 男 4 女。(a) 随机选 4 人组成委员会，求恰好 2 女的概率；(b) 求至少 1 女的概率；(c) 把 10 人随机排成一排，求 4 位女生恰好全部相邻的概率。
  #cn[读题：三个小问分别对应"组合计数""补事件""捆绑法"。共同点：先把样本空间的大小数清楚，再数有利结果，最后相除。]
  #eng[
    (a) The sample space consists of all $binom(10,4) = 210$ committees. Choosing exactly 2 women and 2 men can be done in $binom(4,2) binom(6,2) = 6 times 15 = 90$ ways, hence
    $ frac(binom(4,2) binom(6,2), binom(10,4)) = frac(90, 210) = frac(3,7) . $
    (b) It is faster to count the complement: a committee containing no woman is a choice of 4 men out of 6, so
    $ Pr("at least one woman") = 1 - frac(binom(6,4), binom(10,4)) = 1 - frac(15, 210) = frac(13,14) . $
    (c) Glue the 4 women into one block. Then we arrange $6 + 1 = 7$ objects and permute the women inside the block:
    $ frac(7! times 4!, 10!) = frac(24, 10 times 9 times 8) = frac(1, 30) . $
  ]
  #cn[中文要点：(b) 一定先想补事件，"至少"就是补事件的信号词；(c) 的关键是"先捆后排"——把必须相邻的一组当成一个对象参与排列，最后再乘组内排列数。]
]

#useit[Q3 那种联合 PMF 的题，第一步就是"这个 $p (x,y)$ 的支撑是什么、归一化常数是多少"——归一化就是计数。而"第 $k$ 次抽到红球"这种小问，答案永远是 $w\/(w+b)$，写一句 by symmetry 即可。]

== 2.3 条件概率、全概率与 Bayes

=== 2.3.1 条件概率：把样本空间换小

#term("条件概率", "conditional probability")的定义是

#fx[$Pr(A | B) = frac(Pr(A inter B), Pr(B)), quad "provided " Pr(B) > 0$]

读法是"*在 $B$ 已经发生的世界里*，$A$ 占多大比例"。这不是新公理，只是把样本空间从 $Omega$ 换成 $B$、再重新归一化。由它立刻得到两条常用公式：

#fx[$Pr(A inter B) = Pr(A | B) Pr(B) = Pr(B | A) Pr(A), quad Pr(A^c | B) = 1 - Pr(A | B)$]

第二条（补事件）看着 trivial，实际是"至少一个"类问题的唯一解法：算反面。

=== 2.3.2 LOTP：按情况分块，再加权平均

#term("全概率公式", "law of total probability, LOTP")：若 $B_1, dots, B_n$ 是样本空间的一个 #term("划分", "partition")（互不相交、并起来是全集），则

#fx[$Pr(A) = sum_(i=1)^n Pr(A | B_i) Pr(B_i)$]

*为什么对。* $A = union_i (A inter B_i)$，这些 $A inter B_i$ 互不相交，所以概率直接相加；每一项再用乘法公式拆开。就这么两行，但它是本章出现频率最高的公式。

*怎么用（三步）。*

+ *找划分*：谁把世界分成了几块？（哪条生产线、哪个盒子、有没有病、第几次试验）
+ *算两块*：每块的权重 $Pr(B_i)$，和块内的条件概率 $Pr(A | B_i)$。
+ *加权求和*：乘起来再加。

#fig("tree_lotp", [LOTP 的树图读法：第一层是划分（权重），第二层是条件概率；叶子的概率是两层相乘，同一事件的所有叶子相加], w: 44%)

*算一遍（三人成虎）。* 设 $B$ = "集市上真有虎"，$Pr(B) = 0.05$；第 $i$ 个人说"看见虎"记为 $A_i$，$Pr(A_i | B) = 0.8$、$Pr(A_i | B^c) = 0.15$，且三人*在给定 $B$ 时条件独立*。一个人说时：

#fx[$Pr(B | A_1) = frac(0.8 times 0.05, 0.8 times 0.05 + 0.15 times 0.95) = frac(0.04, 0.1825) approx 0.22$]

两个人说时，分子分母各乘一个 $0.8$ 或 $0.15$：$Pr(B | A_1 A_2) = 0.032 \/ (0.032 + 0.0214) approx 0.60$；三个人说时 $approx 0.89$。*同一个先验 0.05，被三条独立证据抬到 0.89*——这就是"三人成虎"的数学版本，也是 Bayesian 的全部直觉：证据越独立、越一致，后验离先验越远。注意：若三人是串通好的（完全相关），第三个"证据"不带来任何新信息，后验仍停在 0.60 附近。

=== 2.3.3 Bayes：把条件反过来

#term("贝叶斯公式", "Bayes' rule") 就是乘法公式 + LOTP：

#fx[$Pr(B | A) = frac(Pr(A | B) Pr(B), Pr(A)) = frac(Pr(A | B) Pr(B), Pr(A | B) Pr(B) + Pr(A | B^c) Pr(B^c))$]

三个名字必须会叫（第 7 章整章都在用）：

- $Pr(B)$：#term("先验", "prior")，看到证据之前你信多少；
- $Pr(A | B)$：#term("似然", "likelihood")，如果假设成立，这条证据多容易出现；
- $Pr(B | A)$：#term("后验", "posterior")，看完证据之后你该信多少。

*分母 $Pr(A)$ 的作用只有一个：归一化*。所以考场上最省时间的写法是

#fx[$"posterior" prop "likelihood" times "prior", quad Pr(B | A) = frac("likelihood" times "prior", "sum over all hypotheses")$]

*算一遍（体检的基率谬误）。* 某病患病率 $1\/1000$，检测灵敏度 $Pr(+ | D) = 0.99$，特异度 $Pr(- | D^c) = 0.99$。一个人测出阳性，他真患病的概率是

#fx[$Pr(D | +) = frac(0.99 times 0.001, 0.99 times 0.001 + 0.01 times 0.999) = frac(0.00099, 0.01098) approx 0.090$]

*只有 9%*。原因是健康人太多，$1%$ 的假阳性在 $999$ 个健康人里造出约 $10$ 个阳性，而 $1000$ 人里真病人只有 $1$ 个。这就是 $Pr(+ | D)$ 与 $Pr(D | +)$ 被混淆的代价——*前者是 0.99，后者是 0.09*，差一个数量级。

#warn[考卷把 Bayes 公式印在最后一页，所以"背公式"不是难点，*难点是认出哪个是 $B$、哪个是 $A$*。判据：题目问的那个概率放在竖线左边，题目给的条件概率放在右边。问"已知阳性，患病概率"就是 $Pr(D | +)$，不是 $Pr(+ | D)$。]

=== 2.3.4 条件独立：给定第三件事之后才独立

#term("条件独立", "conditional independence")：给定 $C$ 时，

#fx[$Pr(A inter B | C) = Pr(A | C) Pr(B | C)$]

它和"独立"是两个完全不同的概念，*两个方向都可能翻车*：

- *条件独立但边际不独立*：三人成虎里的 $A_1, A_2$。给定"有虎"，两人各自判断；但不给定时，$A_1$ 发生会让你更相信有虎，从而更预期 $A_2$ 也发生——所以 $A_1, A_2$ 正相关。
- *边际独立但条件不独立*：Alice 与 Bob 各自独立地给你打电话（$A, B$ 独立）。但*已知电话响了*（$A union B$），两人就竞争"是谁打的"——$Pr(A | "ring") approx 1/2$、$Pr(B | "ring") approx 1/2$，而 $Pr(A inter B | "ring") = 0 != 1/4$。

#tip[考场上判断"要不要用条件独立"：看题目有没有明说 "conditionally independent given …"。一旦说了，联合概率就能拆成乘积，Bayes 的分子分母同时变成乘积——三人成虎的 $0.8^3$ 就是这么来的。没说就*不能*拆，这是最常见的扣分点。]

=== 2.3.5 条件化当工具：首步分析

条件概率不只是"算一个数"，它是一种*把难题拆成同类小问题*的方法。#term("首步分析", "first-step analysis")的套路是：按"第一步发生了什么"把过程分成几种情况，每种情况之后系统又回到（或接近）初始状态，于是得到一个关于未知量的方程。

+ 设未知量 $x$（例如"最终灭绝的概率"）。
+ 按第一步的几种结果用 LOTP 展开：$x = sum_i Pr(B_i) dot x_i$。
+ 若第 $i$ 种情况之后系统"重新开始"$m$ 个独立副本，则 $x_i = x^m$。
+ 解这个一元方程，*取落在 $[0,1]$ 内且最小的非负根*。

#ex("课件例题：变形虫的灭绝概率")[
  一只变形虫每分钟末等可能地死亡、保持原样、或分裂成两只；此后每只都独立地按同样规则演化。求种群最终灭绝的概率。
  #cn[读题：$x$ 是未知量，按"第一分钟发生了什么"分三种情况。分裂之后有两只，它们各自独立地重演整个过程，所以那一支的灭绝概率是 $x^2$，不是 $2x$。]
  #eng[
    Let $x$ be the probability that the population eventually dies out, and condition on what happens in the first minute. With probability $1\/3$ the amoeba dies and extinction is certain; with probability $1\/3$ it stays a single amoeba and the situation restarts, giving probability $x$; with probability $1\/3$ it splits into two amoebas which evolve independently, giving probability $x^2$. By the law of total probability,
    $ x = frac(1,3) dot 1 + frac(1,3) dot x + frac(1,3) dot x^2 . $
    Rearranging gives $x^2 - 2 x + 1 = 0$, i.e. $(x - 1)^2 = 0$, so $x = 1$: extinction is certain.
  ]
  #cn[中文要点：三处细节决定对错——① 三种情况各占 $1\/3$（别漏掉"保持原样"这一支）；② 分裂后是 $x^2$；③ 二次方程有多个根时选最小的非负根，这里恰好是重根。]
]

#warn[首步分析最常见的两个错误：漏掉某一支的概率；把"$m$ 个独立副本"写成 $m x$。判据：$m x$ 在 $m >= 2$ 时可能超过 $1$，一眼就知道错了。]

#useit[Q5 是 Bayes 的连续版：先验 $N (mu, tau^2)$、似然 $N (x, sigma^2)$，后验仍是正态（共轭）。你真正要带走的是"先验 × 似然 $prop$ 后验"这个骨架，以及 2.3.3 里"分母只负责归一化"的意识——第 7 章会把这两句话变成一整套算法。]

== 2.4 随机变量：PMF、CDF、期望、方差

=== 2.4.1 PMF 与 CDF：一张表与一条阶梯

#term("概率质量函数", "probability mass function, PMF") $p_X (x) = Pr(X = x)$，满足 $p_X (x) >= 0$ 且 $sum_x p_X (x) = 1$。#term("累积分布函数", "cumulative distribution function, CDF") $F_X (x) = Pr(X <= x)$，是*累加*出来的阶梯函数。

#fx[$F_X (x) = sum_(k <= x) p_X (k), quad p_X (k) = F_X (k) - F_X (k^-), quad Pr(a < X <= b) = F_X (b) - F_X (a)$]

四条性质（选择题常考）：单调不减、右连续、$lim_(x -> -oo) F = 0$、$lim_(x -> +oo) F = 1$。

#fig("cdf_step", [离散型的 CDF 是阶梯：每个取值处跳 $p_X (k)$，跳完就平着走。"$<=$"决定了跳点在左侧闭、右侧开], w: 46%)

#warn[两个符号陷阱。① $F_X (x) = Pr(X <= x)$ 含等号，所以 $Pr(X < b) = F_X (b^-)$ 而不是 $F_X (b)$；离散型怕的是 $Pr(a <= X <= b) = F_X (b) - F_X (a^-)$，写成 $F (b) - F (a)$ 会漏掉 $a$ 那一格。② PMF 是"点概率"，可以大于 1 吗？不可以——$p_X (x) <= 1$ 是硬约束，凡是算出 $1.2$ 一定错了。]

=== 2.4.2 期望：加权平均，不是"最可能的值"

#fx[$E[X] = sum_x x p_X (x)$]

三个必须内化的性质：*线性性*（$E[a X + b Y] = a E[X] + b E[Y]$，*不需要独立*）、*同分布同期望*、*单调性*（$X <= Y$ 处处成立则 $E[X] <= E[Y]$）。

*LOTUS（无意识统计学家定律）*：算 $E[g (X)]$ 不必先求 $g (X)$ 的分布，

#fx[$E[g (X)] = sum_x g (x) p_X (x)$]

这条定理的价值在于"跳过一步"：求 $E[X^2]$ 时直接对 $x^2 p (x)$ 求和，不用先写 $X^2$ 的 PMF。

*尾和公式*（非负整数型专用，第 3 章的连续版是 $integral S (x) dif x$）：

#fx[$E[X] = sum_(n=0)^oo Pr(X > n)$]

证明只有一行交换求和次序：$sum_n Pr(X > n) = sum_n sum_(k > n) p (k) = sum_k p (k) sum_(n < k) 1 = sum_k k p (k)$。*它什么时候好用*：当 $Pr(X > n)$ 比 $p (k)$ 好算时，比如"至少还要等多久"。

=== 2.4.3 方差与标准化

#fx[$op("Var")(X) = E[(X - E[X])^2] = E[X^2] - (E[X])^2, quad op("SD")(X) = sqrt(op("Var")(X))$]

三个性质：$op("Var")(X + c) = op("Var")(X)$、$op("Var")(c X) = c^2 op("Var")(X)$、*独立*时 $op("Var")(X + Y) = op("Var")(X) + op("Var")(Y)$。

#term("标准化", "standardization")：$Z = (X - mu) \/ sigma$，于是 $E[Z] = 0$、$op("Var")(Z) = 1$。这一步在 Q4、Q5 里天天用：任何正态都能化成 $N (0,1)$ 再查表。

#warn[$op("Var")(X + Y) = op("Var")(X) + op("Var")(Y)$ *只在独立时成立*。一般情形要加 $2 op("Cov")(X,Y)$，而 $op("Cov")$ 可能为负——第 3 章会专门讲。另外 $E[X^2] != (E[X])^2$（除非 $X$ 是常数），差的那一项正是方差。]

#block(breakable: false)[
=== 2.4.4 例题：用尾和公式一次算出均值与方差

#ex("尾和公式的应用：首次成功的等待时间")[
  设 $X$ 为"独立重复试验中首次成功所需的次数"，每次成功概率为 $p$，$q = 1 - p$。(a) 写出 $Pr(X > n)$；(b) 用尾和公式求 $E[X]$；(c) 用 $E[X^2] = sum_(n >= 0) (2n+1) Pr(X > n)$ 求 $op("Var")(X)$。
  #cn[读题：$X tilde.op "FS"(p)$。尾和公式的好处是 $Pr(X > n) = q^n$ 是一条干净的等比数列，求和完全不用碰组合数。]
  #eng[
    (a) $X > n$ means the first $n$ trials all failed, so $Pr(X > n) = q^n$ for $n >= 0$.
    (b) By the tail-sum formula and the geometric series,
    $ E[X] = sum_(n=0)^oo Pr(X > n) = sum_(n=0)^oo q^n = frac(1, 1 - q) = frac(1, p) . $
    (c) Since $X$ is a nonnegative integer, $E[X^2] = sum_(n >= 0) (2n+1) Pr(X > n)$. Using $sum_(n >= 0) q^n = 1\/p$ and $sum_(n >= 0) n q^n = q\/(1-q)^2 = q\/p^2$,
    $ E[X^2] = frac(2 q, p^2) + frac(1, p) quad ==> quad op("Var")(X) = frac(2 q, p^2) + frac(1,p) - frac(1, p^2) = frac(q, p^2) . $
  ]
  #cn[中文要点：$E[X^2] = sum (2n+1) Pr(X > n)$ 这条恒等式值得单独记——它把二阶矩也变成尾概率求和。凡是 $Pr(X > n)$ 好算的题（等待时间、最小值），都能一步到位。]
]
]

#useit[Q3 的第二问"求 $E[X | Y = 2]$"本质就是"先把条件 PMF 写出来，再套 $sum x p (x | y)$"——和本节一模一样的动作，只是把 $p_X$ 换成 $p_(X|Y)$。这一步不熟，第 5 章的条件期望就无从下手。]

== 2.5 指示变量与基本桥

=== 2.5.1 定义：把"发生没发生"变成 0/1

对任意事件 $A$，定义 #term("指示变量", "indicator random variable")

#fx[$I_A = cases(1 & "if " A " occurs", 0 & "if " A " does not occur") quad "so " I_A tilde.op "Bernoulli"(Pr(A))$]

四个代数恒等式（考场现推即可，但推要快）：$(I_A)^k = I_A$、$I_(A^c) = 1 - I_A$、$I_(A inter B) = I_A I_B$、$I_(A union B) = I_A + I_B - I_A I_B$。第三条是"把交事件变成乘法"的关键，也是算二阶矩的唯一入口。

=== 2.5.2 基本桥：概率与期望之间的一座桥

#fx[$E[I_A] = 1 dot Pr(A) + 0 dot Pr(A^c) = Pr(A)$]

这叫 #term("基本桥", "fundamental bridge")。它本身只是一行计算，威力在于*反过来用*：要求一个"个数"的期望，就把它拆成若干个指示变量之和，再把每个期望换回概率。而线性性 $E[sum I_i] = sum E[I_i]$ *不需要独立性*——这就是为什么指示变量法几乎无往不利。

#fig("indicator_bridge", [基本桥：事件 $A$ 与随机变量 $I_A$ 一一对应，$Pr(A)$ 与 $E[I_A]$ 是同一件事的两种写法], w: 44%)

*三个必背结论。*

#fx[$E[I_A] = p, quad op("Var")(I_A) = p (1 - p), quad op("Cov")(I_A, I_B) = Pr(A inter B) - Pr(A) Pr(B)$]

第三条说明：*对指示变量而言，"不相关"与"独立"是同一件事*（协方差为 0 等价于 $Pr(A inter B) = Pr(A) Pr(B)$）。这一点在第 3 章会被反复引用。

=== 2.5.3 用指示变量算方差：二阶矩公式

设 $X = sum_(i=1)^n I_(A_i)$ 数"发生了几个事件"。期望是免费的：$E[X] = sum_i Pr(A_i)$。方差则需要二阶矩，而

#fx[$X^2 = (sum_i I_i)^2 = sum_i I_i + 2 sum_(i < j) I_i I_j quad ==> quad E[X^2] = E[X] + 2 sum_(i < j) Pr(A_i inter A_j)$]

（用了 $I_i^2 = I_i$ 与 $I_i I_j = I_(A_i inter A_j)$。）于是

#fx[$op("Var")(X) = E[X] + 2 sum_(i < j) Pr(A_i inter A_j) - (E[X])^2$]

*怎么读这个式子*：第一项 $E[X]$ 是"如果各事件互斥（永不同时发生）"的方差；第二项是"重叠"带来的修正；最后一项是减掉均值平方。当各 $I_i$ 独立时，$Pr(A_i inter A_j) = p_i p_j$，式子退化成 $sum p_i (1 - p_i)$——与"独立则方差相加"一致。

#ex("作业 7 · P2：鞋带成圈（指示变量的标准用法）")[
  #hwtag(7) 盒子里有 100 条鞋带，每条两个自由端。反复"随机选两个自由端打结"，直到打完。设 $L$ 为最终形成的圈数。(a) 还剩 $m$ 段开口鞋带时，下一次打结恰好成圈的概率；(b) 求 $E[L]$；(c) 求最终只有一个圈的概率。
  #cn[读题：$L$ 是"数出来的量"，一定拆成指示变量。关键是"还剩 $m$ 段"这个中间状态好描述——开口段数每打一次结恰好减 1，所以整个过程就是 $m$ 从 100 走到 1。(b) 特别声明"不假设独立"，正是提示你用线性性而不是独立性。]
  #eng[
    (a) With $m$ open pieces there are $2m$ loose ends, so there are $binom(2m, 2)$ equally likely pairs. A loop is created exactly when the two ends belong to the same piece, and there are $m$ such pairs. Hence
    $ Pr("loop" | m "pieces") = frac(m, binom(2m,2)) = frac(m, m (2m-1)) = frac(1, 2m-1). $
    (b) Let $I_m$ be the indicator that a loop is formed when $m$ pieces remain. Each tie reduces the number of open pieces by exactly one, so the process passes through $m = 100, 99, dots, 1$ and
    $ L = sum_(m=1)^(100) I_m . $
    By linearity of expectation (no independence needed) and the fundamental bridge,
    $ E[L] = sum_(m=1)^(100) E[I_m] = sum_(m=1)^(100) frac(1, 2m-1) = 1 + frac(1,3) + dots + frac(1,199) approx 3.2843 . $
    (c) Only one loop is formed iff no loop appears in the first 99 ties, and the last tie must close the single remaining piece:
    $ Pr(L = 1) = product_(m=2)^(100) (1 - frac(1, 2m-1)) = product_(m=2)^(100) frac(2m-2, 2m-1) = frac(2 dot 4 dots.c 198, 3 dot 5 dots.c 199) approx 0.0887 . $
  ]
  #cn[中文要点：三个动作要写出来——*选指示变量*、*把 $L$ 写成和*、*用线性性把期望推给概率*。第 (c) 问是"条件概率连乘"，注意每一步的条件是"还剩 $m$ 段"，不是无条件概率。]
]

=== 2.5.4 Coupon Collector：指示变量的"框架题"

集齐 $n$ 种玩具，每次等可能拿到一种，问集齐所需次数 $N$ 的期望。*框架*（不要求背完整答案，但要会搭）：

+ 设 $T_i$ 为"已集齐 $i$ 种，到集齐第 $i+1$ 种所需的次数"。此时拿到新玩具的概率是 $p_i = (n-i)\/n$，所以 $T_i tilde.op "Geom"(p_i)$（数失败次数）。
+ 关键：*各阶段独立*（几何分布无记忆性），且 $N = n + sum_(i=0)^(n-1) T_i$（$n$ 次"成功"本身也要算）。
+ 于是 $E[N] = n + sum_(i=0)^(n-1) (1-p_i)\/p_i = n H_n$，其中 $H_n = sum_(k=1)^n 1\/k$。

方差同法：$op("Var")(N) = sum_i op("Var")(T_i) = n^2 sum_(k=1)^n 1\/k^2 - n H_n$。*这个结果期末一般只考期望*，方差知道"是各阶段方差相加"即可。

#useit[指示变量是第 5 章条件期望的入口：$E[X | Y]$ 的很多题就是"给定 $Y$ 之后，$X$ 变成一堆指示变量之和"。另外 Q3 里 $P(X = Y) = sum_k P(X = k, Y = k)$ 那种"按 $k$ 分类求和"，与本节"拆成和再逐项算"是同一个思路。]

== 2.6 七个离散分布：一张表认全

=== 2.6.1 大表

记 $q = 1 - p$。这张表要*整体背下来*——期末卷上凡是概率题，第一步几乎都是"认出这是哪个分布"，认出来之后均值方差直接抄，能省五分钟。

#block(width: 100%)[
  #set text(size: 8.3pt)
  #set table(inset: (x: 4pt, y: 3.2pt))
  #table(
    columns: (auto, 1.4fr, 2.05fr, auto, auto, 1.4fr),
    align: (left, left, center, center, center, center),
    [*分布*], [*故事（什么时候出现）*], [*PMF*], [*均值*], [*方差*], [*$G_X (s)$*],
    [$"Bernoulli"(p)$"], [一次试验，只问成 / 不成], [$p^k q^(1-k)$, $k in {0,1}$], [$p$], [$p q$], [$q + p s$],
    [$"Binomial"(n,p)$"], [*固定* $n$ 次试验的成功次数], [$binom(n,k) p^k q^(n-k)$, $0 <= k <= n$], [$n p$], [$n p q$], [$(q + p s)^n$],
    [$"Geom"(p)$"], [首次成功之前的*失败*次数], [$q^k p$, $k = 0,1,2,dots$], [$q \/ p$], [$q \/ p^2$], [$p \/ (1 - q s)$],
    [$"FS"(p)$"], [首次成功所需的*总次数*], [$q^(k-1) p$, $k = 1,2,dots$], [$1 \/ p$], [$q \/ p^2$], [$p s \/ (1 - q s)$],
    [$"NBin"(r,p)$"], [第 $r$ 次成功之前的失败数], [$binom(k+r-1, r-1) p^r q^k$, $k >= 0$], [$r q \/ p$], [$r q \/ p^2$], [$(p \/ (1 - q s))^r$],
    [$"HGeom"(w,b,n)$"], [从 $w$ 白 $b$ 黑中*无放回*抽 $n$ 个的白球数], [#box[$ binom(w,k) binom(b,n-k) \/ binom(w+b,n) $]], [$n p$], [#box[$ n p q (N-n)\/ (N-1) $]], [无简洁闭式],
    [$"Pois"(lambda)$"], [稀有事件的计数（大 $n$ 小 $p$）], [$e^(-lambda) lambda^k \/ k!$, $k >= 0$], [$lambda$], [$lambda$], [$e^(lambda (s-1))$],
    [$"DUnif"(C)$"], [$|C|$ 个值等可能（取 $C = {1, dots, n}$）], [$1 \/ |C|$], [$(n+1) \/ 2$], [$(n^2 - 1) \/ 12$], [$s (1 - s^n) \/ (n (1 - s))$],
  )
]
#v(-0.2em)
#text(size: 8.8pt)[表中 $"HGeom"$ 一行：$N = w + b$、$p = w \/ N$，第四、五列里的 $p$ 都是这个 $p$，不要与 $"Binomial"$ 的 $p$ 混。]

=== 2.6.2 三条只能靠"故事"记住的事

*① 几何分布的无记忆性。* 已经失败了 $m$ 次，接下来还要再等多少次的分布，与从零开始完全一样：

#fx[$Pr(X - m = n | X > m) = Pr(X = n), quad n >= 0$]

证明是两行：$Pr(X - m = n | X > m) = q^(m+n) p \/ q^m = q^n p$。*为什么只有几何有*：因为 $q^(m+n) = q^m q^n$，指数函数才有这个可乘性。连续版的对应物是指数分布（第 5 章），两者是同一件事的离散 / 连续版本。

#fig("geom_memoryless", [无记忆性：不管已经失败了多少次，"还需再等 $n$ 次"的概率曲线形状不变——图像只是被平移], w: 48%)

*② Binomial 与 HGeom 只差"放不放回"。* 同样抽 $n$ 个、同样数白球：有放回 → $"Binomial"(n, p)$，无放回 → $"HGeom"(w, b, n)$。两者的均值都是 $n p$，*方差差一个因子* $(N-n)\/(N-1)$（有限总体校正）。当 $N$ 很大、$n$ 相对很小时这个因子趋于 1，所以"从一百万颗糖里抽十颗"用 Binomial 近似完全够用——这也解释了为什么无放回时两次抽取"几乎"独立。

*③ Poisson 的三种出场方式。* ①二项极限：$n -> oo$、$p -> 0$、$n p -> lambda$ 时 $binom(n,k) p^k q^(n-k) -> e^(-lambda) lambda^k \/ k!$；②稀有事件计数（每页书的错字、每秒的放射性衰变）；③泊松过程（第 4 章）。*考场上认 Poisson 的信号是"平均发生 $lambda$ 次"而不是"试验次数 $n$"*。

*Poisson 的极限推导只有一步*：把 $binom(n,k) p^k q^(n-k)$ 写成 $frac(n (n-1) dots.c (n-k+1), n^k) dot frac(lambda^k, k!) dot (1 - lambda\/n)^n dot (1 - lambda\/n)^(-k)$，前一个因子 $-> 1$，$(1 - lambda\/n)^n -> e^(-lambda)$，最后那个因子 $-> 1$。

=== 2.6.3 选型：三问定分布

+ *试验次数固定吗？* 固定 → Binomial（有放回）或 HGeom（无放回）。
+ *在等"第一次 / 第 $r$ 次"成功吗？* 等第一次 → Geom（数失败，从 0 开始）或 FS（数总次数，从 1 开始）；等第 $r$ 次 → NBin。
+ *只知道"平均每单位时间发生 $lambda$ 次"吗？* 是 → Poisson。

#warn[Geom 与 FS 是*同一个故事、两种记法*，差 1。表里 Geom 从 $0$ 开始（数失败），FS 从 $1$ 开始（数总次数）。考试若只说 "geometric"，看它给的 PMF 是 $q^k p$ 还是 $q^(k-1) p$；求期望时前者是 $q\/p$、后者是 $1\/p$，*差 $1$ 就会全错*。本课程 slides 两者都用过，务必按题目给的支撑集判断。]

=== 2.6.4 五个分布其实是一家人

把七个分布按"从一次到多次、从有放回到无放回"排成一条线，记忆量立刻减半：

- *Bernoulli → Binomial*：$n$ 个独立 Bernoulli 相加就是 $"Bin"(n,p)$；反过来 $"Bin"(1,p) = "Bernoulli"(p)$。
- *Geometric → NBin*：$r$ 个独立 $"Geom"(p)$ 相加就是 $"NBin"(r,p)$；反过来 $"NBin"(1,p) = "Geom"(p)$。*这也解释了为什么 NBin 的 PGF 是几何 PGF 的 $r$ 次方*。
- *Binomial → Poisson*：$n -> oo$、$p -> 0$、$n p -> lambda$ 的极限。
- *HGeom → Binomial*：$N -> oo$、$n$ 相对很小时，无放回"几乎"等于有放回（方差只差因子 $(N-n)\/(N-1)$）。
- *Poisson → Poisson*：两个独立 Poisson 相加仍是 Poisson（参数相加），2.7.7 用 PGF 一行证完。

#tip[考场上"认出分布"的顺序：先看是不是"固定次数的成功计数"（Binomial / HGeom），再看是不是"等到成功"（Geom / NBin），最后才看"只知道平均发生率"（Poisson）。三个都不像，才回头用 PMF 硬算。]

#useit[Q9(a) 的 Chernoff 界要对 Poisson 的 PMF 做估计，第一步就是写出 $e^(-lambda) lambda^k \/ k!$ 并认出 $E[X] = lambda$；Q3 里 $2^(-min(x,y))$ 那种"指数型 PMF"则是在提醒你答案会是几何级数。分布表背熟，这两题的开头就不用想。]

== 2.7 概率生成函数 PGF

这一节是本章唯一"高中完全没有"的内容，也是期末最爱在证明题里露头的地方。

=== 2.7.1 定义：一个函数装下整张 PMF

设 $X$ 取值于非负整数，$p_k = Pr(X = k)$，定义

#fx[$G_X (s) = E[s^X] = sum_(k=0)^oo p_k s^k, quad |s| <= 1$]

三点立刻要看出：

- *系数就是概率*。$s^k$ 的系数恰好是 $p_k$；所以 $G_X (0) = p_0$、$G_X (1) = sum_k p_k = 1$。
- *名字的来历*：把 $(p_0, p_1, p_2, dots)$ 这串数"生成"成一个函数，反过来也能从函数把整串数取回来——$p_k = G_X^((k)) (0) \/ k!$（在 $s = 0$ 处求 $k$ 阶导）。这叫 #term("概率生成函数", "probability generating function") 的*可反演性*，实际含义是：*知道 $G_X$ 就等于知道整个分布*。
- *为什么限定 $|s| <= 1$*：因为 $|s^k| <= 1$，级数必然收敛，$G_X$ 一定存在（这是它比 MGF 好用的地方）。

=== 2.7.2 求矩：在 $s = 1$ 处求导

对级数逐项求导（在 $|s| < 1$ 内合法，再取左极限到 $s = 1$）：

#fx[$G'_X (s) = sum_k k p_k s^(k-1) quad ==> quad G'_X (1) = sum_k k p_k = E[X]$]

再求一次导：$G''_X (s) = sum_k k (k-1) p_k s^(k-2)$，所以 $G''_X (1) = E[X (X-1)]$。这两条就是 PGF 求矩的全部工具：

#fx[$E[X] = G'_X (1), quad E[X^2] = G''_X (1) + G'_X (1), quad op("Var")(X) = G''_X (1) + G'_X (1) - (G'_X (1))^2$]

*方差那个式子最容易漏掉 $+ G'_X (1)$*。记忆法：$E[X^2] = E[X(X-1)] + E[X]$，而 $E[X(X-1)] = G''_X (1)$。一般地，$G_X^((r)) (1) = E[X (X-1) dots.c (X-r+1)]$，叫 #term("阶乘矩", "factorial moment")。

*两个验算*（考场用来检查有没有算错）：

- Bernoulli：$G = q + p s$，$G' = p$，$G'' = 0$，于是 $op("Var") = 0 + p - p^2 = p q$ ✓
- Poisson：$G = e^(lambda (s-1))$，$G' = lambda G$，$G'' = lambda^2 G$，在 $s = 1$ 处 $G = 1$，于是 $E[X] = lambda$、$op("Var") = lambda^2 + lambda - lambda^2 = lambda$ ✓（均值等于方差，这是 Poisson 的招牌）

=== 2.7.3 核心：为什么"乘起来"就对应"相加"

这是本章最需要讲清楚的一句话。设 $X, Y$ 独立、取值非负整数。*如果直接求 $X + Y$ 的分布*，要枚举所有"加起来等于 $n$"的拆分：

#fx[$p_(X+Y) (n) = sum_(k=0)^n p_X (k) p_Y (n-k)$]

这叫 #term("卷积", "convolution")。它有两个麻烦：每换一个 $n$ 就要重算一遍求和；而且当 $n$ 很大时求和项数很多。

*PGF 的做法是把这一整族等式一次性打包。* 关键只有一步：$s^(X+Y) = s^X dot s^Y$（指数的加法就是乘法的分解）。再取期望，独立性允许把期望拆成乘积：

#fx[$G_(X+Y) (s) = E[s^(X+Y)] = E[s^X s^Y] = E[s^X] E[s^Y] = G_X (s) G_Y (s)$]

*这就是"乘起来对应相加"的全部内容*，可以从两个方向读：

- *指数方向*：$X + Y$ 是"指数相加"，而 $s^(a+b) = s^a s^b$ 把指数相加翻译成乘法——所以"分布的相加"在 PGF 的语言里就是"函数的相乘"。
- *系数方向*：右边是两个多项式相乘，用分配律展开，$s^n$ 的系数是 $sum_k p_X (k) p_Y (n-k)$——*恰好就是上面那条卷积*。换句话说，多项式相乘时"把指数凑成 $n$ 的那些项加起来"这个动作，正是"把各种拆分加起来"。所以卷积不是被消掉了，而是被*藏进了乘法里*。

再加上唯一性（$G$ 相同则分布相同），结论就很强了：*只要乘积的形状认得出，和的分布就直接知道了*。例如 $G_X = (q + p s)^m$、$G_Y = (q + p s)^n$，则 $G_(X+Y) = (q + p s)^(m+n)$，一眼看出 $X + Y tilde.op "Bin"(m+n, p)$——完全不用做卷积。

#table(columns: (auto, 1fr, 1fr), inset: (x: 5pt, y: 3.5pt),
  [*要做的事*], [*在 PMF 上*], [*在 PGF 上*],
  [求 $X + Y$ 的分布], [卷积：$sum_k p_X (k) p_Y (n-k)$], [相乘：$G_X (s) G_Y (s)$],
  [求 $E[X]$], [求和 $sum_k k p_k$], [求导：$G'_X (1)$],
  [求 $E[X^2]$], [求和 $sum_k k^2 p_k$], [再求导：$G''_X (1) + G'_X (1)$],
  [认出分布], [比对 PMF 的形状], [认出 $G$ 的形状（唯一性）],
)

=== 2.7.4 随机和：$G_S = G_N compose G_X$

#term("随机和", "random sum")指 $S = X_1 + X_2 + dots + X_N$，其中 $N$ 本身是随机的，$N$ 与所有 $X_i$ 独立，$X_i$ 独立同分布、PGF 为 $G_X$。典型场景：保险公司一天内接到 $N$ 起索赔，每起金额 $X_i$；或"掷到 6 为止，把每次点数加起来"。

推导用的是"先对 $N$ 条件化"（全期望，2.3 的同一招）：

#fx[$G_S (s) = E[s^S] = E[E[s^S | N]] = E[(G_X (s))^N] = G_N (G_X (s))$]

中间那步：给定 $N = n$，$S$ 是 $n$ 个独立变量之和，PGF 是 $(G_X (s))^n$。最后一步是"把 $(G_X (s))^n$ 对 $n$ 求加权和"，这正好是 $G_N$ 的定义——*只是把 $G_N$ 的自变量 $s$ 换成了 $G_X (s)$*（它是个数，所以合法）。这就是"复合"$G_N compose G_X$ 的含义。

*顺带得到两个常用结论*（考场上可直接用）：$E[S] = E[N] E[X]$；$op("Var")(S) = E[N] op("Var")(X) + op("Var")(N) (E[X])^2$。第二条是第 5 章条件方差公式的特例，现在只要会用在随机和上。

=== 2.7.5 与 MGF 的关系：只差一个代换

#term("矩母函数", "moment generating function") 定义为 $M_X (t) = E[e^(t X)]$。把 $s = e^t$ 代进 PGF：

#fx[$G_X (e^t) = E[e^(t X)] = M_X (t)$]

所以*PGF 就是 MGF 在 $s = e^t$ 上的"整数版"*。差别只在适用范围：PGF 要求 $X$ 非负整数（否则 $s^X$ 不是多项式），MGF 对任意实值随机变量都定义（连续型也能用，第 6 章）。两者都是"唯一性"的：认出形状就认出分布。期末卷 Q9(a) 的 Chernoff 界 $Pr(X >= a) <= e^(-t a) M_X (t)$ 用的就是 MGF——它和 PGF 是同一件工具的两副面孔。

=== 2.7.6 常见分布的 PGF 速查（附推导要点）

#block(width: 100%)[
  #set text(size: 8.6pt)
  #set table(inset: (x: 4pt, y: 3.2pt))
  #table(
    columns: (1.15fr, 1.55fr, 2.6fr),
    align: (left, center, left),
    [*分布*], [*$G_X (s)$*], [*怎么来的 / 注意*],
    [$"Bernoulli"(p)$"], [$q + p s$], [只有两项，$E[s^X] = q s^0 + p s^1$],
    [$"Binomial"(n,p)$"], [$(q + p s)^n$], [$n$ 个独立 Bernoulli 之和 → 乘 $n$ 次（2.7.3）],
    [$"Geom"(p)$"], [$p \/ (1 - q s)$], [等比级数：$sum_(k >= 0) p (q s)^k$，公比 $q s$],
    [$"FS"(p)$"], [$p s \/ (1 - q s)$], [就是 Geom 的 $G$ 再乘 $s$（多算一次成功）],
    [$"NBin"(r,p)$"], [$(p \/ (1 - q s))^r$], [$r$ 个独立 Geom 之和 → 乘 $r$ 次],
    [$"Pois"(lambda)$"], [$e^(lambda (s-1))$], [$sum_k e^(-lambda) (lambda s)^k \/ k! = e^(-lambda) e^(lambda s)$],
    [$"DUnif"({1, dots, n})$"], [$s (1 - s^n) \/ (n (1 - s))$], [等比求和；注意 $s = 1$ 处要用极限 $1$],
    [$"HGeom"(w,b,n)$"], [无简洁闭式], [有限和；考试不会让你对 HGeom 用 PGF],
  )
]

=== 2.7.7 三个立刻能用的推论

*① 负二项 = 几何之和。* 第 $r$ 次成功之前的失败数，可以拆成"第 1 次成功前的失败数 + 第 2 次前 + … + 第 $r$ 次前"，各段独立同分布 $"Geom"(p)$。于是 $G$ 乘 $r$ 次：$(p \/ (1 - q s))^r$。*这条比记 PMF 有用得多*，因为一旦知道是"独立同分布之和"，均值和方差直接相加：$r q \/ p$ 与 $r q \/ p^2$。

*② Poisson 之和还是 Poisson。* $G_(X+Y) = e^(lambda_1 (s-1)) e^(lambda_2 (s-1)) = e^((lambda_1 + lambda_2)(s-1))$，认出是 $"Pois"(lambda_1 + lambda_2)$。*参数相加，不用卷积*。

*③ Poisson 稀疏化（预告第 4 章）。* 设 $N tilde.op "Pois"(lambda)$，每个个体独立地以概率 $p$ 被标为"A"型、$q = 1-p$ 为"B"型，$X$ = A 型个数。则 $X tilde.op "Pois"(lambda p)$，且 $X$ 与 $Y = N - X$ 独立，$Y tilde.op "Pois"(lambda q)$。证明只要两行 PGF（见下面例题）。*完整的条件分布理论在第 4 章*，这里只要记住结论与"用 PGF 一行搞定"这个技巧。

#block(breakable: false)[
#ex("PGF 求二阶矩：负二项的总次数")[
  #hwtag(7) 某发射机独立重复尝试，每次成功概率为 $p$，在第 3 次成功时停止。记 $N$ 为总尝试次数、$Y = N - 3$ 为第 3 次成功之前的失败次数。(a) 写出 $Y$ 的 PMF 与 PGF；(b) 用 PGF 求 $E[N]$ 与 $op("Var")(N)$；(c) 求 $E[N^2]$，并给出 $p = 1\/4$ 时的数值。
  #cn[读题：$Y tilde.op "NBin"(3, p)$，故事是"等第 3 次成功"。$N$ 只是 $Y$ 平移 3，均值和方差都不变（$op("Var")(Y + 3) = op("Var")(Y)$），这是省时间的关键观察。]
  #eng[
    (a) The third success must occur at the very end: the first $k + 2$ attempts contain exactly 2 successes and $k$ failures. Hence $Y$ is $"NBin"(3,p)$ with
    $ p_Y (k) = binom(k+2, 2) p^3 q^k , quad k >= 0 . $
    Equivalently, $Y$ is the sum of $r = 3$ i.i.d. $"Geom"(p)$ variables (failures before each success), so by 2.7.7
    $ G_Y (t) = (frac(p, 1 - q t))^3, quad q = 1 - p . $
    (b) Differentiating, $G'_Y (t) = 3 p^3 q (1 - q t)^(-4)$ and $G''_Y (t) = 12 p^3 q^2 (1 - q t)^(-5)$, hence
    $ G'_Y (1) = frac(3 q, p), quad G''_Y (1) = frac(12 q^2, p^2). $
    Therefore
    $ E[Y] = frac(3 q, p), quad op("Var")(Y) = frac(12 q^2, p^2) + frac(3 q, p) - frac(9 q^2, p^2) = frac(3 q^2, p^2) + frac(3 q, p) = frac(3 q, p^2). $
    Since $N = Y + 3$ is a shift, $E[N] = frac(3 q, p) + 3 = frac(3, p)$ and $op("Var")(N) = frac(3 q, p^2)$.
    (c) $E[N^2] = op("Var")(N) + (E[N])^2 = frac(3 q, p^2) + frac(9, p^2) = frac(12 - 3 p, p^2)$. For $p = 1\/4$: $E[N] = 12$, $op("Var")(N) = 36$, $E[N^2] = 180$.
  ]
  #cn[中文要点：看到 "NBin" 就想"$r$ 个 Geom 相加"，PGF 直接乘 $r$ 次；然后 $E[N^2]$ 一定要走 $op("Var") + (E[N])^2$ 这条桥，不要试图直接对 $t = 1$ 求三阶导。]
]
]

#ex("Poisson 稀疏化：条件分布与独立性")[
  设 $N tilde.op "Pois"(lambda)$。每个个体独立地以概率 $p$ 属于 A 类、$q = 1 - p$ 属于 B 类。$X$、$Y$ 分别为 A、B 类的个数。(a) 求 $Pr(X = k | N = n)$；(b) 求 $X$ 的边缘分布；(c) 求 $E[s^X t^Y]$，并判断 $X, Y$ 是否独立。
  #cn[读题：这是"先有总数、再逐个分类"的两层结构。给定总数时每个个体独立分类，所以是二项；对总数取平均，就变成 Poisson。]
  #eng[
    (a) Given $N = n$, the $n$ individuals are classified independently, so
    $ Pr(X = k | N = n) = binom(n,k) p^k q^(n-k), quad 0 <= k <= n, $
    i.e. $X | N = n tilde.op "Bin"(n, p)$.
    (b) Averaging over $N$ with the law of total probability,
    $ Pr(X = k) = sum_(n >= k) binom(n,k) p^k q^(n-k) frac(e^(-lambda) lambda^n, n!) = frac(e^(-lambda) (lambda p)^k, k!) sum_(m >= 0) frac((lambda q)^m, m!) = frac(e^(-lambda p) (lambda p)^k, k!), $
    where $m = n - k$ was substituted and $e^(lambda q)$ was used. Hence $X tilde.op "Pois"(lambda p)$.
    Equivalently, by 2.7.7, $G_X (s) = G_N (q + p s) = e^(lambda (q + p s - 1)) = e^(lambda p (s - 1))$.
    (c) Given $N = n$, each individual contributes a factor $p s$ (type A) or $q t$ (type B), so
    $ E[s^X t^Y] = E[(p s + q t)^N] = G_N (p s + q t) = e^(lambda (p s + q t - 1)) = e^(lambda p (s-1)) dot e^(lambda q (t-1)). $
    The joint PGF factorizes into a function of $s$ times a function of $t$, so $X$ and $Y$ are independent, with $Y tilde.op "Pois"(lambda q)$.
  ]
  #cn[中文要点：(c) 的判据是"联合 PGF 能否拆成两半"。能拆 ⇒ 独立，这就是"认出形状就认出分布"在二维的版本。条件分布的一般理论（$f_(X|Y)$、条件期望）在第 4、5 章，本章只要记住这个"总数 Poisson → 分类后仍 Poisson 且独立"的结论。]
]

=== 2.7.8 例题：随机和的均值与方差（复合 Poisson）

#ex("复合 Poisson：一天内的总理赔额")[
  某保险公司一天内收到的索赔件数 $N tilde.op "Pois"(lambda)$，第 $i$ 件的赔付额为 $X_i$，各 $X_i$ 独立同分布、与 $N$ 独立，$E[X_i] = mu$、$op("Var")(X_i) = sigma^2$。总赔付 $S = X_1 + dots + X_N$（约定 $N = 0$ 时 $S = 0$）。(a) 写出 $G_S$；(b) 求 $E[S]$ 与 $op("Var")(S)$。
  #cn[读题：$S$ 是随机和，$G_S = G_N compose G_X$。求矩时不必回到 PMF，直接对复合函数用链式法则即可。]
  #eng[
    (a) By 2.7.4 and $G_N (s) = e^(lambda (s-1))$,
    $ G_S (s) = G_N (G_X (s)) = e^(lambda (G_X (s) - 1)) . $
    (b) Differentiating with the chain rule, $G'_S (s) = lambda G'_X (s) e^(lambda (G_X (s) - 1))$, so at $s = 1$ (where $G_X (1) = 1$)
    $ E[S] = G'_S (1) = lambda G'_X (1) = lambda mu . $
    Differentiating once more, $G''_S (1) = lambda G''_X (1) + lambda^2 (G'_X (1))^2$. Since $G''_X (1) = E[X(X-1)] = sigma^2 + mu^2 - mu$,
    $ op("Var")(S) = G''_S (1) + G'_S (1) - (G'_S (1))^2 = lambda (sigma^2 + mu^2) . $
    This agrees with the general random-sum formula $op("Var")(S) = E[N] op("Var")(X) + op("Var")(N) (E[X])^2$.
  ]
  #cn[中文要点：随机和的两条结论要背——$E[S] = E[N] E[X]$、$op("Var")(S) = E[N] op("Var")(X) + op("Var")(N)(E[X])^2$。注意方差里 $mu^2$ 那一项来自"件数本身也在波动"，只有 $E[N] op("Var")(X)$ 是不够的。]
]

#useit[期末若出现"和"或"复合"的结构（一天内若干起索赔、$N$ 次试验的总和），先写 $G_S = G_N compose G_X$；若出现"每个个体独立分类"，先想稀疏化。这两条能把一道 15 分的题压缩成三行。]

== 2.8 作业原题精讲

=== 2.8.1 作业 1 · P1：用故事证明 Stirling 递推

#hwtag(1)
*题.* 设 $S (n, k)$ 为把 $n$ 个不同的人分成 $k$ 个非空组的方法数（组不标号）。用故事证明
#fx[$S (n+1, k) = S (n, k-1) + k S (n, k)$]

#cn[为什么考这个：故事证明是本章唯一"必须写文字"的题型，而"按一个特殊元素分类"是它最常用的套路。]

#eng[
  Consider $n+1$ people and single out one of them, say person $P$. Any partition of the $n+1$ people into $k$ nonempty groups falls into exactly one of two cases.
  *Case 1: $P$ is alone.* Then the remaining $n$ people must be partitioned into $k-1$ nonempty groups, which can be done in $S (n, k-1)$ ways.
  *Case 2: $P$ is not alone.* First partition the other $n$ people into $k$ nonempty groups ($S (n,k)$ ways), then insert $P$ into one of those $k$ groups ($k$ ways). This gives $k S (n,k)$ ways.
  The two cases are disjoint and exhaustive, so adding gives $S (n+1,k) = S (n,k-1) + k S (n,k)$.
]

#cn[中文要点：三类话必须出现——"single out one element"、"the two cases are disjoint and exhaustive"、"both count the same set"。少了最后一句，过程分要扣。]

=== 2.8.2 作业 3 · P3：条件独立 + Bayes（垃圾邮件）

#hwtag(3)
*题.* 一封邮件是垃圾邮件的先验概率为 $Pr(L) = 0.10$。对每个关键词 $M_j$，$Pr(M_j | L) = 0.90$、$Pr(M_j^c | L^c) = 0.90$，且*给定 $L$ 或 $L^c$ 时各关键词条件独立*。(a) 求 $Pr(L | M_1)$；(b) 求 $Pr(L | M_1 inter M_2)$ 与 $Pr(L | M_1 inter M_2^c)$；(c) 判断 $M_1, M_2$ 是否独立。

#eng[
  First note $Pr(M_j | L^c) = 1 - 0.90 = 0.10$ and $Pr(M_j^c | L) = 0.10$.
  (a) By the law of total probability, $Pr(M_1) = 0.90 times 0.10 + 0.10 times 0.90 = 0.18$, so
  $ Pr(L | M_1) = frac(0.90 times 0.10, 0.18) = 0.5 . $
  (b) Conditional independence lets us multiply. With $Pr(M_1 inter M_2 | L) = 0.9^2 = 0.81$ and $Pr(M_1 inter M_2 | L^c) = 0.1^2 = 0.01$,
  $ Pr(L | M_1 inter M_2) = frac(0.81 times 0.10, 0.81 times 0.10 + 0.01 times 0.90) = frac(0.081, 0.090) = 0.9 . $
  Similarly $Pr(M_1 inter M_2^c | L) = 0.9 times 0.1 = 0.09$ and $Pr(M_1 inter M_2^c | L^c) = 0.1 times 0.9 = 0.09$, so
  $ Pr(L | M_1 inter M_2^c) = frac(0.09 times 0.10, 0.09 times 0.10 + 0.09 times 0.90) = 0.1 . $
  (c) $Pr(M_1 inter M_2) = 0.081 + 0.009 = 0.09$, while $Pr(M_1) Pr(M_2) = 0.18^2 = 0.0324$. These differ, so $M_1$ and $M_2$ are not independent — they are only conditionally independent given $L$.
]

#cn[中文要点：(b) 的第二问是本题的精华——两条*方向相反*的证据互相抵消，后验回到先验 $0.10$；这说明"证据的独立性"才是信息量的来源。(c) 则说明条件独立会把边际相关性"造"出来（都指向 $L$，所以同向变动）。]

=== 2.8.3 作业 5 · P4：PMF / CDF / 截断

#hwtag(5)
*题.* 独立掷两枚公平六面骰，$U, V$ 为点数，$D = |U - V|$。(a) 求 $D$ 的 PMF；(b) 求 $F_D (t)$；(c) 令 $W = min(D, 2)$，求 $W$ 的 PMF。

#eng[
  There are $36$ equally likely ordered pairs $(U,V)$.
  (a) For $k = 0$ there are $6$ pairs with $U = V$. For $k >= 1$, $U - V = k$ has $6 - k$ pairs and $U - V = -k$ has $6 - k$ pairs, so the count is $c_k = 2 (6-k)$. Hence
  $ p_D = (frac(6,36), frac(10,36), frac(8,36), frac(6,36), frac(4,36), frac(2,36)) = (frac(1,6), frac(5,18), frac(2,9), frac(1,6), frac(1,9), frac(1,18)) $
  for $k = 0, dots, 5$, and $p_D (k) = 0$ otherwise. Check: $6 + 10 + 8 + 6 + 4 + 2 = 36$.
  (b) Cumulating,
  $ F_D (t) = cases(0 & t < 0, 1\/6 & 0 <= t < 1, 4\/9 & 1 <= t < 2, 2\/3 & 2 <= t < 3, 5\/6 & 3 <= t < 4, 17\/18 & 4 <= t < 5, 1 & t >= 5) $
  (c) $W$ takes values $0, 1, 2$ with $W = 2$ iff $D >= 2$, so
  $ Pr(W = 0) = frac(1,6), quad Pr(W = 1) = frac(5,18), quad Pr(W = 2) = frac(10,18) = frac(5,9). $
]

#cn[中文要点：三个动作——*数组合*（$36$ 个等可能结果是唯一概率空间）、*累加成阶梯*（跳点在 $0,1,dots,5$，每格右闭左开）、*截断*（把尾巴并到端点）。顺带 $E[D] = 35\/18 approx 1.944$，可用 $sum k p (k)$ 自查。]

== 2.9 本章易错点

+ *把 $Pr(A|B)$ 与 $Pr(B|A)$ 弄反。* 体检例子里前者 $0.99$、后者 $0.09$。判据：竖线左边是"要求的那个"，右边是"已知的"。
+ *条件独立当成独立用。* 题目没说 "conditionally independent given …" 就不能拆乘积；说了则*必须*拆，否则算不动。反过来，"边际独立"也推不出"条件独立"（Alice / Bob 电话）。
+ *计数四格表用错。* 出现"不放回"却用了 $n^k$；或"只关心各类几个"却用了有序公式。先问顺序、再问放回。
+ *$F_X (x)$ 是 $Pr(X <= x)$。* 求 $Pr(a < X <= b)$ 用 $F (b) - F (a)$；求 $Pr(X >= a)$ 是 $1 - F (a^-)$。离散型在跳点处最容易错一格。
+ *$E[g(X)] != g(E[X])$。* $E[X^2] >= (E[X])^2$ 恒成立，等号只在 $X$ 为常数时取到；用 LOTUS 时对 $g(x) p (x)$ 求和，不是对 $g (E[X])$ 求值。
+ *$op("Var")(X + Y) = op("Var")(X) + op("Var")(Y)$ 只在独立时成立。* 指示变量的和最常见：$X = sum I_i$ 时 $op("Var")(X) = E[X] + 2 sum_(i<j) Pr(A_i inter A_j) - (E[X])^2$，不能写成 $sum p_i (1-p_i)$（除非独立）。
+ *PGF 求方差漏项。* $op("Var") = G''(1) + G'(1) - (G'(1))^2$，中间那个 $+G'(1)$ 是 $E[X^2]$ 与 $E[X(X-1)]$ 的差，漏了就全错。
+ *"geom" 的两种定义。* 见 2.6.3 的警告：$q^k p$ 与 $q^(k-1) p$ 差 $1$，期望差 $1\/p$。

== 2.10 本章自测清单

能不打草稿、在 30 秒内答出每一条，本章就过了。

#chk[说出计数四格表的四个公式，并解释"无序有放回"为什么是 $binom(n+k-1,k)$。]
#chk[用故事证明写出 $n binom(n-1,k-1) = k binom(n,k)$，并说清"两边数的是同一个集合"。]
#chk[写出 LOTP、Bayes，并说明 Bayes 的分母为什么只是归一化常数。]
#chk[给定"患病率 $1\/1000$、灵敏度与特异度都是 $0.99$"，口算 $Pr(D|+) approx 9%$。]
#chk[举一个"条件独立但不独立"的例子和一个"独立但不条件独立"的例子。]
#chk[写出 $F_X$ 的四条性质，并说明 $Pr(a < X <= b)$ 怎么用 $F$ 表示。]
#chk[用 LOTUS 求 $E[X^2]$，并说明为什么不能先求 $E[X]$ 再平方。]
#chk[写出基本桥，并用指示变量推出"$n$ 对夫妻随机配对，期望有几对配成原配"（答案 $1$）。]
#chk[默写七个分布的 PMF、均值、方差（2.6 表），尤其 Geom 与 FS 的差别。]
#chk[说明几何分布无记忆性的两行证明，并指出为什么只有几何分布有。]
#chk[写出 $G'_X (1)$、$G''_X (1)$，并推出 $op("Var")(X)$ 的公式。]
#chk[解释"为什么 PGF 乘起来对应分布相加"，两个方向（指数 / 系数）都要说。]
#chk[写出随机和的 $G_S = G_N compose G_X$，并由此得到 $E[S] = E[N] E[X]$。]
#chk[说明 Poisson 稀疏化的结论，并指出它和 PGF 的哪一步有关。]

== 2.11 本章工具在后面四章的接口

前半学期的工具没有一个是"用完就扔"的：它们会以更强的形式在后面四章各出现一次。下表说明"现在背的东西以后用在哪"，也顺便解释为什么这一章值得花时间。

#block(width: 100%)[
  #set par(justify: false)
  #table(columns: (1.15fr, 2.65fr), inset: (x: 6pt, y: 4pt), 
    table.header([本章的], [后面怎么用]),
    [计数（四格表、故事证明）], [第 3 章联合分布数格子；第 4 章 Poisson 过程的区间计数；第 7 章 Bayes 后验的分母],
    [LOTP / Bayes / 条件独立], [第 3 章联合、边缘与条件 PMF；第 4 章连续型的 LOTP；第 5 章 $E[X | Y]$；第 7 章参数估计],
    [PMF / CDF / 期望 / LOTUS], [第 4 章把 PMF 换成 PDF、求和换成积分，LOTUS 变成 $integral g(x) f(x) dif x$],
    [指示变量与基本桥], [第 5 章 $E[X | Y]$ 的"分层平均"；第 6 章把和写成 $sum$ 再算方差；第 7 章估计量的无偏性],
    [PGF / MGF], [第 6 章用 MGF 的唯一性证明极限分布；第 9 章的 Chernoff 界用的是同一把锤子],
  )
]

== 2.12 三个可能被要求"证一下"的三行推导

期末偶尔会直接问"证明一下"，这三条是唯一值得背推导骨架的。

#block(width: 100%, fill: rgb("#F4F6F8"), inset: (x: 9pt, y: 7pt), radius: 2pt, stroke: (left: 2.5pt + accent))[
  *#1 全概率公式*：把 $A$ 沿划分切开，$A = union.big_i (A inter B_i)$，各块互不相交，所以概率直接相加：
  $ Pr(A) = sum_i Pr(A inter B_i) = sum_i Pr(A | B_i) Pr(B_i) . $

  *#2 方差公式*：$(X - mu)^2 = X^2 - 2 mu X + mu^2$，两边取期望并注意 $E[X] = mu$：
  $ op("Var")(X) = E[X^2] - 2 mu^2 + mu^2 = E[X^2] - (E[X])^2 . $

  *#3 PGF 的"和的相乘"*：若 $X, Y$ 独立，则 $E[s^(X+Y)] = E[s^X s^Y] = E[s^X] E[s^Y]$（最后一步用独立），即 $G_(X+Y) = G_X G_Y$。
]

== 2.13 考前十分钟：一张纸扫完

#block(width: 100%)[
  #set par(justify: false)
  #table(columns: (1.25fr, 2.55fr), inset: (x: 6pt, y: 3.5pt), 
    table.header([题目问的是], [第一反应]),
    [某个条件概率], [定义式；能画树就画树；对称性可以直接给答案],
    [某个无条件概率], [LOTP 按情况分块，或者数补事件],
    ["已知结果，反过来问原因"], [Bayes；分母一定归一化],
    [期望], [能拆成"个数"就拆指示变量；否则 LOTUS 或尾和],
    [方差], [$E[X^2] - (E[X])^2$；指示变量之和套二阶矩公式],
    [和的分布 / 随机和], [PGF 相乘，或者认出形状直接报],
    [PGF 求矩], [在 $s = 1$ 处求导：$G'_X (1)$ 给均值，$G''_X (1)$ 给 $E[X(X-1)]$],
  )
]

== 2.14 术语表

#block(width: 100%)[
  #set text(size: 8.8pt)
  #set table(inset: (x: 4pt, y: 3pt))
  #table(
    columns: (auto, auto, 1fr),
    align: (left, left, left),
    [*中文*], [*English*], [*一句话提醒*],
    [计数], [counting], [先问顺序、再问放回，四格表定位],
    [故事证明], [story proof], [构造一个集合，两种数法；必须写出"数的是同一个东西"],
    [排列 / 组合], [permutation / combination], [$n! \/(n-k)!$ 与 $binom(n,k)$，前者有序],
    [条件概率], [conditional probability], [换样本空间：除以 $Pr(B)$],
    [全概率公式], [law of total probability], [找划分 → 算权重 × 条件概率 → 相加],
    [划分], [partition], [互不相交、并起来是全集，LOTP 的前提],
    [贝叶斯公式], [Bayes' rule], [先验 × 似然 $\/$ 归一化；分母是归一化常数],
    [先验 / 似然 / 后验], [prior / likelihood / posterior], [看到证据前 / 假设下证据多易出现 / 看到后],
    [条件独立], [conditional independence], [给定 $C$ 才成立；与独立互不蕴含],
    [概率质量函数], [PMF], [点概率，和为 1],
    [累积分布函数], [CDF], [$Pr(X <= x)$，阶梯、右连续],
    [期望], [expectation], [加权平均；线性性不需独立],
    [方差 / 标准差], [variance / standard deviation], [$E[X^2] - (E[X])^2$；开方是 SD],
    [指示变量], [indicator variable], [0/1 变量，$I_A I_B = I_(A inter B)$],
    [基本桥], [fundamental bridge], [$E[I_A] = Pr(A)$，把期望换成概率],
    [生成函数], [generating function], [系数打包成函数，可反演],
    [概率生成函数], [probability generating function], [$G_X (s) = E[s^X]$，$|s| <= 1$ 必收敛],
    [阶乘矩], [factorial moment], [$G^((r)) (1) = E[X (X-1) dots.c]$],
    [卷积], [convolution], [$p_(X+Y) (n) = sum_k p_X (k) p_Y (n-k)$，PGF 下变成相乘],
    [随机和], [random sum], [$S = X_1 + dots + X_N$，$G_S = G_N compose G_X$],
    [矩母函数], [moment generating function], [$M_X (t) = G_X (e^t)$，连续型也能用],
    [无记忆性], [memorylessness], [几何 / 指数独有],
    [稀有事件], [rare event], [Poisson 的直觉来源，"平均 $lambda$ 次"],
    [有放回 / 无放回], [with / without replacement], [决定四格表用哪一格；无放回先想对称性],
    [对称性], [symmetry], [抽签、随机配对时一句话出答案],
    [容斥原理], [inclusion--exclusion], ["至少一个"先补事件，或相加再减重叠],
    [尾和公式], [tail-sum formula], [$E[X] = sum_(n >= 0) Pr(X > n)$，非负整数专用],
    [二阶矩公式], [second moment formula], [指示变量求方差那一条，比独立时的公式多一个$2 sum Pr(A_i inter A_j)$],
    [归一化常数], [normalizing constant], [让 PMF 求和等于 1 的那个倍数，Q3 第一步就求它],
    [支撑], [support], [随机变量取哪些值，从 $p(x,y)$ 一眼看出来],
    [独立同分布], [i.i.d.], [默认前提，题干给了才能用],
    [稀疏化], [thinning], [Poisson 按概率 $p$ 分家后仍是 Poisson],
    [Jensen 不等式], [Jensen's inequality], [凸 $g$ 有 $E[g(X)] >= g(E[X])$，解释 $E[X^2] >= (E X)^2$],
  )
]

#v(0.2em)
#text(size: 8.8pt, fill: gray)[
  *来源：* Lecture 1（计数与故事证明）、Lecture 2（条件概率、LOTP、Bayes、条件独立）、Lecture 3（PMF、CDF、七种离散分布）、Lecture 4（期望、LOTUS、方差、指示变量、PGF）；作业 1 P1、作业 3 P3、作业 5 P4、作业 7 P2 与 P5；2023 期末 Q3、Q5、Q9 的关联点。
]
