#import "template.typ": *

= 第 9 章 2023 期末真题全解（9 题）

#block(width: 100%, fill: bg-blue, radius: 4pt, inset: 12pt, stroke: 0.8pt + rgb("#BBD4EA"))[
  *本章一句话*：把 2023 Spring 那张卷子拆成 9 个"套路"，每个套路都写成"读题 → 思路 → 英文解答 → 易错"四段。
  这 9 道题覆盖了期末 90% 的题型，*做完这一章，等于把考场提前走了一遍*。
]

#v(0.3em)
#tip[
  *用法*：先盖住解答自己做（每题限时：5 分题 8 分钟、10 分题 15 分钟、20 分题 30 分钟），
  再对照英文解答改。英文解答就是考场上要写的版本，可以背句型，但不要背数字。
]

== 9.1 Q1（5 分）贝叶斯 vs 频率派，共轭先验为什么重要

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *(a)* Compare Bayesian and classical (frequentist) statistical inference: give advantages and disadvantages of each.
  #linebreak()
  *(b)* Explain why conjugate priors are important in Bayesian inference.
]

*考什么*：第 7 章的概念题。这种题不考计算，考"你能不能用人话讲清两种学派的差别"。5 分，写 6–8 行就够。

#eng[
  *(a)* In *classical (frequentist)* inference, the parameter $theta$ is a fixed unknown constant, and probability
  statements refer to the long-run behavior of the data over repeated samples. Its advantages are objectivity
  (no prior is required), guaranteed frequency properties such as the coverage of confidence intervals and the
  Type I error rate of tests, and well-developed large-sample theory. Its disadvantages are that one cannot
  assign a probability to a hypothesis or to "$theta in [a,b]$", and that $p$-values and confidence intervals are
  notoriously misread.

  In *Bayesian* inference, $theta$ is a random variable with a prior distribution, and we update it with the data
  to obtain the posterior. Its advantages are that prior knowledge is incorporated explicitly, that the posterior
  answers exactly the question we care about (e.g. $Pr(theta > 0 | "data")$), and that decisions follow from a
  coherent expected-utility framework. Its disadvantages are that the prior is subjective and the conclusion may
  be sensitive to it, and that with little data a badly chosen prior can dominate the posterior.

  *(b)* A prior is *conjugate* to a likelihood if the posterior belongs to the same family as the prior. This matters
  for three reasons: the posterior has a closed form, so no numerical integration is needed; the prior's
  hyperparameters have a clear interpretation (as pseudo-counts or pseudo-observations), which makes it easy to
  elicit; and the update can be applied sequentially, one observation at a time, so the posterior after $n$ data
  points can be computed by repeated small updates. Examples are Beta–Bernoulli, Gamma–Poisson and Normal–Normal.
]

#cn[
  *易错*：不要写"贝叶斯更准"。两者没有谁更准，只有"假设不同、回答的问题不同"。
  共轭先验答"闭式解 + 可解释 + 可序列更新"三点即可拿满分。
]

== 9.2 Q2（10 分）二维连续：求常数与条件概率

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $(X,Y)$ have joint PDF $f(x,y) = c x^2 y$ for $0 <= y <= x <= 1$, and $0$ otherwise.
  #linebreak()
  *(a)* Find $c$. #h(1em) *(b)* Find $Pr(Y <= X\/4 | Y <= X\/2)$.
]

*考什么*：第 4 章的"区域积分三步法"（第 1 章 1.5.4 节）。区域是三角形 $0 <= y <= x <= 1$，竖切最省事。

#eng[
  *(a)* Since $integral_(-infinity)^infinity integral_(-infinity)^infinity f(x,y) dif y dif x = 1$ and the density is
  positive only on $0 <= y <= x <= 1$,
  $ 1 = c integral_0^1 integral_0^x x^2 y dif y dif x = c integral_0^1 x^2 dot x^2/2 dif x = c/2 dot 1/5 = c/10$,
  hence $c = 10$.

  *(b)* Because ${Y <= X\/4} subset {Y <= X\/2}$, we have
  $ Pr(Y <= X\/4 | Y <= X\/2) = (Pr(Y <= X\/4)) / (Pr(Y <= X\/2)). $
  For any $k > 0$,
  $ Pr(Y <= X\/k) = integral_0^1 integral_0^(x\/k) 10 x^2 y dif y dif x = integral_0^1 10 x^2 dot (x^2\/(2k^2)) dif x = 5/k^2 dot 1/5 = 1/k^2. $
  Therefore the answer is $(1\/16)\/(1\/4) = 1\/4$.
]

#cn[
  *易错 1*：把 $Pr(Y <= X\/4 | Y <= X\/2)$ 写成 $Pr(Y <= X\/4) Pr(Y <= X\/2)$——条件概率不是乘积。
  *易错 2*：忘了先判断"$Y <= X\/4$ 蕴含 $Y <= X\/2$"，于是去算 $Pr(Y <= X\/4, Y <= X\/2)$ 的交集。
  *秒杀技巧*：这一类题常常能化成 $Pr(Y <= X\/k) = 1\/k^2$ 这种"只依赖 $k$"的形式，先算通式再代 $k=4,2$。
]

== 9.3 Q3（15 分）二维离散：边缘、独立、条件期望、条件方差

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $p(x,y) = (1\/6) 2^(-min(x,y))$ for integers $x,y >= 0$ with $|x-y| <= 1$, and 0 otherwise.
  #linebreak()
  *(a)* Find the marginal PMFs. Are $X$ and $Y$ independent? #h(0.6em)
  *(b)* Find $Pr(X = Y)$. #h(0.6em)
  *(c)* Find $E[X | Y = 2]$. #h(0.6em)
  *(d)* Find $"Var"(X | Y = 2)$.
]

*考什么*：把一个"看起来怪怪的"联合 PMF 拆成条件分布。关键是：*固定 $Y=2$ 后，$X$ 只能取 1、2、3*。

#eng[
  *(a)* Fix $x = 0$: the only possible $y$ are $0$ and $1$, and both give $min(0,y) = 0$, so
  $p_X (0) = (1\/6)(1+1) = 1\/3$. For $x >= 1$, the possible $y$ are $x-1, x, x+1$, hence
  $ p_X (x) = 1/6 (2^(-(x-1)) + 2^(-x) + 2^(-x)) = 1/6 dot 4 dot 2^(-x) = 2/3 dot 2^(-x). $
  By symmetry $p_Y = p_X$. Since (for example) $p(0,0) = 1\/6$ while $p_X (0) p_Y (0) = 1\/9$,
  $X$ and $Y$ are *not* independent.

  *(b)* $Pr(X = Y) = sum_(x=0)^infinity p(x,x) = 1/6 sum_(x=0)^infinity 2^(-x) = 1/6 dot 2 = 1/3$.

  *(c)* Given $Y = 2$, the support of $X$ is ${1,2,3}$, with joint masses
  $p(1,2) = 1/12$, $p(2,2) = 1/24$, $p(3,2) = 1/24$, whose sum is $1\/6 = p_Y (2)$.
  Hence
  $ p_(X|Y)(1|2) = 1/2, quad p_(X|Y)(2|2) = 1/4, quad p_(X|Y)(3|2) = 1/4, $
  and $E[X|Y=2] = 1 dot 1/2 + 2 dot 1/4 + 3 dot 1/4 = 7/4$.

  *(d)* $E[X^2 | Y=2] = 1 dot 1/2 + 4 dot 1/4 + 9 dot 1/4 = 15/4$, so
  $"Var"(X|Y=2) = 15/4 - (7/4)^2 = 60/16 - 49/16 = 11/16$.
]

#cn[
  *易错*：算 $p_X (0)$ 时漏掉 $y=1$（以为 $x=0$ 只能配 $y=0$）。$|x-y| <= 1$ 意味着 $y$ 可以去 $x+1$。
  *检查*：$sum_x p_X (x) = 1/3 + (2\/3) sum_(x>=1) 2^(-x) = 1/3 + 2/3 = 1$。边际算完一定验归一化。
]

== 9.4 Q4（20 分）二元正态：构造、相关系数、条件分布

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $Z_1, Z_2$ be iid $N(0,1)$ and define
  $ X = sigma_X Z_1 + mu_X, quad Y = sigma_Y (rho Z_1 + sqrt(1-rho^2) Z_2) + mu_Y, $
  with $sigma_X, sigma_Y > 0$ and $-1 < rho < 1$.
  #linebreak()
  *(a)* Show that $(X,Y)$ is bivariate normal. #h(0.6em)
  *(b)* Find $E[Y|X=x]$ and $"Var"(Y|X=x)$.
]

#cn[注：原卷此题的四个小问在流传版本中略有出入，本册按"证明二元正态 → 写联合 PDF → 条件均值 → 条件方差"四步给出完整答案；考场上按题目实际小问截取。]

#eng[
  *(a)* The vector $(Z_1, Z_2)$ is jointly normal (independent normals are jointly normal), and $(X,Y)$ is obtained
  from it by the affine map
  $ vec(X, Y) = mat(sigma_X, 0; sigma_Y rho, sigma_Y sqrt(1-rho^2)) vec(Z_1, Z_2) + vec(mu_X, mu_Y). $
  An affine transformation of a jointly normal vector is jointly normal, so $(X,Y)$ is bivariate normal. Its
  parameters are
  $ E[X] = mu_X, quad E[Y] = mu_Y, quad "Var"(X) = sigma_X^2, quad "Var"(Y) = sigma_Y^2 (rho^2 + 1 - rho^2) = sigma_Y^2, $
  and $"Cov"(X,Y) = sigma_X sigma_Y rho$, so $"Corr"(X,Y) = rho$. Hence $(X,Y) tilde N_2 (mu, Sigma)$ with
  $Sigma = mat(sigma_X^2, rho sigma_X sigma_Y; rho sigma_X sigma_Y, sigma_Y^2)$.

  *(b)* For a bivariate normal vector,
  $ E[Y|X=x] = mu_Y + rho sigma_Y/sigma_X (x - mu_X), quad "Var"(Y|X=x) = sigma_Y^2 (1 - rho^2). $
  (This follows from the conditional density formula, or from the fact that
  $Y - mu_Y - rho sigma_Y/sigma_X (X - mu_X)$ is normal, has mean 0 and is uncorrelated with $X$, hence independent of $X$.)
]

#cn[
  *这一题的真正考点*：你能不能识别出"$rho Z_1 + sqrt(1-rho^2) Z_2$ 是标准正态，且与 $Z_1$ 相关系数恰为 $rho$"。
  $E[Y|X]$ 的公式要背，但考试更常让你*现场推*：写 $Y = mu_Y + rho sigma_Y/sigma_X (X-mu_X) + "残差"$，验证残差与 $X$ 不相关。
  *联合 PDF*（若考）：$f(x,y) = 1/(2 pi sigma_X sigma_Y sqrt(1-rho^2)) "exp"(-Q\/2)$，
  其中 $Q = 1/(1-rho^2)[((x-mu_X)\/sigma_X)^2 - 2 rho ((x-mu_X)\/sigma_X)((y-mu_Y)\/sigma_Y) + ((y-mu_Y)\/sigma_Y)^2]$。
]

== 9.5 Q5（10 分）正态-正态共轭：后验、MAP、MMSE

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $X tilde N(mu, tau^2)$ and, given $X = x$, let $Y_1, dots, Y_n$ be iid $N(x, sigma^2)$.
  #linebreak()
  *(a)* Find the posterior density of $X$ given $Y_1 = y_1, dots, Y_n = y_n$.
  #linebreak()
  *(b)* Find the MAP estimate and the MMSE estimate of $X$.
]

*考什么*：第 7 章的 Normal–Normal 共轭 + 第 5 章的 MMSE。*"后验是正态，所以 MAP = 均值 = MMSE"* 这一句是本题的灵魂。

#eng[
  *(a)* The posterior density is proportional to prior times likelihood:
  $ f(x | y_1, dots, y_n) prop "exp"(-(x-mu)^2/(2 tau^2)) product_(i=1)^n "exp"(-(y_i - x)^2/(2 sigma^2)). $
  Expanding the exponent, the coefficient of $x^2$ is $-1/2 (1\/tau^2 + n\/sigma^2)$ and the coefficient of $x$ is
  $mu\/tau^2 + (sum_i y_i)\/sigma^2$. Completing the square gives
  $ X | Y_1, dots, Y_n tilde N(mu_n, tau_n^2), quad tau_n^2 = 1/(1\/tau^2 + n\/sigma^2), quad
    mu_n = tau_n^2 (mu\/tau^2 + (n macron(y))\/sigma^2) $,
  where $macron(y) = 1/n sum_i y_i$. Equivalently,
  $ mu_n = (mu\/tau^2 + n macron(y)\/sigma^2)/(1\/tau^2 + n\/sigma^2), $
  a precision-weighted average of the prior mean and the sample mean.

  *(b)* The posterior is normal and unimodal, so the MAP estimate equals the posterior mean:
  $hat(x)_"MAP" = mu_n$. The MMSE estimate is the conditional mean, which is also $mu_n$:
  $hat(x)_"MMSE" = E[X|Y_1, dots, Y_n] = mu_n$. As $n -> infinity$, $mu_n -> macron(y)$ and
  $tau_n^2 -> 0$: the data dominate the prior.
]

#cn[
  *易错*：把后验方差写成 $sigma^2\/n$（那是给定 $X$ 时 $macron(Y)$ 的方差）。后验方差一定*小于*先验方差和 $sigma^2\/n$ 两者。
  *记法*：精度（precision）相加：$1\/tau_n^2 = 1\/tau^2 + n\/sigma^2$。这是贝叶斯更新最省事的写法。
]

== 9.6 Q6（10 分）指数分布：无记忆与最小值

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $X_1, X_2, X_3$ be independent with $X_i tilde "Expo"(lambda_i)$.
  #linebreak()
  *(a)* Find $E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3]$.
  #linebreak()
  *(b)* Find $Pr(X_1 = min{X_1, X_2, X_3})$.
]

#eng[
  *(a)* By memorylessness of the exponential distribution, for $a > 0$,
  $E[X_i | X_i > a] = a + E[X_i] = a + 1/lambda_i$. By linearity of conditional expectation and independence,
  $ E[X_1 + X_2 + X_3 | X_1 > 1, X_2 > 2, X_3 > 3] = (1 + 1/lambda_1) + (2 + 1/lambda_2) + (3 + 1/lambda_3) = 6 + sum_(i=1)^3 1/lambda_i. $

  *(b)* Condition on $X_1 = x$. Then
  $ Pr(X_1 = min | X_1 = x) = Pr(X_2 > x) Pr(X_3 > x) = e^(-lambda_2 x) e^(-lambda_3 x) = e^(-(lambda_2+lambda_3)x). $
  Averaging over $X_1 tilde "Expo"(lambda_1)$,
  $ Pr(X_1 = min) = integral_0^infinity lambda_1 e^(-lambda_1 x) e^(-(lambda_2+lambda_3)x) dif x = lambda_1/(lambda_1 + lambda_2 + lambda_3). $
]

#cn[
  *直觉*：三个"指数时钟"同时开始走，第一个响的是谁，概率正比于各自的速率——这就是"竞争风险"模型。
  *易错*：$min$ 的分布是 $"Expo"(sum lambda_i)$，但 $E[min] = 1\/(sum lambda_i)$，别和 $sum E[X_i]$ 混。
  *延伸*：$P(X_1 = min)$ 与 $lambda$ 的大小关系要看清；若问"$X_1$ 最小且 $X_1 > t$"，先条件化再乘 $e^(-(sum lambda) t)$。
]

== 9.7 Q7（10 分）条件期望：$E[X | X+Y]$ 与 $E[X^2 | X+Y]$

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $X, Y$ be iid $"Expo"(lambda)$. Find $E[X | X+Y]$ and $E[X^2 | X+Y]$.
]

*考什么*：第 5 章的两个核心动作——*对称性*与*条件密度*。这题 10 分，两个小问各 5 分。

#eng[
  *Symmetry.* Since $X$ and $Y$ are iid, the conditional distribution of $X$ given $X+Y=s$ is the same as that of
  $Y$ given $X+Y=s$. Hence $E[X|X+Y] = E[Y|X+Y]$, and adding the two gives
  $ 2 E[X|X+Y] = E[X+Y|X+Y] = X+Y, $ so $E[X|X+Y] = (X+Y)/2$.

  *Conditional density.* For $0 < x < s$,
  $ f_(X|X+Y)(x|s) = (f_X (x) f_Y (s-x))/(f_(X+Y)(s)) = (lambda^2 e^(-lambda x) e^(-lambda (s-x)))/(lambda^2 s e^(-lambda s)) = 1/s, $
  where we used $X+Y tilde "Gamma"(2, lambda)$ with density $lambda^2 s e^(-lambda s)$.
  Thus $X | X+Y = s tilde "Unif"(0,s)$, and
  $ E[X^2 | X+Y = s] = integral_0^s x^2 dot 1/s dif x = s^2/3. $
  Therefore $E[X^2 | X+Y] = (X+Y)^2/3$.
]

#cn[
  *易错*：以为 $E[X^2|X+Y] = (E[X|X+Y])^2$。条件期望的平方 ≠ 平方的条件期望（中间差一个条件方差）。
  *顺带*：$"Var"(X|X+Y) = (X+Y)^2/3 - (X+Y)^2/4 = (X+Y)^2/12$，这是"条件均匀"的标准结论。
  *推广*：$n$ 个 iid 指数变量，给定和 $S$，$(X_1, dots, X_n)$ 在单纯形上均匀，$E[X_1|S] = S\/n$。
]

== 9.8 Q8（10 分）置信区间：Hoeffding 界与样本量

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  Let $X_1, dots, X_N$ be iid Bernoulli$(p)$. Construct a $1-delta$ confidence interval for $p$ using Hoeffding's
  inequality, and discuss how $delta$ and $N$ affect the interval.
]

#eng[
  Let $hat(p) = (1\/N) sum_(i=1)^N X_i$. Hoeffding's inequality gives, for any $epsilon > 0$,
  $ Pr(|hat(p) - p| >= epsilon) <= 2 e^(-2 N epsilon^2). $
  Setting the right-hand side equal to $delta$ and solving for $epsilon$,
  $ epsilon = sqrt(ln(2\/delta)/(2N)). $
  Hence $[hat(p) - epsilon, hat(p) + epsilon]$ is a $1-delta$ confidence interval for $p$.

  *Effect of the parameters.* The interval width $2 epsilon = 2 sqrt(ln(2\/delta)\/(2N))$ increases as $delta$
  decreases (higher confidence requires a wider interval), decreases as $1\/sqrt(N)$ as $N$ grows (four times the
  data halves the width), and is *conservative*: it does not use the fact that the variance of a Bernoulli is
  $p(1-p) <= 1\/4$. Inverting the same inequality, to guarantee width at most $2 epsilon$ one needs
  $N >= ln(2\/delta)\/(2 epsilon^2)$.
]

#cn[
  *易错 1*：把结论写成"$p$ 有 $1-delta$ 的概率落在区间内"。频率派只能说"重复抽样时，约 $1-delta$ 比例的区间会覆盖 $p$"。
  *易错 2*：忘记 $2$（双边）。Hoeffding 的双边界是 $2 e^(-2 N epsilon^2)$，单边是 $e^(-2 N epsilon^2)$。
  *加分*：提一句"用 CLT 可得更窄的 Wald 区间 $hat(p) +- z_(delta\/2) sqrt(hat(p)(1-hat(p))\/N)$，但 $N$ 小时覆盖不准"。
]

== 9.9 Q9（10 分）两个不等式：Chernoff 尾界与 Cantelli 双边界

#block(fill: bg-warm, radius: 3pt, inset: 9pt, stroke: 0.6pt + rgb("#E8C9A0"))[
  *(a)* Let $X tilde "Pois"(lambda)$. Show that for $a > 0$,
  $ Pr(X >= a) <= e^(-lambda) (e lambda)^a / a^a. $
  #linebreak()
  *(b)* Let $X$ have mean $mu$ and variance $sigma^2$. Show that for $a > 0$,
  $ Pr(|X - mu| >= a) <= (2 sigma^2)/(sigma^2 + a^2). $
]

#eng[
  *(a)* For any $t > 0$, Markov's inequality applied to $e^(t X)$ gives
  $ Pr(X >= a) = Pr(e^(t X) >= e^(t a)) <= e^(-t a) E[e^(t X)] = e^(-t a) "exp"(lambda (e^t - 1)), $
  since the MGF of $"Pois"(lambda)$ is $"exp"(lambda (e^t - 1))$. Minimizing the exponent
  $g(t) = lambda (e^t - 1) - t a$ over $t > 0$: $g'(t) = lambda e^t - a = 0$ gives $e^t = a\/lambda$, and
  $ g(t^*)= lambda (a/lambda - 1) - a ln(a/lambda) = a - lambda - a ln(a/lambda). $
  Exponentiating, $Pr(X >= a) <= "exp"(a - lambda) (lambda\/a)^a = e^(-lambda)(e lambda)^a \/ a^a$.

  *(b)* We first prove the one-sided Cantelli inequality. For any $t > 0$, Markov applied to $(X - mu + t)^2$ gives
  $ Pr(X - mu >= a) = Pr(X - mu + t >= a + t) <= ((sigma^2 + t^2))/((a+t)^2). $
  The right-hand side is minimized at $t = sigma^2\/a$, giving $sigma^2\/(sigma^2 + a^2)$. Applying the same bound to
  $-(X - mu)$ and using the union bound,
  $ Pr(|X-mu| >= a) <= Pr(X - mu >= a) + Pr(mu - X >= a) <= (2 sigma^2)/(sigma^2 + a^2). $
]

#cn[
  *(a) 的三个检查点*：MGF 写对（$lambda(e^t-1)$，不是 $e^(lambda t)$）；求导得 $e^t = a\/lambda$；
  最后化成 $e^(-lambda)(e lambda\/a)^a$。若 $a <= lambda$，这个界大于 1，没有信息量，属于正常现象。
  *(b) 的关键*：这是 *Cantelli* 不等式（单边 Chebyshev 的加强版），不是普通 Chebyshev。
  直接套 Chebyshev 只能得到 $sigma^2\/a^2$，得不到分母带 $sigma^2 + a^2$ 的形式，会丢分。
]

#text(size: 8.5pt, fill: gray)[来源：2023 Spring 期末真题（全 9 题）、Lecture L5–L8、Homework 9–10、Blitzstein & Hwang Ch.2–Ch.13]
