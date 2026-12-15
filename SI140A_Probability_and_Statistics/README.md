# SI140A · Probability and Statistics for EECS

ShanghaiTech · 2026 Fall · Wen Dingzhu / Wu Youlong

## Files

| File | Pages | What it is |
|---|---|---|
| [`SI140A_Probability_and_Statistics_Final_Review.pdf`](SI140A_Probability_and_Statistics_Final_Review.pdf) | 146 | Full review pack: Chinese explanations, exam-ready English solutions, the 2023 final solved in full, a mock final, a formula card and a Bilibili video map |
| [`SI140A_Formula_Sheet_A4_Double_Sided.pdf`](SI140A_Formula_Sheet_A4_Double_Sided.pdf) | 2 | Two-sided A4 formula sheet, pure black and white, print-ready |
| [`src/`](src) | — | Typst sources (`main.typ`, `ch0–ch10.typ`, `template.typ`, `fig/`) |

## Exam format (as of 2026 Fall)

- Closed book, on paper: 180 minutes, nine problems, 100 points.
- Questions are in English and so are the answers you hand in.
- The paper only prints the Bayes / total-probability formulas — **no table** of PMFs, PDFs, means or variances for the standard distributions.

## Rebuild

```bash
cd src
typst compile main.typ ../SI140A_Probability_and_Statistics_Final_Review.pdf
typst compile cheatsheet.typ ../SI140A_Formula_Sheet_A4_Double_Sided.pdf
```

Requires Typst ≥ 0.13 (tested on 0.15.1). Fonts: `Helvetica Neue` + `Hiragino Sans GB` (macOS); on Linux replace them in `template.typ` with `DejaVu Sans` + `Noto Sans CJK SC`.

## Scope

Probability & counting · conditional probability · discrete & continuous random variables · expectation & variance · joint distributions & transformations · conditional expectation · inequalities & Monte Carlo · statistical inference · Markov chains.

Content is based on the course slides (L1–L8), Homework 1–12 and the 2023 Spring final exam. Updated 2026-12-15 to cover Homework 11–12 (conditional PMF from convolution, entropy via Jensen, acceptance–rejection, Monte Carlo variance, importance sampling, Markov/Chebyshev/Hoeffding comparison, lower-tail Chernoff, first-step analysis, Adam/Eve mixture). It is **not** official material; the exam scope of any given year is decided by the instructor.
