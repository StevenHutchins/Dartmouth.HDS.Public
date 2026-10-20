## Week 1 Lecture Notes - Foundational Discrete Distributions

These are my notes from HSE 712: Foundations of Biostatistics. Week 1 was designed to provide an introduction to foundational discrete distributions.

## Key Concepts

| # | Concept | Description | Example |
|---|---------|-------------|---------|
| 01 | Random variables | A random variable is a number whose value comes from a random process, such as a random sample or experiment. Its exact value isn't known until we observe it. Before then, we can only describe the range of values it might take and how likely each one is. | Suppose we pick an adult at random from a community and measure their systolic blood pressure, calling it X. Before we take the measurement, we can't know what X will be, because it depends on who happens to be chosen. That's what makes X a random variable. Once we measure, say, 128 mmHg, that number is an observed value of X. |
| 02 | Parameter vs statistic | A parameter is a fixed number that describes a whole population, such as the true average. It's usually unknown, because we can't measure everyone. A statistic is a number calculated from a sample, and we use it to estimate the parameter. Parameters are fixed but unknown. Statistics are known, but they vary from one sample to the next. A handy memory aid is that parameters go with populations and statistics go with samples (P with P, S with S). | The true average A1c of every adult in Indiana is a parameter. Testing millions of people isn't practical, so instead we randomly test 500 adults and calculate their average A1c, which is a statistic. We use that statistic to estimate the parameter, knowing it will rarely match the true value exactly. Common pairs of a parameter and its matching statistic are the population mean, μ ("mu"), and the sample mean, x̄ ("x-bar"); the population standard deviation, σ ("sigma"), and the sample standard deviation, s; and the true regression slope, β ("beta"), and the estimated slope, β̂ ("beta-hat"). |
| 03 | Independent and identically distributed (iid) | Many statistical methods assume that the observations in a sample are "iid." Independent means that knowing one value tells you nothing about any other, so no observation affects another. Identically distributed means that every observation comes from the same underlying probability distribution, so they all share the same average, spread, and shape. In short, each observation is a separate, fair draw from the same source. | Flipping a fair coin 20 times gives iid results. The flips are independent because one flip doesn't change the next. They're identically distributed because every flip has the same 50% chance of heads. |
| 04 | Categorical variables | Categorical variables put each observation into a group, or category, instead of measuring an amount. They come in two types. Nominal variables have categories with no natural order. Ordinal variables have categories with a meaningful order, but the gaps between them aren't necessarily equal. | Nominal: blood type (A, B, AB, O). Each type is a separate group, and none ranks above another. Ordinal: highest level of education (high school, some college, bachelor's, graduate, doctoral). The levels go in a clear order, but the step from high school to some college isn't the same size as the step from a bachelor's to a doctorate. |
| 05 | Numeric variables | Numeric variables are either discrete or continuous. A discrete variable takes only separate, countable values, usually whole numbers such as counts. A continuous variable can take any value within a range, including fractions and decimals. Continuous variables are further split into two scales, depending on what zero means. On an interval scale, the gaps between values are equal, but zero is an arbitrary reference point rather than "none," so ratios don't make sense. On a ratio scale, the gaps are also equal, and zero is a true zero meaning none of the thing being measured, so ratios do make sense. | Discrete: the number of ER visits a patient has had. A patient can have 3 visits, but not 2.5. Continuous: a patient's weight measured on a scale, such as 150.37 lbs. Interval: temperature in degrees Fahrenheit. 0°F doesn't mean "no temperature," and 80°F isn't twice as hot as 40°F. Ratio: weight. 0 lbs means no weight at all, and 200 lbs is truly twice as heavy as 100 lbs. |
| 06 | Measures of center |  |  |
| 07 | Measures of spread |  |  |

## Binomial Quick Reference

**Setup:** $n$ trials (for example, patients called),
each a success with chance $p$.
$X$ is the number of successes.

### The formula (PMF)

The **probability mass function (PMF)** gives the
chance of *exactly* $k$ successes:

$$P(X = k) = \binom{n}{k} p^{k} (1-p)^{n-k}$$

| Piece | Meaning |
|-------|---------|
| $\binom{n}{k}$ | "n choose k": ways to pick which trials succeed |
| $p^{k}$ | chance that all $k$ successes happen |
| $(1-p)^{n-k}$ | chance that the other $n-k$ trials fail |

### Translating the question

| The problem says | Counts | Math | R code |
|------------------|--------|------|--------|
| exactly 4 | 4 | $P(X = 4)$ | `dbinom(4, n, p)` |
| at most 4 | 0 to 4 | $P(X \le 4)$ | `pbinom(4, n, p)` |
| fewer than 4 | 0 to 3 | $P(X < 4)$ | `pbinom(3, n, p)` |
| at least 4 | 4 to n | $P(X \ge 4)$ | `1 - pbinom(3, n, p)` |
| more than 4 | 5 to n | $P(X > 4)$ | `1 - pbinom(4, n, p)` |
| 4 to 7, inclusive | 4 to 7 | $P(4 \le X \le 7)$ | `pbinom(7, n, p) - pbinom(3, n, p)` |

**Minus-one rule:** `pbinom(q, ...)` means "q or fewer."
When the question keeps the lower number in (at least 4,
or 4 to 7), the part you subtract stops one below it (3).

### R functions

| Code | Gives you |
|------|-----------|
| `dbinom(x, size, prob)` | exactly x (the PMF) |
| `pbinom(q, size, prob)` | q or fewer (**cumulative probability**) |
| `1 - pbinom(q, size, prob)` | more than q (**complement rule**) |
| `sum(dbinom(0:3, size, prob))` | same as `pbinom(3, ...)` |
| `round(value, 3)` | rounds to 3 decimal places |

`size` is $n$, the number of trials.
`prob` is $p$, the chance of success on each trial.

### LaTeX cheat sheet

| Type this | Renders as | Meaning |
|-----------|------------|---------|
| `\sum_{k=0}^{3}` | $\sum_{k=0}^{3}$ | **sigma**: add up, from 0 to 3 |
| `\binom{n}{k}` | $\binom{n}{k}$ | "n choose k" |
| `p^{n-k}` | $p^{n-k}$ | exponent (braces for 2+ characters) |
| `\le` and `\ge` | $\le$ and $\ge$ | at most and at least |
| `;` and `\ ` | | separator and small space |
| `$...$` | | math inside a sentence |
| `$$...$$` | | math on its own centered line |

### Worked example

**Question:** You call 10 patients, and each shows up
with a 25% chance. What's the chance 2 or fewer show up?

$$P(X \le 2;\ n = 10,\ p = 0.25) = \sum_{k=0}^{2}\binom{10}{k}(0.25)^{k}(0.75)^{10-k}$$

```r
pbinom(q = 2, size = 10, prob = 0.25)  # 0.526
```

#### Solving it by hand

Each row: (ways it can happen) × (chance of the shows)
× (chance of the no-shows). Do one row per number of
successes (0, 1, 2), then add the rows.

**Step 1: Ways it can happen.** A **combination**,
"10 choose k," counts the groups of patients who could show.

$$\binom{n}{k} = \frac{n!}{k!\,(n-k)!}$$

A **factorial** (!) means multiply down to 1,
for example $4! = 4 \times 3 \times 2 \times 1 = 24$.
By definition, $0! = 1$.

**Step 2: Chance the successes happen.** $(0.25)^{k}$
means multiply 0.25 by itself k times.
Any number to the power 0 is 1.

**Step 3: Chance everyone else doesn't show.**
$(0.75)^{10-k}$, where 0.75 is the chance one patient
doesn't show, and $10-k$ is how many didn't.

**Step 4: Multiply each row, then add.**

| Show up (k) | Ways | Shows | No-shows | Row result |
|-------------|------|-------|----------|------------|
| 0 | $\binom{10}{0} = 1$ | $0.25^{0} = 1$ | $0.75^{10} \approx 0.0563$ | 0.0563 |
| 1 | $\binom{10}{1} = 10$ | $0.25^{1} = 0.25$ | $0.75^{9} \approx 0.0751$ | 0.1877 |
| 2 | $\binom{10}{2} = 45$ | $0.25^{2} = 0.0625$ | $0.75^{8} \approx 0.1001$ | 0.2816 |

$$P(X \le 2) = 0.0563 + 0.1877 + 0.2816 \approx 0.526$$

**Why multiply, then add?** Within a row, all three
pieces must happen together, and "and" means multiply.
"2 or fewer" means 0 *or* 1 *or* 2, and "or" means add.
The result matches `pbinom(2, 10, 0.25)`.

## Packages

| #  | Package   | Description | Example |
|----|-----------|-------------|---------|
| 01 | stats | Built into R. Probability distributions and tests. | `pbinom(2, 10, 0.25)` |
| 02 | tidyverse | Bundle: dplyr, ggplot2, readr, tidyr and more. | `library(tidyverse)` |
| 03 | dplyr | Filter, sort, group and summarize data. | `df %>% group_by(sex) %>% summarize(mean(a1c))` |
| 04 | ggplot2 | Graphs: histograms, bar charts, boxplots. | `ggplot(df, aes(a1c)) + geom_histogram()` |
| 05 | readr | Read CSV files into R. | `read_csv("data.csv")` |
| 06 | rmarkdown | Knit .Rmd files into HTML or PDF. | Click Knit |
| 07 | knitr | Clean tables in knitted files. | `knitr::kable(df)` |
| 08 | janitor | Clean column names, quick counts. | `tabyl(df, smoker)` |
| 09 | broom | Turn test and model results into tables. | `tidy(t.test(a1c ~ sex, df))` |