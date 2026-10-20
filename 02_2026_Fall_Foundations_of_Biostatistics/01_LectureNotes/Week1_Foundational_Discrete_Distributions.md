\## Week 5 Lecture Notes - Foundational Discrete Distributions



These are my notes from HSE 712: Foundations of Biostatistics. Week 1 was designed to provide an introduction to foundational discrete distributions.



\## Key Concepts



| # | Concept | Description | Example |

|---|---------|-------------|---------|

| 01 | Random variables | A random variable is one whose observed value is the of a stochastic or random experiment or function. Exact values are not known until we observe them. | If we select a random sample of adults from a community and measure their blood pressure (x), the specific values of x cannot be known beforehand. The value is "assigned" from the population at random, so x is then a random variable while it is unknown. |

| 02 | Parameter vs statistic | A parameter is a true number that you observed, and a statistic is your best guess at it based on people you measured. | If you want to measure the average A1c of every adult in Indiana, the true average is a parameter. You can't practically calculate that because you can't test millions of people. Instead you can test 500 people at random and determine the average; this is known as a statistic. You can use the statistic to infer the parameter, though it will never be completely accurate. Parameters are fixed, but unknown, while statistics vary but are known. Examples of parameters include mean (population mean = μ (mu), sample mean is x-bar), standard deviation (σ, aka sigma), and regression slopes (true slope is β ("beta"), and the estimated slope is beta-hat). One easy phrase to reinforce these concepts is as follows: Parameters go with populations, statistics go with samples. (P - P, S - S) |

| 03 | Independent and identically distributed (iid) | A collection of values for separate observations often need to be "iid" for statistical purposes. Essentially, this means that each measurement is a separate, fair draw and all measurements come from the same source. Independent means that knowing one value tells you nothing about another. Identically distributed means that every measurement comes from the same underlying pattern with the same average, spread, and shape. | If we flip a coin 20 times, that is "iid" because the flips don't affect each other and each has the same 50/50 odds of a given outcome. |

| 04 | Categorical variables | Categorical values can be nominal or ordinal. Nominal categorical values consist of unordered categories while ordinal categorical variables have ordered categories. | A nominal categorical variable could be types of animals; they can be grouped, but their relationship to eachother is not intrinsically heirarchical. An ordinal categorical variable could be levels of educational experience; high school, some college, bachelor, graduate, doctoral. |

| 05 | Numeric variables | Numeric variables can be discrete or continuous. A discrete numeric variable can be whole numbers and can be comprised of counts or binomial values. A continuous numeric variable can consist of any value, including fractions or decimals. Continuous numeric variables differ in how they treat zero values; an interval continuous numeric variable includes values that are equal, but zero is not representative of a true zero value. Conversely, a ratio continuous numeric variable also includes equal values, but zero actually means none of whatever you are measuring. | A discrete numeric variable could be the count of ER visits that a patient has; they can have 3 visits, but they can't have 2.5 visits. A binary numeric variable could represent the existence of a chronic condition like diabetes; 1 means you have diabetes, 0 means you do not. A continuous numeric variable could be represented by the reading of a scale used to track the weight of a patient; A patient has a weight of 150.37 lbs. An interval continuous numeric variable, such as a temperature reading, could include zero degrees because zero doesn't mean 'no temperature' and 80 degrees isn't twice as hot as 40 degrees. A ratio numeric variable, such as a patients weight, can be zero (meaning no weight) and 200 lbs is twice as much as 100 lbs. |

| 06 | Measures of center |  |  |

| 07 | Measures of spread |  |  |



\## Packages



| #  | Package   | Description | Example |

|----|-----------|-------------|---------|

