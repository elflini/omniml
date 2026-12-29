# omniml

**Machine Learning Methods and Model Evaluation in Base R**

Jin Hyun Nam (Bio-Health Big Data Lab)

omniml accompanies a set of Korean lecture notes on machine learning. Its 514 functions cover model evaluation, supervised, unsupervised and semi-supervised learning, neural networks, probabilistic graphical models, rule learning, reinforcement learning and the explanation of predictions. Every method is written in base R, so the package installs without any contributed package and its code can be read alongside the theory.

> 머신러닝 강의록의 모든 방법을 기본 R만으로 구현한 패키지입니다. [한국어 안내](https://elflini.github.io/omniml/README.ko.html) · [함수 매뉴얼](https://elflini.github.io/omniml/manual/omniml-functions.html)

![Example figures](man/figures/README-overview.png)

## Installation

omniml needs R 4.1 or later and nothing else.

### Windows (R 4.3 or later)

```r
install.packages("https://elflini.github.io/omniml/downloads/omniml_1.0.0.zip",
                 repos = NULL, type = "win.binary")
```

If you downloaded the .zip file, do not unzip it. Run `install.packages(file.choose(), repos = NULL, type = "win.binary")` and select it. If the .zip does not install, use the .tar.gz below.

### macOS, Linux and other R versions

```r
install.packages("https://elflini.github.io/omniml/downloads/omniml_1.0.0.tar.gz",
                 repos = NULL, type = "source")
```

### From GitHub

```r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("elflini/omniml")
```

## Getting started

```r
library(omniml)

# 1. Cross-validated performance
d  <- sim_patients(1000, noise = 5, seed = 1)
rs <- rs_cv(d, 5, strata = "event5y", seed = 1)
cv_evaluate(learner_logistic(), event5y ~ ., d, rs, c("auc", "brier"))

# 2. Fit, calibration and clinical usefulness
s   <- split_data(d, c(train = 0.7, test = 0.3), "event5y", seed = 1)
fit <- logreg(event5y ~ ., s$train); summary(fit)
p   <- predict(fit, s$test)
plot(calibration(s$test$event5y, p))
plot(decision_curve(s$test$event5y, p))

# 3. Clustering
f <- k_means(scale(iris[1:4]), 3, seed = 1)
plot(silhouette_values(scale(iris[1:4]), f$cluster))

# 4. Bayesian network
b <- bn_clinic()
bn_query(b, "stroke", list(age = ">=65", af = "yes"))
```

The [function manual](https://elflini.github.io/omniml/manual/omniml-functions.html) (in Korean) gives the arguments, an example and its output for every function. The help pages in R are in English.

## What it covers

| Area | Methods |
|---|---|
| Evaluation and selection | Resampling, leakage-safe pipelines, performance measures, ROC, calibration, decision curves, tuning, nested cross-validation, model comparison |
| Regression and classification | Linear, logistic, multinomial and ordinal regression, discriminant analysis, naive Bayes, decision trees, support vector machines, kernel methods |
| Ensembles | Bagging, random forests, AdaBoost, gradient boosting, stacking, diversity |
| Feature selection and sparsity | Filters, wrappers, LASSO and related penalties, stability selection, knockoffs, compressed sensing |
| Unsupervised learning | Clustering and its validation, principal components, manifold learning, t-SNE, UMAP, metric learning |
| Semi-supervised learning | Self-training, co-training, graph methods, consistency, constrained clustering |
| Neural networks | Automatic differentiation, multilayer perceptrons, convolution, recurrent networks, attention |
| Probabilistic graphical models | Bayesian networks, hidden Markov models, factor graphs, random fields, topic models |
| Rules and logic | Rule lists, sequential covering, first-order rules |
| Reinforcement learning | Markov decision processes, bandits, temporal differences, policy gradients, off-policy evaluation |
| Explanation and reliability | Shapley values, accumulated local effects, counterfactuals, conformal prediction, fairness, drift |
| Learning theory | Risk bounds, VC dimension, Rademacher complexity, stability |

## Notes

- The functions are written for teaching and for data of moderate size. For large data, use a package with compiled code.
- Data made by the `sim_` functions, `bn_clinic()` and `treatment_mdp()` are simulated or invented for illustration.
- Figures are labelled in English by default. `options(omniml.lang = "ko")` switches them to Korean.
- The tests compare results with pROC, glmnet, survival, rpart, e1071, cluster and other packages when these are installed.

## License

GPL-3
