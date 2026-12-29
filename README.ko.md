# omniml

Jin Hyun Nam (Bio-Health Big Data Lab) · [English](https://elflini.github.io/omniml/)

머신러닝 강의록의 방법을 기본 R만으로 구현한 패키지입니다. 모형 평가부터 지도·비지도·준지도 학습, 신경망, 확률 그래프 모형, 규칙 학습, 강화 학습, 예측의 설명까지 함수 514개가 들어 있습니다. 다른 패키지를 설치하지 않아도 되고, 이론과 코드를 나란히 읽을 수 있습니다.

![예시 그림](man/figures/README-overview.png)

## 설치

R 4.1 이상이면 되고, 함께 설치할 패키지와 Rtools가 필요 없습니다.

### Windows (R 4.3 이상)

```r
install.packages("https://elflini.github.io/omniml/downloads/omniml_1.0.0.zip",
                 repos = NULL, type = "win.binary")
```

zip을 직접 내려받았다면 **압축을 풀지 말고** `install.packages(file.choose(), repos = NULL, type = "win.binary")`로 파일을 고릅니다. zip이 설치되지 않으면 아래 tar.gz를 쓰십시오.

### macOS, Linux, 그 밖의 R 버전

```r
install.packages("https://elflini.github.io/omniml/downloads/omniml_1.0.0.tar.gz",
                 repos = NULL, type = "source")
```

### GitHub에서 바로 설치

```r
install.packages("remotes")
remotes::install_github("elflini/omniml")
```

## 5분 사용법

```r
library(omniml)
options(omniml.lang = "ko")     # 그림의 글자를 한국어로 표시

# 1. 교차검증 성능
d  <- sim_patients(1000, noise = 5, seed = 1)
rs <- rs_cv(d, 5, strata = "event5y", seed = 1)
cv_evaluate(learner_logistic(), event5y ~ ., d, rs, c("auc", "brier"))

# 2. 적합, 보정, 임상적 유용성
s   <- split_data(d, c(train = 0.7, test = 0.3), "event5y", seed = 1)
fit <- logreg(event5y ~ ., s$train); summary(fit)
p   <- predict(fit, s$test)
plot(calibration(s$test$event5y, p))
plot(decision_curve(s$test$event5y, p))

# 3. 클러스터링
f <- k_means(scale(iris[1:4]), 3, seed = 1)
plot(silhouette_values(scale(iris[1:4]), f$cluster))

# 4. 베이지안 네트워크
b <- bn_clinic()
bn_query(b, "stroke", list(age = ">=65", af = "yes"))
```

[**함수 매뉴얼**](https://elflini.github.io/omniml/manual/omniml-functions.html)에 모든 함수의 인자, 예제, 실행 결과가 있습니다. 인터넷이 없을 때는 R에서 다음과 같이 엽니다.

```r
browseURL(system.file("manual", "omniml-functions.html", package = "omniml"))
```

## 알아둘 점

- 학습용으로 만든 패키지이며 중간 크기의 자료에 맞습니다. 큰 자료에는 컴파일된 코드를 쓰는 패키지를 쓰십시오.
- `sim_`으로 시작하는 함수, `bn_clinic()`, `treatment_mdp()`의 자료는 모의자료이거나 설명을 위해 만든 가상의 값입니다.
- R 도움말(`?svm`)은 영어이고 함수 매뉴얼은 한국어입니다.
- 한글이 네모로 나오면 Windows에서는 `par(family = "Malgun Gothic")`, macOS에서는 `par(family = "AppleGothic")`처럼 글꼴을 지정하십시오.

## 장별 함수

### 2장: 모형 평가와 선택

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_patients()`, `sim_clusters()` |
| 학습기 | `ml_learner()`, `learner_mean()`, `learner_lm()`, `learner_logistic()`, `learner_ridge()`, `learner_poly()`, `learner_knn()` |
| 적합·예측 | `ml_fit()`, `predict()` |
| 전처리 파이프라인 | `ml_pipeline()`, `ml_step()`, `step_impute()`, `step_scale()`, `step_select()` |
| 분할·재표본화 | `split_data()`, `rs_cv()`, `rs_loo()`, `rs_holdout()`, `rs_boot()`, `rs_group()`, `rs_time()` |
| 재표본화 평가 | `cv_evaluate()`, `loo_linear()`, `boot_validate()`, `learning_curve()`, `metric_ci()` |
| 성능척도 | `metric_names()`, `reg_metrics()`, `pinball_loss()`, `interval_metrics()`, `class_metrics()`, `prob_metrics()`, `multiclass_metrics()`, `rank_metrics()`, `harrell_c()`, `brier_surv()`, `subgroup_metrics()` |
| 곡선·보정·의사결정 | `roc_curve()`, `pr_curve()`, `calibration()`, `recalibrate()`, `brier_decomp()`, `choose_threshold()`, `decision_cost()`, `decision_curve()` |
| 모형 선택 | `param_grid()`, `param_random()`, `tune()`, `nested_cv()`, `selection_stability()` |
| 모형 비교 | `compare_loss()`, `compare_boot()`, `compare_auc()`, `compare_mcnemar()`, `compare_resampled()` |
| 편향–분산 | `bias_variance()` |

### 3장: 선형 모형

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_bp()`, `sim_subtypes()`, `sim_severity()` |
| 선형 회귀, 강건 표준오차, 구간 | `linreg()`, `summary(se = "HC3")`, `predict(interval = )` |
| 회귀진단 | `lm_diagnostics()`, `vif()` |
| 규제와 기저함수 | `learner_enet()`, `penalty_path()`, `learner_spline()`, `coef()` |
| 로지스틱 회귀 | `logreg()`(Firth 포함), `check_separation()`, `average_effect()` |
| 판별분석 | `discriminant()`, `learner_lda()`, `learner_qda()` |
| 다중분류 | `multinom_reg()`, `learner_softmax()`, `learner_ovr()`, `learner_ovo()` |
| 순서형 반응 | `ordinal_reg()`, `learner_ordinal()` |
| 클래스 불균형 | `balance_classes()`, `step_balance()`, `learner_logistic(class_weight = )`, `prior_correct()` |
| 결정영역 그림 | `plot_regions()` |

### 4장: 의사결정 트리

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_triage()` |
| 불순도와 분할 탐색 | `impurity()`, `split_gain()`, `split_search()` |
| 트리 적합·예측·그림 | `dtree()`, `predict()`, `plot()`, `learner_tree()` |
| 비용-복잡도 가지치기 | `prune_path()`, `prune_tree()`, `cv_prune()` |
| 결측값 처리 | `dtree(missing = "surrogate" / "majority" / "default" / "fractional")` |
| 비편향 변수 선택, 사선분할, 비용 | `dtree(select = "test")`, `dtree(oblique = )`, `dtree(cost = , var_cost = )` |
| 모형트리 | `model_tree()`, `learner_modeltree()` |
| 해석 | `tree_rules()`, `tree_path()`, `tree_importance()`, `permutation_importance()`, `partial_dependence()` |
| 안정성 | `tree_stability()` |

### 5장: 신경망

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_spiral()`, `sim_ecg()`, `sim_recall()` |
| 활성화 함수, 퍼셉트론 | `activation()`, `perceptron()` |
| 다층 퍼셉트론 | `mlp()`, `predict()`, `plot()`, `learner_mlp()` |
| 자동미분, 경사검사 | `ad_var()`, `ad_mm()`, `ad_backward()`, `ad_grad()`, `grad_check()` |
| 자동미분 연산 | `ad_sum()`, `ad_mean()`, `ad_act()`, `ad_softmax()`, `ad_rowmax()`, `ad_gather()`, `ad_cbind()`, `ad_rbind()`, `ad_norm()`, `ad_dropout()`, `ad_ce()`, `ad_bce()` |
| 최적화, 학습률 계획, 클리핑 | `optimizer()`, `lr_schedule()`, `clip_gradient()`, `optim_path()` |
| 자동미분 모형의 학습 | `nn_params()`, `nn_train()` |
| 합성곱, 순환, 어텐션 | `ad_conv()`, `ad_global_pool()`, `conv_size()`, `rnn_params()`, `rnn_forward()`, `attention()`, `positional_encoding()` |
| 초기화와 신호 전달 | `signal_propagation()` |
| 기타 신경망 | `autoencoder()`, `rbf_network()`, `som()`, `hopfield()` |
| 보정, 설명, 강건성 | `temperature_scale()`, `input_gradient()`, `integrated_gradients()`, `adversarial()` |

### 6장: 서포트 벡터 머신

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_moons()`, `sim_rings()` |
| 분류(하드·소프트 마진, nu, 클래스 가중) | `svm()`, `svm_kkt()`, `plot()`, `learner_svm()` |
| 회귀 | `svr()`, `learner_svr()` |
| 이상치 탐지 | `one_class_svm()`, `svdd()` |
| 대규모 선형 SVM, 희소 선형 SVM | `linear_svm()` |
| 점수의 확률 변환 | `score_calibrator()` |
| 커널 | `kernel_spec()`, `kernel_matrix()`, `kernel_center()`, `kernel_normalize()`, `kernel_distance()`, `kernel_alignment()`, `gamma_median()`, `string_kernel()` |
| 커널방법 | `kernel_ridge()`, `kernel_logistic()`, `kernel_pca()`, `kernel_discriminant()`, `multi_kernel()`, `learner_kridge()`, `learner_klogistic()` |
| 커널 근사 | `nystrom()`, `random_fourier()`, `incomplete_cholesky()` |

### 7장: 베이지안 분류기

| 작업 | 함수 |
|---|---|
| 모의자료, 예제 네트워크 | `sim_notes()`, `bn_clinic()`, `bn_sample()` |
| 베이즈 결정, 다변량 정규밀도 | `bayes_decision()`, `dmvn()` |
| 나이브 베이즈, 온라인 갱신 | `naive_bayes()`, `nb_update()`, `multinomial_nb()`, `learner_nb()` |
| 세미 나이브 베이즈 | `tan_classifier()`, `aode()`, `cond_mutual_info()`, `discretize()`, `step_discretize()`, `learner_tan()`, `learner_aode()` |
| 그래프 | `bn_dag()`, `dsep()`, `dag_blanket()`, `cpdag()`, `dag_equivalent()`, `plot()` |
| 모수학습, 구조학습 | `bn_fit()`, `bn_em()`, `bn_learn()`, `bn_score()`, `ci_test()`, `bn_boot()` |
| 추론, 개입 | `bn_query()`, `bn_approx()`, `bn_joint()`, `bn_do()`, `predict()` |
| EM 알고리즘 | `gmm()`, `mixture_da()`, `semi_em()`, `em_normal()`, `learner_mda()` |

### 8장: 앙상블 학습

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_friedman()` |
| 배깅, 랜덤 포레스트 | `bagging()`, `random_forest()`, `rotation_forest()`, `learner_bagging()`, `learner_forest()` |
| 부스팅 | `adaboost()`, `boosting()`, `learner_adaboost()`, `learner_boost()` |
| 변수 중요도 | `ensemble_importance()` |
| 결합 | `stacking()`, `combine_weights()`, `pool_prob()`, `greedy_ensemble()`, `dynamic_ensemble()`, `learner_stack()` |
| 모형 평균, 혼합 전문가 | `bma()`, `mixture_experts()` |
| 다양성 | `ambiguity()`, `diversity()`, `ncl_ensemble()` |

### 9장: 클러스터링

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_shapes()`, `sim_phenotypes()` |
| 비유사도 | `dissimilarity()`, `dtw()` |
| 외부·내부 평가 | `cluster_agreement()`, `match_clusters()`, `cluster_validity()`, `silhouette_values()` |
| 군집 수, 안정성 | `gap_statistic()`, `prediction_strength()`, `cluster_stability()` |
| 프로토타입 방법 | `k_means()`, `k_medoids()`, `fuzzy_cmeans()`, `gmm()` |
| 밀도 기반 방법 | `dbscan()`, `knn_distance()`, `optics()`, `optics_cut()`, `hdbscan()`, `mean_shift()` |
| 계층적 방법 | `agglomerate()`, `divide()`, `branch_support()`, `cluster_features()` |
| 새 관측값의 배정 | `assign_clusters()` |

### 10장: 차원 축소와 거리 척도 학습

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_manifold()`, `sim_latent()` |
| 최근접 이웃 | `knn_model()` |
| 주성분분석 | `pca()`, `pca_rank()`, `svd_random()`, `principal_angles()` |
| 희소, 강건, 확률적 PCA | `sparse_pca()`, `robust_pca()`, `ppca()` |
| 지도, 커널 | `pls_model()`, `kernel_pca()`, `kernel_preimage()` |
| 매니폴드 학습 | `mds()`, `isomap()`, `lle()`, `laplacian_map()`, `diffusion_map()`, `tsne()`, `umap()` |
| 임베딩 평가 | `embedding_quality()`, `procrustes()`, `intrinsic_dim()` |
| 거리 척도 학습 | `within_metric()`, `mmc()`, `nca()`, `lmnn()`, `itml()`, `metric_pairs()`, `metric_net()` |
| 파이프라인 단계 | `step_pca()`, `step_pls()`, `step_metric()` |

### 11장: 특성 선택과 희소 학습

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_sparse()` |
| 부분집합 탐색 | `best_subset()`, `stepwise_path()` |
| 필터 | `filter_scores()`, `mutual_info()`, `mrmr()`, `step_filter()` |
| 래퍼 | `wrapper_select()`, `rfe()`, `genetic_select()`, `boruta()` |
| 희소 회귀 | `sparse_path()`, `cv_sparse()`, `lasso_kkt()`, `group_lasso()`, `fused_lasso()` |
| 오류 제어와 추론 | `selection_stability()`, `stability_selection()`, `knockoff_select()`, `debiased_lasso()`, `selective_inference()` |
| 희소 표현 | `sparse_code()`, `dictionary_learn()`, `dct_basis()`, `src_classify()` |
| 압축 센싱 | `omp()`, `iht()`, `basis_pursuit()`, `mutual_coherence()`, `spark()`, `rip_constant()` |

### 12장: 계산학습이론

| 작업 | 함수 |
|---|---|
| 위험 경계 | `risk_bound()`, `vc_bound()`, `rademacher_bound()`, `stability_bound()`, `pac_bayes_bound()` |
| 보조 계산 | `kl_bernoulli()`, `kl_upper()`, `gibbs_posterior()` |
| 표본복잡도와 모형선택 | `pac_size()`, `srm()` |
| VC 차원과 증가함수 | `realizable()`, `dichotomies()`, `shatters()`, `vc_search()`, `growth_bound()`, `linear_dichotomies()` |
| 라데마허 복잡도 | `rademacher()`, `noise_fit()` |
| 안정성과 일반화 차이 | `stability()`, `gen_gap()` |
| 대리손실 | `surrogate_loss()`, `psi_transform()` |
| 과모수 회귀와 분포 이동 | `min_norm_ls()`, `double_descent()`, `density_ratio()`, `weighted_risk()` |

### 13장: 준지도 학습

| 작업 | 함수 |
|---|---|
| 생성적 방법 | `semi_em()`, `semi_nb()`, `estimate_prior()` |
| 의사 레이블 | `self_train()`, `co_train()`, `tri_train()` |
| 저밀도 분리 | `tsvm()`, `entropy_logistic()` |
| 그래프 | `sim_graph()`, `graph_laplacian()`, `label_propagate()`, `manifold_reg()`, `gcn()` |
| 불일치와 일관성 | `co_regularize()`, `committee_disagreement()`, `consistency_net()` |
| 제약 군집화 | `pair_constraints()`, `constraint_closure()`, `constraint_satisfaction()`, `constrained_kmeans()`, `constrained_spectral()` |
| 평가와 모의자료 | `label_budget()`, `sim_views()` |

### 14장: 확률 그래피컬 모형

| 작업 | 함수 |
|---|---|
| 은닉 마르코프 모형 | `hmm()`, `hmm_model()`, `hmm_sample()` |
| 그래프와 분리 | `grid_graph()`, `moral_graph()`, `graph_separates()` |
| 인수 그래프와 정확추론 | `factor_table()`, `factor_graph()`, `pairwise_mrf()`, `fg_exact()`, `fg_eliminate()`, `elimination_order()`, `junction_tree()` |
| 메시지 전달과 평균장 | `belief_propagation()`, `mean_field()` |
| 마르코프 랜덤 필드 | `ising_exact()`, `ising_sample()`, `ising_fit()`, `mrf_denoise()`, `mrf_energy()`, `graph_lasso()`, `graph_select()` |
| 조건부 랜덤 필드 | `crf()`, `sim_sequences()` |
| 근사추론 | `importance_sample()`, `mcmc()`, `mcmc_summary()`, `laplace_approx()`, `vi_gaussian()`, `particle_filter()`, `kalman_filter()` |
| 토픽 모형 | `topic_model()`, `topic_terms()`, `topic_match()`, `topic_coherence()`, `topic_perplexity()`, `sim_topics()` |

### 15장: 규칙 학습

| 작업 | 함수 |
|---|---|
| 규칙의 적용과 품질 | `rule_cover()`, `rule_quality()`, `rule_stats()`, `rule_overlap()`, `foil_gain()` |
| 규칙 탐색과 가지치기 | `best_rule()`, `rule_candidates()`, `prune_rule()`, `rule_mdl()` |
| 결정목록과 규칙집합 | `rule_model()`, `cn2()`, `ripper()`, `learner_rules()`, `rule_select()`, `rule_stability()` |
| 회귀규칙과 미분가능 규칙 | `regression_rules()`, `dnf_net()` |
| 일차 논리 | `fol_unify()`, `fol_apply()`, `fol_subsumes()`, `fol_lgg()`, `logic_kb()`, `logic_closure()`, `logic_query()`, `prob_query()` |
| 일차 규칙 학습 | `foil()`, `bottom_clause()`, `progol()`, `metarule_learn()` |
| 모의자료 | `sim_family()`, `sim_molecules()` |

### 16장: 강화 학습

| 작업 | 함수 |
|---|---|
| 의사결정과정 | `mdp()`, `random_mdp()`, `chain_mdp()`, `grid_world()`, `treatment_mdp()`, `plot_grid()` |
| 동적계획법 | `policy_eval()`, `greedy_policy()`, `policy_iteration()`, `value_iteration()`, `lookahead()`, `occupancy()` |
| 제약과 부분관측 | `constrained_mdp()`, `belief_update()`, `belief_iteration()` |
| 밴딧 | `bandit_sim()`, `bandit_bound()`, `contextual_sim()` |
| 경험과 모형 | `rollout()`, `episode_returns()`, `estimate_mdp()`, `model_error()`, `mcts()` |
| 모델 프리 학습 | `value_predict()`, `td_control()`, `return_distribution()` |
| 선형 근사 | `rl_basis()`, `lstd()`, `td_linear()`, `lspi()`, `td_fixed_point()` |
| 심층 강화 학습 | `rl_env()`, `env_returns()`, `lqr()`, `dqn()`, `actor_critic()`, `gae()` |
| 정책경사 | `pg_exact()`, `pg_estimate()`, `pg_learn()` |
| 모방학습 | `behavior_clone()`, `dagger()`, `maxent_irl()`, `soft_policy()`, `gail()`, `shape_reward()` |
| 로그자료 | `off_policy_eval()`, `offline_policy()` |

### 17장: 설명 가능한 머신러닝과 신뢰할 수 있는 예측

| 작업 | 함수 |
|---|---|
| 모의자료 | `sim_screening()`, `screening_risk()` |
| 변수 중요도 | `permutation_importance()`, `cond_importance()`, `drop_importance()`, `importance_boot()` |
| 효과곡선과 상호작용 | `partial_dependence()`, `ale()`, `h_statistic()` |
| 대리모형과 예시 | `surrogate_fit()`, `lime()`, `influence_values()`, `prototypes()` |
| Shapley 값 | `shap_values()`, `shap_interaction()` |
| 반사실적 설명 | `counterfactual()` |
| 보정과 불확실성 | `score_calibrator()`, `temperature_scale()`, `conformal()`, `conformal_sets()`, `uncertainty_split()`, `selective_risk()` |
| 공정성 | `fairness_metrics()`, `fair_thresholds()`, `fair_weights()`, `fair_logistic()`, `pool_rates()` |
| 모니터링 | `drift_table()`, `drift_test()`, `control_chart()`, `run_length()`, `risk_cusum()`, `update_test()` |
| 개인정보 보호 | `dp_release()`, `membership_attack()` |

## 라이선스

GPL-3
