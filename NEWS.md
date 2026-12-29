# omniml 1.0.0

First stable version. The outputs of the lecture notes are the same as with 0.16.1.

* Korean manual of all 514 functions, arranged by purpose, with search, arguments, defaults, return values, executed examples and figures:
  `browseURL(system.file("manual", "omniml-functions.html", package = "omniml"))`.
* `rule_stability()`, `tree_stability()`, `importance_boot()`, `branch_support()` and `rademacher()` draw each sample before they call the learner or the
  user function. Every replicate used the same sample if that function set its own `seed`.
* `kl_bernoulli()` and `foil_gain()` recycle all arguments; with a scalar first argument they returned only the first value.
* The axes of the biplot of `pca()` include all arrows.
* `README.ko.md` in the repository lists every exported function under its chapter.

# omniml 0.16.1

Result of an audit of all functions; the outputs of the lecture notes do not change.

* Rows of `newdata` with missing predictors get a missing prediction. Models based on a design matrix (linear, logistic, k nearest neighbours,
  support vector machines, networks, discriminant analysis and others) dropped these rows, so that the predictions were shorter than `newdata`.
* `learner_spline()` and `predict()` of `ordinal_reg()` work for a single row.
* `learner_tree()`, forests and boosting accept non-syntactic variable names; the rule learners ask to rename them.
* `learner_poly()` accepts constant predictors. `model_tree()` drops incomplete rows before it searches for splits.
* `cluster_agreement()` works for more than 46,340 observations (integer overflow).
* `learner_svm(calibrate = )` ignores rows with a missing outcome; `stacking()` reports missing values; `boot_validate()` is reproducible for random learners.
* Arguments of different lengths, missing values and invalid probabilities are errors instead of being recycled: `metric_ci()`, `pinball_loss()`,
  `interval_metrics()`, `harrell_c()`, `brier_surv()`, `subgroup_metrics()`, `compare_mcnemar()`, `fairness_metrics()`, `selective_risk()`, `risk_cusum()`, `update_test()`,
  `conformal()`, `uncertainty_split()`, `temperature_scale()`, `sparse_path()`, `group_lasso()`, `best_subset()`, `stepwise_path()`, `gae()`, `lstd()`, `td_linear()`,
  `dmvn()`, `ising_exact()`, `ising_sample()`, `kl_bernoulli()`, `bn_score()`.

# omniml 0.16.0

* Explanation of predictions (lecture notes, chapter 17): `shap_values()` (exact, permutation, kernel, tree; marginal and conditional), `shap_interaction()`, `ale()`, `h_statistic()`,
  `cond_importance()`, `drop_importance()`, `importance_boot()`, `surrogate_fit()`, `lime()`, `counterfactual()`, `influence_values()`, `prototypes()`.
* Uncertainty: `conformal()`, `conformal_sets()`, `uncertainty_split()`, `selective_risk()`; `score_calibrator()` gains the methods `"beta"` and `"binning"`.
* Fairness: `fairness_metrics()`, `fair_thresholds()`, `fair_weights()`, `fair_logistic()`, `pool_rates()`.
* Monitoring: `drift_table()`, `drift_test()`, `control_chart()`, `run_length()`, `risk_cusum()`, `update_test()`; privacy `dp_release()`, `membership_attack()`; data `sim_screening()`, `screening_risk()`.

# omniml 0.15.0

* Reinforcement learning (lecture notes, chapter 16): `mdp()`, `random_mdp()`, `chain_mdp()`, `grid_world()`, `treatment_mdp()`, `plot_grid()`;
  dynamic programming `policy_eval()`, `greedy_policy()`, `policy_iteration()`, `value_iteration()`, `lookahead()`, `occupancy()`, `constrained_mdp()`, `belief_update()`, `belief_iteration()`.
* Bandits: `bandit_sim()`, `bandit_bound()`, `contextual_sim()`.
* Learning from episodes: `rollout()`, `episode_returns()`, `estimate_mdp()`, `model_error()`, `value_predict()`, `td_control()` (also Dyna-Q), `mcts()`, `return_distribution()`.
* Approximation: `rl_basis()`, `lstd()`, `td_linear()`, `lspi()`, `td_fixed_point()`, `dqn()`; policy gradients `pg_exact()`, `pg_estimate()`, `pg_learn()`, `gae()`, `actor_critic()`; environments `rl_env()`, `env_returns()`, `lqr()`.
* Imitation and logged data: `behavior_clone()`, `dagger()`, `maxent_irl()`, `soft_policy()`, `gail()`, `shape_reward()`, `off_policy_eval()`, `offline_policy()`.

# omniml 0.14.0

* Rule learning (lecture notes, chapter 15): `rule_cover()`, `rule_quality()`, `rule_stats()`, `rule_overlap()`, `foil_gain()`, `best_rule()` (beam search, branch and bound),
  `rule_candidates()`, `prune_rule()`, `rule_mdl()`, `rule_model()`, `cn2()`, `ripper()`, `learner_rules()`, `rule_select()`, `rule_stability()`, `regression_rules()`, `dnf_net()`.
* First-order logic: `fol_unify()`, `fol_apply()`, `fol_subsumes()`, `fol_lgg()`; deduction with `logic_kb()`, `logic_closure()`, `logic_query()`, `prob_query()`.
* Inductive logic programming: `foil()`, `bottom_clause()`, `progol()`, `metarule_learn()`; data `sim_family()`, `sim_molecules()`.

# omniml 0.13.0

* Probabilistic graphical models (lecture notes, chapter 14): `hmm()`, `hmm_model()`, `hmm_sample()`; factor graphs with `factor_table()`, `factor_graph()`, `pairwise_mrf()`,
  `fg_exact()`, `fg_eliminate()`, `elimination_order()`, `junction_tree()`, `belief_propagation()`, `mean_field()`.
* Undirected models: `grid_graph()`, `moral_graph()`, `graph_separates()`, `ising_exact()`, `ising_sample()`, `ising_fit()`, `mrf_denoise()`, `graph_lasso()`, `graph_select()`.
* Conditional random fields and maximum-entropy Markov models `crf()`, `sim_sequences()`.
* Approximate inference: `importance_sample()`, `mcmc()`, `mcmc_summary()`, `laplace_approx()`, `vi_gaussian()`, `particle_filter()`, `kalman_filter()`.
* Topic models: `topic_model()`, `topic_terms()`, `topic_match()`, `topic_coherence()`, `topic_perplexity()`, `sim_topics()`.

# omniml 0.12.0

* Semi-supervised learning (lecture notes, chapter 13): `semi_nb()`, `self_train()`, `co_train()`, `tri_train()`, `co_regularize()`,
  `tsvm()`, `entropy_logistic()`, `consistency_net()` (Pi model, mean teacher, virtual adversarial training, FixMatch), `label_budget()`.
* Graphs: `sim_graph()`, `graph_laplacian()`, `label_propagate()`, `manifold_reg()` (LapRLS, LapSVM), `gcn()`.
* Clustering with constraints: `pair_constraints()`, `constraint_closure()`, `constraint_satisfaction()`, `constrained_kmeans()`, `constrained_spectral()`.
* `estimate_prior()`, `committee_disagreement()`, simulated data `sim_views()`.
* `ad_backward()` no longer creates a symbol for every node, so memory use and run time stay constant when many networks are trained in one session.

# omniml 0.11.0

* Learning theory (lecture notes, chapter 12): `risk_bound()`, `vc_bound()`, `rademacher_bound()`, `stability_bound()`,
  `pac_bayes_bound()` with `gibbs_posterior()`, `kl_upper()`, `pac_size()`, `srm()`.
* VC dimension: `realizable()`, `dichotomies()`, `shatters()`, `vc_search()`, `growth_bound()`, `linear_dichotomies()`.
* Rademacher complexity `rademacher()`, random labels `noise_fit()`, algorithmic stability `stability()`, `gen_gap()`.
* `surrogate_loss()`, `psi_transform()`, `min_norm_ls()`, `double_descent()`, `density_ratio()`, `weighted_risk()`.

# omniml 0.10.0

* Feature selection (lecture notes, chapter 11): `best_subset()` (branch and bound), `stepwise_path()`,
  `filter_scores()`, `mutual_info()`, `mrmr()`, `wrapper_select()`, `rfe()`, `genetic_select()`, `boruta()`,
  pipeline step `step_filter()`.
* Sparse regression: `sparse_path()` and `cv_sparse()` (lasso, elastic net, adaptive lasso, SCAD, MCP), `lasso_kkt()`,
  `group_lasso()` (also sparse group lasso, binomial), `fused_lasso()`.
* Error control and inference: `stability_selection()`, `knockoff_select()`, `debiased_lasso()`, `selective_inference()`.
* Sparse representation: `sparse_code()`, `dictionary_learn()` (MOD, K-SVD), `dct_basis()`, `src_classify()`; compressed
  sensing: `omp()`, `iht()`, `basis_pursuit()`, `mutual_coherence()`, `spark()`, `rip_constant()`.
* Simulated data `sim_sparse()`.

# omniml 0.9.0

* Dimension reduction (lecture notes, chapter 10): `pca()`, `svd_random()`, `pca_rank()` (parallel analysis,
  bi-cross-validation), `principal_angles()`, `sparse_pca()`, `robust_pca()`, `ppca()` (missing values),
  `pls_model()`, `kernel_preimage()`; `embedding_quality()`, `procrustes()`, `intrinsic_dim()`.
* Manifold learning: `mds()` (classical, metric, ordinal), `isomap()`, `lle()`, `laplacian_map()`,
  `diffusion_map()`, `tsne()`, `umap()`.
* Nearest neighbours with weights and learned metrics: `knn_model()`; metric learning `within_metric()`,
  `mmc()`, `nca()`, `lmnn()`, `itml()`, `metric_pairs()`, `metric_net()`.
* Pipeline steps `step_pca()`, `step_pls()`, `step_metric()`; simulated data `sim_manifold()`, `sim_latent()`.

# omniml 0.8.0

* Cluster analysis (lecture notes, chapter 9): `dissimilarity()` (Minkowski family, Mahalanobis, cosine,
  correlation, binary data, Gower's coefficient, missing values), `dtw()`.
* Prototype methods `k_means()` (k-means++, weights, mini-batches), `k_medoids()`, `fuzzy_cmeans()`;
  density methods `dbscan()`, `knn_distance()`, `optics()`, `optics_cut()`, `hdbscan()`, `mean_shift()`;
  hierarchical methods `agglomerate()` (with constraints), `divide()`, `branch_support()`, `cluster_features()`.
* Validation: `cluster_agreement()`, `match_clusters()`, `cluster_validity()`, `silhouette_values()`,
  `gap_statistic()`, `cluster_stability()`, `prediction_strength()`; assignment of new observations with
  `assign_clusters()`.
* Simulated data `sim_shapes()` and `sim_phenotypes()`.

# omniml 0.7.0

* Ensembles (lecture notes, chapter 8): `random_forest()` (also extremely randomised trees, random
  subspaces, balanced samples, quantiles, standard errors), `rotation_forest()`, `ensemble_importance()`,
  `bagging()` of any learner, `adaboost()` (SAMME for several classes) and `boosting()` (eight loss functions,
  first- and second-order method, subsampling, early stopping).
* Combination of models: `stacking()` (super learner, blending), `combine_weights()`, `pool_prob()`,
  `greedy_ensemble()`, `dynamic_ensemble()`, `bma()`, `mixture_experts()`, `ncl_ensemble()`,
  `ambiguity()`, `diversity()`.
* Learners `learner_forest()`, `learner_boost()`, `learner_adaboost()`, `learner_bagging()`,
  `learner_stack()`; simulated data `sim_friedman()`.

# omniml 0.6.0

* Bayesian classifiers (lecture notes, chapter 7): `bayes_decision()`, `dmvn()`, `naive_bayes()`
  (categorical, Gaussian, kernel and Student densities, missing values, weights), `nb_update()`,
  `multinomial_nb()`, `tan_classifier()`, `aode()`, `cond_mutual_info()`, `discretize()`.
* Bayesian networks: `bn_dag()`, `dsep()`, `dag_blanket()`, `cpdag()`, `dag_equivalent()`,
  `bn_fit()`, `bn_learn()` (hill climbing and PC), `bn_score()`, `ci_test()`, `bn_boot()`,
  exact inference `bn_query()`, approximate inference `bn_approx()`, interventions `bn_do()`,
  `bn_sample()`, `bn_joint()`.
* EM algorithm: `gmm()`, `mixture_da()`, `semi_em()`, `em_normal()`, `bn_em()`.
* Learners `learner_nb()`, `learner_tan()`, `learner_aode()`, `learner_mda()`; pipeline step
  `step_discretize()`; examples `bn_clinic()`, `sim_notes()`.

# omniml 0.5.0

* Support vector machines (lecture notes, chapter 6): `svm()` (hard and soft margin, nu
  parametrisation, class weights), `svr()`, `one_class_svm()`, `svdd()` by sequential minimal
  optimisation; `svm_kkt()`, `plot()`; `linear_svm()` for large data; `score_calibrator()`.
* Kernels: `kernel_spec()`, `kernel_matrix()`, `kernel_center()`, `kernel_normalize()`,
  `kernel_distance()`, `kernel_alignment()`, `gamma_median()`, `string_kernel()`; approximations
  `nystrom()`, `random_fourier()`, `incomplete_cholesky()`.
* Kernel methods: `kernel_ridge()` (with the Gaussian process view), `kernel_logistic()`,
  `kernel_pca()`, `kernel_discriminant()`, `multi_kernel()`.
* Learners `learner_svm()`, `learner_svr()`, `learner_kridge()`, `learner_klogistic()`.
* Simulated data `sim_moons()`, `sim_rings()`.

# omniml 0.4.0

* Neural networks (lecture notes, chapter 5): `mlp()` with explicit backpropagation,
  `learner_mlp()`, `perceptron()`, `activation()`.
* Reverse-mode automatic differentiation for matrices: `ad_var()` and related functions,
  `ad_grad()`, `grad_check()`; training with `nn_train()`.
* `optimizer()`, `lr_schedule()`, `clip_gradient()`, `optim_path()`, `signal_propagation()`.
* Layers: `ad_conv()`, `ad_global_pool()`, `rnn_forward()` (RNN, LSTM, GRU), `attention()`,
  `positional_encoding()`; networks: `autoencoder()`, `rbf_network()`, `som()`, `hopfield()`.
* `temperature_scale()`, `input_gradient()`, `integrated_gradients()`, `adversarial()`.
* Simulated data `sim_spiral()`, `sim_ecg()`, `sim_recall()`.

# omniml 0.3.0

* Decision trees (lecture notes, chapter 4): `dtree()` with four treatments of missing values,
  subsets of categories, costs, test-based variable selection, oblique splits and multi-output
  trees; `prune_path()`, `prune_tree()`, `cv_prune()`, `learner_tree()`, `model_tree()`.
* Interpretation: `tree_rules()`, `tree_path()`, `tree_importance()`, `tree_stability()`, and for
  every learner `permutation_importance()` and `partial_dependence()`.
* `impurity()`, `split_gain()`, `split_search()`; simulated data `sim_triage()`.
* Fixed the garbled package description of version 0.2.0.

# omniml 0.2.0

* Linear models (lecture notes, chapter 3): `linreg()`, `lm_diagnostics()`, `vif()`, `logreg()`
  (with Firth's penalty), `check_separation()`, `average_effect()`, `penalty_path()`,
  `discriminant()`, `multinom_reg()`, `ordinal_reg()`, `balance_classes()`, `prior_correct()`,
  `plot_regions()`; simulated data `sim_bp()`, `sim_subtypes()`, `sim_severity()`.
* New learners: `learner_enet()`, `learner_spline()`, `learner_lda()`, `learner_qda()`,
  `learner_softmax()`, `learner_ordinal()`, `learner_ovr()`, `learner_ovo()`; class weights and
  Firth's penalty in `learner_logistic()`; more than two classes in `learner_knn()`.
* Multiclass predictions in `cv_evaluate()`, `tune()` and `nested_cv()` with the metrics
  `mlogloss`, `mbrier`, `error_rate` and `macro_f1`.
* Pipeline steps can resample the training rows: `step_balance()`.
* `coef()` for linear learners.

# omniml 0.1.0

* First version: model evaluation and selection (lecture notes, chapter 2).
