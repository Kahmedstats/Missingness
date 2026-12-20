# Statistical audit — Missing Data Research Lab, academic edition 1.3

## 1. Aims, data-generating mechanism, estimand, methods, performance measures (ADEMP)

**Aim:** Assess point and interval estimation of a continuous marginal outcome mean when only Y is missing and a single covariate X is fully observed. This is not a missing-covariate, survival, causal treatment-effect, IV, or survey-design model.

**DGM:** X and epsilon are independently standard normal. Y = 2 + 1.5 X + epsilon, so E(Y) = 2 and Var(Y) = 3.25. R is the binary observation indicator. Observation probability is constant under MCAR, logistic in X under MAR, and logistic in standardized Y under MNAR. Positive selection strength favors higher values of the corresponding predictor. Intercept calibration approximates the target *population* observation probability using Gaussian quadrature and bisection; the realized fraction varies. The zero-missing setting sets observation probability exactly one. With zero selection strength, all mechanisms are MCAR.

**Estimand:** μ = E[Y] = 2. This is a superpopulation marginal mean; do not confuse it with the realized finite-sample complete-data mean or a missing patient's individual outcome.

**Methods:** CC is the observed mean. Single mean imputation has exactly the same point estimate but uses deliberately naive completed-data variance to illustrate inappropriate uncertainty. IPW is Horvitz–Thompson type (not Hájek), using estimated logistic probabilities; AIPW combines logistic and observed-case OLS models.

Under MAR let π₀(X) denote P(R=1|X) and m₀(X) denote E[Y|X]. For fixed working functions π*(X)>0 and m*(X):

E[h_AIPW − μ] = E[(1 − π₀(X)/π*(X))(m*(X) − m₀(X))].

This follows by taking the expectation conditional on X, using E[RY|X]=π₀(X)m₀(X). It gives consistency under either correctly specified model given identification, appropriate convergence and integrability. Correct specification of at least one model is sufficient, not a logically necessary condition in every possible distribution. Under MNAR, standard X-only nuisance regression does not generally identify μ. No method here asserts MNAR identification; the simulation truth is known only for assessing bias.

**Inference:** Wald intervals use 1.9599639845 times the estimated standard error. The engine computes a stacked M-estimation linearization for estimated parametric nuisance coefficients: if h_i is the point-estimator summand, β and γ are nuisance parameters, s_i their estimating scores, H the negative average Jacobians, and D the average derivatives of h, the estimated influence contribution is h_i − μhat + Dβ' Hβ^{-1}sβ_i + Dγ' Hγ^{-1}sγ_i. IPW has no γ term. See the mathematics section in the interface for explicit derivatives. This is a first-order sandwich estimator, not a finite-sample exact pivot. The logistic and OLS estimators are fitted on the same sample; no cross-fitting is used or claimed. When a realized sample has all outcomes observed, all methods use the full-sample mean and ordinary mean SE by convention.

**Performance:** With K successful replications, errors e_b=T_b−μ, bias is mean(e_b); RMSE is sqrt(mean(e_b²)), empirical SD uses K−1, and coverage averages 1(L_b≤μ≤U_b). Bias MCSE = empirical SD / sqrt(K). For RMSE, delta-method MCSE = SD(e_b²)/(2 sqrt(K) RMSE), when defined. Coverage's binomial plug-in MCSE = sqrt(c(1−c)/K) (not reliable for precise inference at boundaries; use Wilson/binomial intervals for precision reporting). The numerical identity RMSE² = bias² + ((K−1)/K) SD² is checked. Bias and coverage MCSEs reflect Monte Carlo uncertainty in the estimated *performance*, not the standard error of any single point estimate.

## 2. Numerical safeguards

- Seeded 32-bit PRNG; Box–Muller normal draws; independent Bernoulli decisions conditional on X,Y.
- Probabilities use overflow-stable expit. Logistic fits use iteratively damped Newton steps. Singular information, nonconvergence and probability below 1e−12 are explicit numerical failure conditions; these thresholds are implementation conventions, not statistical assumptions.
- No clipping/trimming of successful weights. A fitted probability below 0.02 triggers a diagnostic; theoretical positivity is not equivalent to adequate finite-sample overlap.
- Fewer than two observed outcomes produce an undefined estimated interval; affected replications are counted as unsuccessful rather than presented as zero.
- Metrics condition on successful replications for each method separately. Differential failures can distort comparisons. For manuscript tables, additionally report failure rates, paired common-success performance, and why methods fail; do not present conditional coverage as unconditional.
- True hidden Y and true observation probability are exported strictly for simulation diagnostics. The estimator fits never need the hidden Y or true probability. A validation test replaces missing Y with NaN and checks all estimates are unchanged.

## 3. Validation

See VALIDATION_RESULTS.txt for actual results of deterministic smoke tests and Monte Carlo benchmarks. Automated tests examine exact reproducibility, identical CC/MI estimates, error decompositions, coverage bounds, fully observed samples, calibration, deliberately misspecified nuisance models, and edge settings. They also test for masked-Y invariance and independence from batch size. These benchmarks are useful for detecting regressions; simulation agreement with theory is not a proof of implementation or inferential validity in all cases.

The original hosted version was tested interactively in a browser, including mechanism, sample-size, missingness, seed, replication count and model controls and recalculation. The downloadable revision was syntax-tested and its updated engine tested using Node.js; it has not undergone a new full end-to-end browser QA pass.

## 4. Suggested publication-quality extension

1. Include nonlinear outcomes and additional covariates, interactions and correlations. Factorially vary sample size, missingness, overlap, and nuisance-model correctness.
2. Add explicit true-propensity and fully observed benchmarks with clearly labelled oracle status. Compare Hájek IPW separately. Add regression imputation and properly pooled multiple imputation as distinct methods.
3. Add MNAR sensitivity analyses under explicitly specified selection or pattern-mixture identification assumptions; do not treat MAR-based AIPW as an MNAR remedy.
4. Add paired comparisons of per-replication squared errors, Monte Carlo SEs for performance metrics, and prespecified failed-fit policies. For example, at true 95% coverage, B = 1000 gives MCSE about 0.0069; choose B to meet precision objectives.
5. Use a separate simulation engine in R or Python to cross-check representative datasets, variance estimates and benchmark scenarios. Archive executable scripts and results with software versions.
6. Define any proposed new estimator mathematically, test its special cases, and establish theoretical assumptions/limits before drawing comparative conclusions. A bespoke BET method is not implemented here because its exact manuscript definition and target were not supplied in this request.

## References

Rubin (1976), Biometrika 63(3), 581–592, doi:10.1093/biomet/63.3.581.
Bang and Robins (2005), Biometrics 61(4), 962–973, doi:10.1111/j.1541-0420.2005.00377.x.
Morris, White and Crowther (2019), Statistics in Medicine 38(11), 2074–2102, doi:10.1002/sim.8086.

These references support the general missingness, double robustness, and simulation evaluation foundations; they do not certify this application.

## Research edition 1.2

The running dashboard also reports 95% Wilson Monte Carlo intervals for empirical coverage, including when coverage is zero or one. It separates method-specific successful runs from a paired common-success comparison. The paired difference in squared error uses the sample standard deviation of within-replication squared-error differences divided by the square root of the common-success count; an approximate normal interval is supplied, not a hypothesis test or a confidence interval for μ. Common-success comparisons still condition on successful fitting and cannot repair systematic nonconvergence.

The scenario grid retains the same seed in each scenario. Because nuisance-model fitting does not consume random draws, the four MAR nuisance-model combinations use identical X, Y, R samples. Mechanism comparisons use matched X, Y and latent uniforms but different selection probabilities. No pairwise cross-scenario interval is asserted. The scenario table reports method-specific valid denominators. Scientific claims about double robustness apply only to MAR with identification, positivity and appropriate regularity (and nonzero missingness/selection when discussing misspecification). The complete-case probability limit is evaluated by Gaussian integration; the full-data sample mean oracle RMSE is exactly sqrt(3.25/n).


## Academic edition 1.3: additions

**Regression imputation:** Let mhat(X) be the fitted observed-case OLS mean. The completed-data mean is n^{-1} sum [R Y + (1-R)mhat(X)]. Because OLS includes an intercept, the observed residuals sum to zero, giving equality to the marginal mean of fitted predictions among all X. Under MAR, if the conditional mean is correctly specified, this targets μ. The SE is not the naive completed-data SE; it accounts for estimation of γ through the OLS score and derivative Dγ = n^{-1}sum (1-R)w.

**Hájek IPW:** The estimate is sum RY/phat divided by sum R/phat. Let W=R/phat and h_i=W_i(Y_i−μhat). With Hβ denoting the negative propensity-score Jacobian and sβ the logit score, the estimated influence contribution is (h_i+Dβ' Hβ^{-1}sβ_i)/mean(W), with Dβ=−mean[h_i(1−phat_i)z_i]. Its sample SD divided by sqrt(n) estimates the SE. The ratio is consistent under MAR and correct propensity, subject to integrability and regularity. It is not guaranteed to improve RMSE relative to HT IPW.

**Weight diagnostics:** Each successful propensity fit reports minimum fitted π over all units, observed maximum inverse-probability weight, and Kish effective sample size (sum W)^2/sum W^2. Relative ESS divides by the number observed. The dashboard reports the median ESS and relative ESS and tails of minimum propensity and maximum observed weight. If all outcomes are observed, weights are one by the specified convention. Weight diagnostics are not an inferential test of positivity; strong finite-sample imbalance warrants scrutiny. Failed fits have missing diagnostics, not zeros.

**Rate scenario:** Compares target missingness 10%, 30%, 50%, and 70% under selected mechanism and nuisance models, retaining the same underlying random numbers and seed. Metrics are method-specific, with valid denominators. The paired table uses common successful replications for same-scenario estimator contrasts.

**Validation status:** Statistical tests and Node VM interface-wiring tests passed. The code is fully static and uses no dependency or external APIs. No new live browser rendering was available for this release; inspect desktop and mobile layouts locally before publication. These are tests of this finite simulation family, not independent statistical peer review.

An independent Python/SciPy check is included in crosscheck.py. It fits logistic scores using a separate root solver and OLS using a separate least-squares solver, then numerically differentiates the full stacked estimating equations. The resulting point estimates and sandwich SEs for RI, HT IPW, Hájek and AIPW, plus weight diagnostics, agreed with the JavaScript implementation within the declared numerical tolerances on five representative settings. This is an implementation cross-check, not a general validity proof.
