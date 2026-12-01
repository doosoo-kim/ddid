# ddid

`ddid` estimates counterfactual distributions and quantile treatment effects on the treated (QTT) in Stata 17 or later. It implements Gaussian imputation and three alternatives that relax its restrictions. The companion paper is *Gaussian Imputation for Distributional Difference-in-Differences with Aggregated Outcomes*, by Doosoo Kim and Jeffrey M. Wooldridge.

## Installation

To install the tagged release from GitHub once the `v0.8.1` tag is published, run these commands in a fresh Stata session.

```stata
net install ddid, from("https://raw.githubusercontent.com/doosoo-kim/ddid/v0.8.1") replace
which ddid
help ddid
```

For an offline installation, extract the ZIP and open Stata in the directory containing `ddid.pkg`. Then run the following.

```stata
net install ddid, from("`c(pwd)'") replace
which ddid
```

`which ddid` should report version `0.8.1` dated `30nov2026`. The separate Stata command accompanying Kim and Wooldridge (2025) has the same name. If an older copy takes precedence on your ado-path, check its location with `which ddid, all`. In this package, `method(kw)` requests the Kim–Wooldridge estimator.

## A two-period panel

Here `y` is the outcome, `treated` indicates the treated group at both dates, `post` identifies the second date, and `id` identifies units. Repeat the pretreatment covariates `x1` and `x2` on both rows for each unit.

```stata
ddid y x1 x2, group(treated) time(post) id(id) method(all) ///
    outcome(continuous) band(cdf) reps(999) seed(12345)
matrix list e(qtt)
```

| Estimator | Stata option | Imputation model |
| --- | --- | --- |
| Gaussian (default) | `method(gaussian)` | Parametric conditional means and variances with Gaussian shape |
| Sieve Gaussian | `method(sieve_gaussian)` | Flexible conditional means and variances with Gaussian shape |
| Flexible Link | `method(flexible_link)` | Parametric moments with a common estimated standardized distribution |
| Flexible DiD | `method(flexible)` | Flexible moments and covariate-dependent standardized distributions |

Sieve Gaussian and Flexible DiD use residual-based variance estimation by default. Gaussian and Sieve Gaussian estimate Gaussian-proxy QTTs. Giving those QTTs a causal interpretation requires the identifying and approximation conditions in the paper. To estimate how much the Gaussian restriction changes the reported QTT, request a paired comparison with `method(both) pair(gaussian flexible)`. The order gives Gaussian minus Flexible DiD.

## Confidence bands

The default is `vce(multiplier) band(cdf)`. Each independent panel receives one multiplier shared across thresholds and estimators. Each reported effect curve or paired comparison has its own simultaneous band.

| Application | Request | How the QTT band is constructed |
| --- | --- | --- |
| Continuous or discrete outcome | `band(cdf)` | Studentize the joint factual and counterfactual CDF process, shape the endpoints, invert each marginal band, and difference opposite quantile bounds. |
| Regular continuous quantiles | `outcome(continuous) band(studentized)` | Under the default multiplier bootstrap, `qttmethod(auto)` uses direct quantile influences for Flexible DiD and inverted CDF draws for Gaussian, Sieve Gaussian and Flexible Link. |
| Outcome on a known finite support | `method(finite_all) outcome(discrete) support(...) band(cdf)` | Fit Flexible Link and Flexible DiD on the complete outcome support and invert on that support. Include possible values with zero observed frequency. Flexible DiD here requires finite covariate cells. |

For `method(kw) vce(multiplier) band(cdf)`, studentization enters the CDF calibration. Inversion then produces the QTT band without dividing by a QTT standard error. Version 0.8.1 has no option for an entirely unstudentized multiplier band.

By default, marginal CDF inversion uses each fitted distribution's 2.5th–97.5th percentile outcome range. QTT reporting uses the 5th–95th percentiles. Change these separately with `ypercentiles()` or `yrange()` for the outcome domain and `qrange()` for the QTT range. Known finite support retains the complete outcome grid.

## Examples and documentation

| User guide | PDF | Editable LaTeX |
| --- | --- | --- |
| Quick guide. Start with a verified two-period example, compare the four estimators, and choose a band. | [Read the quick guide](docs/ddid_quick_user_guide.pdf) | [Quick guide source](docs/ddid_quick_user_guide.tex) |
| Full guide. Set up nuisance models, interpret paired and cohort effects, diagnose a fit, and use parallel workers. | [Read the full guide](docs/ddid_user_guide.pdf) | [Full guide source](docs/ddid_user_guide.tex) |

The release ZIP includes the guides in `docs/`. From Stata, `net get ddid` with the same `from()` used for installation retrieves the guides as ancillary files. Run it from the directory where you want those files.

- For a runnable example with generated data, start a fresh Stata session in the extracted repository root and run `do examples/panel.do`. The script clears data in memory. The [paired continuous](examples/paired_continuous.do) and [finite-support](examples/finite_support.do) templates show how to adapt the commands to your data.
- The [plain-text quick guide](docs/quick_guide.txt) covers estimation, inference and parallel workers. The [staggered adoption example](examples/staggered.do) aggregates cohort distributions by event time. The [reference guide](docs/reference_guide.txt) and [inference guide](docs/inference.txt) give option details and conditions. Inside Stata, use `help ddid`, `help ddid_worker`, and `help ddid_collect`.
- The [release notes](CHANGELOG.txt) describe the v0.8.1 standard-error change. The [test instructions](tests/README.txt) cover the bundled fixed-data checks.

## Citation and license

Please cite the companion paper and identify the software version as `ddid 0.8.1`. The release includes [citation details](CITATION.cff) and the [MIT license](LICENSE).
