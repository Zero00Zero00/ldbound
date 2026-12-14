# ldbound

## Can my marginal regressions already settle the claim?

Start here for Box 1. Run these commands from this directory with Python 3.9+ and NumPy. No participant records, study correlations or other repository scripts are needed.

    python -m ldbound screen -i examples/marginals.json
    python -m ldbound screen -i examples/bounds.json -o decision.json
    python -m unittest discover -s tests -v

For an installation outside this directory use `python -m pip install .` and the command `ldbound screen -i path/to/pairs.json`. The two example JSON files can be copied anywhere. They describe the same MAGE family pair 323, using either marginal summaries alone or the cohort's archived outer bounds. They contain no matched outcome.

### Before running

Use a fixed pair with the same outcome, individuals, effect coding, covariate space (including intercept), model-based OLS standard errors and positive residual variances. Confirm these externally. A file cannot establish sample identity. The ordinary Student calibration also assumes independent homoscedastic Gaussian errors conditional on the design. Selection correction and the local error rate are the user's responsibility. Pooled studies with changing samples, robust standard errors, general mixed models and binary-trait summaries are not supported.

Use one JSON array element per unordered pair within a common analysis. Do not submit the same pair twice under different IDs. See examples/marginals.json for a complete template.

| Input | Meaning |
|---|---|
| pair | Unique nonempty string key, including the design if needed |
| model | Set to common_ols only after checking the assumptions |
| df | Marginal residual degrees of freedom n minus covariate rank minus one. The joint fit uses df minus one |
| alpha | Local two-sided interval error probability, e.g. 0.0025 for pair 323. Adjust for multiplicity before calling. For a TOST interval supply twice the local one-sided level |
| variants | Two objects with distinct string id, signed beta and positive se, each in the declared outcome units per effect allele |
| margin | Set from the scientific question before looking at the data. Positive for equivalence, nonnegative for directional claims |
| claim | Default equivalence requires both ends of the interval strictly within (−margin, margin). For above the lower end must exceed margin. For below the upper end must be below −margin. With margin 0 these are signed rejection claims |
| bounds | Optional outer [lower,upper] for the study correlation of the two residual genotypes. Use an independently justified bound, never a reference LD point or an unadjusted frequency range |
| counts and u | Alternative to bounds. For each variant give exact hard-call counts [n0,n1,n2] and coordinates u of its centred dosage projected onto the **same** orthonormal covariate basis divided by sqrt(n). Include the intercept coordinate. These vectors can be sensitive. Compute locally under the applicable access terms |

Use full precision. The command checks basic dimensions, positive variances and agreement of implied residual outcome variances when projections are supplied. It cannot verify that an outer bound is correct, that the two bases agree or that every admissible moment is attainable by integer pairings. Do not use rounded inputs to make a borderline decision.

### Read the answer

At margin 0.50, marginals alone give Q/Q. With cohort bounds the states are A/Q. Only target 72 still needs the correlation. Its support is approximately (−0.17862125, 0.11074211). Use the full output and endpoint flags. Set the margin in both example files to 0.25 to obtain X/X, or to 0.47 in the bounded example to obtain A/X. A/Q and Q/Q each cost one request if one numerical answer can be reused in both directions.

* A means all regular values support the chosen claim. X means no regular value supports it. An X for equivalence does not prove a large effect.
* Q means there are both supporting and nonsupporting values within the outer domain. Ask the data holder whether the adjusted correlation belongs to the union of the listed support intervals. A single Boolean answer need not settle both directions. The returned request_pairs counts each supplied pair once for a reusable numerical correlation. It is not a measure of privacy or cost.
* F means a contact is numerically uncertain. Review input precision or request the direct fit. An incompatible record returns an error. Either case appears in review_pairs, has null request count and causes exit status 2. Check these before acting. Fatal input errors also cause nonzero exit.
* inf_d and sup_d describe the extreme absolute interval endpoint over the regular domain for equivalence. Null sup_d denotes an unbounded upper limit. Boundaries are mathematical transitions. The command refers margins within a relative or absolute tolerance of 1e−10 at candidate contacts for review. Do not round a displayed endpoint into a decision.

The advanced Python interface is `from ldbound.decision import decide` followed by `decide(record)`. It uses rational parametrisation, decimal polynomial arithmetic and a decimal Student critical value. Treat extremely close membership boundaries as unresolved. It evaluates one specified claim per pair. For a direct fit, obtaining the fitted estimate and SE can be simpler.

## Other analyses

The older `ldbound check` command evaluates frequency-based sign stability and `ldbound project` performs external matrix projection. Neither supplies a study-matched OLS correlation. Run each command with --help for the file format.

## 1.1.3 numerical correction

The two-sided Student cutoff now uses a decimal incomplete beta calculation and bracketed inversion (62 working digits). Profiles retain the decimal cutoff. A large-df boundary example formerly returned two advance confirmations. It now requests the correlation. Use marginal residual df from 2 through 10,000,000 and a two-sided local level from 1e-12 inclusive to 1 exclusive. The numerical guard around contacts remains in effect. Failure to converge requires review. This implementation does not provide rigorous interval arithmetic.

For regular two-variant equivalence tests, `from ldbound.screen import marginal_floor` gives an optional exclusion bound. Supply the two slopes and their SEs in target, target SE, partner, partner SE order, then marginal df and local alpha. On the replay scale only exclude when the result exceeds the margin by more than 1e-10. Otherwise retain the direction for review or use the full screen. The lower bound cannot confirm equivalence. The screen command still evaluates full support.
