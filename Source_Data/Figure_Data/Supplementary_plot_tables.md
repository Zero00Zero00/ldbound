# Supplementary table inputs used in the figure builder

## Supplementary Table S7. Chromosome 22 multi-engine ablation and numerical feasibility

Two hundred $K=20$ windows (100 EUR, 100 AFR) contained 400 simulated signals. Signals and summary draws were shared across arms. The panel mismatches were FIN vs. non-FIN EUR and YRI vs. non-YRI AFR. The variant frequencies were in (0.02, 0.98) in both inputs. Reference bootstrap draws used 500 records sampled with replacement from the complementary panel. Both rRSS inputs use that nominal draw size as R_finite. The same individual can occur more than once, and the projection does not supply a new sampling calibration. The simulation used two signed effects per window with absolute magnitude uniform on [0.035, 0.06] and a discovery $Z$ scale corresponding to 35,000 observations. Standard and robust SuSiE used the parameters in the main Methods. CARMA v1.0 used five effects, the outlier switch, lambda 1 and fixed locus seeds. RSparsePro_LD v1.0.0 (5990896) used five effects, coverage threshold 0.95 and minimum and maximum LD thresholds 0.7 and 0.2 as archived. Paired contrasts resampled loci within ancestry 5,000 times.


| Method & LD Input | Fail / SER Fallback | Causal Recall ($U_l/400$) | $J_l$ / TP-CS / FP-CS | Pooled False-CS (%) | Paired $\Delta$Recall / $\Delta$False-CS [95% CI] |
| :--- | :---: | ---: | :---: | ---: | :--- |
| `SuSiE_Oracle` (v2.0.0, $\mathbf{R}_{\text{true}}$) | 0 / 0 | 85.8% (343) | 360 / 333 / 27 | 7.5 | In-sample LD reference |
| `SuSiE_Raw` (v2.0.0, $\mathbf{R}_{\text{ref}}$) | 9 / 0 | 74.5% (298) | 440 / 292 / 148 | 33.6 | Baseline |
| `SuSiE_PSD_only` (Higham, $\varepsilon = 10^{-4}$)\* | 9 / 0 | 74.2% (297) | 439 / 291 / 148 | 33.7 | 0.00 pp / 0.00 pp (vs v0.14.2 Raw) |
| `SuSiE + estimate_s_rss` (v2.0.0) | 1 / 0 | 79.8% (319) | 442 / 313 / 129 | 29.2 | Median $\hat{s} = 0.0411$ |
| **`SuSiE + Fréchet–PSD` (v2.0.0)** | **0 / 0** | **80.0% (320)** | **435 / 313 / 122** | **28.0** | **+5.50 [+2.00, +9.25] / −5.59 [−9.36, −1.95]** |
| `SuSiE-rRSS` (v2.0.0, `eb_mix`) | 0 / 29 | 73.0% (292) | 339 / 284 / 55 | 16.2 | Mismatch-robust baseline |
| **`SuSiE-rRSS + Fréchet–PSD` (v2.0.0)** | **0 / 7** | **76.5% (306)** | **356 / 299 / 57** | **16.0** | **+3.50 [+0.50, +6.50] / −0.21 [−2.38, +2.21]** |
| `CARMA_Raw` (v1.0, seeded) | 2 / — | 60.0% (240) | 375 / 239 / 136 | 36.3 | Baseline |
| **`CARMA + Fréchet–PSD` (v1.0, seeded)** | **0 / —** | **73.0% (292)** | **382 / 289 / 93** | **24.3** | **+13.00 [+8.75, +17.25] / −11.92 [−16.62, −7.01]** |
| `RSparsePro_Oracle` ($\mathbf{R}_{\text{true}}$) | 0 / — | 66.2% (265) | 285 / 254 / 31 | 10.9 | In-sample LD reference |
| `RSparsePro_Raw` (v1.0.0) | 0 / — | 60.0% (240) | 296 / 231 / 65 | 22.0 | Baseline |
| `RSparsePro + Fréchet–PSD` (v1.0.0) | 0 / — | 61.8% (247) | 300 / 238 / 62 | 20.7 | +1.75 [−0.25, +3.75] / −1.29 [−4.00, +1.25] |

\*Higham PSD-only ablation, `SuSiE_EstVar_Raw` (74.8% recall, 34.5% false-CS, 8 fails), and `SuSiE_NaiveKrigPrune` (40.0% recall, 57.3% false-CS) were evaluated under `susieR` v0.14.2 where `SuSiE_Raw` gave 297/400 (74.2%) and `SuSiE + Fréchet–PSD` gave 320/400 (80.0%, +5.75 / −5.50 pp).

Pairwise clipping yielded any negative eigenvalue in 129/200 and a minimum eigenvalue below −10⁻⁸ in 33/200. Joint projection reduced Frobenius distance to the finite target in 182/200 and in 350/350 haplotype-based positive controls; these are separate checks. The PSD-only ablation is versioned separately from the principal v2.0.0 comparison. The projection defaults for K < 100 used tolerance 10⁻⁷ and at most 200 iterations, with the archived EUR_046 retry allowing 2,000. The routine for larger windows used 10⁻⁴ and a cap of 500. The archived runs checked box residuals, unit diagonal and minimum eigenvalue after eigenvalue flooring and minimal identity shrinkage (Supplementary Table S13).

## Supplementary Table S1. Directional decisions across three effective-moment regression models
| Regression Model | Causal Architecture | Point retained (%) | Point E/N (%) | Point pair error (%) | Box retained (%) | Box E/N (%) | Box pair error (%) |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sample OLS | `all_null` | 74.4 | 74.38 | 100.0 | 0.0 | 0.00 | 0.00 |
| Sample OLS | `single_causal` | 71.9 | 22.12 | 44.2 | 32.5 | 0.00 | 0.00 |
| Sample OLS | `weak_boundary` | 80.6 | 3.62 | 7.0 | 9.0 | 0.00 | 0.00 |
| Sample OLS | `concordant_dual` | 90.5 | 0.00 | 0.0 | 35.8 | 0.00 | 0.00 |
| 5-PC Covariate | `all_null` | 73.1 | 73.12 | 100.0 | 0.0 | 0.00 | 0.00 |
| 5-PC Covariate | `single_causal` | 70.1 | 20.50 | 41.0 | 28.5 | 0.12 | 0.25 |
| 5-PC Covariate | `weak_boundary` | 78.4 | 3.38 | 6.8 | 6.2 | 0.00 | 0.00 |
| 5-PC Covariate | `concordant_dual` | 88.6 | 0.00 | 0.0 | 31.5 | 0.00 | 0.00 |
| Kinship LMM ($h^2 = 0.5$) | `all_null` | 73.1 | 73.12 | 100.0 | 0.0 | 0.00 | 0.00 |
| Kinship LMM ($h^2 = 0.5$) | `single_causal` | 66.2 | 17.12 | 34.2 | 22.6 | 0.00 | 0.00 |
| Kinship LMM ($h^2 = 0.5$) | `weak_boundary` | 74.8 | 4.00 | 7.8 | 5.0 | 0.00 | 0.00 |
| Kinship LMM ($h^2 = 0.5$) | `concordant_dual` | 85.1 | 0.00 | 0.0 | 20.4 | 0.00 | 0.00 |

### S2a. Locus-Level QC Complementarity Across Five Reference Regimes (100 $K = 20$ chr22 Windows per Regime)
| Regime | Med `max_viol` | P95 `max_viol` | `ldbound` (`tol=1e-6`) | `GCTA-0.20` | `GCTA-0.05` | `SLALOM` | `kriging_rss` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `N0_Haplotype` (exact matched) | **0.0000** | **0.0000** | **0.0%** | — | — | — | — |
| `N0_Diploid_N99` (finite HWE) | 0.1143 | 0.1806 | 100.0% | 0.0% | 0.0% | 64.0% | 29.0% |
| `N1_SamePop_N500` (indep. draw) | 0.1044 | 0.1799 | 100.0% | 0.0% | 39.0% | 73.0% | 93.0% |
| `M2_Subpop_OOB` (FIN vs non-FIN) | 0.1372 | **0.3201** | **100.0%** | 5.0% | 87.0% | 74.0% | 89.0% |
| `M3_Subpop_InBounds` (in-bounds) | 0.0000 | 0.0000 | **0.0%** | 0.0% | 0.0% | **74.0%** | **64.0%** |

### S2c. Reference Panel Sample-Size Scaling Across Four Simulation Regimes (16-point series)
| Series (Mean Across 3 Causal Architectures per Regime) | $N_{\mathrm{ref}} = 250$ (%) | $N_{\mathrm{ref}} = 500$ (%) | $N_{\mathrm{ref}} = 1{,}000$ (%) | $N_{\mathrm{ref}} = 2{,}500$ (%) |
| :--- | :---: | :---: | :---: | :---: |
| Same-pop rare *cis* (`rare_cis_same_pop`) | 47.73 | 29.70 | 15.18 | 5.83 |
| Subpop rare *cis* (`rare_cis_subpop_mismatch`) | 46.20 | 32.16 | 19.08 | 13.08 |
| 1000G FIN vs. EUR (low-freq) | 36.31 | 36.46 | 32.75 | 33.42 |
| 1000G FIN vs. EUR (common) | 33.08 | 30.19 | 33.92 | 31.92 |

### S5a. Retention and observed discordance at discrete operating points
| Decision Rule | Retained (`C/1,100`) | Coverage (%) [95% CI] | Discordances (`E/C`) | Selective Risk (%) [95% CI] | Uncond. Risk (`E/N`, %) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `All_Marginal` | 1,100 | 100.0 [100.0–100.0] | 9/1,100 | 0.818 [0.362–1.379] | 0.818 |
| `AbsZ_Top60pct` | 660 | 60.0 [56.8–63.6] | 5/660 | 0.758 [0.152–1.490] | 0.455 |
| `AbsZ_Matched79.6pct` | 876 | 79.6 [77.1–82.1] | **5/876** | **0.571 [0.117–1.129]** | 0.455 |
| `AbsZ_Ratio_Matched79.6pct` | 876 | 79.6 [77.6–81.8] | 1/876 | 0.114 [0.000–0.446] | 0.091 |
| `Point_Frechet_NoSE` (ablation) | 1,018 | 92.5 [90.9–94.0] | 0/1,018 | 0.000 (obs.; no events) | 0.000 |
| `ldbound_Gate2` ($\alpha = 0.001$) | 792 | 72.0 [68.5–75.4] | 0/792 | 0.000 (obs.; no events) | 0.000 |
| **`ldbound_Gate2` ($\alpha = 0.05$)** | **876** | **79.6 [76.6–82.3]** | **0/876** | **0.000 (obs.; CP upper 0.420%\*)** | **0.000** |
| `ldbound_Gate2` ($\alpha = 0.50$) | 947 | 86.1 [83.8–88.3] | 0/947 | 0.000 (obs.; no events) | 0.000 |

## Supplementary Table S16. Published marginal-to-conditional sign reversals
| # | Dataset | Assay ID | Gene | Var | GRCh38 `chr:pos` (Partner `chr:pos`) | Marginal $\hat{\beta}$ | Cohort Joint $\hat{\beta}$ | Gate 2 |
| :---: | :--- | :--- | :--- | :---: | :--- | :---: | :---: | :---: |
| 1 | deCODE SomaScan | `11187_11` | *CLEC12A* | 1 | `chr12:9965560` (`chr12:9984697`) | $-0.3800$ | $+0.3402$ | Unresolved |
| 2 | deCODE SomaScan | `13597_20` | *RAB31* | 1 | `chr18:9696168` (`chr18:9696477`) | $+0.1100$ | $-0.1227$ | Unresolved |
| 3 | deCODE SomaScan | `3216_2` | *PIGR* | 2 | `chr1:206945077` (`chr1:206937018`) | $-0.0500$ | $+0.0946$ | Unresolved |
| 4 | deCODE SomaScan | `3858_5` | *ACP1* | 1 | `chr2:256414` (`chr2:277003`) | $-0.0800$ | $+0.4276$ | Unresolved |
| 5 | UKB_Olink_EUR | `OID30783` | *TF* | 2 | `chr3:133762284` (`chr3:133760655`) | $-0.0940$ | $+0.2006$ | Unresolved |
| 6 | UKB_Olink_EUR | `OID30616` | *TBCA* | 1 | `chr5:77758979` (`chr5:77775879`) | $+0.0410$ | $-0.1058$ | Unresolved |
| 7 | UKB_Olink_EUR | `OID20666` | *IL12B* | 1 | `chr5:159297208` (`chr5:159346109`) | $-0.3030$ | $+0.1141$ | Unresolved |
| 8 | UKB_WGS_EUR | `tbc1d23` | *TBC1D23* | 2 | `chr3:100318800` (`chr3:100285273`) | $-0.0106$ | $+0.0726$ | Unresolved |
| 9 | UKB_WGS_EUR | `tex101` | *TEX101* | 1 | `chr19:43383205` (`chr19:43416460`) | $+0.0549$ | $-0.0403$ | Unresolved |

## Supplementary Table S10. OneK1K cohort-derived genotype reference comparison
| External panel | Standard matches to reference, raw / projected | Standard external-only sets, raw / projected | rRSS matches to reference, raw / projected | rRSS external-only sets, raw / projected | rRSS fallback, raw / projected |
|:---|---:|---:|---:|---:|---:|
| EUR (503) | 25 / 25 | 3 / 3 | 24 / 24 | 0 / 0 | 0 / 0 |
| FIN (99) | 22 / 23 | 33 / 32 | 20 / 17 | 1 / 1 | 1 / 3 |
| AFR (660) | 22 / 23 | 46 / 41 | 19 / 20 | 11 / 13 | 3 / 2 |
