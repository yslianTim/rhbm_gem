# MAD-only ablation decision

**REJECTED.** P0 qualified the authorized 8TO5 holdout. P1 failed the frozen 6CVM Known Effective Accuracy gate. P2–P6 were not run. The 8TO5 classification results remain sealed. [Baseline and dataset qualification](baseline.md) · [Acceptance policy](acceptance-policy.json)

## Fixed regression benchmarks

The candidate was fitted from the same SQLite reference and calibration populations through the production feature extraction and training code in a temporary executable. The only experimental change was direct frozen MAD scaling of decoded Relative Integrated Magnitude during fit and inference. Both Integrated and Geometry rejection cutoffs were recalculated with the existing calibration policies.

| Dataset | Baseline Known Effective Accuracy | MAD-only Known Effective Accuracy | Delta (pp) | Absolute and engineering gates passed |
|---|---:|---:|---:|---:|
| 8DQV | 97.71% (6,601/6,756) | 97.60% (6,594/6,756) | −0.104 | 22/22 |
| 9EVX | 97.92% (6,437/6,574) | 98.02% (6,444/6,574) | +0.106 | 22/22 |
| 6CVM | 95.14% (8,754/9,201) | 94.75% (8,718/9,201) | −0.391 | 21/22 |
| Pooled | 96.72% (21,792/22,531) | 96.56% (21,756/22,531) | −0.160 | 22/22 |

The 95% 6CVM floor requires 8,741 correct decisions. The candidate fell short by 23. Its 0.391 pp decrease is within the separate 0.50 pp engineering tolerance. All 22,637 paired targets had the required features and produced finite scores with zero Unavailable outcomes. Pooled Other false acceptances increased from 5 to 6, with one new acceptance in 6CVM and no additional new accepts in 8DQV or 9EVX. Affected Other outcomes had no transitions to Ambiguous or Unavailable.

| 6CVM truth | Run | C | N | O | Unknown | Ambiguous | Unavailable |
|---|---|---:|---:|---:|---:|---:|---:|
| C | Baseline | 5,022 | 16 | 4 | 137 | 5 | 0 |
| C | MAD-only | 4,985 | 22 | 4 | 160 | 13 | 0 |
| N | Baseline | 43 | 1,348 | 0 | 23 | 36 | 0 |
| N | MAD-only | 44 | 1,348 | 1 | 21 | 36 | 0 |
| O | Baseline | 0 | 0 | 2,384 | 183 | 0 | 0 |
| O | MAD-only | 0 | 0 | 2,385 | 182 | 0 | 0 |
| Other | Baseline | 4 | 0 | 0 | 35 | 0 | 0 |
| Other | MAD-only | 5 | 0 | 0 | 34 | 0 | 0 |

Of the 6CVM known atoms, 47 lost a correct classification and 11 gained one. The raw candidate stayed the same for 40 losses and 10 gains, giving a net loss of 30 due to rejection. The remaining net loss of six occurred in cases where the raw candidate changed. The magnitude stratum at or above 2 produced 39 of the 47 losses. Candidate CSV replay at one worker matched the two-worker 6CVM CSV byte-for-byte (`dd6f9f93387719606ee1fec7bc6d10651dc3b336603307f9ed1319614285e9e9`).

## Model and numerical checks

The candidate has 12,378 references and an unchanged five-dimensional order. All four unaffected scalers, their coordinates, class priors and both calibration support populations were bitwise identical. Across the 22,637 queries, unaffected standardized coordinates, the 51 Geometry candidate identities and order, squared Geometry distances and class-conditional Geometry scores were bitwise identical. The Geometry cutoffs also matched bitwise.

| Integrated model state | Baseline | MAD-only |
|---|---:|---:|
| Magnitude MAD input median | 0.881373587019533 | 0.9995775874214741 |
| Magnitude MAD scale | 0.19221776534164176 | 0.2761364523244803 |
| C cutoff | 3.6553584527150527 | 4.231265477570497 |
| N cutoff | 4.857995268449024 | 5.758843355752210 |
| O cutoff | 7.327628950367584 | 6.374262050565971 |

An independent median/MAD computation on the exported original reference inputs agreed with the candidate magnitude fit and its largest coordinate. For 7VD8 atom 564, the physical magnitude ratio was approximately 6.30×10¹⁸ and the standardized coordinate changed from 224.22 to 2.28×10¹⁹. The squared difference remains representable. The atom appeared in 153 regression Geometry candidate sets and 29 Integrated-calibration Geometry candidate sets for each model. It appeared zero times in the Integrated top 15 or as a nearest class reference for rejection in either population. Those checks rule it out as a driver of the observed regression and Integrated cutoff changes.

The diagnostic probe checked actual and extreme finite inputs, overflow, subnormal squared gaps, projected exponent underflow, NaN, infinity, zero MAD, constant columns and empirical calibration. All checks passed. One- and two-worker candidate training produced byte-identical artifacts. The research candidate artifact SHA-256 is `9a2a4efc601e792056904ac93b158997eccbd3e2554d8fed83140422a90415f2`. Its payload SHA-256 is `553366292a29f131fec901ca692ccad1dfd2ba3570d04d20c1b21592073d15b2`.

Local evidence under `output/asinh-removal` includes the exact gate decisions, all four confusion matrices and class metrics in `ablation-regression.json`, raw paired prediction CSVs, candidate model and timings, and the invariance, numeric and 6CVM transition records in `diagnostics`.
