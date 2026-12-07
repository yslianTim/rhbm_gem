# Element Prediction MAD-only study

## P0 baseline and data qualification

The official baseline is `develop` commit `51bd1abe012f4f1da804c18cd1702744e228cd35`, matching the GitHub branch at the start of the study. [Frozen acceptance policy](acceptance-policy.json)

The baseline artifact is format 3, model `atom-cno-open-set-v1`, feature contract `F1N-Y5-v1`. Its file SHA-256 is `084dce15e7bec5cdc2e9db742d9b4982b144f3e0b7b6b21d97f61e9108706165`. Its payload SHA-256 is `0ffd432590d5610abe8ecfb5a015b8bca311bb3003578a04c9f70e6aeae567e0`. It contains 12,378 five-dimensional references with C/N/O counts of 7,094/1,987/3,297.

The six separately stored SQLite databases were recovered and matched their historical file digests. The shared SQLite container has a different current file digest. All 13 fixed datasets matched their historical per-atom feature files by SHA-256, along with documented model/map digests, populations and feature availability. The only recorded dataset identity difference was the current 7VD8 Joint run UUID `b5673a0c-e2c4-448a-9d7e-726af46db68c`, compared with the historical UUID `6a52235c-c109-4394-9e98-8dd645dfe48d`. A formal v3 CLI refit matched the original fitted binary64 state, reference identities and labels, class priors, both rejection views and calibration provenance exactly. Its training provenance UUID and resulting hashes differ. [Historical dataset and model evidence](../../developer/element-prediction-acceptance.json)

| Role | PDB / EMDB | Chains | Targets | Geometry | Own Signal |
|---|---|---|---:|---:|---:|
| Reference | 6Z6U / EMD-11103 | A, YA | 1,557 | 1,557 | 1,557 |
| Reference | 6Z9E / EMD-11121 | A, FB | 1,570 | 1,570 | 1,570 |
| Reference | 6Z9F / EMD-11122 | A, EB | 1,590 | 1,590 | 1,590 |
| Reference | 7A6A / EMD-11668 | A, EB | 1,612 | 1,612 | 1,612 |
| Reference | 7A6B / EMD-11669 | A, EB | 1,580 | 1,580 | 1,580 |
| Reference | 7KOD / EMD-22972 | A, Y | 1,482 | 1,482 | 1,482 |
| Reference | 7VD8 / EMD-31910 | A, PM | 1,516 | 1,516 | 1,516 |
| Reference | 8RQB / EMD-19436 | A, CB | 1,519 | 1,519 | 1,519 |
| Integrated calibration | 7N8O / EMD-24239 | A, B | 6,559 | 6,559 | 6,559 |
| Geometry calibration | 6V21 / EMD-21024 | A, Y | 1,490 | 1,490 | 0 |
| Regression | 8DQV / EMD-27661 | A, B, U, V | 6,795 | 6,795 | 6,795 |
| Regression | 9EVX / EMD-50019 | A, B | 6,602 | 6,602 | 6,602 |
| Regression | 6CVM / EMD-7770 | A, Y | 9,240 | 9,240 | 9,240 |

The Release CLI reproduced all 22,637 regression rows byte-for-byte, with zero Unavailable outcomes. The labeled copies, CLI metadata, runtime measurements, original binary64 state, training manifest and dataset fingerprints are staged locally under `output/asinh-removal`. [Historical performance, confusion matrices and production CSV digests](../../developer/element-prediction-acceptance.json)

| PDB | Predicted | Unknown | Ambiguous | Unavailable | Prediction CSV SHA-256 |
|---|---:|---:|---:|---:|---|
| 8DQV | 6,641 | 132 | 22 | 0 | `66d534ad92a9c9141afbb86b81640651b8145f2453f472286b6d9cf9d6628f44` |
| 9EVX | 6,477 | 109 | 16 | 0 | `2628eb3cee7cb35af1804b0c208c2f65eede2c586db946f6bcacc89e8c083d9f` |
| 6CVM | 8,821 | 378 | 41 | 0 | `1692e710289d8c14fe9b5b30fc22a9f39123ae4c4e38d31fe1031ddba873c2d7` |

## Superseded 9WAL holdout qualification

9WAL and EMD-65822 are a 1.67 Å mouse apoferritin reconstruction. The authors report a CRYO ARM 300/K3 acquisition for the PASR-on-ASR dataset. The frozen classifier provenance and reviewed study history do not include this reconstruction. The local shared database already contains JCE records for 9WAL. The intended scope is reconstruction-level transfer within apoferritin. Raw particle independence from every reference dataset remains unverified. [9WAL deposit](https://www.rcsb.org/structure/9WAL), [EMD-65822](https://www.ebi.ac.uk/emdb/EMD-65822), [Acquisition and processing study](https://journals.iucr.org/m/issues/2026/05/00/rq5016/)

The specified `emd_65822_unsharpened.map` matches the official primary deposit byte-for-byte. EMDB annotates it as a masked map and separately annotates the additional map as sharpened. The local sharpened file matches the additional map's reported grid and statistics. Of the specified map's 12,847,574 nonzero voxels, 9,346,832 exactly match their corresponding sharpened voxels. Every remaining voxel retains the sharpened voxel's sign and has magnitude at or below it within one float32 ULP, consistent with applying a mask to the sharpened map. The specified map therefore fails unsharpened qualification. The EMDB VA raw full map is a distinct input. [EMDB deposit metadata](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-65822/header/emd-65822-v30.xml), [EMDB validation analysis](https://www.ebi.ac.uk/emdb/va/help/)

| Input | SHA-256 |
|---|---|
| Specified 9WAL atomic model | `a5678f01366e110b5cb824eab08d81643dbb33951d345a3364e7bfce83013233` |
| Specified local map / decompressed official primary map | `b1f7a5f5c783b6405b1fe80fd5a25fdc50dfa7dc34426fef2a10742e540cdf2e` |
| EMDB VA raw full map | `d609cf3e96a2d1ae26c2a752fc5169ec97f06db9e0603bf76ac49158c66f9c02` |

9WAL classification was not run. The user selected 8TO5 as the replacement holdout before either model was evaluated for this study.

## 8TO5 holdout qualification

8TO5 / EMD-41435 is a 1.87 Å local C1 refinement of a cyanobacterial phycobilisome central rod disk, with raw micrographs archived under EMPIAR-11644. It provides a transfer case outside the apoferritin reference family. The identified acquisition is separate from the reference and calibration acquisitions. The local map header matches the archive's additional refined map, whose grid and statistics distinguish it from the primary sharpened deposit. Its file SHA-256 also matches the historical input. [EMDB metadata](https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-41435/header/emd-41435-v30.xml) · [PDB](https://www.rcsb.org/structure/8TO5) · [Acquisition and processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC10997198/)

The exact 8TO5 chain scope was previously evaluated under the legacy B4 policy after it was frozen at `7d0d6361`. The current policy was selected against the three fixed regression datasets at `5acb2ef6`. The frozen v3 training and calibration provenance exclude 8TO5. 8TO5 is a reused external reconstruction with a known prior evaluation, and its scores for this comparison remain sealed at P0.

On the specified A, B, M and N chains, the production `potential_analysis` command completed at four workers and passed global, component and target convergence. SQLite v28 passed `PRAGMA quick_check`. All 4,822 Output targets have Geometry and Own Signal. Their element counts are C 2,998, N 863, O 946, S 15. The run has one accepted Buffer, 1,778 Fixed Halo atoms, and 3 lower / 8 upper width-bound targets. The run-local median width is 0.8143913497772033 Å and median integrated magnitude is 60.19996526667792.

| Input or evidence | Fingerprint |
|---|---|
| Model SHA-256 | `4fa6496b80c71a765638d25b6faf619d4e021115cd14d6492f8a3d04d41ac7fc` |
| Unsharpened map SHA-256 | `90c5f817ed112644816614adc4322cdcb859d70d0d95767f8085d819ed063a1c` |
| SQLite SHA-256 | `51a06bde8ed5c0dc16b1cef860ef71c8e014c26ff632a4615fa4fe08d4b9c692` |
| Raw feature TSV SHA-256 | `6726b06e34698856de7534897996c819ad7c50d7f3fc134f9b5275f1fe35f46e` |
| Joint run ID | `a1269299-5a50-4500-a11d-add8c5a4262e` |

P0 **PASS** with the authorized 8TO5 scope and the previously frozen acceptance thresholds.

## Implementation inventory

The production nonlinear path consists of anchor fitting in `ClassificationModelTrainer`, anchor storage and serialized `function`/`anchor` fields in `FittedClassificationModel`, and `TransformNonlinearValue` plus its error type in `FeatureTransformation`. That module also defines `FeatureVector` and performs frozen Boost.JSON decimal decoding, both of which the classifier still needs. Its direct header consumers include the fitted state, KNN and rejection. The CMake source list, repository resource guard, bundled artifact and test fixtures consume the v3 contract. The public CLI, C++ and Python workflows use the same command and classifier. JCE sampling and feature derivation, MAD numeric safeguards, equal-weight distances and rejection rules are outside the proposed change.
