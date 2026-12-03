# RHBM-GEM 固定域未銳化元素分類

**研究決策為 A — Objective Achieved。** 以八組固定 apoferritin 重建擬合的 B0（F1 Geometry、exact KNN、k=3、均勻投票）在 8DQV、9EVX、6CVM 的完整 CNOS 母群上同時通過逐來源 85% BA 與 Accuracy 門檻。最低 BA 為 **90.31269955300127%**，最低 Accuracy 為 **98.21428571428571%**，兩者均出現在 6CVM。這是固定 benchmark 上的結構輔助分類結果。 [正式 gate](docs/developer/classification-fixed-unsharpened/fixed_three_protein_acceptance_gate.json)

## A. Git and Environment

起始 `develop`、本機 upstream 和 GitHub `refs/heads/develop` 都是 `8d4ff37879f2d16237a2fdb623d801e43fd74071`。研究使用 `/Users/yslian/Project/em_map_analysis` 的現有 worktree，起始 working tree 乾淨。既有 detached worktree `d178/em_map_analysis` 保持原狀。Stage commits 見 R。正式驗收 revision 為 `3d376005`，回歸稽核 commit 為 `d751efa9`。收斂報告的 revision 由 `git log -1 --format=%H -- classification_fixed_unsharpened_report.md` 定位。

Release ON／ON 使用現有 UMAP、ROOT、Eigen、Boost 1.92 和 OpenMP。OFF／OFF 使用同一專案的 Release 構建。使用 macOS 本機工具鏈、SQLite 與 Python 標準函式庫。建構最多四個 jobs，CTest 依序排程，每個 case 可保留自身最多四個 workers。研究使用 `OMP_THREAD_LIMIT=4`、單層 OpenMP、單執行緒 Eigen 及 BLAS 環境設定。所有研究變更位於 developer tools 與文件。

## B. Previous Evidence Closure

核對 `9413fc1c`、`8b0cc319`、`8caff29c`、`fa4b3af1`、`e4077ca4`、`8d4ff378`。前次 frozen policy 的 tracked 和本機副本均為 `ceb15585357ec19720a02b2108733e6197abcd953aec0098444c6e9131a7613a`。舊版 MT-M0 採完整 Geometry top-51 後執行 strict 檢查，MT-M1 以訊號合格池重新擬合 Geometry metric，MT-M2 以完整 Geometry metric 在合格池搜尋。G1 fallback 的逐原子分支及等權 class Recall 歸因保留於歷史 artifacts。 [起始與歷史資料紀錄](docs/developer/classification-fixed-unsharpened/research_baseline_manifest.json)

| 歷史 CNOS／Y5 GS-D2 | G1 BA | MT-M0 BA | MT-M1 BA | MT-M2 BA | MT-M1-FB BA | Final coverage |
|---|---:|---:|---:|---:|---:|---:|
| 0.05 Å，20261203 | 84.37% | 0.00% | 66.56% | 66.61% | 86.12% | 100% |
| 0.10 Å，20261201 | 72.92% | 0.00% | 55.86% | 55.86% | 73.05% | 100% |

歷史物理模擬的 `12 / 192` 是計數錯誤。實際為 **11 條件、176 Map realizations、176 個合格且不同的 Joint IDs、148 個唯一 Map SHA-256**。PR0 每個 parent 的四種標籤共享 bytes。PR1 與 PR6-normalized 每個對應 realization 也共享輸入 bytes，各自有 Joint run。已逐一核對 Model／Map hash、4,224 個 truth rows、1,856 個分類記錄與 11 個條件。各已觀測條件的結果可用。 [對帳紀錄](docs/developer/classification-fixed-unsharpened/physical_simulation_inventory_reconciliation.json)

## C. Fixed Unsharpened Dataset Contract

十一組皆為指定本機 Model／Map pair，Map 與 Model bytes 均比對歷史 SHA-256。TD-U8 採既有 apoferritin manifest，VD-U3 採規格附件列出的三組絕對路徑。解析 mmCIF 沉積的 FSC 0.143 global resolution，十一組全在開區間 (0, 2.0) Å。Map MRC header 尺寸、spacing、軸序、origin 與起始格點一併鎖定。

| Source | Role | Resolution Å | Selected chains | Processing | Provenance | Admission |
|---|---|---:|---|---|---|---|
| 8RQB | TD-U8 | 1.09 | A,CB | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 7A6A | TD-U8 | 1.15 | A,EB | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 6Z6U | TD-U8 | 1.25 | A,YA | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 7A6B | TD-U8 | 1.33 | A,EB | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 6Z9E | TD-U8 | 1.55 | A,FB | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 6Z9F | TD-U8 | 1.56 | A,EB | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 7KOD | TD-U8 | 1.655 | A,Y | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 7VD8 | TD-U8 | 1.96 | A,PM | User-designated | 歷史指定 Map、SHA 相符 | Passed |
| 8DQV | VD-U3 | 1.52 | A,B,U,V | User-designated | 指定絕對路徑、SHA 相符 | Passed |
| 9EVX | VD-U3 | 1.71 | A,B | User-designated | 指定絕對路徑、SHA 相符 | Passed |
| 6CVM | VD-U3 | 1.90 | A,Y | User-designated | 指定絕對路徑、SHA 相符 | Passed |

本機檔案的完整 processing history 仍屬 user-designated。EMDB 核對提供沉積配對及 resolution 佐證。本機也保存 `emd_50019_sharpened.map`、`emd_7770_sharpened.map` 與 8DQV primary Map。正式 Joint 來源一律核對指定未銳化檔案的 bytes。只有 TD-U8 參與 statistical fitting，三組 VD-U3 都屬先前暴露過的固定 benchmark。Production Map normalization 是全圖單一倍率，本次指定檔案沿用其正常流程。 [固定清單](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_dataset_manifest.json) [EMD-27661](https://www.ebi.ac.uk/emdb/EMD-27661) [EMD-50019](https://www.ebi.ac.uk/emdb/EMD-50019) [EMD-7770](https://www.ebi.ac.uk/emdb/EMD-7770)

## D. Joint Evidence Preparation

| Source | Full CNOS targets | Joint run（前八碼） | Disposition | Qualified targets | Y2／Y5 coverage |
|---|---:|---|---|---:|---:|
| 8RQB | 1,519 | bdb3f6ac | Reused | 1,519 | 100% |
| 7A6A | 1,612 | 05f11b4e | Reused | 1,612 | 100% |
| 6Z6U | 1,557 | b65021d6 | Reused | 1,557 | 100% |
| 7A6B | 1,580 | 7dcdbeb8 | Reused | 1,580 | 100% |
| 6Z9E | 1,570 | 4e618336 | Reused | 1,570 | 100% |
| 6Z9F | 1,590 | 253d89f6 | Reused | 1,590 | 100% |
| 7KOD | 1,482 | 61989eea | Reused | 1,482 | 100% |
| 7VD8 | 1,516 | bace4eee | Reused | 1,516 | 100% |
| 8DQV | 6,795 | 2f3d36a4 | Reused | 6,795 | 100% |
| 9EVX | 6,602 | 25d26d8c | Recomputed | 6,602 | 100% |
| 6CVM | 9,240 | 013e3d5a | Reused | 9,240 | 100% |

9EVX A/B 使用指定完整 deposited Model 與未銳化 Map 執行 production `potential_analysis`。6,602 個 Output Targets、1 個 accepted Buffer、4,493 個 Fixed Halo，accepted optimized points 中有 5 個 lower、14 個 upper width-bound points。Production run 完成 Joint qualification、Contributor Reconstruction、original-grid peeling 與 GroupingStage。Geometry 由各份完整 Model 的原始座標獨立計算。Median A／τ／M 只取同 run 的合格 optimized Output 與 Buffer，包含合格的 width-bound points。9EVX 的三項中位數為 163.50871158995767、0.74598054522454549、75.86002165184881。 [Joint 來源核對](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_joint_summary.json) [各 run 統計](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_run_local_statistics.csv)

## E. Element Inventory

| Role | Source | C | N | O | S | CNOS | 其他 selected 元素 |
|---|---|---:|---:|---:|---:|---:|---:|
| TD-U8 | 8RQB | 884 | 247 | 380 | 8 | 1,519 | 0 |
| TD-U8 | 7A6A | 888 | 249 | 470 | 5 | 1,612 | 0 |
| TD-U8 | 6Z6U | 888 | 249 | 415 | 5 | 1,557 | 0 |
| TD-U8 | 7A6B | 888 | 249 | 438 | 5 | 1,580 | 0 |
| TD-U8 | 6Z9E | 888 | 249 | 428 | 5 | 1,570 | 0 |
| TD-U8 | 6Z9F | 888 | 249 | 448 | 5 | 1,590 | 0 |
| TD-U8 | 7KOD | 884 | 247 | 343 | 8 | 1,482 | 0 |
| TD-U8 | 7VD8 | 886 | 248 | 375 | 7 | 1,516 | 0 |
| TD-U8 | 合計 | 7,094 | 1,987 | 3,297 | 48 | 12,426 | 0 |
| VD-U3 | 8DQV | 4,141 | 1,102 | 1,513 | 39 | 6,795 | 0 |
| VD-U3 | 9EVX | 4,328 | 1,096 | 1,150 | 28 | 6,602 | 0 |
| VD-U3 | 6CVM | 5,184 | 1,450 | 2,567 | 39 | 9,240 | 0 |

TD-U8 的 CNO 數量為 12,378，與歷史 inventory 一致。VD-U3 的 CNO 數量為 22,531。本次用 production mmCIF parser 的 deposited `label_asym_id` 與 canonical atom serial。固定 selected scope 的非氫元素皆屬 CNOS，完整 contributor Models 仍保有金屬和其他元素。鎖定檔逐來源保存 polymer／water／ligand-or-other strata，各列省略空 strata。用於分類的特徵為座標衍生 F1 或合格 run 的 Y2／Y5，元素標籤只用於監督分類及評估。 [鎖定清單及 strata](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_dataset_manifest.json)

## F. Existing-policy Baseline Screening

| Policy | 8DQV BA | 9EVX BA | 6CVM BA | Worst BA | Worst Accuracy | Joint gate |
|---|---:|---:|---:|---:|---:|---|
| B0 F1 k=3 | 91.45% | 98.02% | 90.31% | 90.31% | 98.21% | Passed |
| B1 F1 k=15 | 93.03% | 99.19% | 91.71% | 91.71% | 98.37% | Passed |
| B2 Y2 standalone | 50.83% | 53.06% | 38.06% | 38.06% | 57.15% | Failed |
| B3 Y5 standalone | 55.04% | 57.04% | 47.20% | 47.20% | 61.72% | Failed |
| B4 MT-M1-FB／Y2 | 98.04% | 98.70% | 97.02% | 97.02% | 98.58% | Passed |
| B5 MT-M1-FB／Y5 | 98.68% | 98.70% | 97.73% | 97.73% | 98.64% | Passed |

B1、B4、B5 使用 α=0.5。B4／B5 為 k=15、kg=51、Own Signal weight=0.1、peeling weight=0。B2／B3 沿用歷史 V-Y2／V-Y5 的 robust flags、MAD scaling 與 uniform voting，CNOS 的 k 分別為 3／9，CNO 都為 51。B0 到 B5 在每組均完整產生預測。B4 與 B5 在 8DQV、6CVM 高於 matched Geometry BA，在 9EVX 略低。Baseline 凍結先於首個有效外部推論。 [Baseline policy](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_baseline_policy_manifest.json) [逐來源結果](docs/developer/classification-fixed-unsharpened/fixed_baseline_source_results.csv)

## G. Eight-reconstruction Validation Design

| Reconstruction | Source | Experimental parent | CNOS targets |
|---|---|---|---:|
| APF-R01 | 8RQB | APF-G2 | 1,519 |
| APF-R02 | 7A6A | APF-G1 | 1,612 |
| APF-R03 | 6Z6U | APF-G1 | 1,557 |
| APF-R04 | 7A6B | APF-G1 | 1,580 |
| APF-R05 | 6Z9E | APF-G1 | 1,570 |
| APF-R06 | 6Z9F | APF-G1 | 1,590 |
| APF-R07 | 7KOD | APF-G3 | 1,482 |
| APF-R08 | 7VD8 | APF-G4 | 1,516 |

固定 LORO 使用 7 組 training、1 組 held out。程式核對 source disjoint、每顆 atom 恰好一次 outer evaluation、training class support，以及 56 個可用 inner contexts 的隔離。每折 transformations、MAD scalers、active columns、priors 和合格候選池都重新擬合於該折 training。八組屬同一 biological family。APF-G1 的五份重建仍共享或關聯 acquisition provenance。已比對 12,426 個訓練 identities 至歷史 homologous-site mapping，其中 1,409 個唯一 polymer sites，N 為 247，S 為 8，超過每 site 一筆的映射觀測共 9,376 筆。 [折清單](docs/developer/classification-fixed-unsharpened/apoferritin_reconstruction_fold_manifest.json) [Homologous-site 資料](docs/developer/classification-fixed-unsharpened/apoferritin_homologous_site_summary.json)

## H. Fixed-policy LORO Results

| CNOS policy | Mean BA | Worst BA | Pooled BA | Mean Accuracy | Coverage |
|---|---:|---:|---:|---:|---:|
| B0 | 95.84% | 92.79% | 96.24% | 98.41% | 100% |
| B1 | 97.42% | 93.14% | 97.62% | 98.33% | 100% |
| B2 | 57.07% | 37.49% | 56.05% | 67.83% | 100% |
| B3 | 61.37% | 38.16% | 60.67% | 71.98% | 100% |
| B4 | 97.22% | 93.77% | 97.29% | 98.71% | 100% |
| B5 | 96.84% | 93.90% | 96.78% | 98.75% | 100% |

| Held out | B0 BA | B1 BA | B2 BA | B3 BA | B4 BA | B5 BA |
|---|---:|---:|---:|---:|---:|---:|
| 8RQB | 98.95% | 99.36% | 43.95% | 54.82% | 99.33% | 96.16% |
| 7A6A | 97.67% | 97.88% | 66.06% | 68.26% | 98.62% | 98.57% |
| 6Z6U | 92.79% | 93.14% | 67.89% | 69.50% | 93.77% | 93.90% |
| 7A6B | 93.50% | 93.60% | 66.99% | 70.32% | 94.16% | 94.20% |
| 6Z9E | 92.86% | 98.29% | 63.20% | 65.45% | 98.56% | 98.56% |
| 6Z9F | 92.91% | 98.03% | 60.50% | 68.08% | 98.20% | 98.28% |
| 7KOD | 99.19% | 99.36% | 50.45% | 56.39% | 96.06% | 96.06% |
| 7VD8 | 98.83% | 99.71% | 37.49% | 38.16% | 99.10% | 99.03% |

完整結果包括 CNO、逐元素支持量、confusion、prediction coverage 和 matched controls。 [各折數值](docs/developer/classification-fixed-unsharpened/apoferritin_reconstruction_fold_results.csv) [本機逐元素結果](local/classification-fixed-unsharpened/reconstruction-validation/apoferritin_reconstruction_element_results.csv)

## I. Nested Optimization

**Not Run。** B0、B1、B4、B5 已通過外部逐來源聯合門檻。Baseline freeze 已登錄候選 grid、啟動規則及 deterministic tie ordering。此次執行六項固定政策的八折 LORO 與四群 holdout。

## J. Four-parent Sensitivity

| Policy | Eight-reconstruction BA | Four-parent BA | LORO − parent |
|---|---:|---:|---:|
| B0 | 95.84% | 97.42% | −1.59 pp |
| B1 | 97.42% | 97.79% | −0.37 pp |
| B2 | 57.07% | 46.26% | +10.80 pp |
| B3 | 61.37% | 52.69% | +8.69 pp |
| B4 | 97.22% | 96.93% | +0.29 pp |
| B5 | 96.84% | 96.12% | +0.72 pp |

兩種等權平均的單位分別為 reconstruction 和 experimental parent。APF-G1 holdout 的 training pool 同時排除五組相關重建。B0 的 pooled BA 分別為 96.24% 與 95.58%，等權平均與 pooled 的排序反映兩種不同 estimands。Shared acquisition 與 homologous-site 依賴仍存在。 [分組數值](docs/developer/classification-fixed-unsharpened/apoferritin_grouping_comparison.csv)

## K. Frozen Final Policy

Freeze commit `f1ebfec8`，manifest SHA-256 `9533f805e7eb8173b03501acc8a8906b4379bc926d18122b2e0245f702c4b9f8`。採 **Fixed-benchmark-based policy selection**，選定已在 baseline 預凍結的 B0。八組 TD-U8 的全部合法 CNOS identities 用於擬合 F1 的兩個 active columns。使用 S0 MAD、k=3、α=0、kg=0、Own Signal 與 peeling weight 均為零。均勻投票，距離相同時以 PDB accession 與 serial 決定鄰居順序，再用 canonical C/N/O/S 類別順序處理平票。B0 只有 Geometry branch。Manifest 保存 CNOS／CNO 的確切 scaler、empirical priors、source fingerprints、Joint IDs 與訓練 serial ranges；α=0 時 priors 對投票無作用。正式驗收核對 baseline 位元組、training state、target identities 與預測 SHA-256 後重用 B0 及對照政策的原始預測。 [最終凍結政策](docs/developer/classification-fixed-unsharpened/fixed_unsharpened_frozen_policy_manifest.json)

## L. Final Three-protein Validation

| Source | Targets | Accuracy | BA | Macro F1 | Final coverage | Joint gate |
|---|---:|---:|---:|---:|---:|---|
| 8DQV | 6,795 | 99.03% | 91.45% | 94.64% | 100% | Passed |
| 9EVX | 6,602 | 99.24% | 98.02% | 98.83% | 100% | Passed |
| 6CVM | 9,240 | 98.21% | 90.31% | 93.32% | 100% | Passed |

三組 **Accuracy gate、BA gate、joint gate 均通過**。最小 Accuracy 為 9,075／9,240。最小 BA 約為 0.9031269955300127。判定在顯示四捨五入前使用由實際 support 和正確數構成的精確分數。BA 僅平均有真實 support 的 classes，Accuracy 分母包含完整固定母群。CNO 對照的 B0 BA 為 98.85%、98.59%、98.22%，依序對應 8DQV、9EVX、6CVM。 [驗收檔](docs/developer/classification-fixed-unsharpened/fixed_three_protein_acceptance_gate.json)

## M. Per-element Results

以下為最終 B0。Confusion 欄依序為預測 C、N、O、S、Unavailable。三組均具四類真實 support。

| Source | Truth | Support | Recall | Precision | F1 | Confusion |
|---|---|---:|---:|---:|---:|---|
| 8DQV | C | 4,141 | 99.47% | 98.94% | 99.21% | 4119, 22, 0, 0, 0 |
| 8DQV | N | 1,102 | 97.10% | 97.99% | 97.54% | 32, 1070, 0, 0, 0 |
| 8DQV | O | 1,513 | 100% | 100% | 100% | 0, 0, 1513, 0, 0 |
| 8DQV | S | 39 | 69.23% | 100% | 81.82% | 12, 0, 0, 27, 0 |
| 9EVX | C | 4,328 | 99.95% | 98.90% | 99.43% | 4326, 2, 0, 0, 0 |
| 9EVX | N | 1,096 | 95.71% | 99.81% | 97.72% | 47, 1049, 0, 0, 0 |
| 9EVX | O | 1,150 | 100% | 100% | 100% | 0, 0, 1150, 0, 0 |
| 9EVX | S | 28 | 96.43% | 100% | 98.18% | 1, 0, 0, 27, 0 |
| 6CVM | C | 5,184 | 98.03% | 98.83% | 98.43% | 5082, 99, 3, 0, 0 |
| 6CVM | N | 1,450 | 96.55% | 93.40% | 94.95% | 47, 1400, 3, 0, 0 |
| 6CVM | O | 2,567 | 100% | 99.77% | 99.88% | 0, 0, 2567, 0, 0 |
| 6CVM | S | 39 | 66.67% | 100% | 80.00% | 13, 0, 0, 26, 0 |

這項驗收的門檻為來源層級指標。8DQV 與 6CVM 的 S Recall 分別為 69.23% 與 66.67%。 [完整元素指標](docs/developer/classification-fixed-unsharpened/fixed_three_protein_element_results.csv) [完整 confusion matrices](docs/developer/classification-fixed-unsharpened/fixed_three_protein_confusion_matrices.csv)

## N. Geometry and Signal Attribution

| Source | Geometry B1 BA | Y2／Y5 standalone BA | B4／B5 integrated BA | B4／B5 hybrid BA | Matched signal ΔBA |
|---|---:|---:|---:|---:|---:|
| 8DQV | 93.03% | 50.83%／55.04% | 98.04%／98.68% | 98.04%／98.68% | +5.01／+5.65 pp |
| 9EVX | 99.19% | 53.06%／57.04% | 98.70%／98.70% | 98.70%／98.70% | −0.50／−0.49 pp |
| 6CVM | 91.71% | 38.06%／47.20% | 97.02%／97.73% | 97.02%／97.73% | +5.30／+6.01 pp |

Geometry、Y2、Y5、共同合格、integrated 與 final coverage 在三組均為 100%，fallback coverage 為 0%。Y2／Y5-qualified training identities、Geometry scaler 與 priors 都和 full G1 一致。相同 Geometry 候選搜尋提供 top-51，integrated 政策藉由 Own Signal 重新排序後取 top-15。匹配對照 B4-G、B5-G 逐目標等同 B1，training-pool effect 與 fallback recovery 均為零。8DQV 與 6CVM 的 BA 增益主要來自 S Recall。9EVX 兩個 signal representations 均引入較多原可正確分類的 C 或 N 錯誤。此表的增益以相同 k、α、母群和 Geometry 基準計算。 [逐元素增益與錯誤轉移](docs/developer/classification-fixed-unsharpened/fixed_three_protein_signal_attribution.csv)

## O. Targeted Failure Diagnosis

**Not Run。** B0 在三組皆通過聯合門檻，P5L.6 的啟動條件沒有發生。兩個 standalone signal 政策仍保留為物理訊號對照。

## P. Performance and Regression

9EVX production fit 為 367.87 s，使用四個 workers。可重現的十一來源 evidence profiling 共 42.79 s，其中輸入及 SHA-256 核對 22.52 s、Joint 核對 19.94 s、run-local statistics 0.084 s、feature extraction／輸出 0.237 s。重播使用既存 Joint snapshots。Production JCE 的 peak RSS 在此 macOS 沙箱內無可用量測，`time -l` 的 `sysctl kern.clockrate` 被拒，已保存的 qualified Joint snapshot 可獨立讀取。 [計時與執行 metadata](docs/developer/classification-fixed-unsharpened/classification_experiment_metadata.json)

四 workers 的 frozen baseline 重播 4.50 s，其中資料載入 0.042 s、Geometry fit 0.003 s、Signal fit 0.022 s、neighbor search 1.90 s、reranking 0.132 s、voting 0.092 s。八折與四群合計 4.81 s。四 workers 的程序累計 child peak RSS 為 598,523,904 bytes。正式驗收重用已預凍結的推論。 [分折計時](local/classification-fixed-unsharpened/regression/workers-4/folds/apoferritin_reconstruction_timings.csv)

Release ON／ON CTest 為 24／24（52.66 s），OFF／OFF 為 23／23（35.51 s）。既有 Python label-invariance／qualification 測試為 8／8。131 個 mixed-cohort 工件全部重算，對 pinned 參考結果逐位元相同。UMAP 在 1、2、4 workers 各自與同 worker count 的歷史 CSV 和 metadata 逐位元相同。 [ON／ON 記錄](local/classification-fixed-unsharpened/regression/ctest-release.log) [OFF／OFF 記錄](local/classification-fixed-unsharpened/regression/ctest-classification-no-umap.log) [131 項逐檔比對](local/classification-fixed-unsharpened/regression/mixed-parity.csv)

固定研究工具於兩種 Release 組態均通過建構，developer Python 測試 16／16。依序使用 1、2、4 workers，逐目標 predictions、鄰居排序、raw votes、adjusted scores、fallback 分支、折與其 fitted states 均逐位元一致。十二種 frozen manifest 篡改及 Joint run ID 不符均被拒。原始 target inventory、F1／Y2／Y5、run-local medians 與正式 gate 重播一致。歷史 v1／v2／v3、V5 clean MT-M0／M1／M2 與保存的物理分類結果也通過逐位元 replay。 [固定研究驗證](local/classification-fixed-unsharpened/regression/final-evidence-verification.log) [歷史回歸](local/classification-fixed-unsharpened/regression/production-regression.log)

## Q. Scientific Conclusions

1. 正式資料為指定的十一組未銳化檔案，處理 provenance 等級均為 user-designated。9EVX 有單獨合格的 A/B Joint run。所有 fitting 只使用 TD-U8。
2. 八組 reconstruction LORO 和四個 experimental parents 都可重現。每組重建和共享 homologous sites 的關係保留在 provenance，差異反映分組與加權方式。
3. Geometry-only 已足以通過三組 85% 聯合門檻。Y2／Y5 standalone 在本域出現 38.06% 至 57.04% CNOS BA。
4. Own Signal 的 matched BA 增益依來源而變，在 8DQV、6CVM 為正，在 9EVX 略負。MT-M1-FB 值得保留為訊號整合與缺失處理的研究對照。
5. 三個驗收來源全部通過。B0 為最簡單的達標政策，達標後停止新 features、複雜分類器及選參。可以進入下一階段 Production Integration 研究規劃，屆時須檢視低 S support 及既有 benchmark exposure。

## R. Roadmap 驗收總表

| Phase | Implementation | Numerical tests | Integration tests | Scientific validation | Commit |
|---|---|---|---|---|---|
| P5L.0 | Passed | Passed | Passed | 11／176 correction | `0a6d70e0` |
| P5L.1 | Passed | Passed | Passed | 11 sources locked | `1faacd0d` |
| P5L.2 | Passed | Passed | Passed | 11 qualified runs | `0c8ad011` |
| P5L.3 | Passed | Passed | Passed | B0、B1、B4、B5 pass | `84ee74a0`、`4a8c1214`、`3f27115b` |
| P5L.4-A | Passed | Passed | Passed | 8 LORO／4 parents | `a70695c9` |
| P5L.4-B | Not Run | Not Run | Not Run | 已達標 | 依條件略過 |
| P5L.5 | Passed | Passed | Passed | 3／3 joint gate | `f1ebfec8`、`3d376005` |
| P5L.6 | Not Run | Not Run | Not Run | 已達標 | 依條件略過 |
| P5L.7 | Passed | 見 P | 見 P | Objective Achieved | 本報告 commit |

## S. 最終研究決策

**Fixed-domain classification objective achieved。** 收斂至 B0 Geometry-only 作最簡單可行研究候選。Y2、Y5、MT-M1-FB 及 matched controls 保留為具來源差異的訊號歸因與可用性研究證據。Production 整合屬後續研究範圍。

## 重現所需工件

建構 `classification_signal_representation` 後，以 `--fixed-targets` 和 `classification_fixed_sources.py` 產生鎖定 inventory。`classification_fixed_joint.py` 將指定既有 snapshots 與 9EVX A/B production run 綁至 dataset SHA-256，再以 `--fixed-evidence` 擷取 F1／Y2／Y5。舊 snapshots 和 9EVX 新資料庫都可由本機 Joint plan 定位。 [本機 Joint plan](local/classification-fixed-unsharpened/joint-evidence/joint_plan.json)

`--fixed-baseline` 的既有 `BASELINE_FREEZE` 引數啟用嚴格驗證，`REVISION` 用凍結 manifest 的 `revision` 欄位。`--fixed-folds` 使用同一份凍結檔重播八折及四群。`classification_fixed_final.py evaluate` 核對 final manifest 已提交、hash 相符與全體 canonical targets 已評估，再重建正式 gate。 [原始逐原子預測](local/classification-fixed-unsharpened/baseline-screening/fixed_baseline_query_predictions.jsonl) [本機正式驗收檔案](local/classification-fixed-unsharpened/fixed-validation) [本機回歸目錄](local/classification-fixed-unsharpened/regression)
