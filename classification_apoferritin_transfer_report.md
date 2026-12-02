# Apoferritin-to-protein atom classification

本報告使用固定八組高解析度 apoferritin 開發元素分類器。主要內部指標為四個實驗群等權的端到端 balanced accuracy（BA）。本機明細保存在 `local/classification-apoferritin-transfer/`。

## A. Git 與環境

在既有 `develop` 工作樹執行，起始 HEAD 為 `045e4f48f294efd615f01ca29f8b3a089f03a3ce`，工作樹乾淨，GitHub 的 `develop` 同步。原有 detached 工作樹 `d178` 的 HEAD 為 `2833e712`。Release 工具使用 macOS arm64、AppleClang、CMake／Ninja 以及現有依賴。JCE 和分類各自排程，最多四個 workers。OpenMP 設定四個 threads 上限及一層平行。BLAS、Accelerate 和 Eigen 內部池通常為一。建立的階段 commits 見 O 節。 [Git 起點、結束時 HEAD 與環境](local/classification-apoferritin-transfer/classification_experiment_metadata.json)

## B. 高解析度適用範圍

真實資料研究的 admission 是 (0<d<2.0) Å，優先採用對應 Model／Map deposition 的 FSC 0.143 值。八組資料都符合。既有 7A5V 為 1.70 Å，保留已知 Joint certification failure。6XJX 為 4.60 Å，8TO2 為 2.00 Å，兩組均在適用範圍外。CIF 解析度、Map header sampling、local processing provenance 各自記錄。指定訓練檔名標示為 unsharpened，完整處理歷程與封存檔逐位元等效尚未確認。本次未進行 JCE Failure Audit，亦未修改 production JCE 或其 acceptance policy。 [來源清冊](docs/developer/classification-apoferritin-transfer/non_apoferritin_validation_manifest.json)

## C. 訓練 cohort 與實驗群

| PDB | EMDB | Å | 選鏈 | 實驗群 | JCE | C／N／O／S |
|---|---|---:|---|---|---|---|
| 8RQB | 19436 | 1.09 | A, CB | APF-G2 | Qualified | 884／247／380／8 |
| 7A6A | 11668 | 1.15 | A, EB | APF-G1 | Qualified | 888／249／470／5 |
| 6Z6U | 11103 | 1.25 | A, YA | APF-G1 | Qualified | 888／249／415／5 |
| 7A6B | 11669 | 1.33 | A, EB | APF-G1 | Qualified | 888／249／438／5 |
| 6Z9E | 11121 | 1.55 | A, FB | APF-G1 | Qualified | 888／249／428／5 |
| 6Z9F | 11122 | 1.56 | A, EB | APF-G1 | Qualified | 888／249／448／5 |
| 7KOD | 22972 | 1.655 | A, Y | APF-G3 | Qualified | 884／247／343／8 |
| 7VD8 | 31910 | 1.96 | A, PM | APF-G4 | Qualified | 886／248／375／7 |

開發資料全屬 apoferritin。五個 APF-G1 Model／Map 對應 EMPIAR-10591，包括粒子子集重建。APF-G2 為 EMPIAR-11866，APF-G3 為 EMPIAR-10588，APF-G4 的 raw-particle accession 未驗證。八組本機 Model 和 Map fingerprints 分別互異。各組 targets 為 7,909／1,519／1,482／1,516，APF-G1 佔 pooled training targets 的 63.65%。八組有 12,426 個 selected non-H targets，含 48 個硫原子。選取的第二條鏈主要是水。各來源 selected polymer sites 在來源內依序列位置與 atom name 檢查，未觀察到跨選鏈重複，同序列位點在重建間仍具有依賴。四個 outer folds 各有三個 inner folds，inner training 的硫支援為 15–33 顆。混合舊 cohort 的訓練入口測試拒絕 6CVM。 [實驗群證據](docs/developer/classification-apoferritin-transfer/apoferritin_experimental_group_audit.json) [本機完整來源證據](local/classification-apoferritin-transfer/source-audit/apoferritin_training_manifest.json) [Fold manifest](local/classification-apoferritin-transfer/apoferritin-grouped-validation/apoferritin_fold_manifest.json) [Class support](local/classification-apoferritin-transfer/apoferritin-grouped-validation/apoferritin_class_support.csv)

## D. Joint 全域 medians

| PDB | Accepted population | Zero A | Median A | Median τ | Median M | Calibration q50 |
|---|---:|---:|---:|---:|---:|---:|
| 8RQB | 1520 | 4 | 24.2937 | 0.527650 | 18.7183 | 0.551355 |
| 7A6A | 1613 | 4 | 63.2490 | 0.614440 | 41.1038 | 0.611685 |
| 6Z6U | 1558 | 0 | 67.1395 | 0.626094 | 41.9351 | 0.623767 |
| 7A6B | 1581 | 2 | 67.8588 | 0.670015 | 38.3449 | 0.666918 |
| 6Z9E | 1571 | 4 | 68.7672 | 0.646741 | 40.7970 | 0.641839 |
| 6Z9F | 1591 | 6 | 78.9566 | 0.734213 | 37.8723 | 0.718803 |
| 7KOD | 1483 | 16 | 72.4320 | 0.802015 | 27.7944 | 0.829681 |
| 7VD8 | 1517 | 13 | 79.4508 | 0.692561 | 41.9347 | 0.718746 |

每組由持久化 Joint run 的 certified component state 重建完整 accepted optimized population。八組各含一顆 optimized Buffer。Fixed Halo、replacements 及其他未最佳化貢獻者不在母群內。每來源統計計算一次，以 persisted Joint run UUID 和輸入指紋標識。8RQB 與 6Z6U 的既有 runs 完成指紋、選鏈、solver 和完整性核對後重用。全域統計跟隨選鏈與 Buffer scope，因此外部 Joint run 的聚合使用 batch-aware inference。 [參數 medians](local/classification-apoferritin-transfer/relative-parameters/global_joint_signal_medians.csv) [積分 medians](local/classification-apoferritin-transfer/bounded-response/global_joint_response_medians.csv) [Accepted population provenance](local/classification-apoferritin-transfer/relative-parameters/joint_width_median_provenance.jsonl)

## E. 相對參數

相同正乘性幅度縮放下，N1（Relative Amplitude）及 N2（Global-scale Normalized Charge）保持不變。受控 E6-double 的跨條件 CNOS KNN BA 中，Y1 為 28.13%，Y2 為 97.92%。N2 的分母取完整 run 的 amplitude median，49 個零 A targets 均可取得 N2。N2 單獨的 CNO BA 約 32.87%，N1 約 52.38%，Y2 為 53.77%。Y2／R1-compatible 相較 Y1／R1-compatible，CNO 的四群提升約 8.15、21.33、4.83、5.09 pp（APF-G1 至 G4）。以各元素為條件，raw Width 的來源間變異分率為 24.92%／14.63%／12.18%（C／N／O），Relative Width 為 0.04%／0.88%／1.34%。Raw A 為 20.51%／0.35%／1.09%，Relative A 為 0.76%／0.35%／0.50%。Raw C 為 16.34%／30.13%／6.55%，N2 為 11.44%／17.86%／1.96%。絕對跨來源 amplitude 資訊在 Y2 正規化後無法由單筆表示重建。 [分層變異 CSV](local/classification-apoferritin-transfer/summaries/relative_signal_source_variance.csv) [特徵可用性](local/classification-apoferritin-transfer/relative-parameters/relative_signal_feature_availability.csv) [受控 cross-condition 結果](local/classification-apoferritin-transfer/synthetic-j4/signal_ratio_cross_condition_results.csv)

## F. 有界 response

以原有 1 Å canonical signal integral 計算中心與積分 fraction，以及 component magnitude sum 的相對強度。所有 12,426 個 targets 都有 N3、N4、N5。中心與積分 fraction 各有 49 筆飽和於 ±1，均對應零 A，所有 accepted contributors 的 M 為正。N4 在 CNO 與 CNOS KNN 的內部比較中均優於 N3 所對應的 Y3。Y5 相對 Y4 的 CNO 增益約 0.70 pp（R1-compatible），CNOS 增益約 2.69 pp（R0）。合成 5% noise 的既定跨條件比較中，四種表示的 BA 都為 23.44%，顯示正規化效益受條件影響。 [有界 features](local/classification-apoferritin-transfer/bounded-response/bounded_joint_response_features.csv) [內部逐群結果](local/classification-apoferritin-transfer/bounded-response/signal_representation_group_results.csv)

## G. Robust feature scaling

S0 使用既有 MAD、positive-deviation fallback 與 constant-feature 行為。S1 的參考尺度為訓練群同一 Map 的 `σ=0.025 Å` 配對重估差異，seed `20261201`。每個 fold 先以 clean training fit transformation，再在相同單位計算 paired deviations。參考值缺失時沿用 S0，常數欄維持 inactive。四個實驗群各有一組配對來源，6Z6U 重用既有 run。真實資料的 CNO／CNOS、所有表示及 inner／outer folds 中，floor activation 為 0，KNN 結果與 S0 相同。受控 M1 的 Relative Width 在每種表示的 16 個 preprocessing folds 啟用 floor。Y2 由 clean M1 轉移至 E3 Width、5% noise 的 BA 從 25.00%／23.44% 提升至 100%／100%。這是近常數訓練尺度的因果控制。外部固定政策採 S0。 [S1 配對 provenance](local/classification-apoferritin-transfer/robust-scaling/reference/feature_scaling_reference_manifest.json) [真實 fold 診斷](local/classification-apoferritin-transfer/robust-scaling/real/derived_signal_scaling_diagnostics.jsonl) [受控 S1](local/classification-apoferritin-transfer/robust-scaling/synthetic/signal_ratio_cross_condition_results.csv)

| CNO KNN 表示法 | S0 BA | S1 BA | Coverage | Floor activation | Worst-group 差值 |
|---|---:|---:|---:|---:|---:|
| Y0／R1-compatible | 40.74% | 40.74% | 100% | 0／48 | 0 pp |
| Y1／R1-compatible | 43.92% | 43.92% | 100% | 0／48 | 0 pp |
| Y2／R1-compatible | 53.77% | 53.77% | 100% | 0／48 | 0 pp |
| Y5／R1-compatible | 54.52% | 54.52% | 100% | 0／48 | 0 pp |
| F5／T2 | 41.84% | 41.84% | 100% | 0／96 | 0 pp |
| X3／R1 | 46.45% | 46.45% | 99.60% | 0／32 | 0 pp |

## H. Apoferritin 內部分組評估

| KNN 表示法 | CNO group-average BA | CNOS group-average BA |
|---|---:|---:|
| F1／T0 | 98.02% | 97.34% |
| F2／T0 | 93.28% | 93.04% |
| Y0／R1-compatible | 40.74% | 31.79% |
| Y1／R1-compatible | 43.92% | 35.10% |
| Y2／R1-compatible | 53.77% | 43.13% |
| Y3／R1-compatible | 52.12% | 43.93% |
| Y4／R1-compatible | 53.82% | 48.25% |
| Y5／R1-compatible | 54.52% | 50.51% |

F1、F2、F3、F4、F5、F6 與 X1、X2、X3、X4、X6 baseline 在本 cohort 重跑。Regularized LDA、QDA、RDA 的原始逐群評估、preprocessing 及 atom-level predictions 保存在本機。 [Baseline 結果](local/classification-apoferritin-transfer/apoferritin-grouped-validation/signal_representation_group_results.csv) [相對參數結果](local/classification-apoferritin-transfer/relative-parameters/signal_representation_group_results.csv) [有界表示結果](local/classification-apoferritin-transfer/bounded-response/signal_representation_group_results.csv) [內部 summary](local/classification-apoferritin-transfer/summaries/apoferritin_representation_results.csv) [逐群 paired 差值](local/classification-apoferritin-transfer/summaries/apoferritin_representation_paired_differences.csv)

下表使用 R1-compatible。前四個數值欄為 KNN，LDA 與 QDA 顯示 group-average 端到端 BA。

| Task | 表示 | Worst-group BA | Pooled BA | Pooled macro F1 | Coverage | LDA BA（uniform） | QDA BA（uniform） |
|---|---|---:|---:|---:|---:|---:|---:|
| CNO | Y0 | 33.45% | 39.78% | 38.62% | 100.00% | 41.34% | 44.65% |
| CNO | Y1 | 35.56% | 45.89% | 44.83% | 100.00% | 41.56% | 37.33% |
| CNO | Y2 | 43.16% | 55.15% | 53.59% | 100.00% | 53.61% | 48.40% |
| CNO | Y3 | 42.93% | 52.46% | 51.65% | 100.00% | 52.74% | 46.84% |
| CNO | Y4 | 42.74% | 55.45% | 54.36% | 100.00% | 53.76% | 47.25% |
| CNO | Y5 | 43.10% | 56.02% | 55.41% | 100.00% | 51.96% | 44.88% |
| CNOS | Y0 | 22.12% | 31.58% | 31.03% | 100.00% | 34.49% | 41.77% |
| CNOS | Y1 | 23.84% | 35.82% | 35.90% | 100.00% | 37.84% | 34.11% |
| CNOS | Y2 | 34.06% | 43.41% | 44.36% | 100.00% | 53.79% | 39.81% |
| CNOS | Y3 | 34.25% | 42.70% | 44.53% | 100.00% | 53.44% | 41.09% |
| CNOS | Y4 | 32.50% | 52.39% | 56.30% | 100.00% | 54.28% | 43.18% |
| CNOS | Y5 | 36.93% | 53.62% | 52.01% | 100.00% | 53.63% | 42.20% |

## I. Observed signal

P5H.4 為 Not Run。Y2 與 Y5 已顯示有一致方向的內部 CNO 改善。U-core-tail 保有 fitted signal 的元素可分性，M1 的跨條件退化也可由 S1 的尺度機制重現與改善。這些 freeze 前的證據支持先驗證 fitted 表示。

## J. Weighted／conditional classification

| CNO 表示法與方法 | Internal BA | Worst-group BA | N recall | Nonzero signal selections | Net corrections |
|---|---:|---:|---:|---:|---:|
| F5 Weighted | 97.99% | 96.91% | 95.40% | 0／4 | −7 |
| X3 Weighted | 97.99% | 96.91% | 95.40% | 0／4 | −7 |
| Y2 Weighted | 97.07% | 94.78% | 92.98% | 1／4 | −40 |
| Y5 Weighted | 97.27% | 95.59% | 93.69% | 1／4 | −35 |
| F5 Conditional | 98.62% | 96.91% | 97.12% | 3／4 | +15 |
| X3 Conditional | 98.22% | 96.91% | 95.91% | 0／4 | +4 |
| Y2 Conditional | 98.42% | 96.91% | 96.92% | 3／4 | 0 |
| Y5 Conditional | 98.73% | 96.91% | 97.42% | 3／4 | +19 |

CNOS 的四種表示在 nested Weighted 與 Conditional 均選零 Own Signal weight。Weighted group-average BA 為 97.34%，S recall 95.00%。Conditional 平均 BA 為 96.66%，S recall 91.87%。兩種方法的最差群 BA 均為 92.68%。現有 block grids、精確距離、canonical ties 與 geometry candidate restriction 用於 nested 與 final grouped selection。內部 net corrections 以各 fold 選出的 F1 政策為基準；外部 correction 表另以各政策相同的 k 比較。 [逐 fold 參數、coverage 與 correction](local/classification-apoferritin-transfer/frozen-policy/apoferritin_block_knn_results.csv)

## K. Frozen policy

固定政策 commit 為 `5645d75aabc84db7cd8701897d480485268ad4ff`。Manifest SHA-256 為 `a019d429718f56e9a3acfaa9e290dc97c696d864c6b59dbbc5da50b1cdeb0176`。同一 commit 鎖定外部清冊，執行程序由 Git 讀回兩份文件。Manifest 記錄八組的原始指紋、Joint run UUID、實驗群、全訓練集 preprocessing、k、weights、geometry candidate count，以及預測前的 P5H.4 決策。CNO／CNOS 的 V-BEST 都是 F1、k=3。CNO 的 V-CKNN 為 Y2、k=9、k_g=51、signal weight 0.10。CNOS 的 V-CKNN 與兩種 class sets 的 V-WKNN 均選零 Own Signal weight。 [凍結政策與 preprocessing](apoferritin_frozen_policy_manifest.json)

## L. 外部驗證

13 組來源屬八個家族，共 73,702 個 selected non-H targets。CNO 分母為 V1 的 67,763 顆與 V2 的 5,616 顆。11 組通過 Joint qualification。7A5V 保留既有 certification failure。6X1Q 的 production run 在資源預算檢查停止，原選鏈共有 7,996 個 targets，透過核對指紋的 Model 回讀保留。兩者均有完整幾何 coverage，無 Joint signal。 [逐來源 qualification](local/classification-apoferritin-transfer/external-validation/results-final/external_source_qualification.csv)

| PDB | Å | 蛋白家族 | Tier | Targets | JCE | Geometry | Y2 signal |
|---|---:|---|---|---:|---|---:|---:|
| 6CVM | 1.9 | beta-galactosidase | V1 | 9,240 | qualified | 100% | 100% |
| 8DQV | 1.52 | huc-hydrogenase | V1 | 6,795 | qualified | 100% | 100% |
| 9EVX | 1.71 | photosystem-ii | V1 | 20,750 | qualified | 100% | 100% |
| 7A5V | 1.7 | GABAA-receptor-beta3 | V1 | 2,741 | unqualified | 100% | 0% |
| 8TO5 | 1.87 | phycobilisome-rod | V1 | 1,240 | qualified | 100% | 100% |
| 9EFK | 1.9 | lme-1-phage-portal-tail | V2 | 4,128 | qualified | 100% | 100% |
| 9IUF | 1.78 | type-ivb-pilus | V2 | 1,513 | qualified | 100% | 100% |
| 6X1Q | 1.8 | beta-galactosidase | V1 | 7,996 | unqualified | 100% | 0% |
| 8RI8 | 1.42 | beta-galactosidase | V1 | 8,159 | qualified | 100% | 100% |
| 7UUR | 1.67 | huc-hydrogenase | V1 | 4,037 | qualified | 100% | 100% |
| 7N8O | 1.93 | photosystem-ii | V1 | 2,624 | qualified | 100% | 100% |
| 8TRO | 1.9 | phycobilisome-rod | V1 | 1,240 | qualified | 100% | 100% |
| 8GLP | 1.67 | human-60S-ribosomal-protein | V1 | 3,239 | qualified | 100% | 100% |

各 eligible external Joint run 只用自己的無標籤 contributors 形成 medians。所有 refit 使用相同 apoferritin input SHA、run identities 與凍結 preprocessing。凍結 JSON 使用精確浮點解析，再驗證每個 standalone policy 的 preprocessing。蛋白家族採等權，BA 對來源或家族中有支援的類別計算。V1 包含六個已研究或曾盤點家族，V2 包含兩個先前未見分類 outcome 的家族。

| Class set | Policy | Tier | Family-average BA | Worst-family BA | Pooled BA | Coverage | N recall | S recall |
|---|---|---|---:|---:|---:|---:|---:|---:|
| CNO | V-CKNN | V1 | 76.85% | 0.00% | 82.80% | 84.23% | 79.07% | — |
| CNO | V-CKNN | V2 | 98.81% | 98.26% | 98.55% | 100.00% | 95.75% | — |
| CNO | V-F1 | V1 | 98.75% | 98.30% | 98.71% | 100.00% | 96.75% | — |
| CNO | V-F1 | V2 | 99.28% | 99.08% | 99.19% | 100.00% | 97.82% | — |
| CNO | V-WKNN | V1 | 76.23% | 0.00% | 82.00% | 84.23% | 77.54% | — |
| CNO | V-WKNN | V2 | 98.41% | 97.50% | 97.98% | 100.00% | 95.02% | — |
| CNO | V-Y1 | V1 | 33.76% | 0.00% | 37.00% | 84.23% | 12.24% | — |
| CNO | V-Y1 | V2 | 46.23% | 41.79% | 44.21% | 100.00% | 14.32% | — |
| CNO | V-Y2 | V1 | 40.32% | 0.00% | 42.28% | 84.23% | 3.42% | — |
| CNO | V-Y2 | V2 | 50.26% | 45.70% | 48.21% | 100.00% | 2.49% | — |
| CNO | V-Y5 | V1 | 40.37% | 0.00% | 42.21% | 84.23% | 4.57% | — |
| CNO | V-Y5 | V2 | 49.93% | 44.99% | 47.71% | 100.00% | 4.88% | — |
| CNOS | V-CKNN | V1 | 95.38% | 91.06% | 94.32% | 100.00% | 96.73% | 81.21% |
| CNOS | V-CKNN | V2 | 99.46% | 99.30% | 99.39% | 100.00% | 97.82% | 100.00% |
| CNOS | V-F1 | V1 | 95.38% | 91.06% | 94.32% | 100.00% | 96.73% | 81.21% |
| CNOS | V-F1 | V2 | 99.46% | 99.30% | 99.39% | 100.00% | 97.82% | 100.00% |
| CNOS | V-WKNN | V1 | 95.38% | 91.06% | 94.32% | 100.00% | 96.73% | 81.21% |
| CNOS | V-WKNN | V2 | 99.46% | 99.30% | 99.39% | 100.00% | 97.82% | 100.00% |
| CNOS | V-Y1 | V1 | 34.10% | 0.00% | 35.93% | 84.22% | 8.35% | 44.30% |
| CNOS | V-Y1 | V2 | 39.34% | 33.14% | 36.44% | 100.00% | 9.44% | 28.00% |
| CNOS | V-Y2 | V1 | 36.65% | 0.00% | 37.40% | 84.22% | 8.55% | 33.22% |
| CNOS | V-Y2 | V2 | 39.45% | 32.11% | 35.92% | 100.00% | 8.82% | 16.00% |
| CNOS | V-Y5 | V1 | 40.43% | 0.00% | 41.67% | 84.22% | 8.40% | 44.63% |
| CNOS | V-Y5 | V2 | 42.01% | 34.64% | 38.51% | 100.00% | 9.02% | 20.00% |

V1 的 common-qualified CNO 母群上，F1、V-CKNN、Y2、Y5 分別為 98.78%、98.23%、51.42%、51.50%。V2 的 Y2 在 9EFK／9IUF 相對 Y1 各增加 3.91／4.14 pp，Y5 各增加 3.20／4.20 pp。CNOS 的 Y5 在兩個 V2 家族都優於 Y1。這是指定來源的 standalone transfer 證據。CNO 的 V-CKNN 在兩個 tier 均低於 F1，CNOS 的凍結 block policies 與 F1 相同。V1 的 CNO conditional 端到端 BA 額外受到 Joint coverage 影響。

8DQV 的 A、B 蛋白鏈分屬 513-residue HucL（A0QUM7）與 322-residue HucS（A0QUM6），與 apoferritin heavy-chain 的 deposited polymer 身分和完整序列不同。ECOD 的 ferritin fold 註記出現在小亞基 D 的一個 domain，B 與 D 是同一 polymer entity。此 fold 層級註記因此用於解讀 Huc 分層；實驗來源仍屬 hydrogenase。 [8DQV 蛋白實體與序列](https://www.rcsb.org/structure/8DQV) [8DQV domain 註記](https://www.rcsb.org/annotations/8DQV) [6Z6U apoferritin](https://www.rcsb.org/structure/6Z6U)

[完整 source、family、pooled、worst-family、coverage 指標](local/classification-apoferritin-transfer/external-validation/results-final/external_cross_protein_transfer_results.csv) [逐家族結果](local/classification-apoferritin-transfer/external-validation/results-final/external_family_results.csv) [逐來源及 raw log loss／Brier](local/classification-apoferritin-transfer/external-validation/results-final/external_source_results.csv) [逐元素支持及 recall](local/classification-apoferritin-transfer/external-validation/results-final/external_element_results.csv) [Protein、water、ligand 及鏈分層](local/classification-apoferritin-transfer/external-validation/results-final/external_feature_strata_results.csv) [同 k geometry correction](local/classification-apoferritin-transfer/external-validation/results-final/external_correction_accounting.csv)

## M. 科學結論

1. Apoferritin-only training 的 Geometry 在八個外部家族都保持高 BA。Standalone JCE signal 的辨識力較低，證據支持部分元素和特定表示的轉移。
2. 共同 amplitude shift 的受控變化顯著降低；真實 apoferritin 的 element-stratified 變異結果支持 R_A、R_τ 與 N2 降低來源尺度差異。
3. R_A 在內部單特徵有辨識力，也保留正乘性尺度不變性，值得留作 developer research 表示。
4. N2 避免了單顆零振幅的奇異分母。它單獨的元素分辨接近 CNO 的均勻基準。
5. Integral fraction 在 apoferritin 的同組 paired KNN 比較優於 center fraction。兩者都恢復了零 A 的可用性。
6. Relative Integrated Strength 的內部 substitution 增益在 CNOS 較明顯。Y5 的 CNOS 外部結果較好，純 strength 的跨蛋白質優勢尚未隔離。
7. Y2 與 Y5 都適合繼續作為 standalone research 表示。外部 CNO 略偏 Y2／Y5 並列；CNOS 的 family-average BA 偏向 Y5。
8. S1 修復了受控 M1 的近常數尺度敏感度。真實 apoferritin 母群的 MAD 已高於配對參考尺度，S1 的外部價值仍待專門驗證。
9. P5H.4 未啟動，Observed Tail 特有的辨識資訊仍未知。
10. 48 個訓練 S targets 足夠讓所有內部 folds 擬合 CNOS。外部 V2 的 Y5 S recall 為 20%，顯示單一訓練家族的 signal 對硫環境的支持有限。
11. 本次沒有穩定的 geometry 之外增益。即使熟悉家族限於 common-qualified 群，CNO V-CKNN 仍低於 F1。
12. Source-local normalization 降低部分 Map 差異，外部 N recall 的落差仍與 apoferritin 的結構及化學環境依賴相符。
13. 兩個 V2 家族在事前凍結的 Y2／Y5 CNO 對 Y1 比較同方向改善。跨家族 Geometry 增益、N／S recall 和更廣泛的獨立確認仍未獲支持。
14. 7A5V 與 6X1Q 的無 signal coverage 反映 fitting 階段限制。已通過 JCE 的兩個 V2 家族仍然存在 standalone N／S 分辨不足。

## N. 回歸與效能

九個 focused derived/response 測試通過。合成 1／2／4 jobs 的每組 median、derived features、preprocessing、逐筆 raw probabilities、predictions 及指標逐位元相同。各自 wall 為 17.29、16.85、16.54 秒。六組新 apoferritin 的 fitting wall 約 57.22–157.34 秒，peak RSS 約 1.42–2.07 GB。Bounded real run 的 wall 為 45.97 秒。系統未授權 `time -l` 取得該 run 的 peak RSS。Release UMAP／ROOT ON／ON 通過 24 項 CTest，OFF／OFF 通過 23 項，Python certification 通過 8 項。Seed 42 單 worker 的 UMAP、兩階段分箱及 metadata 均與保存版逐位元一致。2／4 workers 的 embeddings 與單 worker 保存版不同，metadata 一致。在三種 worker 數下，原始十項輸入特徵均逐位元一致。固定 seed 的代表性 coordinate replay 在 1／2／4 workers 得到相同的擾動 Model、元件與 assembled states、fitting maps 和 qualification status。固定政策在兩個 V2 家族分別執行 1／2／4 workers，含 KNN、Weighted KNN、Conditional KNN、raw probabilities、per-source metrics 和 correction accounting 的 CSV 逐位元一致。此次 mixed-cohort 重播與保存版的 131 項數值產物逐位元一致，包含 F1–F6、T0–T3、weighted、conditional 及 X3／X6／X7 relative conditional。舊 frozen cohort 的五份預測、分群、逐元素及 correction 產物也逐位元一致。首次比對腳本曾重新寫入前一輪的 parity CSV；最終驗收的 131 項比對由本次重播目錄重算。 [本次 mixed-cohort parity](local/classification-apoferritin-transfer/baseline-regression/baseline_parity.csv) [舊 frozen cohort parity](local/classification-apoferritin-transfer/baseline-regression/legacy-frozen-parity.log)

凍結含完整 weighted／conditional search 的 wall 為 171.66 秒。完整 13 組外部 refit、載入、特徵提取和推論 wall 為 83.65 秒。8RI8 的 fitting wall 包含暫停以執行 Release 回歸的時間。各新 run 的 fitting wall 與 peak RSS 保存在來源證據，外部推論另有逐政策時間。 [外部 fitting source audit](local/classification-apoferritin-transfer/external-validation/non_apoferritin_validation_manifest.json) [外部逐政策計時](local/classification-apoferritin-transfer/external-validation/results-final/external_prediction_timings.csv)

## O. Roadmap 驗收

| Phase | Implementation | Numerical tests | Integration tests | Scientific validation | Commit |
|---|---|---|---|---|---|
| P5H.0R | Passed | Passed | Passed | Partial | `963a8d7e` |
| P5H.1 | Passed | Passed | Passed | Partial | `cbbd7b58` |
| P5H.2 | Passed | Passed | Passed | Partial | `6565c7f6` |
| P5H.3 | Passed | Passed | Passed | Partial | `35afa67a` |
| P5H.4 | Not Run | Not Run | Not Run | Not Run | |
| P5G.1-A | Passed | Passed | Passed | Partial | `5645d75a` |
| P5G.1-B | Passed | Passed | Passed | Partial | 本報告交付 commit |

內部 closest-neighbor 來源比例、group-balanced sensitivity 和逐欄距離貢獻的完整矩陣未輸出。實驗資料的 S1 只驗證一個 seed，Geometry-degraded D1／D2 屬本次凍結的 Not Run 比較。外部 raw log loss 已保存，內部 same-k log-loss 對照尚未單獨重播。

## P. 下一階段

優先保留 Y2 與 Y5 作為少量 developer research 表示，暫停新增 A／τ／C ratios。以新且獨立的高解析度家族與多樣 N／S 化學環境測試訓練域差異。S1 適合作近常數條件的通用診斷。若受控觀測證據顯示 fitted shape 資訊不足，再比較實際 peeled observations。現有外部結果未支持進入 production integration 或正式 calibration。其他高對稱家族可作後續獨立訓練域比較，優先確認實驗母群隔離。
