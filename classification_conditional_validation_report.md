# RHBM-GEM 幾何先驗與條件式元素辨識驗證

2026 年 12 月 1 日，Asia/Taipei。

沉積座標的兩項 F1 幾何特徵在 C／N／O 取得 98.34% 跨組平均 BA。用實際 2 Å 近鄰數量與最近距離可重現大部分表現，BA 為 97.84%。在固定幾何模擬中，JCE 能恢復強分離的匹配訊號。真實資料的 C／N／O／S 以少量 Peeling 加權最佳，跨組平均 BA 為 96.86%。全部全域加權 folds 選擇零 Own Signal 權重。幾何條件式 Peeling 有額外辨識價值，Own Signal 的真實資料增益則依元素、群組及指標而變。

## A. Git 與執行環境

起始分支為 `develop`，HEAD 為 `4838afa21daebd0b14dca2ad4fe2d4ce706b3556`，工作樹乾淨。五個研究階段均在現有 `develop` 提交。初始與最終 worktree 清單見執行中繼資料。既有 `~/.codex/worktrees/d178/em_map_analysis` 的 detached HEAD 為 `2833e712d276fd5946e9b469ff849167da9f96f9`。最終 HEAD 和 Git 狀態由提交後中繼資料記錄。 [執行中繼資料](local/classification-conditional-validation/classification_experiment_metadata.json)

| 階段 | Commit |
| --- | --- |
| P5D.0 | `165919e7` · fix(classifier): enforce complete label invariance certification |
| P5D | `f3d652ff` · feat(classifier): audit geometry priors and coordinate robustness |
| P5E | `b71532ef` · test(classifier): evaluate physical signal identifiability |
| P5F-A | `6fd83a6a` · feat(classifier): evaluate nested feature-block weighted KNN |
| P5F-B | 包含本報告的提交 · feat(classifier): evaluate geometry-conditioned neighborhood classification |

環境為 macOS arm64、AppleClang 21、C++20、CMake／Ninja Release、OpenMP 5.1、Eigen、Boost、SQLite 和 GoogleTest。ROOT 6.40 繪製散點圖。Python 標準函式庫彙整結果及檢查指紋。建構上限四個 jobs。CTest 逐組執行。OpenMP 最多四個 workers，設定一層及關閉動態團隊。Eigen 的一般 OpenMP 預設及 BLAS／Accelerate／MKL／BLIS／NumExpr pools 設為一，原有顯式多執行緒測試及研究重播分別允許 1／2／4。沒有新增第三方依賴。

## B. Baseline 與 Regression

固定 manifest SHA-256 為 `306b7a162bfe4f1193afeee57fb9b798e282affee719f0ce2258abc5d6780ed7`。重新雜湊五組 Model／Map、比對保存的 Joint metadata、重建 SQLite v28 inventory，並核對四組 outer／inner folds。共 39,861 個 Output Targets，C／N／O 有 39,694 個，C／N／O／S 有 39,861 個。兩個 apoferritin 來源同組。 [固定資料及 folds 證據](local/classification-conditional-validation/baseline/pinned_baseline_verification.json)

| 任務 | 政策 | KNN 組平均 BA | QDA Uniform 組平均 BA | QDA pooled Log Loss |
| --- | --- | --- | --- | --- |
| CNO | F1/T0 | 98.34% | 91.56% | 0.301559 |
| CNO | F2/T0 | 96.85% | 91.30% | 0.237273 |
| CNO | F6/T0 | 81.57% | 74.05% | 2.72653e+06 |
| CNO | F6/T1 | 81.06% | 89.74% | 0.505348 |
| CNO | F6/T2 | 81.36% | 89.63% | 0.498181 |
| CNOS | F1/T0 | 94.80% | 93.63% | 0.311291 |
| CNOS | F2/T0 | 95.47% | 92.72% | 0.26044 |
| CNOS | F6/T0 | 75.67% | 77.44% | 1.07248e+07 |
| CNOS | F6/T1 | 76.80% | 89.46% | 0.522286 |
| CNOS | F6/T2 | 77.15% | 89.11% | 0.487402 |

G6 對 F1 的原始兩欄、選參、逐筆預測與 metrics 完全一致。加權端點的八個 cohort／policy 重播共比對 318,220 筆，包含第一近鄰、距離、決策、投票 ties 和 raw 機率。F6 T0／T1／T2 的 240 筆 pooled 及 group BA、有限 Log Loss 和計數通過 binary64 精確比對。6Z6U 的 UMAP 使用 seed 42、jobs 1，逐原子 CSV、兩階段分箱 CSV 及 metadata 四檔逐位元一致。既有 Release JCE 測試涵蓋 A／τ／C、Width Calibration、Buffer、donor、Contributor Reconstruction、Peeling、GroupingStage 和 SQLite v28。 [端點](local/classification-conditional-validation/weighted-knn/weighted_knn_endpoint_parity.csv) [F6 回歸](local/classification-conditional-validation/baseline/f6_regression.csv) [UMAP 回歸](local/classification-conditional-validation/baseline/umap-regression.ok)

| 最終 Release 組態 | Passed | Failed | Skipped |
| --- | ---: | ---: | ---: |
| UMAP ON／ROOT ON | 24 | 0 | 0 |
| UMAP OFF／ROOT OFF | 23 | 0 | 0 |

三個 developer runners 兩種組態均可建構。OFF 的 6Z6U inventory 與原始輸出逐位元一致。共新增 13 個 GoogleTest 案例和 8 個 Python certification 案例。 [ON CTest](local/classification-conditional-validation/ctest-conditional.log) [OFF CTest](local/classification-conditional-validation/ctest-off.log)

1／2／4 jobs 依序比較。完整模擬的 truth、fingerprints、parameter／response、preprocessing、選參候選及群組輸出逐位元一致。加權的四組合成 fixture 與條件式 M0／M1／M2 重播，候選距離／identity、選參、raw votes、predictions 和 metrics 一致。真實完整矩陣使用四個 jobs。 [Signal 一致性](local/classification-conditional-validation/thread-consistency/signal.csv) [Weighted 一致性](local/classification-conditional-validation/thread-consistency/weighted.ok) [Conditional 逐筆](local/classification-conditional-validation/geometry-conditioned/simulation-j4/conditional_candidate_availability.csv)

## C. Qualification Certification

Overall Passed 需要 Model／Map 三方 fingerprints、固定 seed 置換可重建、parser 實際採用欄位、非氫及 Output label 都有改變，以及 model identity、座標、Original／Fitting support、Buffer、InitialStage、width、Joint acceptance、KKT、Endpoint、Contributor Reconstruction、Peeling、十項 raw 和缺值／資格判定的完整比較。正常模式與 `--compare-only` 都輸出診斷。退出碼 0、1、2 對應 Passed、Failed、Unavailable。多個問題並存時，個別結果保留 Unavailable，整體有不一致即 Failed。

6Z6U 既有成對實驗重播 Passed。置換影響 21,482 個匯入非氫 atom labels，其中 875 個是 Output。Original domain 275,316 rows／907,376 incidences，Fitting domain 243,848 rows／805,353 incidences。各比較均一致。最終版本重建兩份 inventory 後的第二次重播也 Passed。正常證據與七個負向路徑都在 Python optimized 模式通過，包括資料欄位被改、缺 inventory、缺 evaluator、零 label 改變、parser 值不符、缺 saved support 和 evaluator 未輸出 support。本認證範圍是單一真實成對來源及既有合成測試。 [原始重播](local/classification-conditional-validation/qualification/replay/label_invariance.json) [最終重播](local/classification-conditional-validation/qualification/final-replay/label_invariance.json) [測試](local/classification-conditional-validation/qualification/tests.log)

## D. Geometry Prior Audit

近鄰使用模型全部非氫原子。KD-tree 依座標以 $r^2 \le 4$ 納入 cutoff，依物件 identity 排除自己。距離和保持原本走訪順序。最近距離可超出 2 Å。重複座標可能給出零距離。$S/n$ 在 $n=0$ 不可用，$S/d$ 在 $d=0$ 或距離不可用時不定義。G6 在完整真實母群核對 F1 為逐位元一致。

### CNO

| Representation | Classifier | 組平均 BA | 最差組 BA | Pooled BA | Macro F1 | Coverage |
| --- | --- | --- | --- | --- | --- | --- |
| G1 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G1 | KNN | 77.07% | 73.55% | 76.59% | 78.00% | 100.00% |
| G1 | LDA Uniform | 51.93% | 48.41% | 55.46% | 44.95% | 100.00% |
| G1 | QDA Uniform | 69.83% | 65.24% | 69.35% | 66.29% | 100.00% |
| G2 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G2 | KNN | 93.10% | 90.69% | 93.86% | 93.28% | 100.00% |
| G2 | LDA Uniform | 78.93% | 77.61% | 79.70% | 70.20% | 100.00% |
| G2 | QDA Uniform | 77.53% | 77.41% | 77.53% | 66.99% | 100.00% |
| G3 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G3 | KNN | 77.29% | 77.16% | 77.33% | 66.63% | 100.00% |
| G3 | LDA Uniform | 77.29% | 77.16% | 77.33% | 66.63% | 100.00% |
| G3 | QDA Uniform | 77.29% | 77.16% | 77.33% | 66.63% | 100.00% |
| G4 | Majority | 33.33% | 33.33% | 33.33% | 26.21% | 95.56% |
| G4 | KNN | 87.24% | 82.75% | 88.82% | 88.71% | 95.56% |
| G4 | LDA Uniform | 80.22% | 78.15% | 80.42% | 73.16% | 95.56% |
| G4 | QDA Uniform | 78.08% | 77.07% | 78.66% | 70.91% | 95.56% |
| G5 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G5 | KNN | 87.91% | 85.92% | 88.40% | 86.69% | 100.00% |
| G5 | LDA Uniform | 77.30% | 77.16% | 77.33% | 66.65% | 100.00% |
| G5 | QDA Uniform | 77.29% | 77.16% | 77.33% | 66.63% | 100.00% |
| G6 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G6 | KNN | 98.34% | 97.63% | 98.53% | 98.56% | 100.00% |
| G6 | LDA Uniform | 84.98% | 84.42% | 84.64% | 78.39% | 100.00% |
| G6 | QDA Uniform | 91.56% | 90.66% | 91.91% | 88.60% | 100.00% |
| G7 | Majority | 33.33% | 33.33% | 33.33% | 25.49% | 100.00% |
| G7 | KNN | 97.84% | 97.15% | 98.04% | 97.90% | 100.00% |
| G7 | LDA Uniform | 83.50% | 82.39% | 82.65% | 75.52% | 100.00% |
| G7 | QDA Uniform | 91.93% | 90.78% | 91.57% | 88.53% | 100.00% |

### CNOS

| Representation | Classifier | 組平均 BA | 最差組 BA | Pooled BA | Macro F1 | Coverage |
| --- | --- | --- | --- | --- | --- | --- |
| G1 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G1 | KNN | 82.21% | 80.06% | 82.18% | 76.65% | 100.00% |
| G1 | LDA Uniform | 57.44% | 51.11% | 61.37% | 31.90% | 100.00% |
| G1 | QDA Uniform | 76.89% | 73.92% | 76.86% | 68.62% | 100.00% |
| G2 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G2 | KNN | 90.54% | 84.95% | 91.66% | 91.70% | 100.00% |
| G2 | LDA Uniform | 52.77% | 37.94% | 47.41% | 49.16% | 100.00% |
| G2 | QDA Uniform | 58.80% | 57.87% | 58.51% | 50.63% | 100.00% |
| G3 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G3 | KNN | 57.97% | 57.87% | 57.99% | 49.85% | 100.00% |
| G3 | LDA Uniform | 57.97% | 57.87% | 57.99% | 49.85% | 100.00% |
| G3 | QDA Uniform | 57.97% | 57.87% | 57.99% | 49.85% | 100.00% |
| G4 | Majority | 25.00% | 25.00% | 25.00% | 19.60% | 95.58% |
| G4 | KNN | 80.68% | 66.55% | 83.51% | 83.09% | 95.58% |
| G4 | LDA Uniform | 84.86% | 83.32% | 85.04% | 68.26% | 95.58% |
| G4 | QDA Uniform | 82.97% | 81.14% | 83.73% | 71.92% | 95.58% |
| G5 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G5 | KNN | 65.93% | 64.44% | 66.30% | 64.91% | 100.00% |
| G5 | LDA Uniform | 57.98% | 57.87% | 58.00% | 49.87% | 100.00% |
| G5 | QDA Uniform | 57.97% | 57.87% | 57.99% | 49.85% | 100.00% |
| G6 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G6 | KNN | 94.80% | 91.59% | 95.40% | 95.07% | 100.00% |
| G6 | LDA Uniform | 82.39% | 78.56% | 83.23% | 61.60% | 100.00% |
| G6 | QDA Uniform | 93.63% | 92.79% | 93.93% | 85.47% | 100.00% |
| G7 | Majority | 25.00% | 25.00% | 25.00% | 19.07% | 100.00% |
| G7 | KNN | 94.33% | 90.61% | 94.94% | 94.63% | 100.00% |
| G7 | LDA Uniform | 77.23% | 70.12% | 77.16% | 57.98% | 100.00% |
| G7 | QDA Uniform | 93.46% | 93.08% | 93.53% | 85.37% | 100.00% |

在 $n=3$ 的 13,106 顆原子中，12,820 顆為碳，條件比例 97.82%。5,135／6,427 顆氮有兩個 2 Å 近鄰，6,924／8,694 顆氧有一個近鄰，另有 1,762 顆氧在 2 Å 內無近鄰。110／167 顆硫有兩個近鄰。C、N、O、S 的最近距離中位數依序為 1.454、1.330、1.236、1.790 Å。$n$ 與 $d$ 合用已具主要辨識能力。距離和保留同一 $n$ 內的連續幾何差異，與 G6 較 G7 約 0.5 個百分點的優勢相符。G4 因零近鄰失去 4.44% C／N／O 覆蓋，仍保留這些目標在 end-to-end 分母。

圖中點為觀測，$S=nd$ 虛線為幾何參考。實際近鄰數統計支持帶狀結構。鄰域中每一點的距離至少為 $d$，因此固定 $n>0$ 時 $S=nd$ 是下界。殘基、atom site 及結構類別只在事後診斷使用。精確鍵序、配位及精修引入的比例無法由這些觀測分離。 [實測散點](local/classification-conditional-validation/geometry-audit/geometry_scatter.png) [近鄰頻率](local/classification-conditional-validation/geometry-audit/geometry_neighbor_count_statistics.csv) [距離分布及分層](local/classification-conditional-validation/geometry-audit/geometry_feature_statistics.csv) [幾何重疊及錯誤](local/classification-conditional-validation/geometry-audit/geometry_overlap_and_errors.csv) [逐筆局部投票](local/classification-conditional-validation/geometry-audit/geometry_neighbor_agreement.csv) [各元素與 confusion matrices](local/classification-conditional-validation/geometry-audit/decomposition)

本機沉積 mmCIF 可追溯 6CVM 的 PHENIX、6Z6U 的 REFMAC、8DQV 的 PHENIX／Coot 和 9EVX 的 PHENIX。8RQB 可取得整體解析度，所盤點欄位沒有具體 refinement software。五個來源的精修 restraint settings 仍不足以核對。選取的幾何母群為 39,861 筆，全部也在 F6 母群。未擬合模型的 C++ fixture 已獨立驗證 geometry-only inventory 與非 Output、非氫近鄰。 [各來源覆蓋與解析度](local/classification-conditional-validation/geometry-audit/geometry_inventory_coverage.csv)

## E. Coordinate Perturbation

每顆非氫原子在每次 realization 獨立抽取三個 Cartesian normal 分量。各分量的標準差為表中 sigma，所有 query 共用當次座標。seed 為 20261201、20261202、20261203，由 source index 與 training／validation／test role 派生。D1 使用 clean folds、scaler 與 k。D2 以擾動 training／validation 重新 fit、選 k，在同次的獨立 test realization 評估。測試擾動在 D1／D2 間相同，完整 512 筆群組結果成功預測所有目標。

### CNO · G6

| Sigma Å | D1 BA | D2 BA | D1／D2 最差組 BA | D1／D2 N recall | D1／D2 S recall | 最近鄰改變 | Cutoff 成員改變 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 98.34% | 98.34% | 97.63%／97.63% | 96.56%／96.56% | Unavailable | 0.00% | 0.00% |
| 0.01 | 94.85% | 97.03% | 94.33%／95.99% | 87.46%／93.48% | Unavailable | 9.36% | 0.01% |
| 0.025 | 83.62% | 88.21% | 82.21%／87.84% | 64.23%／74.00% | Unavailable | 15.30% | 0.02% |
| 0.05 | 71.31% | 79.96% | 69.50%／79.50% | 43.70%／54.28% | Unavailable | 23.50% | 0.06% |
| 0.1 | 61.86% | 69.83% | 59.78%／69.15% | 28.73%／29.69% | Unavailable | 30.89% | 1.97% |
| 0.2 | 50.97% | 56.05% | 47.53%／55.24% | 16.90%／2.35% | Unavailable | 36.06% | 21.86% |

### CNOS · G6

| Sigma Å | D1 BA | D2 BA | D1／D2 最差組 BA | D1／D2 N recall | D1／D2 S recall | 最近鄰改變 | Cutoff 成員改變 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0 | 94.80% | 94.80% | 91.59%／91.59% | 96.67%／96.67% | 86.23%／86.23% | 0.00% | 0.00% |
| 0.01 | 92.01% | 92.15% | 89.78%／88.40% | 87.54%／93.41% | 85.63%／80.24% | 9.36% | 0.01% |
| 0.025 | 83.52% | 83.08% | 81.23%／79.17% | 63.79%／73.12% | 84.23%／73.25% | 15.30% | 0.02% |
| 0.05 | 72.32% | 74.33% | 70.81%／70.39% | 42.22%／52.35% | 77.64%／63.67% | 23.50% | 0.06% |
| 0.1 | 59.42% | 57.14% | 56.93%／55.62% | 27.63%／33.09% | 55.09%／23.95% | 30.89% | 1.97% |
| 0.2 | 45.24% | 42.07% | 43.23%／41.43% | 16.18%／2.32% | 32.73%／0.00% | 36.06% | 21.86% |

接近 0.01 Å 的每軸擾動已削弱固定 F1。C／N／O 的 D2 在非零擾動下優於 D1。C／N／O／S 的較大擾動下，D2 的等權 group BA 低於 D1。最近近鄰 identity、cutoff 成員與數量變化各有證據。G7 在 G6 之外也完成完整矩陣。多次 seeds 都在原本四組內。推論範圍為受控的固定座標偏移敏感度。 [逐種子與 G7 結果](local/classification-conditional-validation/geometry-audit/geometry_perturbation_results.csv) [群組配對差](local/classification-conditional-validation/geometry-audit/geometry_perturbation_group_results.csv) [鄰域及特徵位移](local/classification-conditional-validation/geometry-audit/geometry_perturbation_shifts.csv) [種子變異](local/classification-conditional-validation/geometry-audit/geometry_perturbation_seed_summary.csv)

## F. Physical Signal Identifiability

專案的 Map Simulation 使用 spherical support、float64 voxel 累加和 float32 CCP4 儲存。既有 single Gaussian 用 atomic number 和元素特定 width 縮放，user Gaussian 模式也有命令端參數限制。TestDataFactory 生成局部／群組 Gaussian 樣本供估計器測試。正式相同幾何研究需要完整 Map、support 及保存路徑，因此沿用既有 Joint kernel 和 grid helpers 取樣。匹配實驗直接使用 JCE 的 Gaussian／charge 核、$r=0$ 連續極限、2.5 Å 生成與估計 support，以及現有 GridPosition／SupportSquare，輸入由公開 `potential_analysis` 讀取。Simulation flag 為 true 時跳過 normalization。生產路徑除以 sampled map standard deviation。生成矩陣的 offset 為零，noise 為全張 clean sampled map RMS 的 0／1／5／10%，grid spacing 0.25／0.50／1.00 Å。固定 width 為 0.70 Å，E3 取 0.55–0.85 Å 的重疊範圍。半倍、原倍、兩倍尺度分別跑 simulation 與 normalization 路徑。 [生成契約](docs/developer/classification-dataset.md) [條件、種子與耗時](local/classification-conditional-validation/physical-identifiability/signal_simulation_manifest.json)

四個幾何模板各有 24 個站點及四種平衡旋轉。每張 Map 各含六個目標屬於同一 signal class。每個站點在旋轉中恰好遇到每種 class，分析 mmCIF 一律填 C，CA 名稱和局部幾何在同一模板固定。Truth 與分析資料於完成估計後以 key／serial 連接。M0 的同模板 maps 完全相同。M1 以分離的合成 A／C 作控制。M2 在相同 width 以兩個 latent 用於重疊且具相關的 A／C。前置最小八站點試跑碰到現有 20 個合格寬度 donor 門檻，正式實驗採 24 站點。重疊條件的前置試跑識別出單一 latent 造成聯合分布可分，正式設定增加獨立 charge 變異。保留兩組試跑證據。 [Truth](local/classification-conditional-validation/physical-identifiability/signal_simulation_truth.csv) [模型、Map 指紋與實際 width bounds](local/classification-conditional-validation/physical-identifiability/signal_run_fingerprints.jsonl) [八站點試跑](local/classification-conditional-validation/physical-identifiability-pilot-8-sites/signal_run_fingerprints.jsonl) [重疊設計試跑](local/classification-conditional-validation/physical-identifiability-pilot-overlap/signal_truth_estimated_comparison.csv)

| 條件 | Truth BA | Estimated BA | 配對差 | JCE qualified | Coverage | End-to-end BA |
| --- | --- | --- | --- | --- | --- | --- |
| M0 · identical | 25.00% | 25.00% | +0.000 pp | 384/384 | 100.00% | 25.00% |
| E1 · isolated | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E2 · 固定幾何 M1 | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| M2 · overlapping | 30.73% | 30.21% | -0.521 pp | 384/384 | 100.00% | 30.21% |
| E3 · variable width | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E4 · close | 100.00% | 96.61% | -3.385 pp | 384/384 | 100.00% | 96.61% |
| E4 · wide | 100.00% | 99.74% | -0.260 pp | 384/384 | 100.00% | 99.74% |
| E5-fine | 100.00% | 96.88% | -3.125 pp | 360/384 | 93.75% | 90.62% |
| E5-coarse | 100.00% | 98.96% | -1.042 pp | 384/384 | 100.00% | 98.96% |
| E5-noise1 | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E5-noise5 | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E5-noise10 | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E5-fine-noise5 | 100.00% | 100.00% | +0.000 pp | 384/384 | 100.00% | 100.00% |
| E6-half | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| E6-double | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| E6-normalized | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| E6-normalized-half | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| E6-normalized-double | 100.00% | 97.66% | -2.344 pp | 384/384 | 100.00% | 97.66% |
| U-neutral | Unavailable | 100.00% | Unavailable | 384/384 | 100.00% | 100.00% |
| U-core-tail | Unavailable | 100.00% | Unavailable | 384/384 | 100.00% | 100.00% |

表中數字為 F3／T0 Direct KNN 的跨組平均 BA。Truth 用完整 generated population，另有 common qualified 對照。每條件有 384 個 targets。四組固定幾何的 F1 負對照全部為 25%。M0 fitted F3 為 25%。M2 fitted BA 接近重疊的 truth，表明辨識問題本身的重疊可以主導結果。M1 至 E4 的 parameter errors 已接近 float32 儲存與求解精度。E1 每張 Map 的平均 12,587 個 Original rows 中共享 support rows 為零，限於 2.5 Å 截尾契約。E4-close 平均約 3,447／9,154 個 rows 共享訊號，E4-wide 約 644／11,961。E4 所有原子為 Output，專門的 synthetic Halo／Buffer 干預為 Not Run。現有 Halo／Buffer 路徑仍有 CTest 與真實認證重播。

E1 的 A、τ、C median absolute errors 分別為 $4.49\times10^{-8}$、$2.48\times10^{-9}$ Å、$1.32\times10^{-9}$，radial RMSE 中位數為 $3.28\times10^{-9}$。E3 的 384 個 truth 與 fitted widths 都在 bounds 內，conditioning 為 Adequate。0.25 Å 無噪音有一張 Map、24 顆目標未通過校準。F3／T0 Direct KNN 的 group-average 端到端 BA 為 90.625%，失敗目標保留在各元素分母。四組的元素母群各有相同支援數，因此 pooled 端到端 BA 也是 90.625%。0.50 Å、10% 全圖 RMS noise 時，A／τ／C 絕對誤差中位數為 0.02961、0.001286 Å、0.001163。此全圖 RMS 定義包含低訊號背景，局部觀測 SNR 依站點而變。該條件的 error correlations 分別為 A–τ 0.769、A–C −0.830、τ–C −0.652。即使 response error 小，參數補償仍可出現。 [逐筆 parameter errors](local/classification-conditional-validation/physical-identifiability/signal_parameter_recovery.csv) [radial／sampled RMSE 與混合](local/classification-conditional-validation/physical-identifiability/signal_response_recovery.csv) [quantiles 與品質](local/classification-conditional-validation/physical-identifiability/signal_recovery_summary.csv) [conditioning 與邊界](local/classification-conditional-validation/physical-identifiability/signal_quality_summary.csv) [error correlations](local/classification-conditional-validation/physical-identifiability/signal_parameter_error_correlations.csv)

U-neutral 使用中性 C／N／O／S 的真實電子散射係數，依專案五高斯模型、0.60 Å isotropic Gaussian blur、零 charge 及 2.5 Å 半徑取樣。係數 $a_i$ 以 Å、$b_i$ 以 Å²。模型把每項變異數設為 $b_i/(8\pi^2)+\sigma^2$，用內建 47.87764193 係數轉為 potential 數值。宣告的 1.50 Å 是分析解析度 metadata。U-core-tail 用人工雙尺度混合測試 model mismatch。兩種替代 response 都沒有唯一 A／τ／C truth，原始 radial observable 仍可比較。F3 同條件 BA 分別為 100% 和 100%，radial RMSE 中位數分別為 0.08369 和 0.003044。可分的 fitted representation 與精確 radial recovery 是不同結果。結論限於中性、等向、截尾合成 potential。 [Peng et al. 1996](https://doi.org/10.1107/S0108767395014371) [IUCr 表 4.3.2.3](https://it.iucr.org/Cb/ch4o3v0001/ch4o3.html)

在 held-out condition 測試，以 clean M1 訓練的 F5／T0 遇到 0.5× 和 2× raw Map，BA 降為 27.86% 和 45.31%。兩側正規化後，量到同為 98.18%。固定寬度訓練遇到 E3 variable width 得 25.00%。固定乾淨條件訓練到 1–10% noise 的 F5 約 25%，即使同條件重訓 F3 的 BA 為 100%。高度穩定的 clean width 令 MAD 尺度對小幅偏移敏感。這些結果支持幅度、width 和噪音 domain shift 作為候選瓶頸。保留每個 held-out parent 的結果。 [Truth 對 estimated](local/classification-conditional-validation/physical-identifiability/signal_truth_estimated_comparison.csv) [F1／F2／F3／F4／F5 結果及 T0／T2](local/classification-conditional-validation/physical-identifiability/signal_identifiability_results.csv) [跨條件](local/classification-conditional-validation/physical-identifiability/signal_cross_condition_group_results.csv)

五個真實來源中，全局 width 的元素間變異分率約 0.92%，而固定元素後來源間的變異分率為碳 21.54%、氮 15.33%、氧 9.37%。Gaussian integral 固定 C／N 後來源間變異約 35.18%／36.22%。Source 和 element 的變異分解是描述性，受來源樣本比例和群組相依影響。Apoferritin 兩個 sources 仍屬同一獨立群。Map normalization、grid、resolution、width 與 conditioning 證據均連結至實際來源。本次以 training-only 方法評估。 [Domain 統計](local/classification-conditional-validation/physical-identifiability/signal_domain_shift_statistics.csv) [變異分解](local/classification-conditional-validation/physical-identifiability/signal_domain_variance_decomposition.csv) [來源 normalization 與 grid](local/classification-conditional-validation/weighted-knn/weighted_knn_metadata.json)

## G. Feature-block Weighted KNN

每種 T0／T2 評估 25 組權重與七種 k。共輸出 8,400 筆 inner scores。幾何權重固定為一，零權重排除 block 的數值影響。Active MAD 座標依原始欄位順序緊密排列。正權重在 gap 上乘 $\sqrt w$ 再平方，canonical ties、有效數值範圍及 F1／F2／F6 端點通過。完整真實比較沒有 prediction failures。 [所有候選](local/classification-conditional-validation/weighted-knn/weighted_knn_candidates.csv) [模型選擇](local/classification-conditional-validation/weighted-knn/weighted_knn_selected_parameters.csv) [選參與跨組差](local/classification-conditional-validation/weighted-knn/weighted_knn_paired_group_differences.csv) [逐筆預測](local/classification-conditional-validation/weighted-knn/weighted_knn_predictions.csv)

### CNO

| Policy | 組平均 BA | 最差組 BA | Pooled BA | N recall | S recall |
| --- | --- | --- | --- | --- | --- |
| A0 | 98.34% | 97.63% | 98.53% | 96.56% | Unavailable |
| A1 | 96.85% | 96.44% | 96.85% | 93.82% | Unavailable |
| A2 | 81.57% | 70.37% | 81.76% | 61.35% | Unavailable |
| A3 | 81.36% | 67.66% | 82.62% | 63.02% | Unavailable |
| A4 | 98.34% | 97.63% | 98.53% | 96.50% | Unavailable |
| A5 | 98.34% | 97.63% | 98.53% | 96.50% | Unavailable |

| Outer group | Transformation | Selected k | w_p | w_s | BA | 差於 F1 |
| --- | --- | --- | --- | --- | --- | --- |
| beta-galactosidase | T0 | 3 | 0 | 0 | 98.19% | +0.000 pp |
| apoferritin | T0 | 3 | 0 | 0 | 97.63% | +0.000 pp |
| huc-hydrogenase | T0 | 15 | 0.01 | 0 | 98.87% | +0.018 pp |
| photosystem-ii | T0 | 3 | 0 | 0 | 98.67% | +0.000 pp |
| beta-galactosidase | T2 | 3 | 0 | 0 | 98.19% | +0.000 pp |
| apoferritin | T2 | 3 | 0 | 0 | 97.63% | +0.000 pp |
| huc-hydrogenase | T2 | 15 | 0.01 | 0 | 98.87% | +0.018 pp |
| photosystem-ii | T2 | 3 | 0 | 0 | 98.67% | +0.000 pp |

### CNOS

| Policy | 組平均 BA | 最差組 BA | Pooled BA | N recall | S recall |
| --- | --- | --- | --- | --- | --- |
| A0 | 94.80% | 91.59% | 95.40% | 96.67% | 86.23% |
| A1 | 95.47% | 91.56% | 95.70% | 93.85% | 92.22% |
| A2 | 75.67% | 60.50% | 78.38% | 60.88% | 68.86% |
| A3 | 77.15% | 58.35% | 80.95% | 62.94% | 76.05% |
| A4 | 96.86% | 93.97% | 97.34% | 96.92% | 94.01% |
| A5 | 96.86% | 93.97% | 97.34% | 96.92% | 94.01% |

| Outer group | Transformation | Selected k | w_p | w_s | BA | 差於 F1 |
| --- | --- | --- | --- | --- | --- | --- |
| beta-galactosidase | T0 | 1 | 0.01 | 0 | 93.97% | +2.380 pp |
| apoferritin | T0 | 1 | 0.01 | 0 | 96.54% | +0.239 pp |
| huc-hydrogenase | T0 | 15 | 0.1 | 0 | 98.26% | +5.533 pp |
| photosystem-ii | T0 | 15 | 0.01 | 0 | 98.67% | +0.098 pp |
| beta-galactosidase | T2 | 1 | 0.01 | 0 | 93.97% | +2.380 pp |
| apoferritin | T2 | 1 | 0.01 | 0 | 96.54% | +0.239 pp |
| huc-hydrogenase | T2 | 15 | 0.1 | 0 | 98.26% | +5.533 pp |
| photosystem-ii | T2 | 15 | 0.01 | 0 | 98.67% | +0.098 pp |

兩種轉換在所有組合選出相同權重與 k。C／N／O 的兩種轉換各有三組選零額外權重，Huc-hydrogenase 選 Peeling 0.01。同一組的正向增益約 0.018 個百分點，整體表現等同 F1 的實務尺度。C／N／O／S 的兩種轉換都在四組選小量 Peeling，worst-group BA 從 91.59% 到 93.97%，S recall 從 86.23% 到 94.01%，N recall 從 96.67% 到 96.92%。兩個任務的 16 次 outer 選擇中，Own Signal 全為零。轉換沒有改變這項結果。C／N／O／S 的 group BA 與 pooled BA 改善，同時原始 accuracy 有 47 個淨新增錯誤。這與元素權重不同的評估目標相符。

## H. Geometry-conditioned Classification

第一階段搜尋 geometry canonical neighbours。第二階段只能重排 $k_g$ 個候選，對前 $k_v$ 個做 uniform vote。固定 $k_g=15,51,101$ 的網格與六個 reranking policies，兩階段各自遵守內層選參和 training-only 轉換。C0 的預測、k、raw 機率、第一近鄰及平方距離與 A0 全部相同。候選 true class presence、前後鄰居 identity、margin 與錯誤只作事後稽核。比較分母為完整共同 targets，失敗視作錯誤。 [選定參數](local/classification-conditional-validation/geometry-conditioned/real/conditional_knn_selected_parameters.csv) [所有候選](local/classification-conditional-validation/geometry-conditioned/real/conditional_knn_candidates.csv) [群組結果](local/classification-conditional-validation/geometry-conditioned/real/conditional_knn_group_results.csv)

### CNO

| Policy | 組平均 BA | 最差組 BA | N recall | S recall | 修正 | 新增錯誤 | Net gain vs F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| F1 | 98.34% | 97.63% | 96.56% | Unavailable | 0 | 0 | +0.000 pp |
| F2 | 96.85% | 96.44% | 93.82% | Unavailable | 215 | 774 | -1.408 pp |
| Weighted KNN T0 | 98.34% | 97.63% | 96.50% | Unavailable | 37 | 22 | +0.038 pp |
| Weighted KNN T2 | 98.34% | 97.63% | 96.50% | Unavailable | 37 | 22 | +0.038 pp |
| Conditional Peeling | 98.46% | 97.79% | 97.11% | Unavailable | 98 | 84 | +0.035 pp |
| Conditional Own Signal | 98.43% | 97.95% | 97.12% | Unavailable | 110 | 163 | -0.134 pp |
| Conditional Combined | 98.47% | 98.05% | 97.12% | Unavailable | 103 | 144 | -0.103 pp |
| Adaptive Conditional T2 | 98.50% | 98.09% | 97.14% | Unavailable | 68 | 90 | -0.055 pp |
| Adaptive Conditional T0 | 98.55% | 98.11% | 97.29% | Unavailable | 74 | 94 | -0.050 pp |

### CNOS

| Policy | 組平均 BA | 最差組 BA | N recall | S recall | 修正 | 新增錯誤 | Net gain vs F1 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| F1 | 94.80% | 91.59% | 96.67% | 86.23% | 0 | 0 | +0.000 pp |
| F2 | 95.47% | 91.56% | 93.85% | 92.22% | 279 | 779 | -1.254 pp |
| Weighted KNN T0 | 96.86% | 93.97% | 96.92% | 94.01% | 207 | 254 | -0.118 pp |
| Weighted KNN T2 | 96.86% | 93.97% | 96.92% | 94.01% | 207 | 254 | -0.118 pp |
| Conditional Peeling | 96.06% | 92.62% | 97.03% | 92.22% | 172 | 162 | +0.025 pp |
| Conditional Own Signal | 94.29% | 89.58% | 97.01% | 83.83% | 141 | 124 | +0.043 pp |
| Conditional Combined | 93.30% | 89.66% | 97.09% | 82.63% | 150 | 135 | +0.038 pp |
| Adaptive Conditional T2 | 96.06% | 92.62% | 97.03% | 92.22% | 172 | 162 | +0.025 pp |
| Adaptive Conditional T0 | 96.06% | 92.62% | 97.03% | 92.22% | 172 | 162 | +0.025 pp |

C／N／O 的 C8／T2 有 68 個修正、90 個新增錯誤，BA 微升，accuracy 下降 0.055 個百分點。N 有 37 個淨修正。候選含真類別 39,632／39,694。C／N／O／S 的 C8 四組選 B1 Peeling，修正 172、引入 162。N 有 23 個、S 有 10 個淨修正，候選含真類別 39,796／39,861。相對 F2，C8 修正 739、引入 229，pooled BA 高 1.28 個百分點。C／N／O／S 的 Peeling group BA 在三組改善，apoferritin 下降約 1.72 個百分點。Own Signal-only 在 C／N／O 的 pooled BA 微升、accuracy 有 53 個淨新增錯誤，C／N／O／S 的 S recall 降至 83.83%。這是關於額外預測資訊的混合證據。

C8 在 C／N／O 最低 margin bin 修正 29、引入 43，在 C／N／O／S 最低 bin 修正 50、引入 40。C／N／O／S 的 $0.5<m\leq0.8$ bin 為 32／54，高 margin bin 為 45／29。候選可用性高，同一方法在不同元素與 margin 的表現仍有差異。對所有成功配對以固定 0.5 pseudocount 得到有限的 predictive Log Loss gain。C／N／O 的 C8／T2 相對 F1 為 0.1112 nats，C／N／O／S 為 0.1617 nats。這兩項是 out-of-sample probability diagnostics。 [候選 availability](local/classification-conditional-validation/geometry-conditioned/real/conditional_candidate_availability.csv) [Ambiguity](local/classification-conditional-validation/geometry-conditioned/real/conditional_geometry_ambiguity.csv) [逐元素、群組、F1／F2 配對及 log loss](local/classification-conditional-validation/geometry-conditioned/real/conditional_correction_gain.csv) [逐筆預測](local/classification-conditional-validation/geometry-conditioned/real/conditional_knn_predictions.csv)

M0 仍為 25%。M1 的 F1 25%，Conditional Own Signal 98.18%，自適應策略 98.44%。M2 的自適應策略為 32.81%。模擬資料獨立按四個 parent 分組，驗證了訊號可用時 reranking 能使用它。 [模擬結果](local/classification-conditional-validation/geometry-conditioned/simulation-j4/conditional_knn_results.csv)

## I. 科學結論

**Structure-assisted Element Classification** 在這五個資料來源有高辨識力。2 Å 的近鄰數量和與其配對的最近距離解釋了大部分效果。既有座標與精修先驗共同限定了實驗範圍，受控擾動顯示辨識能力對座標偏移敏感。

**Physical Signal Element Identification** 在人為固定幾何下，JCE 可估計匹配訊號，且能從獨立中性模擬提取辨識資訊。跨條件失敗與 scale、width 及 noise sensitivity 相符。真實來源域中訊號高度重疊，物理辨識的獨立真實證據仍不足。

**Conditional Signal Contribution** 在同一組幾何下，Peeling 有可測的增益，尤其見於 S 的 recall。C／N／O 的 Own Signal 在個別 BA／log-loss 比較有輕微增益，在 accuracy、硫和跨組方向上不穩定。四組曾參與多輪研究，這些是固定政策及 nested adaptive policy 的探索性效果量。獨立確認為後續工作。

## J. 效能與架構

| 研究 | SQLite s | Raw 重建 s | 幾何提取／擾動 s | 生成 s | JCE s | Preprocessing s | 全域或幾何搜尋 s | Reranking s | Wall s | Peak RSS GiB |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Geometry | 24.53 | 0.32 | 4.39 | — | — | 見各 G log | 見各 G log | — | 311.00 | Unavailable |
| Signal | 6.98 含 Raw | 合併 | — | 1.61 | 52.25 | 逐情境 | 逐情境 | — | 71.02 | 0.287 |
| Weighted | 24.22 | 0.30 | — | — | — | 1.54 | 317.16 | — | 360.86 | 4.22 |
| Conditional | 23.95 | 0.33 | — | — | — | 1.59 | 13.53 | 5.45 | 58.19 | 5.08 |

[Geometry 計時](local/classification-conditional-validation/geometry-audit/geometry_study_metadata.json) [Signal 計時](local/classification-conditional-validation/physical-identifiability/run.log) [Weighted 計時](local/classification-conditional-validation/weighted-knn/weighted_knn_metadata.json) [Conditional 計時](local/classification-conditional-validation/geometry-conditioned/real/conditional_knn_metadata.json)

SQLite 與原始特徵均每個主要真實 runner 載入一次。幾何擾動每個角色／來源／種子重建一次後共用。加權 KNN 每個 weight 用一次搜尋服務七個 k。條件式搜尋每個 fold／transformation 用一次 F1 前綴，每個權重與 $k_g$ 的重排供多個 $k_v$ 重用。兩種轉換仍各執行一次相同的 F1 幾何掃描，這項時間與記憶體支出可由後續研究減少。記憶體使用線性訓練點與有限前綴，沒有距離矩陣。Geometry 的峰值 RSS 因計時器無法讀取 sandbox 的 `kern.clockrate` 而 Unavailable，wall time 有記錄。

| 新增／修改檔案 | 責任 |
| --- | --- |
| `classification_conditional_validation_report.md`, `docs/developer/classification-dataset.md` | 報告與重現契約 |
| `cmake/RHBMGemDevTools.cmake`, `tests/CMakeLists.txt` | 開發工具建構及測試登錄 |
| `resources/tools/developer/qualification_label_invariance.py`, `qualification_label_invariance_test.py` | 獨立 certification gate 及退出路徑 |
| `src/core/classifier/LocalGeometry.hpp`, `LocalFittingFeatures.cpp` | 共用原先 KD-tree 幾何語意 |
| `src/core/classifier/ClassificationDataset.hpp/.cpp`, `GroupedValidation.cpp` | 同一次 SQLite 載入擷取 geometry，及受控 truth eligibility |
| `resources/tools/developer/ClassificationEvaluationMain.cpp`, `GeometryStudy.hpp` | Geometry study 與加權評估 |
| `resources/tools/developer/classification_geometry_summary.py`, `classification_geometry_plot.C` | 幾何分布、擾動與 ROOT 散點 |
| `resources/tools/developer/SignalStudy.hpp`, `SignalStudyMain.cpp`, `classification_signal_summary.py` | 固定幾何生成、JCE 估計與統計 |
| `src/core/classifier/KnnClassifier.hpp/.cpp`, `resources/tools/developer/KnnNeighborhoodStudy.hpp` | Active block packing 與加權 gap |
| `resources/tools/developer/classification_knn_study_summary.py` | 加權端點回歸與群組彙整 |
| `resources/tools/developer/ConditionalKnnStudy.hpp`, `ConditionalKnnStudyMain.cpp`, `classification_conditional_summary.py` | 候選前綴、重排、對照與配對證據 |
| `tests/core/classifier/ClassificationDataset_test.cpp`, `SignalStudy_test.cpp`, `KnnClassifier_test.cpp`, `ConditionalKnnStudy_test.cpp` | 涵蓋定義、數值、巢狀隔離、執行緒重播與失敗 |

## K. Roadmap 驗收總表

| Phase | Implementation | Numerical Tests | Integration Tests | Real／Simulation Validation | Commit |
| --- | --- | --- | --- | --- | --- |
| P5D.0 | Passed | Passed · 8 個狀態測試 | Passed · 6Z6U paired replay | Passed · 五來源 baseline 及四組 folds | `165919e7` |
| P5D | Passed | Passed · KD-tree／G6 parity／seeds | Passed · ON CTest | Passed · G1–G7、D1／D2、geometry-only inventory | `f3d652ff` |
| P5E | Passed | Passed · analytic kernel、fixed assignments、noise／scale | Passed · 公開 potential analysis、保存及分類 | Partial · 20 條件 Passed。獨立真實物理驗證與 synthetic Halo／Buffer 干預 Not Run | `b71532ef` |
| P5F-A | Passed | Passed · 端點、ties、極值與隔離 | Passed · 1／2／4 與 ON CTest | Passed · C／N／O、C／N／O／S | `6fd83a6a` |
| P5F-B | Passed | Passed · exact reranking、候選限制與 correction | Passed · 1／2／4、ON／OFF CTest | Passed · 兩個真實 cohort、M0／M1／M2 | 包含本報告的提交 |

## L. 下一階段建議

1. 維持 F1 作為 Task A 的主要 baseline，並一併報告座標擾動。
2. 將 F2 的 S 增益視為可重驗的方向。這批資料中小量 Peeling 權重比固定全量更穩定。
3. 保留 G7 作為最易解讀的兩維對照。G2 是單欄位中最佳的 KNN 候選，BA 仍低於 F1。
4. 將 Own Signal 的結論限於可控估計與合成散射證據。真實增益尚不足以支持獨立依賴它。
5. 優先隔離寬度／尺度／取樣域的偏移，並以相同 parent 做配對。在設計的強訊號中，局部混合影響小於跨條件偏移。
6. 保留 Feature-block Weighted KNN 為 C／N／O／S 的研究候選，保留零 Own Signal 的合法選項。
7. 保留 Geometry-conditioned KNN 及候選可用性診斷，主要檢驗有限的模糊區及跨家族一致性。
8. 延後 P4。較複雜分類器之前，先釐清可跨域的物理訊號和 Peeling 代價。
9. P5F-C 有研究價值，優先辨識 Peeling 與 own-signal likelihood 在受控資料中的可識別程度。
10. P5G 加入未參與選擇的獨立家族，可考慮 RNA 主導的 ribonucleoprotein、不同折疊與精修流程的可溶性複合體，以及與 Huc／PSII 無親緣的膜蛋白。每個家族內的重複 maps 保持同組。
11. P6 先界定 failure coverage、跨 Map shifts 和 margin 的關係，再評估 calibration 或 rejection。保持 raw votes 的診斷語意。
12. 所有新政策保留為研究選項。Production adoption 仍需要獨立家族確認及可重現的跨 Map 行為。
