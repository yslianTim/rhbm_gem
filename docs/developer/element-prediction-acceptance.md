# RHBM-GEM CNO Open-set Element Prediction 驗收報告

## MAD-only 採用決策

專案正式採用五項特徵直接進行 Robust MAD Scaling。CNO Closed-set Accuracy、CNO Closed-set Balanced Accuracy、Known Coverage 與 Known Effective Accuracy 的最低門檻由 95% 調整至 90%。C、N、O Recall 下限各為 90%。S 與 Other Unknown Recall 下限各為 85%，Unknown False Acceptance 上限為 15%，Known False Rejection 上限為 5%。

此前的消融在原政策下遭拒絕，因為 6CVM 的 MAD-only Known Effective Accuracy 為 8,718/9,201（94.75%）。相對退化為 36/9,201，低於該項 0.50 percentage point 的工程容忍值。新門檻在觀察既有 regression 結果後制定。以原始計數重新核對時，三組 reconstruction 及 pooled 結果皆通過 11 項新門檻、原定相對非劣化條件與 Other 誤接受整數限制。

8TO5 依此政策獨立評估。跨家族性能的結果另行記錄。資料、數值、模型完整性及正式實作一致性仍須通過各自驗收。下方為 v3 的歷史驗收證據。 [機器可讀政策](element-prediction-acceptance.json)

### 8TO5 跨家族驗證

兩個凍結模型使用同一份通過 JCE 認證的 8TO5／EMD-41435 SQLite v28 快照。A、B、M、N 鏈共 4,822 個 targets，包含 4,807 個 CNO 及 15 個 S。兩個模型均通過 11 項正式分類門檻。MAD-only 的 Known Effective Accuracy 為 4,742/4,807，原版為 4,733/4,807。兩者皆成功拒絕 15/15 個 S，Unavailability 為零。

8TO5 是與 apoferritin references 不同家族的 phycobilisome。此 reconstruction 曾用於早期 B4 凍結後評估。它未用於這次兩個模型的擬合、校準或調參，結果獨立於三組 regression pooled。單一 reconstruction 和 15 顆 S 支持本次個案驗收，跨更多家族的泛化仍需更多重建。 [8TO5 存檔](https://www.ebi.ac.uk/emdb/EMD-41435) · [完整指標及整數計數](element-prediction-acceptance.json)

## Acceptance Scope

CNO Open-set Element Prediction 在三組固定 Protein benchmark 及 pooled 結果均通過原驗收的 11 項門檻。正式 CLI 的 22,637 筆原始候選、狀態、元素、相容集合與分數重現凍結研究，混淆矩陣亦一致。本報告彙整原驗收結果。歷史比較設定、各階段 commits 和原始檔案索引見附錄。

| PDB／EMDB | Resolution Å | Chains | Targets | C | N | O | S | S 以外 Other | Width-bound 下／上 | Own Signal |
|---|---:|---|---:|---:|---:|---:|---:|---:|---|---:|
| 8DQV／EMD-27661 | 1.52 | A,B,U,V | 6,795 | 4,141 | 1,102 | 1,513 | 39 | 0 | 2／24 | 6,795 |
| 9EVX／EMD-50019 | 1.71 | A,B | 6,602 | 4,328 | 1,096 | 1,150 | 28 | 0 | 5／14 | 6,602 |
| 6CVM／EMD-7770 | 1.90 | A,Y | 9,240 | 5,184 | 1,450 | 2,567 | 39 | 0 | 25／71 | 9,240 |
| Pooled | — | — | 22,637 | 13,653 | 3,648 | 5,230 | 106 | 0 | 32／109 | 22,637 |

## Reference and Calibration Datasets

八組 unsharpened apoferritin reference reconstructions 為 6Z6U、6Z9E、6Z9F、7A6A、7A6B、7KOD、7VD8 與 8RQB，共 12,378 個 CNO references（C 7,094、N 1,987、O 3,297）。兩個校準快照也使用 unsharpened 資料，且其重建與 reference reconstructions 分離。校準來源的 chain scope 與各類樣本數如下。驗收重用既有 JCE 估計，並核對 SQLite 快照、原始檔指紋與逐筆輸入。 [機器可讀驗收證據](element-prediction-acceptance.json)

| View | Calibration | m | α | C support | N support | O support |
|---|---|---:|---:|---:|---:|---:|
| Integrated | 7N8O，A,B | 1 | 0.035 | 4,288 | 1,087 | 1,156 |
| Geometry | 6V21，A,Y | 15 | 0.01 | 887 | 248 | 347 |

## Production Classification Policy

Geometry View 包含兩項 Local Geometry Features。鄰居距離總和經固定小數解碼後除以 2 Å，最近鄰距離維持 Å。Integrated View 加入三項 Integrated Own Signal Features，即 Relative Integrated Magnitude、Relative Width 與 Signed Integrated Charge Fraction。五維座標使用模型凍結的轉換，包括積分量的 asinh 與各欄 MAD。Geometry View 選取 51 個候選，Integrated View 以等權平方距離重排後取前 15 名投票，再用指數為 0.5 的 CNO 類別先驗調整投票分數。

拒絕政策針對每個類別比較兩個視角。Integrated nonconformity 為同類完整 reference 母群中的最近平方距離。Geometry nonconformity 為同類最近 15 個平方距離的平均。各視角獨立採用 empirical quantile，取校準分數由小至大第 ceil((1−α)n) 項，原始分數等於 cutoff 時接受。

| View | C cutoff | N cutoff | O cutoff |
|---|---:|---:|---:|
| Integrated | 3.6553584527150527 | 4.8579952684490237 | 7.3276289503675844 |
| Geometry | 0.00085974170258140995 | 0.0048405591186266462 | 0.011732228088994484 |

原始 KNN 候選通過兩個 cutoff 即為 Predicted。相容集合為空時為 Unknown。相容集合非空且原始候選失敗時為 Ambiguous。缺任一特徵群組時為 Unavailable。S 與其他非氫原子仍參與幾何上下文，符合資格者亦參與 JCE normalization。

CLI 預設使用 `atom-cno-open-set-v1`，並支援 v3 自訂模型、target selection 與選用的標籤評估。C++ 與 Python 使用同一核心命令。CSV 記錄候選、決策、相容集合、分數和 votes。JSON 側車記錄模型識別、政策、各類及狀態計數、provenance 與 CSV digest。 [模型契約與重建](element-prediction.md)

## Classification Performance

| Metric | Gate | 8DQV | 9EVX | 6CVM | pooled | Status |
| --- | --- | --- | --- | --- | --- | --- |
| CNO Closed-set Accuracy | ≥95% | 99.05% (6692/6756) | 99.09% (6514/6574) | 98.86% (9096/9201) | 98.98% (22302/22531) | PASS |
| CNO Closed-set Balanced Accuracy | ≥95% | 98.29% (20359891607/20713190898) | 98.36% (1006052321/1022814600) | 97.97% (11045981/11275200) | 98.19% (389907713/397082520) | PASS |
| Known Coverage | ≥95% | 98.28% (6640/6756) | 98.52% (6477/6574) | 95.83% (8817/9201) | 97.35% (21934/22531) | PASS |
| Known Effective Accuracy | ≥95% | 97.71% (6601/6756) | 97.92% (6437/6574) | 95.14% (8754/9201) | 96.72% (21792/22531) | PASS |
| C Recall | ≥90% | 98.50% (4079/4141) | 98.71% (4272/4328) | 96.88% (5022/5184) | 97.95% (13373/13653) | PASS |
| N Recall | ≥90% | 94.46% (1041/1102) | 93.16% (1021/1096) | 92.97% (1348/1450) | 93.48% (3410/3648) | PASS |
| O Recall | ≥90% | 97.88% (1481/1513) | 99.48% (1144/1150) | 92.87% (2384/2567) | 95.77% (5009/5230) | PASS |
| S Unknown Recall | ≥85% | 97.44% (38/39) | 100.00% (28/28) | 89.74% (35/39) | 95.28% (101/106) | PASS |
| Other Unknown Recall | ≥85% | 97.44% (38/39) | 100.00% (28/28) | 89.74% (35/39) | 95.28% (101/106) | PASS |
| Unknown False Acceptance | ≤15% | 2.56% (1/39) | 0.00% (0/28) | 10.26% (4/39) | 4.72% (5/106) | PASS |
| Known False Rejection | ≤5% | 1.39% (94/6756) | 1.23% (81/6574) | 3.73% (343/9201) | 2.30% (518/22531) | PASS |

閉集指標使用原始 KNN candidate。AUROC 以最大相容值排序。OSCR 以候選相容值排序，正類分子只計正確候選。門檻判定使用實際整數分子及分母。
Unknown Precision、Ambiguous 與 Unavailable 都是診斷項。

## Confusion Matrices and Reliability

Other logger 使用 Unknown 作為正預測。

| Dataset | Truth | C | N | O | Unknown | Ambiguous | Unavailable |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 8DQV | C | 4079 | 9 | 0 | 53 | 0 | 0 |
| 8DQV | N | 30 | 1041 | 0 | 9 | 22 | 0 |
| 8DQV | O | 0 | 0 | 1481 | 32 | 0 | 0 |
| 8DQV | Other | 1 | 0 | 0 | 38 | 0 | 0 |
| 9EVX | C | 4272 | 7 | 0 | 49 | 0 | 0 |
| 9EVX | N | 32 | 1021 | 1 | 26 | 16 | 0 |
| 9EVX | O | 0 | 0 | 1144 | 6 | 0 | 0 |
| 9EVX | Other | 0 | 0 | 0 | 28 | 0 | 0 |
| 6CVM | C | 5022 | 16 | 4 | 137 | 5 | 0 |
| 6CVM | N | 43 | 1348 | 0 | 23 | 36 | 0 |
| 6CVM | O | 0 | 0 | 2384 | 183 | 0 | 0 |
| 6CVM | Other | 4 | 0 | 0 | 35 | 0 | 0 |
| pooled | C | 13373 | 32 | 4 | 239 | 5 | 0 |
| pooled | N | 105 | 3410 | 1 | 58 | 74 | 0 |
| pooled | O | 0 | 0 | 5009 | 221 | 0 | 0 |
| pooled | Other | 5 | 0 | 0 | 101 | 0 | 0 |

| Dataset | Element | Support | Recall | Precision | BA (OvR) | Accuracy (OvR) |
| --- | --- | --- | --- | --- | --- | --- |
| 8DQV | C | 4141 | 98.50% | 99.25% | 98.67% | 98.63% |
| 8DQV | N | 1102 | 94.46% | 99.14% | 97.15% | 98.97% |
| 8DQV | O | 1513 | 97.88% | 100.00% | 98.94% | 99.53% |
| 8DQV | Other | 39 | 97.44% | 28.79% | 98.02% | 98.60% |
| 9EVX | C | 4328 | 98.71% | 99.26% | 98.65% | 98.67% |
| 9EVX | N | 1096 | 93.16% | 99.32% | 96.51% | 98.76% |
| 9EVX | O | 1150 | 99.48% | 99.91% | 99.73% | 99.89% |
| 9EVX | Other | 28 | 100.00% | 25.69% | 99.38% | 98.77% |
| 6CVM | C | 5184 | 96.88% | 99.07% | 97.86% | 97.74% |
| 6CVM | N | 1450 | 92.97% | 98.83% | 96.38% | 98.72% |
| 6CVM | O | 2567 | 92.87% | 99.83% | 96.41% | 97.98% |
| 6CVM | Other | 39 | 89.74% | 9.26% | 93.01% | 96.24% |
| pooled | C | 13653 | 97.95% | 99.18% | 98.36% | 98.28% |
| pooled | N | 3648 | 93.48% | 99.07% | 96.65% | 98.81% |
| pooled | O | 5230 | 95.77% | 99.90% | 97.87% | 99.00% |
| pooled | Other | 106 | 95.28% | 16.32% | 96.49% | 97.69% |

| Dataset | Known abstention | Unknown precision | Ambiguous | Unavailable | Overall effective accuracy | Overall balanced accuracy | AUROC | OSCR |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8DQV | 1.72% (116/6756) | 28.79% | 0.32% | 0.00% | 97.70% | 97.07% | 0.99492 | 0.98564 |
| 9EVX | 1.48% (97/6574) | 25.69% | 0.24% | 0.00% | 97.92% | 97.84% | 0.99926 | 0.99029 |
| 6CVM | 4.17% (384/9201) | 9.26% | 0.44% | 0.00% | 95.12% | 93.11% | 0.98749 | 0.97653 |
| pooled | 2.65% (597/22531) | 16.32% | 0.35% | 0.00% | 96.71% | 95.62% | 0.99364 | 0.98379 |

| Dataset | Width lower correct CNO | Width upper correct CNO | Interior correct CNO |
| --- | --- | --- | --- |
| 8DQV | 100.00% (2/2) | 91.67% (22/24) | 97.73% (6577/6730) |
| 9EVX | 60.00% (3/5) | 85.71% (12/14) | 97.97% (6422/6555) |
| 6CVM | 88.00% (22/25) | 67.61% (48/71) | 95.38% (8684/9105) |

## Runtime and Resource Usage

| Dataset | 歷史 CNOS 基準 wall s | 正式政策 wall s | 歷史 CNOS 基準 peak RSS GiB | 正式政策 peak RSS GiB | Model load s | Feature prep s | Geometry search worker-s | Integrated rerank worker-s | Rejection worker-s | Publication s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8DQV | 6.207 | 5.214 | 2.114 | 2.471 | 0.024 | 0.032 | 0.364 | 0.010 | 0.520 | 0.048 |
| 9EVX | 4.535 | 3.520 | 2.127 | 2.633 | 0.024 | 0.045 | 0.365 | 0.010 | 0.515 | 0.046 |
| 6CVM | 5.023 | 4.971 | 1.952 | 2.540 | 0.024 | 0.054 | 0.529 | 0.018 | 0.765 | 0.067 |

wall 和 RSS 皆量測正式 CLI。三個搜尋／重排／拒絕欄是各 worker 的累計秒數。歷史基準的逐階段時間與各比較方案的逐組混淆矩陣、原始整數及表外指標見附錄。單次峰值 RSS 包含快照載入與發布配置；此處報告程序量測值。

## Numerical Reproducibility and Tests

- 正式訓練的六個 cutoff 與凍結研究值逐位元相同。測試涵蓋同類完整母群、tie、zero distance、經驗次序統計量、calibration support、非有限輸入及 binary64 溢位和下溢。
- 22,637 筆 production 候選、status、元素、相容集合、九個 score 欄、vote 最大值和 margin 與研究值相符。
- 1／2／4 workers 的 CSV 逐位元一致。排除執行時間與 worker 數後，JSON 相同。三組評估開關各自與同一 worker 設定相比保持推論相同。
- 單元測試固定無因次化和 frozen decode 的運算順序。
- 9EVX 的 SQLite 複本重排 C/N/O/S 評估標籤後，logger 的 S Unknown Recall 改變，預測 CSV 全等。此測試固定上游估計結果與非氫母群，驗證的是下游評估標籤隔離。上游 JCE 的模型與輸入定義見 [開發者文件](element-prediction.md)。

原驗收採用 Release、Ninja、OpenMP、ROOT、UMAP、Python bindings、experimental features 與既有 pinned dependencies。CMake 執行 cmake --build build/fixed-protein-release --parallel 4。完整矩陣執行 ctest --test-dir build/fixed-protein-release -j4 --output-on-failure。測試排程每次給一個測試完整四個 worker slots，保留測試要求的實際 OpenMP teams。所有 benchmark run 逐次執行。

| Check | Passed | Failed | Seconds |
| --- | --- | --- | --- |
| before_cleanup | 28 | 0 | 56.2 |
| after_cleanup | 28 | 0 | 58.81 |

首次乾淨建構的 log 時間區間為 290.7 秒，整理資源路徑後的補建構為 9.17 秒。清理後的乾淨全量建構為 272.46 秒。

首輪測試嘗試有兩組失敗。文件連結在正式報告與 JSON 建立後通過。將每個 CTest 排程項目配置四個處理器 slots 後，既有 Map Simulation 測試得以啟動它驗證的 OpenMP teams。

測試涵蓋 JCE numerical regression、Atom Feature Embedding、讀唯讀 SQLite、C++ consumer、Python bindings、自訂模型訓練／載入、CLI 驗證與失敗發布。SQLite 原始檔經 SHA-256 前後比對。

### Original acceptance checks

| Requirement | Status | Evidence |
| --- | --- | --- |
| Only fixed protein validation datasets | PASS | 8DQV、9EVX、6CVM |
| CNO-only classification | PASS | 12,378 CNO references |
| S treated as Other ground truth | PASS | Other matrix row and S Unknown Recall |
| Dimensionless Neighbor Distance Sum | PASS | Division by 2 Å after frozen decimal decoding |
| Equal-weight Integrated Distance | PASS | Five equal weights |
| Qualified Class-conditional Rejection | PASS | Independent empirical cutoffs in both views |
| 8DQV all required metrics pass | PASS | All 11 gates |
| 9EVX all required metrics pass | PASS | All 11 gates |
| 6CVM all required metrics pass | PASS | All 11 gates |
| Pooled benchmark passes | PASS | All 11 gates |
| Production CLI acceptance | PASS | 22,637 exact rows |
| Custom model compatibility | PASS | v3 fit/load and old format rejection |
| Complete CTest | PASS | Full suites before and after cleanup |
| OpenMP determinism | PASS | 1／2／4 worker CSV parity |
| Downstream evaluation-label isolation | PASS | 9EVX permutation and three evaluation toggles |
| JCE regression | PASS | Full CTest |
| Embedding regression | PASS | Full CTest |
| Research cleanup | PASS | Legacy code and artifacts removed |
| Develop branch only | PASS | Existing develop and no new branches or worktrees |
| Maximum four threads | PASS | Four workers per build or benchmark, scheduled tests |
| No Notion changes | PASS | Repository and local output only |

## Statistical Limitations

8DQV、9EVX、6CVM 的指定 chains 同時用於政策選擇與正式驗收。表中結果衡量此固定 Protein benchmark，獨立外部驗證仍需要未參與選擇的重建。7N8O 與 9EVX 同屬 Photosystem II，6V21 與八組 references 同屬 apoferritin 家族。重建及家族相關性限制結果外推，atom counts 描述各資料組的支持量。兩個視角的 cutoff 由經驗分布估得，診斷相容值沒有機率或名義涵蓋率的解讀。

## Appendix — Historical Qualification Evidence

### Study stages and commits

| Phase | 狀態 | 證據 | Commit |
|---|---|---|---|
| P0 | PASS | 重跑 B0–B4 並固定 22,637 筆 targets。B4 未達採用門檻 | b10b6723 |
| P1 | FAIL | 單視角 fixed grid 50 個、細化 80 個，0 個通過 | 86b8c491 |
| P2 | FAIL | Geometry、min、max 初始 550 個，細化 700 個，D4 250 個，0 個通過 | ea497478 |
| P3 | FAIL | Width-bound 規則與對照 24 個，局部密度 2,200 個，0 個通過 | 03d28fe9 |
| P4 | PASS | 來源組合 3,000 個，view-specific α 13,800 個，6 個通過 | 5acb2ef6 |
| P5 | PASS | v3 模型、C++、CLI、Python、CSV、JSON 與 logger | d5120226 |
| P6 | PASS | 正式 CLI 初次驗收、完整 CTest、研究清理與清理後重驗 | bfe5d3bf、6c033934 |

### Historical feature and policy crosswalk

歷史 `F1` 為 2 Å 內的鄰居距離總和（Å）及 Closest Neighbor Distance。`F1N` 將解碼後的總和除以 2 Å，並保留最近距離的 Å 單位。`Y5` 為三項 Integrated Own Signal Features。以下方案的研究實作、比較數據與實際 fallback 行為可由 `b10b6723` 的 `resources/tools/cno-open-set/compare.cpp`、`calibrate.py` 及 `docs/research/cno-open-set/baseline.md` 核對。正式 cutoff 的凍結設定見 `5acb2ef6` 的 `docs/research/cno-open-set/fixed-protein-p4-policy.json`。

| 代號 | 方案 | 實際設定 |
|---|---|---|
| B0 | CNOS 閉集基準，含 Geometry fallback | 搭載 format 1 的 12,426 個 CNOS references（C/N/O/S 7,094／1,987／3,297／48）。兩項幾何距離以 Å 表示並沿用既有凍結數值解碼。Integrated 距離的 Geometry／Own Signal 權重為 1／0.1。訊號缺失時使用完整 Geometry state。共同評估時，預測 S 映射為 Other。 |
| B1 | CNO 閉集分類，含 Geometry fallback | 12,378 個 CNO references，固定小數解碼，幾何距離以 Å 表示，權重 1／0.1。Geometry fallback 使用合格 CNO references 的兩維投影。 |
| B2 | 使用無因次化距離總和的 CNO 閉集分類 | 沿用 B1 的 CNO references、權重與 fallback，固定小數解碼後將距離總和除以 2 Å。 |
| B3 | 等權 Integrated CNO 閉集分類 | 沿用 B2 的 CNO references、解碼與 fallback，五項標準化座標等權。 |
| B4 | 依可用視角採用類別條件 conformal rank 拒絕 | 以 B3 為候選，完整特徵使用 7N8O 的 Integrated 校準，訊號缺失時改用 6V21 的 Geometry fallback 校準。兩視角各使用一個最近同類 reference（m=1），以 rank > 0.10 接受。每個 query 使用一個視角。 |
| Final | 雙視角類別條件 empirical quantile 拒絕 | 原始候選沿用完整特徵的 B3 設定。每一相容類別均通過兩個獨立 cutoff。Integrated 使用 7N8O、m=1、α=0.035，Geometry 使用 6V21、m=15、α=0.01。兩個群組均為推論必要條件。 |

相比 B4，正式政策加入 Geometry 相容交集並改用各視角獨立的 empirical cutoff。其餘五個合格候選使用 conformal ranks。六個 cutoff 的 empirical 模型具有較小的校準狀態。P4 通過後即停止政策搜尋。

### Candidate results and data provenance

| 階段 | 最接近的候選或控制 | 阻斷指標 |
|---|---|---|
| P0 | B4，Integrated conformal m=1、α=0.10 | 6CVM CNO 有效準確率 94.58%，S／Other recall 31/39，Other 誤接受 7/39 |
| P1 | Integrated empirical quantile m=1、α=0.09 | 6CVM S／Other recall 31/39，Other 誤接受 7/39 |
| P2 | Minimum compatibility，Integrated m=1、Geometry m=15、共用 α=0.01 | 6CVM CNO 有效準確率 95.80%，S／Other recall 33/39，Other 誤接受 6/39 |
| P3 | Integrated L=5、m=5 與原始 Geometry m=15 交集 | 6CVM S／Other recall 33/39，Other 誤接受 6/39 |
| P4 來源調整 | 7N8O A，Integrated conformal m=1、α=0.10 | 6CVM Known Coverage 93.71%，有效準確率 92.74% |
| P4 各視角 α | 7N8O Integrated m=1、α=0.035，6V21 Geometry m=15、α=0.01 | 全數通過 |

D4 校準使用 7N8O 的兩個不同 chains 交換兩層角色。兩個 chain 同屬一個 reconstruction，結果作經驗比較。P3 用最近同類 reference 的 5 或 15 個 leave-self-out 鄰居的平均平方距離建立局部尺度，並以 1e-12 正則化。三組全數 S 都在 width interior。6CVM B4 即使補回全部 38 個 width-bound CNO 錯誤，有效準確率的上限仍為 8,740/9,201。表中的搜尋量是實際執行列數，P4 來源與 α 批次會重複執行部分控制組。各階段候選、整數計數及逐原子 width-bound 記錄保存於研究 commits。P1、P2 的檔案分別是 fixed-protein-p1.jsonl、fixed-protein-p2.jsonl。P3 為 fixed-protein-p3.jsonl 和 fixed-protein-p3-width-bound.tsv。P4 的完整試驗記錄為 fixed-protein-p4.jsonl。路徑均位於各階段 commit 的 docs/research/cno-open-set。

| Pooled metric | B0 | B1 | B2 | B3 | B4 | Final |
| --- | --- | --- | --- | --- | --- | --- |
| CNO Closed-set Accuracy | 98.80% (22261/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) |
| CNO Closed-set Balanced Accuracy | 98.09% (389510233/397082520) | 98.19% (389907713/397082520) | 98.19% (389907713/397082520) | 98.19% (389907713/397082520) | 98.19% (389907713/397082520) | 98.19% (389907713/397082520) |
| Known Coverage | 99.81% (22489/22531) | 100.00% (22531/22531) | 100.00% (22531/22531) | 100.00% (22531/22531) | 97.46% (21958/22531) | 97.35% (21934/22531) |
| Known Effective Accuracy | 98.80% (22261/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) | 98.98% (22302/22531) | 96.52% (21747/22531) | 96.72% (21792/22531) |
| C Recall | 99.40% (13571/13653) | 99.70% (13612/13653) | 99.70% (13612/13653) | 99.70% (13612/13653) | 97.06% (13252/13653) | 97.95% (13373/13653) |
| N Recall | 94.96% (3464/3648) | 94.96% (3464/3648) | 94.96% (3464/3648) | 94.96% (3464/3648) | 92.76% (3384/3648) | 93.48% (3410/3648) |
| O Recall | 99.92% (5226/5230) | 99.92% (5226/5230) | 99.92% (5226/5230) | 99.92% (5226/5230) | 97.72% (5111/5230) | 95.77% (5009/5230) |
| S Unknown Recall | 99.06% (105/106) | 0.00% (0/106) | 0.00% (0/106) | 0.00% (0/106) | 87.74% (93/106) | 95.28% (101/106) |
| Other Unknown Recall | 99.06% (105/106) | 0.00% (0/106) | 0.00% (0/106) | 0.00% (0/106) | 87.74% (93/106) | 95.28% (101/106) |
| Unknown False Acceptance | 0.94% (1/106) | 100.00% (106/106) | 100.00% (106/106) | 100.00% (106/106) | 11.32% (12/106) | 4.72% (5/106) |
| Known False Rejection | 0.19% (42/22531) | 0.00% (0/22531) | 0.00% (0/22531) | 0.00% (0/22531) | 1.28% (288/22531) | 2.30% (518/22531) |

B1/B2 重跑重現原研究的 standardized coordinates、候選及預測。JSON 的 `baseline.fit.B0_integrated`、`B0_full_geometry`、`B0_qualified_geometry` 及 `B1`–`B3` 保存歷史擬合狀態。`baseline.performance` 保存 B0–B4 的逐組混淆矩陣、原始整數和表外指標。`baseline.cli` 保存 B0 的逐段時間，`baseline.input_identity.b4_policy_sha256` 保存歷史政策指紋。

六個原始輸入均位於指定的 /Users/yslian/data。

| Model | Map | Model SHA-256 | Map SHA-256 |
|---|---|---|---|
| 8dqv.cif | emd_27661_unsharpened.map | 78fe57b1bf671b26efc4226d80b844f0b0714c0a70632eccb7766440d07093d7 | 6efd345a180681e99f6e1fc5e55fa825607ce74d6130356816bcc1fc9d5e94a6 |
| 9evx.cif | emd_50019_unsharpened.map | e5d18a339a910992a29197faa17d4e1fa3b107a2f40ceabe8e0124fbd2c17211 | 29d0a77e23d60b44ea845bc20b34f7f8379d4f28bf25eebf76ce97ca6e83807c |
| 6cvm.cif | emd_7770_unsharpened.map | 8483d9096eadd9fb6538ff88b78daf010957f9718779ee613c97764a985d7a1d | e4b6e7bf92d0452f14e2f2f8c2dcca0e21818de62ebc3808040f7086ab584da7 |

`formal_model` 索引記錄 `atom-cno-open-set-v1`、model format 3 與序列化契約 `F1N-Y5-v1`。完整檔案 SHA-256 為 `084dce15e7bec5cdc2e9db742d9b4982b144f3e0b7b6b21d97f61e9108706165`，payload SHA-256 為 `0ffd432590d5610abe8ecfb5a015b8bca311bb3003578a04c9f70e6aeae567e0`。八組 references 和兩個校準來源均可透過正式訓練命令重建。JSON 保留 Model、Map、SQLite、reference、feature、score、模型與 CSV 的 SHA-256。 [原始索引](element-prediction-acceptance.json)

### Archival cleanup record

清理已取代的 CNOS 搭載模型、Geometry-only 推論分支、研究目錄、臨時 probe、sweep、歷史校準檔及過時選項。保留正式數值、模型檔、API、CLI、SQLite 和發布回歸測試。保留原始使用者 Model／Map、SQLite、其他本機研究資產、正式重建指引、機器可讀驗收證據與研究 commits。
