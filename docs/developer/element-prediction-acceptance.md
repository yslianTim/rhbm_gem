# RHBM-GEM Element Prediction 驗收

`atom-cno-open-set-v8` 使用 Format 7，固定 LORO 校準。性能診斷為 **PARTIAL**，通過 43/44 項參考門檻，v7 為 43/44。性能門檻沿用 v7 的診斷用途。三組固定回歸資料均未參與擬合或選擇門檻。這些資料已重複用於比較模型，不能視為首次盲測。 [完整指標、矩陣與資料指紋](element-prediction-acceptance.json)

**v8 減少了非 CNO 的誤接受，也增加了 CNO 的誤拒。** 三組合計，205 顆非 CNO 原子中被誤接受的數量從 4 降到 1，35,094 顆 CNO 中被拒絕的數量從 1,318 增至 1,688。已知元素有效正確率從 95.02% 降到 94.24%。這次採用統一訓練與 LORO 的設計，沒有依回歸結果調整門檻。

唯一未達標的是 **9EVX 已知元素誤拒率**，從 5.10% 上升到 6.54%，高於 5% 參考上限。淨增加的 310 顆誤拒中，274 顆來自 Side-chain，其中 246 顆為碳。Main-chain 的有效正確率在三組資料都略升，Side-chain 則都下降。

## 訓練與校準

28 組 Apoferritin 和六組 β-galactosidase 合併成 34 組訓練來源。94,045 筆合格原子包含 55,734 C、15,574 N、22,737 O。每組使用自身的 JCE 中位數，所有來源共用一組 frozen Robust MAD。先驗與投票保留原子計數，僅校準 ECDF 使用家族平衡，每組權重分別為 1/56 與 1/12。 [訓練 manifest](../../resources/models/element_prediction_training.json)

六組新增訓練來源的選鏈和元素分布如下。

| PDB／EMDB | Map | mmCIF label chains | 解析度 | Output | C | N | O |
|---|---|---|---:|---:|---:|---:|---:|
| 43LS／EMD-81969 | emdb-va-raw | A, E | 1.36 Å | 8,487 | 5,139 | 1,437 | 1,873 |
| 8RI8／EMD-19183 | emdb-va-raw | A, Y, E, F, G, H, I | 1.42 Å | 8,428 | 5,166 | 1,443 | 1,776 |
| 6X1Q／EMD-21995 | emdb-va-raw | A, U, E, F, G, H | 1.80 Å | 8,906 | 5,078 | 1,412 | 2,375 |
| 6CVM／EMD-7770 | unsharpened | A, Y, E, F, G, H, I | 1.90 Å | 9,264 | 5,198 | 1,450 | 2,572 |
| 9HKI／EMD-52230 | emdb-va-raw | A, Q, E, F, G | 1.90 Å | 9,188 | 5,184 | 1,450 | 2,512 |
| 6DRV／EMD-8908 | unsharpened | A | 2.20 Å | 8,222 | 5,199 | 1,454 | 1,529 |

28 組原始快照的 SHA-256 均符合 v7。六組 β-galactosidase 從本機 v28 分析資料庫分別匯出。6X1Q、6CVM、9HKI、6DRV 的 Joint JSON 與 v7 逐位元相符。43LS、8RI8 使用相同 mmCIF、map 和選鏈的新 run，七項數值認證結果一致。以 v7 重播，六組共 52,247 筆排序分數、三項門檻及原參考座標全部相同。manifest 以 `v7_provenance` 保留原始識別資料。

## 留出方式與門檻敏感度

在同一組 frozen MAD 座標下，獨立暴力搜尋重算每筆同元素 1-NN 平方距離。按重建和元素排序後，94,045 筆 LORO 分數與 [分數檔](../../resources/models/element_prediction_v8_calibration_scores.json) 完全相符。使用有理數重建各元素 ECDF，三個門檻都滿足 \(F(q^-) < 19/20 \le F(q)\)。

| 留出方式 | C | N | O |
|---|---:|---:|---:|
| LOAO，單一原子 | 0.10487045 | 0.18020131 | 0.21404582 |
| **LORO，單一重建** | **0.12536495** | **0.22341142** | **0.26329217** |
| LOGO，共同原始資料群組 | 0.14079965 | 0.24435573 | 0.28109065 |
| LOFO，整個蛋白質家族 | 0.25632881 | 0.58272449 | 0.45710353 |

[6CVM 的資料來源](https://nccat.nysbc.org/wp-content/uploads/2022/03/NCCAT-SPA-220314-Lecture08_EMDataResource-CL.pdf#page=19) 和 [6DRV 的研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC6091888/) 均指向 EMPIAR-10061。LOGO 將這兩組一起留出，其他來源各自成組，維持原 ECDF 權重。4,150 筆距離變大，C、N、O 門檻分別上升 12.31%、9.37%、6.76%。共同來源僅依可核實的紀錄分組，粒子重疊比例未知。

每顆原子皆符合 LOAO ≤ LORO ≤ LOGO ≤ LOFO。LOFO 有 50,849 筆分數高於 LORO。所有診斷都沿用同一個 scaler。LORO 允許同家族近鄰，95% 是訓練分數的加權分位數，無法保證新家族的涵蓋率。正式推論使用 LORO 估得的門檻，搜尋全部 94,045 筆 references。

## 固定跨家族驗證

8DQV 和 7UUR 是同一研究的兩個 Huc hydrogenase 重建，粒子層級的重疊未確認。9EVX 屬 Photosystem II。 [Huc 研究](https://www.nature.com/articles/s41586-023-05781-7)

| PDB／EMDB | 家族 | mmCIF label chains | 解析度 | Output |
|---|---|---|---:|---:|
| 8DQV／EMD-27661 | Huc hydrogenase | A, B, U, V, E, F, G, H, I, J, K, L | 1.52 Å | 6,839 |
| 7UUR／EMD-26801 | Huc hydrogenase | A, B, U, V, J, K, L, I, F, E, H, G | 1.67 Å | 6,841 |
| 9EVX／EMD-50019 | Photosystem II | A, B, C, D, E, F, G, H, I, J, K, L, M, N, O, P, Q, R, S, QI, RI, SI, TI, UI, VI, WI, XI, YI, ZI, AJ, BJ, CJ, MA, NA, OA | 1.71 Å | 21,619 |

三組驗證皆使用清單指定的 VA Raw Map，並依 mmCIF 選鏈保留指定的非聚合物原子。

下表各欄依序列出 v7 → v8。KEA 為已知元素有效正確率，KFR 為已知元素誤拒率，UFA 為未知元素誤接受率。Pooled 合併原子計數。家族平均以 1/4、1/4、1/2 加權 8DQV、7UUR、9EVX。

| 資料 | Closed-set Accuracy | KEA | KFR | UFA |
|---|---:|---:|---:|---:|
| 8DQV | 99.81% → 99.73% | 96.83% → 96.35% | 2.48% → 3.01% | 1.59% → 0.00% |
| 7UUR | 99.03% → 98.97% | 97.92% → 97.62% | 0.75% → 1.11% | 1.59% → 1.59% |
| 9EVX | 99.74% → 99.75% | 93.53% → 92.52% | 5.10% → 6.54% | 2.53% → 0.00% |
| Pooled | 99.62% → 99.60% | 95.02% → 94.24% | 3.76% → 4.81% | 1.95% → 0.49% |
| 家族平均 | 99.58% → 99.55% | 95.45% → 94.75% | 3.36% → 4.30% | 2.06% → 0.40% |

Main-chain 依 `AtomObject::IsMainChainAtom()` 判定，Side-chain 包含其餘所有目標。兩組混淆矩陣逐格相加等於整體結果。

| 資料 | Main-chain KEA | Side-chain KEA | Main-chain KFR | Side-chain KFR |
|---|---:|---:|---:|---:|
| 8DQV | 97.39% → 97.64% | 96.17% → 94.87% | 2.39% → 2.31% | 2.58% → 3.83% |
| 7UUR | 99.26% → 99.31% | 96.36% → 95.66% | 0.60% → 0.55% | 0.92% → 1.75% |
| 9EVX | 93.70% → 93.73% | 93.34% → 91.11% | 5.72% → 6.03% | 4.39% → 7.13% |
| Pooled | 95.49% → 95.57% | 94.47% → 92.71% | 4.08% → 4.25% | 3.38% → 5.46% |

合併三組資料的非 CNO 結果如下。分母為各元素的真實數量。其餘狀態與分組指標見機器可讀報告。

| 元素 | 數量 | Unknown 數量 v7 → v8 | 誤接受數量 v7 → v8 |
|---|---:|---:|---:|
| S | 178 | 174 → 177 | 4 → 1 |
| Mg | 2 | 2 → 2 | 0 → 0 |
| Cl | 2 | 2 → 2 | 0 → 0 |
| Fe | 21 | 21 → 21 | 0 → 0 |
| Ni | 2 | 2 → 2 | 0 → 0 |

## 性能參考門檻

| 指標 | 參考門檻 |
|---|---:|
| Closed-set Accuracy | ≥90% |
| Closed-set Balanced Accuracy | ≥90% |
| Known Coverage | ≥90% |
| Known Effective Accuracy | ≥90% |
| C Recall | ≥90% |
| N Recall | ≥90% |
| O Recall | ≥90% |
| S Unknown Recall | ≥85% |
| Other Unknown Recall | ≥85% |
| Unknown False Acceptance | ≤15% |
| Known False Rejection | ≤5% |

未達門檻的項目如下。

| 資料 | 指標 | 實際值 |
|---|---|---:|
| 9EVX | Known False Rejection | 6.54% |

## 執行成本與重現性

模型由 4,722,447 增至 10,629,343 bytes。v8 按元素及重建分組後，校準共計算 3,638,611,942 次查詢原子到參考原子的平方距離。Release 版使用 4 workers 從 SQLite 訓練並寫檔，v7 重播耗時 101.74 秒，v8 耗時 103.63 秒。下表為相同驗證快照、4 workers、開啟標籤評估時的 `inference_wall`，不含載入與寫檔。各次均為本機單次量測，背景同時執行其他驗證工作。

| 資料 | v7 秒 | v8 秒 |
|---|---:|---:|
| 8DQV | 0.620 | 1.686 |
| 7UUR | 0.572 | 1.440 |
| 9EVX | 1.610 | 4.023 |

三組驗證快照以原始 mmCIF、VA Raw Map 和原選鏈重建，均通過 JCE 數值認證。v7 的預測 CSV 與舊報告 SHA-256 相符。各組切換 `--evaluate-labels` 後 v8 預測 CSV 位元組不變。1、4 workers 和反序 manifest 均產生相同模型與分數檔。Installed Consumer 通過，安裝版 CLI 及 Python 對 8DQV 的輸出與直接載入 v8 相同。

完整 CTest 重跑通過 28/28。首輪 `PureHaloSupportExclusionTest.ExtendedSearchQualifiesAssemblyAndFeedsEveryDownstreamStage` 的 `group_alpha_training_seconds` 量到 0 秒，未通過正值斷言。重跑前未修改程式或測試。
