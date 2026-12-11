# RHBM-GEM Element Prediction 驗收

正式模型為 `atom-cno-open-set-v7`。性能診斷為 **PARTIAL**，44 項適用門檻中有 43 項通過、1 項未達標。校準在產生驗證預測前固定，性能結果用於診斷。 [完整指標、矩陣與資料指紋](element-prediction-acceptance.json)

## 參考模型與校準

28 組 Apoferritin 提供 41,798 筆 CNO references，C、N、O 分別為 24,770、6,928、10,100。以原 manifest 的快照重建後，reference identities、標準化矩陣、MAD scaler、class priors 與 active feature mask 均與 v6 逐值一致。每組校準來源使用自己的 run-local medians 和同一個 frozen scaler。共同 α 為 0.05，六組 β-galactosidase 各占 1/6。 [訓練 manifest](../../resources/models/element_prediction_training.json)

| PDB／EMDB | Map | mmCIF label chains | 解析度 | Output | C | N | O |
|---|---|---|---:|---:|---:|---:|---:|
| 43LS／EMD-81969 | emdb-va-raw | A, E | 1.36 Å | 8,487 | 5,139 | 1,437 | 1,873 |
| 8RI8／EMD-19183 | emdb-va-raw | A, Y, E, F, G, H, I | 1.42 Å | 8,428 | 5,166 | 1,443 | 1,776 |
| 6X1Q／EMD-21995 | emdb-va-raw | A, U, E, F, G, H | 1.80 Å | 8,906 | 5,078 | 1,412 | 2,375 |
| 6CVM／EMD-7770 | unsharpened | A, Y, E, F, G, H, I | 1.90 Å | 9,264 | 5,198 | 1,450 | 2,572 |
| 9HKI／EMD-52230 | emdb-va-raw | A, Q, E, F, G | 1.90 Å | 9,188 | 5,184 | 1,450 | 2,512 |
| 6DRV／EMD-8908 | unsharpened | A | 2.20 Å | 8,222 | 5,199 | 1,454 | 1,529 |

| Class | Cutoff | 省略 6DRV 後的相對變化 | 6DRV 的留出相容率 |
|---|---:|---:|---:|
| C | 0.43205189081279716 | -15.34% | 88.56% |
| N | 0.7212343527700477 | -9.17% | 90.10% |
| O | 0.6750258225281478 | -11.10% | 91.24% |

三個門檻都以獨立有理數 ECDF 核對。每個門檻下方的累積質量小於 19/20，納入門檻值後達到 19/20。六次留一重建診斷的門檻與相容率收錄於機器可讀證據。 [各來源校準分數](../../resources/models/element_prediction_v7_calibration_scores.json)

## 固定跨家族驗證

8DQV 和 7UUR 是同一研究的兩個 Huc hydrogenase 重建，粒子層級的重疊未確認。9EVX 屬 Photosystem II。7UUR 曾用於 v6 校準，因此 v6 的結果用於配對行為比較。 [Huc 研究](https://www.nature.com/articles/s41586-023-05781-7)

| PDB／EMDB | 家族 | mmCIF label chains | 解析度 | Output |
|---|---|---|---:|---:|
| 8DQV／EMD-27661 | Huc hydrogenase | A, B, U, V, E, F, G, H, I, J, K, L | 1.52 Å | 6,839 |
| 7UUR／EMD-26801 | Huc hydrogenase | A, B, U, V, J, K, L, I, F, E, H, G | 1.67 Å | 6,841 |
| 9EVX／EMD-50019 | Photosystem II | A, B, C, D, E, F, G, H, I, J, K, L, M, N, O, P, Q, R, S, QI, RI, SI, TI, UI, VI, WI, XI, YI, ZI, AJ, BJ, CJ, MA, NA, OA | 1.71 Å | 21,619 |

三組驗證皆使用清單指定的 VA Raw Map。mmCIF 選鏈包含主鏈、側鏈及選定的非聚合物原子。8DQV 與 9EVX 的 Output 數與 v6 歷史驗收不同，兩模型配對時使用同一份新快照。

| 資料 | Closed-set Accuracy | v6 KEA | v7 KEA | v7 KFR | v7 UFA |
|---|---:|---:|---:|---:|---:|
| 8DQV | 99.81% | 93.18% | 96.83% | 2.48% | 1.59% |
| 7UUR | 99.03% | 96.16% | 97.92% | 0.75% | 1.59% |
| 9EVX | 99.74% | 87.90% | 93.53% | 5.10% | 2.53% |
| Pooled | 99.62% | 90.52% | 95.02% | 3.76% | 1.95% |
| Family-balanced Macro | 99.58% | 91.29% | 95.45% | 3.36% | 2.06% |

Pooled 使用合併原子計數。Family-balanced Macro 用 1/4、1/4、1/2 分別加權 8DQV、7UUR、9EVX，只對每組都有定義的指標給出結果。Main-chain 與 Side-chain 的混淆矩陣逐格相加等於 Overall。KEA 為 Known Effective Accuracy，KFR 為 Known False Rejection，UFA 為 Unknown False Acceptance。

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
| 9EVX | Known False Rejection | 5.10% |

## 資格與重現性

九組資料的 mmCIF、map 與 SQLite 指紋已核對。每組通過 Width Calibration、Projected KKT、Endpoint Verification 與 Independent Replay，Output inventory 與選鏈原子逐一相符。

1 與 4 workers、以及反轉 manifest 來源順序皆產生位元組相同的模型與分數。配對驗證的五維特徵、Geometry 候選、Integrated voting neighbors、raw candidate 與 nonconformity 完全一致。切換 `--evaluate-labels` 後預測 CSV 的位元組相同。

Release build、完整 CTest（28 項）及 Installed Consumer 驗證均通過。
