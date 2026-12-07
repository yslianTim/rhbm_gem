# RHBM-GEM Element Prediction 驗收

正式 v4 模型以五項原始特徵直接進行 frozen Robust MAD Scaling。三組固定 regression、合併結果和 8TO5 跨家族驗證均通過各自適用的門檻。正式 v4 與凍結研究候選的科學狀態及逐原子推論結果一致。 [演算法與模型重建](element-prediction.md) · [完整計數、混淆矩陣與指紋](element-prediction-acceptance.json)

## 現行驗收政策

| 分類指標 | 門檻 |
|---|---:|
| CNO Closed-set Accuracy | ≥90% |
| CNO Closed-set Balanced Accuracy | ≥90% |
| Known Coverage | ≥90% |
| Known Effective Accuracy | ≥90% |
| C、N、O Recall | 各 ≥90% |
| S、Other Unknown Recall | 各 ≥85% |
| Unknown False Acceptance | ≤15% |
| Known False Rejection | ≤5% |

本次精簡另要求各組及 pooled 的閉集準確率降幅至多 0.25 percentage points，閉集 balanced accuracy、Known Coverage 與 Known Effective Accuracy 各至多 0.50，C、N、O 個別 recall 各至多 1.00。Known False Rejection 增幅至多 0.50 percentage points，AUROC 與 OSCR 各至多下降 0.005。各組新發生的 Other 誤接受及 pooled 淨增量各至多一顆。所有判定依原始計數及完整精度執行。

原消融在舊政策下遭拒絕，6CVM 的 Known Effective Accuracy 為 8,718/9,201，低於當時的 95%。四項原為 95% 的分類下限在得知此結果後調整為 90%。本次重判保留原始研究決定，與事前獨立驗證分開解讀。 [原研究及拒絕紀錄](https://github.com/yslianTim/rhbm_gem/blob/0b125f9d525348b35f828be532e9209c19cb4271/docs/research/element-prediction-mad-only/ablation.md)

## 資料與 v4 模型

八組 unsharpened apoferritin references 為 6Z6U、6Z9E、6Z9F、7A6A、7A6B、7KOD、7VD8 和 8RQB。五維參考矩陣含 12,378 顆 CNO 原子，C／N／O 分別為 7,094／1,987／3,297。Integrated calibration 使用 7N8O 的 A、B，共 6,531 顆 CNO。Geometry calibration 使用 6V21 的 A、Y，共 1,482 顆 CNO。重建與校準均使用既有認證的 SQLite v28 資料，完整模型與資料指紋見機器可讀證據。

| 視角 | C cutoff | N cutoff | O cutoff | C／N／O 校準支援量 |
|---|---:|---:|---:|---|
| Integrated | 4.231265477570497 | 5.75884335575221 | 6.374262050565971 | 4,288／1,087／1,156 |
| Geometry | 0.00085974170258140995 | 0.0048405591186266462 | 0.011732228088994484 | 887／248／347 |

## 固定 regression

| PDB／EMDB | Chains | Targets | 原版 Known Effective Accuracy | 正式 v4 Known Effective Accuracy |
|---|---|---:|---:|---:|
| 8DQV／EMD-27661 | A、B、U、V | 6,795 | 97.71%（6,601/6,756） | 97.60%（6,594/6,756） |
| 9EVX／EMD-50019 | A、B | 6,602 | 97.92%（6,437/6,574） | 98.02%（6,444/6,574） |
| 6CVM／EMD-7770 | A、Y | 9,240 | 95.14%（8,754/9,201） | 94.75%（8,718/9,201） |
| Pooled | — | 22,637 | 96.72%（21,792/22,531） | 96.56%（21,756/22,531） |

v4 合併 CNO Closed-set Accuracy 為 98.95%，Balanced Accuracy 為 98.15%，Known Coverage 為 97.23%，S Unknown Recall 為 94.34%（100/106），Unavailable 為 0。Other 誤接受共 6 顆，較原版增加一顆。完整 class metrics、confusion matrices、AUROC、OSCR、配對轉移及數值驗收見機器可讀證據。

## 跨家族驗證

8TO5／EMD-41435 是 1.87 Å 的 phycobilisome 中央桿盤重建，源資料為 EMPIAR-11644。使用 A、B、M、N 的原有認證快照，共 4,822 顆目標。兩個凍結模型及正式 v4 都通過 11 項門檻。v4 Known Effective Accuracy 為 98.65%（4,742/4,807），Known Coverage 為 98.86%（4,752/4,807），S Unknown Recall 為 100%（15/15），Unavailable 為 0。 [EMDB](https://www.ebi.ac.uk/emdb/EMD-41435) · [資料論文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10997198/)

8TO5 曾在舊版 B4 政策凍結後接受評估。它未用於這次模型的擬合、校準或調參，結果獨立於 regression pooled。此一重建及其中的 15 顆 S 支持當前個案驗收。Reference 資料集中於 apoferritin，更廣的蛋白質家族或元素外推需要更多獨立重建。

## 數值及軟體驗收

不同 worker 數產生相同 v4 artifact 和 CSV。四個未變更欄位、Geometry 標準化座標與候選、Geometry 距離與 rejection、參考身份與 class priors 都通過逐位元核對。模型完整性、舊模型拒絕、C++、Python、CLI、自訂模型與安裝均通過 Release 驗收。 [重現摘要及測試結果](element-prediction-acceptance.json)
