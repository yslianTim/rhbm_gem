# RHBM-GEM Element Prediction 驗收

正式模型為 `atom-cno-open-set-v3`，使用五項原始特徵與 frozen Robust MAD Scaling。Geometry View 取得 30 個候選，Integrated View 以五維等權重距離重排並保留 15 個投票近鄰。三組固定 regression、pooled 與 8TO5 通過各自適用的門檻。 [演算法與重建方法](element-prediction.md) · [完整指標與指紋](element-prediction-acceptance.json)

## 驗收門檻

| 指標 | 門檻 |
|---|---:|
| CNO Closed-set Accuracy | ≥90% |
| CNO Closed-set Balanced Accuracy | ≥90% |
| Known Coverage | ≥90% |
| Known Effective Accuracy | ≥90% |
| C、N、O Recall | 各 ≥90% |
| S、Other Unknown Recall | 各 ≥85% |
| Unknown False Acceptance | ≤15% |
| Known False Rejection | ≤5% |

與 k=51 比較時，套用預先凍結的非劣化門檻、Other 誤接受計數及逐原子不變性要求。30 和 50 通過資格，最後依 0.20 pp 內視為近似等效的規則選 30。30 的完整整數平台為 [24,36]，各組 Known Effective Accuracy 最大中心偏移為 0.1304 pp。 [凍結門檻](../research/element-geometry-candidates/protocol.json) · [選擇紀錄](../research/element-geometry-candidates/selection.json) · [平台證據](../research/element-geometry-candidates/plateaus.md)

## 模型與校準

`element_prediction_v4.json` 使用 artifact format 4 及 feature contract `local-geometry-integrated-own-signal-mad-v1`。八組 apoferritin references 為 6Z6U、6Z9E、6Z9F、7A6A、7A6B、7KOD、7VD8、8RQB。五維矩陣包含 12,378 顆原子，C／N／O 分別為 7,094／1,987／3,297。訓練 CLI 重建的 MAD、參考矩陣、身份、priors、拒絕校準與距離權重逐位元符合同一科學狀態。 [模型比對](../research/element-geometry-candidates/adoption.json)

| 校準視角 | Reconstruction／鏈 | C cutoff | N cutoff | O cutoff | C／N／O 支援量 |
|---|---|---:|---:|---:|---|
| Integrated | 7N8O／A、B | 4.231265477570497 | 5.75884335575221 | 6.374262050565971 | 4,288／1,087／1,156 |
| Geometry | 6V21／A、Y | 0.00085974170258140995 | 0.0048405591186266462 | 0.011732228088994484 | 887／248／347 |

## 固定 regression

| PDB／EMDB | 解析度 | Chains | Targets | 正式 Known Effective Accuracy |
|---|---:|---|---:|---:|
| 8DQV／EMD-27661 | 1.52 Å | A、B、U、V | 6,795 | 97.79%（6,607／6,756） |
| 9EVX／EMD-50019 | 1.71 Å | A、B | 6,602 | 98.08%（6,448／6,574） |
| 6CVM／EMD-7770 | 1.90 Å | A、Y | 9,240 | 94.92%（8,734／9,201） |
| Pooled | — | — | 22,637 | 96.71%（21,789／22,531） |

Pooled Closed-set Accuracy 為 99.10%，Closed-set Balanced Accuracy 為 98.31%，Known Coverage 為 97.31%。106 顆 S 中有 100 顆判為 Unknown，六顆誤接受，Unavailable 為 0。 [混淆矩陣與逐元素指標](element-prediction-acceptance.json)

## 8TO5 跨家族驗證

8TO5／EMD-41435 為 1.87 Å phycobilisome 重建。驗收使用 A、B、M、N 鏈的 4,822 顆原子。正式 Known Effective Accuracy 為 98.71%（4,745／4,807），Known Coverage 為 99.00%，S Unknown Recall 為 100%（15／15），Unavailable 與 Other 誤接受均為 0。8TO5 在政策凍結後獨立驗證，未納入 pooled。使用者授權共享 SQLite v28 的同一重建，k=51 預測 CSV 與原認證逐位元一致。跨家族驗收文件記錄新舊 Joint UUID 與 SQLite SHA-256。 [跨家族驗證](../research/element-geometry-candidates/cross-family.md)

現有適用範圍涵蓋所列 unsharpened 重建、CNO 元素與原資料中有限的 S 樣本。 [輸入資料範圍](element-prediction-acceptance.json)

## 數值、軟體及安裝

1、2、4 workers 重訓產生逐位元相同的正式模型。四組 production replay 的 CSV 在不同 worker 數和清理前後逐位元一致。Release 完整 CTest 共 28 項，全數通過，無跳過。安裝 consumer 與正式模型檔案指紋均通過。 [逐原子 replay](../research/element-geometry-candidates/production-replay.json) · [軟體與安裝驗收](../research/element-geometry-candidates/software-certification.json)
