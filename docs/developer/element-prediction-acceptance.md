# RHBM-GEM Element Prediction 驗收

正式模型為 `atom-cno-open-set-v4`。Geometry View 取 30 個候選，Integrated View 以五維等權重距離重排並保留 15 個投票近鄰。三組固定 regression、pooled 與 8TO5 均通過適用門檻。 [演算法與重現方式](element-prediction.md) · [完整指標與指紋](element-prediction-acceptance.json)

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

## 模型與校準

`element_prediction_v4.json` 使用 artifact format 4 與 `local-geometry-integrated-own-signal-mad-v1`。七組 Apoferritin 的 EMDB VA Raw Maps 通過完整 JCE 認證。解析度範圍為 1.19–1.76 Å。五維矩陣包含 10,485 筆 references，C／N／O 為 6,157／1,724／2,604。 [訓練 manifest](../../resources/models/element_prediction_training.json) · [各來源與資料指紋](element-prediction-acceptance.json)

| 校準視角 | Reconstruction／鏈 | C cutoff | N cutoff | O cutoff | C／N／O 支援量 |
|---|---|---:|---:|---:|---:|
| Integrated | 7N8O／A、B | 3.0088398076134553 | 6.0536447926515136 | 4.898227683562598 | 4,288／1,087／1,156 |
| Geometry | 6V21／A、Y | 0.00064120667270784295 | 0.0021367477213707292 | 0.028472184616016021 | 887／248／347 |

## 固定驗證

| PDB／EMDB | 解析度 | Chains | Targets | Known Effective Accuracy |
|---|---:|---|---:|---:|
| 8DQV／EMD-27661 | 1.52 Å | A、B、U、V | 6,795 | 98.05%（6,624／6,756） |
| 9EVX／EMD-50019 | 1.71 Å | A、B | 6,602 | 97.96%（6,440／6,574） |
| 6CVM／EMD-7770 | 1.90 Å | A、Y | 9,240 | 93.64%（8,616／9,201） |
| Pooled | — | — | 22,637 | 96.22%（21,680／22,531） |
| 8TO5／EMD-41435 | 1.87 Å | A、B、M、N | 4,822 | 99.27%（4,772／4,807） |

6CVM 的 O Recall 為 93.61%，Known False Rejection 為 4.88%。前三組合併的 Closed-set Accuracy 為 99.10%，Closed-set Balanced Accuracy 為 98.78%。8TO5 為獨立列示的 phycobilisome 跨家族驗證，Unknown False Acceptance 為 0.00%。 [混淆矩陣與逐元素指標](element-prediction-acceptance.json)

固定驗證使用所列 unsharpened 重建，非 CNO 樣本以其中的 S 為主。結果適用於這組工程驗收。

## 可重現性

同一 manifest 的 1 與 4 workers 重訓結果逐位元一致。用正式 scorer 重播兩個校準視角的支持量與六個 cutoffs。 可攜式 manifest 重建 bundled model 的檔案指紋一致。Release 完整 CTest 26 項全數通過，無跳過。四組 bundled 推論與候選驗收 CSV 逐位元相同。安裝後 8TO5 推論與模型檔案指紋均通過。 [模型與驗證指紋](element-prediction-acceptance.json)
