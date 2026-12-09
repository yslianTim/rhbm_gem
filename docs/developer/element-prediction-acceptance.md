# RHBM-GEM Element Prediction 驗收

正式採用 `atom-cno-open-set-v5`（**ADOPTED**）。以完整共同 α 斷點搜尋選出 **BEST_COMPROMISE**。分類性能為 **PARTIAL**，共 87 項適用門檻通過、8 項未通過。分類性能門檻用於診斷，模型採用依據資料完整性、數值正確性、可重現性及軟體驗證。 [完整指標、混淆矩陣與指紋](element-prediction-acceptance.json)

## 模型與校準

28 組合格 Apoferritin 共 41,798 個 CNO references。C／N／O 為 24,770／6,928／10,100，包含 corrected 22FX 恢復的 Oxygen reference。名目 EMDB 解析度為 1.09–2.08 Å。以 Geometry 30-NN 取候選，Integrated 15-NN 等權投票，完整同類別 1-NN 執行拒絕。單一校準來源為 7N8O unsharpened map 的 A、B 鏈，共同 α 為 **0.05543352657129569**。 [演算法與重現指南](element-prediction.md) · [訓練 manifest](../../resources/models/element_prediction_training.json)

| 類別 | 校準支持量 | 分位排名 | Cutoff |
|---|---:|---:|---:|
| C | 4,288 | 4,051 | 1.0423551502606312 |
| N | 1,087 | 1,027 | 1.2811968315141224 |
| O | 1,156 | 1,092 | 1.5731369749127964 |

## 固定驗證

8DQV、6CVM、9EVX 都以原 unsharpened snapshots 重播。Pooled 只合併這三組的原始計數與排序分數。8TO5 獨立列示。7N8O 與開發資料不計入固定驗證。

| PDB／EMDB | 鏈 | Targets | CNO | CNO Closed Accuracy | Known Effective Accuracy | Known False Rejection | Unknown False Acceptance |
|---|---|---:|---:|---:|---:|---:|---:|
| 8DQV／EMD-27661 | A, B, U, V | 6,795 | 6,756 | 99.88% | 99.50% (6,722/6,756) | 0.30% (20/6,756) | 12.82% (5/39) |
| 6CVM／EMD-7770 | A, Y | 9,240 | 9,201 | 98.20% | 97.04% (8,929/9,201) | 0.78% (72/9,201) | 17.95% (7/39) |
| 9EVX／EMD-50019 | A, B | 6,602 | 6,574 | 99.73% | 99.30% (6,528/6,574) | 0.23% (15/6,574) | 3.57% (1/28) |
| Pooled | — | 22,637 | 22,531 | 99.15% | 98.44% (22,179/22,531) | 0.47% (107/22,531) | 12.26% (13/106) |
| 8TO5／EMD-41435 | A, B, M, N | 4,822 | 4,807 | 99.92% | 99.23% (4,770/4,807) | 0.40% (19/4,807) | 26.67% (4/15) |

## 性能參考門檻

以下絕對門檻與 v4 工程非劣性容許退化沿用歷史契約。非劣性以相同 query identities 與 feature inputs 的 B0 結果為基準。JSON 同時提供 corrected 七組 B0c 的配對比較。 [歷史 v4 驗收紀錄](https://github.com/yslianTim/rhbm_gem/blob/65b72fcb58fe9b90eee91193072632031fd12260/docs/developer/element-prediction-acceptance.md)

| 指標 | 絕對門檻 | B0 可容許退化 |
|---|---:|---:|
| Closed-set Accuracy | ≥90.00% | 0.25 pp |
| Closed-set Balanced Accuracy | ≥90.00% | 0.50 pp |
| Known Coverage | ≥90.00% | 0.50 pp |
| Known Effective Accuracy | ≥90.00% | 0.50 pp |
| C Recall | ≥90.00% | 1.00 pp |
| N Recall | ≥90.00% | 1.00 pp |
| O Recall | ≥90.00% | 1.00 pp |
| S Unknown Recall | ≥85.00% | — |
| Other Unknown Recall | ≥85.00% | — |
| Unknown False Acceptance | ≤15.00% | — |
| Known False Rejection | ≤5.00% | — |
| OSCR | — | 0.50 pp |

### 未達標項目

| 資料 | 門檻類型 | 指標 | 實際 | 要求 | 差距 | 狀態 |
|---|---|---|---:|---:|---:|---|
| 6CVM | 絕對 | S Unknown Recall | 82.05% | ≥85.00% | -2.949 pp | **FAIL** |
| 6CVM | 絕對 | Other Unknown Recall | 82.05% | ≥85.00% | -2.949 pp | **FAIL** |
| 6CVM | 絕對 | Unknown False Acceptance | 17.95% | ≤15.00% | -2.949 pp | **FAIL** |
| 6CVM | 相對 B0 | Closed-set Accuracy | 98.20% | ≥98.26% | -0.065 pp | **FAIL** |
| 6CVM | 相對 B0 | OSCR | 96.35% | ≥96.97% | -0.617 pp | **FAIL** |
| 8TO5 | 絕對 | S Unknown Recall | 73.33% | ≥85.00% | -11.667 pp | **FAIL** |
| 8TO5 | 絕對 | Other Unknown Recall | 73.33% | ≥85.00% | -11.667 pp | **FAIL** |
| 8TO5 | 絕對 | Unknown False Acceptance | 26.67% | ≤15.00% | -11.667 pp | **FAIL** |

所有適用門檻的實際值、差距、PASS／FAIL／N/A 都記錄在 JSON。Known False Rejection 只計入 CNO 被判 Unknown，Known Abstention 另外包含 Ambiguous 與 Unavailable。6CVM 有 166／9,201 個 closed-set 錯誤，較 B0 多 29 個，相對門檻差約六個正確候選。其硫誤接受為 7／39，8TO5 為 4／15。OSCR 的差距同時受候選正確性與相容性分數排序影響。由於非 CNO 驗證支持量有限，固定組的誤接受率應與分子及分母一起解讀。 [逐項結果](element-prediction-acceptance.json)

## 可重現性

正式 manifest 以 1 與 4 workers 重訓得到相同 model artifact SHA-256。格式 4 的歷史預測 CSV 指紋與已封存結果一致。固定驗證的兩種 worker 設定亦產生相同 CSV。 [檔案與預測指紋](element-prediction-acceptance.json)
