# RHBM-GEM Element Prediction 驗收

正式採用 `atom-cno-open-set-v6`（**ADOPTED**）。兩個蛋白質家族等權，固定共同 α = **0.05**。性能診斷為 **PARTIAL**，95 項適用門檻有 70 項通過、25 項未達標。三組校準來源的 JCE 資格、加權分位數、可重現性與軟體驗證構成採用依據。 [完整指標、混淆矩陣與指紋](element-prediction-acceptance.json)

## 模型與校準

28 組合格 Apoferritin 提供 41,798 筆 CNO references，C／N／O 分別為 24,770／6,928／10,100。訓練 provenance、reference identities 與序列、標準化座標、MAD scaler、class priors 和推論設定均與 v5 完全一致。Geometry 取 30 個候選，Integrated 15-NN 等權投票，Integrated 拒絕採完整同類別 1-NN。 [演算法與重現指南](element-prediction.md) · [訓練 manifest](../../resources/models/element_prediction_training.json)

| PDB／EMDB | 家族 | mmCIF label chains | 解析度 | 權重 | Joint Output | 合格 CNO |
|---|---|---|---:|---:|---:|---:|
| 8RI8／EMD-19183 | β-galactosidase | A, Y, E, F, G, H, I | 1.42 Å | 25% | 8,428 | 8,385 |
| 7UUR／EMD-26801 | Huc hydrogenase | A, B, U, V, J, K, L, I, F, E, H, G | 1.67 Å | 50% | 6,841 | 6,778 |
| 9HKI／EMD-52230 | β-galactosidase | A, Q, E, F, G | 1.90 Å | 25% | 9,188 | 9,146 |

三組均使用原始 EMDB VA Raw Map，通過 Width Calibration、Projected KKT、Endpoint Verification 和 Independent Replay。分別核對了選鏈、canonical atom identities、座標與 map 對齊、下載來源與檔案指紋。三組認證涵蓋全部 24,457 個非氫 Output targets，其中 24,309 個 CNO targets 全部取得合格特徵。8RI8、7UUR 和 9HKI 的重建對稱性分別為 D2、C2 和 D2。 [8RI8 重建方法與補充表](https://pmc.ncbi.nlm.nih.gov/articles/PMC11844564/pdf/#page=84) · [7UUR 沉積記錄](https://www.rcsb.org/structure/7UUR) · [9HKI 沉積記錄](https://www.rcsb.org/structure/9HKI)

mmCIF 記錄的重建粒子數分別為 8RI8 588,492、7UUR 422,614、9HKI 305,360。9HKI 的原始影像資料登錄為 EMPIAR-12475。 [EMPIAR-12475](https://www.ebi.ac.uk/empiar/EMPIAR-12475)

| 類別 | 8RI8 support | 7UUR support | 9HKI support | v5 cutoff | v6 cutoff |
|---|---:|---:|---:|---:|---:|
| C | 5,166 | 4,155 | 5,184 | 1.0423551502606312 | 0.2322544940906378 |
| N | 1,443 | 1,104 | 1,450 | 1.2811968315141224 | 0.5715290848996684 |
| O | 1,776 | 1,519 | 2,512 | 1.5731369749127964 | 0.3864454410298638 |

每個 reconstruction 使用自己的 run-local medians，再套用同一 frozen training scaler。獨立以有理數重算三個加權 ECDF 階梯，確認每個 cutoff 下方的累積質量小於 0.95，包含 cutoff 時達到 0.95。 [各來源 CNO 分數](../../resources/models/element_prediction_v6_calibration_scores.json)

## 固定驗證與補充診斷

固定三組重播 v5 基準的 unsharpened snapshots 和原選鏈。`validation_set_list.txt` 另列 Raw Maps 與擴大選鏈。8DQV 與 7UUR 屬同研究的 Huc 不同重建，原論文報告使用兩組資料，粒子層級的重疊情形未確認。6CVM 與 8RI8、9HKI 同為 β-galactosidase，分屬不同研究。9EVX 的 Photosystem II 與 8TO5 的 phycobilisome 分屬兩個未納入校準的家族。7N8O 是 v5 歷史校準資料，列為補充診斷。 [Huc 研究](https://www.nature.com/articles/s41586-023-05781-7) · [6CVM](https://www.rcsb.org/structure/6CVM) · [9EVX](https://www.rcsb.org/structure/9EVX) · [8TO5](https://www.rcsb.org/structure/8TO5)

表內箭頭為 v5 → v6。Pooled 按三組固定驗證的原始分子和分母合併，8TO5 和 7N8O 獨立列示。

| 資料 | 角色 | Closed Accuracy | KEA | KFR | UFA |
|---|---|---:|---:|---:|---:|
| 8DQV | 同家族、同研究跨重建 | 99.88% | 99.50% → 95.50% | 0.30% → 3.51% | 12.82% → 2.56% (5 → 1／39) |
| 6CVM | 同家族、跨研究 | 98.20% | 97.04% → 91.84% | 0.78% → 5.30% | 17.95% → 2.56% (7 → 1／39) |
| 9EVX | 跨家族 | 99.73% | 99.30% → 95.07% | 0.23% → 3.39% | 3.57% → 0.00% (1 → 0／28) |
| **Pooled** | **合併固定驗證** | **99.15%** | **98.44% → 93.88%** | **0.47% → 4.21%** | **12.26% → 1.89% (13 → 2／106)** |
| 8TO5 | 補充跨家族 | 99.92% | 99.23% → 95.67% | 0.40% → 2.81% | 26.67% → 0.00% (4 → 0／15) |
| 7N8O | 歷史校準診斷 | 98.97% | 93.52% → 76.10% | 4.32% → 19.34% | 17.86% → 3.57% (5 → 1／28) |

五組共 34,018 筆預測的 candidate element、票數、prior-adjusted scores 及 Integrated nonconformity 逐筆相同。三個新 cutoff 均降低，固定組按真實元素計算的 KFR 分別為 C 4.41%、N 2.63%、O 4.78%。9EVX 的 KEA 降低 4.23 個百分點，8TO5 的 15 個未知元素在 v6 都被判為 Unknown。8DQV 的結果反映此校準設定與同研究重建下的表現，研究設計無法分離家族關聯的因果效應。

## 性能參考門檻

沿用歷史絕對門檻及相對 B0 的容許退化。JSON 保留 B0c 的配對診斷與 v5 歷史選擇證據。Known False Rejection 計 CNO 被判 Unknown 的比例，Known Abstention 同時計入 Ambiguous 和 Unavailable。 [歷史 v4 驗收紀錄](https://github.com/yslianTim/rhbm_gem/blob/65b72fcb58fe9b90eee91193072632031fd12260/docs/developer/element-prediction-acceptance.md)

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

6CVM 的 KFR 為 5.30%（488／9,201），高出絕對門檻 0.30 個百分點。其餘 24 項未達標為相對 B0 的診斷。所有固定組及 8TO5 的未知元素誤接受率均低於 15%。α、家族權重及來源採用預先指定的設定。 [逐項 PASS、FAIL、N/A、實際值與差距](element-prediction-acceptance.json)

## 可重現性

三組 Raw Map 以 `potential_analysis` 重跑均通過認證，Joint endpoint 與正式 manifest 所鎖定快照一致，逐原子的 CNO 校準分數完全重現。正式 manifest 以 1 和 4 workers 重訓得到位元組相同的模型與校準分數。五組驗證與診斷的 v6 預測 CSV 在兩種 worker 設定下位元組相同。原 v5 manifest 重建結果及四組 v5 預測 CSV 與歷史指紋一致。Release build、完整 CTest 和 Installed Consumer 驗證通過。 [模型、快照和 CSV 指紋](element-prediction-acceptance.json)
