# RHBM-GEM Element Prediction 驗收

正式採用 `atom-cno-open-set-v6`（**ADOPTED**）。兩個蛋白質家族等權，固定共同 α = **0.05**。性能診斷為 **PARTIAL**，55 項適用的絕對門檻有 54 項通過、1 項未達標。三組校準來源的 JCE 資格、加權分位數、可重現性與軟體驗證構成採用依據。 [完整指標、混淆矩陣與指紋](element-prediction-acceptance.json)

## 模型與校準

28 組合格 Apoferritin 提供 41,798 筆 CNO references，C／N／O 分別為 24,770／6,928／10,100。正式 artifact 保存 reference identities、排序、標準化座標、MAD scaler 與 class priors。訓練 manifest 鎖定對應快照。Geometry 取 30 個候選，Integrated 15-NN 等權投票，Integrated 拒絕採完整同類別 1-NN。 [演算法與重現指南](element-prediction.md) · [訓練 manifest](../../resources/models/element_prediction_training.json)

| PDB／EMDB | 家族 | mmCIF label chains | 解析度 | 權重 | Joint Output | 合格 CNO |
|---|---|---|---:|---:|---:|---:|
| 8RI8／EMD-19183 | β-galactosidase | A, Y, E, F, G, H, I | 1.42 Å | 25% | 8,428 | 8,385 |
| 7UUR／EMD-26801 | Huc hydrogenase | A, B, U, V, J, K, L, I, F, E, H, G | 1.67 Å | 50% | 6,841 | 6,778 |
| 9HKI／EMD-52230 | β-galactosidase | A, Q, E, F, G | 1.90 Å | 25% | 9,188 | 9,146 |

三組均使用原始 EMDB VA Raw Map，通過 Width Calibration、Projected KKT、Endpoint Verification 和 Independent Replay。分別核對了選鏈、canonical atom identities、座標與 map 對齊、下載來源與檔案指紋。三組認證涵蓋全部 24,457 個非氫 Output targets，其中 24,309 個 CNO targets 全部取得合格特徵。8RI8、7UUR 和 9HKI 的重建對稱性分別為 D2、C2 和 D2。 [8RI8 重建方法與補充表](https://pmc.ncbi.nlm.nih.gov/articles/PMC11844564/pdf/#page=84) · [7UUR 沉積記錄](https://www.rcsb.org/structure/7UUR) · [9HKI 沉積記錄](https://www.rcsb.org/structure/9HKI)

mmCIF 記錄的重建粒子數分別為 8RI8 588,492、7UUR 422,614、9HKI 305,360。9HKI 的原始影像資料登錄為 EMPIAR-12475。 [EMPIAR-12475](https://www.ebi.ac.uk/empiar/EMPIAR-12475)

| 類別 | 8RI8 support | 7UUR support | 9HKI support | Cutoff |
|---|---:|---:|---:|---:|
| C | 5,166 | 4,155 | 5,184 | 0.2322544940906378 |
| N | 1,443 | 1,104 | 1,450 | 0.5715290848996684 |
| O | 1,776 | 1,519 | 2,512 | 0.3864454410298638 |

每個 reconstruction 使用自己的 run-local medians，再套用同一 frozen training scaler。獨立以有理數重算三個加權 ECDF 階梯，確認每個 cutoff 下方的累積質量小於 0.95，包含 cutoff 時達到 0.95。 [各來源 CNO 分數](../../resources/models/element_prediction_v6_calibration_scores.json)

## 固定驗證與補充診斷

固定三組採用已封存的 unsharpened snapshots 和原選鏈。8DQV 與 7UUR 屬同研究的 Huc 不同重建，原論文報告使用兩組資料，粒子層級的重疊情形未確認。6CVM 與 8RI8、9HKI 同為 β-galactosidase，分屬不同研究。9EVX 的 Photosystem II 與 8TO5 的 phycobilisome 分屬兩個未納入校準的家族。7N8O 另列為 Photosystem II 補充診斷。 [Huc 研究](https://www.nature.com/articles/s41586-023-05781-7) · [6CVM](https://www.rcsb.org/structure/6CVM) · [9EVX](https://www.rcsb.org/structure/9EVX) · [8TO5](https://www.rcsb.org/structure/8TO5)

Pooled 按三組固定驗證的原始分子和分母合併，8TO5 和 7N8O 獨立列示。

| 資料 | 角色 | Closed Accuracy | KEA | KFR | UFA |
|---|---|---:|---:|---:|---:|
| 8DQV | 同家族、同研究跨重建 | 99.88% | 95.50% | 3.51% | 2.56% (1／39) |
| 6CVM | 同家族、跨研究 | 98.20% | 91.84% | 5.30% | 2.56% (1／39) |
| 9EVX | 跨家族 | 99.73% | 95.07% | 3.39% | 0.00% (0／28) |
| **Pooled** | **合併固定驗證** | **99.15%** | **93.88%** | **4.21%** | **1.89% (2／106)** |
| 8TO5 | 補充跨家族 | 99.92% | 95.67% | 2.81% | 0.00% (0／15) |
| 7N8O | Photosystem II 補充診斷 | 98.97% | 76.10% | 19.34% | 3.57% (1／28) |

固定組按真實元素計算的 KFR 分別為 C 4.41%、N 2.63%、O 4.78%。8DQV 的結果反映此校準設定與同研究重建下的表現，研究設計無法分離家族關聯的因果效應。

## Main-chain 與 Side-chain 分層

CLI 依 `AtomObject::IsMainChainAtom()` 將實際輸出的 targets 分為 Main-chain 與其補集 Side-chain。此判定涵蓋專案定義的蛋白質和核酸主鏈位置。每組的 4×6 confusion matrix 相加後逐格等於整體矩陣。下表以各群自己的 CNO 支持量計算 KEA 與 KFR。 [逐群矩陣、支持量及指標](element-prediction-acceptance.json)

| 資料 | Main-chain targets | Main-chain KEA | Main-chain KFR | Side-chain targets | Side-chain KEA | Side-chain KFR |
|---|---:|---:|---:|---:|---:|---:|
| 8DQV | 3,639 | 96.15% | 3.46% | 3,156 | 94.74% | 3.56% |
| 6CVM | 5,131 | 95.24% | 4.46% | 4,109 | 87.54% | 6.36% |
| 9EVX | 3,356 | 95.89% | 3.16% | 3,246 | 94.22% | 3.64% |
| **Pooled** | **12,126** | **95.70%** | **3.80%** | **10,511** | **91.76%** | **4.68%** |
| 8TO5 | 2,500 | 97.72% | 1.84% | 2,322 | 93.45% | 3.86% |
| 7N8O | 3,348 | 78.38% | 20.34% | 3,211 | 73.70% | 18.28% |

在 6CVM，4,070 個 Side-chain CNO targets 中有 259 個被判為 Unknown，KFR 為 6.36%。Main-chain 有 229 個被判為 Unknown，KFR 為 4.46%。兩組計數合併為整體的 488／9,201（5.30%）。

## 性能參考門檻

以絕對門檻評估三組固定驗證、合併結果與 8TO5。Known False Rejection 計 CNO 被判 Unknown 的比例，Known Abstention 同時計入 Ambiguous 和 Unavailable。

| 指標 | 絕對門檻 |
|---|---:|
| Closed-set Accuracy | ≥90.00% |
| Closed-set Balanced Accuracy | ≥90.00% |
| Known Coverage | ≥90.00% |
| Known Effective Accuracy | ≥90.00% |
| C Recall | ≥90.00% |
| N Recall | ≥90.00% |
| O Recall | ≥90.00% |
| S Unknown Recall | ≥85.00% |
| Other Unknown Recall | ≥85.00% |
| Unknown False Acceptance | ≤15.00% |
| Known False Rejection | ≤5.00% |

6CVM 的 KFR 為 5.30%（488／9,201），高出絕對門檻 0.30 個百分點。所有固定組及 8TO5 的未知元素誤接受率均低於 15%。 [逐項 PASS、FAIL、N/A、實際值與差距](element-prediction-acceptance.json)

## 可重現性

三組 Raw Map 以 `potential_analysis` 重跑均通過認證，Joint endpoint 與正式 manifest 所鎖定快照一致，逐原子的 CNO 校準分數完全重現。正式 manifest 以 1 和 4 workers 重訓得到位元組相同的模型與校準分數。五組驗證與診斷的預測 CSV 與既有 v6 指紋一致，切換 `--evaluate-labels` 也得到相同 CSV。Release build、完整 CTest 和 Installed Consumer 驗證通過。 [模型、快照和 CSV 指紋](element-prediction-acceptance.json)
