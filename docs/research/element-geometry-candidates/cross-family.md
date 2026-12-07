# 8TO5 凍結後的跨家族驗證

決策提交 `eb1d02fd7b27af23ec6d4fdbf3ab225d44a0649c` 已先選定 30。8TO5 只執行 51 和 30，完全獨立於候選選擇與 pooled。使用者授權使用共享 SQLite v28。它的 Joint UUID 為 `6a413752-6ed9-40f4-9944-caf5e2afcc7e`，原認證快照為 `a1269299-5a50-4500-a11d-add8c5a4262e`。兩個 SQLite 容器的 SHA-256 不同。模型與地圖指紋、A／B／M／N 鏈、4,822 顆原子的母群、所有其他清冊欄位，以及 k=51 正式預測 CSV SHA-256 均符合認證。 [兩個快照指紋與驗收證據](cross-family.json)

| 指標 | 51 | 30 |
|---|---:|---:|
| Closed-set Accuracy | 99.5423% | 99.5423% |
| Closed-set Balanced Accuracy | 99.2328% | 99.2328% |
| Known Effective Accuracy | 98.6478%（4,742／4,807） | 98.7102%（4,745／4,807） |
| Known Coverage | 98.8558% | 99.0015% |
| C Recall | 98.9993% | 99.0327% |
| N Recall | 96.6396% | 96.8714% |
| O Recall | 99.3658% | 99.3658% |
| S／Other Unknown Recall | 100%（15／15） | 100%（15／15） |
| Known False Rejection | 0.8945% | 0.8945% |
| Unknown False Acceptance | 0% | 0% |
| Unavailable | 0 | 0 |
| AUROC | 0.9998058 | 0.9998058 |
| OSCR | 0.9952569 | 0.9952847 |

30 通過 11 項絕對門檻、相對非劣化和逐原子不變性。六顆由錯轉對、三顆由對轉錯。幾何與 Integrated nonconformity、compatibility scores、相容集合及 Unknown／Unavailable membership 均一致。8TO5 曾在先前凍結模型後驗證，這次評估的範圍為一個 phycobilisome 重建與其中 15 顆 S。 [完整配對 CSV、特徵與有序近鄰](8to5-51-vs-30-paired.zip)
