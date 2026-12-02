# RHBM-GEM 元素可辨識性研究

## A. Git 與環境

起始 revision 為 `8897fc9a49f1e29dd8a5f12f01a88435324d07c5`。在既有 `develop` 工作樹開始，起始工作樹乾淨。使用 macOS arm64、AppleClang、CMake/Ninja 及既有依賴。研究操作依序執行，OpenMP 上限四、內部數值執行緒池上限一。

## B. 基準及證據核對

從 `5645d75aabc84db7cd8701897d480485268ad4ff` 取出的 v1 manifest 與工作樹檔案逐位元相同，SHA-256 為 `a019d429718f56e9a3acfaa9e290dc97c696d864c6b59dbbc5da50b1cdeb0176`。八個 D-APF Model/Map 的 fingerprints、Joint run、選取鏈與 experimental parent 均一致。12,426 個 targets 含 C 7,094、N 1,987、O 3,297、S 48。CNO 為 12,378。四個 outer folds 及十二個 inner folds 的 S training support 分別為 23–41 與 15–33。

新 v2 manifest 保存實際使用的 geometry search 及 weighted distance 狀態、原欄位和 packed 座標、轉換、MAD 除數、常數欄位、權重與投票規則。v1 和 v2 對 13 組外部來源的逐原子預測、逐來源與逐元素結果及錯誤修正統計均逐位元相同，亦與既有保存版相同。CNO conditional 的權重包含 0.1 Own Signal，CNO weighted 使用 0.01 peeling。CNOS 兩個政策只保存 geometry search 狀態。

V-Historical 清單對帳確認 13 個 Evaluated 來源、73,702 個 targets，其中 11 個來源具備合格訊號。7A5V 仍為 Joint certification failure，6X1Q 仍只有 Model-only geometry。另有四筆 Out-of-scope。兩者的有效 targets 仍留在 end-to-end 分母。外部 inventory 與 audited ledger 均有獨立 SHA-256。

### 相同 k 的 D-APF 對照

四個 experimental parent 的等權平均 end-to-end BA，T0／S0、相同 majority voting。每個 representation 只搜尋一次前 51 鄰，再重用相同排序計算三個 k。

| Task | Representation | k=3 | k=15 | k=51 |
|---|---|---:|---:|---:|
| CNO | Y0 | 36.96% | 39.54% | 41.77% |
| CNO | Y1 | 41.61% | 43.16% | 42.86% |
| CNO | Y2 | 49.30% | 52.20% | 53.42% |
| CNO | Y5 | 50.40% | 53.57% | 54.36% |
| CNOS | Y0 | 29.30% | 30.48% | 31.31% |
| CNOS | Y1 | 32.11% | 33.99% | 32.16% |
| CNOS | Y2 | 43.72% | 42.92% | 40.88% |
| CNOS | Y5 | 50.81% | 52.39% | 47.12% |

Y2、Y5 在六個固定 k／task 對照均高於 Y1。CNO 的 Y5 在 k=51 有最低平均 smoothed log loss（0.8014），CNOS 則為 0.8213。固定半票 smoothing 僅用於 log loss 診斷，輸出也保存 raw vote probabilities。1／2／4 workers 的預測、training preprocessing、來源計數與欄位距離總和逐位元一致。四 workers 執行 wall 見保存在本機的計時紀錄。

本機完整證據在 [evidence-closure](local/classification-element-identifiability/evidence-closure)。重播方式見 [developer 指南](docs/developer/classification-apoferritin-transfer/README.md)。

## C. 元素可辨識性

下表為 CNOS end-to-end pooled 元素指標。D-APF 使用保存的 R0 nested group holdout，V-Historical 使用 v1 frozen policies。

| Representation | Population | C Recall | N Recall | O Recall | S Recall | N Precision | S Precision |
|---|---|---:|---:|---:|---:|---:|---:|
| Y2 | D-APF | 87.24% | 8.81% | 63.94% | 8.33% | 33.40% | 44.44% |
| Y5 | D-APF | 75.68% | 19.98% | 59.93% | 60.42% | 26.29% | 54.72% |
| F1 | V-Historical | 99.43% | 96.82% | 99.95% | 82.66% | 97.94% | 97.80% |
| Y2 | V-Historical | 60.78% | 8.57% | 47.88% | 31.89% | 20.22% | 11.92% |
| Y5 | V-Historical | 61.58% | 8.45% | 52.93% | 42.72% | 23.99% | 9.76% |

Y5 把 D-APF 的 1,987 個 N 錯分為 C 1,194 次、O 390 次、S 6 次。V-Historical 的 Y5 將 N 錯分為 C 6,516 次、O 2,633 次、S 297 次，另有 1,860 個 N 缺少合格 Joint evidence。Y2 的 N 與 S 錯分也以 C 為首。在 D-APF 的 Y5、k=15，1,748 個 N queries 找得到同類近鄰，但只有 476 個的最近同類距離嚴格小於最近異類距離。S 的情況為 33／48 找得到同類，32／48 為同類更近。這些結果顯示 N 在 pooled neighborhoods 中經常和異類重疊，S 則同時受到鄰域覆蓋不足影響。

保存的 D-APF Y5 regularized QDA 在改用 uniform prior 後，S recall 45.83% → 83.33%，precision 70.97% → 0.90%。LDA 的 S recall 2.08% → 10.42%，precision 33.33% → 2.54%。兩種 covariance policies 的 N recall 仍低。此對照說明 minority recall 和錯誤指派必須一起報告。

逐群混淆矩陣同時提供原始、列正規化與欄正規化計數。逐元素特徵分布依來源、width boundary、zero amplitude 及 qualification 分層，並附群內 class covariance 與 correlation。逐 query 的距離及投票診斷來自 D-APF；V-Historical 的分析重用已保存 evidence。 [元素可辨識性輸出](local/classification-element-identifiability/identifiability)

## D. 訓練母群與相依性

APF-G1 有 7,909 個 targets，占總數 63.65%。在 Y5、CNOS、k=15，APF-G1 可供搜尋時，三個 held-out groups 的 APF-G1 neighbor share 分別為 76.74%（G2）、70.81%（G3）及 70.30%（G4）。相對的 fold training share 約為 72% 至 73%。高比例與其可用母群比例相近，該統計本身無法判定分類退化的原因。

以 8RQB chain A 為對齊參考，只有在所有最佳序列對齊中均有唯一、殘基相同的對應時才指派 polymer site。D-APF 有 247 個具可對齊位置的 N sites，S 有三個 cysteine sites、五個 methionine sites，另有五個未指派同源位點的 ligand／other S observations。D-APF 的 O 有 1,105 個水氧，約占 33.52%。APF-G1 的五組重複重建和跨群相同的 polymer sites 都應納入相依性解讀。 [化學環境與位點輸出](local/classification-element-identifiability/identifiability)
