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
