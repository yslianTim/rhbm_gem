# RHBM-GEM 元素可辨識性研究

## A. Git 與環境

起始 revision 為 `8897fc9a49f1e29dd8a5f12f01a88435324d07c5`，與 `origin/develop` 核對相同。在既有 `develop` 工作樹開始，起始工作樹乾淨。使用 macOS arm64、AppleClang、CMake/Ninja 及既有 Boost、Eigen、SQLite 和 GTest。Release 建構分別採 UMAP／ROOT ON／ON 和 OFF／OFF。研究操作依序執行，OpenMP 上限四，內部數值執行緒池上限一。最終 revision、工作樹狀態與完整 commits 保存於本機 experiment metadata。 [Git 與實驗 metadata](local/classification-element-identifiability/classification_experiment_metadata.json)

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

逐群混淆矩陣同時提供原始、列正規化與欄正規化計數。逐元素特徵分布依來源、width boundary、zero amplitude 及 qualification 分層，並附群內 class covariance 與 correlation。歷史混淆矩陣重用已保存預測。凍結後另對 V-Historical 執行 T0／S0 的 exact neighbor 稽核。有合法 Y5 且 k=15 的 10,489 個歷史 N queries 中，8,432 個有同類候選，只有 1,943 個的最近同類距離嚴格小於最近異類。歷史 S 對應為 270、168 及 114 個。兩隊列也保存逐 query 群票數、近鄰來源數、對齊位點數與 vote margin。 [元素可辨識性輸出](local/classification-element-identifiability/identifiability)

## D. 訓練母群與相依性

APF-G1 有 7,909 個 targets，占總數 63.65%。在 Y5、CNOS、k=15，APF-G1 可供搜尋時，三個 held-out groups 的 APF-G1 neighbor share 分別為 76.74%（G2）、70.81%（G3）及 70.30%（G4）。相對的 fold training share 約為 72% 至 73%。高比例與其可用母群比例相近，該統計本身無法判定分類退化的原因。

| Experimental group | Training share | Neighbor share when available | Unique mapped sites | N support | S support |
|---|---:|---:|---:|---:|---:|
| APF-G1 | 63.65% | 72.63% | 1,326 | 1,245 | 25 |
| APF-G2 | 12.22% | 28.26% | 1,409 | 247 | 8 |
| APF-G3 | 11.93% | 28.86% | 1,409 | 247 | 8 |
| APF-G4 | 12.20% | 26.62% | 1,337 | 248 | 7 |

Neighbor share 的分母為該群可供搜尋的所有 folds 的鄰居票數，每列分母不同。

以 8RQB chain A 為對齊參考，只有在所有最佳序列對齊中均有唯一、殘基相同的對應時才指派 polymer site。D-APF 有 247 個具可對齊位置的 N sites，S 有三個 cysteine sites、五個 methionine sites，另有五個未指派同源位點的 ligand／other S observations。D-APF 的 O 有 1,105 個水氧，約占 33.52%。APF-G1 的五組重複重建和跨群相同的 polymer sites 都應納入相依性解讀。 [化學環境與位點輸出](local/classification-element-identifiability/identifiability)

## E. Balanced Signal Classification

四個 outer folds 各使用三個 inner folds 選 k 與 α。T0／S0 只在各 fold 的實際訓練列擬合。K2-A 對每個訓練群賦予相等總投票權重，近鄰搜尋維持 pooled 候選。K2-B 依最小可用 group 設定每群預算，按當群類別分布配置名額，各現有類別至少保留一列。K3-A 使用同一 weighted empirical measure 計算先驗。K3-B 使用 subsample 的先驗。輸出保留 raw votes、group-weighted local mass 和 adjusted decision scores。

下表為 CNOS nested outer 結果。BA 等權平均四個 groups，recall 與 precision 由 pooled counts 計算。K2-B 與 K3-B 展示事前第一個 seed 20261201。k 與 α 以 G1／G2／G3／G4 順序排列，同值時以單一數字表示。

| Representation | Policy | k | α | Group-average BA | Worst-group BA | N Recall | N Precision | S Recall | S Precision |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| Y2 | K0 | 25／9／25／5 | 0 | 41.88% | 33.57% | 8.81% | 33.40% | 8.33% | 44.44% |
| Y2 | K1 | 51 | 1／0.5／0.5／0.5 | 55.23% | 44.14% | 35.13% | 32.54% | 64.58% | 3.12% |
| Y2 | K2-A | 25／9／25／3 | 0 | 40.96% | 34.31% | 9.76% | 32.17% | 6.25% | 17.65% |
| Y2 | K2-B | 25／9／51／1 | 0 | 39.68% | 33.85% | 8.76% | 33.59% | 2.08% | 4.35% |
| Y2 | K3-A | 51 | 1 | 55.58% | 42.25% | 39.76% | 30.26% | 68.75% | 2.77% |
| Y2 | K3-B | 51／25／25／25 | 1 | 55.97% | 45.09% | 39.10% | 30.30% | 68.75% | 2.77% |
| Y5 | K0 | 1／9／15／15 | 0 | 51.31% | 38.63% | 19.98% | 26.29% | 60.42% | 54.72% |
| Y5 | K1 | 51 | 1／1／0.5／0.5 | 56.40% | 40.17% | 35.73% | 31.47% | 68.75% | 2.80% |
| Y5 | K2-A | 1／9／15／1 | 0 | 49.78% | 36.39% | 21.19% | 24.66% | 60.42% | 47.54% |
| Y5 | K2-B | 1／9／9／9 | 0 | 50.82% | 39.11% | 20.18% | 26.68% | 60.42% | 55.77% |
| Y5 | K3-A | 51 | 1／1／0.5／0.5 | 56.46% | 41.10% | 35.28% | 31.16% | 68.75% | 2.78% |
| Y5 | K3-B | 51／51／25／51 | 1／1／1／0.5 | 56.66% | 40.77% | 35.78% | 30.29% | 70.83% | 2.68% |

CNO Y5 的 K1 將 BA 由 53.80% 提至 58.74%，N recall 由 9.86% 提至 44.49%，N precision 由 47.23% 降至 30.55%。CNOS 的 S false positives 大幅增加。CNOS Y5 K2-B 三個 seeds 的 BA 為 50.44%–50.94%，均低於 K0。Y5 K3-B 為 55.84%–56.66%。K4 標示 Not Run。N 在 k=51 時多數已有同類候選，而 S 的少量同源位點與現有 prior correction 的低 precision 限制了密度方法的研究優先性。

三種 worker 數的逐 fold 指標、輸出預測、priors、抽樣身份及位點排除結果逐位元相同。針對 α=0、缺少 prior、零票、等 group 權重、權重極端值、canonical ties 及 deterministic subsampling 的兩個 focused tests 通過。 [平衡投票輸出](local/classification-element-identifiability/balanced-classification)

## F. Homologous-site Dependence

逐 query 從候選中排除同源位點後繼續取足 k 個鄰居，沿用相同 fitted preprocessing。表中為 CNOS、nested K0，coverage 為位點排除後成功預測占全部 targets 的比例。這項診斷仍允許訓練 scaler 看過被排除位點。

| Representation | Standard group holdout BA | Site-excluded BA | Difference | Coverage |
|---|---:|---:|---:|---:|
| F1 | 97.34% | 97.19% | −0.15 pp | 100% |
| Y2 | 41.88% | 41.65% | −0.23 pp | 100% |
| Y5 | 51.31% | 50.13% | −1.19 pp | 100% |

Y5 的部分內部分類效果與同源近鄰相依。此設計只測量同源近鄰的影響，strict unseen-site 效果仍未測量。 [位點排除結果](local/classification-element-identifiability/balanced-classification/homologous_site_exclusion_results.csv)

## G. Observed Signal Definitions

從 SQLite v28 的 production `original-grid-v3` peeling evidence 取用帶符號的 response \(u=y-\sum_{j\ne i}\widehat f_j\)。每列保留 Original row、grid index 及座標。驗證 accepted target point、source run、grid identity、region 與 contributor reconstruction contract。重建 provenance 包含 donor policy、合格 donors 數及 replacement 數。各 source 的輸出另保存 grid、spacing、origin、normalization divisor 與 Model／Map fingerprints。

令 \(S\) 為 \([0,1]\) Å 的格點，\(L\) 為 \((1,2]\) Å 的格點。均勻格點的共同 voxel volume 在比值中抵消。

\[
T_{\mathrm{obs}}=\frac{\sum_L|u|}{\sum_S|u|+\sum_L|u|},
\qquad
T_{\mathrm{fit}}=\frac{\sum_L|A G+C K|}{\sum_S|A G+C K|+\sum_L|A G+C K|},
\qquad \Delta T=T_{\mathrm{obs}}-T_{\mathrm{fit}}.
\]

兩個 fractions 使用相同可取得的格點和區界。各區的存檔候選數是同一 Original grid 的離散分母。缺失 voxel 保持 unavailable。逐原子證據包含候選與 available counts、有效體積、區域 coverage、缺少 contributors 數、grid boundary 標記與兩個模型的 magnitude。空白支撐域或零分母標示 unavailable，合法零尾訊號及零中心訊號分別保留 0 與 1。使用寬精度計算 magnitude sums 與差值，記錄無法表示的非零比值。

## H. Controlled Physical Experiments

固定 k=15、T0／S0 和 K0，等權平均四個 synthetic parents。表內 coverage 相對於全部 384 個 targets，其餘分數在共同明確支撐域計算。

| Condition | Y5 BA | YC BA | Y6 BA | Y7 BA | Coverage |
|---|---:|---:|---:|---:|---:|
| M0 identical signal | 25.00% | 25.00% | 25.00% | 25.00% | 100% |
| M1 | 95.83% | 95.57% | 95.57% | 94.79% | 100% |
| M2 | 29.43% | 29.17% | 29.17% | 32.29% | 100% |
| U-neutral | 100% | 100% | 100% | 100% | 100% |
| U-core-tail | 100% | 100% | 100% | 100% | 100% |
| 0.25 Å grid, clean | 94.62% | 94.62% | 94.62% | 95.40% | 93.75% |
| 1.00 Å grid, clean | 97.40% | 94.27% | 94.27% | 96.88% | 100% |
| 1% noise | 100% | 99.22% | 99.22% | 97.40% | 100% |
| 5% noise | 100% | 99.22% | 99.22% | 95.83% | 100% |
| 10% noise | 100% | 99.22% | 99.22% | 92.97% | 100% |
| Close mixing | 96.61% | 96.61% | 96.61% | 96.61% | 100% |
| Wide mixing | 99.74% | 97.92% | 97.92% | 97.40% | 100% |

Analytic exact-response 與共同比例測試得到 \(\Delta T=0\)。M0 提供陰性對照。U-neutral 與 U-core-tail 有非零平均 \(\Delta T\)，Y5 已達 100% BA，限制了額外辨識效果的測量。M2 的 Y7 有 2.87 pp 增益，絕對分數仍低。M1 從 0 至 10% noise 時，平均 \(\Delta T\) 從接近 0 增至 0.001347，標準差增至 0.002509，顯示 noise 可改變絕對值聚合量。額外 radial profile 標示 Not Run。 [受控物理比較](local/classification-element-identifiability/observed-signal/simulations)

Matched-model oracle 使用保存的生成參數和真實中心，在 estimated peeling 相同可用格點上減去非目標原子的真實貢獻。6,888 個配對中，clean M1 平均絕對 fraction 差為 \(4.49\times10^{-10}\)，10% noise 下為 \(4.12\times10^{-4}\)。逐原子的 oracle 與 estimated fractions、差值及真值檔案 SHA-256 皆保存。座標回放比較四個既有 \(\sigma\) 設定（0、0.025、0.05、0.10 Å），各自重新使用該回放的 Joint estimates 與格點。新增 numerical tests 涵蓋解析對照、比例不變性、區界、missing support、合法端點、零分母及極端 magnitude。 [Oracle 對照](local/classification-element-identifiability/observed-signal/simulations/observed_oracle_peeling.csv)

## I. Apoferritin Internal Observed Signal Evaluation

與 H 節相同的固定 k／preprocessing。D-APF 的 12,426 個 targets 均有合法 matched tail fractions，故 natural 和 common-qualified 人口相同。下表為 CNOS，元素指標為 pooled counts。

| Representation | Group-average BA | Worst-group BA | N Recall | N Precision | S Recall | S Precision | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| Y5 | 52.39% | 38.63% | 12.28% | 39.35% | 60.42% | 74.36% | 100% |
| YC | 50.85% | 38.19% | 7.80% | 33.41% | 52.08% | 83.33% | 100% |
| Y6 | 52.09% | 39.49% | 11.42% | 42.75% | 56.25% | 79.41% | 100% |
| Y7 | 52.23% | 38.49% | 11.58% | 39.05% | 60.42% | 80.56% | 100% |

CNO 的 Y6 為 53.76%，Y5 為 53.57%，Y6 在兩群方向為正。CNOS 的 Y6、Y7 均高於 YC 的平均 BA，但低於 Y5。比較 Y6 對 YC 與 Y5 的配對結果後，現有四群尚未提供一致的額外訊息增益。 [D-APF 觀測特徵評估](local/classification-element-identifiability/observed-signal/apoferritin)

D-APF 的逐原子 fractions、support、分群 metrics 及配對差異在 1／2／4 workers 逐位元相同。

## J. Integrated Signal Classification

在每個 inner fold 搜尋既有 weighted grid 與 conditional candidate grid。各距離設定共用同一鄰居排序。CNO 比較 α=0 與 1，CNOS 比較 α=0 與 0.5。這兩個 nonzero α 來自 D-APF 的 balanced 研究。配對 geometry 使用同樣的 k、α 和 targets。結果保存自然與共同支撐域、candidate 及 reranked true-class availability、互斥的預測狀態、三個 block 的實際加權距離平方和。

| Task | Method | Representation | Voting α | Group-average BA | Worst-group BA | Same-k geometry gain | Signal weight | Net corrections |
|---|---|---|---|---:|---:|---:|---|---:|
| CNO | Geometry uniform | F1 | 0 | 98.02% | 96.91% | 0.00 pp | 0 | 0 |
| CNO | Geometry prior-adjusted | F1 | 1 | 98.77% | 96.91% | 0.00 pp | 0 | 0 |
| CNO | Weighted | F5 | 0 或 1 | 98.49% | 96.91% | −0.20 pp | 0 | −20 |
| CNO | Conditional | F5 | 0 或 1 | 98.64% | 96.91% | −0.01 pp | 0 或 0.1 | −4 |
| CNO | Conditional, signal required | Y6 | 0 或 1 | 98.53% | 96.94% | −0.18 pp | 0.1 | −22 |
| CNOS | Geometry uniform | F1 | 0 | 97.34% | 92.68% | 0.00 pp | 0 | 0 |
| CNOS | Geometry prior-adjusted | F1 | 0.5 | 97.83% | 92.68% | 0.00 pp | 0 | 0 |
| CNOS | Weighted | Y6 | 0 或 0.5 | 97.83% | 92.68% | 0.00 pp | 0 | 0 |
| CNOS | Conditional, signal required | Y5 | 0.5 | 97.82% | 92.85% | +0.02 pp | 0.1 | −7 |
| CNOS | Conditional, signal required | Y6 | 0.5 | 97.79% | 92.71% | +0.02 pp | 0.1 | +6 |

336 筆群級結果均通過互斥狀態加總與距離配對數核對。權重為零的 block 只有零距離貢獻，兩個非幾何 block 皆為零時預測等於同 k／α geometry。完整四群選參只有 CNO conditional 採非零訊號，選中 Y2，k=3、kg=15、peeling 與 signal 權重皆為 0.5，α=1。完整四群選參分數用於凍結。上表使用 nested outer 評估。 [整合分類群級結果](local/classification-element-identifiability/integrated-classification/integrated_signal_group_results.csv)

## K. Geometry-degraded Signal Contribution

配對以群、固定 Map fingerprint、serial 與 element 為基礎。使用同一固定評估政策比較 Y5、YC、Y6、Y7。Geometry 與 signal votes 均使用 k=15、α=0.5，conditional reranking 使用 kg=51、Own Signal 權重 0.1 與零 Peeling 權重。D1 用 clean 訓練，D2 用各自 perturbed run 的 estimates、格點及 run-local medians 重新擬合。兩者都隔離 held-out parent。

| Population / design | Sigma Å | Geometry BA | Y5 BA | Y6 BA | Y6 actual gain | Y6 compensation gain | Coverage |
|---|---:|---:|---:|---:|---:|---:|---:|
| D-APF clean | 0 | 97.71% | 97.52% | 97.47% | −0.25 pp | 0.00 pp | 100% |
| D-APF D1 | 0.025 | 84.75% | 87.81% | 87.79% | +3.04 pp | +3.28 pp | 100% |
| D-APF D2 | 0.025 | 91.32% | 92.38% | 92.30% | +0.99 pp | +1.23 pp | 100% |
| Synthetic M1 D1 | 0.025 | 25.00% | 21.61% | 21.61% | −3.39 pp | −63.02 pp | 100% |
| Synthetic M1 D2 | 0.025 | 25.00% | 82.55% | 85.68% | +60.68 pp | +1.04 pp | 100% |
| Synthetic M1 D1 | 0.05 | 25.00% | 19.27% | 19.27% | −5.73 pp | −65.36 pp | 100% |
| Synthetic M1 D2 | 0.05 | 25.00% | 83.85% | 88.80% | +63.80 pp | +4.17 pp | 100% |
| Synthetic M1 D1 | 0.10 | 25.00% | 17.71% | 17.71% | −7.29 pp | −66.93 pp | 100% |
| Synthetic M1 D2 | 0.10 | 25.00% | 88.80% | 86.72% | +61.72 pp | +2.08 pp | 100% |

表內為 CNOS、end-to-end、seed 20261201。D-APF 使用四群各一組已保存的配對，共 6,074 個 targets。Synthetic 0.025／0.05 Å 另有 20261202 和 20261203。分群輸出也保存 common-qualified 結果，以及 clean／shifted support 和三項 tail 量。D-APF 的 0.025 Å 實驗顯示正的訊號貢獻，Y5 與 Y6 增益接近。Synthetic D1 與 D2 的方向相反，顯示跨條件 preprocessing 和 fitted signal shift 需要納入解讀。更大的真實 apoferritin perturbation 尚未取得四群完整對照。 [D1／D2 結果](local/classification-element-identifiability/integrated-classification)

## L. Frozen Policy

Version 3 manifest 先以只含 D-APF 的固定訓練資料重擬合，再於外部預測前提交。其 SHA-256 為 `e778909bf19125dfa70dc40c97dcad0603b7036509d044d80683303224fa7e67`。V3 獨立 inventory 的 SHA-256 為 `383f9218da31e4ebb6383b0798f7ebbe11ebdd8a634c56d05be627ff37d3e134`。Manifest 保存每個來源的 Model／Map fingerprints、Joint identity、完整 preprocessing、可用 priors 與 group counts、各候選 k、α、kg 及 block weights。推論重新擬合並驗證必要狀態。外部 run 只使用各自的 label-free Joint medians。

| Policy | CNO representation / k / α | CNOS representation / k / α |
|---|---|---|
| V-F1-B | F1 / 5 / 0.5, group-weighted | F1 / 9 / 0.5, group-weighted |
| V-Y2-B | Y2 / 51 / 1 | Y2 / 51 / 0.5 |
| V-Y5-B | Y5 / 51 / 1 | Y5 / 51 / 0.5 |
| V-SBEST | Y5 / 51 / 1 | Y5 / 15 / 0 |
| V-WKNN | F5 / 3 / 1, zero signal and peeling | F5 / 5 / 0.5, zero signal and peeling |
| V-CKNN | Y2 / 3 / 1, kg=15, weights 0.5 and 0.5 | F5 / 5 / 0.5, kg=15, zero signal and peeling |

V-YC／V-Y6／V-Y7 和 matched Y5 同用 k=15、T0／S0、α=0。另凍結相同 k 及 preprocessing 的 prior controls，並保留既有 v1 endpoints。CNOS 的 V-SBEST 採 unadjusted Y5，以保留 D-APF 中的 S precision。凍結的外部政策使用全部合格訓練列。 [V3 政策 manifest](apoferritin_identifiability_frozen_policy_manifest.json) [V3 來源清單](docs/developer/classification-apoferritin-transfer/new_independent_protein_validation_manifest.json)

## M. Historical External Validation

對先前已分析的 13 個 Model／Map pairs、共八個 protein families 執行凍結政策。V1／V2 識別保留供歷史分層。下表對八個家族等權，N／S 指標使用 pooled counts。

| Task | Policy | Family-average BA | Worst-family BA | N Recall | N Precision | S Recall | S Precision | Coverage |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CNO | V-F1 | 98.88% | 98.30% | 96.83% | 97.95% | — | — | 100% |
| CNO | V-F1-B | 99.06% | 98.26% | 98.08% | 95.54% | — | — | 100% |
| CNO | V-Y1 | 36.87% | 0.00% | 12.41% | 22.38% | — | — | 85.44% |
| CNO | V-Y2 | 42.81% | 0.00% | 3.34% | 23.83% | — | — | 85.44% |
| CNO | V-Y2-B | 44.52% | 0.00% | 19.67% | 21.79% | — | — | 85.44% |
| CNO | V-Y5 | 42.76% | 0.00% | 4.59% | 24.98% | — | — | 85.44% |
| CNO | V-Y5-B | 44.55% | 0.00% | 25.15% | 22.14% | — | — | 85.44% |
| CNO | V-CKNN | 82.79% | 0.00% | 82.58% | 96.67% | — | — | 85.44% |
| CNOS | V-F1 | 96.40% | 91.06% | 96.82% | 97.94% | 82.66% | 97.80% | 100% |
| CNOS | V-F1-B | 97.28% | 92.91% | 98.15% | 95.69% | 87.31% | 83.19% | 100% |
| CNOS | V-Y2 | 37.35% | 0.00% | 8.57% | 20.22% | 31.89% | 11.92% | 85.43% |
| CNOS | V-Y2-B | 42.58% | 0.00% | 8.38% | 21.90% | 47.06% | 4.92% | 85.43% |
| CNOS | V-Y5 | 40.82% | 0.00% | 8.45% | 23.99% | 42.72% | 9.76% | 85.43% |
| CNOS | V-Y5-B | 42.92% | 0.00% | 10.44% | 22.79% | 49.54% | 5.49% | 85.43% |
| CNOS | V-Y5-Matched | 41.35% | 0.00% | 7.30% | 23.90% | 43.96% | 9.86% | 85.43% |
| CNOS | V-YC | 40.58% | 0.00% | 7.22% | 25.03% | 40.25% | 14.02% | 85.43% |
| CNOS | V-Y6 | 39.70% | 0.00% | 5.37% | 24.23% | 38.39% | 17.89% | 85.43% |
| CNOS | V-Y7 | 40.62% | 0.00% | 7.75% | 26.81% | 39.32% | 11.26% | 85.43% |
| CNOS | V-CKNN | 97.24% | 93.03% | 97.79% | 96.79% | 87.00% | 78.27% | 100% |

CNO V-Y5-B 相對 V-Y5 的 N recall 增加 20.56 pp，precision 下降 2.84 pp。CNOS Y2-B 的整體 BA 改善伴隨較低 S precision，N recall 幾乎相同。使用相同 k 的尾分量對照時，Y6／Y7 未超過 Y5 的 CNOS 家族平均 BA。先驗校正改善了部分 geometry-only 結果。CNOS V-CKNN 的 S precision 下滑與零 Own Signal 的 adjusted voting 有關。 [歷史外部指標與配對](local/classification-element-identifiability/external-validation/historical/results)

凍結後執行的相同 k／T0／S0 歷史對照，CNOS 的 Y5 family-average BA 在 k=3／15／51 分別為 38.93%、41.35%、41.40%，Y1 為 32.86%、32.09%、30.19%。Y5 的 pooled N recall 隨 k 從 10.43% 降至 4.40%，顯示較高整體 BA 可伴隨較差 N recall。逐來源 raw log loss 和逐元素 precision 亦保留。 [固定 k 歷史對照](local/classification-element-identifiability/external-validation/historical/same-k)

## N. V3 Independent Confirmation

在凍結 commit `7fad22ba` 後，對三個新家族使用 committed manifest 進行推論。三組均為各自 deposition 的 primary full volume，使用 label-asym A。沉積樣本、Model／Map fingerprints、experimental parent 和家族與訓練及歷史 inventory 無重疊。來源經 deposition 的 FSC 0.143 global resolution 核對。 [5K12／EMD-8194](https://www.ebi.ac.uk/emdb/EMD-8194) [8F7K／EMD-28906](https://www.ebi.ac.uk/emdb/EMD-28906) [8ORM／EMD-17129](https://www.ebi.ac.uk/emdb/EMD-17129)

| Source | Protein family | Å | CNOS targets | Joint qualification | F1 BA | Y5 BA |
|---|---|---:|---:|---|---:|---:|
| 5K12 | Mitochondrial glutamate dehydrogenase | 1.80 | 2,295 | Unavailable, Model-only geometry | 96.71% | 0.00% |
| 8F7K | Archaeal 20S proteasome | 1.94 | 1,790 | Passed | 99.67% | 33.76% |
| 8ORM | CDK-activating kinase | 1.90 | 512 | Passed | 100.00% | 45.29% |

5K12 的 production run 在 reference Gaussian／Q-score 步驟回報 sampling outside the map boundary，未取得 persisted Joint result。其 2,295 個已驗證 Model-only targets 仍在 CNOS end-to-end 分母。三家族共 4,597 個 CNOS targets 與 4,579 個 CNO targets。Standalone signal coverage 分別為 50.08% 與 50.14%。共同支撐域只含有合格訊號的 8F7K 與 8ORM。

| Task | Policy | Family-average BA | Worst-family BA | N Recall | N Precision | S Recall | S Precision | Coverage |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| CNO | V-F1 | 99.31% | 98.38% | 97.75% | 97.38% | — | — | 100% |
| CNO | V-F1-B | 99.51% | 98.62% | 99.12% | 95.65% | — | — | 100% |
| CNO | V-Y2 | 29.82% | 0.00% | 0.63% | 20.83% | — | — | 50.14% |
| CNO | V-Y2-B | 30.76% | 0.00% | 10.51% | 22.46% | — | — | 50.14% |
| CNO | V-Y5 | 30.05% | 0.00% | 1.75% | 19.72% | — | — | 50.14% |
| CNO | V-Y5-B | 30.99% | 0.00% | 16.15% | 20.13% | — | — | 50.14% |
| CNO | V-CKNN | 66.38% | 0.00% | 48.44% | 98.98% | — | — | 50.14% |
| CNOS | V-F1 | 98.79% | 96.71% | 97.75% | 97.50% | 94.44% | 100.00% | 100% |
| CNOS | V-F1-B | 98.96% | 96.97% | 99.12% | 96.23% | 94.44% | 100.00% | 100% |
| CNOS | V-Y5 | 26.35% | 0.00% | 4.88% | 20.42% | 11.11% | 0.82% | 50.08% |
| CNOS | V-Y5-B | 26.65% | 0.00% | 5.38% | 22.51% | 11.11% | 0.58% | 50.08% |
| CNOS | V-Y5-Matched | 26.76% | 0.00% | 4.63% | 20.33% | 11.11% | 0.78% | 50.08% |
| CNOS | V-YC | 26.39% | 0.00% | 3.25% | 18.44% | 11.11% | 2.90% | 50.08% |
| CNOS | V-Y6 | 26.64% | 0.00% | 2.25% | 14.06% | 11.11% | 1.39% | 50.08% |
| CNOS | V-Y7 | 26.59% | 0.00% | 4.26% | 22.67% | 11.11% | 0.74% | 50.08% |
| CNOS | V-CKNN | 98.91% | 96.88% | 99.12% | 95.88% | 94.44% | 85.00% | 100% |

N／S 指標由 pooled element counts 計算。CNO 的 V-Y5-B 較 V-Y5 提升 +0.93 pp family-average BA，N recall +14.39 pp。同 k、同 preprocessing 的 V-Y5-B-Matched 也保留此方向。CNOS 只有 +0.30 pp BA，S precision 下降。在 2,302 個 CNOS common-qualified targets，matched Y5、YC、Y6、Y7 的家族平均 BA 為 40.14%、39.58%、39.95%、39.88%。Observed features 未超過 matched Y5。CNO V-CKNN 在兩個訊號家族的 common-qualified BA 為 99.57%，F1 為 99.78%。與同 k／α geometry 比較，兩家族共矯正 2 個錯誤、引入 5 個錯誤。CNOS V-CKNN 使用零 Own Signal。 [V3 群級、逐元素與配對輸出](local/classification-element-identifiability/external-validation/v3/results)

## O. Scientific Conclusions

1. N 最常錯分成 C，其次為 O。D-APF Y5 的 N→C 為 1,194 次，N→O 為 390 次。V-Historical 保持相同排序。
2. S 只有 48 個訓練 observations，具可靠對齊的 polymer sites 為八個。候選缺席與化學環境差異都限制辨識。先驗調整可提高 S recall，但大量誤報說明 class support 只能解釋部分失敗。
3. Prior correction 對 CNO 的 N recall 有效果，D-APF、V-Historical 與 V3 方向一致。V3 的相同 k／preprocessing 對照也保留此效果。
4. Recall 與 precision 取捨依 task 而變。D-APF CNO Y5 的 N precision 下滑。CNOS 的 S precision 在 D-APF 與兩個外部隊列普遍下滑。
5. APF-G1 約提供 70%–77% 的 Y5 近鄰票，與其出現在對應 fold 時的訓練 share 相近。
6. 分開做 group weighting 或 subsampling 未穩定改善 fitted standalone signal。只調整 geometry votes 的 V-F1-B 在 V3 有小幅改善，其先驗與群權重共同變動。
7. 同源位點排除使 CNOS Y5 下降約 1.19 pp。這是逐 query 近鄰相依性證據，strict unseen-site generalization 仍待量化。
8. Y2／Y5 在相同 k 下保有相對於 Y1 的 D-APF standalone 訊號價值。其外部轉移仍弱於 geometry。
9. Y6 在 D-APF 和 V3 對 matched Y5 無一致提升。目前保留為觀測對照。
10. \(\Delta T\) 在模型不匹配時可量測到差異，M2 有小幅 BA 增益。U-neutral 與 U-core-tail 的 Y5 已達上限。
11. Noise、grid 和 support 均能改變分量。10% noise 增加了 \(\Delta T\) 的偏差及離散度，有限一維 fraction 無法獨立歸因。
12. 整合訊號未在 clean geometry 及 V3 取得穩定的額外效益。CNOS 幾何增益大多來自 voting，凍結的兩個整合模型都將 Own Signal 權重設為零。
13. 在四群配對 D-APF、0.025 Å 壓力條件，Y5 和 Y6 都有正的 actual signal gain。Synthetic D1 與 D2 的方向分歧，結果受跨條件 shift 影響。
14. V3 提供三個獨立家族的 geometry 確認與其中兩個家族的合格訊號確認。第三個家族的 Joint 不可得已納入 end-to-end 指標。
15. Apoferritin-only 仍能支援受控 representation 與 decision-rule 研究。現有 N／S 位點與家族多樣性不足以支撐廣泛的跨蛋白質訊號分類。

## P. Performance and Regression

| Run | Wall time | Peak RSS |
|---|---:|---:|
| Pinned mixed-cohort replay | 1,001.73 s | Unavailable |
| Integrated D-APF selection | 287.19 s | 2.51 GiB |
| Build V3 qualification evidence | 84.20 s | 1.06 GiB |
| Freeze full D-APF fits | 14.74 s | 2.37 GiB |
| Frozen V3 prediction | 18.76 s | 2.11 GiB |
| Frozen historical prediction | 118.59 s | 3.70 GiB |
| Retrospective historical same-k prediction | 82.38 s | 4.23 GiB |
| Retrospective historical neighborhood audit | 74.95 s | 3.60 GiB |

沿用八個 D-APF 的 existing Joint runs、13 個 V-Historical 的既有 qualification／geometry evidence，並重用 20 個已保存 synthetic conditions 及其 coordinate replays。固定-k 研究重用最大 k 的 exact search。Balanced voting 共用 pooled distances，subsamples 各自重擬合。原始格點在載入時按目標提取一次。輸出保存 SQLite load／reconstruction、來源 extraction、fit/query、search、voting 與 grouped selection 時間。Balance 抽樣時間包含在各 fold wall，座標重新擬合使用原先保存的 replay 計時。

Pinned mixed-cohort 重播的 131 項數值產物逐位元一致。相同 worker 數的 UMAP embedding、兩階段分箱及 metadata 在 jobs=1、2、4 都符合各自基準。 [Production regression evidence](local/classification-element-identifiability/baseline-regression)

完整 Release CTest 在 UMAP／ROOT ON／ON 通過 24 項，OFF／OFF 通過 23 項，Python qualification certification 通過八項。Previous apoferritin v1 frozen replay 的逐原子 predictions、來源、元素及修正統計四份檔案與前次保存版逐位元相同。故意改變 v2 active-block MAD 除數會拒絕推論。將 8F7K 放入 D-APF manifest 會拒絕凍結。全部三個外部來源均 unavailable 的 fixture 保留三筆 source-level states，target counts 留空。

依序執行 1／2／4 workers 後，D-APF 固定 k 與 balanced 的預測、decision scores、選參、抽樣身份及 preprocessing 一致。Real 和 synthetic 的 matched observations、missing masks、oracle fractions、配對結果一致。V3 的 predictions、逐來源與逐元素 metrics、paired corrections、global medians 及 derived feature availability 亦逐位元相同。 [回歸及負向測試](local/classification-element-identifiability/baseline-regression) [V3 thread parity](local/classification-element-identifiability/external-validation/v3/thread-parity.log)

## Q. Roadmap 驗收

| Phase | Implementation | Numerical tests | Integration tests | Scientific validation | Commit |
|---|---|---|---|---|---|
| P5I.0 | Passed | Passed | Passed | Passed | `b46be0af` |
| P5I.1 | Passed | Passed | Passed | Passed | `8b042c43` |
| P5I.2 | Passed | Passed | Passed | Passed | `600353af` |
| P5H.4 | Passed | Passed | Passed | Passed | `5fac0709` |
| P5I.3 | Passed | Passed | Passed | Partial | `22a44019` |
| P5G.2-A | Passed | Passed | Passed | Passed | `7fad22ba` |
| P5G.2-B | Passed | Passed | Passed | Passed | 本報告提交 |

P5I.3 的不足在於四群 real stress 只有 0.025 Å。Synthetic 已覆蓋 0.025、0.05、0.10 Å。K4、額外 radial profile 與 strict unseen-site validation 標為 Not Run。另行生成的 matched-fit 型態差異 fixture 尚未執行，現有 M2 與 U controls 如 H 節。V3 有三個家族的固定政策證據與兩個家族的合格訊號證據。

## R. 下一階段建議

1. 保留 prior-adjusted voting 作 CNO 的 N recall 研究對照，並配對報告 precision。CNOS 應保留 unadjusted 控制。
2. 保留 group balancing 的研究工具。現有 fitted standalone 結果支持優先採較簡單的 pooled training。
3. 保留 Y6／Y7 作觀測與模型不匹配的對照。
4. 可在更多家族和 matched-support noise 控制可用後，小規模評估 radial profiles。
5. 使用 Y2／Y5 作主要 fitted Own Signal baselines，尤其保留 Y5 作 CNOS 與觀測特徵對照。
6. 現有 clean 與 V3 evidence 對 conditional signal likelihood 的支援不足，座標壓力條件的效益仍值得用配對設計檢驗。
7. P4 Logistic Regression 可待外部樣本及化學環境支援擴充後再評估，現階段優先補資料。
8. 下一輪可考慮有獨立 experimental parents 的高對稱性蛋白質作額外 training domains。
9. 優先增加 N／S 的獨立化學位點與環境，並保存 water／polymer／ligand 來源與支撐域。
10. P6 Calibration／OOD／Reject Option 需要更大的獨立家族母群與足夠 minority support。
11. 現有訊號政策留在 developer research，Production Integration 需要跨家族一致的 paired gain、足夠 precision 與 end-to-end coverage。
