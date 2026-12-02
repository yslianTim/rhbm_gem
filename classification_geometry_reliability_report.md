# RHBM-GEM 座標擾動、訊號可靠度與物理資訊保留研究

## A. Git 與環境

研究自乾淨的 `develop` 工作目錄與 `7c18bf303de63fc8f36b479475682a51d90ea636` 開始。GitHub 的 `refs/heads/develop` 也回報相同 revision。起始紀錄保存兩個 worktree 的路徑、HEAD 及分支形態。所有修改均在現有的 `develop` 工作目錄進行。Release 建構分別使用 UMAP／ROOT ON／ON 與 OFF／OFF。研究程序依序執行，OpenMP 與 BLAS 的巢狀數值工作限制為單執行緒，個別 runner 使用其明確的 worker 數，上限為四。

## B. 基準證據

先前七個研究 commits 均存在於起始 HEAD 的歷史。V3 政策的實測 SHA-256 為 `e778909bf19125dfa70dc40c97dcad0603b7036509d044d80683303224fa7e67`，V3 inventory 的實測 SHA-256 為 `383f9218da31e4ebb6383b0798f7ebbe11ebdd8a634c56d05be627ff37d3e134`，均符合既定基準。

D-APF 八組來源重新從原始檔案計算 Model／Map SHA-256，並與固定訓練 ledger、Joint snapshot、選鏈及 V3 政策相互核對。四群合計 CNO 12,378、CNOS 12,426，其中 C 7,094、N 1,987、O 3,297、S 48。四群的 CNOS 母群依序為 7,909、1,519、1,482、1,516。0.025 Å、seed 20261201 的歷史四群代表資料具有 6,074 個配對目標。額外核對 6Z6U 已保存的 0.05／0.10 Å 結果，包含原始及擾動 Model SHA-256、固定 Map、Joint run identity、選鏈及逐原子 identity／metadata。既有 synthetic truth 包含 20 個 conditions，每個 384 個 targets。V-Known registry 保留 13 個歷史來源與三個 V3 來源的原始角色。 [Pinned baseline inventory](docs/developer/classification-geometry-reliability/research_baseline_manifest.json)

主要研究保留 F1、F2、Y0、Y1、Y2、Y5、YC、Y6、Y7，以及 K0、有限既有 prior-adjusted 政策和固定 Geometry／Conditional KNN。S0 用於真實資料，S1 作近常數特徵對照。Y2／Y5 依各 run 自己的合格 accepted optimized contributor 統計，包含共同估計的 Buffer 與合格 Width-bound points。既有估計、擷取、轉換與近鄰程式維持原有責任。新增工作以獨立的研究稽核和評估程式承接，沿用既有 runner。

歷史 0.025 Å 的配對 tail features 與固定政策分數已重跑，兩份 CSV 逐位元相同。V3 的 predictions、source metrics、element metrics 和 paired corrections 共四份 CSV 也逐位元相同。V3 重播為 16.66 秒、峰值 RSS 2.63 GB。 [Baseline replay evidence](local/classification-geometry-reliability/research-baseline)
