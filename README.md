
## 运行

在本目录执行：

```powershell
julia --project=. -e "using Pkg; Pkg.instantiate()"
 
```

julia --project=. test.jl
test.jl 依次调用实验，也可以单独运行：

```powershell
julia --project=. examples/example_mgf_bic.jl
julia --project=. examples/example_mgf_bic_selection_rates.jl
```



## 实验与输出

- 图 1：data/example_counts.csv 含三组各 1000 个计数。使用 Julia Xoshiro(2026)，转录速率 50、降解速率 1，开关速率对为 (500,500)、(1,10)、(0.5,0.5)。若要重建数据运行 `julia --project=. data/generate.jl`。figure1.png 展示三组计数的经验频率和三个候选模型的拟合曲线。评分和参数保存到 results/mgf_bic.csv。CSV 中 mgf_bic 是原始分数，delta 是相对于组内最低分的差。
- 图 3：固定启动子开启占比 0.5、每组 1000 个细胞、转录速率 50 和降解速率 1。在 log₁₀(Nσ) 上相同间隔取点。每点从稳态 Telegraph 模型独立生成 100 组计数，对每组运行 mgf_bic。图 3 中每个总切换速率对应一根竖向 100% 堆叠柱，各柱按实际对数坐标等距排列，横轴标签显示对应的 log₁₀(Nσ) 值（最多两位小数）。蓝、橙、绿色段分别表示 Poisson、NB、Telegraph 的获选比例，段内数字为百分比。每点以 100 组数据为分母，三个模型的获选比例之和为 1。

