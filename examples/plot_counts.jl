function plot_counts()
    rows = CSV.File(joinpath(OUT, "mgf_bic.csv"))
    counts = datasets()
    panels = Plots.Plot[]
    for r in rows
        r.selected || continue
        i = r.dataset


        x = 0:maximum(counts[i])
        freq = [count(==(v), counts[i])/length(counts[i]) for v in x]
        p = bar(x, freq; color=:lightgray, linealpha=0, label="Counts", legend=(i == 3 ? :topright : false),
                titlefontsize=11, title=NAMES[i], xlabel="mRNA counts", ylabel="Probability")
        for (k, model) in enumerate(LABELS)
            fit = only(f for f in rows if f.dataset == i && f.model == model)
            fit.status == "ok" || continue
            params = parse.(Float64, split(fit.parameters))
            mass = MGF.CANDIDATES[k].probabilities(x, params)
            plot!(p, x, mass; label=model, color=COLORS[k], lw=2, linestyle=(:solid,:dash,:dot)[k])
        end
        push!(panels, p)
    end
    p = plot(panels...; layout=(1,3), size=(1100,360), left_margin=5Plots.mm, top_margin=3Plots.mm, bottom_margin=7Plots.mm)
    savefig(p, joinpath(OUT, "figure1.png"))
    savefig(p, joinpath(OUT, "figure1.pdf"))
end

