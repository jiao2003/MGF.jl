include("example_setup.jl")

function plot_selection_rates(summary)
    settings = first(summary)
    #summary = filter(r -> log10(r.switching) >= 0.5, summary)
    rates = sort(unique(r.switching for r in summary))
    x = log10.(rates)
    step_x = length(x) > 1 ? minimum(diff(x)) : 0.5
    tick_labels = string.(round.(x; digits=2))
    p = plot(xlabel="log₁₀(Nσ)", ylabel="Selection frequency (%)",
             xticks=(x, tick_labels),
             xlims=(first(x)-step_x/2, last(x)+step_x/2),
             ylims=(0, 104), yticks=0:25:100, xgrid=false,
             legend=false,
             title="MGF-BIC model selection (fₒₙ = $(settings.fon), n = $(settings.cells))",
             size=(1080, 430), margin=5Plots.mm, left_margin=8Plots.mm, bottom_margin=6Plots.mm)

    bottom = zeros(length(rates))
    for (model, color, ink) in zip(LABELS, COLORS, (:white, :black, :white))
        rows = sort(filter(row -> row.model == model, summary); by=row -> row.switching)
        pct = [100*row.fraction for row in rows]
        top = bottom .+ pct
        bar!(p, x, top; fillrange=copy(bottom), label=false, color=color,
             bar_width=0.54*step_x, linealpha=0)
        for i in eachindex(x)
            pct[i] > 0 || continue
            value = round(pct[i]; digits=1)
            label = isinteger(value) ? string(Int(value)) : string(value)
            label_y = bottom[i] + pct[i]/2
            # if pct[i] < 4
            #     annotate!(p, x[i] + 0.30*step_x, label_y, text(label * "%", 8, :black, :left))
            # else
            #     annotate!(p, x[i], label_y, text(label * "%", 8, ink))
            # end
            annotate!(p, x[i], label_y, text(label * "%", 5, ink))
        end
        bottom = top
    end
    all(v -> isapprox(v,100), bottom) || error("Selection percentages must sum to 100 at each rate")
    key = plot(xlims=(0, 1), ylims=(0, 1), axis=false, grid=false, legend=false,
               ticks=false, margin=0Plots.mm)
    key_width = 0.25
    text_gap = 0.045
    for (i, model) in enumerate(LABELS)
        y = 0.5 + (2-i)*0.052
        block = Shape([0, key_width, key_width, 0], y .+ [-0.014, -0.014, 0.014, 0.014])
        plot!(key, block; color=COLORS[i], linealpha=0)
        annotate!(key, key_width+text_gap, y, text(model, 9, :left))
    end
    figure = plot(p, key; layout=grid(1, 2; widths=[0.88, 0.12]), size=(1080, 430))
    savefig(figure, joinpath(OUT, "figure3.png"))
    savefig(figure, joinpath(OUT, "figure3.pdf"))
end