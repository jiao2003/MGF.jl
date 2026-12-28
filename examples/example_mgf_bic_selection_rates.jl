module SelectionRateExample
using Random
include("plot_selection_rates.jl")

fon = 0.5
rho = 50.0
cells = 1000
repeats = 100
switching_rates = 10.0 .^ (0.25:0.125:3)
base_seed = 2026

runs = NamedTuple[]
summary = NamedTuple[]
for (i, switching) in enumerate(switching_rates)
    wins = zeros(Int, length(LABELS))
    for rep in 1:repeats
        seed = base_seed + 2*(i-1)*repeats + rep-1  # Preserve the seeds of the retained grid points.
        rng = Xoshiro(seed)
        counts = MGF.telegraph_sample(rng, fon*switching, (1-fon)*switching, cells; rho)
        result = mgf_bic(counts)
        if !all(f -> f.converged && isfinite(f.MGF_BIC), result.fits)
            result = mgf_bic(counts; maxiters=10000)
            all(f -> f.converged && isfinite(f.MGF_BIC), result.fits) ||
                error("Model comparison failed at switching=$switching, rep=$rep, seed=$seed")
        end
        wins[result.best.sel] += 1
        selected = result.best.model
        scores = [f.MGF_BIC for f in result.fits]
        push!(runs, (; switching, fon, rho, cells, rep, seed, selected,
                     poisson_bic=scores[1], nb_bic=scores[2], telegraph_bic=scores[3]))
    end
    for (k, model) in enumerate(LABELS)
        push!(summary, (; switching, fon, rho, cells, repeats, model, wins=wins[k],
                        fraction=wins[k]/repeats))
    end
end
CSV.write(joinpath(OUT, "mgf_bic_selection_runs.csv"), runs)
CSV.write(joinpath(OUT, "mgf_bic_selection_rates.csv"), summary)
plot_selection_rates(summary)
end
