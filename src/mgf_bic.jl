"""Fit candidate MGFs to observed counts. Score = n * weighted single-cell error + p * log(n)."""
function mgf_bic(counts::AbstractVector{<:Integer}; t=DEFAULT_NODES, models=(1,2,3), maxiters=2000)
    n = length(counts)
    n >= 2 && all(>=(0), counts) || throw(ArgumentError("need at least two nonnegative counts"))
    !isempty(models) && all(i -> i isa Integer && i in eachindex(CANDIDATES), models) &&
        allunique(models) || throw(ArgumentError("choose distinct candidate IDs 1, 2 or 3"))
    maxiters > 0 || throw(ArgumentError("maxiters must be positive"))
    nodes = mgf_nodes(t)
    target, factor = prepare_mgf_data(s -> mean(x -> exp(s*x), counts), nodes)
    m = max(mean(counts), 1e-3)
    v = var(counts)
    fits = map(models) do id
        model = CANDIDATES[id]
        initial = model.start(m, v)
        starts = [clamp.(scale .* initial, 1e-4, 1000) for scale in (1.0, 0.5, 2.0)]
        fit = fit_parameters(model, nodes, target, factor, starts; maxiters, bounded=true, weight=n)
        score = selection_score(fit.discrepancy, n, model.parameters)
        (; sel=id, model=model.name, fit..., MGF_BIC=score,
           status=fit.converged ? "ok" : "not_converged")
    end
    valid = filter(f -> f.converged, fits)
    return (; fits, best=isempty(valid) ? nothing : argmin(f -> f.MGF_BIC, valid))
end

