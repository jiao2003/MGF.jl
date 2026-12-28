"""Fit a model to a vector of MGF values by minimizing weighted squared error."""
function fit_parameters(model, t, target, factor, starts; maxiters, bounded=false, weight=1)
    function objective(logparams)
        params = exp.(logparams)
        all(x -> isfinite(x) && x > 0, params) || return 1e100
        bounded && !all(x -> 1e-4 <= x <= 1000, params) && return 1e100
        predicted = model.mgf.(t, Ref(params))
        all(isfinite, predicted) || return 1e100
        return weight * weighted_error(target, predicted, factor)
    end

    best_error = Inf
    best_params = Float64[]
    for start in starts
        try
            fit = optimize(objective, log.(start), NelderMead(),
                           Optim.Options(iterations=maxiters, g_tol=1e-10))
            value = Optim.minimum(fit)
            if Optim.converged(fit) && value < 1e100 && value < best_error
                best_error = value
                best_params = exp.(Optim.minimizer(fit))
            end
        catch err
            err isa Union{DomainError, OverflowError, InexactError} || rethrow()
        end
    end
    return (; theta_hat=best_params, discrepancy=best_error/weight, converged=isfinite(best_error))
end

function poisson_projection(y, F, t, initial_mean)
    scale = -expm1(maximum(t))
    powers = (-expm1.(t)) ./ scale
    function loss(u)
        residual = y .- u .^ powers
        return dot(residual, F \ residual)
    end
    grid = sort!(unique!([collect(range(0.0, 1.0; length=129)); exp(-scale*initial_mean)]))
    values = loss.(grid)
    j = argmin(values)
    best_u, best_q = grid[j], values[j]
    for i in eachindex(grid)
        lo, hi = max(1,i-1), min(length(grid),i+1)
        if values[i] <= min(values[lo],values[hi])
            trial = optimize(loss, grid[lo], grid[hi], Brent())
            if Optim.minimum(trial) < best_q
                best_u, best_q = Optim.minimizer(trial), Optim.minimum(trial)
            end
        end
    end
    return (; model=CANDIDATES[1].name, theta_hat=[-log(best_u)/scale],
            discrepancy=best_q, converged=isfinite(best_q))
end
