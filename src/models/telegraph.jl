# Parameters: transcription rate, switching-off rate, switching-on rate (decay = 1).
function telegraph_mgf(t, params)
    rho, off, on = params
    off == 0 && return poisson_mgf(t, (rho,))
    return real(HypergeometricFunctions.pFq((on,), (on + off,), rho * expm1(t)))
end

telegraph_start(m, v) = [m, 1.0, 1.0]

function telegraph_probabilities(x, params)
    rho, off, on = params
    off == 0 && return poisson_probabilities(x, (rho,))
    # Integrate the conditional Poisson mass over the beta mixing distribution.
    rates = rho .* quantile.(Ref(Beta(on, off)), ((1:4096) .- 0.5) ./ 4096)
    return [sum(rate -> pdf(Poisson(rate), k), rates)/length(rates) for k in x]
end

function telegraph_sample(rng, on, off, n; rho=50.0)
    return [rand(rng, Poisson(rho * rand(rng, Beta(on, off)))) for _ in 1:n]
end
