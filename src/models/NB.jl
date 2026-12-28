# Parameters: shape and burst size. Mean = shape * burst size.
function negative_binomial_mgf(t, params)
    shape, burst = params
    u = burst * expm1(t)
    u >= 1 && return Inf
    return exp(-shape * log1p(-u))
end

function negative_binomial_start(m, v)
    burst = v > m ? max((v-m)/m, 1e-3) : 0.1
    return [max(m/burst, 1e-3), burst]
end

function negative_binomial_probabilities(x, params)
    shape, burst = params
    return pdf.(Ref(NegativeBinomial(shape, inv(1 + burst))), x)
end
