const DEFAULT_NODES = Tuple(log.(0.90:0.03:0.99))
const COVARIANCE_RIDGE = 1e-8

function mgf_nodes(nodes)
    t = collect(Float64, nodes)
    !isempty(t) && all(x -> isfinite(x) && x < 0, t) && allunique(t) ||
        throw(ArgumentError("use distinct, finite negative MGF nodes"))
    return t
end

"""Return M(t) and the factor of the regularized single-cell covariance matrix."""
function prepare_mgf_data(mgf, t)
    target = mgf.(t)
    second_moment = [mgf(a+b) for a in t, b in t]
    covariance = Symmetric(second_moment - target*target' + COVARIANCE_RIDGE*I)
    return target, cholesky(covariance)
end

function weighted_error(target, predicted, factor)
    residual = target - predicted
    return dot(residual, factor \ residual)
end

selection_score(error, n, parameter_count) = n*error + parameter_count*log(n)

