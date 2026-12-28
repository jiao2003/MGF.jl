poisson_mgf(t, params) = exp(only(params) * expm1(t))
poisson_start(m, v) = [m]
poisson_probabilities(x, params) = pdf.(Ref(Poisson(only(params))), x)
