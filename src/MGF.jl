module MGF

using LinearAlgebra, Statistics, Optim, HypergeometricFunctions, Distributions

export mgf_bic, ae_mgf_bic

include("models/poisson.jl")
include("models/NB.jl")
include("models/telegraph.jl")
include("models/candidates.jl")
include("mgf_data_processing.jl")
include("parameter_fitting.jl")
include("mgf_bic.jl")

end
