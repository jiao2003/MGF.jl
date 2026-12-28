module CountsExample
include("example_setup.jl")
include("plot_counts.jl")
open(joinpath(OUT, "mgf_bic.csv"), "w") do io
    println(io,"dataset,model,mgf_bic,delta,selected,status,parameters")
    for (i, counts) in enumerate(datasets())
        result = mgf_bic(counts)
        isnothing(result.best) && error("No converged fit for dataset $i")
        for f in result.fits
            params = f.converged ? join(f.theta_hat," ") : ""
            println(io,join((i,LABELS[f.sel],f.MGF_BIC,f.MGF_BIC-result.best.MGF_BIC,
                f.sel==result.best.sel,f.status,params),','))
        end
    end
end
plot_counts()

end
