using Random, MGF

rng = Xoshiro(2026)
rates = [(500., 500.), (1., 10.), (0.5, 0.5)]
samples = [MGF.telegraph_sample(rng, on, off, 1000) for (on, off) in rates]
open(joinpath(@__DIR__, "example_counts.csv"), "w") do io
    println(io, "Dataset I,Dataset II,Dataset III")
    for row in zip(samples...)
        println(io, join(row, ','))
    end
end

