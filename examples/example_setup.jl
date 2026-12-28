ENV["GKSwstype"] = "100"
using MGF, CSV, Plots
const ROOT = dirname(@__DIR__)
const OUT = mkpath(joinpath(ROOT, "results"))
const LABELS = map(m -> m.name, MGF.CANDIDATES)
function datasets()
    lines = readlines(joinpath(ROOT, "data", "example_counts.csv"))
    rows = [parse.(Int, split(line, ',')) for line in lines[2:end]]
    return [getindex.(rows, i) for i in 1:3]
end

const COLORS = ["#497cb5", "#ce864a", "#508c70"]
const NAMES = ["Dataset I", "Dataset II", "Dataset III"]
