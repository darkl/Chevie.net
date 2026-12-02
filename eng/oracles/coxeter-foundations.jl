# Fixed, read-only reference job. Run by the owner of the shared warm Julia process.
# Includes no input files, subprocesses, network operations, or writes.
module ChevieNetCoxeterOracle
using Chevie

json(value::Bool) = value ? "true" : "false"
json(value::Integer) = string(value)
json(value::AbstractString) = "\"" * replace(replace(replace(value, "\\" => "\\\\"), "\"" => "\\\""), "\n" => "\\n") * "\""
json(values::AbstractVector) = "[" * join(json.(values), ",") * "]"
json(values::AbstractMatrix) = json([collect(row) for row in eachrow(values)])
json(value::NamedTuple) = "{" * join([json(string(key)) * ":" * json(getfield(value, key)) for key in keys(value)], ",") * "}"

function record(label, group; exhaustive=false)
    reference_roots = roots(group)
    positive = sort(filter(r -> all(x -> x >= 0, r) && any(x -> x > 0, r), reference_roots),
                    by=r -> (sum(r), Tuple(-x for x in r)))
    canonical_roots = vcat(positive, [-r for r in positive])
    reference_index = Dict(Tuple(r) => i for (i, r) in enumerate(reference_roots))
    reference_order = [reference_index[Tuple(r)] for r in canonical_roots]
    canonical_index = Dict(i => j - 1 for (j, i) in enumerate(reference_order))
    perm(p) = [canonical_index[i^p] for i in reference_order]
    element(p) = (word=word(group, p) .- 1, length=length(group, p),
                  order=string(order(p)), permutation=perm(p))
    r = ngens(group)
    sample_words = Vector{Int}[Int[]]
    append!(sample_words, [[i] for i in 1:r])
    if r > 0
        push!(sample_words, collect(1:r), collect(r:-1:1), repeat(collect(1:r), 3))
        for k in 1:8
            push!(sample_words, [mod(i*i + k*i + 3*k, r) + 1 for i in 0:k+2])
        end
    end
    samples = [(input=w .- 1, value=element(group(w...))) for w in sample_words]
    full = exhaustive ? collect(elements(group)) : typeof(one(group))[]
    sort!(full; by=p -> (length(group, p), Tuple(word(group, p))))
    all_elements = [element(p) for p in full]
    bruhat = [[bruhatless(group, a, b) for b in full] for a in full]
    result = (schema="chevie-net-coxeter-v1", label=label, rank=r,
              cartan=cartan(group), order=string(order(group)),
              positiveRoots=nref(group), degrees=sort(degrees(group)),
              roots=[[string(x) for x in root] for root in canonical_roots],
              generators=[perm(g) for g in gens(group)], longest=element(longest(group)),
              samples=samples, elements=all_elements, bruhat=bruhat)
    println("CHEVIENET_COXETER " * json(result))
    flush(stdout)
end

function emit()
    for (family, ranks) in [(:A, 0:5), (:B, 1:4), (:C, 1:4), (:D, 2:5),
                            (:E, 6:8), (:F, [4]), (:G, [2])]
        for rank in ranks
            exhaustive = (family == :A && rank <= 3) ||
                         (family in [:B, :C] && rank <= 3) ||
                         (family == :D && rank <= 4) || family == :G
            record(string(family, rank), coxgroup(family, rank); exhaustive)
        end
    end
    record("A2xG2", coxgroup(:A, 2) * coxgroup(:G, 2); exhaustive=true)
    record("B3-reordered", coxgroup(cartan(:B, 3)[[3, 1, 2], [3, 1, 2]]); exhaustive=true)
end
end
ChevieNetCoxeterOracle.emit()
