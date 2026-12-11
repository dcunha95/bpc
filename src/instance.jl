"""
    Instance(name, weights, capacity, conflicts)

An instance of the bin packing problem with conflicts. Items are numbered
`1:length(weights)`, every bin has capacity `capacity`, and `conflicts` holds
the pairs `[i, j]` of items that cannot be packed in the same bin.
"""
struct Instance
    name::String
    weights::Vector{Int}
    capacity::Int
    conflicts::Vector{Vector{Int}}
end

_count(k, noun) = string(k, " ", noun, k == 1 ? "" : "s")

function Base.show(io::IO, inst::Instance)
    print(io, "Instance(\"", inst.name, "\": ", _count(length(inst.weights), "item"), ", capacity ",
        inst.capacity, ", ", _count(length(inst.conflicts), "conflict"), ")")
end

"""
    read_instance(path) -> Instance

Read an instance in the text format of the BPPC benchmark sets:

    n W
    j w_j c_1 c_2 ...

The first line holds the number of items `n` and the bin capacity `W`. It is
followed by one line per item `j = 1, ..., n` with its weight `w_j` and the
items `c_1, c_2, ...` in conflict with it. Each conflict is usually listed once,
on the line of its smaller item. Conflicts with items above `n` are ignored, so
that a file can be cut to its first items.
"""
function read_instance(path::AbstractString)
    lines = filter!(!isempty, [strip(line) for line in eachline(path)])
    isempty(lines) && error("$(path): empty file")
    header = split(lines[1])
    length(header) == 2 || error("$(path): the first line must hold the number of items and the capacity")
    n, capacity = parse.(Int, header)
    length(lines) == n + 1 || error("$(path): expected $(n) item lines, found $(length(lines) - 1)")

    weights = zeros(Int, n)
    listed = falses(n)
    pairs = Set{Tuple{Int,Int}}()
    for line in @view lines[2:end]
        fields = parse.(Int, split(line))
        length(fields) >= 2 || error("$(path): \"$(line)\" does not hold an item and its weight")
        j = fields[1]
        1 <= j <= n || error("$(path): item $(j) is not in 1:$(n)")
        listed[j] && error("$(path): item $(j) is listed twice")
        listed[j] = true
        weights[j] = fields[2]
        for i in @view fields[3:end]
            i > n && continue
            1 <= i != j || error("$(path): invalid conflict between items $(j) and $(i)")
            push!(pairs, minmax(i, j))
        end
    end

    conflicts = [[i, j] for (i, j) in sort!(collect(pairs))]
    return Instance(splitext(basename(path))[1], weights, capacity, conflicts)
end

"""
    write_instance(path, inst::Instance)

Write `inst` in the format read by [`read_instance`](@ref), listing each
conflict on the line of its smaller item.
"""
function write_instance(path::AbstractString, inst::Instance)
    n = length(inst.weights)
    listed = [Int[] for _ in 1:n]
    for (i, j) in inst.conflicts
        push!(listed[min(i, j)], max(i, j))
    end
    open(path, "w") do file
        println(file, n, " ", inst.capacity)
        for j in 1:n
            print(file, j, " ", inst.weights[j])
            for i in sort!(unique!(listed[j]))
                print(file, " ", i)
            end
            println(file)
        end
    end
    return path
end

"""
    verify_solution(inst::Instance, bins) -> Vector{String}

Check a solution given as a list of bins, each a list of item indices. Returns
one message per violated requirement, so an empty list means the solution is
feasible: every item is packed exactly once, no bin exceeds the capacity and no
bin holds two conflicting items.
"""
function verify_solution(inst::Instance, bins)
    n = length(inst.weights)
    problems = String[]

    neighbors = [Int[] for _ in 1:n]
    for (i, j) in inst.conflicts
        if 1 <= i <= n && 1 <= j <= n
            push!(neighbors[i], j)
            push!(neighbors[j], i)
        end
    end

    times_packed = zeros(Int, n)
    in_bin = zeros(Int, n) # in_bin[j] == b while bin b is checked and holds j
    for (b, bin) in enumerate(bins)
        load = 0
        for j in bin
            if !(1 <= j <= n)
                push!(problems, "bin $(b) holds unknown item $(j)")
                continue
            end
            times_packed[j] += 1
            in_bin[j] = b
            load += inst.weights[j]
        end
        if load > inst.capacity
            push!(problems, "bin $(b) is overloaded: $(load) > $(inst.capacity)")
        end
        for i in unique(j for j in bin if 1 <= j <= n), k in unique(neighbors[i])
            if i < k && in_bin[k] == b
                push!(problems, "conflicting items $(i) and $(k) share bin $(b)")
            end
        end
    end

    for j in 1:n
        if times_packed[j] == 0
            push!(problems, "item $(j) is not packed")
        elseif times_packed[j] > 1
            push!(problems, "item $(j) is packed $(times_packed[j]) times")
        end
    end

    return problems
end
