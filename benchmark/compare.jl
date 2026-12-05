# The comparison of two runs of benchmark/run.jl as a Markdown table: every benchmark with its
# value in both runs and the ratio head/base. A step count of the Efficiency group also shows
# the seed error of the ratio, or that the trajectory is unchanged when every seed took the
# same steps in both runs; the time to target then changes exactly as the time per step.
# Report only: nothing here judges a change.
# Usage: julia --project=benchmark benchmark/compare.jl base.json head.json
using BenchmarkTools: prettytime
using JSON: JSON

read_entries(path) = Dict{String, Any}(entry["name"] => entry for entry in JSON.parsefile(path))

# The fields of an entry's `extra`, one key=value per line.
function extra_fields(entry)
    fields = Dict{String, String}()
    for line in split(entry["extra"], '\n'; keepempty = false)
        key, value = split(line, '='; limit = 2)
        fields[key] = value
    end
    return fields
end

function format_value(entry)
    unit, value = entry["unit"], entry["value"]
    unit == "ns" && return prettytime(value)
    unit == "s" && return prettytime(1.0e9 * value)
    return string(round(Int, value), " ", unit)
end

# The note of an Efficiency row: whether the trajectory of its system is unchanged, else the
# seed error of the step ratio, from the seed errors of the two sums.
function efficiency_note(name, base, head)
    occursin("/Time per step/", name) && return ""
    steps = replace(name, "/Time to target/" => "/Steps to target/")
    haskey(base, steps) && haskey(head, steps) || return ""
    b, h = extra_fields(base[steps]), extra_fields(head[steps])
    b["seeds"] == h["seeds"] && return "trajectory unchanged"
    occursin("/Steps to target/", name) || return ""
    relative(entry, fields) = parse(Float64, fields["error"]) / entry["value"]
    spread = hypot(relative(base[steps], b), relative(head[steps], h))
    return "seed error ±$(round(100spread; digits = 1)) %"
end

function cpu(entries)
    isempty(entries) && return "none"
    fields = extra_fields(first(values(entries)))
    return get(fields, "cpu", "unknown")
end

function comparison(base, head)
    io = IOBuffer()
    println(io, "CPU: base $(cpu(base)), head $(cpu(head))\n")
    println(io, "| benchmark | base | head | head / base | note |")
    println(io, "|:--|--:|--:|--:|:--|")
    for name in sort(collect(union(keys(base), keys(head))))
        b = haskey(base, name) ? format_value(base[name]) : ""
        h = haskey(head, name) ? format_value(head[name]) : ""
        r = haskey(base, name) && haskey(head, name) ? string(round(head[name]["value"] / base[name]["value"]; digits = 3)) : ""
        note = startswith(name, "Efficiency/") ? efficiency_note(name, base, head) : ""
        println(io, "| $name | $b | $h | $r | $note |")
    end
    return String(take!(io))
end

if abspath(PROGRAM_FILE) == @__FILE__
    print(comparison(read_entries(ARGS[1]), read_entries(ARGS[2])))
end
