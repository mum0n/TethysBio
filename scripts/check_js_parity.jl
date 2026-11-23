#!/usr/bin/env julia
"""
    check_js_parity.jl

Verify parameter parity between `TethysBio/configs/snowcrab.toml` and
`agentsnowcrab/src/config/parameters.js` to prevent dual-implementation drift.
"""

using TOML

const TETHYS_TOML = normpath(joinpath(@__DIR__, "..", "configs", "snowcrab.toml"))
const JS_PARAMS = normpath(joinpath(@__DIR__, "..", "..", "agentsnowcrab", "src", "config", "parameters.js"))

function flatten_toml(d::AbstractDict, out = Dict{String, Any}())
    for (k, v) in d
        if v isa AbstractDict
            flatten_toml(v, out)
        else
            out[string(k)] = v
        end
    end
    return out
end

function parse_js_scalars(path::String)
    txt = read(path, String)
    out = Dict{String, Any}()
    for m in eachmatch(r"^\s*([a-zA-Z0-9_]+):\s*(-?[0-9]+(?:\.[0-9]+)?(?:e[+-]?[0-9]+)?|true|false),?\s*$"m, txt)
        k = m.captures[1]
        v_str = m.captures[2]
        v = v_str == "true" ? true : v_str == "false" ? false : parse(Float64, v_str)
        out[k] = v
    end
    return out
end

function parse_js_arrays(path::String)
    txt = read(path, String)
    out = Dict{String, Vector{Float64}}()
    for m in eachmatch(r"([a-zA-Z0-9_]+):\s*\[([^\]]+)\]"s, txt)
        k = m.captures[1]
        body = m.captures[2]
        nums = Float64[]
        ok = true
        for tok in split(body, ',')
            s = strip(tok)
            isempty(s) && continue
            val = tryparse(Float64, s)
            if val === nothing
                ok = false
                break
            end
            push!(nums, val)
        end
        ok && !isempty(nums) && (out[k] = nums)
    end
    return out
end

function main()
    toml_flat = flatten_toml(TOML.parsefile(TETHYS_TOML))
    js_flat = parse_js_scalars(JS_PARAMS)
    js_arrays = parse_js_arrays(JS_PARAMS)

    shared_keys = sort(collect(intersect(keys(toml_flat), keys(js_flat))))
    diffs = String[]
    for k in shared_keys
        tv = toml_flat[k]
        jv = js_flat[k]
        if tv isa Bool || jv isa Bool
            tv == jv || push!(diffs, "  $k: TOML=$tv vs JS=$jv")
        elseif tv isa Number && jv isa Number
            isapprox(Float64(tv), Float64(jv); rtol = 1e-6, atol = 1e-9) ||
                push!(diffs, "  $k: TOML=$tv vs JS=$jv")
        end
    end

    shared_arrays = sort(collect(intersect(keys(toml_flat), keys(js_arrays))))
    for k in shared_arrays
        tv = toml_flat[k]
        jv = js_arrays[k]
        if tv isa AbstractVector
            n = min(length(tv), length(jv))
            if !all(i -> isapprox(Float64(tv[i]), jv[i]; rtol = 1e-6, atol = 1e-9), 1:n)
                push!(diffs, "  $k (array prefix $n): mismatch between TOML and JS")
            end
        end
    end

    println("Checked $(length(shared_keys)) shared scalars and $(length(shared_arrays)) shared arrays between snowcrab.toml and parameters.js.")
    if isempty(diffs)
        println("PARITY OK: all shared defaults and schedules match.")
        return 0
    else
        println("PARITY DRIFT DETECTED ($(length(diffs)) mismatch(es)):")
        foreach(println, diffs)
        return 1
    end
end

exit(main())
