# ==============================================================================
# Optimization Utilities (Optim.jl)
# ==============================================================================

"""
    OBJECTIVE_PENALTY

Value [`safe_objective`](@ref) returns for a trial that threw or produced a
non-finite result. Chosen far above any real objective so a diverged trial always
loses the comparison. It doubles as the sentinel for "the search never found
anything but failures": a real optimum is never this large, so `fmin` at or above
it means every trial was penalised.
"""
const OBJECTIVE_PENALTY = 1e300

"""
    safe_objective(f; label = "objective", failures = nothing)

Wrap an objective so that `NaN` and `Inf` results are reported as a large finite
penalty. Optimizers need a totally ordered objective to compare candidates, and
a diverging population-trajectory simulation must lose the comparison rather
than poison the search with a non-orderable value.

An exception thrown by `f` is also mapped to the penalty, but it is recorded and
warned about once. The bare `catch` this replaces made a genuine bug in an
objective indistinguishable from an ordinary diverging trial: the search would
proceed, fail to converge anywhere, and report only that every starting point
failed.

Pass a `Vector` as `failures` to collect the exceptions for reporting by the
caller — `optimize_model` uses that to name the real cause when nothing converges.
"""
function safe_objective(f; label::AbstractString = "objective", failures = nothing)
    reported = Ref(false)
    return function (x...)
        value = try
            Float64(f(x...))
        catch err
            failures !== nothing && push!(failures, err)
            if !reported[]
                reported[] = true
                @warn "objective threw; treating this trial as a large penalty" label =
                    label parameters = x exception = err
            end
            NaN
        end
        return (isfinite(value) ? value : OBJECTIVE_PENALTY)
    end
end

"""
    _attempt_optimize(build) → NamedTuple

Run one optimizer invocation, converting a thrown exception into `ok = false`
rather than losing it. Callers aggregate the failures so the diagnostic names the
actual exception instead of reporting a bare "did not converge".
"""
function _attempt_optimize(build)
    try
        return (ok = true, result = build(), err = nothing)
    catch err
        return (ok = false, result = nothing, err = err)
    end
end

"""
    _failure_summary(failures) → String

One line describing why an optimization did not produce a usable result.
"""
function _failure_summary(failures)
    isempty(failures) && return "no optimizer invocation was attempted"
    msgs = unique(sprint(showerror, err) for err in failures)
    return "$(length(failures)) failed call(s): " * join(msgs, " | ")
end

"""
    optimize_model(f, lower, upper, starts; method=NelderMead(), kwargs...)

Minimize `f` over the box `[lower, upper]` using Optim.jl, restarting from every
point in `starts` and keeping the best solution.

Population-dynamics objectives are cheap but ragged and multi-modal: the
recursively simulated trajectories have kinks at the population floors and many
competing local minima. A single local descent therefore lands on an arbitrary
basin, which is why the fitting routines supply a coarse lattice of starting
points and let Optim refine from each one.

# Arguments
- `f`: objective called as `f(x::Vector{Float64})`.
- `lower`, `upper`: box bounds, one entry per parameter.
- `starts`: starting points, each a vector of the same length.
- `method`: any Optim method; defaults to derivative-free `NelderMead`, which
  suits the non-smooth residuals better than a gradient method.

# Returns
`(xmin, fmin)`: best parameters found and the objective value there.
"""
function optimize_model(
    f,
    lower::AbstractVector{<:Real},
    upper::AbstractVector{<:Real},
    starts::Vector{<:AbstractVector};
    method = NelderMead(),
    x_abstol::Float64 = 1e-10,
    f_reltol::Float64 = 1e-14,
    kwargs...
)
    objective_failures = Any[]
    objective = safe_objective(
        f;
        label = "optimize_model",
        failures = objective_failures
    )
    box = Fminbox(method)
    # Optim v2 takes convergence tolerances through an explicit Options object.
    options = Optim.Options(; x_abstol = x_abstol, f_reltol = f_reltol)
    best_x = collect(Float64, first(starts))
    best_f = Inf
    solved = 0
    call_failures = Any[]
    for start in starts
        x0 = clamp.(collect(Float64, start), lower, upper)
        attempt = _attempt_optimize() do
            optimize(objective, lower, upper, x0, box, options; kwargs...)
        end
        if !attempt.ok
            push!(call_failures, attempt.err)
            continue
        end
        # `minimum` and `minimizer` are pure accessors on a result Optim already
        # produced, so a failure here is a real defect rather than a diverging
        # trial and is allowed to propagate.
        value = Float64(Optim.minimum(attempt.result))
        if isfinite(value) && value < best_f
            candidate = collect(Float64, Optim.minimizer(attempt.result))
            best_f = value
            best_x = length(candidate) == length(best_x) ? candidate : best_x
            solved += 1
        end
    end
    if !isempty(call_failures)
        @warn "optimize_model: some starting points failed to optimize" failures =
            length(call_failures) starts = length(starts) detail = _failure_summary(
            call_failures
        )
    end
    if solved == 0
        # Name the real cause. When no call threw, the objective itself did, and
        # the recorded objective exception is the useful diagnostic.
        cause = isempty(call_failures) ?
                _failure_summary(objective_failures) : _failure_summary(call_failures)
        error(
            "optimize_model: no starting point produced a usable result. " *
            cause *
            " Check that the objective is finite over the box " *
            "[$(lower), $(upper)] and that the method $(nameof(typeof(method))) " *
            "is appropriate for $(length(lower)) parameter(s)."
        )
    end
    if best_f >= OBJECTIVE_PENALTY
        # Every trial was penalised, so the optimizer "converged" to a constant
        # and would otherwise return a meaningless parameter vector with a huge but
        # finite objective. Report it as the failure it is.
        cause = _failure_summary(objective_failures)
        error(
            "optimize_model: every trial was replaced by the divergence penalty, " *
            "so no solution was found. " *
            (isempty(objective_failures) ?
            "The objective returned a non-finite value at every point tried." :
            cause) *
            " Check that the objective is finite over the box " *
            "[$(lower), $(upper)]."
        )
    end
    return (best_x, best_f)
end

"""
    optimize_blocks(build_objective, blocks, x0, block_bounds; passes=3, kwargs...)

Coordinate-descent driver over groups of parameters.

High-dimensional biological models are usually over-parameterized to be
identified jointly, so optimizing every coefficient at once is both slow and
unstable. Instead the coefficients are partitioned into biologically meaningful
blocks (early stages, males, females, fecundity), each block is optimized with
`optimize_model`, and the sweeps repeat until the objective stops improving.
This keeps every sub-problem low-dimensional while still using all the data.

# Arguments
- `build_objective`: `f(x) -> value` over the full concatenated parameter vector.
- `blocks`: vector of index vectors, one per block.
- `x0`: initial full parameter vector.
- `block_bounds`: vector of `(lower, upper)` pairs, one per block.
- `passes`: maximum number of sweeps.

# Returns
`(x, f)`: refined parameters and objective value.
"""
function optimize_blocks(
    build_objective,
    blocks::Vector{<:AbstractVector{<:Integer}},
    x0::Vector{Float64},
    block_bounds::AbstractVector{<:Tuple};
    passes::Int = 3,
    tol::Float64 = 1e-9,
    kwargs...
)
    objective_failures = Any[]
    objective = safe_objective(
        build_objective;
        label = "optimize_blocks",
        failures = objective_failures
    )
    x = copy(x0)
    best_f = objective(x)
    options = Optim.Options(; x_abstol = 1e-9, f_reltol = 1e-13)

    call_failures = Any[]
    for _ in 1:passes
        improved = false
        for (block, (lo, hi)) in zip(blocks, block_bounds)
            isempty(block) && continue
            init_u = [
                begin
                    span = hi[k] - lo[k]
                    eps_k = max(1e-6, 1e-4 * span)
                    min(max(x[b_idx], lo[k] + eps_k), hi[k] - eps_k)
                end for (k, b_idx) in enumerate(block)
            ]
            attempt = _attempt_optimize() do
                optimize(
                    u -> begin
                        trial = copy(x)
                        trial[block] .= u
                        objective(trial)
                    end,
                    lo,
                    hi,
                    init_u,
                    Fminbox(NelderMead()),
                    options;
                    kwargs...
                )
            end
            if !attempt.ok
                push!(call_failures, attempt.err)
                continue
            end
            # Accessors on a result Optim already produced: a failure is a real
            # defect, not a diverging trial.
            value = Float64(Optim.minimum(attempt.result))
            if isfinite(value) && value < best_f - tol * (abs(best_f) + tol)
                candidate = collect(Float64, Optim.minimizer(attempt.result))
                if length(candidate) == length(block)
                    x[block] .= [min(max(candidate[k], lo[k]), hi[k]) for k in 1:length(candidate)]
                    best_f = value
                    improved = true
                end
            end
        end
        improved || break
    end
    if !isempty(call_failures)
        # Block optimization is best-effort by design: a block that will not
        # optimize is reported, but the remaining blocks still run.
        @warn "optimize_blocks: some block optimizations failed" failures =
            length(call_failures) detail = _failure_summary(call_failures)
    end
    if best_f >= OBJECTIVE_PENALTY
        @warn "optimize_blocks: every trial was replaced by the divergence penalty, " *
              "so the result is the starting point" detail = _failure_summary(objective_failures)
    end
    return (x, best_f)
end

"""
    logistic_unit(u)

Map an unconstrained real to the open interval `(0, 1)`.
"""
logistic_unit(u::Real) = 1.0 / (1.0 + exp(-clamp(Float64(u), -60.0, 60.0)))

"""
    logit(p)

Inverse of `logistic_unit`, mapping a probability in `(0, 1)` to the real line.
"""
logit(p::Real) = begin
    q = clamp(Float64(p), 1e-12, 1.0 - 1e-12)
    log(q / (1.0 - q))
end

# ==============================================================================
# Logistic (Schaefer) Surplus Production Model Fitting
# ==============================================================================

"""
    fit_schaefer(time, numbers, catches; label="Population")

Fit the discrete-time Schaefer logistic surplus production model to abundance
and catch time series:

```math
N_{t+1} = N_t + r N_t \\left(1 - \\frac{N_t}{K}\\right) - C_t
```
Surplus production:
```math
P_t = N_{t+1} - N_t + C_t = r N_t - \\left(\\frac{r}{K}\\right) N_t^2
```

# Arguments
- `time::AbstractVector`: Time steps (years).
- `numbers::AbstractVector`: Abundance in numbers (N_t).
- `catches::AbstractVector`: Catch removals in numbers (C_t).
- `label::String`: Label identifier for the population component.

# Returns
NamedTuple containing estimated parameters (r, K, MSY, N_msy, U_msy),
predicted trajectory, R², RMSE, and AIC.
"""
function fit_schaefer(
    time::AbstractVector,
    numbers::AbstractVector,
    catches::AbstractVector;
    label::String = "Population"
)
    n = length(numbers)
    if n < 3
        return (
            r = 0.0,
            K = 0.0,
            MSY = 0.0,
            N_msy = 0.0,
            U_msy = 0.0,
            predicted = Float64.(numbers),
            R2 = 0.0,
            rmse = 0.0,
            aic = Inf,
            label = label,
            is_fitted = false
        )
    end

    n_vals = Float64.(numbers)
    c_vals = Float64.(catches)

    # 1. Analytical process-error regression: P_t = a1 * N_t - a2 * N_t^2.
    #    This gives a data-driven anchor for the optimizer below.
    p_obs = [n_vals[t + 1] - n_vals[t] + c_vals[t] for t in 1:(n - 1)]
    n_pre = n_vals[1:(n - 1)]

    s11 = sum(n_pre .^ 2)
    s12 = -sum(n_pre .^ 3)
    s22 = sum(n_pre .^ 4)
    det = s11 * s22 - s12^2

    y1 = sum(n_pre .* p_obs)
    y2 = -sum((n_pre .^ 2) .* p_obs)

    r_init = 0.35
    k_init = max(maximum(n_vals) * 1.2, 50.0)

    if det > 1e-9
        a1 = (s22 * y1 - s12 * y2) / det
        a2 = (s11 * y2 - s12 * y1) / det
        if a1 > 0.01 && a2 > 1e-12
            r_init = a1
            k_init = a1 / a2
        end
    end

    # 2. Forward-simulate the logistic trajectory for a parameter pair.
    function simulate_trajectory(r_val::Float64, k_val::Float64)
        pred = zeros(Float64, n)
        pred[1] = n_vals[1]
        for t in 1:(n - 1)
            pop_curr = max(1e-6, pred[t])
            growth = r_val * pop_curr * (1.0 - pop_curr / k_val)
            pred[t + 1] = max(0.0, pop_curr + growth - c_vals[t])
        end
        return pred
    end

    # Residuals are measured on the log scale (pointwise relative process error)
    # so that low- and high-abundance years receive equal proportional weight and
    # the fit is not dominated by a few high-abundance points.
    eps_floor = max(1e-6, 1e-6 * mean(abs, n_vals))
    log_obs = log.(max.(n_vals, eps_floor))
    function residual_sum(r_val::Float64, k_val::Float64)
        pred = simulate_trajectory(r_val, k_val)
        return sum((log_obs .- log.(max.(pred, eps_floor))) .^ 2)
    end

    # 3. Optimize (r, K) with Optim.jl. The coarse lattice only supplies starting
    #    points; the optimizer does the refinement that a bare grid search could
    #    never provide.
    r_ref = clamp(r_init, 1e-3, 10.0)
    k_ref = clamp(k_init, max(1.0, maximum(n_vals) * 0.05), 1e9)
    starts = Vector{Vector{Float64}}()
    for r_scale in (0.25, 0.5, 1.0, 2.0, 4.0)
        for k_scale in (0.25, 0.5, 1.0, 2.0, 4.0)
            push!(starts, [
                clamp(r_ref * r_scale, 1e-4, 20.0),
                clamp(k_ref * k_scale, 1e-2, 1e10),
            ])
        end
    end

    best_params, f_opt = optimize_model(
        u -> residual_sum(u[1], u[2]),
        [1e-6, 1e-3],          # r must be positive, K must exceed zero
        [20.0, 1e12],
        starts,
    )
    best_r = best_params[1]
    best_k = best_params[2]
    best_pred = simulate_trajectory(best_r, best_k)
    best_rss = sum((n_vals .- best_pred) .^ 2)

    mean_obs = mean(n_vals)
    tss = sum((n_vals .- mean_obs) .^ 2)
    r2 = (tss > 0.0) ? 1.0 - (best_rss / tss) : 0.0
    rmse = sqrt(best_rss / n)
    aic = n * log(max(1e-12, best_rss / n)) + 2.0 * 2.0

    msy = (best_r * best_k) / 4.0
    n_msy = best_k / 2.0
    u_msy = best_r / 2.0

    return (
        r = best_r,
        K = best_k,
        MSY = msy,
        N_msy = n_msy,
        U_msy = u_msy,
        predicted = best_pred,
        R2 = r2,
        rmse = rmse,
        aic = aic,
        label = label,
        is_fitted = true
    )
end

# ==============================================================================
# Deriso-Schnute Delay-Difference Dynamic Model Fitting
# ==============================================================================

"""
    stage_at_maturity_fraction(params, fraction = 0.5; sex = female)

The first developmental stage whose representative size is at or above the size
carrying the requested maturity fraction, from `SpeciesParams.maturity_l50_*` and
the matching slope.

This is the defensible recruitment index: abundance in the last stage before the
animals are counted as spawners. It is derived rather than declared because the
answer moves whenever a stage-size table or an ogive parameter moves — a stage
number written into the configuration goes stale silently, which is how the
recruitment counter came to be keyed to `benthic_anchor_stage`, a size-model
threshold with no biological meaning.

There is no stage that sits *exactly* at 50%: the L50 falls between two stages,
so this returns the first stage at or above the threshold, and the fraction it
actually corresponds to is reported by the caller.

This is an advisory diagnostic. The model's recruitment index is the configured
`SpeciesParams.recruitment_stage`, which may sit at a different stage.
"""
function stage_at_maturity_fraction(params::SpeciesParams, fraction::Real = 0.5;
    sex::Symbol = :female)
    l50 = sex === :male ? params.maturity_l50_male : params.maturity_l50_female
    slope = sex === :male ? params.maturity_slope_male : params.maturity_slope_female
    stages = sex === :male ? params.stage_size_range_stage_male :
             params.stage_size_range_stage_female
    lower = sex === :male ? params.stage_size_range_lower_male :
             params.stage_size_range_lower_female
    upper = sex === :male ? params.stage_size_range_upper_male :
             params.stage_size_range_upper_female
    # Size carrying `fraction` under the logistic ogive.
    lq = log(fraction / (1 - fraction))
    target = exp(log(l50) + lq / slope)
    for (i, s) in enumerate(stages)
        mean_size = (lower[i] + upper[i]) / 2
        mean_size >= target && return Int(s)
    end
    return Int(stages[end])
end
"""
    fit_delay_difference(time, numbers, catches; lag=1, label="Population")

Fit the Deriso-Schnute delay-difference model in numbers:

```math
N_{t+1} = s (N_t - C_t) + R_{t+1}
```
where s ∈ (0, 1) is annual adult survival, and recruitment follows Beverton-Holt:
```math
R_{t+1} = \\frac{\\alpha N_{t+1-lag}}{1 + \\beta N_{t+1-lag}}
```

# Arguments
- `time::AbstractVector`: Time steps (years).
- `numbers::AbstractVector`: Abundance in numbers (N_t).
- `catches::AbstractVector`: Catch removals (C_t).
- `lag::Int`: Spawning-to-recruitment delay in years (default: 1).
- `label::String`: Population label.

# Returns
NamedTuple containing survival s, natural mortality M, recruitment parameters,
predicted trajectory, R², RMSE, and AIC.
"""

function fit_delay_difference(
    time::AbstractVector,
    numbers::AbstractVector,
    catches::AbstractVector;
    lag::Int = 1,
    label::String = "Population"
)
    n = length(numbers)
    if n < (lag + 2)
        return (
            s = 0.80,
            M = -log(0.80),
            alpha = 0.20,
            beta = 0.001,
            lag = lag,
            predicted = Float64.(numbers),
            R2 = 0.0,
            rmse = 0.0,
            aic = Inf,
            label = label,
            is_fitted = false
        )
    end

    n_vals = Float64.(numbers)
    c_vals = Float64.(catches)

    fit_idx = collect((lag + 2):n)
    # Reference scale for the density-dependence parameter. Beverton-Holt
    # recruitment `alpha*S / (1 + beta*S)` only expresses meaningful saturation
    # when `beta` is of order `1/S`, so `beta` is carried in relative units
    # (`beta_effective = b_rel / abundance_scale`) and optimized on that scale.
    # Optimizing a fixed absolute `beta` grid instead forces the fit to
    # `beta = 0` for any abundance series in the thousands or millions, which
    # silently removes density dependence from the model.
    abundance_scale = max(mean(abs, n_vals[fit_idx]), 1.0)

    function simulate_dd(s_val::Float64, alpha_val::Float64, b_rel::Float64)
        beta_eff = b_rel / abundance_scale
        pred = zeros(Float64, n)
        for i in 1:min(n, lag + 1)
            pred[i] = n_vals[i]
        end
        for t in (lag + 1):(n - 1)
            spawner_idx = max(1, t - lag + 1)
            s_stock = max(1e-6, pred[spawner_idx])
            recruits = (alpha_val * s_stock) / (1.0 + beta_eff * s_stock)
            escapement = max(0.0, pred[t] - c_vals[t])
            pred[t + 1] = max(0.0, s_val * escapement + recruits)
        end
        return pred
    end

    n_scale = abundance_scale
    function residual_sum(s_val::Float64, alpha_val::Float64, b_rel::Float64)
        pred = simulate_dd(s_val, alpha_val, b_rel)
        return sum(((n_vals[fit_idx] .- pred[fit_idx]) ./ n_scale) .^ 2)
    end

    # 3. Optimize the three parameters with Optim.jl. Survival is bounded to
    #    (0, 1); alpha is bounded above by a generous multiple of 1 so that a
    #    high-recruitment series can still be represented; the density
    #    dependence is carried in relative units so that the box is
    #    scale-free and meaningful at any abundance magnitude.
    starts = Vector{Vector{Float64}}()
    for s_try in (0.3, 0.5, 0.7, 0.85, 0.95)
        for a_try in (0.05, 0.15, 0.3, 0.5, 0.8, 1.2)
            for b_try in (0.05, 0.25, 0.5, 1.0, 2.0, 4.0)
                push!(starts, [s_try, a_try, b_try])
            end
        end
    end

    best_params, f_opt = optimize_model(
        u -> residual_sum(u[1], u[2], u[3]),
        [0.0, 0.0, 0.0],        # s, alpha, relative density dependence
        [1.0, 5.0, 1e6],
        starts,
    )
    best_s = best_params[1]
    best_alpha = best_params[2]
    best_b_rel = best_params[3]
    best_beta = best_b_rel / abundance_scale
    best_pred = simulate_dd(best_s, best_alpha, best_b_rel)
    best_rss = sum((n_vals[fit_idx] .- best_pred[fit_idx]) .^ 2)

    n_fit = length(fit_idx)
    mean_obs = mean(n_vals[fit_idx])
    tss = sum((n_vals[fit_idx] .- mean_obs) .^ 2)
    r2 = (tss > 0.0) ? 1.0 - (best_rss / tss) : 0.0
    rmse = sqrt(best_rss / n_fit)
    m_nat = (0.0 < best_s < 1.0) ? -log(best_s) : ((best_s >= 1.0) ? 0.0 : Inf)
    aic = n_fit * log(max(1e-12, best_rss / n_fit)) + 2.0 * 3.0

    return (
        s = best_s,
        M = m_nat,
        alpha = best_alpha,
        beta = best_beta,
        lag = lag,
        predicted = best_pred,
        R2 = r2,
        rmse = rmse,
        aic = aic,
        label = label,
        is_fitted = true
    )
end

# ==============================================================================
# Master Macro-Ecological Population Dynamics Fitting & Reporting
# ==============================================================================

"""
    fit_population_dynamics(source; lag=1)

Fit both the Schaefer logistic model and Deriso-Schnute delay-difference model
to simulation results for:
1. The **whole population** (total numbers across all stages).
2. The **fishable component** (legal-sized adult males).

# Arguments
- `source`: Lakehouse collection path, `Tuple{DataFrame, DataFrame}`,
  or `DataFrame` containing annual production metrics.
- `lag::Int`: Recruitment delay in years (default: 1).

# Returns
NamedTuple containing `annual_df`, `whole_population`, `fishable_stock`, and `lag`.
"""
function fit_population_dynamics(source; lag::Int = 1)
    ann_df = if source isa AbstractString
        load_simulation_results(source)
    elseif source isa Tuple && length(source) == 2 &&
           source[1] isa DataFrame && source[2] isa DataFrame
        extract_annual_production(source[1], source[2])
    elseif source isa DataFrame
        source
    else
        error("Unsupported source type for fit_population_dynamics: $(typeof(source))")
    end

    if nrow(ann_df) < 2
        error("Insufficient time steps in annual production table (nrow < 2).")
    end

    # `extract_annual_production` records catch at sample k as all removals up to
    # that sample, so the removals *between* samples k and k+1 appear at k+1. The
    # production identity `N_{k+1} - N_k + C` needs the catch of the interval,
    # hence the one-step shift. The final entry is not used by either fit.
    interval_catch(c::AbstractVector) =
        length(c) < 2 ? collect(c) : vcat(collect(c[2:end]), c[end])

    # 1. Whole population fits
    schaefer_tot = fit_schaefer(
        ann_df.sample_index,
        ann_df.total_numbers,
        interval_catch(ann_df.catch_total);
        label = "Whole Population"
    )
    dd_tot = fit_delay_difference(
        ann_df.sample_index,
        ann_df.total_numbers,
        interval_catch(ann_df.catch_total);
        lag = lag,
        label = "Whole Population"
    )

    # 2. Fishable component fits
    #
    # The delay-difference fit is driven by males at `recruitment_stage` — the
    # cohort immediately before maturity onset — rather than by legal-sized males.
    # Legal size is a regulatory threshold reached only after maturity, so a model
    # fitted to it cannot speak about recruitment at all; the fishable stock is what
    # the delay-difference process is meant to explain, and that process acts one
    # year earlier, on the cohort entering it.
    #
    # Falls back to `legal_numbers` when the column is absent, so a frame written by
    # an older build still fits rather than erroring.
    fish_series = if :recruits_male in propertynames(ann_df)
        ann_df.recruits_male
    else
        ann_df.legal_numbers
    end
    fish_label = (:recruits_male in propertynames(ann_df)) ?
                 "Fishable Stock (Males at Recruitment Stage)" : "Fishable Stock (Legal Males)"
    schaefer_fish = fit_schaefer(
        ann_df.sample_index,
        fish_series,
        interval_catch(ann_df.catch_legal);
        label = fish_label
    )
    dd_fish = fit_delay_difference(
        ann_df.sample_index,
        fish_series,
        interval_catch(ann_df.catch_legal);
        lag = lag,
        label = fish_label
    )

    return (
        annual_df = ann_df,
        whole_population = (schaefer = schaefer_tot, delay_difference = dd_tot),
        fishable_stock = (schaefer = schaefer_fish, delay_difference = dd_fish),
        lag = lag
    )
end

"""
    summarize_population_dynamics(macro_fits)

Format a comparative ASCII report detailing parameter estimates,
goodness of fit, and management reference points for both whole population and
fishable stock components under Schaefer and Delay-Difference models.
"""
function summarize_population_dynamics(macro_fits)
    ann = macro_fits.annual_df
    wp = macro_fits.whole_population
    fs = macro_fits.fishable_stock

    buf = IOBuffer()
    println(buf, "="^75)
    println(buf, "    ORGANISM MACRO-ECOLOGICAL DYNAMIC MODEL ESTIMATION REPORT    ")
    println(buf, "="^75)
    println(buf, " Simulation Horizon (Years) : ", nrow(ann))
    println(buf, " Delay-Difference Lag (k)   : ", macro_fits.lag, " year(s)")
    println(buf, "="^75)

    for (stock_name, stock_data) in [("WHOLE POPULATION", wp), ("FISHABLE STOCK (LEGAL MALES)", fs)]
        sch = stock_data.schaefer
        dd = stock_data.delay_difference

        println(buf, "\n >> [$(stock_name)]")
        println(buf, "-"^75)
        println(buf, " A. Schaefer Logistic Surplus Production Model [N_{t+1} = N_t + rN_t(1 - N_t/K) - C_t]:")
        println(buf, "      Intrinsic Growth Rate (r)      : ", round(sch.r, digits = 4), " yr⁻¹")
        println(buf, "      Carrying Capacity (K)          : ", round(sch.K, digits = 1), " organisms")
        println(buf, "      Max Sustainable Yield (MSY)    : ", round(sch.MSY, digits = 1), " organisms/yr")
        println(buf, "      Abundance at MSY (N_msy)       : ", round(sch.N_msy, digits = 1), " organisms")
        println(buf, "      Exploitation Rate at MSY (U_msy): ", round(sch.U_msy, digits = 4), " yr⁻¹")
        println(buf, "      Goodness of Fit R²             : ", round(sch.R2, digits = 3))
        println(buf, "      Root Mean Squared Error (RMSE) : ", round(sch.rmse, digits = 2))
        println(buf, "      AIC Score                      : ", round(sch.aic, digits = 2))

        println(buf, "\n B. Deriso-Schnute Delay-Difference Model [N_{t+1} = s(N_t - C_t) + αN_{t-k}/(1 + βN_{t-k})]:")
        println(buf, "      Annual Adult Survival (s)      : ", round(dd.s, digits = 4))
        println(buf, "      Instantaneous Natural Mort (M) : ", round(dd.M, digits = 4), " yr⁻¹")
        println(buf, "      Recruitment Scaling (α)        : ", round(dd.alpha, digits = 4))
        println(buf, "      Density Dependence (β)         : ", round(dd.beta, digits = 6))
        println(buf, "      Goodness of Fit R²             : ", round(dd.R2, digits = 3))
        println(buf, "      Root Mean Squared Error (RMSE) : ", round(dd.rmse, digits = 2))
        println(buf, "      AIC Score                      : ", round(dd.aic, digits = 2))

        # No cross-model preference is stated: the two AICs are computed on
        # different sample windows (the delay-difference fit starts after the
        # recruitment lag), so ranking them against each other would be invalid.
        println(buf, "      AIC is within-model only; the two fits are not comparable.")
        println(buf, "-"^75)
    end
    println(buf, "="^75)

    return String(take!(buf))
end

