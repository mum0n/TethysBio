# ==============================================================================
# Retrospective Pattern Analysis & Mohn's Rho Diagnostics
# ==============================================================================

"""
    mohn_rho(terminal_peeled::AbstractVector{<:Real}, terminal_base::AbstractVector{<:Real})

Calculate Mohn's rho (ρ), the canonical fisheries diagnostic metric for quantifying
retrospective bias resulting from sequential additions or deletions of data years.

# Mathematical Formulation
```math
\\rho = \\frac{1}{P} \\sum_{p=1}^P \\frac{\\hat{X}_{T-p, p} - \\hat{X}_{T-p, 0}}{\\hat{X}_{T-p, 0}}
```
where:
- ``P`` is the number of retrospective peels.
- ``\\hat{X}_{T-p, p}`` is the estimate at terminal year ``T-p`` from the model fitted
  to data truncated at year ``T-p`` (peel ``p``).
- ``\\hat{X}_{T-p, 0}`` is the estimate at year ``T-p`` from the base model fitted to
  the full unpeeled time series (peel 0).

# References
- Mohn, R. (1999). The retrospective problem in sequential population analysis:
  An investigation using cod fishery and simulated data. ICES J. Mar. Sci., 56(4): 473-488.
- Hurtado-Ferro, F., et al. (2015). Looking in the rear-view mirror: bias and retrospective
  patterns in integrated stock assessment models. ICES J. Mar. Sci., 72(1): 99-110.

# Arguments
- `terminal_peeled::AbstractVector`: Terminal year estimates from each retrospective peel.
- `terminal_base::AbstractVector`: Corresponding estimates at those years from base model.

# Returns
`Float64`: Mohn's rho value. Values in `[-0.20, +0.20]` indicate acceptable retrospective consistency.
"""
function mohn_rho(
    terminal_peeled::AbstractVector{<:Real},
    terminal_base::AbstractVector{<:Real}
)
    if length(terminal_peeled) != length(terminal_base)
        error("Vectors must have identical length for Mohn's rho calculation.")
    end
    n = length(terminal_peeled)
    if n == 0
        return 0.0
    end

    total_rel_diff = 0.0
    valid_count = 0
    for i in 1:n
        b_val = Float64(terminal_base[i])
        p_val = Float64(terminal_peeled[i])
        if abs(b_val) > 1e-6
            total_rel_diff += (p_val - b_val) / b_val
            valid_count += 1
        end
    end

    return (valid_count > 0) ? (total_rel_diff / valid_count) : 0.0
end

"""
    retrospective_analysis(source; n_peels=5, model_type=:schaefer, lag=1)

Perform sequential retrospective reanalyses by peeling back the most recent years of data,
refitting macro-ecological population dynamics models to each truncated time series, and
computing Mohn's rho to quantify retrospective bias for both Whole Population and Fishable Stock.

# Arguments
- `source`: Lakehouse collection path, `DataFrame`, or `Tuple{DataFrame, DataFrame}`.
- `n_peels::Int`: Desired number of annual peels (default: 5, clamped to available data).
- `model_type::Symbol`: Model structure to evaluate (`:schaefer` [default], `:delay_difference`, or `:both`).
- `lag::Int`: Recruitment lag for delay-difference model in years (default: 1).

# Returns
NamedTuple containing:
- `annual_df`: Reference annual production table.
- `n_peels`: Realized number of peels.
- `model_type`: Model type evaluated.
- `whole_population`: Detailed peel trajectories, terminal estimates, relative errors, and Mohn's rho.
- `fishable_stock`: Corresponding peel metrics for commercial legal males.
"""
function retrospective_analysis(
    source;
    n_peels::Int = 5,
    model_type::Symbol = :schaefer,
    lag::Int = 1
)

    if model_type === :both
        @warn "retrospective_analysis: model_type = :both is not supported; using :schaefer"
        model_type = :schaefer
    end

    ann_df = if source isa AbstractString
        load_simulation_results(source)
    elseif source isa Tuple && length(source) == 2 &&
           source[1] isa DataFrame && source[2] isa DataFrame
        extract_annual_production(source[1], source[2])
    elseif source isa DataFrame
        source
    else
        error("Unsupported source type for retrospective_analysis: $(typeof(source))")
    end

    total_years = nrow(ann_df)
    if total_years < 4
        error("Retrospective analysis requires at least 4 years of annual data (got $(total_years)).")
    end

    max_peels = total_years - 3
    if n_peels < 1 || n_peels > max_peels
        error("Requested n_peels ($(n_peels)) must be between 1 and $(max_peels).")
    end
    realized_peels = n_peels

    # 1. Base run (Peel 0: full dataset)
    base_macro = fit_population_dynamics(ann_df; lag = lag)

    # 2. Containers for retrospective peels
    peel_indices = collect(1:realized_peels)
    terminal_samples = Int[]

    whole_peel_fits = []
    whole_term_peeled = Float64[]
    whole_term_base = Float64[]
    whole_rel_errors = Float64[]
    whole_params = []

    fish_peel_fits = []
    fish_term_peeled = Float64[]
    fish_term_base = Float64[]
    fish_rel_errors = Float64[]
    fish_params = []

    for p in peel_indices
        t_peel = total_years - p
        push!(terminal_samples, ann_df.sample_index[t_peel])
        sub_df = ann_df[1:t_peel, :]

        # Fit peeled data
        p_macro = fit_population_dynamics(sub_df; lag = lag)

        # Whole Population metrics
        w_fit = (model_type === :delay_difference) ?
                p_macro.whole_population.delay_difference :
                p_macro.whole_population.schaefer
        w_base_fit = (model_type === :delay_difference) ?
                     base_macro.whole_population.delay_difference :
                     base_macro.whole_population.schaefer

        w_p_term = w_fit.predicted[t_peel]
        w_b_term = w_base_fit.predicted[t_peel]
        w_re = (abs(w_b_term) > 1e-6) ? ((w_p_term - w_b_term) / w_b_term) : 0.0

        push!(whole_peel_fits, w_fit)
        push!(whole_term_peeled, w_p_term)
        push!(whole_term_base, w_b_term)
        push!(whole_rel_errors, w_re)
        push!(whole_params, (
            r = (model_type === :delay_difference) ? w_fit.alpha : w_fit.r,
            K = (model_type === :delay_difference) ? w_fit.s : w_fit.K
        ))

        # Fishable Stock metrics
        f_fit = (model_type === :delay_difference) ?
                p_macro.fishable_stock.delay_difference :
                p_macro.fishable_stock.schaefer
        f_base_fit = (model_type === :delay_difference) ?
                     base_macro.fishable_stock.delay_difference :
                     base_macro.fishable_stock.schaefer

        f_p_term = f_fit.predicted[t_peel]
        f_b_term = f_base_fit.predicted[t_peel]
        f_re = (abs(f_b_term) > 1e-6) ? ((f_p_term - f_b_term) / f_b_term) : 0.0

        push!(fish_peel_fits, f_fit)
        push!(fish_term_peeled, f_p_term)
        push!(fish_term_base, f_b_term)
        push!(fish_rel_errors, f_re)
        push!(fish_params, (
            r = (model_type === :delay_difference) ? f_fit.alpha : f_fit.r,
            K = (model_type === :delay_difference) ? f_fit.s : f_fit.K
        ))
    end

    rho_whole = mohn_rho(whole_term_peeled, whole_term_base)
    rho_fishable = mohn_rho(fish_term_peeled, fish_term_base)

    base_whole_fit = (model_type === :delay_difference) ?
                     base_macro.whole_population.delay_difference :
                     base_macro.whole_population.schaefer
    base_fish_fit = (model_type === :delay_difference) ?
                    base_macro.fishable_stock.delay_difference :
                    base_macro.fishable_stock.schaefer

    return (
        annual_df = ann_df,
        n_peels = realized_peels,
        model_type = model_type,
        peel_indices = peel_indices,
        terminal_samples = terminal_samples,
        whole_population = (
            base_fit = base_whole_fit,
            peel_fits = whole_peel_fits,
            terminal_peeled = whole_term_peeled,
            terminal_base = whole_term_base,
            rel_errors = whole_rel_errors,
            params = whole_params,
            mohn_rho = rho_whole
        ),
        fishable_stock = (
            base_fit = base_fish_fit,
            peel_fits = fish_peel_fits,
            terminal_peeled = fish_term_peeled,
            terminal_base = fish_term_base,
            rel_errors = fish_rel_errors,
            params = fish_params,
            mohn_rho = rho_fishable
        )
    )
end

"""
    summarize_retrospective(retro_result)

Format a diagnostic ASCII table and report detailing retrospective peels, terminal revisions,
relative percentage errors, and Mohn's rho values against standard fisheries benchmarks.
"""
function summarize_retrospective(retro_result)
    ann = retro_result.annual_df
    wp = retro_result.whole_population
    fs = retro_result.fishable_stock
    peels = retro_result.peel_indices
    samples = retro_result.terminal_samples
    m_name = (retro_result.model_type === :delay_difference) ?
             "Deriso-Schnute Delay-Difference" : "Schaefer Logistic Surplus Production"

    buf = IOBuffer()
    println(buf, "="^80)
    println(buf, "       ORGANISM RETROSPECTIVE PATTERN & MOHN'S RHO DIAGNOSTIC REPORT       ")
    println(buf, "="^80)
    println(buf, " Assessment Model Evaluated : ", m_name)
    println(buf, " Total Time Series Horizon  : ", nrow(ann), " samples")
    println(buf, " Number of Retrospective Peels: ", retro_result.n_peels)
    println(buf, "="^80)

    for (label, stock) in [("WHOLE POPULATION", wp), ("FISHABLE STOCK (LEGAL MALES)", fs)]
        println(buf, "\n >> [$(label)]")
        println(buf, " Peel | Terminal Sample | Peeled Terminal (N) | Base Reference (N) | Relative Bias (%)")
        println(buf, "------+------------------+---------------------+--------------------+------------------")
        for i in eachindex(peels)
            p_idx = peels[i]
            yr = samples[i]
            p_val = stock.terminal_peeled[i]
            b_val = stock.terminal_base[i]
            re_pct = stock.rel_errors[i] * 100.0
            re_sign = (re_pct >= 0 ? "+" : "")
            re_str = re_sign * string(round(re_pct, digits = 2)) * "%"
            p_str = string(round(p_val, digits = 2))
            b_str = string(round(b_val, digits = 2))
            println(buf, "  -", p_idx, "  |     Sample ", lpad(string(yr), 2),
                    "   |       ", lpad(p_str, 8),
                    "      |      ", lpad(b_str, 8),
                    "      |     ", lpad(re_str, 8))
        end
        println(buf, "------+------------------+---------------------+--------------------+------------------")

        rho = stock.mohn_rho
        status = if abs(rho) <= 0.20
            "ACCEPTABLE (Within standard benchmark range [-0.20, +0.20])"
        elseif rho > 0.20
            "SUBSTANTIAL POSITIVE BIAS (Retrospective overestimation > +0.20)"
        else
            "SUBSTANTIAL NEGATIVE BIAS (Retrospective underestimation < -0.20)"
        end

        rho_sign = (rho >= 0 ? "+" : "")
        rho_str = rho_sign * string(round(rho, digits = 4))
        println(buf, " Mohn's Rho (ρ): ", rho_str, " --> Diagnostic Status: ", status)
    end
    println(buf, "\n" * "="^80)
    return String(take!(buf))
end

"""
    extract_annual_stage_matrix(source; stages=build_stages())

Extract or reconstruct an S x T stage abundance matrix from simulation results.
Supports:
- `DataFrame`: Annual production table with `:total_numbers` and `:legal_numbers`.
- `AbstractString`: TethysBio package-local results collection path.
- `StandardABM`: Running simulation model.

# Arguments
- `source`: Data source.
- `stages::Vector{StageDefinition}`: Life-history stage definitions.

# Returns
Tuple `(stage_matrix, catch_matrix, years)`:
- `stage_matrix::Matrix{Float64}`: S x T matrix of stage abundances.
- `catch_matrix::Matrix{Float64}`: S x T matrix of stage catch removals.
- `years::Vector{Int}`: Evaluated simulation years.
"""
function extract_annual_stage_matrix(
    source;
    stages::Vector{StageDefinition} = build_stages()
)
    n_stages = length(stages)
    legal_indices = [st.index for st in stages if st.is_legal_male]
    immature_indices = [st.index for st in stages if !st.is_legal_male]

    ann_df = if source isa AbstractString
        load_simulation_results(String(source))
    elseif source isa DataFrame
        source
    elseif hasmethod(allagents, Tuple{typeof(source)})
        organisms = collect(allagents(source))
        sizes = [c.size for c in organisms]
        sexes = [c.sex for c in organisms]
        counts, _ = derive_stage_proportions_kde(sizes, sexes; stages=stages)
        stage_mat = reshape(counts, n_stages, 1)
        catch_mat = zeros(Float64, n_stages, 1)
        return (stage_mat, catch_mat, [1])
    else
        error("Unsupported source type for extract_annual_stage_matrix: $(typeof(source))")
    end

    n_years = nrow(ann_df)
    if n_years < 2
        error("Annual production table must contain at least 2 years of observations.")
    end

    years = collect(1:n_years)
    stage_matrix = zeros(Float64, n_stages, n_years)
    catch_matrix = zeros(Float64, n_stages, n_years)

    # Explicit stage columns can carry either `1:n_stages` Leslie columns or
    # biological stage columns (`stage_1..stage_{max+1}` from
    # `extract_annual_production`, where `stage_{s + 1}` records biological stage `s`).
    stage_cols = [Symbol("stage_$(i)") for i in 1:n_stages]
    has_explicit_stages = all(c -> c in propertynames(ann_df), stage_cols)
    has_bio_stages = has_explicit_stages &&
        (Symbol("stage_$(n_stages + 1)") in propertynames(ann_df))

    if has_bio_stages
        male_term = maximum((st.stage for st in stages if st.sex === male); init = -1)
        fem_term = maximum((st.stage for st in stages if st.sex === female); init = -1)
        bio_max = maximum(
            (something(tryparse(Int, string(col)[7:end])) - 1
             for col in propertynames(ann_df)
             if startswith(string(col), "stage_") &&
                tryparse(Int, string(col)[7:end]) !== nothing);
            init = -1
        )
        for yr in 1:n_years
            for st in stages
                if st.sex === undifferentiated
                    col = Symbol("stage_$(st.stage + 1)")
                    if col in propertynames(ann_df)
                        stage_matrix[st.index, yr] = Float64(ann_df[yr, col])
                    end
                else
                    term_s = (st.sex === male) ? male_term : fem_term
                    if st.stage == term_s
                        acc = 0.0
                        upper_bio = (st.sex === male) ? bio_max : min(fem_term, bio_max)
                        for bio_s in st.stage:upper_bio
                            col = Symbol("stage_$(bio_s + 1)")
                            col in propertynames(ann_df) || continue
                            w = (st.sex === male && bio_s > fem_term) ? 1.0 : 0.5
                            acc += w * Float64(ann_df[yr, col])
                        end
                        stage_matrix[st.index, yr] = acc
                    else
                        col = Symbol("stage_$(st.stage + 1)")
                        if col in propertynames(ann_df)
                            stage_matrix[st.index, yr] = 0.5 * Float64(ann_df[yr, col])
                        end
                    end
                end
            end
        end
    elseif has_explicit_stages
        for yr in 1:n_years
            for i in 1:n_stages
                stage_matrix[i, yr] = Float64(ann_df[yr, stage_cols[i]])
            end
        end
    else
        # Reconstruct stages from total_numbers and legal_numbers. No stage columns
        # were supplied, so the non-legal abundance is spread uniformly across the
        # immature (non-legal) stages. This is a neutral fallback with no magic
        # constants; prefer explicit stage_* columns (or per-stage count
        # observations from the simulation) when available. (M12)
        decay_weights = zeros(Float64, n_stages)
        for st in stages
            if !st.is_legal_male
                decay_weights[st.index] = 1.0
            end
        end
        sum_decay = sum(decay_weights)
        if sum_decay > 0.0
            decay_weights ./= sum_decay
        end

        for yr in 1:n_years
            tot_n = Float64(ann_df.total_numbers[yr])
            leg_n = Float64(ann_df.legal_numbers[yr])
            non_leg_n = max(0.0, tot_n - leg_n)

            for idx in immature_indices
                stage_matrix[idx, yr] = non_leg_n * decay_weights[idx]
            end

            if !isempty(legal_indices)
                leg_split = leg_n / length(legal_indices)
                for idx in legal_indices
                    stage_matrix[idx, yr] = leg_split
                end
            end
        end
    end

    for yr in 1:n_years
        c_leg = (:catch_legal in propertynames(ann_df)) ? Float64(ann_df.catch_legal[yr]) : 0.0
        if !isempty(legal_indices)
            c_split = c_leg / length(legal_indices)
            for idx in legal_indices
                catch_matrix[idx, yr] = c_split
            end
        end
    end

    return (stage_matrix, catch_matrix, years)
end

"""
    fit_generalized_leslie_model(stage_matrix, catch_matrix=zeros(size(stage_matrix));
                                 stages=build_stages(),
                                 years=1:size(stage_matrix, 2),
                                 leslie_params=LeslieParams())

Fit a generalized Leslie (Lefkovitch) stage-structured transition matrix model to
multi-year stage abundance trajectories:
```math
\\mathbf{n}_{t+1} = \\mathbf{A} \\mathbf{n}_t - \\mathbf{C}_t
```

# Arguments
- `stage_matrix::Matrix{Float64}`: S x T matrix of stage abundances.
- `catch_matrix::Matrix{Float64}`: S x T matrix of stage catch removals.
- `stages::Vector{StageDefinition}`: Life-history stage definitions.
- `years::AbstractVector{Int}`: Time indices.

# Returns
`LeslieMatrixFit` containing estimated transition matrix and demographic invariants.
"""
function fit_generalized_leslie_model(
    stage_matrix::Matrix{Float64},
    catch_matrix::Matrix{Float64} = zeros(size(stage_matrix));
    stages::Vector{StageDefinition} = build_stages(),
    years::AbstractVector{Int} = 1:size(stage_matrix, 2),
    leslie_params::LeslieParams = LeslieParams()
)
    S, T = size(stage_matrix)
    if S != length(stages)
        error("Stage dimension mismatch: matrix has $(S) rows, but $(length(stages)) definitions provided.")
    end
    if T < 2
        error("Transition matrix estimation requires at least T >= 2 years of observations.")
    end

    A = zeros(Float64, S, S)
    male_indices = [st.index for st in stages if st.sex === male]
    female_indices = [st.index for st in stages if st.sex === female]
    repro_indices = [st.index for st in stages if st.is_reproductive]
    legal_indices = [st.index for st in stages if st.is_legal_male]

    # ------------------------------------------------------------------
    # Parameterization
    # ------------------------------------------------------------------
    # Rather than hardcoding one survival per stage (which cannot be identified
    # from a short series and is not a fit at all), the matrix is generated from a
    # small, biologically structured set of coefficients that is then estimated
    # against the observed trajectories:
    #   1 s1            survival of the pooled stage-4 cohort
    #   2 gamma1         stage-4 transition rate
    #   3 s2            survival of the pooled stage-5 cohort
    #   4 gamma2         stage-5 transition rate
    #   5 split          male share of the stage-5 transition
    #   6 s_male_legal   survival of legal-size males
    #   7 s_male_sub     survival of sublegal males
    #   8 gamma_m_base   base male transition rate
    #   9 gamma_m_decay  per-stage decay of the male transition rate
    #  10 pterm_m_base  base male maturation probability
    #  11 pterm_m_exp   maturation exponent
    #  12 s_female      female survival
    #  13 gamma_f_base  base female transition rate
    #  14 gamma_f_decay per-stage decay of the female transition rate
    #  15 pterm_f_base  base female maturation probability
    #  16 pterm_f_exp   maturation exponent
    #  17 fec_base      recruits per reproductive female
    #  18 fec_size_exp  size scaling of the fecundity term
    #  19 fec_size_ref  reference size for the fecundity term
    m6_idx = isempty(male_indices) ? 3 : first(male_indices)
    f6_idx = isempty(female_indices) ? 10 : first(female_indices)

    lp = leslie_params
    base_stage = Float64(lp.first_sex_specific_stage)

    """
        build_leslie_matrix(p) -> Matrix

    Assemble the S x S projection matrix from the 19-vector `p`. Recruitment is
    placed in the reproductive columns (M[1, idx] = fec_base * f_scale), so those
    columns sum to `sf + fec_base * f_scale`, which can exceed one.
    """
    function build_leslie_matrix(p::AbstractVector{<:Real})
        s1, gamma1, s2, gamma2, split = p[1], p[2], p[3], p[4], p[5]
        s_ml, s_ms = p[6], p[7]
        gmb, gmd, ptmb, ptme = p[8], p[9], p[10], p[11]
        sf, gfb, gfd, ptfb, ptfe = p[12], p[13], p[14], p[15], p[16]
        fec_base, fec_exp, fec_ref = p[17], p[18], p[19]

        M = zeros(Float64, S, S)

        # Pooled early stages
        M[2, 1] = s1 * gamma1
        M[1, 1] = s1 * (1.0 - gamma1)
        M[m6_idx, 2] = split * s2 * gamma2
        M[f6_idx, 2] = (1.0 - split) * s2 * gamma2
        M[2, 2] = s2 * (1.0 - gamma2)

        # Male stages
        for idx in male_indices
            st = stages[idx]
            is_term = (idx == last(male_indices))
            s_m = st.is_legal_male ? s_ml : s_ms
            gamma_m = is_term ? 0.0 :
                clamp(gmb - gmd * (st.stage - base_stage), 0.0, 1.0)
            p_term = (st.stage <= base_stage) ? 0.0 :
                clamp(ptmb * (st.stage - base_stage)^ptme, 0.0, 0.99)
            if is_term
                M[idx, idx] = s_m
            else
                nxt = idx + 1
                M[nxt, idx] = s_m * gamma_m * (1.0 - p_term)
                M[idx, idx] = s_m * (1.0 - gamma_m + gamma_m * p_term)
            end
        end

        # Female stages
        for idx in female_indices
            st = stages[idx]
            is_term = (idx == last(female_indices))
            gamma_f = is_term ? 0.0 :
                clamp(gfb - gfd * (st.stage - base_stage), 0.0, 1.0)
            p_term = (st.stage <= base_stage) ? 0.0 :
                clamp(ptfb * (st.stage - base_stage)^ptfe, 0.0, 0.99)
            if is_term
                M[idx, idx] = sf
            else
                nxt = idx + 1
                M[nxt, idx] = sf * gamma_f * (1.0 - p_term)
                M[idx, idx] = sf * (1.0 - gamma_f + gamma_f * p_term)
            end
        end

        # Recruitment from reproductive females into the first stage
        for idx in repro_indices
            st = stages[idx]
            f_scale = (fec_ref > 0.0) ? (st.size_mean / fec_ref)^fec_exp : 0.0
            M[1, idx] = fec_base * f_scale
        end

        return M
    end

    # ------------------------------------------------------------------
    # Objective
    # ------------------------------------------------------------------
    # Observed process error: the year-to-year transition the data actually
    # support. Fitting this rather than a single recursive trajectory avoids the
    # error compounding that makes recursive objectives unstable for short
    # series, while a light trajectory term keeps the projected dynamics honest.
    X = stage_matrix[:, 1:(T-1)]
    Y = stage_matrix[:, 2:T] .+ catch_matrix[:, 1:(T-1)]
    obs_scale = max(mean(abs, stage_matrix), 1e-6)

    function process_error(p::AbstractVector{<:Real})
        M = build_leslie_matrix(p)
        total = 0.0
        for t in 1:(T - 1)
            x = X[:, t]
            total_obs = max(sum(x), 1e-9)
            predicted = M * x
            # Compare on a relative scale so the fit is not dominated by the
            # stages that carry most of the biomass.
            total += sum(((predicted .- Y[:, t]) ./ (obs_scale * sqrt(total_obs))).^2)
        end
        return total
    end

    function trajectory_error(p::AbstractVector{<:Real})
        M = build_leslie_matrix(p)
        pred = zeros(Float64, S, T)
        pred[:, 1] = stage_matrix[:, 1]
        for t in 1:(T - 1)
            pred[:, t + 1] = max.(0.0, M * pred[:, t] .- catch_matrix[:, t])
        end
        return sum(((pred .- stage_matrix) ./ obs_scale) .^ 2)
    end

    # The process error dominates; the trajectory term regularizes toward
    # multi-year consistency without letting recursive noise drive the fit.
    objective(p) = process_error(p) +
                   lp.trajectory_error_weight * trajectory_error(p)

    # ------------------------------------------------------------------
    # Estimation
    # ------------------------------------------------------------------
    # Starting values come from the configured Leslie parameters so the fit
    # inherits documented, species-specific priors instead of arbitrary numbers.
    p0 = [
        lp.survival_stage1, lp.gamma_stage1,
        lp.survival_stage2, lp.gamma_stage2, lp.male_split_fraction,
        lp.survival_male_legal, lp.survival_male_sublegal,
        lp.gamma_male_base, lp.gamma_male_decay,
        lp.p_term_male_base, lp.p_term_male_exponent,
        lp.survival_female, lp.gamma_female_base, lp.gamma_female_decay,
        lp.p_term_female_base, lp.p_term_female_exponent,
        lp.fecundity_base, lp.fecundity_size_exponent, lp.fecundity_size_reference,
    ]

    lower = [
        1e-3, 1e-3,
        1e-3, 1e-3, 0.0,
        1e-3, 1e-3,
        1e-3, 0.0, 0.0, 0.1,
        1e-3, 1e-3, 0.0, 0.0, 0.1,
        0.0, 0.1, 1.0,
    ]
    upper = [
        1.0, 1.0,
        1.0, 1.0, 1.0,
        1.0, 1.0,
        1.0, 1.0, 1.0, 4.0,
        1.0, 1.0, 1.0, 1.0, 4.0,
        1e4, 6.0, 200.0,
    ]

    # Coordinate descent over biologically coherent blocks. Optimizing all 19
    # coefficients jointly is neither identifiable from a short series nor
    # tractable for a derivative-free method, but each block is small and uses
    # every year of data.
    blocks = [
        [1, 2, 3, 4, 5],                     # pooled early stages
        [6, 7, 8, 9, 10, 11],                # male transitions
        [12, 13, 14, 15, 16],                # female transitions
        [17, 18, 19],                        # fecundity
    ]
    block_bounds = [
        (lower[blocks[1]], upper[blocks[1]]),
        (lower[blocks[2]], upper[blocks[2]]),
        (lower[blocks[3]], upper[blocks[3]]),
        (lower[blocks[4]], upper[blocks[4]]),
    ]

    p_hat, obj_hat = optimize_blocks(objective, blocks, p0, block_bounds; passes = 4)
    A = build_leslie_matrix(p_hat)

    # Eigenvalue and Eigenvector Decomposition
    eig_right = eigen(A)
    eigenvalues = eig_right.values
    moduli = abs.(eigenvalues)
    max_mod_r = maximum(moduli)
    candidates_r = findall(m -> isapprox(m, max_mod_r; atol = 1e-4), moduli)
    best_cand_r = if length(candidates_r) == 1
        candidates_r[1]
    else
        scores_r = [abs(real(eig_right.vectors[1, k])) +
                    sum(abs.(real(eig_right.vectors[repro_indices, k]))) for k in candidates_r]
        candidates_r[argmax(scores_r)]
    end

    lambda_1 = real(eigenvalues[best_cand_r])
    lambda_1 = max(lambda_1, 1.0e-6)
    r_growth = log(lambda_1)

    # Right Eigenvector -> Stable Stage Distribution (SSD)
    w_raw = abs.(real.(eig_right.vectors[:, best_cand_r]))
    sum_w = sum(w_raw)
    stable_stage_dist = (sum_w > 0.0) ? (w_raw ./ sum_w) : fill(1.0 / S, S)

    # Left Eigenvector -> Reproductive Values (RV)
    eig_left = eigen(copy(A'))
    moduli_left = abs.(eig_left.values)
    max_mod_l = maximum(moduli_left)
    candidates_l = findall(m -> isapprox(m, max_mod_l; atol = 1e-4), moduli_left)
    best_cand_l = if length(candidates_l) == 1
        candidates_l[1]
    else
        scores_l = [abs(real(eig_left.vectors[1, k])) +
                    sum(abs.(real(eig_left.vectors[repro_indices, k]))) for k in candidates_l]
        candidates_l[argmax(scores_l)]
    end

    v_raw = abs.(real.(eig_left.vectors[:, best_cand_l]))
    ref_v = v_raw[1] > 1e-6 ? v_raw[1] : (maximum(v_raw) > 1e-6 ? maximum(v_raw) : 1.0)
    reproductive_vals = v_raw ./ ref_v

    # Damping Ratio: the recovery rate λ₁ / |λ₂| — how much faster the dominant
    # mode decays relative to the second. By dominance of λ₁ it is >= 1; when no
    # rival mode exists the dominant mode alone settles the perturbation, which
    # is the limit, not zero damping.
    sorted_moduli = sort(moduli, rev = true)
    lambda_2 = (length(sorted_moduli) >= 2) ? sorted_moduli[2] : 0.0
    damping_ratio = if lambda_2 > 1.0e-6
        lambda_1 / lambda_2
    else
        Inf
    end

    # Elasticity Matrix
    v_dot_w = dot(reproductive_vals, stable_stage_dist)
    v_dot_w = max(v_dot_w, 1.0e-6)
    elasticity_mat = zeros(Float64, S, S)
    for i in 1:S
        for j in 1:S
            elasticity_mat[i, j] = (A[i, j] / lambda_1) *
                                   (reproductive_vals[i] * stable_stage_dist[j]) / v_dot_w
        end
    end
    sum_e = sum(elasticity_mat)
    if sum_e > 0.0
        elasticity_mat ./= sum_e
    end

    # Dynamic Trajectory Projection
    predicted_stages = zeros(Float64, S, T)
    predicted_stages[:, 1] = stage_matrix[:, 1]

    for t in 1:(T-1)
        next_n = A * predicted_stages[:, t] .- catch_matrix[:, t]
        predicted_stages[:, t + 1] = max.(0.0, next_n)
    end

    legal_obs = zeros(Float64, T)
    legal_pred = zeros(Float64, T)
    biomass_obs = zeros(Float64, T)
    biomass_pred = zeros(Float64, T)

    for t in 1:T
        for idx in legal_indices
            st = stages[idx]
            wt_kg = st.mean_mass / 1000.0
            legal_obs[t] += stage_matrix[idx, t]
            legal_pred[t] += predicted_stages[idx, t]
            biomass_obs[t] += stage_matrix[idx, t] * wt_kg
            biomass_pred[t] += predicted_stages[idx, t] * wt_kg
        end
    end

    mean_obs = mean(legal_obs)
    ss_tot = sum((legal_obs .- mean_obs).^2)
    ss_res = sum((legal_obs .- legal_pred).^2)
    r2 = (ss_tot > 0.0) ? max(0.0, 1.0 - ss_res / ss_tot) : 0.0
    rmse = sqrt(ss_res / T)
    # 19 estimated coefficients; the penalty must reflect the parameters that
    # were actually fitted or AIC comparisons across models are meaningless.
    k_params = length(p_hat)
    aic = (ss_res > 0.0) ? (T * log(ss_res / T) + 2.0 * k_params) : 0.0

    return LeslieMatrixFit(
        stages,
        A,
        eigenvalues,
        lambda_1,
        r_growth,
        stable_stage_dist,
        reproductive_vals,
        damping_ratio,
        elasticity_mat,
        stage_matrix,
        predicted_stages,
        legal_obs,
        legal_pred,
        biomass_obs,
        biomass_pred,
        r2,
        rmse,
        aic,
        k_params,
        collect(Int, years)
    )
end

"""
    summarize_leslie_model(fit::LeslieMatrixFit)

Format an ASCII diagnostic report summarizing transition matrix estimation,
eigenvalues, stable stage distribution, reproductive values, and elasticity.

# Returns
`String` containing the formatted report.
"""
function summarize_leslie_model(fit::LeslieMatrixFit)
    buf = IOBuffer()
    println(buf, "="^85)
    println(buf, "    ORGANISM GENERALIZED LESLIE (STAGE-TRANSITION) DEMOGRAPHIC REPORT   ")
    println(buf, "="^85)
    println(buf, " Evaluated Years               : ", length(fit.years),
            " (Years ", first(fit.years), " to ", last(fit.years), ")")
    println(buf, " Discrete Life Stages          : ", length(fit.stages))
    println(buf, "-"^85)
    println(buf, " [EIGENVALUE & ASYMPTOTIC DEMOGRAPHIC METRICS]")
    println(buf, "   - Dominant Eigenvalue (λ₁): ", lpad(string(round(fit.dominant_eigenvalue, digits = 4)), 8),
            "  (Asymptotic Annual Population Multiplier)")
    println(buf, "   - Intrinsic Growth Rate (r): ", lpad(string(round(fit.intrinsic_growth_rate, digits = 4)), 8),
            " yr⁻¹  (r = ln(λ₁))")
    println(buf, "   - Asymptotic Trajectory   : ",
            fit.dominant_eigenvalue > 1.005 ? "GROWING (λ₁ > 1.0)" :
            (fit.dominant_eigenvalue < 0.995 ? "DECLINING (λ₁ < 1.0)" : "STATIONARY (λ₁ ≈ 1.0)"))
    println(buf, "   - Damping Ratio (ρ)       : ", lpad(string(round(fit.damping_ratio, digits = 3)), 8),
            "  (Rate of convergence to SSD)")
    println(buf, "   - Fishable Stock Fit R²   : ", lpad(string(round(fit.r2, digits = 3)), 8))
    println(buf, "   - Fishable Stock RMSE     : ", lpad(string(round(fit.rmse, digits = 2)), 8), " organisms")
    println(buf, "   - Model AIC Score         : ", lpad(string(round(fit.aic, digits = 2)), 8))
    println(buf, "-"^85)
    println(buf, " [STAGE STRUCTURE, STABLE DISTRIBUTION & REPRODUCTIVE VALUES]")
    println(buf, " Idx | Stage Name          | Size Mean | Mean Mass (g) | SSD (w₁) | Repro Val (v₁) | Legal | Repro")
    println(buf, "-----+---------------------+-----------+---------------+----------+----------------+-------+------")
    for st in fit.stages
        i = st.index
        w_str = lpad(string(round(fit.stable_stage_distribution[i] * 100.0, digits = 2)) * "%", 8)
        v_str = lpad(string(round(fit.reproductive_values[i], digits = 2)), 14)
        sz_str = lpad(string(round(st.size_mean, digits = 1)), 9)
        mass_str = lpad(string(round(st.mean_mass, digits = 1)), 13)
        leg_str = st.is_legal_male ? " YES " : "  -  "
        rep_str = st.is_reproductive ? " YES " : "  -  "
        println(buf, "  ", lpad(string(i), 2), " | ",
                rpad(st.name, 19), " | ",
                sz_str, " | ",
                mass_str, " | ",
                w_str, " | ",
                v_str, " | ",
                leg_str, " | ",
                rep_str)
    end
    println(buf, "="^85)
    return String(take!(buf))
end

"""
    compare_macro_models(annual_data, leslie_fit; lag=1)

Compare legal fishable stock biomass dynamics across three macro-ecological modeling
paradigms: Schaefer surplus production, Deriso-Schnute delay-difference, and
generalized Leslie stage transition matrix.

# Arguments
- `annual_data`: `DataFrame` or file path with annual simulation metrics.
- `leslie_fit::LeslieMatrixFit`: Fitted generalized Leslie model.
- `lag::Int`: Delay-difference recruitment lag in years.

# Returns
`MacroModelComparison` containing comparative metrics, plus `label_*` legend
entries that state each model's key estimated parameters *with units*.

# Note on units
The three fits are performed in **number**, not biomass:
`fit_population_dynamics` passes `total_numbers` / `legal_numbers` and
`catch_total` / `catch_legal` to `fit_schaefer` and `fit_delay_difference`, and
`fit_generalized_leslie_model` works on a per-stage count matrix. So `K` is a
carrying capacity in individuals, `r` and `M` are annual rates, and `MSY` is
individuals per year.

The `biomass_*_kg` fields are a post-hoc rescale of those predicted counts by a
single pooled mean legal mass (`mean_legal_wt_kg`), applied identically to the
observed series. The biomass curves are therefore proportional to the number
curves: the kg axis is a presentation choice and adds no information, which is
why the legend labels carry number units beside it.
"""
function compare_macro_models(
    annual_data,
    leslie_fit::LeslieMatrixFit;
    lag::Int = 1
)
    fits = fit_population_dynamics(annual_data; lag = lag)
    years = leslie_fit.years
    T = length(years)

    # Fall back to the configured allometric mass of a mean-size legal male
    # rather than a bare literal, so the number conversions use are traceable.
    mean_legal_wt_kg = begin
        leg_stages = filter(s -> s.is_legal_male, leslie_fit.stages)
        if !isempty(leg_stages)
            mean([s.mean_mass for s in leg_stages]) / 1000.0
        else
            sp = SpeciesParams()
            calculate_mass(sp, 100.0, :male; mat = 1) / 1000.0
        end
    end

    b_obs = leslie_fit.legal_biomass_obs_kg
    b_leslie = leslie_fit.legal_biomass_pred_kg

    # Schaefer trajectory for fishable stock
    sch_fit = fits.fishable_stock.schaefer
    n_sch = sch_fit.predicted
    if length(n_sch) < T
        n_sch = vcat(n_sch, fill(last(n_sch), T - length(n_sch)))
    elseif length(n_sch) > T
        n_sch = n_sch[1:T]
    end
    b_sch = [n * mean_legal_wt_kg for n in n_sch]

    # Delay-Difference trajectory for fishable stock
    dd_fit = fits.fishable_stock.delay_difference
    n_dd = dd_fit.predicted
    if length(n_dd) < T
        n_dd = vcat(n_dd, fill(last(n_dd), T - length(n_dd)))
    elseif length(n_dd) > T
        n_dd = n_dd[1:T]
    end
    b_dd = [n * mean_legal_wt_kg for n in n_dd]

    # Compute variability metrics
    mu_obs = mean(b_obs)
    sd_obs = (T > 1) ? std(b_obs) : 0.0
    cv_obs = (mu_obs > 0.0) ? (sd_obs / mu_obs) : 0.0

    mu_sch = mean(b_sch)
    sd_sch = (T > 1) ? std(b_sch) : 0.0
    cv_sch = (mu_sch > 0.0) ? (sd_sch / mu_sch) : 0.0

    mu_dd = mean(b_dd)
    sd_dd = (T > 1) ? std(b_dd) : 0.0
    cv_dd = (mu_dd > 0.0) ? (sd_dd / mu_dd) : 0.0

    mu_leslie = mean(b_leslie)
    sd_les = (T > 1) ? std(b_leslie) : 0.0
    cv_les = (mu_leslie > 0.0) ? (sd_les / mu_leslie) : 0.0

    delta_obs = (T >= 2) ? [b_obs[t + 1] - b_obs[t] for t in 1:(T - 1)] : [0.0]
    delta_sch = (T >= 2) ? [b_sch[t + 1] - b_sch[t] for t in 1:(T - 1)] : [0.0]
    delta_dd = (T >= 2) ? [b_dd[t + 1] - b_dd[t] for t in 1:(T - 1)] : [0.0]
    delta_les = (T >= 2) ? [b_leslie[t + 1] - b_leslie[t] for t in 1:(T - 1)] : [0.0]

    var_delta_obs = (length(delta_obs) > 1) ? var(delta_obs) : 0.0
    var_delta_sch = (length(delta_sch) > 1) ? var(delta_sch) : 0.0
    var_delta_dd = (length(delta_dd) > 1) ? var(delta_dd) : 0.0
    var_delta_les = (length(delta_les) > 1) ? var(delta_les) : 0.0

    ss_tot = sum((b_obs .- mu_obs).^2)

    ss_res_sch = sum((b_obs .- b_sch).^2)
    r2_sch = (ss_tot > 0.0) ? max(0.0, 1.0 - ss_res_sch / ss_tot) : 0.0
    rmse_sch = sqrt(ss_res_sch / T)
    aic_sch = (ss_res_sch > 0.0) ? (T * log(ss_res_sch / T) + 2.0 * 2) : 0.0

    ss_res_dd = sum((b_obs .- b_dd).^2)
    r2_dd = (ss_tot > 0.0) ? max(0.0, 1.0 - ss_res_dd / ss_tot) : 0.0
    rmse_dd = sqrt(ss_res_dd / T)
    aic_dd = (ss_res_dd > 0.0) ? (T * log(ss_res_dd / T) + 2.0 * 3) : 0.0

    ss_res_les = sum((b_obs .- b_leslie).^2)
    r2_les = (ss_tot > 0.0) ? max(0.0, 1.0 - ss_res_les / ss_tot) : 0.0
    rmse_les = sqrt(ss_res_les / T)
    # The Leslie penalty must be the number of coefficients the fit estimated. It
    # used to be the literal 4, which understated it by 15 parameters and made the
    # most flexible of the three models look favoured by AIC for having fitted less.
    aic_les = (ss_res_les > 0.0) ?
              (T * log(ss_res_les / T) + 2.0 * leslie_fit.n_free_parameters) : 0.0

    aics = Dict(:schaefer => aic_sch, :delay_difference => aic_dd, :generalized_leslie => aic_les)
    preferred = argmin(aics)

    # Legend entries carrying the key estimated parameters, formatted to three
    # significant figures so a run whose estimates barely move does not produce a
    # legend that changes on every re-fit.
    #
    # The fits themselves are in NUMBER: `fit_population_dynamics` passes
    # `total_numbers` / `legal_numbers` and `catch_total` / `catch_legal`, so K is
    # a carrying capacity in individuals and MSY is individuals per year. The
    # biomass series are a post-hoc rescale of the predicted numbers by a single
    # pooled mean legal mass, applied identically to the observed series — so the
    # biomass curves are proportional to the number curves and carry no extra
    # information. The labels below state the units, because the panel's y-axis is
    # in kg and a bare "K=..." beside it would be read as a biomass.
    g(x) = @sprintf("%.3g", x)
    label_observed = "Stage-mean legal biomass (model basis)"
    label_schaefer = sch_fit.is_fitted ?
        "Schaefer: K=$(g(sch_fit.K)) ind, r=$(g(sch_fit.r))/yr, MSY=$(g(sch_fit.MSY)) ind/yr" :
        "Schaefer (not fitted)"
    label_delay_diff = dd_fit.is_fitted ?
        "Delay-Diff: s=$(g(dd_fit.s)), M=$(g(dd_fit.M))/yr, α=$(g(dd_fit.alpha))" :
        "Delay-Diff (not fitted)"
    label_leslie = "Leslie: λ=$(g(leslie_fit.dominant_eigenvalue)), r=$(g(leslie_fit.intrinsic_growth_rate))/yr"

    return MacroModelComparison(
        years,
        b_obs,
        b_sch,
        b_dd,
        b_leslie,
        cv_obs,
        cv_sch,
        cv_dd,
        cv_les,
        sd_obs,
        sd_sch,
        sd_dd,
        sd_les,
        var_delta_obs,
        var_delta_sch,
        var_delta_dd,
        var_delta_les,
        r2_sch,
        r2_dd,
        r2_les,
        rmse_sch,
        rmse_dd,
        rmse_les,
        aic_sch,
        aic_dd,
        aic_les,
        preferred,
        label_observed,
        label_schaefer,
        label_delay_diff,
        label_leslie,
        leslie_fit.legal_abundance_obs,
        n_sch,
        n_dd,
        leslie_fit.legal_abundance_pred,
        mean_legal_wt_kg
    )

end

"""
    summarize_macro_comparison(comp::MacroModelComparison)

Format an ASCII summary table comparing legal fishable biomass variations, variability,
and goodness of fit across Schaefer, Delay-Difference, and Generalized Leslie models.

# Returns
`String` containing the comparative report.
"""
function summarize_macro_comparison(comp::MacroModelComparison)
    buf = IOBuffer()
    println(buf, "="^85)
    println(buf, "    THREE-WAY MACRO-ECOLOGICAL MODEL COMPARISON: FISHABLE COMPONENT      ")
    println(buf, "="^85)
    println(buf, " Simulation Horizon (Years)    : ", length(comp.years))
    println(buf, " Preferred Model by AIC        : ", uppercase(string(comp.preferred_model)))
    println(buf, "-"^85)
    println(buf, " Metric                      | Observed   | Schaefer   | Delay-Diff | Leslie Matrix")
    println(buf, "-----------------------------+------------+------------+------------+--------------")
    println(buf, " Mean Biomass (kg)           | ",
            lpad(string(round(mean(comp.biomass_obs_kg), digits = 2)), 10), " | ",
            lpad(string(round(mean(comp.biomass_schaefer_kg), digits = 2)), 10), " | ",
            lpad(string(round(mean(comp.biomass_delay_diff_kg), digits = 2)), 10), " | ",
            lpad(string(round(mean(comp.biomass_leslie_kg), digits = 2)), 12))
    println(buf, " Standard Deviation (kg)     | ",
            lpad(string(round(comp.sd_obs, digits = 2)), 10), " | ",
            lpad(string(round(comp.sd_schaefer, digits = 2)), 10), " | ",
            lpad(string(round(comp.sd_delay_diff, digits = 2)), 10), " | ",
            lpad(string(round(comp.sd_leslie, digits = 2)), 12))
    println(buf, " Coeff of Variation (CV)     | ",
            lpad(string(round(comp.cv_obs, digits = 3)), 10), " | ",
            lpad(string(round(comp.cv_schaefer, digits = 3)), 10), " | ",
            lpad(string(round(comp.cv_delay_diff, digits = 3)), 10), " | ",
            lpad(string(round(comp.cv_leslie, digits = 3)), 12))
    println(buf, " Interannual Step Var Var(ΔB)| ",
            lpad(string(round(comp.var_delta_obs, digits = 3)), 10), " | ",
            lpad(string(round(comp.var_delta_schaefer, digits = 3)), 10), " | ",
            lpad(string(round(comp.var_delta_delay_diff, digits = 3)), 10), " | ",
            lpad(string(round(comp.var_delta_leslie, digits = 3)), 12))
    println(buf, " Goodness of Fit R²          |    N/A     | ",
            lpad(string(round(comp.r2_schaefer, digits = 3)), 10), " | ",
            lpad(string(round(comp.r2_delay_diff, digits = 3)), 10), " | ",
            lpad(string(round(comp.r2_leslie, digits = 3)), 12))
    println(buf, " RMSE (kg)                   |    N/A     | ",
            lpad(string(round(comp.rmse_schaefer, digits = 2)), 10), " | ",
            lpad(string(round(comp.rmse_delay_diff, digits = 2)), 10), " | ",
            lpad(string(round(comp.rmse_leslie, digits = 2)), 12))
    println(buf, " AIC Score                   |    N/A     | ",
            lpad(string(round(comp.aic_schaefer, digits = 2)), 10), " | ",
            lpad(string(round(comp.aic_delay_diff, digits = 2)), 10), " | ",
            lpad(string(round(comp.aic_leslie, digits = 2)), 12))
    println(buf, "="^85)
    return String(take!(buf))
end

# ==============================================================================
# Simulation Multi-Attribute Criteria Evaluation (Orchestrator Support)
# ==============================================================================

"""
    evaluate_population_criteria(model, agent_df;   
                                min_population = nothing,
                                max_population = nothing,
                                max_size_drift::Float64 = 0.20,
                                max_maturity_rmse::Float64 = 0.35,
                                max_growth_rmse::Float64 = 15.0,
                                window_steps::Int = 10)

Evaluate a completed simulation run against multi-attribute biological and demographic
criteria to support systematic parameter orchestration and automated model calibration.

# Evaluated Criteria:
1. **No Extinction (`is_persistent`)**: Living population ``N(t) \\ge N_{\\min}``.
   The default floor is `CriteriaParams.min_population` (1, i.e. "not extinct").
   This is deliberately *not* derived from the carrying capacity: the population
   regulates around a fraction of K, so a K-derived floor reported healthy
   self-regulated runs as extinct. The bound and the model were both a function
   of the same K, so the criterion was self-referential.
2. **No Population Explosion (`is_bounded`)**: Living population
   ``N(t) \\le N_{\\max}``. The default ceiling is
   `CriteriaParams.max_population_multiple` times the carrying capacity. This one
   legitimately refers to K — "did not explode past the scale it was configured
   for" is a statement about K — and a multiple rather than K itself because a
   transient overshoot is normal. `peak_population` in the result reports the
   observed maximum so overshoot is visible rather than implied.
3. **Steady Size Structure (`is_size_steady`)**: Relative drift in mean carapace width over
   the final evaluation window does not exceed `max_size_drift`.
4. **Maturity Ogive Fidelity (`is_maturity_realistic`)**: Empirical cross-sectional
   maturity schedule matches the cumulative theoretical curve within
   `max_maturity_rmse`. The empirical ogive estimates the probability of having
   *ever* matured, so it is compared against the cumulative curve over the stages
   an individual of that size has passed, not against the per-ecdysis probability.
5. **Growth Schedule Fidelity (`is_growth_realistic`)**: Observed mean carapace width per
   stage matches reference empirical medians from `growth_schedule()` within `max_growth_rmse`.

# Arguments
- `model`: Agent-based model instance after simulation.
- `agent_df::DataFrame`: Time-series table collected during simulation.
- `min_population::Union{Nothing, Int}`: Minimum living organism threshold.
  `nothing` uses `model.params.criteria.min_population`.
- `max_population::Union{Nothing, Int}`: Maximum living organism ceiling.
  `nothing` uses `max_population_multiple * benthic_carrying_capacity`.
- `max_size_drift::Float64`: Maximum allowable fractional shift in mean size over recent steps.
- `max_maturity_rmse::Float64`: Maximum allowable RMSE against the cumulative maturity curve.
- `max_growth_rmse::Float64`: Maximum allowable RMSE against empirical stage size schedule (mm).
- `window_steps::Int`: Number of recent time steps used to assess size stability.

# Returns
`NamedTuple` with detailed diagnostic metrics, component pass/fail booleans,
composite loss score, and `passed_all::Bool`.
"""
function evaluate_population_criteria(
    model,
    agent_df::DataFrame;
    min_population::Union{Nothing, Int} = nothing,
    max_population::Union{Nothing, Int} = nothing,
    max_size_drift::Union{Nothing, Float64} = nothing,
    max_maturity_rmse::Union{Nothing, Float64} = nothing,
    max_growth_rmse::Union{Nothing, Float64} = nothing,
    window_steps::Union{Nothing, Int} = nothing,
    maturity_ogive_min_count::Union{Nothing, Int} = nothing
)
    # `params` lives in the model's abm properties, not as a struct field, so
    # neither `hasfield` nor `hasproperty` finds it. And `IBMParameters` forwards
    # unknown field reads to its nested structs via `getproperty` without
    # extending `propertynames`, so `hasproperty` is also false for
    # `benthic_carrying_capacity`. Both facts previously sent this code down its
    # fallback branch, which silently substituted a hardcoded carrying capacity
    # for the configured one.
    props = try
        abmproperties(model)
    catch
        nothing
    end
    p = (props !== nothing && haskey(props, :params)) ? props[:params] : nothing
    carrying_capacity = if p !== nothing && hasfield(typeof(p), :environment)
        Float64(benthic_carrying_capacity(model))
    else
        300.0
    end
    crit_cfg = if p !== nothing && hasfield(typeof(p), :criteria)
        getfield(p, :criteria)
    else
        CriteriaParams()
    end

    # Thresholds, windows and weights all come from [criteria] unless the caller
    # overrides them. They were literals, so tuning the composite loss required
    # editing the source.
    drift_limit = max_size_drift === nothing ? crit_cfg.max_size_drift : max_size_drift
    maturity_limit = max_maturity_rmse === nothing ? crit_cfg.max_maturity_rmse :
                     max_maturity_rmse
    growth_limit = max_growth_rmse === nothing ? crit_cfg.max_growth_rmse :
                   max_growth_rmse
    size_window = window_steps === nothing ? crit_cfg.window_steps : window_steps
    ogive_min_count = maturity_ogive_min_count === nothing ?
                      crit_cfg.maturity_ogive_min_count : maturity_ogive_min_count

    # Floor is an absolute count, independent of K: the criterion asks whether the
    # run went extinct. Ceiling is a multiple of K, because "did not explode past
    # the scale it was configured for" is a statement about K.
    n_min = (min_population !== nothing) ? min_population : crit_cfg.min_population
    n_max = (max_population !== nothing) ? max_population :
            round(Int, crit_cfg.max_population_multiple * carrying_capacity)

    # 1. Population bounds
    living_organisms = collect(allagents(model))
    n_living = length(living_organisms)

    # Observed peak, so a transient overshoot is reported rather than hidden
    # behind a pass/fail on the final value alone.
    peak_population = n_living
    if nrow(agent_df) > 0
        for candidate in (:length_stage, :count_stage, :total_organisms, :total_numbers)
            if candidate in propertynames(agent_df)
                peak_population = max(peak_population, round(Int, maximum(agent_df[!, candidate])))
                break
            end
        end
    end

    # Persistence is a statement about the surviving population, so it reads the
    # final count. Boundedness is a statement about the run, so it reads the peak:
    # a population that exploded past the ceiling and then collapsed was not
    # bounded, and judging it on the final value alone would call it one.
    is_persistent = n_living >= n_min
    is_bounded = peak_population <= n_max

    if n_living == 0
        return (
            passed_all = false,
            is_persistent = false,
            is_bounded = true,
            is_size_steady = false,
            is_maturity_realistic = false,
            is_growth_realistic = false,
            n_living = 0,
            peak_population = peak_population,
            n_min = n_min,
            n_max = n_max,
            size_drift = 1.0,
            maturity_rmse = 1.0,
            # Reported as a value, not as a verdict: a run with no survivors has
            # no growth error to measure, and this must stay strictly above
            # `crit_cfg.max_growth_rmse` so the growth criterion reads false.
            growth_rmse = growth_limit,
            # The extinction penalty dominates the empty-population loss, with the
            # size-drift and maturity terms at their saturated values and nothing for
            # growth. Every term here is a term the populated path can also
            # contribute, so the two scores are on the same scale.
            composite_score = crit_cfg.extinction_penalty +
                              crit_cfg.size_drift_weight +
                              crit_cfg.maturity_rmse_weight,
            # Same field name as the populated path below; this one used to report
            # `mean_cw` while the other reported `mean_size`, so the two returns
            # did not have the same shape.
            mean_size = 0.0,
            stage_counts = Dict{Int, Int}()
        )
    end

    # 2. Steady size structure (drift over recent steps)
    # `safe_mean_size` is the column `default_agent_observations` produces for
    # `(:size, safe_mean)`; `mean_size` is kept as a fallback for callers that
    # rename it. The previous spelling, `size_safe_mean`, matched neither, so the
    # drift was always zero and this criterion always passed.
    size_col = nothing
    for candidate in [:safe_mean_size, :mean_size]
        if candidate in propertynames(agent_df)
            size_col = candidate
            break
        end
    end

    size_drift = 0.0
    if size_col !== nothing && nrow(agent_df) >= 2
        w = min(size_window, nrow(agent_df))
        recent_sizes = agent_df[(end - w + 1):end, size_col]
        mean_recent = mean(recent_sizes)
        if mean_recent > 0.0
            size_drift = abs(recent_sizes[end] - recent_sizes[1]) / mean_recent
        end
    end
    is_size_steady = size_drift <= drift_limit

    # 3. Maturity ogive fidelity.
    #    The empirical curve is cross-sectional (has ever matured) and `maturity`
    #    is a per-ecdysis probability, so they are compared against the cumulative
    #    curve over the stages an individual of that size has already passed, not
    #    against the raw per-ecdysis probability. Bins with a handful of
    #    individuals are excluded because their proportions are noise.
    size_bins = crit_cfg.ogive_bin_start:crit_cfg.ogive_bin_step:crit_cfg.ogive_bin_stop
    om = compute_empirical_ogive(model, male, size_bins; min_count = ogive_min_count)
    of = compute_empirical_ogive(model, female, size_bins; min_count = ogive_min_count)

    beh = p !== nothing ? SpeciesBehaviorImpl(p.species) : SpeciesBehaviorImpl()
    model_stages = build_stages(beh)
    maturity_sq_errors = Float64[]
    append!(maturity_sq_errors, maturity_ogive_residuals(om, male; stages = model_stages))
    append!(maturity_sq_errors, maturity_ogive_residuals(of, female; stages = model_stages))

    maturity_rmse = isempty(maturity_sq_errors) ? 0.0 : sqrt(mean(maturity_sq_errors))
    is_maturity_realistic = maturity_rmse <= maturity_limit

    # 4. Growth schedule fidelity
    ref_schedule = p !== nothing ? growth_schedule(beh; params = p) : growth_schedule(beh)
    stage_obs_m = Dict{Int, Vector{Float64}}()
    stage_obs_f = Dict{Int, Vector{Float64}}()
    stage_counts = Dict{Int, Int}()

    for org in living_organisms
        stg = org.stage
        stage_counts[stg] = get(stage_counts, stg, 0) + 1
        if org.sex == male
            if !haskey(stage_obs_m, stg)
                stage_obs_m[stg] = Float64[]
            end
            push!(stage_obs_m[stg], org.size)
        else
            if !haskey(stage_obs_f, stg)
                stage_obs_f[stg] = Float64[]
            end
            push!(stage_obs_f[stg], org.size)
        end
    end

    growth_sq_errors = Float64[]
    for (stg, sizes) in stage_obs_m
        if 1 <= stg <= nrow(ref_schedule)
            ref_med = ref_schedule.size_male_med[stg]
            push!(growth_sq_errors, (mean(sizes) - ref_med)^2)
        end
    end
    for (stg, sizes) in stage_obs_f
        if 1 <= stg <= nrow(ref_schedule)
            ref_med = ref_schedule.size_female_med[stg]
            push!(growth_sq_errors, (mean(sizes) - ref_med)^2)
        end
    end

    growth_rmse = isempty(growth_sq_errors) ? 0.0 : sqrt(mean(growth_sq_errors))
    is_growth_realistic = growth_rmse <= growth_limit

    # 5. Composite criteria status and loss
    passed_all = is_persistent && is_bounded && is_size_steady &&
                 is_maturity_realistic && is_growth_realistic

    composite_score = (is_persistent ? 0.0 : crit_cfg.extinction_penalty) +
                      (is_bounded ? 0.0 : crit_cfg.explosion_penalty) +
                      crit_cfg.size_drift_weight * size_drift +
                      crit_cfg.maturity_rmse_weight * maturity_rmse +
                      crit_cfg.growth_rmse_weight * growth_rmse

    mean_size_all = mean([org.size for org in living_organisms])

    return (
        passed_all = passed_all,
        is_persistent = is_persistent,
        is_bounded = is_bounded,
        is_size_steady = is_size_steady,
        is_maturity_realistic = is_maturity_realistic,
        is_growth_realistic = is_growth_realistic,
        n_living = n_living,
        peak_population = peak_population,
        n_min = n_min,
        n_max = n_max,
        size_drift = size_drift,
        maturity_rmse = maturity_rmse,
        growth_rmse = growth_rmse,
        composite_score = composite_score,
        mean_size = mean_size_all,
        stage_counts = stage_counts
    )
end

