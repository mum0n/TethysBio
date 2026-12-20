# -----------------------------------------------------------------------------
# Empirical Biological Model Calibration, KDE, and Trait Sampling
# -----------------------------------------------------------------------------

"""
    gaussian_kde(data; eval_points=nothing, bandwidth=nothing)

Compute 1D Gaussian Kernel Density Estimation (KDE) for numerical vector `data`.

# Mathematical Formulation
```math
\\hat{f}(x) = \\frac{1}{n h} \\sum_{i=1}^n \\frac{1}{\\sqrt{2\\pi}} \\exp\\left(-\\frac{(x - X_i)^2}{2 h^2}\\right)
```

Bandwidth ``h`` defaults to Silverman's rule of thumb:
```math
h = 1.06 \\cdot \\min\\left(\\hat{\\sigma}, \\frac{\\text{IQR}}{1.34}\\right) \\cdot n^{-1/5}
```
with safety bounds preventing zero bandwidth when variance is tiny.

# Arguments
- `data::AbstractVector{<:Real}`: Sample data observations.
- `eval_points`: Evaluation coordinates (defaults to 200 points spanning [min - 3h, max + 3h]).
- `bandwidth`: Optional manual smoothing parameter h.

# Returns
Tuple `(grid, density)`:
- `grid::Vector{Float64}`: Abscissa coordinates.
- `density::Vector{Float64}`: Evaluated probability density values.
"""
function gaussian_kde(
    data::AbstractVector{<:Real};
    eval_points = nothing,
    bandwidth = nothing
)
    n = length(data)
    if n == 0
        return (Float64[], Float64[])
    end
    x_clean = Float64.(data)
    s_dev = (n > 1) ? std(x_clean) : 1.0
    h = if bandwidth !== nothing
        Float64(bandwidth)
    else
        iqr_val = (n >= 4) ? (quantile(x_clean, 0.75) - quantile(x_clean, 0.25)) / 1.34 : s_dev
        spread = (iqr_val > 0.0 && iqr_val < s_dev) ? iqr_val : s_dev
        1.06 * max(spread, 0.5) * (n^(-0.20))
    end
    h = max(h, 0.1)
    grid = if eval_points !== nothing
        collect(Float64, eval_points)
    else
        x_min = minimum(x_clean) - 3.0 * h
        x_max = maximum(x_clean) + 3.0 * h
        range(x_min, x_max, length = 200) |> collect
    end
    inv_h = 1.0 / h
    inv_norm = 1.0 / (sqrt(2.0 * π) * n * h)
    density = zeros(Float64, length(grid))
    for (k, x) in enumerate(grid)
        sum_k = 0.0
        for xi in x_clean
            u = (x - xi) * inv_h
            sum_k += exp(-0.5 * u * u)
        end
        density[k] = sum_k * inv_norm
    end
    return (grid, density)
end

"""
    derive_stage_proportions_kde(sizes, sexes=nothing; stages=build_stages())

Derive the proportion and count of individuals in each discrete stage from
continuous size observations. Sizes are assigned to stages by interval
membership (not by kernel density estimation, despite the name).
"""
function derive_stage_proportions_kde(
    sizes::AbstractVector{<:Real},
    sexes = nothing;
    stages::Vector{StageDefinition} = build_stages(),
    rng::AbstractRNG = Random.default_rng()
)
    n_orgs = length(sizes)
    n_stages = length(stages)
    counts = zeros(Float64, n_stages)
    if n_orgs == 0
        return (counts, zeros(Float64, n_stages))
    end
    # The pooled-sex blocks come first, so the sizes below which sexes cannot be
    # distinguished are the upper edge of the last pooled block and the lower edge
    # of the first sex-specific one. They used to be the literals 22.0 and 14.5,
    # which is the same pair of numbers but stated twice: editing the stage table
    # moved the threshold without moving this code.
    pooled = filter(st -> st.sex === undifferentiated, stages)
    sexed = filter(st -> st.sex !== undifferentiated, stages)
    pooled_upper = isempty(pooled) ? 0.0 : last(last(pooled).size_range)
    sexed_lower = isempty(sexed) ? Inf : first(first(sexed).size_range)
    # Largest stage per sex in the table, used as the upper catch-all for sizes beyond it.
    terminal_stage = isempty(stages) ? 0 : maximum(st.stage for st in stages)
    terminal_male = isempty(stages) ? 0 :
        maximum((st.stage for st in stages if st.sex === male); init = terminal_stage)
    terminal_female = isempty(stages) ? 0 :
        maximum((st.stage for st in stages if st.sex === female); init = terminal_stage)
    unknown_sex_fraction = 0.50

    has_sex = (sexes !== nothing && length(sexes) == n_orgs)
    for i in 1:n_orgs
        sz = Float64(sizes[i])
        if sz <= 0.0
            continue
        end
        if sz < sexed_lower
            # Too small to sex: assign to a pooled block by range, falling back to
            # the nearest pooled mean when the size sits outside every block.
            if !isempty(pooled)
                block = findfirst(st -> first(st.size_range) <= sz < last(st.size_range), pooled)
                if block === nothing
                    block = argmin([abs(sz - st.size_mean) for st in pooled])
                end
                counts[pooled[block].index] += 1.0
            end
        else
            is_fem = if has_sex
                sx = sexes[i]
                (sx == 1 || sx == :female || Symbol(sx) == :female)
            else
                rand(rng) < unknown_sex_fraction
            end
            target_sex = is_fem ? female : male
            term_stage_sex = is_fem ? terminal_female : terminal_male
            matched = false
            for st in stages
                if st.sex === target_sex
                    b_min, b_max = st.size_range
                    if b_min <= sz < b_max || (sz >= b_min && st.stage == term_stage_sex)
                        counts[st.index] += 1.0
                        matched = true
                        break
                    end
                end
            end
            if !matched
                candidates = filter(s -> s.sex === target_sex, stages)
                if !isempty(candidates)
                    dists = [abs(sz - s.size_mean) for s in candidates]
                    best_st = candidates[argmin(dists)]
                    counts[best_st.index] += 1.0
                end
            end
        end
    end
    total = sum(counts)
    proportions = (total > 0.0) ? (counts ./ total) : zeros(Float64, n_stages)
    return (counts, proportions)
end

"""
    _fit_ols(x::Vector{Float64}, y::Vector{Float64})

Internal linear regression helper computing intercept, slope, residual standard
error, and coefficient of determination R².
"""
function _fit_ols(x::Vector{Float64}, y::Vector{Float64})
    n = length(x)
    x_bar = mean(x)
    y_bar = mean(y)
    ss_xx = sum((x .- x_bar).^2)
    ss_xy = sum((x .- x_bar) .* (y .- y_bar))
    slope = (ss_xx > 1e-12) ? (ss_xy / ss_xx) : 0.0
    intercept = y_bar - slope * x_bar
    residuals = y .- (intercept .+ slope .* x)
    ss_res = sum(residuals.^2)
    ss_tot = sum((y .- y_bar).^2)
    r2 = (ss_tot > 1e-12) ? max(0.0, 1.0 - ss_res / ss_tot) : 0.0
    sigma = (n > 2) ? sqrt(ss_res / (n - 2)) : std(residuals)
    return (intercept, slope, sigma, r2)
end

"""
    _fit_irls_logistic(cw_vec::Vector{Float64}, temp_vec::Vector{Float64}, y_vec::Vector{Float64})

Internal iteratively reweighted least squares (IRLS) logistic regression for
maturity ogive estimation with thermal sensitivity.
"""
function _fit_irls_logistic(
    cw_vec::Vector{Float64},
    temp_vec::Vector{Float64},
    y_vec::Vector{Float64};
    temp_reference::Float64 = 4.0
)
    n = length(y_vec)
    # Below this the temperature term is not identified and dropping it is more
    # stable than fitting a coefficient on noise.
    temp_variability_threshold::Float64 = 0.1
    has_temp_var = std(temp_vec) > temp_variability_threshold
    # Temperature enters centred on its reference, so the intercept means
    # maturity at that reference rather than at zero degrees. The reference is a
    # species parameter (`maturity_temp_reference`); it was the literal 4.0 here,
    # stated a second time.
    X = has_temp_var ?
        hcat(ones(n), log.(cw_vec), temp_vec .- temp_reference) :
        hcat(ones(n), log.(cw_vec))
    p_dim = size(X, 2)
    theta = zeros(p_dim)
    # Starting values: a size far above the smallest observed, with a moderate
    # slope, so the first iteration lands near a low, flat probability.
    theta[1] = -20.0
    theta[2] = 5.0
    if p_dim == 3
        theta[3] = -0.05
    end
    max_iterations = 30
    weight_floor = 1e-6
    ridge = 1e-4
    tolerance = 1e-5
    damping = 0.5
    for _ in 1:max_iterations
        eta = X * theta
        mu = _logistic_safe.(eta)
        w = max.(mu .* (1.0 .- mu), weight_floor)
        z = eta .+ (y_vec .- mu) ./ w
        H = (X' .* w') * X + ridge * I
        g = (X' .* w') * z
        theta_next = H \ g
        if norm(theta_next - theta) < tolerance
            theta = theta_next
            break
        end
        theta = damping .* theta .+ damping .* theta_next
    end
    slope = theta[2]
    l50 = exp(-theta[1] / slope)
    temp_coef = (p_dim == 3) ? theta[3] : -0.05
    mean_y = mean(y_vec)
    p_mean = min(max(mean_y, 1e-6), 1.0 - 1e-6)
    ll_null = sum(y_vec .* log(p_mean) .+ (1.0 .- y_vec) .* log(1.0 - p_mean))
    p_pred = min.(max.(_logistic_safe.(X * theta), 1e-6), 1.0 - 1e-6)
    ll_fit = sum(y_vec .* log.(p_pred) .+ (1.0 .- y_vec) .* log.(1.0 .- p_pred))
    pseudo_r2 = (abs(ll_null) > 1e-6) ? max(0.0, 1.0 - ll_fit / ll_null) : 0.0
    return (l50, slope, temp_coef, pseudo_r2)
end

"""
    generate_mock_survey_data(; n_samples=500, rng=Random.default_rng(), behavior=default_species_behavior())

Generate a synthetic research survey `DataFrame` representing observational
field records for model calibration.
"""
function generate_mock_survey_data(;
    n_samples::Int = 500,
    rng::AbstractRNG = Random.default_rng(),
    behavior::SpeciesBehavior = default_species_behavior()
)
    sizes = zeros(Float64, n_samples)
    sexes = zeros(Int, n_samples)
    mats = zeros(Int, n_samples)
    masses = zeros(Float64, n_samples)
    temps = zeros(Float64, n_samples)
    fecs = zeros(Float64, n_samples)
    stages_arr = zeros(Int, n_samples)
    shell_ages = zeros(Float64, n_samples)
    stage_weights = [0.18, 0.16, 0.15, 0.14, 0.12, 0.10, 0.08, 0.05, 0.02]
    stage_choices = 4:12
    for i in 1:n_samples
        cum_r = rand(rng)
        acc = 0.0
        chosen_stage = 4
        for (idx, w) in enumerate(stage_weights)
            acc += w
            if cum_r <= acc || idx == length(stage_weights)
                chosen_stage = stage_choices[idx]
                break
            end
        end
        s = rand(rng) < 0.50 ? 1 : 0
        t = rand(rng, truncated(Normal(3.5, 1.5), 0.5, 8.0))
        sz = get_stage_size(behavior, chosen_stage, s; type = :random, rng = rng)
        p_mat = maturity(behavior, s, log(sz); temp = t, rng = rng)
        mat = (rand(rng) < p_mat) ? 1 : 0
        age = (mat == 0) ? rand(rng, Uniform(0.2, 1.0)) : rand(rng, Uniform(1.0, 5.0))
        wt = calculate_mass(behavior, sz, s; mat = mat, stochastic = true, rng = rng)
        fec = 0.0
        if s == 1 && mat == 1
            fec = Float64(fecundity(
                behavior, sz;
                is_primiparous = (age <= 2.0),
                shell_age = age,
                rng = rng
            ))
        end
        sizes[i] = sz
        sexes[i] = s
        mats[i] = mat
        masses[i] = wt
        temps[i] = t
        fecs[i] = fec
        stages_arr[i] = chosen_stage
        shell_ages[i] = age
    end
    return DataFrame(
        size = sizes,
        sex = sexes,
        maturity = mats,
        mass = masses,
        temp_c = temps,
        fecundity = fecs,
        stage = stages_arr,
        shell_age = shell_ages
    )
end

"""
    fit_empirical_biology_model(data::DataFrame; params::SpeciesParams=SpeciesParams())

Calibrate an `EmpiricalBiologicalModel` from empirical observational or research
survey data.

Every fallback used when a stratum is too sparse to fit is read from `params`,
so a species change carries through the calibration instead of leaving the
declared constants behind as a second, silent set of species values.
"""
function fit_empirical_biology_model(
    data::DataFrame;
    params::SpeciesParams = SpeciesParams()
)
    required_cols = [:size, :sex, :maturity, :mass, :temp_c, :fecundity]
    for col in required_cols
        if !(col in propertynames(data))
            error("Data must contain required column: $(col)")
        end
    end
    n_records = nrow(data)
    if n_records < 10
        error("At least 10 observations required to fit empirical model, got $(n_records)")
    end
    mass_params = Dict{Symbol, Tuple{Float64, Float64, Float64}}()
    maturity_params = Dict{Symbol, Tuple{Float64, Float64, Float64}}()
    fecundity_params = Dict{Symbol, Tuple{Float64, Float64, Float64}}()
    stage_modals = Dict{Int, Tuple{Float64, Float64}}()
    r2_scores = Dict{Symbol, Float64}()

    # Minimum records in a stratum before its regression is trusted, and the R²
    # reported when it is not fitted at all. A stratum with no fit has no R², so it
    # is recorded as NaN rather than a plausible-looking number.
    min_stratum_records = 5
    min_maturity_records = 10
    min_stage_records = 3
    mass_fallback_r2 = NaN
    maturity_fallback_r2 = NaN
    fecundity_fallback_r2 = NaN

    # The stage table and the size lower bounds are read through a behaviour built
    # from `params`, so a stage missing from the data is filled in from the same
    # configuration the simulation itself uses rather than from the defaults.
    behavior = SpeciesBehaviorImpl(params)
    stages_for_modals = build_stages(behavior)
    llbm_of(stg) = stage_size_lower_bound(behavior, Float64(stg), :male)

    # 1. Allometric Mass Parameters
    strata_definitions = [
        (
            :male_imm,
            (data.sex .== 0) .&& (data.maturity .== 0),
            (
                params.mass_alpha_male_immature,
                params.mass_beta_male_immature,
                params.mass_sigma
            )
        ),
        (
            :male_mat,
            (data.sex .== 0) .&& (data.maturity .== 1),
            (params.mass_alpha_male_mature, params.mass_beta_male_mature, params.mass_sigma)
        ),
        (
            :female_imm,
            (data.sex .== 1) .&& (data.maturity .== 0),
            (
                params.mass_alpha_female_immature,
                params.mass_beta_female_immature,
                params.mass_sigma
            )
        ),
        (
            :female_mat,
            (data.sex .== 1) .&& (data.maturity .== 1),
            (
                params.mass_alpha_female_mature,
                params.mass_beta_female_mature,
                params.mass_sigma
            )
        )
    ]
    for (strat_sym, mask, fallback) in strata_definitions
        sub_sz = data.size[mask]
        sub_wt = data.mass[mask]
        valid = (sub_sz .> 0.0) .&& (sub_wt .> 0.0)
        if count(valid) >= min_stratum_records
            x = log.(Float64.(sub_sz[valid]))
            y = log.(Float64.(sub_wt[valid]))
            intercept, slope, sigma, r2 = _fit_ols(x, y)
            mass_params[strat_sym] = (exp(intercept), slope, sigma)
            r2_scores[strat_sym] = r2
        else
            mass_params[strat_sym] = fallback
            r2_scores[strat_sym] = mass_fallback_r2
        end
    end

    # 2. Logistic Maturity Parameters
    for (sex_sym, s_code, fallback) in [
        (
            :male,
            0,
            (
                params.maturity_l50_male,
                params.maturity_slope_male,
                -0.05
            )
        ),
        (
            :female,
            1,
            (
                params.maturity_l50_female,
                params.maturity_slope_female,
                -0.05
            )
        )
    ]
        mask = (data.sex .== s_code) .&& (data.size .>= params.maturity_size_gate)
        sub_sz = data.size[mask]
        sub_temp = data.temp_c[mask]
        sub_mat = Float64.(data.maturity[mask])
        if count(mask) >= min_maturity_records && length(unique(sub_mat)) > 1
            l50, slope, temp_coef, pseudo_r2 = _fit_irls_logistic(
                Float64.(sub_sz),
                Float64.(sub_temp),
                sub_mat;
                temp_reference = params.maturity_temp_reference
            )
            maturity_params[sex_sym] = (l50, slope, temp_coef)
            r2_scores[Symbol("maturity_", sex_sym)] = pseudo_r2
        else
            maturity_params[sex_sym] = fallback
            r2_scores[Symbol("maturity_", sex_sym)] = maturity_fallback_r2
        end
    end

    # 3. Fecundity Parameters
    # Parity is taken from shell age where the data carry it. Where they do not,
    # the split is made on size at the reference that separates the two forms,
    # which is a weaker criterion and is used only because nothing better exists
    # in the columns available.
    has_shell_age = :shell_age in propertynames(data)
    primiparous_shell_age = params.primiparous_shell_age_max
    parity_split_size = params.fecundity_parity_size_split
    fem_mat_mask = (data.sex .== 1) .&& (data.maturity .== 1) .&& (data.fecundity .> 0.0)
    for (par_sym, par_mask, fallback) in [
        (
            :primiparous,
            has_shell_age ?
                (fem_mat_mask .&& (data.shell_age .<= primiparous_shell_age)) :
                (fem_mat_mask .&& (data.size .< parity_split_size)),
            (
                params.fecundity_primiparous_intercept,
                params.fecundity_primiparous_slope,
                params.fecundity_primiparous_err
            )
        ),
        (
            :multiparous,
            has_shell_age ?
                (fem_mat_mask .&& (data.shell_age .> primiparous_shell_age)) :
                (fem_mat_mask .&& (data.size .>= parity_split_size)),
            (
                params.fecundity_multiparous_intercept,
                params.fecundity_multiparous_slope,
                params.fecundity_multiparous_err
            )
        )
    ]
        sub_sz = data.size[par_mask]
        sub_fec = data.fecundity[par_mask]
        valid = (sub_sz .> 0.0) .&& (sub_fec .> 0.0)
        if count(valid) >= min_stratum_records
            x = log10.(Float64.(sub_sz[valid]))
            y = log10.(Float64.(sub_fec[valid]))
            intercept, slope, sigma, r2 = _fit_ols(x, y)
            fecundity_params[par_sym] = (intercept, slope, sigma)
            r2_scores[par_sym] = r2
        else
            fecundity_params[par_sym] = fallback
            r2_scores[par_sym] = fecundity_fallback_r2
        end
    end

    # 4. Stage Modal Dimensions
    stage_col = (:stage in propertynames(data)) ? data.stage : nothing
    # Stages the survey is expected to cover. The span comes from the stage table
    # so it follows a species change; the endpoints used to be the literals 4 and
    # 12, which are the pooled recruit bin and the largest male stage for the
    # default table and nothing else.
    stage_span = isempty(stages_for_modals) ? (0:-1) :
                 (minimum(st.stage for st in stages_for_modals):
                  maximum(st.stage for st in stages_for_modals))
    for stg in stage_span
        if stage_col !== nothing && count(stage_col .== stg) >= min_stage_records
            szs_stg = Float64.(data.size[stage_col .== stg])
            # A single observation has no spread; floor the SD so downstream draws
            # from this stage are not degenerate.
            stage_modals[stg] = (mean(szs_stg), max(0.5, std(szs_stg)))
        else
            # From the lower bounds of the stage and the one after it, so an
            # unobserved stage is represented by the middle of its own interval.
            lo = llbm_of(stg)
            hi = llbm_of(stg + 1)
            mid_sz = 0.5 * (lo + hi)
            # Floor the SD on an interval no narrower than this, so a species
            # whose stages are close together still produces a usable spread.
            min_modal_sd = 0.8
            sd_sz = max(min_modal_sd, 0.5 * (hi - lo) / 3.0)
            stage_modals[stg] = (mid_sz, sd_sz)
        end
    end

    # 5. Trait Covariance Matrix
    trait_names = [:size, :mass, :maturity, :fecundity]
    trait_matrix = zeros(Float64, n_records, length(trait_names))
    trait_matrix[:, 1] = Float64.(data.size)
    trait_matrix[:, 2] = Float64.(data.mass)
    trait_matrix[:, 3] = Float64.(data.maturity)
    trait_matrix[:, 4] = Float64.(data.fecundity)
    raw_cov = cov(trait_matrix)
    # The ridge keeps the covariance positive definite when a trait is constant in
    # the sample, which would otherwise make a multivariate draw fail.
    trait_covariance_ridge = 1e-4
    sym_cov = Matrix(Hermitian(raw_cov + trait_covariance_ridge * I))

    return EmpiricalBiologicalModel(
        mass_params,
        maturity_params,
        fecundity_params,
        stage_modals,
        trait_names,
        sym_cov,
        r2_scores,
        n_records
    )
end

"""
    estimate_demographics(model::EmpiricalBiologicalModel; size, sex, temp=4.0, shell_age=1.0, params=SpeciesParams(), rng=Random.default_rng())

Predict demographic traits for an individual from an empirical model.

The maturity size gate, its temperature response, and the fecundity senescence
schedule come from `params` rather than from literals, so a calibrated model and
the species configuration describe the same animal.
"""
function estimate_demographics(
    model::EmpiricalBiologicalModel;
    size::Real,
    sex,
    temp::Real = 4.0,
    shell_age::Real = 1.0,
    params::SpeciesParams = SpeciesParams(),
    rng::AbstractRNG = Random.default_rng()
)
    if size <= 0.0
        return (
            maturity_prob = 0.0,
            is_mature = 0,
            mass = 0.0,
            fecundity = 0.0,
            estimated_stage = 4
        )
    end
    is_fem = (sex == 1 || sex == :female || Symbol(sex) == :female)
    sex_sym = is_fem ? :female : :male
    size_gate = params.maturity_size_gate
    temp_ref = params.maturity_temp_reference
    p_mat = if size < size_gate
        0.0
    else
        l50, slope, t_coef = model.maturity_params[sex_sym]
        # The fitted temperature coefficient enters the logit directly. The L50
        # is the fitted value at the reference temperature; no additional shift
        # is applied, to avoid double-counting the temperature response.
        eff_l50 = max(size_gate, l50)
        lin_pred = slope * (log(size) - log(eff_l50)) + t_coef * (temp - temp_ref)
        _logistic_safe(lin_pred)
    end
    mat_val = (rand(rng) < p_mat) ? 1 : 0
    strat = if !is_fem
        (mat_val == 1) ? :male_mat : :male_imm
    else
        (mat_val == 1) ? :female_mat : :female_imm
    end
    alpha, beta_val, sigma = model.mass_params[strat]
    base_mass = alpha * (Float64(size)^beta_val)
    mass_val = base_mass * exp(rand(rng, Normal(0.0, sigma)) - 0.5 * sigma^2)

    fecundity_val = 0.0
    if is_fem && mat_val == 1
        par_sym = (shell_age <= params.primiparous_shell_age_max) ? :primiparous :
                  :multiparous
        a, b, sig = model.fecundity_params[par_sym]
        log10_fec = a + b * log10(size) + rand(rng, Normal(0.0, sig))
        senescence = (par_sym === :multiparous &&
                      shell_age > params.fecundity_senescence_threshold) ?
                      max(
                          params.fecundity_senescence_floor,
                          1.0 - params.fecundity_senescence_rate *
                          (shell_age - params.fecundity_senescence_threshold)
                      ) : 1.0
        fecundity_val = max(0.0, round(10.0^log10_fec * senescence))
    end

    # Nearest stage modal, restricted to stages that can hold this sex: the
    # modal table is keyed by stage only, so without the filter a 95 mm male
    # could be assigned a female stage.
    sex_stages = Set(
        st.stage for st in build_stages(SpeciesBehaviorImpl(params))
        if st.sex === undifferentiated || st.sex === (is_fem ? female : male)
    )
    isempty(sex_stages) && (sex_stages = Set(keys(model.stage_modals)))
    best_stage = 4
    min_dist = Inf
    for (stg, (m, _)) in model.stage_modals
        stg in sex_stages || continue
        d = abs(size - m)
        if d < min_dist
            min_dist = d
            best_stage = stg
        end
    end

    return (
        maturity_prob = p_mat,
        is_mature = mat_val,
        mass = mass_val,
        fecundity = fecundity_val,
        estimated_stage = best_stage,
    )
end

function sample_organism_traits(
    model::EmpiricalBiologicalModel;
    size::Real,
    sex,
    temp::Real = 4.0,
    shell_age::Real = 1.0,
    params::SpeciesParams = SpeciesParams(),
    rng::AbstractRNG = Random.default_rng()
)
    return estimate_demographics(
        model;
        size = size,
        sex = sex,
        temp = temp,
        shell_age = shell_age,
        params = params,
        rng = rng
    )
end

"""
    summarize_empirical_model(model::EmpiricalBiologicalModel; io::IO=stdout)

Print a summary of an `EmpiricalBiologicalModel`.
"""
function summarize_empirical_model(
    model::EmpiricalBiologicalModel;
    io::IO = stdout
)
    println(io, "="^78)
    println(io, "  Empirical Biological Model Summary (N = $(model.sample_size) records)")
    println(io, "="^78)
    println(io, "\n--- Allometric Mass Parameters (W = α * Size^β) ---")
    println(io, rpad("Stratum", 14), rpad("α", 12), rpad("β", 10), rpad("σ", 10), "R²")
    println(io, "-"^56)
    for strat in [:male_imm, :male_mat, :female_imm, :female_mat]
        if haskey(model.mass_params, strat)
            a, b, s = model.mass_params[strat]
            r2 = get(model.r2_scores, strat, 0.0)
            println(
                io,
                rpad(string(strat), 14),
                rpad(string(round(a, digits = 7)), 12),
                rpad(string(round(b, digits = 3)), 10),
                rpad(string(round(s, digits = 4)), 10),
                string(round(r2, digits = 3))
            )
        end
    end
    println(io, "\n--- Morphometric Maturity Ogives (Logit) ---")
    println(
        io,
        rpad("Sex", 10),
        rpad("L50 (mm)", 12),
        rpad("Slope (β)", 12),
        rpad("Temp Coef", 12),
        "Pseudo-R²"
    )
    println(io, "-"^56)
    for s_sym in [:male, :female]
        if haskey(model.maturity_params, s_sym)
            l50, slp, tc = model.maturity_params[s_sym]
            pr2 = get(model.r2_scores, Symbol("maturity_", s_sym), 0.0)
            println(
                io,
                rpad(string(s_sym), 10),
                rpad(string(round(l50, digits = 1)), 12),
                rpad(string(round(slp, digits = 3)), 12),
                rpad(string(round(tc, digits = 3)), 12),
                string(round(pr2, digits = 3))
            )
        end
    end
    println(io, "\n--- Brood Fecundity Scaling (log10(Eggs) = a + b * log10(Size)) ---")
    println(
        io,
        rpad("Parity", 16),
        rpad("Intercept (a)", 16),
        rpad("Slope (b)", 12),
        rpad("σ", 10),
        "R²"
    )
    println(io, "-"^64)
    for p_sym in [:primiparous, :multiparous]
        if haskey(model.fecundity_params, p_sym)
            a, b, s = model.fecundity_params[p_sym]
            r2 = get(model.r2_scores, p_sym, 0.0)
            println(
                io,
                rpad(string(p_sym), 16),
                rpad(string(round(a, digits = 4)), 16),
                rpad(string(round(b, digits = 3)), 12),
                rpad(string(round(s, digits = 4)), 10),
                string(round(r2, digits = 3))
            )
        end
    end
    println(io, "\n--- Stage Modal Dimensions ---")
    println(io, rpad("Stage", 10), rpad("Mean Size (mm)", 16), "SD Size (mm)")
    println(io, "-"^38)
    for stg in sort(collect(keys(model.stage_modals)))
        m_sz, sd_sz = model.stage_modals[stg]
        println(
            io,
            rpad(string(stg), 10),
            rpad(string(round(m_sz, digits = 2)), 16),
            string(round(sd_sz, digits = 2))
        )
    end
    println(io, "\n--- Trait Covariance Matrix ---")
    col_width = 16
    col_headers = join([rpad(string(n), col_width) for n in model.trait_names], "")
    println(io, rpad("Trait", col_width), col_headers)
    println(io, "-"^(col_width + col_width * length(model.trait_names)))
    for (i, row_name) in enumerate(model.trait_names)
        vals = join([
            rpad(string(round(model.trait_cov[i, j], sigdigits = 4)), col_width)
            for j in 1:length(model.trait_names)
        ], "")
        println(io, rpad(string(row_name), col_width), vals)
    end
    println(io, "="^78)
end
