# ==============================================================================
# Revision Validation Script for Reviewer 2 Major Comment 4 (and Reviewer 1 Fit Metrics)
# Standalone read-only analysis — does NOT modify any existing workspace files.
# All outputs are written to V2/revised/.
#
# Analyses implemented:
#   1. Sampling convergence (n = 30,000 draws under original Table 1 bounds,
#      with first 10,000 draws matching original Random.seed!(42))
#      + 5 independent repeats of n = 10,000 draws (seeds 42, 101, 202, 303, 404).
#   2. Formal multi-start bounded numerical optimization under original Table 1 bounds
#      (30 starts per model: top 15 random draws + 15 Latin Hypercube dispersed starts;
#      sin^2 exact box-mapped Nelder-Mead followed by Fminbox(LBFGS) + Nelder-Mead polish).
#   3. Parameter-bound sensitivity ("grey area") analyses:
#      - Ext3A: biologically grounded mechanism-specific expansion
#               (ξ -> [0.05, 0.80] covering Fig. 3A measurements 6.5%-16.2%;
#                λ -> [22.5, 115.0] aligning 2λ in single-latent-period models with λe+λl;
#                λe -> [15, 60], λl -> [10, 55], μ_re -> [0.10, 0.90])
#               with 10,000 random draws + 30-start bounded optimization.
#      - Ext3B: full-parameter expansion (+50% half-width on all 9 shared baseline
#               parameters + Ext3A mechanism bounds, truncated to physical limits)
#               with 10,000 random draws + 30-start bounded optimization.
# ==============================================================================

using Pkg
Pkg.activate(@__DIR__)

using DifferentialEquations
using Optim
using DataFrames
using CSV
using XLSX
using Statistics
using Random
using Dates
using Printf

const OUT_DIR = @__DIR__
const DATA_XLSX = normpath(joinpath(@__DIR__, "..", "PSSP7_ZT145.xlsx"))

println("=" ^ 80)
println("Prochlorococcus–P-SSP7 Revision Validation Pipeline")
println("Timestamp : ", Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))
println("Julia     : ", VERSION, " | Threads: ", Threads.nthreads())
println("Data file : ", DATA_XLSX)
println("Output dir: ", OUT_DIR)
println("=" ^ 80)

# ==============================================================================
# 1. Load benchmark experimental dataset (read-only)
# ==============================================================================
med4 = DataFrame(XLSX.readtable(DATA_XLSX, "Host"))
rename!(med4, [:time, :rep1, :rep2])
const T_OBS_HOST = Float64.(med4.time)
const OBS_HOST   = Float64.((med4.rep1 .+ med4.rep2) ./ 2)

virus = DataFrame(XLSX.readtable(DATA_XLSX, "Virus"))
rename!(virus, [:time, :rep1, :rep2])
const T_OBS_VIRUS = Float64.(virus.time)
const OBS_VIRUS   = Float64.((virus.rep1 .+ virus.rep2) ./ 2)

const LOG_OBS_VIRUS = log10.(max.(OBS_VIRUS, 1.0))
const SD_HOST       = std(OBS_HOST)
const SD_LOG_VIRUS  = std(LOG_OBS_VIRUS)
const SS_TOT_HOST   = sum((OBS_HOST .- mean(OBS_HOST)).^2)
const SS_TOT_VIRUS  = sum((LOG_OBS_VIRUS .- mean(LOG_OBS_VIRUS)).^2)

const TSPAN = (14.0, 136.0)
const SAVE_OBS_TIMES = sort(unique(vcat(T_OBS_HOST, T_OBS_VIRUS)))
const HOST_IDX_IN_SAVE  = [findfirst(==(t), SAVE_OBS_TIMES) for t in T_OBS_HOST]
const VIRUS_IDX_IN_SAVE = [findfirst(==(t), SAVE_OBS_TIMES) for t in T_OBS_VIRUS]

const N_HOST  = length(OBS_HOST)
const N_VIRUS = length(OBS_VIRUS)
const N_TOTAL_OBS = N_HOST + N_VIRUS

println("Loaded observations: Host n=$(N_HOST) (t=$(T_OBS_HOST[1])..$(T_OBS_HOST[end]) h), " *
        "Virus n=$(N_VIRUS) (t=$(T_OBS_VIRUS[1])..$(T_OBS_VIRUS[end]) h)")

# ==============================================================================
# 2. Resistance ratio function & Light-dependent growth (identical to original V2)
# ==============================================================================
@inline function resistance_ratio(t::Float64)
    if t < 72.0
        return 0.0
    else
        a = -0.9
        b = 0.982
        k = 0.08
        t0 = 55.0
        n = 3
        ratio = a + (b - a) / (1.0 + exp(-k * (t - t0)))^n
        return min(ratio, b)
    end
end

@inline function growth_rate(t::Float64, μmax::Float64, Lopt::Float64, α::Float64, KL::Float64)
    n_light = 14.0
    n_dark  = 10.0
    L = 35.0
    τ = rem(t, 24.0)
    μopt = μmax * L / (L + μmax / α * (L / Lopt - 1.0)^2)
    is_dark = isless(n_light, τ)
    Lt = L * τ * (1.0 - is_dark) + L * (n_light - (τ - n_dark)) * n_light / n_dark * is_dark
    Lt4 = Lt^4
    return μopt * Lt4 / (Lt4 + KL^4)
end

# ==============================================================================
# 3. Five ODE models (exact reproductions of the 5 original notebooks)
# ==============================================================================
function ode_highmoi!(du, u, p, t)
    Su, Ex, In, Vi = u[1], u[2], u[3], u[4]
    μmax, Lopt, α, KL, ω, K, ϕ, β, λ, δ = p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10]
    μ = growth_rate(t, μmax, Lopt, α, KL)
    total_cells = Su + Ex + In
    ccf = max(1.0 - total_cells / K, 0.0)
    τ_eff = λ * Vi / total_cells
    du[1] = μ * Su * ccf - ω * Su - ϕ * Su * Vi
    du[2] = ϕ * Su * Vi - ω * Ex - Ex / τ_eff
    du[3] = Ex / τ_eff - ω * In - In / τ_eff
    du[4] = β * In / τ_eff - ϕ * Su * Vi - δ * Vi
    return nothing
end

function ode_adsorp!(du, u, p, t)
    Su, Ex, In, Vi = u[1], u[2], u[3], u[4]
    μmax, Lopt, α, KL, ω, K, ϕ, β, λ, δ, ξ = p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11]
    μ = growth_rate(t, μmax, Lopt, α, KL)
    total_cells = Su + Ex + In
    ccf = max(1.0 - total_cells / K, 0.0)
    du[1] = μ * Su * ccf - ω * Su - ξ * ϕ * Su * Vi
    du[2] = ξ * ϕ * Su * Vi - ω * Ex - Ex / λ
    du[3] = Ex / λ - ω * In - In / λ
    du[4] = β * In / λ - ξ * ϕ * Su * Vi - δ * Vi
    return nothing
end

function ode_resistance!(du, u, p, t)
    Su, Ex, In, Vi, Re = u[1], u[2], u[3], u[4], u[5]
    μmax, Lopt, α, KL, ω, K, ϕ, β, λ, μ_re, δ = p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11]
    μ = growth_rate(t, μmax, Lopt, α, KL)
    r = resistance_ratio(t)
    total_cells = Su + Ex + In + Re
    ccf = max(1.0 - total_cells / K, 0.0)
    du[1] = μ * Su * ccf - ω * Su - ϕ * Su * Vi
    du[2] = ϕ * Su * Vi - ω * Ex - Ex / λ
    du[3] = (1.0 - r) * Ex / λ - ω * In - In / λ
    du[4] = β * In / λ - ϕ * Su * Vi - δ * Vi
    du[5] = r * Ex / λ + μ * Re * ccf * μ_re - 14.0 * ω * Re
    return nothing
end

function ode_eclipse!(du, u, p, t)
    Su, Ex, In, Vi = u[1], u[2], u[3], u[4]
    μmax, Lopt, α, KL, ω, K, ϕ, β, λe, λl, δ = p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11]
    μ = growth_rate(t, μmax, Lopt, α, KL)
    total_cells = Su + Ex + In
    ccf = max(1.0 - total_cells / K, 0.0)
    du[1] = μ * Su * ccf - ω * Su - ϕ * Su * Vi
    du[2] = ϕ * Su * Vi - ω * Ex - Ex / λe
    du[3] = Ex / λe - ω * In - In / λl
    du[4] = β * In / λl - ϕ * Su * Vi - δ * Vi
    return nothing
end

function ode_combined!(du, u, p, t)
    Su, Ex, In, Vi, Re = u[1], u[2], u[3], u[4], u[5]
    μmax, Lopt, α, KL, ω, K, ϕ, β, λe, λl, δ, ξ, μ_re =
        p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10], p[11], p[12], p[13]
    μ = growth_rate(t, μmax, Lopt, α, KL)
    r = resistance_ratio(t)
    total_cells = Su + Ex + In + Re
    ccf = max(1.0 - total_cells / K, 0.0)
    du[1] = μ * Su * ccf - ω * Su - ξ * ϕ * Su * Vi
    du[2] = ξ * ϕ * Su * Vi - ω * Ex - Ex / λe
    du[3] = (1.0 - r) * Ex / λe - ω * In - In / λl
    du[4] = β * In / λl - ξ * ϕ * Su * Vi - δ * Vi
    du[5] = r * Ex / λe + μ * Re * ccf * μ_re - 14.0 * ω * Re
    return nothing
end

# ==============================================================================
# 4. Model registry & Parameter bound sets (Original, Ext3A, Ext3B)
# ==============================================================================
struct ModelSpec
    id::String
    label::String
    ode_fn::Function
    param_names::Vector{Symbol}
    has_re::Bool
    u0::Vector{Float64}
end

const U0_4 = [OBS_HOST[1], OBS_HOST[1]*1e-6, OBS_HOST[1]*1e-6, OBS_VIRUS[1]]
const U0_5 = [OBS_HOST[1], OBS_HOST[1]*1e-6, OBS_HOST[1]*1e-6, OBS_VIRUS[1], OBS_HOST[1]*1e-12]

const MODELS = [
    ModelSpec("HighMOI",    "High-MOI / superinfection", ode_highmoi!,
              [:μmax, :Lopt, :α, :KL, :ω, :K, :ϕ, :β, :λ, :δ], false, U0_4),
    ModelSpec("Adsorption", "Adsorption inefficiency",   ode_adsorp!,
              [:μmax, :Lopt, :α, :KL, :ω, :K, :ϕ, :β, :λ, :δ, :ξ], false, U0_4),
    ModelSpec("Resistance", "Host resistance evolution", ode_resistance!,
              [:μmax, :Lopt, :α, :KL, :ω, :K, :ϕ, :β, :λ, :μ_re, :δ], true, U0_5),
    ModelSpec("Eclipse",    "Eclipse–lysis asymmetry",   ode_eclipse!,
              [:μmax, :Lopt, :α, :KL, :ω, :K, :ϕ, :β, :λe, :λl, :δ], false, U0_4),
    ModelSpec("Combined",   "Integrated (combined)",     ode_combined!,
              [:μmax, :Lopt, :α, :KL, :ω, :K, :ϕ, :β, :λe, :λl, :δ, :ξ, :μ_re], true, U0_5),
]

const BOUNDS_ORIG = Dict{Symbol, Tuple{Float64, Float64}}(
    :μmax => (0.015, 0.035),
    :Lopt => (35.0, 55.0),
    :α    => (4e-4, 8e-4),
    :KL   => (200.0, 310.0),
    :ω    => (0.001, 0.002),
    :K    => (2e9, 4e9),
    :ϕ    => (1e-9, 3e-9),
    :β    => (150.0, 250.0),
    :λ    => (45.0, 85.0),
    :λe   => (25.0, 45.0),
    :λl   => (20.0, 40.0),
    :δ    => (4e-4, 8e-4),
    :ξ    => (0.2, 0.6),
    :μ_re => (0.3, 0.7),
)

# Ext3A: mechanism-specific biologically plausible expansion
# - ξ lower bound lowered to 0.05 to encompass Fig. 3A measurements (6.47%-16.15%); upper to 0.80
# - λ lower bound lowered by 50% to 22.5 h so two-stage serial delay 2λ spans down to 45 h (matching λe+λl)
# - λe, λl, μ_re expanded by ~33-50% while preserving physical limits
const BOUNDS_EXT3A = merge(BOUNDS_ORIG, Dict{Symbol, Tuple{Float64, Float64}}(
    :ξ    => (0.05, 0.80),
    :μ_re => (0.10, 0.90),
    :λe   => (15.0, 60.0),
    :λl   => (10.0, 55.0),
    :λ    => (22.5, 115.0),
))

# Ext3B: full-parameter expansion (+50% half-width on all 9 shared baseline parameters + Ext3A mechanism bounds)
const BOUNDS_EXT3B = Dict{Symbol, Tuple{Float64, Float64}}(
    :μmax => (0.010, 0.040),
    :Lopt => (30.0, 60.0),
    :α    => (3e-4, 9e-4),
    :KL   => (172.5, 337.5),
    :ω    => (0.00075, 0.00225),
    :K    => (1.5e9, 4.5e9),
    :ϕ    => (0.5e-9, 3.5e-9),
    :β    => (125.0, 275.0),
    :δ    => (3e-4, 9e-4),
    :ξ    => (0.05, 0.80),
    :μ_re => (0.10, 0.90),
    :λe   => (15.0, 60.0),
    :λl   => (10.0, 55.0),
    :λ    => (22.5, 115.0),
)

# ==============================================================================
# 5. Fast ODE evaluation & scoring helpers
# ==============================================================================
struct FitMetrics
    ok::Bool
    rmse_host::Float64
    rmse_virus::Float64
    r2_host::Float64
    r2_virus::Float64
    nrmse_host::Float64
    nrmse_virus::Float64
    total_score::Float64
    aicc_gauss::Float64
end

const FAILED_FIT = FitMetrics(false, Inf, Inf, -Inf, -Inf, Inf, Inf, Inf, Inf)

@inline function compute_metrics_from_preds(pred_host::Vector{Float64}, pred_virus::Vector{Float64}, k_params::Int)
    if any(!isfinite, pred_host) || any(!isfinite, pred_virus)
        return FAILED_FIT
    end
    ss_res_h = 0.0
    @inbounds for i in 1:N_HOST
        d = pred_host[i] - OBS_HOST[i]
        ss_res_h += d * d
    end
    rmse_h = sqrt(ss_res_h / N_HOST)
    r2_h = 1.0 - ss_res_h / SS_TOT_HOST
    nrmse_h = rmse_h / SD_HOST

    ss_res_v = 0.0
    @inbounds for i in 1:N_VIRUS
        lv = log10(max(pred_virus[i], 1.0))
        d = lv - LOG_OBS_VIRUS[i]
        ss_res_v += d * d
    end
    rmse_v = sqrt(ss_res_v / N_VIRUS)
    r2_v = 1.0 - ss_res_v / SS_TOT_VIRUS
    nrmse_v = rmse_v / SD_LOG_VIRUS

    total_score = 0.5 * nrmse_h + 0.5 * nrmse_v

    # Gaussian-error profile log-likelihood approximation (separate σ_h, σ_v estimated by MLE)
    # -2 log L = n_h * log(ss_res_h / n_h) + n_v * log(ss_res_v / n_v) + const
    # Effective parameter count for AICc = k_params + 2 (for σ_h and σ_v)
    k_eff = k_params + 2
    mse_h = max(ss_res_h / N_HOST, 1e-30)
    mse_v = max(ss_res_v / N_VIRUS, 1e-30)
    # Scale-normalized profile AIC (divide host MSE by SD_HOST^2 and virus MSE by SD_LOG_VIRUS^2 so constant is shared across all 5 models)
    neg2ll = N_HOST * log(mse_h / (SD_HOST^2)) + N_VIRUS * log(mse_v / (SD_LOG_VIRUS^2))
    aic = neg2ll + 2 * k_eff
    denom = max(N_TOTAL_OBS - k_eff - 1, 1)
    aicc = aic + (2 * k_eff * (k_eff + 1)) / denom

    return FitMetrics(true, rmse_h, rmse_v, r2_h, r2_v, nrmse_h, nrmse_v, total_score, aicc)
end

function evaluate_params(spec::ModelSpec, p::AbstractVector{Float64};
                         maxiters::Int = 500_000, exact_saveat01::Bool = false)
    prob = ODEProblem(spec.ode_fn, spec.u0, TSPAN, p)
    try
        if exact_saveat01
            sol = solve(prob, Tsit5(); saveat=0.1, abstol=1e-6, reltol=1e-6, maxiters=10_000_000, verbose=false)
            if sol.retcode != ReturnCode.Success
                return FAILED_FIT
            end
            pred_h = Vector{Float64}(undef, N_HOST)
            for i in 1:N_HOST
                st = sol(T_OBS_HOST[i])
                pred_h[i] = spec.has_re ? (st[1] + st[2] + st[3] + st[5]) : (st[1] + st[2] + st[3])
            end
            pred_v = [sol(t)[4] for t in T_OBS_VIRUS]
            return compute_metrics_from_preds(pred_h, pred_v, length(spec.param_names))
        else
            sol = solve(prob, Tsit5(); saveat=SAVE_OBS_TIMES, abstol=1e-6, reltol=1e-6, maxiters=maxiters, verbose=false)
            if sol.retcode != ReturnCode.Success || length(sol.u) != length(SAVE_OBS_TIMES)
                return FAILED_FIT
            end
            pred_h = Vector{Float64}(undef, N_HOST)
            @inbounds for i in 1:N_HOST
                st = sol.u[HOST_IDX_IN_SAVE[i]]
                pred_h[i] = spec.has_re ? (st[1] + st[2] + st[3] + st[5]) : (st[1] + st[2] + st[3])
            end
            pred_v = Vector{Float64}(undef, N_VIRUS)
            @inbounds for i in 1:N_VIRUS
                pred_v[i] = sol.u[VIRUS_IDX_IN_SAVE[i]][4]
            end
            return compute_metrics_from_preds(pred_h, pred_v, length(spec.param_names))
        end
    catch
        return FAILED_FIT
    end
end

# Exact parameter sampling order matching original notebooks (single-threaded RNG draw for reproducibility)
function sample_parameters_rng(rng::AbstractRNG, bounds::Dict{Symbol, Tuple{Float64, Float64}},
                               names::Vector{Symbol}, n::Int)
    k = length(names)
    lo = [bounds[nm][1] for nm in names]
    hi = [bounds[nm][2] for nm in names]
    span = hi .- lo
    sets = Vector{Vector{Float64}}(undef, n)
    for i in 1:n
        p = Vector{Float64}(undef, k)
        for j in 1:k
            p[j] = rand(rng) * span[j] + lo[j]
        end
        sets[i] = p
    end
    return sets
end

function run_random_ensemble(spec::ModelSpec, bounds::Dict{Symbol, Tuple{Float64, Float64}},
                             n::Int, seed::Int)
    rng = Xoshiro(seed)
    param_sets = sample_parameters_rng(rng, bounds, spec.param_names, n)
    results = Vector{FitMetrics}(undef, n)
    Threads.@threads for i in 1:n
        results[i] = evaluate_params(spec, param_sets[i]; maxiters=1_000_000, exact_saveat01=false)
    end
    return param_sets, results
end

function latin_hypercube_unit(rng::AbstractRNG, n::Int, k::Int)
    starts = [Vector{Float64}(undef, k) for _ in 1:n]
    for j in 1:k
        perm = randperm(rng, n)
        for i in 1:n
            starts[i][j] = (perm[i] - rand(rng)) / n
        end
    end
    return starts
end

# ==============================================================================
# 6. Formal Multi-Start Bounded Optimization
#    Stage A: sin^2 exact box mapping + Nelder-Mead across 30 dispersed starts
#             (robust to piecewise light & resistance_ratio functions, reaches exact bounds)
#    Stage B: Fminbox(LBFGS) finite-difference gradient polish from top 5 Stage-A solutions
#    Stage C: Final high-budget Nelder-Mead polish on global best
# ==============================================================================
function run_multistart_optimization(spec::ModelSpec, bounds::Dict{Symbol, Tuple{Float64, Float64}},
                                     top_random_params::Vector{Vector{Float64}},
                                     n_top::Int, n_lhs::Int, seed::Int)
    k = length(spec.param_names)
    lo = [bounds[nm][1] for nm in spec.param_names]
    hi = [bounds[nm][2] for nm in spec.param_names]
    span = hi .- lo

    # Build 30 unit-cube starting points z0 ∈ (0, 1)^k
    z_starts = Vector{Vector{Float64}}()
    start_types = String[]
    for i in 1:min(n_top, length(top_random_params))
        z = clamp.((top_random_params[i] .- lo) ./ span, 1e-4, 1.0 - 1e-4)
        push!(z_starts, z)
        push!(start_types, "TopRandom_$(i)")
    end
    rng = MersenneTwister(seed)
    for (i, z) in enumerate(latin_hypercube_unit(rng, n_lhs, k))
        push!(z_starts, clamp.(z, 1e-4, 1.0 - 1e-4))
        push!(start_types, "LHS_$(i)")
    end
    n_starts = length(z_starts)

    # Objective on unconstrained x mapped via z = sin(x)^2 ∈ [0, 1]
    function obj_sin2(x::Vector{Float64})
        p = Vector{Float64}(undef, k)
        @inbounds for j in 1:k
            s = sin(x[j])
            p[j] = lo[j] + (s * s) * span[j]
        end
        m = evaluate_params(spec, p; maxiters=200_000, exact_saveat01=false)
        return (m.ok && isfinite(m.total_score)) ? m.total_score : 1e6
    end

    # Objective directly on z ∈ [0, 1] for Fminbox(LBFGS)
    function obj_unit(z::Vector{Float64})
        if any(v -> v < 0.0 || v > 1.0 || !isfinite(v), z)
            return 1e6
        end
        p = lo .+ z .* span
        m = evaluate_params(spec, p; maxiters=200_000, exact_saveat01=false)
        return (m.ok && isfinite(m.total_score)) ? m.total_score : 1e6
    end

    # Stage A: parallel multi-start Nelder-Mead
    stage_a_z      = Vector{Vector{Float64}}(undef, n_starts)
    stage_a_scores = fill(Inf, n_starts)
    stage_a_calls  = zeros(Int, n_starts)
    stage_a_conv   = falses(n_starts)

    Threads.@threads for s in 1:n_starts
        z0 = z_starts[s]
        x0 = [asin(sqrt(v)) for v in z0]
        try
            res = Optim.optimize(
                obj_sin2, x0, NelderMead(),
                Optim.Options(iterations=1200, f_calls_limit=3000, f_reltol=1e-7, g_tol=1e-7)
            )
            xmin = Optim.minimizer(res)
            zmin = [sin(v)^2 for v in xmin]
            stage_a_z[s]      = zmin
            stage_a_scores[s] = Optim.minimum(res)
            stage_a_calls[s]  = Optim.f_calls(res)
            stage_a_conv[s]   = Optim.converged(res)
        catch
            stage_a_z[s]      = z0
            stage_a_scores[s] = obj_unit(z0)
            stage_a_calls[s]  = 1
            stage_a_conv[s]   = false
        end
    end

    # Stage B: Fminbox(LBFGS) finite-difference gradient polish on top 5 Stage-A starts
    order_a = sortperm(stage_a_scores)
    best_z = copy(stage_a_z[order_a[1]])
    best_score_val = stage_a_scores[order_a[1]]

    n_grad = min(5, n_starts)
    grad_z = Vector{Vector{Float64}}(undef, n_grad)
    grad_scores = fill(Inf, n_grad)
    Threads.@threads for idx in 1:n_grad
        z_init = clamp.(stage_a_z[order_a[idx]], 1e-4, 1.0 - 1e-4)
        try
            res_g = Optim.optimize(
                obj_unit, zeros(k), ones(k), z_init, Fminbox(LBFGS()),
                Optim.Options(iterations=150, outer_iterations=3, f_calls_limit=1500, g_tol=1e-6, f_reltol=1e-7)
            )
            grad_z[idx] = clamp.(Optim.minimizer(res_g), 0.0, 1.0)
            grad_scores[idx] = Optim.minimum(res_g)
        catch
            grad_z[idx] = z_init
            grad_scores[idx] = stage_a_scores[order_a[idx]]
        end
    end
    for idx in 1:n_grad
        if grad_scores[idx] < best_score_val
            best_score_val = grad_scores[idx]
            best_z = copy(grad_z[idx])
        end
    end

    # Stage C: final high-budget Nelder-Mead polish on global best
    try
        x_best = [asin(sqrt(clamp(v, 0.0, 1.0))) for v in best_z]
        res_f = Optim.optimize(
            obj_sin2, x_best, NelderMead(),
            Optim.Options(iterations=2500, f_calls_limit=6000, f_reltol=1e-8, g_tol=1e-8)
        )
        if Optim.minimum(res_f) < best_score_val
            best_score_val = Optim.minimum(res_f)
            best_z = [sin(v)^2 for v in Optim.minimizer(res_f)]
        end
    catch
    end

    best_p = lo .+ best_z .* span
    # Exact verification using original notebook settings (saveat=0.1, abstol=1e-6, reltol=1e-6)
    exact_metrics = evaluate_params(spec, best_p; exact_saveat01=true)

    return (
        best_p = best_p,
        best_z = best_z,
        metrics = exact_metrics,
        start_types = start_types,
        stage_a_scores = stage_a_scores,
        stage_a_calls = stage_a_calls,
        stage_a_conv = stage_a_conv,
        grad_best = minimum(grad_scores),
    )
end

function boundary_flags(spec::ModelSpec, p::Vector{Float64}, bounds::Dict{Symbol, Tuple{Float64, Float64}}; tol=0.01)
    flags = String[]
    for (j, nm) in enumerate(spec.param_names)
        lo, hi = bounds[nm]
        z = (p[j] - lo) / (hi - lo)
        if z <= tol
            push!(flags, "$(nm)[LB]")
        elseif z >= 1.0 - tol
            push!(flags, "$(nm)[UB]")
        end
    end
    return isempty(flags) ? "None" : join(flags, "; ")
end

function count_passed(results::Vector{FitMetrics})
    n_solved = count(r -> r.ok, results)
    n_pass = count(r -> r.ok && r.r2_host >= 0.5 && r.r2_virus >= 0.5 &&
                        r.nrmse_host <= 1.0 && r.nrmse_virus <= 1.0, results)
    return n_solved, n_pass
end

function best_valid_index(results::Vector{FitMetrics})
    best_i = 0
    best_s = Inf
    for (i, r) in enumerate(results)
        if r.ok && r.total_score < best_s
            best_s = r.total_score
            best_i = i
        end
    end
    return best_i
end

# ==============================================================================
# 7. Execute all analyses & collect tables
# ==============================================================================
conv_curve_rows   = NamedTuple[]
conv_mile_rows    = NamedTuple[]
repeat_rows       = NamedTuple[]
s2_rows           = NamedTuple[]
best_param_rows   = NamedTuple[]
multistart_rows   = NamedTuple[]
traj_rows         = NamedTuple[]

const MILESTONES = [1000, 2000, 5000, 10000, 15000, 20000, 25000, 30000]
const CURVE_GRID = sort(unique(vcat(collect(250:250:30000), MILESTONES)))
const REPEAT_SEEDS = [42, 101, 202, 303, 404]

function push_s2_row!(rows, spec, condition, n_draws, n_solved, n_pass, m::FitMetrics, bflags::String;
                      is_optim::Bool = false, starts_near_best::String = "NA")
    pass_str = is_optim ? "NA" : (n_solved > 0 ? string(round(100.0 * n_pass / n_solved, digits=2)) : "NA")
    pass_n_str = is_optim ? "NA" : string(n_pass)
    push!(rows, (
        Model = spec.id,
        Model_Label = spec.label,
        k_free = length(spec.param_names),
        Condition = condition,
        N_eval = n_draws,
        N_solved = n_solved,
        N_passed = pass_n_str,
        Pass_rate_pct = pass_str,
        Starts_within_5pct_of_best = starts_near_best,
        Total_Score = round(m.total_score, digits=5),
        NRMSE_host = round(m.nrmse_host, digits=5),
        NRMSE_virus = round(m.nrmse_virus, digits=5),
        RMSE_host = round(m.rmse_host, sigdigits=5),
        RMSE_virus_log10 = round(m.rmse_virus, digits=5),
        R2_host = round(m.r2_host, digits=5),
        R2_virus = round(m.r2_virus, digits=5),
        AICc_gauss = round(m.aicc_gauss, digits=2),
        Boundary_hits_1pct = bflags,
    ))
end

function push_best_params!(rows, spec, condition, p::Vector{Float64}, bounds::Dict{Symbol, Tuple{Float64, Float64}}, m::FitMetrics)
    for (j, nm) in enumerate(spec.param_names)
        lo, hi = bounds[nm]
        z = (p[j] - lo) / (hi - lo)
        hit = z <= 0.01 ? "LB" : (z >= 0.99 ? "UB" : "Interior")
        push!(rows, (
            Model = spec.id,
            Condition = condition,
            Parameter = String(nm),
            Value = p[j],
            Lower = lo,
            Upper = hi,
            Rel_pos_0_1 = round(z, digits=4),
            Boundary_status = hit,
            Total_Score = round(m.total_score, digits=5),
        ))
    end
end

function push_trajectory!(rows, spec, condition, p::Vector{Float64})
    prob = ODEProblem(spec.ode_fn, spec.u0, TSPAN, p)
    sol = solve(prob, Tsit5(); saveat=0.5, abstol=1e-6, reltol=1e-6, maxiters=10_000_000, verbose=false)
    if sol.retcode != ReturnCode.Success
        return
    end
    for (ti, t) in enumerate(sol.t)
        st = sol.u[ti]
        host_tot = spec.has_re ? (st[1] + st[2] + st[3] + st[5]) : (st[1] + st[2] + st[3])
        re_val = spec.has_re ? st[5] : 0.0
        push!(rows, (
            Model = spec.id,
            Condition = condition,
            time_h = Float64(t),
            host_total = Float64(host_tot),
            virus = Float64(st[4]),
            resistant = Float64(re_val),
        ))
    end
end

t_global_start = time()

for spec in MODELS
    t_m = time()
    println("\n" * "=" ^ 80)
    println("MODEL: $(spec.id) ($(spec.label), k = $(length(spec.param_names)))")
    println("=" ^ 80)

    # ------------------------------------------------------------------
    # ANALYSIS 1A: Original bounds, n = 30,000 random draws (seed 42)
    # ------------------------------------------------------------------
    print("  [1A] Running 30,000 random draws (Original bounds, seed=42)... ")
    t0 = time()
    p30k, r30k = run_random_ensemble(spec, BOUNDS_ORIG, 30_000, 42)
    @printf("done in %.1f s\n", time() - t0)

    # Record cumulative convergence curve & milestones
    cum_best_idx = 0
    cum_best_score = Inf
    grid_ptr = 1
    mile_set = Set(MILESTONES)
    for i in 1:30_000
        if r30k[i].ok && r30k[i].total_score < cum_best_score
            cum_best_score = r30k[i].total_score
            cum_best_idx = i
        end
        if grid_ptr <= length(CURVE_GRID) && i == CURVE_GRID[grid_ptr]
            bm = r30k[cum_best_idx]
            push!(conv_curve_rows, (
                Model = spec.id,
                N_draws = i,
                Best_Total_Score = round(bm.total_score, digits=5),
                Best_NRMSE_host = round(bm.nrmse_host, digits=5),
                Best_NRMSE_virus = round(bm.nrmse_virus, digits=5),
                Best_R2_host = round(bm.r2_host, digits=5),
                Best_R2_virus = round(bm.r2_virus, digits=5),
            ))
            if i in mile_set
                push!(conv_mile_rows, (
                    Model = spec.id,
                    N_draws = i,
                    Best_Total_Score = round(bm.total_score, digits=5),
                    Best_NRMSE_host = round(bm.nrmse_host, digits=5),
                    Best_NRMSE_virus = round(bm.nrmse_virus, digits=5),
                    Best_R2_host = round(bm.r2_host, digits=5),
                    Best_R2_virus = round(bm.r2_virus, digits=5),
                ))
            end
            grid_ptr += 1
        end
    end

    # Baseline 10k metrics (exact verification against original manuscript!)
    n_sol_10k, n_pass_10k = count_passed(r30k[1:10_000])
    bi_10k = best_valid_index(r30k[1:10_000])
    m_10k_exact = evaluate_params(spec, p30k[bi_10k]; exact_saveat01=true)
    bf_10k = boundary_flags(spec, p30k[bi_10k], BOUNDS_ORIG)
    push_s2_row!(s2_rows, spec, "Original_10k", 10_000, n_sol_10k, n_pass_10k, m_10k_exact, bf_10k)
    push_best_params!(best_param_rows, spec, "Original_10k", p30k[bi_10k], BOUNDS_ORIG, m_10k_exact)
    push_trajectory!(traj_rows, spec, "Original_10k", p30k[bi_10k])

    # 30k metrics
    n_sol_30k, n_pass_30k = count_passed(r30k)
    bi_30k = best_valid_index(r30k)
    m_30k_exact = evaluate_params(spec, p30k[bi_30k]; exact_saveat01=true)
    bf_30k = boundary_flags(spec, p30k[bi_30k], BOUNDS_ORIG)
    push_s2_row!(s2_rows, spec, "Original_30k", 30_000, n_sol_30k, n_pass_30k, m_30k_exact, bf_30k)

    @printf("       10k best=%.4f (pass=%d) | 30k best=%.4f (pass=%d)\n",
            m_10k_exact.total_score, n_pass_10k, m_30k_exact.total_score, n_pass_30k)

    # ------------------------------------------------------------------
    # ANALYSIS 1B: 5 independent repeats of n = 10,000 draws
    # ------------------------------------------------------------------
    print("  [1B] Running 5 independent repeats of 10,000 draws... ")
    t0 = time()
    for (ri, sd) in enumerate(REPEAT_SEEDS)
        if sd == 42
            n_sol_r, n_pass_r = n_sol_10k, n_pass_10k
            mr = m_10k_exact
        else
            pr, rr = run_random_ensemble(spec, BOUNDS_ORIG, 10_000, sd)
            n_sol_r, n_pass_r = count_passed(rr)
            bir = best_valid_index(rr)
            mr = evaluate_params(spec, pr[bir]; exact_saveat01=true)
        end
        push!(repeat_rows, (
            Model = spec.id,
            Repeat_ID = ri,
            Seed = sd,
            N_solved = n_sol_r,
            N_passed = n_pass_r,
            Pass_rate_pct = round(100.0 * n_pass_r / max(n_sol_r, 1), digits=2),
            Best_Total_Score = round(mr.total_score, digits=5),
            Best_NRMSE_host = round(mr.nrmse_host, digits=5),
            Best_NRMSE_virus = round(mr.nrmse_virus, digits=5),
            Best_R2_host = round(mr.r2_host, digits=5),
            Best_R2_virus = round(mr.r2_virus, digits=5),
        ))
    end
    @printf("done in %.1f s\n", time() - t0)

    # ------------------------------------------------------------------
    # ANALYSIS 2: Formal 30-start bounded optimization (Original bounds)
    # ------------------------------------------------------------------
    print("  [2 ] Running 30-start bounded optimization (Original bounds)... ")
    t0 = time()
    valid_idx_30k = [i for i in 1:30_000 if r30k[i].ok]
    sort!(valid_idx_30k, by = i -> r30k[i].total_score)
    top15_orig = [p30k[i] for i in valid_idx_30k[1:min(15, length(valid_idx_30k))]]
    opt_orig = run_multistart_optimization(spec, BOUNDS_ORIG, top15_orig, 15, 15, 1000)
    bf_opt_orig = boundary_flags(spec, opt_orig.best_p, BOUNDS_ORIG)
    n_near_orig = count(s -> s <= opt_orig.metrics.total_score * 1.05, opt_orig.stage_a_scores)
    push_s2_row!(s2_rows, spec, "Original_Optimized", 30, 30, 0, opt_orig.metrics, bf_opt_orig;
                 is_optim=true, starts_near_best="$(n_near_orig)/30")
    push_best_params!(best_param_rows, spec, "Original_Optimized", opt_orig.best_p, BOUNDS_ORIG, opt_orig.metrics)
    push_trajectory!(traj_rows, spec, "Original_Optimized", opt_orig.best_p)
    for s in 1:length(opt_orig.stage_a_scores)
        push!(multistart_rows, (
            Model = spec.id, Condition = "Original_Optimized", Start_ID = s,
            Start_Type = opt_orig.start_types[s],
            StageA_Score = round(opt_orig.stage_a_scores[s], digits=5),
            F_calls = opt_orig.stage_a_calls[s],
            Converged = opt_orig.stage_a_conv[s],
        ))
    end
    @printf("done in %.1f s | best=%.4f (NRMSE_h=%.4f, NRMSE_v=%.4f) | bounds: %s\n",
            time() - t0, opt_orig.metrics.total_score, opt_orig.metrics.nrmse_host,
            opt_orig.metrics.nrmse_virus, bf_opt_orig)

    # ------------------------------------------------------------------
    # ANALYSIS 3A: Mechanism-expanded bounds (Ext3A: 10k random + 30-start optim)
    # ------------------------------------------------------------------
    print("  [3A] Running Ext3A (mechanism bounds): 10k random + 30-start optim... ")
    t0 = time()
    p3a, r3a = run_random_ensemble(spec, BOUNDS_EXT3A, 10_000, 42)
    n_sol_3a, n_pass_3a = count_passed(r3a)
    bi_3a = best_valid_index(r3a)
    m_3a_rand = evaluate_params(spec, p3a[bi_3a]; exact_saveat01=true)
    bf_3a_rand = boundary_flags(spec, p3a[bi_3a], BOUNDS_EXT3A)
    push_s2_row!(s2_rows, spec, "Ext3A_Mech_10k", 10_000, n_sol_3a, n_pass_3a, m_3a_rand, bf_3a_rand)

    valid_3a = [i for i in 1:10_000 if r3a[i].ok]
    sort!(valid_3a, by = i -> r3a[i].total_score)
    top15_3a = [p3a[i] for i in valid_3a[1:min(15, length(valid_3a))]]
    opt_3a = run_multistart_optimization(spec, BOUNDS_EXT3A, top15_3a, 15, 15, 2000)
    bf_opt_3a = boundary_flags(spec, opt_3a.best_p, BOUNDS_EXT3A)
    n_near_3a = count(s -> s <= opt_3a.metrics.total_score * 1.05, opt_3a.stage_a_scores)
    push_s2_row!(s2_rows, spec, "Ext3A_Mech_Optimized", 30, 30, 0, opt_3a.metrics, bf_opt_3a;
                 is_optim=true, starts_near_best="$(n_near_3a)/30")
    push_best_params!(best_param_rows, spec, "Ext3A_Mech_Optimized", opt_3a.best_p, BOUNDS_EXT3A, opt_3a.metrics)
    push_trajectory!(traj_rows, spec, "Ext3A_Mech_Optimized", opt_3a.best_p)
    for s in 1:length(opt_3a.stage_a_scores)
        push!(multistart_rows, (
            Model = spec.id, Condition = "Ext3A_Mech_Optimized", Start_ID = s,
            Start_Type = opt_3a.start_types[s],
            StageA_Score = round(opt_3a.stage_a_scores[s], digits=5),
            F_calls = opt_3a.stage_a_calls[s],
            Converged = opt_3a.stage_a_conv[s],
        ))
    end
    @printf("done in %.1f s | 10k=%.4f (pass=%d), opt=%.4f | bounds: %s\n",
            time() - t0, m_3a_rand.total_score, n_pass_3a, opt_3a.metrics.total_score, bf_opt_3a)

    # ------------------------------------------------------------------
    # ANALYSIS 3B: Full-parameter expanded bounds (Ext3B: 10k random + 30-start optim)
    # ------------------------------------------------------------------
    print("  [3B] Running Ext3B (all-param bounds): 10k random + 30-start optim... ")
    t0 = time()
    p3b, r3b = run_random_ensemble(spec, BOUNDS_EXT3B, 10_000, 42)
    n_sol_3b, n_pass_3b = count_passed(r3b)
    bi_3b = best_valid_index(r3b)
    m_3b_rand = evaluate_params(spec, p3b[bi_3b]; exact_saveat01=true)
    bf_3b_rand = boundary_flags(spec, p3b[bi_3b], BOUNDS_EXT3B)
    push_s2_row!(s2_rows, spec, "Ext3B_All_10k", 10_000, n_sol_3b, n_pass_3b, m_3b_rand, bf_3b_rand)

    valid_3b = [i for i in 1:10_000 if r3b[i].ok]
    sort!(valid_3b, by = i -> r3b[i].total_score)
    top15_3b = [p3b[i] for i in valid_3b[1:min(15, length(valid_3b))]]
    opt_3b = run_multistart_optimization(spec, BOUNDS_EXT3B, top15_3b, 15, 15, 3000)
    bf_opt_3b = boundary_flags(spec, opt_3b.best_p, BOUNDS_EXT3B)
    n_near_3b = count(s -> s <= opt_3b.metrics.total_score * 1.05, opt_3b.stage_a_scores)
    push_s2_row!(s2_rows, spec, "Ext3B_All_Optimized", 30, 30, 0, opt_3b.metrics, bf_opt_3b;
                 is_optim=true, starts_near_best="$(n_near_3b)/30")
    push_best_params!(best_param_rows, spec, "Ext3B_All_Optimized", opt_3b.best_p, BOUNDS_EXT3B, opt_3b.metrics)
    push_trajectory!(traj_rows, spec, "Ext3B_All_Optimized", opt_3b.best_p)
    for s in 1:length(opt_3b.stage_a_scores)
        push!(multistart_rows, (
            Model = spec.id, Condition = "Ext3B_All_Optimized", Start_ID = s,
            Start_Type = opt_3b.start_types[s],
            StageA_Score = round(opt_3b.stage_a_scores[s], digits=5),
            F_calls = opt_3b.stage_a_calls[s],
            Converged = opt_3b.stage_a_conv[s],
        ))
    end
    @printf("done in %.1f s | 10k=%.4f (pass=%d), opt=%.4f | bounds: %s\n",
            time() - t0, m_3b_rand.total_score, n_pass_3b, opt_3b.metrics.total_score, bf_opt_3b)

    @printf("  --> Model %s total elapsed: %.1f s\n", spec.id, time() - t_m)
end

# ==============================================================================
# 8. Build Supplementary Table S1 (Parameter ranges & biological justification)
# ==============================================================================
s1_df = DataFrame([
    (Parameter="ξ", Description="Fraction of adsorbed phages establishing productive infection", Units="unitless",
     Reference_value="0.4", Models="Adsorption, Combined",
     Original_range="[0.20, 0.60]", Ext3A_Mech_range="[0.05, 0.80]", Ext3B_All_range="[0.05, 0.80]",
     Justification="Plaque-assay measurements yield 6.47%–16.15% (Fig. 3A; conservative lower bound due to filtration/plating loss); Ext3A/3B lower bound 0.05 directly encompasses experimental observations.",
     Source="This study (Fig. 3A)"),
    (Parameter="μ_re", Description="Relative growth factor of resistant cells (cost of resistance)", Units="unitless",
     Reference_value="0.5", Models="Resistance, Combined",
     Original_range="[0.30, 0.70]", Ext3A_Mech_range="[0.10, 0.90]", Ext3B_All_range="[0.10, 0.90]",
     Justification="Phage-resistant Prochlorococcus mutants exhibit reduced growth rates relative to wild type; Ext3A/3B spans 10%–90% of wild-type growth.",
     Source="Avrani et al. (2011); This study"),
    (Parameter="λe", Description="Population-level effective eclipse-stage residence time", Units="h",
     Reference_value="35", Models="Eclipse, Combined",
     Original_range="[25.0, 45.0]", Ext3A_Mech_range="[15.0, 60.0]", Ext3B_All_range="[15.0, 60.0]",
     Justification="Effective multi-cycle residence time under 14:10 L:D batch culture (dark-phase arrest extends effective latency beyond single-cycle 5.5 h one-step assay in Fig. 4B) while preserving λe > λl asymmetry.",
     Source="Liu et al. (2019); Demory et al. (2020); This study (Fig. 4B)"),
    (Parameter="λl", Description="Population-level effective lysis-stage residence time", Units="h",
     Reference_value="30", Models="Eclipse, Combined",
     Original_range="[20.0, 40.0]", Ext3A_Mech_range="[10.0, 55.0]", Ext3B_All_range="[10.0, 55.0]",
     Justification="Effective post-assembly lysis residence time under diel batch culture; shorter than λe consistent with Fig. 4B.",
     Source="Liu et al. (2019); Demory et al. (2020); This study (Fig. 4B)"),
    (Parameter="λ", Description="Single-stage residence time parameter in two-compartment serial latent models (mean total latent delay = 2λ)", Units="h",
     Reference_value="65", Models="HighMOI, Adsorption, Resistance",
     Original_range="[45.0, 85.0]", Ext3A_Mech_range="[22.5, 115.0]", Ext3B_All_range="[22.5, 115.0]",
     Justification="In single-parameter latent models, E and I compartments each exit at rate 1/λ (mean total delay 2λ); Ext3A/3B lowers λ to 22.5 h (-50%) so 2λ ≥ 45 h aligns directly with λe + λl.",
     Source="Demory et al. (2020); This study"),
    (Parameter="ω", Description="Host basal (non-viral) mortality rate", Units="h⁻¹",
     Reference_value="0.0015", Models="All 5 models",
     Original_range="[0.001, 0.002]", Ext3A_Mech_range="[0.001, 0.002]", Ext3B_All_range="[0.00075, 0.00225]",
     Justification="Literature estimate for Prochlorococcus MED4 basal mortality in culture (~0.024–0.048 d⁻¹); Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
    (Parameter="ϕ", Description="Phage adsorption rate constant", Units="mL h⁻¹",
     Reference_value="2.0e-9", Models="All 5 models",
     Original_range="[1.0e-9, 3.0e-9]", Ext3A_Mech_range="[1.0e-9, 3.0e-9]", Ext3B_All_range="[0.5e-9, 3.5e-9]",
     Justification="Published P-SSP7–MED4 adsorption rate range; Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020); Liu et al. (2019)"),
    (Parameter="β", Description="Burst size (progeny phages per lysed host)", Units="unitless",
     Reference_value="200", Models="All 5 models",
     Original_range="[150.0, 250.0]", Ext3A_Mech_range="[150.0, 250.0]", Ext3B_All_range="[125.0, 275.0]",
     Justification="Consistent with qPCR-measured P-SSP7 burst yield in MED4; Ext3B expands half-width by +50%.",
     Source="Liu et al. (2019); Demory et al. (2020)"),
    (Parameter="μmax", Description="Maximum host growth rate at optimal irradiance", Units="h⁻¹",
     Reference_value="0.025", Models="All 5 models",
     Original_range="[0.015, 0.035]", Ext3A_Mech_range="[0.015, 0.035]", Ext3B_All_range="[0.010, 0.040]",
     Justification="Typical Prochlorococcus MED4 maximum growth rate (~0.36–0.84 d⁻¹); Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
    (Parameter="Lopt", Description="Optimal irradiance for host growth", Units="μmol s⁻¹ m⁻²",
     Reference_value="45.78", Models="All 5 models",
     Original_range="[35.0, 55.0]", Ext3A_Mech_range="[35.0, 55.0]", Ext3B_All_range="[30.0, 60.0]",
     Justification="Calibrated light-response optimum for MED4 under batch culture irradiance (35 μmol s⁻¹ m⁻²); Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
    (Parameter="KL", Description="Half-saturation cumulative light threshold for cell division", Units="μmol s⁻¹ m⁻²",
     Reference_value="255.0", Models="All 5 models",
     Original_range="[200.0, 310.0]", Ext3A_Mech_range="[200.0, 310.0]", Ext3B_All_range="[172.5, 337.5]",
     Justification="Diel light-threshold parameter controlling synchronized division timing; Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
    (Parameter="α", Description="Initial slope of host light-response curve", Units="h⁻¹ (μmol s⁻¹ m⁻²)⁻¹",
     Reference_value="6.1e-4", Models="All 5 models",
     Original_range="[4.0e-4, 8.0e-4]", Ext3A_Mech_range="[4.0e-4, 8.0e-4]", Ext3B_All_range="[3.0e-4, 9.0e-4]",
     Justification="Light-response initial slope for MED4; Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
    (Parameter="K", Description="Host carrying capacity", Units="cells mL⁻¹",
     Reference_value="2.8e9", Models="All 5 models",
     Original_range="[2.0e9, 4.0e9]", Ext3A_Mech_range="[2.0e9, 4.0e9]", Ext3B_All_range="[1.5e9, 4.5e9]",
     Justification="Stationary-phase density of uninfected MED4 batch cultures; Ext3B expands half-width by +50%.",
     Source="Liu et al. (2019); Demory et al. (2020)"),
    (Parameter="δ", Description="Free phage decay rate", Units="h⁻¹",
     Reference_value="6.0e-4", Models="All 5 models",
     Original_range="[4.0e-4, 8.0e-4]", Ext3A_Mech_range="[4.0e-4, 8.0e-4]", Ext3B_All_range="[3.0e-4, 9.0e-4]",
     Justification="Dark/culture cyanophage decay rate (~0.01–0.02 d⁻¹); Ext3B expands half-width by +50%.",
     Source="Demory et al. (2020)"),
])

# ==============================================================================
# 9. Write all CSV outputs to V2/revised/
# ==============================================================================
CSV.write(joinpath(OUT_DIR, "convergence_30k_curves.csv"), DataFrame(conv_curve_rows))
CSV.write(joinpath(OUT_DIR, "convergence_milestones.csv"), DataFrame(conv_mile_rows))
CSV.write(joinpath(OUT_DIR, "repeats_5x10k_summary.csv"), DataFrame(repeat_rows))
CSV.write(joinpath(OUT_DIR, "Supplementary_Table_S1_parameter_bounds.csv"), s1_df)
CSV.write(joinpath(OUT_DIR, "Supplementary_Table_S2_model_comparison.csv"), DataFrame(s2_rows))
CSV.write(joinpath(OUT_DIR, "optimized_best_parameters.csv"), DataFrame(best_param_rows))
CSV.write(joinpath(OUT_DIR, "multistart_diagnostics.csv"), DataFrame(multistart_rows))
CSV.write(joinpath(OUT_DIR, "optimized_trajectories.csv"), DataFrame(traj_rows))

println("\n" * "=" ^ 80)
@printf("ALL VALIDATION ANALYSES COMPLETED in %.1f seconds (%.2f min)\n",
        time() - t_global_start, (time() - t_global_start) / 60.0)
println("=" ^ 80)

# Print compact summary table
s2_df = DataFrame(s2_rows)
println("\n--- Compact Summary: Total Score across Conditions ---")
for spec in MODELS
    sub = filter(r -> r.Model == spec.id, s2_df)
    vals = Dict(r.Condition => r.Total_Score for r in eachrow(sub))
    @printf("%-11s | 10k=%.4f | 30k=%.4f | OrigOpt=%.4f | Ext3A_10k=%.4f | Ext3A_Opt=%.4f | Ext3B_10k=%.4f | Ext3B_Opt=%.4f\n",
            spec.id,
            vals["Original_10k"], vals["Original_30k"], vals["Original_Optimized"],
            vals["Ext3A_Mech_10k"], vals["Ext3A_Mech_Optimized"],
            vals["Ext3B_All_10k"], vals["Ext3B_All_Optimized"])
end

println("\n--- 5 x 10k Repeats Summary (Original bounds) ---")
rep_df = DataFrame(repeat_rows)
for spec in MODELS
    sub = filter(r -> r.Model == spec.id, rep_df)
    sc = sub.Best_Total_Score
    @printf("%-11s | mean=%.4f ± %.4f | min=%.4f | max=%.4f\n",
            spec.id, mean(sc), std(sc), minimum(sc), maximum(sc))
end
