using Test
using Distributed

"""
The cost formulas both Benders loops share (scenario_objectives, expected_cost,
risk_weighted_cost, master_lower_bound in src/model/benders/algorithm.jl) must give exactly the
values of the inline formulas they replaced, bit for bit, or every bound and gap would shift.

Usage, from a REPL that already ran include("experiments/MGA_Tests.jl"):
  include("tests/benders_cost_tests.jl")
"""

isdefined(Main, :run_stochastic_exploration_risk_pareto) || include(joinpath(@__DIR__, "..", "experiments", "MGA_Tests.jl"))
using Random

@testset "Benders cost formulas" begin
    rng = Xoshiro(7)
    for (S, F, K) in ((1, 1, 1), (3, 2, 4), (5, 5, 5), (2, 1, 3))
        P, P_f, P_k = normalize(rand(rng, S), 1), normalize(rand(rng, F), 1), normalize(rand(rng, K), 1)
        outputs = [Dict("SP objective" => 1e9 * rand(rng)) for s in 1:S, f in 1:F, k in 1:K]
        θ = scenario_objectives(outputs, S, F, K)
        @test θ == reshape([outputs[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K], (S, F, K))
        # === compares the Float64 bits
        @test expected_cost(θ, P, P_f, P_k) === sum(P[s]*P_f[f]*P_k[k]*outputs[s,f,k]["SP objective"] for s in 1:S, f in 1:F, k in 1:K)

        scale, w = 1e5, rand(rng)
        ev, cvar, inv = expected_cost(θ, P, P_f, P_k)/scale, compute_cvar(θ, P, P_f, P_k, 0.05)/scale, 1e4 * rand(rng)
        @test risk_weighted_cost(inv, ev, cvar, w) === w*ev + (1-w)*cvar + inv

        out = Dict("Expected alpha" => 1e9 * rand(rng), "CVaR term" => 2e9 * rand(rng), "Inv_cost" => 3e9 * rand(rng))
        alpha_ev, u_cvar = out["Expected alpha"]/scale, out["CVaR term"]/scale
        risk_adjusted_LB = w*alpha_ev + (1-w)*u_cvar
        @test master_lower_bound(out, w, scale) === risk_adjusted_LB + out["Inv_cost"]/scale
        @test master_lower_bound(out, 1.0, scale) === alpha_ev + out["Inv_cost"]/scale
        @test master_lower_bound(Dict("Expected alpha" => 5.0, "CVaR term" => 0, "Inv_cost" => 7.0), 1.0, 1.0) === 12.0 # w = 1 never reads the CVaR term's value
    end
end
