using Test
using ForwardDiff
using ClimFluids

function test()
    params_gas = (kappa = 2 / 7, Cp = 1000, p0 = 1e5, T0 = 300, nu = 0.1)
    params_gas = (kappa0 = params_gas.kappa, Cp0 = params_gas.Cp, params_gas...)
    params_water = (Cp0 = 4000, p0 = 1.1e5, T0 = 300, q0 = 35, v0 = 1e-3, α_p = 1e-9, α_T = 2e-4, α_q = 1e-3, α_TT = 1e-5, γ = 1e-8, μ0 = 0., M_s = 3.14038218e-2, R = 8.31446261815324)

    p, T, q = 1.e5, 295, 34

    # gas:
    IPG = ClimFluids.IdealPerfectGas
    CPV = ClimFluids.VarCpPerfectGas
    
    # liquid:
    NBF = ClimFluids.NonlinearBinaryFluid
    
    consvars_single_gas = Dict( IPG => (:temperature, :entropy, :enthalpy), 
                                CPV => (:temperature,))
    consvars_binary_liquid = Dict( NBF => (:entropy, :potential_temperature))
    
    prec = Float64
    params_gas      = map(prec, params_gas)
    params_water    = map(prec, params_water)
    params_gas      = (; prec, params_gas...)
    params_water    = (; prec, params_water...)

    p, T, q = map(prec, (p, T, q))

    for Fluid in keys(consvars_single_gas)
        for consvar in consvars_single_gas[Fluid]
            ClimFluids.test_fluid(Fluid((; consvar, params_gas...)), p, T)
        end
    end
    for Fluid in keys(consvars_binary_liquid)
        for consvar in consvars_binary_liquid[Fluid]
            ClimFluids.test_fluid(Fluid((; consvar, params_water...)), p, T, q)
        end
    end
end


test()

# the state functions of a NonlinearBinaryFluid are in the float type of its parameters
@testset "NonlinearBinaryFluid in $F" for F in (Float32, BigFloat), consvar in (:entropy, :potential_temperature)
    params = (; Cp0 = 4000, p0 = 1.1e5, T0 = 300, q0 = 0.035, v0 = 1e-3, α_p = 1e-9, α_T = 2e-4, α_q = 0.8, α_TT = 1e-5, γ = 1e-8,
              M_s = 3.14038218e-2, R = 8.31446261815324)
    fluid = ClimFluids.NonlinearBinaryFluid(consvar, map(F, params))
    p, T, q = F(1e5), F(295), F(0.034)
    c = fluid(:p, :T, :q).conservative_variable(p, T, q)
    @test c isa F
    @test all(x -> x isa F, (fluid(:p, :consvar, :q).specific_enthalpy(p, c, q), fluid(:p, :consvar, :q).specific_volume(p, c, q),
                             fluid(:p, :consvar, :q).temperature(p, c, q), fluid(:p, :consvar, :q).conjugate_variable(p, c, q),
                             fluid(:p, :T, :q).sound_speed2(p, T, q), fluid(:v, :consvar, :q).pressure(F(1e-3), c, q)))
    @test all(x -> x isa F, fluid(:p, :consvar, :q).volume_functions(p, c, q))
    # the chemical potential, directly and as the first of its derivatives, from (p, T, q) and (p, consvar, q)
    μ = fluid(:p, :T, :q).chemical_potential(p, T, q)
    @test μ isa F
    @test μ == fluid(:p, :T, :q).chemical_potential_derivatives(p, T, q)[1]
    @test fluid(:p, :consvar, :q).chemical_potential(p, c, q) ≈ μ
end

include("teos10.jl")
include("fixed_composition.jl")
