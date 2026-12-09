using Test, ForwardDiff
using ClimFluids
using ClimFluids: FixedComposition, NonlinearBinaryFluid, TEOS10Seawater

# the binary fluids, each with each of its conservative variables, in the float type F
nonlinear_binary_fluid(consvar, F) = NonlinearBinaryFluid(consvar, map(F, (; Cp0 = 4000, p0 = 1.1e5, T0 = 300, q0 = 0.035,
    v0 = 1e-3, α_p = 1e-9, α_T = 2e-4, α_q = 0.8, α_TT = 1e-5, γ = 1e-8, M_s = 3.14038218e-2, R = 8.31446261815324)))
binary_fluids(F) = (
    (nonlinear_binary_fluid(consvar, F) for consvar in (:entropy, :potential_temperature))...,
    (TEOS10Seawater(consvar; F) for consvar in (:conservative_temperature, :potential_temperature, :entropy))...)

# the states of a single-component fluid at (p, T), from each set of its state variables
function states(fluid, p, T)
    fluid_pT = fluid(:p, :T)
    v, consvar, s = fluid_pT.specific_volume(p, T), fluid_pT.conservative_variable(p, T), fluid_pT.specific_entropy(p, T)
    return ((; p, v), (; p, T), (; p, s), (; p, consvar), (; v, T), (; v, s), (; v, consvar))
end

# the bytes allocated by a call, behind a function barrier, so that the call is compiled for the types of its arguments
allocations(fun, fluid, state) = (fun(fluid, state); @allocated fun(fluid, state))

# compositions [kg/kg]: none (pure water for TEOS10Seawater), oceanic, and the upper limit of validity of TEOS10Seawater
const COMPOSITIONS = (0.0, 0.035, 0.042)

@testset "FixedComposition" begin

    @testset "interface: $(nameof(typeof(binary)))" for binary in binary_fluids(Float64)
        fluid = FixedComposition(binary, 0.035)
        @test fluid isa ClimFluids.SimpleFluid{Float64}
        @test components(fluid) == 1
        @test eltype(fluid) == Float64
        # q is converted to the float type of the binary fluid
        @test FixedComposition(binary, 35 // 1000).q === 0.035
        # the heat capacity is a state function; the functions of the composition are not
        @test fluid(:p, :consvar).heat_capacity isa ClimFluids.StateFunction
        for fun in (:modified_chemical_potential, :dcons_dq, :chemical_potential, :chemical_potential_derivatives)
            @test_throws AssertionError getproperty(fluid(:p, :consvar), fun)
        end
        # the state variables of a binary fluid are not those of a single-component fluid
        @test_throws MethodError fluid(:p, :consvar, :q)
    end

    # every state function, from every set of state variables, is that of the binary fluid at q, including where the
    # functions of the composition of the binary fluid are singular (q = 0). The binary fluids are compiled with fastmath,
    # so that the compiler may contract the operations differently once ∂v/∂q is dropped, and the inversions behind the
    # states (v, ·) and (·, T) may stop at a slightly different point: equal to round-off, not to the last bit.
    @testset "the binary fluid at q = $q: $(nameof(typeof(binary)))" for binary in binary_fluids(Float64), q in COMPOSITIONS
        fluid = FixedComposition(binary, q)
        for state in states(fluid, 2e5, 283.0), (name, fun) in pairs(ClimFluids.state_functions(fluid))
            value = fun(fluid, state)
            binary_value = fun(binary, (; state..., q))
            binary_value = name == :volume_functions ? binary_value[1:3] : binary_value    # without ∂v/∂q
            @test all(map((a, b) -> isapprox(a, b; rtol = 1e3eps()), value, binary_value))
            @test all(isfinite, value)
        end
    end

    # consistency between the state variables, and the derivatives of h and v against ForwardDiff
    @testset "ClimFluids.test_fluid at q = $q: $(nameof(typeof(binary)))" for binary in binary_fluids(Float64), q in COMPOSITIONS
        ClimFluids.test_fluid(FixedComposition(binary, q), 2e5, 283.0)
        ClimFluids.test_fluid(FixedComposition(binary, q), 5e7, 275.0)
    end

    # the heat capacity is T (∂s/∂T)_p
    @testset "heat capacity at q = $q: $(nameof(typeof(binary)))" for binary in binary_fluids(Float64), q in COMPOSITIONS
        fluid = FixedComposition(binary, q)
        p, T = 2e5, 283.0
        consvar = fluid(:p, :T).conservative_variable(p, T)
        @test fluid(:p, :consvar).heat_capacity(p, consvar) ≈
              T * ForwardDiff.derivative(T -> fluid(:p, :T).specific_entropy(p, T), T) rtol = 1e-9
    end

    # the state functions are in the float type of the binary fluid. BigFloat arithmetic is slow: from fewer states, and
    # for TEOS10Seawater with one conservative variable (the generic float type of each is tested in teos10.jl)
    @testset "in $F: $(nameof(typeof(binary)))" for F in (Float32, BigFloat), binary in binary_fluids(F)
        binary isa TEOS10Seawater && F == Float32 && continue    # TEOS10Seawater is not tested in Float32
        binary isa TEOS10Seawater{:conservative_temperature} || binary isa NonlinearBinaryFluid || F != BigFloat || continue
        fluid = FixedComposition(binary, F(0.035))
        @test eltype(fluid) == F
        p, T = F(2e5), F(283)
        all_states = states(fluid, p, T)
        for state in (F == BigFloat ? all_states[[2, 4, 7]] : all_states), fun in ClimFluids.state_functions(fluid)
            @test all(x -> x isa F, fun(fluid, state))
        end
        # The pressure from (v, consvar) inverts the specific volume from (p, consvar) to the precision allowed by the
        # compressibility: a liquid's v changes by ∂v/∂p δp, so that an error eps(F) v in v is one of eps(F) v / |∂v/∂p|
        # in p, about 100 Pa in Float32 (1 cm of water), 2e-7 Pa in Float64.
        consvar = fluid(:p, :T).conservative_variable(p, T)
        v, dv_dp = fluid(:p, :consvar).volume_functions(p, consvar)
        @test fluid(:v, :consvar).pressure(v, consvar) ≈ p atol = 4eps(F) * v / abs(dv_dp)
    end

    # forwarding to the binary fluid allocates nothing
    @testset "allocations: $(nameof(typeof(binary)))" for binary in binary_fluids(Float64)
        fluid = FixedComposition(binary, 0.035)
        for state in states(fluid, 2e5, 283.0), fun in ClimFluids.state_functions(fluid)
            @test allocations(fun, fluid, state) == 0
        end
    end
end
