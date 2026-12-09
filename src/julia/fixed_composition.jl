"""
    fluid = FixedComposition(binary_fluid, q)

Return the single-component fluid that is the binary fluid `binary_fluid` (a `NonlinearBinaryFluid`, a
`TEOS10Seawater`, ...) at the fixed composition `q` [kg/kg], e.g. seawater of uniform salinity whose salt is not
followed. `q` is converted to the float type of `binary_fluid`.

Its thermodynamic potential is the specific enthalpy of the binary fluid at `q`,

    h(p, consvar) = h_binary(p, consvar, q),

so that all its state functions are those of the binary fluid at `q`: the conservative variable `consvar`, its units
and its conjugate variable `(∂h/∂consvar)_p` are those of `binary_fluid`, and the state functions take the state
variables of a single-component fluid, `fluid(:p, :consvar)`, `fluid(:v, :consvar)`, `fluid(:p, :T)`, ... The fluid is
valid wherever `binary_fluid` is valid at `q`.

`volume_functions` returns `(v, ∂v/∂p, ∂v/∂consvar)` and `exner_functions` returns `(h, v, conjvar)`, as for any
single-component fluid. `heat_capacity`, `T (∂s/∂T)_p` [J kg⁻¹ K⁻¹], is also available, since the heat flux of a
fluid depends on it. The functions of the composition (`modified_chemical_potential`, `dcons_dq`,
`chemical_potential`, `chemical_potential_derivatives`) are not: the composition does not vary.
"""
struct FixedComposition{F, Fluid<:BinaryFluid{F}} <: SimpleFluid{F}
    fluid::Fluid    # the binary fluid
    q::F            # its fixed composition [kg/kg]
end
FixedComposition(fluid::BinaryFluid{F}, q) where {F} = FixedComposition{F, typeof(fluid)}(fluid, F(q))

# the state functions of a FixedComposition: those of a single-component fluid, and the heat capacity
state_functions(::FixedComposition) = (; all_state_functions()..., heat_capacity)

# the state of the binary fluid: the state variables of `state`, and the composition q of the fluid,
# e.g. (; p, consvar) → (; p, consvar, q)
@inline with_composition(fluid::FixedComposition, state::NamedTuple) = (; state..., q = fluid.q)

# each state function, from each set of state variables of a single-component fluid: that of the binary fluid at q.
# Methods for each set of state variables, rather than for any `NamedTuple`, are more specific than the methods of
# `SimpleFluid` (e.g. `temperature(::SimpleFluid, (p, T)::PT) = T`), which would otherwise be ambiguous with them.
for fun in (setdiff(propertynames(all_state_functions()), (:volume_functions, :exner_functions))..., :heat_capacity),
    State in (:PV, :PT, :PS, :PCons, :VT, :VS, :VCons)
    @eval @inline $fun(fluid::FixedComposition, state::$State) = $fun(fluid.fluid, with_composition(fluid, state))
end

# v and its derivatives in (p, consvar): those of the binary fluid, without ∂v/∂q (and h, v, conjvar = ∂h/∂consvar)
for State in (:PV, :PT, :PS, :PCons, :VT, :VS, :VCons)
    @eval @inline function volume_functions(fluid::FixedComposition, state::$State)
        v, dv_dp, dv_dconsvar = volume_functions(fluid.fluid, with_composition(fluid, state))
        return v, dv_dp, dv_dconsvar
    end
    @eval @inline function exner_functions(fluid::FixedComposition, state::$State)
        h, v, conjvar = exner_functions(fluid.fluid, with_composition(fluid, state))
        return h, v, conjvar
    end
end
