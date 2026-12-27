# SPDX-License-Identifier: GPL-2.0-or-later
# The empirical formulas for boundary layers (Drela and Giles, AIAA Journal 25, 1987). They take
#   hk  the kinematic shape parameter: displacement / momentum thickness, computed with constant density
#   rt  the Reynolds number based on the momentum thickness
#   m   the square of the Mach number at the edge of the boundary layer
# Derivatives are never written out: `linearize` finds them.

"What the flow in a boundary layer is like. Each has its own formulas."
abstract type Regime end
struct Laminar <: Regime end
struct Turbulent <: Regime end
struct WakeFlow <: Regime end      # turbulent, without a wall

"Kinematic shape parameter (Whitfield)."
@anyprecision kinematic_shape(h, m) = (h - 0.29m) / (1 + 0.113m)

"The thickness ratio that belongs to a kinematic shape parameter."
@anyprecision thickness_ratio(hk, m) = hk * (1 + 0.113m) + 0.29m

"The smallest kinematic shape parameter for which the formulas are used."
least_shape(::Union{Laminar,Turbulent}) = 105 // 100
least_shape(::WakeFlow) = 100005 // 100000

"Density thickness / momentum thickness (Whitfield)."
@anyprecision density_shape(hk, m) = m * (0.064 / (hk - 0.8) + 0.251)

# Kinetic energy thickness / momentum thickness

@anyprecision function energy_shape(::Laminar, hk, rt, m)
    d = hk - 4.35
    return hk < 4.35 ? (0.0111d^2 - 0.0278d^3) / (hk + 1) + 1.528 - 0.0002 * (d * hk)^2 : 0.015d^2 / hk + 1.528
end

@anyprecision function energy_shape(::Union{Turbulent,WakeFlow}, hk, rt, m)
    separated = rt > 400 ? 3 + 400 / rt : 4 * one(rt)
    r = max(rt, 200)
    hs = if hk < separated
        (0.5 - 4 / r) * ((separated - hk) / (separated - 1))^2 * 1.5 / (hk + 0.5)
    else
        d = hk - separated
        d^2 * (0.007 * log(r) / (d + 4 / log(r))^2 + 0.015 / hk)
    end
    return (hs + 1.5 + 4 / r + 0.028m) / (1 + 0.014m)
end

# Skin friction coefficient

@anyprecision function friction(::Laminar, hk, rt, m)
    return (hk < 5.5 ? 0.0727 * (5.5 - hk)^3 / (hk + 1) - 0.07 : 0.015 * (1 - 1 / (hk - 4.5))^2 - 0.07) / rt
end

"Coles' formula, without the limit for low Reynolds numbers."
@anyprecision function turbulent_friction(hk, rt, m)
    fc = sqrt(1 + 0.2m)
    log_rt = max(log(rt / fc), 3)
    return (0.3 * exp(max(-1.33hk, -20)) * (log_rt / 2.3026)^(-1.74 - 0.31hk) + 1.1e-4 * (tanh(4 - hk / 0.875) - 1)) / fc
end

friction(::Turbulent, hk, rt, m) = max(turbulent_friction(hk, rt, m), friction(Laminar(), hk, rt, m))
friction(::WakeFlow, hk, rt, m) = zero(hk)

# Dissipation coefficient, 2 CD / H*

@anyprecision function laminar_dissipation(hk, rt)
    d = hk - 4
    return (0.207 + (hk < 4 ? 0.00205 * (4 - hk)^5.5 : -0.0016d^2 / (1 + 0.02d^2))) / rt
end

@anyprecision function laminar_wake_dissipation(hk, rt)
    return 2.2 * (1 - 1 / hk)^2 / hk / (energy_shape(Laminar(), hk, rt, zero(hk)) * rt)
end

"The part of turbulent dissipation that comes from the outer layer."
@anyprecision outer_dissipation(shear, slip, hs, rt) = 2 / hs * (0.995 - slip) * (shear^2 + 0.15 * (0.995 - slip) / rt)

"The part that comes from the wall. The last factor reduces it for very small shape parameters."
@anyprecision function wall_dissipation(slip, hs, hk, rt, m)
    return turbulent_friction(hk, rt, m) * slip / hs * (1 + tanh((hk - 1) * log(rt) / 2.1)) / 2
end

dissipation(::Laminar, shear, slip, hs, hk, rt, m) = laminar_dissipation(hk, rt)
function dissipation(::Turbulent, shear, slip, hs, hk, rt, m)
    turbulent = wall_dissipation(slip, hs, hk, rt, m) + outer_dissipation(shear, slip, hs, rt)
    return max(turbulent, laminar_dissipation(hk, rt))
end
function dissipation(::WakeFlow, shear, slip, hs, hk, rt, m)
    return 2max(outer_dissipation(shear, slip, hs, rt), laminar_wake_dissipation(hk, rt))    # the wake has two halves
end

# Turbulent flow only. The rational numbers are constants that several formulas share.
const LOCUS_A = 67 // 10       # G = A * sqrt(1 + B * beta) + C / (H * rt * sqrt(cf / 2)), the equilibrium flows
const LOCUS_B = 3 // 4
const LOCUS_C = 18

"Speed at the edge of the wall layer / speed at the edge of the boundary layer."
@anyprecision function slip_speed(regime, h, hk, hs)
    slip = hs / 2 * (1 - (hk - 1) / (LOCUS_B * h))
    regime isa WakeFlow && return min(slip, 0.99995)
    return slip > 0.95 ? 0.98 * one(slip) : slip
end

"The shape parameter's excess over 1, less the wall layer's part of it."
@anyprecision wall_corrected(::Turbulent, hk, rt) = max(hk - 1 - LOCUS_C / rt, 0.01)
wall_corrected(::WakeFlow, hk, rt) = hk - 1

"Square root of the shear stress coefficient that the flow would have in equilibrium."
function equilibrium_shear(regime, h, hk, hs, rt, slip)
    return sqrt(hs * (hk - 1) * wall_corrected(regime, hk, rt)^2 / ((1 - slip) * h * hk^2) / (2 * LOCUS_A^2 * LOCUS_B))
end

"Boundary layer thickness (Green)."
@anyprecision layer_thickness(hk, θ, δ) = min((3.15 + 1.72 / (hk - 1)) * θ + δ, 12θ)

"Shear stress coefficient (square root) at the start of turbulent flow."
@anyprecision initial_shear(hk, equilibrium) = 1.8 * exp(-3.3 / (hk - 1)) * equilibrium

"""
    growth_rate(model, hk, θ, rt)

How fast the amplification exponent N of the most amplified disturbance grows with distance. `model` is the setting
`amplification_model`: 0 is the envelope method, 1 also follows separated profiles, where the envelope is too low.
"""
@anyprecision function growth_rate(model, hk, θ, rt)
    k = 1 / (hk - 1)
    log_rt = log10(rt)
    critical = 2.492 * k^0.43 + 0.7 * (tanh(14k - 9.24) + 1)
    rate = if log_rt < critical - 0.08
        zero(hk / θ)
    else
        ramp = min((log_rt - critical + 0.08) / 0.16, 1)
        slope = 0.028 * (hk - 1) - 0.0345 * exp(-(3.87k - 2.52)^2)
        shape = -0.05 + 2.7k - 5.5k^2 + 3k^3 + (model == 0 ? zero(k) : 0.1 * exp(-20k))
        shape * slope / θ * ramp^2 * (3 - 2ramp)
    end
    (model == 0 || hk < 3.5) && return rate
    blend = min((hk - 3.5) / 0.5, 1)
    separated = max((0.086 * tanh(1.2 * (log_rt - 0.3 - 0.35 * exp(-0.15 * (hk - 5)))) - 0.25 * k^1.5) / θ, 0)
    return rate + blend^2 * (3 - 2blend) * (separated - rate)
end
