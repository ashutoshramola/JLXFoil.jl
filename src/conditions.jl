# SPDX-License-Identifier: GPL-2.0-or-later
# Compressibility: how the Mach and Reynolds numbers enter the boundary layer and the pressures.

const MAX_MACH = 0.99

"The Mach number at the lift coefficient `cl`, as `mach_type` sets it. At most $(MAX_MACH)."
function mach_at(s::Settings{T}, cl) where {T}
    s.mach_type == 2 || return s.mach * one(cl)
    return min(s.mach / sqrt(max(cl, T(1e-6))), T(MAX_MACH))
end

"The Reynolds number at the lift coefficient `cl`, as `re_type` sets it. At most 100 times the setting."
function reynolds_at(s::Settings{T}, cl) where {T}
    s.re_type == 1 && return s.reynolds * one(cl)
    lift = max(cl, T(1e-6))
    return s.reynolds * min(s.re_type == 2 ? 1 / sqrt(lift) : 1 / lift, 100)
end

"""
    Conditions(settings, cl)

Properties of the oncoming flow that the boundary layer depends on. All speeds are relative to the freestream.
"""
struct Conditions{T<:Real}
    mach::T
    reynolds::T
    karman_tsien::T    # parameter of the Karman-Tsien correction
    heating::T         # 1 / stagnation enthalpy
    density::T         # stagnation density / freestream density
    re::T              # Reynolds number with the viscosity at the stagnation temperature
    g::T               # ratio of the specific heats, minus 1
    sutherland::T
    ncrit::T
    model::Int         # of the amplification
end

precision_of(flow::Conditions) = precision_of(flow.mach)

Conditions(s::Settings, cl) = Conditions(s, mach_at(s, cl), reynolds_at(s, cl))
function Conditions(s::Settings, mach, reynolds)
    g = s.gamma_gas - 1
    stagnation = 1 + g / 2 * mach^2
    heating = g * mach^2 / stagnation
    return Conditions(promote(mach, reynolds, (mach / (1 + sqrt(1 - mach^2)))^2, heating, stagnation^(1 / g),
                              reynolds * viscosity(1 - heating / 2, s.hvrat), g, s.hvrat, s.ncrit)..., s.amplification_model)
end

"Sutherland's law: viscosity at a temperature given relative to the stagnation temperature."
viscosity(temperature, sutherland) = temperature * sqrt(temperature) * (1 + sutherland) / (temperature + sutherland)

"The compressible flow's speed for a speed `u` of the incompressible solution (Karman-Tsien). `NaN` if that is too large."
function compressible(flow::Conditions, u)
    left = 1 - flow.karman_tsien * u^2
    return left > 0 ? u * (1 - flow.karman_tsien) / left : u * oftype(left, NaN)
end

"Pressure coefficient for a speed `u` of the incompressible solution (Karman-Tsien)."
function pressure(mach, u)
    beta = sqrt(1 - mach^2)
    cp = 1 - u^2
    return cp / (beta + mach^2 / (1 + beta) / 2 * cp)
end

"False where the flow is too fast for the correction."
is_valid_speed(mach, u) = pressure(mach, u) * (1 - u^2) >= 0
