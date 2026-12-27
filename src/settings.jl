# SPDX-License-Identifier: GPL-2.0-or-later

"""
Everything the user can choose. The defaults are XFOIL's.

A `Solver` keeps its own copy, which may be changed through `sol.settings`. Changes take effect at the next
point. Changing a paneling setting builds new panels, which also forgets the boundary layer.

XFOIL's `TYPE` command sets `re_type` and `mach_type` together: TYPE 1 is the default, TYPE 2 (fixed lift) is
`re_type = 2, mach_type = 2`, and TYPE 3 (fixed lift and speed, varying chord) is `re_type = 3, mach_type = 1`.
"""
Base.@kwdef mutable struct Settings{T<:Real}
    # paneling
    npanel::Int = 160                       # number of panel nodes
    bunching::T = 1.0                       # how strongly curvature attracts nodes
    te_density::T = 0.15                    # panel density at the trailing edge / at the leading edge
    refine_density::T = 0.2                 # panel density in the refined areas / at the leading edge
    refine_top::NTuple{2,T} = (1.0, 1.0)    # refined area on the top side, from and to x/c
    refine_bottom::NTuple{2,T} = (1.0, 1.0)
    # flow
    reynolds::T = 0.0                       # Reynolds number (at CL = 1 if re_type != 1)
    viscous::Bool = reynolds > 0
    mach::T = 0.0                           # Mach number (at CL = 1 if mach_type != 1)
    re_type::Int = 1                        # 1: fixed, 2: ~ 1/sqrt(CL), 3: ~ 1/CL
    mach_type::Int = 1                      # 1: fixed, 2: ~ 1/sqrt(CL), 3: fixed
    ncrit::T = 9.0                          # amplification exponent at which the flow becomes turbulent
    xtrip::NTuple{2,T} = (1.0, 1.0)         # forced transition x/c, top and bottom (not before the first nodes)
    amplification_model::Int = 0            # 0: envelope method, 1: modified for separated profiles
    wake_length::T = 1.0                    # wake length in chords
    xref::T = 0.25                          # moment reference point
    yref::T = 0.0
    max_iterations::Int = 20                # limit for one attempt at the viscous solution
    # gas
    gamma_gas::T = 1.4                      # ratio of the specific heats
    hvrat::T = 0.0                          # Sutherland constant / stagnation temperature. XFOIL uses 0; 0.35 is physical
end

Base.copy(s::Settings{T}) where {T} = Settings{T}((getfield(s, f) for f in fieldnames(Settings))...)

"Settings that change the panels."
paneling(s::Settings) = (s.npanel, s.bunching, s.te_density, s.refine_density, s.refine_top, s.refine_bottom)

"Throws an `ArgumentError` for settings that have no meaning."
function check_settings(s::Settings{T}) where {T}
    need(ok, name, what) = ok || throw(ArgumentError("$name must be $what, got $(getfield(s, name))"))
    need(isfinite(s.reynolds) && s.reynolds >= 0, :reynolds, "0 (inviscid) or more")
    s.viscous && need(s.reynolds > 0, :reynolds, "more than 0 for a viscous flow")
    need(0 <= s.mach < 1, :mach, "at least 0 and below 1")
    need(s.re_type in 1:3, :re_type, "1, 2 or 3")
    need(s.mach_type in 1:3, :mach_type, "1, 2 or 3")
    need(isfinite(s.ncrit) && s.ncrit >= 0, :ncrit, "0 or more")
    need(all(x -> x >= 0, s.xtrip), :xtrip, "x/c values of 0 or more (1 means no trip)")
    need(s.amplification_model in 0:1, :amplification_model, "0 or 1")
    need(isfinite(s.wake_length) && s.wake_length >= T(1e-3), :wake_length, "at least 0.001")       # shorter steps get lost in Float32
    need(isfinite(s.bunching) && s.bunching >= 0, :bunching, "0 or more")
    need(isfinite(s.te_density) && s.te_density >= 0, :te_density, "0 or more")
    need(isfinite(s.refine_density) && s.refine_density > 0, :refine_density, "more than 0")
    need(all(isfinite, (s.refine_top..., s.refine_bottom...)), :refine_top, "finite, like refine_bottom")
    need(isfinite(s.xref) && isfinite(s.yref), :xref, "finite, like yref")
    need(s.max_iterations >= 1, :max_iterations, "at least 1")
    need(isfinite(s.gamma_gas) && s.gamma_gas > 1, :gamma_gas, "more than 1")
    need(isfinite(s.hvrat) && s.hvrat >= 0, :hvrat, "0 or more")
    return s
end
