# SPDX-License-Identifier: GPL-2.0-or-later
# Data structures that replace XFOIL's COMMON blocks (XFOIL.INC, XBL.INC, BLPAR.INC).
# The name in [brackets] is the Fortran variable each field stands for.

"""
Everything the user can choose. Defaults are those of XFOIL's `INIT`.

A `Solver` keeps its own copy, which may be changed through `sol.settings`. Changes take effect at the next
point. Changing a paneling setting builds new panels, which also forgets the boundary layer.

XFOIL's `TYPE` command sets `re_type` and `mach_type` together: TYPE 1 is the default, TYPE 2 (fixed lift) is
`re_type = 2, mach_type = 2`, and TYPE 3 (fixed lift and speed, varying chord) is `re_type = 3, mach_type = 1`.
"""
Base.@kwdef mutable struct Settings{T<:Real}
    # paneling
    npanel::Int = 160                       # [NPAN]   number of panel nodes
    bunching::T = 1.0                       # [CVPAR]  how strongly curvature attracts nodes
    te_density::T = 0.15                    # [CTERAT] TE/LE panel density ratio
    refine_density::T = 0.2                 # [CTRRAT] refined-area/LE panel density ratio
    refine_top::NTuple{2,T} = (1.0, 1.0)    # [XSREF1, XSREF2] top side refined x/c limits
    refine_bottom::NTuple{2,T} = (1.0, 1.0) # [XPREF1, XPREF2] bottom side refined x/c limits
    # flow
    reynolds::T = 0.0                       # [REINF1] Reynolds number (at CL = 1 if re_type != 1)
    viscous::Bool = reynolds > 0            # [LVISC]
    mach::T = 0.0                           # [MINF1]  Mach number (at CL = 1 if mach_type != 1)
    re_type::Int = 1                        # [RETYP]  1: fixed, 2: ~ 1/sqrt(CL), 3: ~ 1/CL
    mach_type::Int = 1                      # [MATYP]  1: fixed, 2: ~ 1/sqrt(CL), 3: fixed
    ncrit::T = 9.0                          # [ACRIT]  critical amplification exponent
    xtrip::NTuple{2,T} = (1.0, 1.0)         # [XSTRIP] forced transition x/c, top and bottom
    amplification_model::Int = 0            # [IDAMP]  0: DAMPL, 1: DAMPL2
    wake_length::T = 1.0                    # [WAKLEN] wake length in chords
    xref::T = 0.25                          # [XCMREF] moment reference point
    yref::T = 0.0                           # [YCMREF]
    # solver
    max_iterations::Int = 20                # [ITMAX]  Newton iteration limit
    vaccel::T = 0.01                        # [VACCEL] drop tolerance of the Newton solver
    # gas
    gamma_gas::T = 1.4                      # [GAMMA]  Cp/Cv
    qinf::T = 1.0                           # [QINF]   freestream speed: always 1, all speeds are relative to it
    # XFOIL quirks, kept by default so results match the Fortran
    hvrat::T = 0.0                          # [HVRAT]  Sutherland constant; never set in the Fortran solver (0.35 is physical)
    fix_dilw::Bool = false                  # true corrects the sign error in DILW's Hk derivative
end

"""
Airfoil coordinates as given: trailing edge, over the top, around the nose and back along
the bottom (counterclockwise). Points in the other order are reversed. [XB, YB, NB, NAME]
"""
struct Airfoil{T<:Real}
    name::String
    x::Vector{T}
    y::Vector{T}
    function Airfoil{T}(name, x, y) where {T}
        length(x) == length(y) || throw(ArgumentError("airfoil has $(length(x)) x and $(length(y)) y coordinates"))
        all(isfinite, x) && all(isfinite, y) || throw(ArgumentError("airfoil coordinates must be finite numbers"))
        return signed_area(x, y) < 0 ? new{T}(name, reverse(x), reverse(y)) : new{T}(name, x, y)
    end
end

function Airfoil(name, x::AbstractVector, y::AbstractVector)
    return Airfoil{float(promote_type(eltype(x), eltype(y)))}(name, x, y)
end

"Area inside the closed contour, positive if it runs counterclockwise."
function signed_area(x, y)
    area = zero(eltype(x)) / 2
    for i in eachindex(x)
        j = i == lastindex(x) ? firstindex(x) : i + 1
        area += (y[i] + y[j]) * (x[i] - x[j]) / 2
    end
    return area
end

"""
Panel nodes on the airfoil (`1:n`) followed by the wake nodes (`n+1:n+nw`).
Vectors have length `n + nw`; the wake part is filled by `trace_wake!`.
"""
mutable struct Panels{T<:Real}
    n::Int              # [N]      airfoil nodes
    nw::Int             # [NW]     wake nodes, always n ÷ 8 + 2
    x::Vector{T}        # [X]
    y::Vector{T}        # [Y]
    s::Vector{T}        # [S]      arc length
    xs::Vector{T}       # [XP]     dx/ds
    ys::Vector{T}       # [YP]     dy/ds
    nx::Vector{T}       # [NX]     unit normal
    ny::Vector{T}       # [NY]
    angle::Vector{T}    # [APANEL] panel angle
    s_le::T             # [SLE]    leading edge arc length and position
    x_le::T             # [XLE]
    y_le::T             # [YLE]
    x_te::T             # [XTE]    trailing edge midpoint
    y_te::T             # [YTE]
    chord::T            # [CHORD]
    te_gap::T           # [DSTE]   trailing edge gap length
    te_normal::T        # [ANTE]   gap projected normal to the TE bisector
    te_stream::T        # [ASTE]   gap projected along the TE bisector
    sharp::Bool         # [SHARP]
    wake_gap::Vector{T} # [WGAP]   dead-air thickness in the wake, length nw
end

function Panels{T}(n::Integer) where {T}
    nw = n ÷ 8 + 2
    v() = zeros(T, n + nw)
    z = zero(T)
    return Panels{T}(n, nw, v(), v(), v(), v(), v(), v(), v(), v(),
                     z, z, z, z, z, z, z, z, z, false, zeros(T, nw))
end

"""
Panel method solution and influence matrices.
"""
mutable struct Inviscid{T<:Real}
    gamma_unit::Matrix{T}   # [GAMU]   (n+1, 2): vorticity at alpha = 0 and 90 deg; row n+1 is psi0
    gamma::Vector{T}        # [GAM]    (n)
    gamma_alpha::Vector{T}  # [GAM_A]  (n)
    psi0::T                 # [PSIO]
    aij::Matrix{T}          # [AIJ]    (n+1, n+1): dPsi/dGamma, LU-factored in place
    pivot::Vector{Int}      # [AIJPIV] (n+1)
    bij::Matrix{T}          # [BIJ]    (n+1, n+nw): dGamma/dSigma (its own array here; aliased to VM in Fortran)
    cij::Matrix{T}          # [CIJ]    (nw, n): dQtan/dGamma at wake nodes (also aliased in Fortran)
    dij::Matrix{T}          # [DIJ]    (n+nw, n+nw): dQtan/dSigma
    q_unit::Matrix{T}       # [QINVU]  (n+nw, 2): surface and wake speed at alpha = 0 and 90 deg
    q::Vector{T}            # [QINV]   (n+nw)
    q_alpha::Vector{T}      # [QINV_A] (n+nw)
    q_visc::Vector{T}       # [QVIS]   (n+nw)
    cp_inv::Vector{T}       # [CPI]    (n+nw)
    cp_visc::Vector{T}      # [CPV]    (n+nw)
    sigte::T                # [SIGTE]  TE panel source and vortex strengths
    gamte::T                # [GAMTE]
    sigte_alpha::T          # [SIGTE_A]
    gamte_alpha::T          # [GAMTE_A]
    s_stag::T               # [SST]    stagnation point arc length
    s_stag_go::T            # [SST_GO] d(SST)/d(GAM(IST))
    s_stag_gp::T            # [SST_GP] d(SST)/d(GAM(IST+1))
    i_stag::Int             # [IST]    node just before the stagnation point
    # results of the last streamfunction! / wake_streamfunction! call, all (n+nw)
    dzdg::Vector{T}         # [DZDG]   dPsi/dGamma
    dzdm::Vector{T}         # [DZDM]   dPsi/dSigma
    dqdg::Vector{T}         # [DQDG]   dQtan/dGamma
    dqdm::Vector{T}         # [DQDM]   dQtan/dSigma
    qtan1::T                # [QTAN1]  tangential speed at alpha = 0
    qtan2::T                # [QTAN2]  tangential speed at alpha = 90 deg
end

function Inviscid{T}(n::Integer, nw::Integer) where {T}
    m = n + nw
    v(k) = zeros(T, k)
    z = zero(T)
    return Inviscid{T}(zeros(T, n + 1, 2), v(n), v(n), z, zeros(T, n + 1, n + 1), zeros(Int, n + 1),
                       zeros(T, n + 1, m), zeros(T, nw, n), zeros(T, m, m), zeros(T, m, 2),
                       v(m), v(m), v(m), v(m), v(m), z, z, z, z, z, z, z, 0,
                       v(m), v(m), v(m), v(m), z, z)
end

"""
Boundary layer variables at station `ibl` on side `is` (1 = top, 2 = bottom + wake).
Station 1 is the stagnation point; the first real station is 2. All matrices are `(nmax, 2)`.
"""
mutable struct BoundaryLayer{T<:Real}
    xi::Matrix{T}           # [XSSI]   arc length from the stagnation point
    ue::Matrix{T}           # [UEDG]   edge velocity
    ue_inv::Matrix{T}       # [UINV]   edge velocity without sources
    ue_inv_alpha::Matrix{T} # [UINV_A]
    mass::Matrix{T}         # [MASS]   mass defect ue*dstar
    theta::Matrix{T}        # [THET]   momentum thickness
    dstar::Matrix{T}        # [DSTR]   displacement thickness
    ctau::Matrix{T}         # [CTAU]   amplification N (laminar) or sqrt(max shear coeff) (turbulent)
    delta::Matrix{T}        # [DELT]   boundary layer thickness
    theta_star::Matrix{T}   # [TSTR]   kinetic energy thickness
    uslip::Matrix{T}        # [USLP]
    tau::Matrix{T}          # [TAU]    wall shear
    dissipation::Matrix{T}  # [DIS]
    ctau_eq::Matrix{T}      # [CTQ]    equilibrium shear coefficient
    vti::Matrix{T}          # [VTI]    +1 / -1: sign from panel speed to edge velocity
    ipan::Matrix{Int}       # [IPAN]   station -> panel node
    isys::Matrix{Int}       # [ISYS]   station -> Newton equation number
    ite::Vector{Int}        # [IBLTE]  (2) trailing edge station
    nbl::Vector{Int}        # [NBL]    (2) last station
    itran::Vector{Int}      # [ITRAN]  (2) transition station
    nsys::Int               # [NSYS]   number of Newton equations
    forced::Vector{Bool}    # [TFORCE] (2) transition is forced
    xtr::Vector{T}          # [XOCTR]  (2) transition x/c
    ytr::Vector{T}          # [YOCTR]  (2) transition y/c
    xi_tr::Vector{T}        # [XSSITR] (2) transition arc length
end

function BoundaryLayer{T}(nmax::Integer) where {T}
    m() = zeros(T, nmax, 2)
    return BoundaryLayer{T}((m() for _ in 1:15)..., zeros(Int, nmax, 2), zeros(Int, nmax, 2),
                            zeros(Int, 2), zeros(Int, 2), zeros(Int, 2), 0, [false, false],
                            ones(T, 2), zeros(T, 2), zeros(T, 2))
end

"""
Global Newton system for (ctau, theta, mass) at every station, plus work arrays.
"""
mutable struct Newton{T<:Real}
    va::Array{T,3}      # [VA]    (3, 2, nsys) diagonal blocks
    vb::Array{T,3}      # [VB]    (3, 2, nsys) sub-diagonal blocks
    vdel::Array{T,3}    # [VDEL]  (3, 2, nsys) residuals, then solution
    vm::Array{T,3}      # [VM]    (3, nsys, nsys) mass influence: vm[k, l, iv] as in Fortran
    vz::Matrix{T}       # [VZ]    (3, 2) TE coupling block
    rms::T              # [RMSBL]
    max_change::T       # [RMXBL]
    max_variable::Char  # [VMXBL]
    max_station::Int    # [IMXBL]
    max_side::Int       # [ISMXBL]
    relaxation::T       # [RLX]
    # work arrays of build_newton_system! (nsys) and update_solution!
    u1_m::Vector{T}; u2_m::Vector{T}; d1_m::Vector{T}; d2_m::Vector{T}
    ule1_m::Vector{T}; ule2_m::Vector{T}; ute1_m::Vector{T}; ute2_m::Vector{T}
    usav::Matrix{T}     # [USAV]  (nmax, 2)
    unew::Matrix{T}     # [UNEW]  (nmax, 2) its own array here; aliased to VA in Fortran
    u_ac::Matrix{T}     # [U_AC]  (nmax, 2)
    qnew::Vector{T}     # [QNEW]  (n)
    q_ac::Vector{T}     # [Q_AC]  (n)
end

function Newton{T}(n::Integer, nw::Integer, nmax::Integer) where {T}
    m = n + nw
    z = zero(T)
    return Newton{T}(zeros(T, 3, 2, m), zeros(T, 3, 2, m), zeros(T, 3, 2, m), zeros(T, 3, m, m),
                     zeros(T, 3, 2), z, z, ' ', 0, 0, one(T),
                     (zeros(T, m) for _ in 1:8)..., (zeros(T, nmax, 2) for _ in 1:3)...,
                     zeros(T, n), zeros(T, n))
end

"""
All boundary layer variables at one end of an interval, with derivatives. The field order is
exactly that of `COMMON/V_VAR1/` (73 reals), which the tests rely on.
A suffix gives the variable of differentiation: `hk_t` is d(Hk)/d(theta).
"""
mutable struct Station{T<:Real}
    x::T; u::T; t::T; d::T; s::T; ampl::T; u_uei::T; u_ms::T; dw::T
    h::T; h_t::T; h_d::T
    m::T; m_u::T; m_ms::T
    r::T; r_u::T; r_ms::T
    v::T; v_u::T; v_ms::T; v_re::T
    hk::T; hk_u::T; hk_t::T; hk_d::T; hk_ms::T
    hs::T; hs_u::T; hs_t::T; hs_d::T; hs_ms::T; hs_re::T
    hc::T; hc_u::T; hc_t::T; hc_d::T; hc_ms::T
    rt::T; rt_u::T; rt_t::T; rt_ms::T; rt_re::T
    cf::T; cf_u::T; cf_t::T; cf_d::T; cf_ms::T; cf_re::T
    di::T; di_u::T; di_t::T; di_d::T; di_s::T; di_ms::T; di_re::T
    us::T; us_u::T; us_t::T; us_d::T; us_ms::T; us_re::T
    cq::T; cq_u::T; cq_t::T; cq_d::T; cq_ms::T; cq_re::T
    de::T; de_u::T; de_t::T; de_d::T; de_ms::T
end

Station{T}() where {T} = Station{T}(ntuple(_ -> zero(T), fieldcount(Station))...)

"""
    copy_station!(dst, src)

Copy all 73 variables, like the Fortran `COM1(ICOM) = COM2(ICOM)` loops.
"""
@generated function copy_station!(dst::Station{T}, src::Station{T}) where {T}
    return Expr(:block, (:(dst.$f = src.$f) for f in fieldnames(Station))..., :(return dst))
end

"""
Boundary layer calibration constants, set in XFOIL's `BLPINI`. [BLPAR.INC]
"""
Base.@kwdef struct BLConstants{T<:Real}
    sccon::T = 5.6      # shear lag constant
    gacon::T = 6.70     # G-beta locus: G = gacon*sqrt(1 + gbcon*beta) + gccon/(H*Rtheta*sqrt(Cf/2))
    gbcon::T = 0.75
    gccon::T = 18.0
    dlcon::T = 0.9      # wall/wake dissipation length ratio
    ctrcon::T = 1.8     # initial shear stress at transition
    ctrcex::T = 3.3
    duxcon::T = 1.0
    ctcon::T = T(0.5) / (T(gacon)^2 * T(gbcon))
    cffac::T = 1.0
end

"""
One boundary layer interval between station 1 (`s1`) and station 2 (`s2`), the flow constants it
needs, and its linearised equations. Replaces every COMMON block in XBL.INC.
"""
mutable struct Interval{T<:Real}
    const s1::Station{T}    # [COM1]
    const s2::Station{T}    # [COM2]
    const save1::Station{T} # [C1SAV]
    const save2::Station{T} # [C2SAV]
    con::BLConstants{T}     # [BLPAR]
    # COMMON/V_VARA/: midpoint friction and transition point
    cfm::T; cfm_ms::T; cfm_re::T
    cfm_u1::T; cfm_t1::T; cfm_d1::T
    cfm_u2::T; cfm_t2::T; cfm_d2::T
    xt::T; xt_a1::T; xt_ms::T; xt_re::T; xt_xf::T
    xt_x1::T; xt_t1::T; xt_d1::T; xt_u1::T
    xt_x2::T; xt_t2::T; xt_d2::T; xt_u2::T
    # COMMON/V_VAR/: flow constants
    dwte::T
    qinfbl::T
    tkbl::T; tkbl_ms::T
    rstbl::T; rstbl_ms::T
    hstinv::T; hstinv_ms::T
    reybl::T; reybl_ms::T; reybl_re::T
    gambl::T; gm1bl::T; hvrat::T
    bule::T; xiforc::T; amcrit::T
    # COMMON/V_INT/: what kind of interval this is
    simi::Bool; tran::Bool; turb::Bool; wake::Bool
    trforc::Bool; trfree::Bool
    idampv::Int
    fix_dilw::Bool          # copy of Settings.fix_dilw
    # COMMON/V_SYS/: linearised equations
    const vs1::Matrix{T}    # (4, 5)
    const vs2::Matrix{T}    # (4, 5)
    const vsrez::Vector{T}  # (4)
    const vsr::Vector{T}    # (4)
    const vsm::Vector{T}    # (4)
    const vsx::Vector{T}    # (4)
    # work arrays for transition_interval! (BL1, BT1, ... in TRDIF) and march_mixed! (VTMP, VZTMP)
    const work1::Matrix{T}  # (4, 5)
    const work2::Matrix{T}  # (4, 5)
    const work3::Matrix{T}  # (4, 5)
    const work4::Matrix{T}  # (4, 5)
    const workv::Matrix{T}  # (4, 8) spare vectors: use its columns
end

function Interval{T}() where {T}
    z = zero(T)
    st() = Station{T}()
    m() = zeros(T, 4, 5)
    v() = zeros(T, 4)
    return Interval{T}(st(), st(), st(), st(), BLConstants{T}(), ntuple(_ -> z, 39)...,
                       false, false, false, false, false, false, 0, false,
                       m(), m(), v(), v(), v(), v(), m(), m(), m(), m(), zeros(T, 4, 8))
end

"""
Current operating point and its results.
"""
Base.@kwdef mutable struct OperatingPoint{T<:Real}
    fixed_alpha::Bool = true    # [LALFA]    alpha is given (otherwise CL is)
    alpha::T = 0                # [ALFA]     angle of attack, radians
    cl_spec::T = 0              # [CLSPEC]   requested CL
    cl::T = 0                   # [CL]
    cm::T = 0                   # [CM]
    cd::T = 0                   # [CD]
    cd_friction::T = 0          # [CDF]
    cd_pressure::T = 0          # [CDP]
    cl_alpha::T = 0             # [CL_ALF]
    cl_msq::T = 0               # [CL_MSQ]
    mach::T = 0                 # [MINF]     actual Mach number at the current CL
    mach_cl::T = 0              # [MINF_CL]
    re::T = 0                   # [REINF]    actual Reynolds number at the current CL
    re_cl::T = 0                # [REINF_CL]
    tklam::T = 0                # [TKLAM]    Karman-Tsien parameter
    tkl_msq::T = 0              # [TKL_MSQ]
    cp_sonic::T = -999          # [CPSTAR]
    q_sonic::T = 999            # [QSTAR]
    alpha_wake::T = 0           # [AWAKE]    alpha the wake shape was computed for
    alpha_visc::T = 0           # [AVISC]    alpha and Mach of the converged solution
    mach_visc::T = 0            # [MVISC]
    iterations::Int = 0         # Newton iterations used by the last solve_viscous!
end

"""
Which cached results are still valid. XFOIL reuses these from point to point.
"""
Base.@kwdef mutable struct Valid
    gamma_unit::Bool = false    # [LGAMU]
    aij::Bool = false           # [LQAIJ]
    dij_airfoil::Bool = false   # [LADIJ]
    dij_wake::Bool = false      # [LWDIJ]
    wake::Bool = false          # [LWAKE]
    ipan::Bool = false          # [LIPAN]
    bl::Bool = false            # [LBLINI]
    converged::Bool = false     # [LVCONV]
    solved::Bool = false        # a point has been solved with the current panels, and
    solved_viscous::Bool = false # whether it was viscous
    solved_converged::Bool = false # and whether it converged
end

"""
    Solver(airfoil; settings...)
    Solver(airfoil, settings)

Everything needed to analyse one airfoil. Keyword arguments are the fields of [`Settings`](@ref).
"""
mutable struct Solver{T<:Real}
    airfoil::Airfoil{T}
    settings::Settings{T}
    panels::Panels{T}
    inviscid::Inviscid{T}
    bl::BoundaryLayer{T}
    newton::Newton{T}
    interval::Interval{T}
    op::OperatingPoint{T}
    valid::Valid
    applied::Settings{T}    # copy of the settings used for the last point
end

Base.copy(s::Settings{T}) where {T} = Settings{T}((getfield(s, f) for f in fieldnames(Settings))...)

function Solver(airfoil::Airfoil{T}, settings::Settings{T}, panels::Panels{T}) where {T}
    n, nw = panels.n, panels.nw
    nmax = n + nw + 4
    sol = Solver{T}(airfoil, copy(settings), panels, Inviscid{T}(n, nw), BoundaryLayer{T}(nmax),
                    Newton{T}(n, nw, nmax), Interval{T}(), OperatingPoint{T}(), Valid(), copy(settings))
    return sol
end
