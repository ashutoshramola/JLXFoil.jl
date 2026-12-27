# SPDX-License-Identifier: GPL-2.0-or-later

"""
    set_mach_reynolds!(sol, cls) -> (m_cls, r_cls)

Set the actual freestream Mach and Reynolds numbers (`op.mach`, `op.re`) from the unit-CL
reference values and lift coefficient `cls` according to `settings.mach_type` and
`settings.re_type`, returning their derivatives with respect to `cls`.

Fortran: `MRCL` (xfoil.f)
"""
function set_mach_reynolds!(sol::Solver{T}, cls::Real) where {T}
    s = sol.settings
    op = sol.op

    cla = max(T(cls), T(0.000001))

    if s.re_type < 1 || s.re_type > 3
        @debug "set_mach_reynolds!: Illegal Re(CL) dependence trigger; setting fixed Re."
        s.re_type = 1
    end
    if s.mach_type < 1 || s.mach_type > 3
        @debug "set_mach_reynolds!: Illegal Mach(CL) dependence trigger; setting fixed Mach."
        s.mach_type = 1
    end

    minf1 = s.mach
    reinf1 = s.reynolds
    minf = zero(T)
    m_cls = zero(T)
    reinf = zero(T)
    r_cls = zero(T)

    if s.mach_type == 1
        minf = minf1
        m_cls = zero(T)
    elseif s.mach_type == 2
        minf = minf1 / sqrt(cla)
        m_cls = -T(0.5) * minf / cla
    elseif s.mach_type == 3
        # XFOIL quirk: mach_type == 3 keeps Mach fixed (same as mach_type == 1)
        minf = minf1
        m_cls = zero(T)
    end

    if s.re_type == 1
        reinf = reinf1
        r_cls = zero(T)
    elseif s.re_type == 2
        reinf = reinf1 / sqrt(cla)
        r_cls = -T(0.5) * reinf / cla
    elseif s.re_type == 3
        reinf = reinf1 / cla
        r_cls = -reinf / cla
    end

    if minf >= T(0.99)
        @debug "set_mach_reynolds!: CL too low for chosen Mach(CL) dependence; limiting Mach to 0.99."
        minf = T(0.99)
        m_cls = zero(T)
    end

    rrat = one(T)
    if reinf1 > zero(T)
        rrat = reinf / reinf1
    end

    if rrat > T(100.0)
        @debug "set_mach_reynolds!: CL too low for chosen Re(CL) dependence; limiting Re."
        reinf = reinf1 * T(100.0)
        r_cls = zero(T)
    end

    op.mach = minf
    op.re = reinf

    return (m_cls, r_cls)
end

"""
    set_compressibility!(sol)

Compute the Karman-Tsien compressibility parameter (`op.tklam`, `op.tkl_msq`) and the
sonic pressure coefficient and speed (`op.cp_sonic`, `op.q_sonic`) from `op.mach`.

Fortran: `COMSET` (xfoil.f)
"""
function set_compressibility!(sol::Solver{T}) where {T}
    s = sol.settings
    op = sol.op

    minf = op.mach
    gamma = s.gamma_gas
    gamm1 = gamma - one(T)
    qinf = s.qinf

    # Karman-Tsien parameter TKLAM and its derivative w.r.t. M^2
    beta = sqrt(one(T) - minf^2)
    beta_msq = -T(0.5) / beta

    tklam = minf^2 / (one(T) + beta)^2
    tkl_msq = one(T) / (one(T) + beta)^2 -
              2 * tklam / (one(T) + beta) * beta_msq

    op.tklam = tklam
    op.tkl_msq = tkl_msq

    # sonic pressure coefficient and speed
    if minf == zero(T)
        op.cp_sonic = T(-999.0)
        op.q_sonic = T(999.0)
    else
        op.cp_sonic = 2 / (gamma * minf^2) *
                      (((one(T) + T(0.5) * gamm1 * minf^2) /
                        (one(T) + T(0.5) * gamm1))^(gamma / gamm1) - one(T))
        op.q_sonic = qinf / minf *
                     sqrt((one(T) + T(0.5) * gamm1 * minf^2) /
                          (one(T) + T(0.5) * gamm1))
    end

    return nothing
end

"""
    pressure_coefficient!(cp, q, qinf, mach)

Compute Karman-Tsien compressible pressure coefficients `cp` from speeds `q`, freestream
speed `qinf`, and freestream Mach number `mach`. The number of nodes is taken from `cp`.

Fortran: `CPCALC` (xfoil.f)
"""
function pressure_coefficient!(cp::AbstractVector{T}, q::AbstractVector{T},
                               qinf::Real, mach::Real) where {T<:Real}
    n = length(cp)
    length(q) >= n || throw(DimensionMismatch("q has length $(length(q)) < length(cp) = $n"))

    qinf_t = T(qinf)
    minf = T(mach)

    beta = sqrt(one(T) - minf^2)
    bfac = T(0.5) * minf^2 / (one(T) + beta)

    denneg = false

    @inbounds for i in 1:n
        cpinc = one(T) - (q[i] / qinf_t)^2
        den = beta + bfac * cpinc
        cp[i] = cpinc / den
        if den <= zero(T)
            denneg = true
        end
    end

    if denneg
        @debug "pressure_coefficient!: Local speed too large. Compressibility corrections invalid."
    end

    return nothing
end

"""
    integrate_forces!(sol)

Integrate surface pressures from `inviscid.gamma` around the airfoil to compute lift,
pitching moment, pressure drag, and the derivatives `dCL/dalpha` and `dCL/d(M^2)`.

Fortran: `CLCALC` (xfoil.f)
"""
function integrate_forces!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    s = sol.settings
    op = sol.op

    n = p.n
    x = p.x
    y = p.y
    gam = inv.gamma
    gam_a = inv.gamma_alpha
    alfa = op.alpha
    minf = op.mach
    qinf = s.qinf
    xref = s.xref
    yref = s.yref

    sa = sin(alfa)
    ca = cos(alfa)

    beta = sqrt(one(T) - minf^2)
    beta_msq = -T(0.5) / beta

    bfac = T(0.5) * minf^2 / (one(T) + beta)
    bfac_msq = T(0.5) / (one(T) + beta) -
               bfac / (one(T) + beta) * beta_msq

    cl = zero(T)
    cm = zero(T)
    cdp = zero(T)

    cl_alf = zero(T)
    cl_msq = zero(T)

    i = 1
    cginc = one(T) - (gam[i] / qinf)^2
    cpg1 = cginc / (beta + bfac * cginc)
    cpg1_msq = -cpg1 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc)

    cpi_gam = -2 * gam[i] / qinf^2
    cpc_cpi = (one(T) - bfac * cpg1) / (beta + bfac * cginc)
    cpg1_alf = cpc_cpi * cpi_gam * gam_a[i]

    for i in 1:n
        ip = i == n ? 1 : i + 1

        cginc = one(T) - (gam[ip] / qinf)^2
        cpg2 = cginc / (beta + bfac * cginc)
        cpg2_msq = -cpg2 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc)

        cpi_gam = -2 * gam[ip] / qinf^2
        cpc_cpi = (one(T) - bfac * cpg2) / (beta + bfac * cginc)
        cpg2_alf = cpc_cpi * cpi_gam * gam_a[ip]

        dx = (x[ip] - x[i]) * ca + (y[ip] - y[i]) * sa
        dy = (y[ip] - y[i]) * ca - (x[ip] - x[i]) * sa
        dg = cpg2 - cpg1

        ax = (T(0.5) * (x[ip] + x[i]) - xref) * ca + (T(0.5) * (y[ip] + y[i]) - yref) * sa
        ay = (T(0.5) * (y[ip] + y[i]) - yref) * ca - (T(0.5) * (x[ip] + x[i]) - xref) * sa
        ag = T(0.5) * (cpg2 + cpg1)

        dx_alf = -(x[ip] - x[i]) * sa + (y[ip] - y[i]) * ca
        ag_alf = T(0.5) * (cpg2_alf + cpg1_alf)
        ag_msq = T(0.5) * (cpg2_msq + cpg1_msq)

        cl = cl + dx * ag
        cdp = cdp - dy * ag
        cm = cm - dx * (ag * ax + dg * dx / T(12.0)) -
                  dy * (ag * ay + dg * dy / T(12.0))

        cl_alf = cl_alf + dx * ag_alf + ag * dx_alf
        cl_msq = cl_msq + dx * ag_msq

        cpg1 = cpg2
        cpg1_alf = cpg2_alf
        cpg1_msq = cpg2_msq
    end

    op.cl = cl
    op.cm = cm
    op.cd_pressure = cdp
    op.cl_alpha = cl_alf
    op.cl_msq = cl_msq

    return nothing
end

"""
    integrate_drag!(sol)

Compute total drag `op.cd` from the far-wake momentum thickness via the Squire-Young
formula and friction drag `op.cd_friction` by integrating wall shear along both surfaces.

Fortran: `CDCALC` (xfoil.f)
"""
function integrate_drag!(sol::Solver{T}) where {T}
    p = sol.panels
    s = sol.settings
    bl = sol.bl
    op = sol.op
    v = sol.valid

    sa = sin(op.alpha)
    ca = cos(op.alpha)
    qinf = s.qinf

    if s.viscous && v.bl
        # variables at the end of the wake
        nbl2 = bl.nbl[2]
        thwake = bl.theta[nbl2, 2]
        urat = bl.ue[nbl2, 2] / qinf
        tklam = op.tklam
        uewake = bl.ue[nbl2, 2] * (one(T) - tklam) / (one(T) - tklam * urat^2)
        shwake = bl.dstar[nbl2, 2] / bl.theta[nbl2, 2]

        # extrapolate wake to downstream infinity using Squire-Young relation
        op.cd = 2 * thwake * (uewake / qinf)^(T(0.5) * (T(5.0) + shwake))
    else
        op.cd = zero(T)
    end

    # friction drag coefficient integrated over both airfoil surfaces
    cdf = zero(T)
    x = p.x
    y = p.y
    tau = bl.tau
    ipan = bl.ipan
    ite = bl.ite
    for is in 1:2
        for ibl in 3:ite[is]
            i = ipan[ibl, is]
            im = ipan[ibl - 1, is]
            dx = (x[i] - x[im]) * ca + (y[i] - y[im]) * sa
            cdf = cdf + T(0.5) * (tau[ibl, is] + tau[ibl - 1, is]) * dx * 2 / qinf^2
        end
    end
    op.cd_friction = cdf

    return nothing
end

"""
    te_strengths!(sol)

Update trailing-edge gap geometry and compute the trailing-edge panel source and vortex
strengths (`sigte`, `gamte`) together with their angle-of-attack derivatives.

Fortran: `TECALC` (xfoil.f)
"""
function te_strengths!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid

    te_geometry!(p)

    if p.sharp
        scs = one(T)
        sds = zero(T)
    else
        scs = p.te_normal / p.te_gap
        sds = p.te_stream / p.te_gap
    end

    n = p.n
    gam = inv.gamma
    gam_a = inv.gamma_alpha

    # TE panel source and vorticity strengths
    inv.sigte = T(0.5) * (gam[1] - gam[n]) * scs
    inv.gamte = -T(0.5) * (gam[1] - gam[n]) * sds

    inv.sigte_alpha = T(0.5) * (gam_a[1] - gam_a[n]) * scs
    inv.gamte_alpha = -T(0.5) * (gam_a[1] - gam_a[n]) * sds

    return nothing
end

"""
    solve_alpha_inviscid!(sol)

Solve the inviscid panel flow at the prescribed angle of attack `op.alpha`, iterating on
the CL-dependent Mach number if needed, and update forces and pressure distributions.

Fortran: `SPECAL` (xoper.f)
"""
function solve_alpha_inviscid!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    s = sol.settings
    op = sol.op
    v = sol.valid

    # calculate surface vorticity distributions for alpha = 0, 90 degrees
    if !v.gamma_unit || !v.aij
        solve_unit_vorticity!(sol)
    end

    cosa = cos(op.alpha)
    sina = sin(op.alpha)

    # superimpose suitably weighted alpha = 0, 90 distributions
    n = p.n
    gam = inv.gamma
    gam_a = inv.gamma_alpha
    gamu = inv.gamma_unit
    for i in 1:n
        gam[i] = cosa * gamu[i, 1] + sina * gamu[i, 2]
        gam_a[i] = -sina * gamu[i, 1] + cosa * gamu[i, 2]
    end
    inv.psi0 = cosa * gamu[n + 1, 1] + sina * gamu[n + 1, 2]

    te_strengths!(sol)
    inviscid_velocity!(sol)

    # initial guess for Newton variable CLM
    clm = one(T)

    # set corresponding M(CLM), Re(CLM) and CL(M)
    minf_clm, _ = set_mach_reynolds!(sol, clm)
    set_compressibility!(sol)
    integrate_forces!(sol)

    # iterate on CLM to converge M(CL)
    converged = false
    for itcl in 1:20
        msq_clm = 2 * op.mach * minf_clm
        dclm = (op.cl - clm) / (one(T) - op.cl_msq * msq_clm)

        clm1 = clm
        rlx = one(T)

        # under-relaxation loop to avoid driving M(CL) above 1
        for irlx in 1:12
            clm = clm1 + rlx * dclm

            # set new freestream Mach M(CLM)
            minf_clm, _ = set_mach_reynolds!(sol, clm)

            # if Mach is OK, proceed to next Newton iteration
            # XFOIL quirk: checks mach_type == 1 only, so mach_type == 3 with nonzero Mach loops all 12 times
            if s.mach_type == 1 || op.mach == zero(T) || minf_clm != zero(T)
                break
            end

            rlx = T(0.5) * rlx
        end

        # set new CL(M)
        set_compressibility!(sol)
        integrate_forces!(sol)

        if abs(dclm) <= T(1.0e-6)
            converged = true
            break
        end
    end

    if !converged
        @debug "solve_alpha_inviscid!: Minf convergence failed"
    end

    # set final Mach, CL, and Cp distributions
    op.mach_cl, op.re_cl = set_mach_reynolds!(sol, op.cl)
    set_compressibility!(sol)
    integrate_forces!(sol)

    if s.viscous
        pressure_coefficient!(inv.cp_visc, inv.q_visc, s.qinf, op.mach)
        pressure_coefficient!(inv.cp_inv, inv.q, s.qinf, op.mach)
    else
        pressure_coefficient!(view(inv.cp_inv, 1:n), view(inv.q, 1:n), s.qinf, op.mach)
    end

    return converged
end

"""
    solve_cl_inviscid!(sol)

Converge the inviscid angle of attack `op.alpha` via Newton iteration to match the
prescribed lift coefficient `op.cl_spec`, and update surface speeds and Cp distributions.

Fortran: `SPECCL` (xoper.f)
"""
function solve_cl_inviscid!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    s = sol.settings
    op = sol.op
    v = sol.valid

    # calculate surface vorticity distributions for alpha = 0, 90 degrees
    if !v.gamma_unit || !v.aij
        solve_unit_vorticity!(sol)
    end

    # set freestream Mach from specified CL (held fixed during iteration)
    op.mach_cl, op.re_cl = set_mach_reynolds!(sol, op.cl_spec)
    set_compressibility!(sol)

    # current alpha is the initial guess for Newton variable alpha
    n = p.n
    gam = inv.gamma
    gam_a = inv.gamma_alpha
    gamu = inv.gamma_unit

    cosa = cos(op.alpha)
    sina = sin(op.alpha)
    for i in 1:n
        gam[i] = cosa * gamu[i, 1] + sina * gamu[i, 2]
        gam_a[i] = -sina * gamu[i, 1] + cosa * gamu[i, 2]
    end
    inv.psi0 = cosa * gamu[n + 1, 1] + sina * gamu[n + 1, 2]

    # get corresponding CL, CL_alpha, CL_Mach
    integrate_forces!(sol)

    # Newton loop for alpha to get specified inviscid CL
    converged = false
    for ital in 1:20
        dalfa = (op.cl_spec - op.cl) / op.cl_alpha
        rlx = one(T)

        op.alpha = op.alpha + rlx * dalfa

        # set new surface speed distribution
        cosa = cos(op.alpha)
        sina = sin(op.alpha)
        for i in 1:n
            gam[i] = cosa * gamu[i, 1] + sina * gamu[i, 2]
            gam_a[i] = -sina * gamu[i, 1] + cosa * gamu[i, 2]
        end
        inv.psi0 = cosa * gamu[n + 1, 1] + sina * gamu[n + 1, 2]

        # set new CL(alpha)
        integrate_forces!(sol)

        if abs(dalfa) <= T(1.0e-6)
            converged = true
            break
        end
    end

    if !converged
        @debug "solve_cl_inviscid!: CL convergence failed"
    end

    # set final surface speed and Cp distributions
    te_strengths!(sol)
    inviscid_velocity!(sol)
    if s.viscous
        pressure_coefficient!(inv.cp_visc, inv.q_visc, s.qinf, op.mach)
        pressure_coefficient!(inv.cp_inv, inv.q, s.qinf, op.mach)
    else
        pressure_coefficient!(view(inv.cp_inv, 1:n), view(inv.q, 1:n), s.qinf, op.mach)
    end

    return converged
end

"""
    solve_viscous!(sol, iterations)

Run up to `iterations` coupled viscous-inviscid Newton iterations for the current
operating point, updating `valid.converged` and `op.iterations`.

Fortran: `VISCAL` (xoper.f)
"""
function solve_viscous!(sol::Solver{T}, iterations::Integer) where {T}
    p = sol.panels
    inv = sol.inviscid
    bl = sol.bl
    s = sol.settings
    op = sol.op
    v = sol.valid

    # convergence tolerance
    eps1 = T(1.0e-4)

    # calculate wake trajectory from current inviscid solution if necessary
    if !v.wake
        trace_wake!(sol)
    end

    # set velocities on wake from airfoil vorticity for alpha = 0, 90
    wake_unit_velocity!(sol)

    # set velocities on airfoil and wake for initial alpha
    inviscid_velocity!(sol)

    if !v.ipan
        if v.bl
            gamma_from_velocity!(sol)
        end

        # locate stagnation point arc length position and panel index
        find_stagnation!(sol)

        # set BL position -> panel position pointers
        map_stations!(sol)

        # calculate surface arc length array for current stagnation point location
        station_arc_lengths!(sol)

        # set BL position -> system line pointers
        number_equations!(sol)
    end

    # set inviscid BL edge velocity from inviscid panel velocity
    inviscid_edge_velocity!(sol)

    if !v.bl
        # initialize edge velocity from inviscid edge velocity
        for ibl in 1:bl.nbl[1]
            bl.ue[ibl, 1] = bl.ue_inv[ibl, 1]
        end
        for ibl in 1:bl.nbl[2]
            bl.ue[ibl, 2] = bl.ue_inv[ibl, 2]
        end
    end

    n = p.n
    if v.converged
        # set correct CL if converged point exists
        panel_velocity!(sol)
        if s.viscous
            pressure_coefficient!(inv.cp_visc, inv.q_visc, s.qinf, op.mach)
            pressure_coefficient!(inv.cp_inv, inv.q, s.qinf, op.mach)
        else
            pressure_coefficient!(view(inv.cp_inv, 1:n), view(inv.q, 1:n), s.qinf, op.mach)
        end
        gamma_from_velocity!(sol)
        integrate_forces!(sol)
        integrate_drag!(sol)
    end

    # set up source influence matrix if it doesn't exist
    if !v.dij_wake || !v.dij_airfoil
        source_influence!(sol)
    end

    # Newton iteration for entire BL solution
    op.iterations = 0
    converged = false
    for iter in 1:iterations
        op.iterations = iter

        # fill Newton system for BL variables
        build_newton_system!(sol)

        # solve Newton system with custom solver
        solve_newton_system!(sol)

        # update BL variables
        update_solution!(sol)

        if op.fixed_alpha
            # set new freestream Mach, Re from new CL
            op.mach_cl, op.re_cl = set_mach_reynolds!(sol, op.cl)
            set_compressibility!(sol)
        else
            # set new inviscid speeds for new alpha
            inviscid_velocity!(sol)
            inviscid_edge_velocity!(sol)
        end

        # calculate edge velocities QVIS from UEDG
        panel_velocity!(sol)

        # set GAM distribution from QVIS
        gamma_from_velocity!(sol)

        # relocate stagnation point
        move_stagnation!(sol)

        # set updated CL, CD
        integrate_forces!(sol)
        integrate_drag!(sol)

        op.cd_pressure = op.cd - op.cd_friction

        if sol.newton.rms < eps1
            v.converged = true
            op.alpha_visc = op.alpha
            op.mach_visc = op.mach
            converged = true
            break
        end
    end

    if !converged
        # XFOIL leaves LVCONV alone here, so an earlier success could be mistaken for this point's
        v.converged = false
        @debug "solve_viscous!: Convergence failed"
    end

    pressure_coefficient!(inv.cp_inv, inv.q, s.qinf, op.mach)
    pressure_coefficient!(inv.cp_visc, inv.q_visc, s.qinf, op.mach)

    return converged
end
