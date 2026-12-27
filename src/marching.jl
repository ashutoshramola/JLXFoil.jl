# SPDX-License-Identifier: GPL-2.0-or-later

"""
    limit_dstar(dstr, thet, msq, hklim)

Enforce a lower bound `hklim` on the kinematic shape parameter `Hk` by increasing
displacement thickness `dstr` if needed, returning the limited `dstr`.
Fortran: `DSLIM` (xbl.f)
"""
function limit_dstar(dstr::Real, thet::Real, msq::Real, hklim::Real)
    T = float(promote_type(typeof(dstr), typeof(thet), typeof(msq), typeof(hklim)))
    dstr_t = T(dstr)
    thet_t = T(thet)
    h = dstr_t / thet_t
    hk, hk_h, _ = kinematic_shape(h, T(msq))
    dh = max(zero(T), T(hklim) - hk) / hk_h
    return dstr_t + dh * thet_t
end

"""
    number_equations!(sol)

Assign a global Newton system equation index to each boundary-layer and wake station.
Fortran: `IBLSYS` (xbl.f)
"""
function number_equations!(sol::Solver{T}) where {T}
    bl = sol.bl
    iv = 0
    for is in 1:2
        for ibl in 2:bl.nbl[is]
            iv += 1
            bl.isys[ibl, is] = iv
        end
    end
    bl.nsys = iv
    if bl.nsys > size(sol.newton.va, 3)
        error("number_equations!: BL system array overflow")
    end
    return sol
end

"""
    set_trip!(sol, is)

Compute the forced-transition arc length `sol.interval.xiforc` on side `is` (1 = top, 2 = bottom).
Fortran: `XIFSET` (xbl.f)
"""
function set_trip!(sol::Solver{T}, is::Integer) where {T}
    p = sol.panels
    bl = sol.bl
    inv = sol.inviscid
    iv = sol.interval
    xstrip = sol.settings.xtrip[is]

    if xstrip >= one(T)
        iv.xiforc = bl.xi[bl.ite[is], is]
        return sol
    end

    chx = p.x_te - p.x_le
    chy = p.y_te - p.y_le
    chsq = chx^2 + chy^2

    n = p.n
    w1 = Vector{T}(undef, n)
    w3 = Vector{T}(undef, n)

    # chord-based x/c along airfoil surface
    @inbounds for i in 1:n
        w1[i] = ((p.x[i] - p.x_le) * chx + (p.y[i] - p.y_le) * chy) / chsq
    end

    s_airfoil = view(p.s, 1:n)
    spline_derivs!(w3, w1, s_airfoil, T(-999.0), T(-999.0))

    if is == 1
        # approximate arc length of forced transition point for spline inversion
        str = p.s_le + (p.s[1] - p.s_le) * xstrip
        str = spline_invert(str, xstrip, w1, w3, s_airfoil)
        iv.xiforc = min(inv.s_stag - str, bl.xi[bl.ite[is], is])
    else
        # bottom side
        str = p.s_le + (p.s[n] - p.s_le) * xstrip
        str = spline_invert(str, xstrip, w1, w3, s_airfoil)
        iv.xiforc = min(str - inv.s_stag, bl.xi[bl.ite[is], is])
    end

    if iv.xiforc < zero(T)
        @debug "Stagnation point is past trip" side=is
        iv.xiforc = bl.xi[bl.ite[is], is]
    end

    return sol
end

"""
    march_direct!(sol)

March the boundary layers and wake in direct mode using the current edge velocity `ue`,
switching locally to inverse mode with a prescribed `Hk` when separation is encountered.
Fortran: `MRCHUE` (xbl.f)
"""
function march_direct!(sol::Solver{T}) where {T}
    p = sol.panels
    bl = sol.bl
    iv = sol.interval
    s1 = iv.s1
    s2 = iv.s2
    vs2 = iv.vs2
    vsrez = iv.vsrez

    # shape parameters for separation criteria
    hlmax = T(3.8)
    htmax = T(2.5)

    cte = zero(T)
    tte = zero(T)
    dte = zero(T)

    for is in 1:2
        # set forced transition arc length position
        set_trip!(sol, is)

        # initialize similarity station with Thwaites' formula
        xsi = bl.xi[2, is]
        uei = bl.ue[2, is]
        iv.bule = one(T)
        ucon = uei / xsi^iv.bule
        tsq = T(0.45) / (ucon * (T(5.0) * iv.bule + one(T)) * iv.reybl) * xsi^(one(T) - iv.bule)
        thi = sqrt(tsq)
        dsi = T(2.2) * thi
        ami = zero(T)

        # initialize Ctau for first turbulent station
        cti = T(0.03)

        iv.tran = false
        iv.turb = false
        bl.itran[is] = bl.ite[is]

        # march downstream
        for ibl in 2:bl.nbl[is]
            ibm = ibl - 1
            iw = ibl - bl.ite[is]

            iv.simi = ibl == 2
            iv.wake = ibl > bl.ite[is]

            # prescribed quantities
            xsi = bl.xi[ibl, is]
            uei = bl.ue[ibl, is]

            if iv.wake
                iw = ibl - bl.ite[is]
                dswaki = p.wake_gap[iw]
            else
                dswaki = zero(T)
            end

            direct = true
            dmax = zero(T)
            htarg = zero(T)
            hmax = zero(T)
            converged = false

            # Newton iteration loop for current station
            for itbl in 1:25
                set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
                kinematics!(iv)

                # check for transition and set appropriate flags
                if !iv.simi && !iv.turb
                    check_transition!(iv)
                    ami = s2.ampl

                    if iv.tran
                        bl.itran[is] = ibl
                        if cti <= zero(T)
                            cti = T(0.03)
                            s2.s = cti
                        end
                    else
                        bl.itran[is] = ibl + 2
                    end
                end

                if ibl == bl.ite[is] + 1
                    tte = bl.theta[bl.ite[1], 1] + bl.theta[bl.ite[2], 2]
                    dte = bl.dstar[bl.ite[1], 1] + bl.dstar[bl.ite[2], 2] + p.te_normal
                    cte = (bl.ctau[bl.ite[1], 1] * bl.theta[bl.ite[1], 1] +
                           bl.ctau[bl.ite[2], 2] * bl.theta[bl.ite[2], 2]) / tte
                    trailing_edge_equations!(iv, cte, tte, dte)
                else
                    assemble_interval!(iv)
                end

                if direct
                    # try direct mode (set dUe = 0 in 4th row)
                    vs2[4, 1] = zero(T)
                    vs2[4, 2] = zero(T)
                    vs2[4, 3] = zero(T)
                    vs2[4, 4] = one(T)
                    vsrez[4] = zero(T)

                    # solve Newton system for current station
                    gauss_solve!(vs2, vsrez)

                    # determine max changes and underrelax if necessary
                    dmax = max(abs(vsrez[2] / thi),
                               abs(vsrez[3] / dsi))
                    if ibl < bl.itran[is]
                        dmax = max(dmax, abs(vsrez[1] / T(10.0)))
                    end
                    if ibl >= bl.itran[is]
                        dmax = max(dmax, abs(vsrez[1] / cti))
                    end

                    rlx = one(T)
                    if dmax > T(0.3)
                        rlx = T(0.3) / dmax
                    end

                    # see if direct mode is not applicable
                    if ibl != bl.ite[is] + 1
                        msq = uei * uei * iv.hstinv / (iv.gm1bl * (one(T) - T(0.5) * uei * uei * iv.hstinv))
                        htest = (dsi + rlx * vsrez[3]) / (thi + rlx * vsrez[2])
                        hktest, _, _ = kinematic_shape(htest, msq)

                        if ibl < bl.itran[is]
                            hmax = hlmax
                        end
                        if ibl >= bl.itran[is]
                            hmax = htmax
                        end
                        direct = hktest < hmax
                    end

                    if direct
                        # update as usual
                        if ibl >= bl.itran[is]
                            cti = cti + rlx * vsrez[1]
                        end
                        thi = thi + rlx * vsrez[2]
                        dsi = dsi + rlx * vsrez[3]
                    else
                        # set prescribed Hk for inverse calculation at the current station
                        if ibl < bl.itran[is]
                            # laminar case: relatively slow increase in Hk downstream
                            htarg = s1.hk + T(0.03) * (s2.x - s1.x) / s1.t
                        elseif ibl == bl.itran[is]
                            # transition interval: weighted laminar and turbulent case
                            htarg = s1.hk + (T(0.03) * (iv.xt - s1.x) - T(0.15) * (s2.x - iv.xt)) / s1.t
                        elseif iv.wake
                            # turbulent wake case: asymptotic wake behavior with approximate Backward Euler
                            constw = T(0.03) * (s2.x - s1.x) / s1.t
                            hk2 = s1.hk
                            hk2 = hk2 - (hk2 + constw * (hk2 - one(T))^3 - s1.hk) /
                                        (one(T) + T(3.0) * constw * (hk2 - one(T))^2)
                            hk2 = hk2 - (hk2 + constw * (hk2 - one(T))^3 - s1.hk) /
                                        (one(T) + T(3.0) * constw * (hk2 - one(T))^2)
                            hk2 = hk2 - (hk2 + constw * (hk2 - one(T))^3 - s1.hk) /
                                        (one(T) + T(3.0) * constw * (hk2 - one(T))^2)
                            s2.hk = hk2
                            htarg = hk2
                        else
                            # turbulent case: relatively fast decrease in Hk downstream
                            htarg = s1.hk - T(0.15) * (s2.x - s1.x) / s1.t
                        end

                        # limit specified Hk to something reasonable
                        if iv.wake
                            htarg = max(htarg, T(1.01))
                        else
                            htarg = max(htarg, hmax)
                        end

                        @debug "MRCHUE: Inverse mode" station=ibl hk=htarg

                        # try again with prescribed Hk
                        continue
                    end
                else
                    # inverse mode (force Hk to prescribed value htarg)
                    # XFOIL quirk: uses hk_u without u_uei factor (unlike MRCHDU)
                    vs2[4, 1] = zero(T)
                    vs2[4, 2] = s2.hk_t
                    vs2[4, 3] = s2.hk_d
                    vs2[4, 4] = s2.hk_u
                    vsrez[4] = htarg - s2.hk

                    gauss_solve!(vs2, vsrez)

                    dmax = max(abs(vsrez[2] / thi),
                               abs(vsrez[3] / dsi),
                               abs(vsrez[4] / uei))
                    if ibl >= bl.itran[is]
                        dmax = max(dmax, abs(vsrez[1] / cti))
                    end

                    rlx = one(T)
                    if dmax > T(0.3)
                        rlx = T(0.3) / dmax
                    end

                    # update variables
                    if ibl >= bl.itran[is]
                        cti = cti + rlx * vsrez[1]
                    end
                    thi = thi + rlx * vsrez[2]
                    dsi = dsi + rlx * vsrez[3]
                    uei = uei + rlx * vsrez[4]
                end

                # eliminate absurd transients
                if ibl >= bl.itran[is]
                    cti = min(cti, T(0.30))
                    cti = max(cti, T(0.0000001))
                end

                if ibl <= bl.ite[is]
                    hklim = T(1.02)
                else
                    hklim = T(1.00005)
                end
                msq = uei * uei * iv.hstinv / (iv.gm1bl * (one(T) - T(0.5) * uei * uei * iv.hstinv))
                dsw = dsi - dswaki
                dsw = limit_dstar(dsw, thi, msq, hklim)
                dsi = dsw + dswaki

                if dmax <= T(1.0e-5)
                    converged = true
                    break
                end
            end

            if !converged
                @debug "MRCHUE: Convergence failed" station=ibl side=is residual=dmax

                # the current unconverged solution might still be reasonable...
                if !(dmax <= T(0.1))      # written this way so that a NaN is extrapolated too, as in XFOIL
                    # the current solution is garbage --> extrapolate values instead
                    if ibl > 3
                        if ibl <= bl.ite[is]
                            thi = bl.theta[ibm, is] * (bl.xi[ibl, is] / bl.xi[ibm, is])^T(0.5)
                            dsi = bl.dstar[ibm, is] * (bl.xi[ibl, is] / bl.xi[ibm, is])^T(0.5)
                        elseif ibl == bl.ite[is] + 1
                            cti = cte
                            thi = tte
                            dsi = dte
                        else
                            thi = bl.theta[ibm, is]
                            ratlen = (bl.xi[ibl, is] - bl.xi[ibm, is]) / (T(10.0) * bl.dstar[ibm, is])
                            dsi = (bl.dstar[ibm, is] + thi * ratlen) / (one(T) + ratlen)
                        end
                        if ibl == bl.itran[is]
                            cti = T(0.05)
                        end
                        if ibl > bl.itran[is]
                            cti = bl.ctau[ibm, is]
                        end

                        uei = bl.ue[ibl, is]
                        if ibl > 2 && ibl < bl.nbl[is]
                            uei = T(0.5) * (bl.ue[ibl - 1, is] + bl.ue[ibl + 1, is])
                        end
                    end
                end

                set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
                kinematics!(iv)

                # check for transition and set appropriate flags
                if !iv.simi && !iv.turb
                    check_transition!(iv)
                    ami = s2.ampl
                    if iv.tran
                        bl.itran[is] = ibl
                    end
                    if !iv.tran
                        bl.itran[is] = ibl + 2
                    end
                end

                # set all other extrapolated values for current station
                if ibl < bl.itran[is]
                    secondary_variables!(iv, 1)
                end
                if ibl >= bl.itran[is]
                    secondary_variables!(iv, 2)
                end
                if iv.wake
                    secondary_variables!(iv, 3)
                end

                if ibl < bl.itran[is]
                    midpoint_friction!(iv, 1)
                end
                if ibl >= bl.itran[is]
                    midpoint_friction!(iv, 2)
                end
                if iv.wake
                    midpoint_friction!(iv, 3)
                end
            end

            # store primary variables
            if ibl < bl.itran[is]
                bl.ctau[ibl, is] = ami
            end
            if ibl >= bl.itran[is]
                bl.ctau[ibl, is] = cti
            end
            bl.theta[ibl, is] = thi
            bl.dstar[ibl, is] = dsi
            bl.ue[ibl, is] = uei
            bl.mass[ibl, is] = dsi * uei
            bl.tau[ibl, is] = T(0.5) * s2.r * s2.u * s2.u * s2.cf
            bl.dissipation[ibl, is] = s2.r * s2.u * s2.u * s2.u * s2.di * s2.hs * T(0.5)
            bl.ctau_eq[ibl, is] = s2.cq
            bl.delta[ibl, is] = s2.de
            bl.theta_star[ibl, is] = s2.hs * s2.t

            # set "1" variables to "2" variables for next streamwise station
            set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
            kinematics!(iv)
            copy_station!(s1, s2)

            # turbulent intervals will follow transition interval or TE
            if iv.tran || ibl == bl.ite[is]
                iv.turb = true

                # save transition location
                bl.forced[is] = iv.trforc
                bl.xi_tr[is] = iv.xt
            end

            iv.tran = false

            if ibl == bl.ite[is]
                thi = bl.theta[bl.ite[1], 1] + bl.theta[bl.ite[2], 2]
                dsi = bl.dstar[bl.ite[1], 1] + bl.dstar[bl.ite[2], 2] + p.te_normal
            end
        end
    end

    return sol
end

"""
    march_mixed!(sol)

March the boundary layers and wake in mixed mode using the current `ue` and `Hk` along a
quasi-normal line to the local `Ue-Hk` characteristic, updating transition locations.
Fortran: `MRCHDU` (xbl.f)
"""
function march_mixed!(sol::Solver{T}) where {T}
    p = sol.panels
    bl = sol.bl
    iv = sol.interval
    s1 = iv.s1
    s2 = iv.s2
    vs2 = iv.vs2
    vsrez = iv.vsrez
    vtmp = iv.work1
    vztmp = zeros(T, 4)

    deps = T(5.0e-6)

    # constant controlling how far Hk is allowed to deviate from the specified value
    senswt = T(1000.0)

    # variables that persist across stations and sides in the Fortran
    ami = zero(T)
    cti = zero(T)
    cte = zero(T)
    tte = zero(T)
    dte = zero(T)
    sens = zero(T)
    sennew = zero(T)

    for is in 1:2
        # set forced transition arc length position
        set_trip!(sol, is)

        # set leading edge pressure gradient parameter x/u du/dx
        xsi = bl.xi[2, is]
        uei = bl.ue[2, is]
        iv.bule = one(T)

        # old transition station
        itrold = bl.itran[is]

        iv.tran = false
        iv.turb = false
        bl.itran[is] = bl.ite[is]

        # march downstream
        for ibl in 2:bl.nbl[is]
            ibm = ibl - 1

            iv.simi = ibl == 2
            iv.wake = ibl > bl.ite[is]

            # initialize current station to existing variables
            xsi = bl.xi[ibl, is]
            uei = bl.ue[ibl, is]
            thi = bl.theta[ibl, is]
            dsi = bl.dstar[ibl, is]

            if ibl < itrold
                ami = bl.ctau[ibl, is]
                cti = T(0.03)
            else
                cti = bl.ctau[ibl, is]
                if cti <= zero(T)
                    cti = T(0.03)
                end
            end

            if iv.wake
                iw = ibl - bl.ite[is]
                dswaki = p.wake_gap[iw]
            else
                dswaki = zero(T)
            end

            if ibl <= bl.ite[is]
                dsi = max(dsi - dswaki, T(1.02000) * thi) + dswaki
            end
            if ibl > bl.ite[is]
                dsi = max(dsi - dswaki, T(1.00005) * thi) + dswaki
            end

            ueref = zero(T)
            hkref = zero(T)
            dmax = zero(T)
            converged = false

            # Newton iteration loop for current station
            for itbl in 1:25
                set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
                kinematics!(iv)

                # check for transition and set appropriate flags
                if !iv.simi && !iv.turb
                    check_transition!(iv)
                    ami = s2.ampl
                    if iv.tran
                        bl.itran[is] = ibl
                    end
                    if !iv.tran
                        bl.itran[is] = ibl + 2
                    end
                end

                if ibl == bl.ite[is] + 1
                    tte = bl.theta[bl.ite[1], 1] + bl.theta[bl.ite[2], 2]
                    dte = bl.dstar[bl.ite[1], 1] + bl.dstar[bl.ite[2], 2] + p.te_normal
                    cte = (bl.ctau[bl.ite[1], 1] * bl.theta[bl.ite[1], 1] +
                           bl.ctau[bl.ite[2], 2] * bl.theta[bl.ite[2], 2]) / tte
                    trailing_edge_equations!(iv, cte, tte, dte)
                else
                    assemble_interval!(iv)
                end

                # set baseline values on first iteration
                if itbl == 1
                    ueref = s2.u
                    hkref = s2.hk

                    # if current point ibl was turbulent and is now laminar, extrapolate baseline Hk
                    if ibl < bl.itran[is] && ibl >= itrold
                        uem = bl.ue[ibl - 1, is]
                        dsm = bl.dstar[ibl - 1, is]
                        thm = bl.theta[ibl - 1, is]
                        msq = uem * uem * iv.hstinv / (iv.gm1bl * (one(T) - T(0.5) * uem * uem * iv.hstinv))
                        hkref, _, _ = kinematic_shape(dsm / thm, msq)
                    end

                    # if current point ibl was laminar, reinitialize or extrapolate Ctau if now turbulent
                    if ibl < itrold
                        if iv.tran
                            bl.ctau[ibl, is] = T(0.03)
                        end
                        if iv.turb
                            bl.ctau[ibl, is] = bl.ctau[ibl - 1, is]
                        end
                        if iv.tran || iv.turb
                            cti = bl.ctau[ibl, is]
                            s2.s = cti
                        end
                    end
                end

                if iv.simi || ibl == bl.ite[is] + 1
                    # for similarity station or first wake point, prescribe Ue
                    vs2[4, 1] = zero(T)
                    vs2[4, 2] = zero(T)
                    vs2[4, 3] = zero(T)
                    vs2[4, 4] = s2.u_uei
                    vsrez[4] = ueref - s2.u
                else
                    # calculate Ue-Hk characteristic slope
                    # XFOIL quirk: keeps vsrez[1:3] in vztmp rather than zeroing them
                    @inbounds for k in 1:4
                        vztmp[k] = vsrez[k]
                        for l in 1:5
                            vtmp[k, l] = vs2[k, l]
                        end
                    end

                    # set unit dHk
                    vtmp[4, 1] = zero(T)
                    vtmp[4, 2] = s2.hk_t
                    vtmp[4, 3] = s2.hk_d
                    vtmp[4, 4] = s2.hk_u * s2.u_uei
                    vztmp[4] = one(T)

                    # calculate dUe response
                    gauss_solve!(vtmp, vztmp)

                    # set senswt * (normalized dUe/dHk)
                    sennew = senswt * vztmp[4] * hkref / ueref
                    if itbl <= 5
                        sens = sennew
                    elseif itbl <= 15
                        sens = T(0.5) * (sens + sennew)
                    end

                    # set prescribed Ue-Hk combination
                    vs2[4, 1] = zero(T)
                    vs2[4, 2] = s2.hk_t * hkref
                    vs2[4, 3] = s2.hk_d * hkref
                    vs2[4, 4] = (s2.hk_u * hkref + sens / ueref) * s2.u_uei
                    vsrez[4] = -(hkref^2) * (s2.hk / hkref - one(T)) -
                               sens * (s2.u / ueref - one(T))
                end

                # solve Newton system for current station
                gauss_solve!(vs2, vsrez)

                # determine max changes and underrelax if necessary
                dmax = max(abs(vsrez[2] / thi),
                           abs(vsrez[3] / dsi),
                           abs(vsrez[4] / uei))
                if ibl >= bl.itran[is]
                    dmax = max(dmax, abs(vsrez[1] / (T(10.0) * cti)))
                end

                rlx = one(T)
                if dmax > T(0.3)
                    rlx = T(0.3) / dmax
                end

                # update as usual
                if ibl < bl.itran[is]
                    ami = ami + rlx * vsrez[1]
                end
                if ibl >= bl.itran[is]
                    cti = cti + rlx * vsrez[1]
                end
                thi = thi + rlx * vsrez[2]
                dsi = dsi + rlx * vsrez[3]
                uei = uei + rlx * vsrez[4]

                # eliminate absurd transients
                if ibl >= bl.itran[is]
                    cti = min(cti, T(0.30))
                    cti = max(cti, T(0.0000001))
                end

                if ibl <= bl.ite[is]
                    hklim = T(1.02)
                else
                    hklim = T(1.00005)
                end
                msq = uei * uei * iv.hstinv / (iv.gm1bl * (one(T) - T(0.5) * uei * uei * iv.hstinv))
                dsw = dsi - dswaki
                dsw = limit_dstar(dsw, thi, msq, hklim)
                dsi = dsw + dswaki

                if dmax <= deps
                    converged = true
                    break
                end
            end

            if !converged
                @debug "MRCHDU: Convergence failed" station=ibl side=is residual=dmax

                # the current unconverged solution might still be reasonable...
                if !(dmax <= T(0.1))      # written this way so that a NaN is extrapolated too, as in XFOIL
                    # the current solution is garbage --> extrapolate values instead
                    if ibl > 3
                        if ibl <= bl.ite[is]
                            thi = bl.theta[ibm, is] * (bl.xi[ibl, is] / bl.xi[ibm, is])^T(0.5)
                            dsi = bl.dstar[ibm, is] * (bl.xi[ibl, is] / bl.xi[ibm, is])^T(0.5)
                            uei = bl.ue[ibm, is]
                        elseif ibl == bl.ite[is] + 1
                            cti = cte
                            thi = tte
                            dsi = dte
                            uei = bl.ue[ibm, is]
                        else
                            thi = bl.theta[ibm, is]
                            ratlen = (bl.xi[ibl, is] - bl.xi[ibm, is]) / (T(10.0) * bl.dstar[ibm, is])
                            dsi = (bl.dstar[ibm, is] + thi * ratlen) / (one(T) + ratlen)
                            uei = bl.ue[ibm, is]
                        end
                        if ibl == bl.itran[is]
                            cti = T(0.05)
                        end
                        if ibl > bl.itran[is]
                            cti = bl.ctau[ibm, is]
                        end
                    end
                end

                set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
                kinematics!(iv)

                # check for transition and set appropriate flags
                if !iv.simi && !iv.turb
                    check_transition!(iv)
                    ami = s2.ampl
                    if iv.tran
                        bl.itran[is] = ibl
                    end
                    if !iv.tran
                        bl.itran[is] = ibl + 2
                    end
                end

                # set all other extrapolated values for current station
                if ibl < bl.itran[is]
                    secondary_variables!(iv, 1)
                end
                if ibl >= bl.itran[is]
                    secondary_variables!(iv, 2)
                end
                if iv.wake
                    secondary_variables!(iv, 3)
                end

                if ibl < bl.itran[is]
                    midpoint_friction!(iv, 1)
                end
                if ibl >= bl.itran[is]
                    midpoint_friction!(iv, 2)
                end
                if iv.wake
                    midpoint_friction!(iv, 3)
                end
            end

            sens = sennew

            # store primary variables
            if ibl < bl.itran[is]
                bl.ctau[ibl, is] = ami
            end
            if ibl >= bl.itran[is]
                bl.ctau[ibl, is] = cti
            end
            bl.theta[ibl, is] = thi
            bl.dstar[ibl, is] = dsi
            bl.ue[ibl, is] = uei
            bl.mass[ibl, is] = dsi * uei
            bl.tau[ibl, is] = T(0.5) * s2.r * s2.u * s2.u * s2.cf
            bl.dissipation[ibl, is] = s2.r * s2.u * s2.u * s2.u * s2.di * s2.hs * T(0.5)
            bl.ctau_eq[ibl, is] = s2.cq
            bl.delta[ibl, is] = s2.de
            bl.theta_star[ibl, is] = s2.hs * s2.t

            # set "1" variables to "2" variables for next streamwise station
            set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
            kinematics!(iv)
            copy_station!(s1, s2)

            # turbulent intervals will follow transition interval or TE
            if iv.tran || ibl == bl.ite[is]
                iv.turb = true

                # save transition location
                bl.forced[is] = iv.trforc
                bl.xi_tr[is] = iv.xt
            end

            iv.tran = false
        end
    end

    return sol
end
