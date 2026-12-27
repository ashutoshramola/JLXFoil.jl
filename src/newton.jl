# SPDX-License-Identifier: GPL-2.0-or-later

"""
    build_newton_system!(sol)

Assemble the coupled global boundary-layer Newton system from the current BL state and
inviscid edge velocity sensitivities, initializing or marching the BL first.
Fortran: `SETBL` (xbl.f)
"""
function build_newton_system!(sol::Solver{T}) where {T}
    settings = sol.settings
    p = sol.panels
    inv = sol.inviscid
    bl = sol.bl
    nw = sol.newton
    iv = sol.interval
    op = sol.op
    s1 = iv.s1
    s2 = iv.s2
    vs1 = iv.vs1
    vs2 = iv.vs2
    vsrez = iv.vsrez
    vsr = iv.vsr
    vsm = iv.vsm
    vsx = iv.vsx

    # set the CL used to define Mach, Reynolds numbers
    clmr = op.fixed_alpha ? op.cl : op.cl_spec

    # set current MINF(CL) and REINF(CL)
    ma_clmr, re_clmr = set_mach_reynolds!(sol, clmr)
    msq_clmr = T(2.0) * op.mach * ma_clmr

    # set compressibility parameter TKLAM and derivative TK_MSQ
    set_compressibility!(sol)

    # set gas constants (= Cp/Cv and Cp/Cv - 1) and XFOIL quirk flags
    iv.gambl = settings.gamma_gas
    iv.gm1bl = settings.gamma_gas - one(T)
    iv.hvrat = settings.hvrat
    iv.fix_dilw = settings.fix_dilw

    # set parameters for compressibility correction
    iv.qinfbl = settings.qinf
    iv.tkbl = op.tklam
    iv.tkbl_ms = op.tkl_msq

    # stagnation density and 1/enthalpy
    iv.rstbl = (one(T) + T(0.5) * iv.gm1bl * op.mach^2)^(one(T) / iv.gm1bl)
    iv.rstbl_ms = T(0.5) * iv.rstbl / (one(T) + T(0.5) * iv.gm1bl * op.mach^2)

    iv.hstinv = iv.gm1bl * (op.mach / iv.qinfbl)^2 / (one(T) + T(0.5) * iv.gm1bl * op.mach^2)
    iv.hstinv_ms = iv.gm1bl * (one(T) / iv.qinfbl)^2 / (one(T) + T(0.5) * iv.gm1bl * op.mach^2) -
                   T(0.5) * iv.gm1bl * iv.hstinv / (one(T) + T(0.5) * iv.gm1bl * op.mach^2)

    # set Reynolds number based on freestream density, velocity, viscosity
    herat = one(T) - T(0.5) * iv.qinfbl^2 * iv.hstinv
    herat_ms = -T(0.5) * iv.qinfbl^2 * iv.hstinv_ms

    iv.reybl = op.re * sqrt(herat^3) * (one(T) + iv.hvrat) / (herat + iv.hvrat)
    iv.reybl_re = sqrt(herat^3) * (one(T) + iv.hvrat) / (herat + iv.hvrat)
    iv.reybl_ms = iv.reybl * (T(1.5) / herat - one(T) / (herat + iv.hvrat)) * herat_ms

    iv.amcrit = settings.ncrit
    iv.idampv = settings.amplification_model

    # save TE thickness
    iv.dwte = p.wake_gap[1]

    if !sol.valid.bl
        # initialize BL by marching with Ue (fudge at separation)
        march_direct!(sol)
        sol.valid.bl = true
    end

    # march BL with current Ue and Ds to establish transition
    march_mixed!(sol)

    usav = nw.usav
    for is in 1:2
        @inbounds for ibl in 2:bl.nbl[is]
            usav[ibl, is] = bl.ue[ibl, is]
        end
    end

    edge_velocity_from_mass!(sol)

    for is in 1:2
        @inbounds for ibl in 2:bl.nbl[is]
            temp = usav[ibl, is]
            usav[ibl, is] = bl.ue[ibl, is]
            bl.ue[ibl, is] = temp
        end
    end

    ile1 = bl.ipan[2, 1]
    ile2 = bl.ipan[2, 2]
    ite1 = bl.ipan[bl.ite[1], 1]
    ite2 = bl.ipan[bl.ite[2], 2]

    jvte1 = bl.isys[bl.ite[1], 1]
    jvte2 = bl.isys[bl.ite[2], 2]

    dule1 = bl.ue[2, 1] - usav[2, 1]
    dule2 = bl.ue[2, 2] - usav[2, 2]

    u1_m = nw.u1_m
    u2_m = nw.u2_m
    d1_m = nw.d1_m
    d2_m = nw.d2_m
    ule1_m = nw.ule1_m
    ule2_m = nw.ule2_m
    ute1_m = nw.ute1_m
    ute2_m = nw.ute2_m
    dij = inv.dij
    va = nw.va
    vb = nw.vb
    vdel = nw.vdel
    vm = nw.vm
    vz = nw.vz
    nsys = bl.nsys
    n = p.n

    # set LE and TE Ue sensitivities wrt all m values
    for js in 1:2
        @inbounds for jbl in 2:bl.nbl[js]
            j = bl.ipan[jbl, js]
            jv = bl.isys[jbl, js]
            ule1_m[jv] = -bl.vti[2, 1] * bl.vti[jbl, js] * dij[ile1, j]
            ule2_m[jv] = -bl.vti[2, 2] * bl.vti[jbl, js] * dij[ile2, j]
            ute1_m[jv] = -bl.vti[bl.ite[1], 1] * bl.vti[jbl, js] * dij[ite1, j]
            ute2_m[jv] = -bl.vti[bl.ite[2], 2] * bl.vti[jbl, js] * dij[ite2, j]
        end
    end

    ule1_a = bl.ue_inv_alpha[2, 1]
    ule2_a = bl.ue_inv_alpha[2, 2]

    # variables that persist across stations (and sides) in the Fortran
    ami = zero(T)
    cti = zero(T)

    # go over each boundary layer/wake
    for is in 1:2
        # there is no station "1" at similarity, so zero everything out
        for js in 1:2
            @inbounds for jbl in 2:bl.nbl[js]
                jv = bl.isys[jbl, js]
                u1_m[jv] = zero(T)
                d1_m[jv] = zero(T)
            end
        end
        u1_a = zero(T)
        d1_a = zero(T)

        due1 = zero(T)
        dds1 = zero(T)

        # similarity station pressure gradient parameter x/u du/dx
        iv.bule = one(T)

        # set forced transition arc length position
        set_trip!(sol, is)

        iv.tran = false
        iv.turb = false

        # sweep downstream setting up BL equation linearizations
        for ibl in 2:bl.nbl[is]
            iv_idx = bl.isys[ibl, is]

            iv.simi = ibl == 2
            iv.wake = ibl > bl.ite[is]
            iv.tran = ibl == bl.itran[is]
            iv.turb = ibl > bl.itran[is]

            i = bl.ipan[ibl, is]

            # set primary variables for current station
            # XFOIL quirk: ami is not refreshed at the transition station (ibl == itran)
            xsi = bl.xi[ibl, is]
            if ibl < bl.itran[is]
                ami = bl.ctau[ibl, is]
            end
            if ibl >= bl.itran[is]
                cti = bl.ctau[ibl, is]
            end
            uei = bl.ue[ibl, is]
            thi = bl.theta[ibl, is]
            mdi = bl.mass[ibl, is]

            dsi = mdi / uei

            if iv.wake
                iw = ibl - bl.ite[is]
                dswaki = p.wake_gap[iw]
            else
                dswaki = zero(T)
            end

            # set derivatives of dsi (= D2)
            d2_m2 = one(T) / uei
            d2_u2 = -dsi / uei

            for js in 1:2
                @inbounds for jbl in 2:bl.nbl[js]
                    j = bl.ipan[jbl, js]
                    jv = bl.isys[jbl, js]
                    u2_m[jv] = -bl.vti[ibl, is] * bl.vti[jbl, js] * dij[i, j]
                    d2_m[jv] = d2_u2 * u2_m[jv]
                end
            end
            d2_m[iv_idx] = d2_m[iv_idx] + d2_m2

            u2_a = bl.ue_inv_alpha[ibl, is]
            d2_a = d2_u2 * u2_a

            # "forced" changes due to mismatch between ue and usav = ue_inv + dij*mass
            due2 = bl.ue[ibl, is] - usav[ibl, is]
            dds2 = d2_u2 * due2

            set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)
            kinematics!(iv)

            # check for transition and set tran, xt, etc. if found
            if iv.tran
                check_transition!(iv)
                ami = s2.ampl
            end
            if ibl == bl.itran[is] && !iv.tran
                @debug "SETBL: Xtr???" n1=s1.ampl n2=s2.ampl
            end

            tte_tte1 = zero(T)
            tte_tte2 = zero(T)
            cte_cte1 = zero(T)
            cte_cte2 = zero(T)
            cte_tte1 = zero(T)
            cte_tte2 = zero(T)

            # assemble 10x4 linearized system for dCtau, dTh, dDs, dUe, dXi
            # at the previous "1" station and the current "2" station
            if ibl == bl.ite[is] + 1
                # define quantities at start of wake, adding TE base thickness to Dstar
                tte = bl.theta[bl.ite[1], 1] + bl.theta[bl.ite[2], 2]
                dte = bl.dstar[bl.ite[1], 1] + bl.dstar[bl.ite[2], 2] + p.te_normal
                cte = (bl.ctau[bl.ite[1], 1] * bl.theta[bl.ite[1], 1] +
                       bl.ctau[bl.ite[2], 2] * bl.theta[bl.ite[2], 2]) / tte
                trailing_edge_equations!(iv, cte, tte, dte)

                tte_tte1 = one(T)
                tte_tte2 = one(T)
                dte_mte1 = one(T) / bl.ue[bl.ite[1], 1]
                dte_ute1 = -bl.dstar[bl.ite[1], 1] / bl.ue[bl.ite[1], 1]
                dte_mte2 = one(T) / bl.ue[bl.ite[2], 2]
                dte_ute2 = -bl.dstar[bl.ite[2], 2] / bl.ue[bl.ite[2], 2]
                cte_cte1 = bl.theta[bl.ite[1], 1] / tte
                cte_cte2 = bl.theta[bl.ite[2], 2] / tte
                cte_tte1 = (bl.ctau[bl.ite[1], 1] - cte) / tte
                cte_tte2 = (bl.ctau[bl.ite[2], 2] - cte) / tte

                # re-define D1 sensitivities wrt m since D1 depends on both TE Ds values
                # XFOIL quirk: d1_a is not redefined here to include side 1's TE sensitivity
                for js in 1:2
                    @inbounds for jbl in 2:bl.nbl[js]
                        jv = bl.isys[jbl, js]
                        d1_m[jv] = dte_ute1 * ute1_m[jv] + dte_ute2 * ute2_m[jv]
                    end
                end
                d1_m[jvte1] = d1_m[jvte1] + dte_mte1
                d1_m[jvte2] = d1_m[jvte2] + dte_mte2

                # "forced" changes from ue - usav mismatch
                due1 = zero(T)
                dds1 = dte_ute1 * (bl.ue[bl.ite[1], 1] - usav[bl.ite[1], 1]) +
                       dte_ute2 * (bl.ue[bl.ite[2], 2] - usav[bl.ite[2], 2])
            else
                assemble_interval!(iv)
            end

            # save wall shear and equilibrium max shear coefficient for output
            bl.tau[ibl, is] = T(0.5) * s2.r * s2.u * s2.u * s2.cf
            bl.dissipation[ibl, is] = s2.r * s2.u * s2.u * s2.u * s2.di * s2.hs * T(0.5)
            bl.ctau_eq[ibl, is] = s2.cq
            bl.delta[ibl, is] = s2.de
            bl.uslip[ibl, is] = T(1.60) / (one(T) + s2.us)

            # set XI sensitivities wrt LE Ue changes
            if is == 1
                xi_ule1 = inv.s_stag_go
                xi_ule2 = -inv.s_stag_gp
            else
                xi_ule1 = -inv.s_stag_go
                xi_ule2 = inv.s_stag_gp
            end

            # stuff BL system coefficients into main Jacobian matrix
            for k in 1:3
                @inbounds for jv in 1:nsys
                    vm[k, jv, iv_idx] = vs1[k, 3] * d1_m[jv] + vs1[k, 4] * u1_m[jv] +
                                        vs2[k, 3] * d2_m[jv] + vs2[k, 4] * u2_m[jv] +
                                        (vs1[k, 5] + vs2[k, 5] + vsx[k]) *
                                        (xi_ule1 * ule1_m[jv] + xi_ule2 * ule2_m[jv])
                end

                vb[k, 1, iv_idx] = vs1[k, 1]
                vb[k, 2, iv_idx] = vs1[k, 2]

                va[k, 1, iv_idx] = vs2[k, 1]
                va[k, 2, iv_idx] = vs2[k, 2]

                if op.fixed_alpha
                    vdel[k, 2, iv_idx] = vsr[k] * re_clmr + vsm[k] * msq_clmr
                else
                    vdel[k, 2, iv_idx] = (vs1[k, 4] * u1_a + vs1[k, 3] * d1_a) +
                                         (vs2[k, 4] * u2_a + vs2[k, 3] * d2_a) +
                                         (vs1[k, 5] + vs2[k, 5] + vsx[k]) *
                                         (xi_ule1 * ule1_a + xi_ule2 * ule2_a)
                end

                vdel[k, 1, iv_idx] = vsrez[k] +
                                     (vs1[k, 4] * due1 + vs1[k, 3] * dds1) +
                                     (vs2[k, 4] * due2 + vs2[k, 3] * dds2) +
                                     (vs1[k, 5] + vs2[k, 5] + vsx[k]) *
                                     (xi_ule1 * dule1 + xi_ule2 * dule2)
            end

            if ibl == bl.ite[is] + 1
                # redefine coefficients for TTE, DTE, etc.
                for k in 1:3
                    vz[k, 1] = vs1[k, 1] * cte_cte1
                    vz[k, 2] = vs1[k, 1] * cte_tte1 + vs1[k, 2] * tte_tte1
                    vb[k, 1, iv_idx] = vs1[k, 1] * cte_cte2
                    vb[k, 2, iv_idx] = vs1[k, 1] * cte_tte2 + vs1[k, 2] * tte_tte2
                end
            end

            # turbulent intervals will follow if currently at transition interval
            if iv.tran
                iv.turb = true

                # save transition location
                bl.itran[is] = ibl
                bl.forced[is] = iv.trforc
                bl.xi_tr[is] = iv.xt

                # interpolate airfoil geometry to find transition x/c
                if is == 1
                    str = inv.s_stag - iv.xt
                else
                    str = inv.s_stag + iv.xt
                end
                chx = p.x_te - p.x_le
                chy = p.y_te - p.y_le
                chsq = chx^2 + chy^2
                xtr = spline_eval(str, view(p.x, 1:n), view(p.xs, 1:n), view(p.s, 1:n))
                ytr = spline_eval(str, view(p.y, 1:n), view(p.ys, 1:n), view(p.s, 1:n))
                bl.xtr[is] = ((xtr - p.x_le) * chx + (ytr - p.y_le) * chy) / chsq
                bl.ytr[is] = ((ytr - p.y_le) * chx - (xtr - p.x_le) * chy) / chsq
            end

            iv.tran = false

            if ibl == bl.ite[is]
                # set "2" variables at TE to wake correlations for next station
                iv.turb = true
                iv.wake = true
                secondary_variables!(iv, 3)
                midpoint_friction!(iv, 3)
            end

            for js in 1:2
                @inbounds for jbl in 2:bl.nbl[js]
                    jv = bl.isys[jbl, js]
                    u1_m[jv] = u2_m[jv]
                    d1_m[jv] = d2_m[jv]
                end
            end

            u1_a = u2_a
            d1_a = d2_a

            due1 = due2
            dds1 = dds2

            # set BL variables for next station
            copy_station!(s1, s2)
        end
    end

    return sol
end

"""
    update_solution!(sol)

Apply underrelaxed Newton updates to boundary-layer variables and either `cl` (when
`fixed_alpha` is true) or `alpha` (when `cl` is prescribed), computing RMS and max changes.
Fortran: `UPDATE` (xbl.f)
"""
function update_solution!(sol::Solver{T}) where {T}
    settings = sol.settings
    p = sol.panels
    inv = sol.inviscid
    bl = sol.bl
    nw = sol.newton
    op = sol.op

    unew = nw.unew
    u_ac = nw.u_ac
    qnew = nw.qnew
    q_ac = nw.q_ac
    vdel = nw.vdel
    dij = inv.dij

    # max allowable alpha changes per iteration
    dtor = T(pi) / T(180)
    dalmax = T(0.5) * dtor
    dalmin = -T(0.5) * dtor

    # max allowable CL change per iteration
    dclmax = T(0.5)
    dclmin = -T(0.5)
    if settings.mach_type != 1
        dclmin = max(-T(0.5), -T(0.9) * op.cl)
    end

    gamm1 = settings.gamma_gas - one(T)
    hstinv = gamm1 * (op.mach / settings.qinf)^2 / (one(T) + T(0.5) * gamm1 * op.mach^2)

    # calculate new Ue distribution assuming no under-relaxation;
    # also set the sensitivity of Ue wrt alpha or Re
    for is in 1:2
        for ibl in 2:bl.nbl[is]
            i = bl.ipan[ibl, is]

            dui = zero(T)
            dui_ac = zero(T)
            for js in 1:2
                @inbounds for jbl in 2:bl.nbl[js]
                    j = bl.ipan[jbl, js]
                    jv = bl.isys[jbl, js]
                    ue_m = -bl.vti[ibl, is] * bl.vti[jbl, js] * dij[i, j]
                    dui = dui + ue_m * (bl.mass[jbl, js] + vdel[3, 1, jv])
                    dui_ac = dui_ac + ue_m * (-vdel[3, 2, jv])
                end
            end

            # ue_inv depends on "AC" only if "AC" is alpha
            if op.fixed_alpha
                uinv_ac = zero(T)
            else
                uinv_ac = bl.ue_inv_alpha[ibl, is]
            end

            unew[ibl, is] = bl.ue_inv[ibl, is] + dui
            u_ac[ibl, is] = uinv_ac + dui_ac
        end
    end

    # set new Qtan from new Ue with appropriate sign change
    for is in 1:2
        @inbounds for ibl in 2:bl.ite[is]
            i = bl.ipan[ibl, is]
            qnew[i] = bl.vti[ibl, is] * unew[ibl, is]
            q_ac[i] = bl.vti[ibl, is] * u_ac[ibl, is]
        end
    end

    # calculate new CL from this new Qtan
    sa = sin(op.alpha)
    ca = cos(op.alpha)

    beta = sqrt(one(T) - op.mach^2)
    beta_msq = -T(0.5) / beta

    bfac = T(0.5) * op.mach^2 / (one(T) + beta)
    bfac_msq = T(0.5) / (one(T) + beta) -
               bfac / (one(T) + beta) * beta_msq

    clnew = zero(T)
    cl_a = zero(T)
    cl_ms = zero(T)
    cl_ac = zero(T)

    qinf = settings.qinf
    n = p.n

    i = 1
    cginc = one(T) - (qnew[i] / qinf)^2
    cpg1 = cginc / (beta + bfac * cginc)
    cpg1_ms = -cpg1 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc)

    cpi_q = -T(2.0) * qnew[i] / qinf^2
    cpc_cpi = (one(T) - bfac * cpg1) / (beta + bfac * cginc)
    cpg1_ac = cpc_cpi * cpi_q * q_ac[i]

    @inbounds for i in 1:n
        ip = i + 1
        if i == n
            ip = 1
        end

        cginc = one(T) - (qnew[ip] / qinf)^2
        cpg2 = cginc / (beta + bfac * cginc)
        cpg2_ms = -cpg2 / (beta + bfac * cginc) * (beta_msq + bfac_msq * cginc)

        cpi_q = -T(2.0) * qnew[ip] / qinf^2
        cpc_cpi = (one(T) - bfac * cpg2) / (beta + bfac * cginc)
        cpg2_ac = cpc_cpi * cpi_q * q_ac[ip]

        dx = (p.x[ip] - p.x[i]) * ca + (p.y[ip] - p.y[i]) * sa
        dx_a = -(p.x[ip] - p.x[i]) * sa + (p.y[ip] - p.y[i]) * ca

        ag = T(0.5) * (cpg2 + cpg1)
        ag_ms = T(0.5) * (cpg2_ms + cpg1_ms)
        ag_ac = T(0.5) * (cpg2_ac + cpg1_ac)

        clnew = clnew + dx * ag
        cl_a = cl_a + dx_a * ag
        cl_ms = cl_ms + dx * ag_ms
        cl_ac = cl_ac + dx * ag_ac

        cpg1 = cpg2
        cpg1_ms = cpg2_ms
        cpg1_ac = cpg2_ac
    end

    # initialize under-relaxation factor
    rlx = one(T)

    if op.fixed_alpha
        # alpha is prescribed: AC is CL
        # set change in Re to account for CL changing, since Re = Re(CL)
        dac = (clnew - op.cl) / (one(T) - cl_ac - cl_ms * T(2.0) * op.mach * op.mach_cl)

        # set under-relaxation factor if CL change is too large
        if rlx * dac > dclmax
            rlx = dclmax / dac
        end
        if rlx * dac < dclmin
            rlx = dclmin / dac
        end
    else
        # CL is prescribed: AC is alpha
        # set change in alpha to drive CL to prescribed value
        dac = (clnew - op.cl_spec) / (zero(T) - cl_ac - cl_a)

        # set under-relaxation factor if alpha change is too large
        if rlx * dac > dalmax
            rlx = dalmax / dac
        end
        if rlx * dac < dalmin
            rlx = dalmin / dac
        end
    end

    rmsbl = zero(T)
    rmxbl = zero(T)

    dhi = T(1.5)
    dlo = -T(0.5)

    # calculate changes in BL variables and under-relaxation if needed
    for is in 1:2
        for ibl in 2:bl.nbl[is]
            iv_idx = bl.isys[ibl, is]

            # set changes without underrelaxation
            dctau = vdel[1, 1, iv_idx] - dac * vdel[1, 2, iv_idx]
            dthet = vdel[2, 1, iv_idx] - dac * vdel[2, 2, iv_idx]
            dmass = vdel[3, 1, iv_idx] - dac * vdel[3, 2, iv_idx]
            duedg = unew[ibl, is] + dac * u_ac[ibl, is] - bl.ue[ibl, is]
            ddstr = (dmass - bl.dstar[ibl, is] * duedg) / bl.ue[ibl, is]

            # normalize changes
            if ibl < bl.itran[is]
                dn1 = dctau / T(10.0)
            else
                dn1 = dctau / bl.ctau[ibl, is]
            end
            dn2 = dthet / bl.theta[ibl, is]
            dn3 = ddstr / bl.dstar[ibl, is]
            dn4 = abs(duedg) / T(0.25)

            # accumulate for rms change
            rmsbl = rmsbl + dn1^2 + dn2^2 + dn3^2 + dn4^2

            # see if Ctau needs underrelaxation
            rdn1 = rlx * dn1
            if abs(dn1) > abs(rmxbl)
                rmxbl = dn1
                if ibl < bl.itran[is]
                    nw.max_variable = 'n'
                end
                if ibl >= bl.itran[is]
                    nw.max_variable = 'C'
                end
                nw.max_station = ibl
                nw.max_side = is
            end
            if rdn1 > dhi
                rlx = dhi / dn1
            end
            if rdn1 < dlo
                rlx = dlo / dn1
            end

            # see if Theta needs underrelaxation
            rdn2 = rlx * dn2
            if abs(dn2) > abs(rmxbl)
                rmxbl = dn2
                nw.max_variable = 'T'
                nw.max_station = ibl
                nw.max_side = is
            end
            if rdn2 > dhi
                rlx = dhi / dn2
            end
            if rdn2 < dlo
                rlx = dlo / dn2
            end

            # see if Dstar needs underrelaxation
            rdn3 = rlx * dn3
            if abs(dn3) > abs(rmxbl)
                rmxbl = dn3
                nw.max_variable = 'D'
                nw.max_station = ibl
                nw.max_side = is
            end
            if rdn3 > dhi
                rlx = dhi / dn3
            end
            if rdn3 < dlo
                rlx = dlo / dn3
            end

            # see if Ue needs underrelaxation
            rdn4 = rlx * dn4
            if abs(dn4) > abs(rmxbl)
                # XFOIL quirk: compares |dn4| = 4*|duedg| but stores unscaled duedg
                rmxbl = duedg
                nw.max_variable = 'U'
                nw.max_station = ibl
                nw.max_side = is
            end
            if rdn4 > dhi
                rlx = dhi / dn4
            end
            if rdn4 < dlo
                rlx = dlo / dn4
            end
        end
    end

    # set true rms change
    # XFOIL quirk: divides by 4*(nbl[1]+nbl[2]) even though station 1 is skipped on each side
    rmsbl = sqrt(rmsbl / (T(4.0) * T(bl.nbl[1] + bl.nbl[2])))

    nw.rms = rmsbl
    nw.max_change = rmxbl
    nw.relaxation = rlx

    if op.fixed_alpha
        # set underrelaxed change in CL (which drives Re(CL) / M(CL))
        op.cl = op.cl + rlx * dac
    else
        # set underrelaxed change in alpha
        op.alpha = op.alpha + rlx * dac
    end

    # update BL variables with underrelaxed changes
    for is in 1:2
        for ibl in 2:bl.nbl[is]
            iv_idx = bl.isys[ibl, is]

            dctau = vdel[1, 1, iv_idx] - dac * vdel[1, 2, iv_idx]
            dthet = vdel[2, 1, iv_idx] - dac * vdel[2, 2, iv_idx]
            dmass = vdel[3, 1, iv_idx] - dac * vdel[3, 2, iv_idx]
            duedg = unew[ibl, is] + dac * u_ac[ibl, is] - bl.ue[ibl, is]
            ddstr = (dmass - bl.dstar[ibl, is] * duedg) / bl.ue[ibl, is]

            bl.ctau[ibl, is] = bl.ctau[ibl, is] + rlx * dctau
            bl.theta[ibl, is] = bl.theta[ibl, is] + rlx * dthet
            bl.dstar[ibl, is] = bl.dstar[ibl, is] + rlx * ddstr
            bl.ue[ibl, is] = bl.ue[ibl, is] + rlx * duedg

            if ibl > bl.ite[is]
                iw = ibl - bl.ite[is]
                dswaki = p.wake_gap[iw]
            else
                dswaki = zero(T)
            end

            # eliminate absurd transients
            if ibl >= bl.itran[is]
                bl.ctau[ibl, is] = min(bl.ctau[ibl, is], T(0.25))
            end

            if ibl <= bl.ite[is]
                hklim = T(1.02)
            else
                hklim = T(1.00005)
            end
            msq = bl.ue[ibl, is]^2 * hstinv /
                  (gamm1 * (one(T) - T(0.5) * bl.ue[ibl, is]^2 * hstinv))
            dsw = bl.dstar[ibl, is] - dswaki
            dsw = limit_dstar(dsw, bl.theta[ibl, is], msq, hklim)
            bl.dstar[ibl, is] = dsw + dswaki

            # set new mass defect (nonlinear update)
            bl.mass[ibl, is] = bl.dstar[ibl, is] * bl.ue[ibl, is]
        end

        # make sure there are no "islands" of negative Ue
        for ibl in 3:bl.ite[is]
            if bl.ue[ibl - 1, is] > zero(T) && bl.ue[ibl, is] <= zero(T)
                bl.ue[ibl, is] = bl.ue[ibl - 1, is]
                bl.mass[ibl, is] = bl.dstar[ibl, is] * bl.ue[ibl, is]
            end
        end
    end

    # equate upper wake arrays to lower wake arrays
    @inbounds for kbl in 1:(bl.nbl[2] - bl.ite[2])
        bl.ctau[bl.ite[1] + kbl, 1] = bl.ctau[bl.ite[2] + kbl, 2]
        bl.theta[bl.ite[1] + kbl, 1] = bl.theta[bl.ite[2] + kbl, 2]
        bl.dstar[bl.ite[1] + kbl, 1] = bl.dstar[bl.ite[2] + kbl, 2]
        bl.ue[bl.ite[1] + kbl, 1] = bl.ue[bl.ite[2] + kbl, 2]
        bl.tau[bl.ite[1] + kbl, 1] = bl.tau[bl.ite[2] + kbl, 2]
        bl.dissipation[bl.ite[1] + kbl, 1] = bl.dissipation[bl.ite[2] + kbl, 2]
        bl.ctau_eq[bl.ite[1] + kbl, 1] = bl.ctau_eq[bl.ite[2] + kbl, 2]
        bl.delta[bl.ite[1] + kbl, 1] = bl.delta[bl.ite[2] + kbl, 2]
        bl.theta_star[bl.ite[1] + kbl, 1] = bl.theta_star[bl.ite[2] + kbl, 2]
    end

    return sol
end
