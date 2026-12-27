# SPDX-License-Identifier: GPL-2.0-or-later

"""
    streamfunction!(sol, i, xi, yi, nxi, nyi, siglin) -> (psi, psi_ni)

Evaluate the streamfunction `psi` and its normal derivative `psi_ni` at `(xi, yi)`
with unit normal `(nxi, nyi)` due to freestream and airfoil vorticity (and TE panel).
Fills `dzdg`, `dqdg`, `dzdm`, `dqdm`, `qtan1`, `qtan2`, `sigte`, and `gamte` on `sol.inviscid`.
Fortran: `PSILIN` (xpanel.f)
"""
function streamfunction!(sol::Solver{T}, i::Integer, xi_in::Real, yi_in::Real,
                         nxi_in::Real, nyi_in::Real, siglin::Bool) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    x = p.x
    y = p.y
    s = p.s
    apanel = p.angle

    gam = inv.gamma
    gamu = inv.gamma_unit
    dzdg = inv.dzdg
    dzdm = inv.dzdm
    dqdg = inv.dqdg
    dqdm = inv.dqdm

    xi = T(xi_in)
    yi = T(yi_in)
    nxi = T(nxi_in)
    nyi = T(nyi_in)

    pi_t = T(pi)
    hopi = T(0.5) / pi_t
    qopi = T(0.25) / pi_t

    # Distance tolerance for determining if two TE points coincide
    seps = (s[n] - s[1]) * T(1e-5)

    io = Int(i)

    cosa = cos(sol.op.alpha)
    sina = sin(sol.op.alpha)
    qinf = sol.settings.qinf

    @inbounds for jo in 1:n
        dzdg[jo] = zero(T)
        dqdg[jo] = zero(T)
    end

    @inbounds for jo in 1:n
        dzdm[jo] = zero(T)
        dqdm[jo] = zero(T)
    end

    psi = zero(T)
    psi_ni = zero(T)

    qtan1 = zero(T)
    qtan2 = zero(T)

    if p.sharp
        scs = one(T)
        sds = zero(T)
    else
        scs = p.te_normal / p.te_gap
        sds = p.te_stream / p.te_gap
    end

    for jo in 1:n
        jp = jo + 1

        jm = jo - 1
        jq = jp + 1

        if jo == 1
            jm = jo
        elseif jo == n - 1
            jq = jp
        elseif jo == n
            jp = 1
            if (x[jo] - x[jp])^2 + (y[jo] - y[jp])^2 < seps^2
                break
            end
        end

        dso = sqrt((x[jo] - x[jp])^2 + (y[jo] - y[jp])^2)

        # Skip null panel
        if dso == zero(T)
            continue
        end

        dsio = one(T) / dso

        apan = apanel[jo]

        rx1 = xi - x[jo]
        ry1 = yi - y[jo]
        rx2 = xi - x[jp]
        ry2 = yi - y[jp]

        sx = (x[jp] - x[jo]) * dsio
        sy = (y[jp] - y[jo]) * dsio

        x1 = sx * rx1 + sy * ry1
        x2 = sx * rx2 + sy * ry2
        yy = sx * ry1 - sy * rx1

        rs1 = rx1 * rx1 + ry1 * ry1
        rs2 = rx2 * rx2 + ry2 * ry2

        # Reflection flag sgn avoids arctan branch-cut problems off the airfoil
        if io >= 1 && io <= n
            sgn = one(T)
        else
            sgn = copysign(one(T), yy)
        end

        # log(r^2) and atan(x/y), corrected for reflection
        if io != jo && rs1 > zero(T)
            g1 = log(rs1)
            t1 = atan(sgn * x1, sgn * yy) + (T(0.5) - T(0.5) * sgn) * pi_t
        else
            g1 = zero(T)
            t1 = zero(T)
        end

        if io != jp && rs2 > zero(T)
            g2 = log(rs2)
            t2 = atan(sgn * x2, sgn * yy) + (T(0.5) - T(0.5) * sgn) * pi_t
        else
            g2 = zero(T)
            t2 = zero(T)
        end

        x1i = sx * nxi + sy * nyi
        x2i = sx * nxi + sy * nyi
        yyi = sx * nyi - sy * nxi

        if jo == n
            # Trailing edge panel (constant source + constant vortex)
            psig = T(0.5) * yy * (g1 - g2) + x2 * (t2 - apan) - x1 * (t1 - apan)
            pgam = T(0.5) * x1 * g1 - T(0.5) * x2 * g2 + x2 - x1 + yy * (t1 - t2)

            psigx1 = -(t1 - apan)
            psigx2 = t2 - apan
            psigyy = T(0.5) * (g1 - g2)
            pgamx1 = T(0.5) * g1
            pgamx2 = -T(0.5) * g2
            pgamyy = t1 - t2

            psigni = psigx1 * x1i + psigx2 * x2i + psigyy * yyi
            pgamni = pgamx1 * x1i + pgamx2 * x2i + pgamyy * yyi

            # TE panel source and vortex strengths
            sigte1 = T(0.5) * scs * (gamu[jp, 1] - gamu[jo, 1])
            sigte2 = T(0.5) * scs * (gamu[jp, 2] - gamu[jo, 2])
            gamte1 = -T(0.5) * sds * (gamu[jp, 1] - gamu[jo, 1])
            gamte2 = -T(0.5) * sds * (gamu[jp, 2] - gamu[jo, 2])

            sigte = T(0.5) * scs * (gam[jp] - gam[jo])
            gamte = -T(0.5) * sds * (gam[jp] - gam[jo])
            inv.sigte = sigte
            inv.gamte = gamte

            # TE panel contribution to Psi
            psi = psi + hopi * (psig * sigte + pgam * gamte)

            # dPsi/dGam
            dzdg[jo] = dzdg[jo] - hopi * psig * scs * T(0.5)
            dzdg[jp] = dzdg[jp] + hopi * psig * scs * T(0.5)

            dzdg[jo] = dzdg[jo] + hopi * pgam * sds * T(0.5)
            dzdg[jp] = dzdg[jp] - hopi * pgam * sds * T(0.5)

            # dPsi/dni
            psi_ni = psi_ni + hopi * (psigni * sigte + pgamni * gamte)

            qtan1 = qtan1 + hopi * (psigni * sigte1 + pgamni * gamte1)
            qtan2 = qtan2 + hopi * (psigni * sigte2 + pgamni * gamte2)

            dqdg[jo] = dqdg[jo] - hopi * (psigni * T(0.5) * scs - pgamni * T(0.5) * sds)
            dqdg[jp] = dqdg[jp] + hopi * (psigni * T(0.5) * scs - pgamni * T(0.5) * sds)

            break
        end

        if siglin
            # Midpoint quantities for piecewise-linear source half-panels
            x0 = T(0.5) * (x1 + x2)
            rs0 = x0 * x0 + yy * yy
            g0 = log(rs0)
            t0 = atan(sgn * x0, sgn * yy) + (T(0.5) - T(0.5) * sgn) * pi_t

            # Source sensitivities for 1-0 half-panel (SIG is zero in analysis)
            dxinv = one(T) / (x1 - x0)
            psum = x0 * (t0 - apan) - x1 * (t1 - apan) + T(0.5) * yy * (g1 - g0)
            pdif = ((x1 + x0) * psum + rs1 * (t1 - apan) - rs0 * (t0 - apan) +
                    (x0 - x1) * yy) * dxinv

            psx1 = -(t1 - apan)
            psx0 = t0 - apan
            psyy = T(0.5) * (g1 - g0)

            pdx1 = ((x1 + x0) * psx1 + psum + 2 * x1 * (t1 - apan) - pdif) * dxinv
            pdx0 = ((x1 + x0) * psx0 + psum - 2 * x0 * (t0 - apan) + pdif) * dxinv
            pdyy = ((x1 + x0) * psyy + 2 * (x0 - x1 + yy * (t1 - t0))) * dxinv

            dsm = sqrt((x[jp] - x[jm])^2 + (y[jp] - y[jm])^2)
            dsim = one(T) / dsm

            # dPsi/dm
            dzdm[jm] = dzdm[jm] + qopi * (-psum * dsim + pdif * dsim)
            dzdm[jo] = dzdm[jo] + qopi * (-psum * dsio - pdif * dsio)
            dzdm[jp] = dzdm[jp] + qopi * (psum * (dsio + dsim) + pdif * (dsio - dsim))

            # dQtan/dm
            psni = psx1 * x1i + psx0 * (x1i + x2i) * T(0.5) + psyy * yyi
            pdni = pdx1 * x1i + pdx0 * (x1i + x2i) * T(0.5) + pdyy * yyi

            dqdm[jm] = dqdm[jm] + qopi * (-psni * dsim + pdni * dsim)
            dqdm[jo] = dqdm[jo] + qopi * (-psni * dsio - pdni * dsio)
            dqdm[jp] = dqdm[jp] + qopi * (psni * (dsio + dsim) + pdni * (dsio - dsim))

            # Source sensitivities for 0-2 half-panel
            dxinv = one(T) / (x0 - x2)
            psum = x2 * (t2 - apan) - x0 * (t0 - apan) + T(0.5) * yy * (g0 - g2)
            pdif = ((x0 + x2) * psum + rs0 * (t0 - apan) - rs2 * (t2 - apan) +
                    (x2 - x0) * yy) * dxinv

            psx0 = -(t0 - apan)
            psx2 = t2 - apan
            psyy = T(0.5) * (g0 - g2)

            pdx0 = ((x0 + x2) * psx0 + psum + 2 * x0 * (t0 - apan) - pdif) * dxinv
            pdx2 = ((x0 + x2) * psx2 + psum - 2 * x2 * (t2 - apan) + pdif) * dxinv
            pdyy = ((x0 + x2) * psyy + 2 * (x2 - x0 + yy * (t0 - t2))) * dxinv

            dsp = sqrt((x[jq] - x[jo])^2 + (y[jq] - y[jo])^2)
            dsip = one(T) / dsp

            # dPsi/dm
            dzdm[jo] = dzdm[jo] + qopi * (-psum * (dsip + dsio) - pdif * (dsip - dsio))
            dzdm[jp] = dzdm[jp] + qopi * (psum * dsio - pdif * dsio)
            dzdm[jq] = dzdm[jq] + qopi * (psum * dsip + pdif * dsip)

            # dQtan/dm
            psni = psx0 * (x1i + x2i) * T(0.5) + psx2 * x2i + psyy * yyi
            pdni = pdx0 * (x1i + x2i) * T(0.5) + pdx2 * x2i + pdyy * yyi

            dqdm[jo] = dqdm[jo] + qopi * (-psni * (dsip + dsio) - pdni * (dsip - dsio))
            dqdm[jp] = dqdm[jp] + qopi * (psni * dsio - pdni * dsio)
            dqdm[jq] = dqdm[jq] + qopi * (psni * dsip + pdni * dsip)
        end

        # Vortex panel contribution to Psi
        dxinv = one(T) / (x1 - x2)
        psis = T(0.5) * x1 * g1 - T(0.5) * x2 * g2 + x2 - x1 + yy * (t1 - t2)
        psid = ((x1 + x2) * psis + T(0.5) * (rs2 * g2 - rs1 * g1 + x1 * x1 - x2 * x2)) * dxinv

        psx1 = T(0.5) * g1
        psx2 = -T(0.5) * g2
        psyy = t1 - t2

        pdx1 = ((x1 + x2) * psx1 + psis - x1 * g1 - psid) * dxinv
        pdx2 = ((x1 + x2) * psx2 + psis + x2 * g2 + psid) * dxinv
        pdyy = ((x1 + x2) * psyy - yy * (g1 - g2)) * dxinv

        gsum1 = gamu[jp, 1] + gamu[jo, 1]
        gsum2 = gamu[jp, 2] + gamu[jo, 2]
        gdif1 = gamu[jp, 1] - gamu[jo, 1]
        gdif2 = gamu[jp, 2] - gamu[jo, 2]

        gsum = gam[jp] + gam[jo]
        gdif = gam[jp] - gam[jo]

        psi = psi + qopi * (psis * gsum + psid * gdif)

        # dPsi/dGam
        dzdg[jo] = dzdg[jo] + qopi * (psis - psid)
        dzdg[jp] = dzdg[jp] + qopi * (psis + psid)

        # dPsi/dni
        psni = psx1 * x1i + psx2 * x2i + psyy * yyi
        pdni = pdx1 * x1i + pdx2 * x2i + pdyy * yyi
        psi_ni = psi_ni + qopi * (gsum * psni + gdif * pdni)

        qtan1 = qtan1 + qopi * (gsum1 * psni + gdif1 * pdni)
        qtan2 = qtan2 + qopi * (gsum2 * psni + gdif2 * pdni)

        dqdg[jo] = dqdg[jo] + qopi * (psni - pdni)
        dqdg[jp] = dqdg[jp] + qopi * (psni + pdni)
    end

    # Freestream terms
    psi = psi + qinf * (cosa * yi - sina * xi)
    psi_ni = psi_ni + qinf * (cosa * nyi - sina * nxi)

    qtan1 = qtan1 + qinf * nyi
    qtan2 = qtan2 - qinf * nxi

    inv.qtan1 = qtan1
    inv.qtan2 = qtan2

    return (psi, psi_ni)
end

"""
    wake_streamfunction!(sol, i, xi, yi, nxi, nyi) -> (psi, psi_ni)

Evaluate the sensitivity vectors `dzdm` (dPsi/dSig) and `dqdm` (dQtan/dSig)
for wake source panels `n+1:n+nw` at `(xi, yi)` with unit normal `(nxi, nyi)`.
Returns `(psi, psi_ni)` (both zero in analysis since `SIG = 0`).
Fortran: `PSWLIN` (xpanel.f)
"""
function wake_streamfunction!(sol::Solver{T}, i::Integer, xi_in::Real, yi_in::Real,
                              nxi_in::Real, nyi_in::Real) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    nw = p.nw
    x = p.x
    y = p.y
    apanel = p.angle

    dzdm = inv.dzdm
    dqdm = inv.dqdm

    xi = T(xi_in)
    yi = T(yi_in)
    nxi = T(nxi_in)
    nyi = T(nyi_in)

    pi_t = T(pi)
    qopi = T(0.25) / pi_t

    io = Int(i)

    @inbounds for jo in (n + 1):(n + nw)
        dzdm[jo] = zero(T)
        dqdm[jo] = zero(T)
    end

    psi = zero(T)
    psi_ni = zero(T)

    for jo in (n + 1):(n + nw - 1)
        jp = jo + 1

        jm = jo - 1
        jq = jp + 1
        if jo == n + 1
            jm = jo
        elseif jo == n + nw - 1
            jq = jp
        end

        dso = sqrt((x[jo] - x[jp])^2 + (y[jo] - y[jp])^2)
        dsio = one(T) / dso

        apan = apanel[jo]

        rx1 = xi - x[jo]
        ry1 = yi - y[jo]
        rx2 = xi - x[jp]
        ry2 = yi - y[jp]

        sx = (x[jp] - x[jo]) * dsio
        sy = (y[jp] - y[jo]) * dsio

        x1 = sx * rx1 + sy * ry1
        x2 = sx * rx2 + sy * ry2
        yy = sx * ry1 - sy * rx1

        rs1 = rx1 * rx1 + ry1 * ry1
        rs2 = rx2 * rx2 + ry2 * ry2

        if io >= n + 1 && io <= n + nw
            sgn = one(T)
        else
            sgn = copysign(one(T), yy)
        end

        if io != jo && rs1 > zero(T)
            g1 = log(rs1)
            t1 = atan(sgn * x1, sgn * yy) - (T(0.5) - T(0.5) * sgn) * pi_t
        else
            g1 = zero(T)
            t1 = zero(T)
        end

        if io != jp && rs2 > zero(T)
            g2 = log(rs2)
            t2 = atan(sgn * x2, sgn * yy) - (T(0.5) - T(0.5) * sgn) * pi_t
        else
            g2 = zero(T)
            t2 = zero(T)
        end

        x1i = sx * nxi + sy * nyi
        x2i = sx * nxi + sy * nyi
        yyi = sx * nyi - sy * nxi

        # Midpoint quantities
        x0 = T(0.5) * (x1 + x2)
        rs0 = x0 * x0 + yy * yy
        g0 = log(rs0)
        t0 = atan(sgn * x0, sgn * yy) - (T(0.5) - T(0.5) * sgn) * pi_t

        # Source sensitivities for 1-0 half-panel (SIG is zero in analysis)
        dxinv = one(T) / (x1 - x0)
        psum = x0 * (t0 - apan) - x1 * (t1 - apan) + T(0.5) * yy * (g1 - g0)
        pdif = ((x1 + x0) * psum + rs1 * (t1 - apan) - rs0 * (t0 - apan) +
                (x0 - x1) * yy) * dxinv

        psx1 = -(t1 - apan)
        psx0 = t0 - apan
        psyy = T(0.5) * (g1 - g0)

        pdx1 = ((x1 + x0) * psx1 + psum + 2 * x1 * (t1 - apan) - pdif) * dxinv
        pdx0 = ((x1 + x0) * psx0 + psum - 2 * x0 * (t0 - apan) + pdif) * dxinv
        pdyy = ((x1 + x0) * psyy + 2 * (x0 - x1 + yy * (t1 - t0))) * dxinv

        dsm = sqrt((x[jp] - x[jm])^2 + (y[jp] - y[jm])^2)
        dsim = one(T) / dsm

        # dPsi/dm
        dzdm[jm] = dzdm[jm] + qopi * (-psum * dsim + pdif * dsim)
        dzdm[jo] = dzdm[jo] + qopi * (-psum * dsio - pdif * dsio)
        dzdm[jp] = dzdm[jp] + qopi * (psum * (dsio + dsim) + pdif * (dsio - dsim))

        # dQtan/dm
        psni = psx1 * x1i + psx0 * (x1i + x2i) * T(0.5) + psyy * yyi
        pdni = pdx1 * x1i + pdx0 * (x1i + x2i) * T(0.5) + pdyy * yyi

        dqdm[jm] = dqdm[jm] + qopi * (-psni * dsim + pdni * dsim)
        dqdm[jo] = dqdm[jo] + qopi * (-psni * dsio - pdni * dsio)
        dqdm[jp] = dqdm[jp] + qopi * (psni * (dsio + dsim) + pdni * (dsio - dsim))

        # Source sensitivities for 0-2 half-panel
        dxinv = one(T) / (x0 - x2)
        psum = x2 * (t2 - apan) - x0 * (t0 - apan) + T(0.5) * yy * (g0 - g2)
        pdif = ((x0 + x2) * psum + rs0 * (t0 - apan) - rs2 * (t2 - apan) +
                (x2 - x0) * yy) * dxinv

        psx0 = -(t0 - apan)
        psx2 = t2 - apan
        psyy = T(0.5) * (g0 - g2)

        pdx0 = ((x0 + x2) * psx0 + psum + 2 * x0 * (t0 - apan) - pdif) * dxinv
        pdx2 = ((x0 + x2) * psx2 + psum - 2 * x2 * (t2 - apan) + pdif) * dxinv
        pdyy = ((x0 + x2) * psyy + 2 * (x2 - x0 + yy * (t0 - t2))) * dxinv

        dsp = sqrt((x[jq] - x[jo])^2 + (y[jq] - y[jo])^2)
        dsip = one(T) / dsp

        # dPsi/dm
        dzdm[jo] = dzdm[jo] + qopi * (-psum * (dsip + dsio) - pdif * (dsip - dsio))
        dzdm[jp] = dzdm[jp] + qopi * (psum * dsio - pdif * dsio)
        dzdm[jq] = dzdm[jq] + qopi * (psum * dsip + pdif * dsip)

        # dQtan/dm
        psni = psx0 * (x1i + x2i) * T(0.5) + psx2 * x2i + psyy * yyi
        pdni = pdx0 * (x1i + x2i) * T(0.5) + pdx2 * x2i + pdyy * yyi

        dqdm[jo] = dqdm[jo] + qopi * (-psni * (dsip + dsio) - pdni * (dsip - dsio))
        dqdm[jp] = dqdm[jp] + qopi * (psni * dsio - pdni * dsio)
        dqdm[jq] = dqdm[jq] + qopi * (psni * dsip + pdni * dsip)
    end

    return (psi, psi_ni)
end

"""
    solve_unit_vorticity!(sol)

Assemble and LU-factor the inviscid streamfunction matrix `aij`, populate airfoil
columns of `bij`, and solve for the two unit vorticity distributions at alpha = 0
and 90 degrees (`gamma_unit` and airfoil `q_unit`).
Fortran: `GGCALC` (xpanel.f)
"""
function solve_unit_vorticity!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    x = p.x
    y = p.y
    xs = p.xs
    ys = p.ys
    nx = p.nx
    ny = p.ny

    gam = inv.gamma
    gamu = inv.gamma_unit
    aij = inv.aij
    bij = inv.bij
    dzdg = inv.dzdg
    dzdm = inv.dzdm
    dqdg = inv.dqdg
    dqdm = inv.dqdm
    q_unit = inv.q_unit
    qinf = sol.settings.qinf

    # Distance of internal control point ahead of sharp TE
    # (fraction of smaller panel length adjacent to TE)
    bwt = T(0.1)

    @inbounds for i in 1:n
        gam[i] = zero(T)
        gamu[i, 1] = zero(T)
        gamu[i, 2] = zero(T)
    end
    inv.psi0 = zero(T)

    # Set up matrix system for Psi = Psio on airfoil surface
    for i in 1:n
        streamfunction!(sol, i, x[i], y[i], nx[i], ny[i], true)

        # RES1 = PSI(0) - PSIO, RES2 = PSI(90) - PSIO
        res1 = qinf * y[i]
        res2 = -qinf * x[i]

        @inbounds for j in 1:n
            aij[i, j] = dzdg[j]
        end

        @inbounds for j in 1:n
            bij[i, j] = -dzdm[j]
        end

        # dRes/dPsio
        aij[i, n + 1] = -one(T)

        gamu[i, 1] = -res1
        gamu[i, 2] = -res2
    end

    # Kutta condition: GAM(1) + GAM(N) = 0
    res = zero(T)

    @inbounds for j in 1:(n + 1)
        aij[n + 1, j] = zero(T)
    end

    aij[n + 1, 1] = one(T)
    aij[n + 1, n] = one(T)

    gamu[n + 1, 1] = -res
    gamu[n + 1, 2] = -res

    # Kutta condition has no direct source influence
    @inbounds for j in 1:n
        bij[n + 1, j] = zero(T)
    end

    if p.sharp
        # Replace row N with zero internal velocity along TE bisector
        ag1 = atan(-ys[1], -xs[1])
        ag2 = continuous_atan(ys[n], xs[n], ag1)
        abis = T(0.5) * (ag1 + ag2)
        cbis = cos(abis)
        sbis = sin(abis)

        ds1 = sqrt((x[1] - x[2])^2 + (y[1] - y[2])^2)
        ds2 = sqrt((x[n] - x[n - 1])^2 + (y[n] - y[n - 1])^2)
        dsmin = min(ds1, ds2)

        xbis = p.x_te - bwt * dsmin * cbis
        ybis = p.y_te - bwt * dsmin * sbis

        streamfunction!(sol, 0, xbis, ybis, -sbis, cbis, true)

        @inbounds for j in 1:n
            aij[n, j] = dqdg[j]
        end

        @inbounds for j in 1:n
            bij[n, j] = -dqdm[j]
        end

        aij[n, n + 1] = zero(T)

        # XFOIL quirk: omits QINF factor here (matches when QINF == 1)
        gamu[n, 1] = -cbis
        gamu[n, 2] = -sbis
    end

    # LU-factor coefficient matrix AIJ
    lu_factor!(aij, inv.pivot)
    sol.valid.aij = true

    # Solve for the two unit vorticity distributions
    lu_solve!(aij, inv.pivot, view(gamu, :, 1))
    lu_solve!(aij, inv.pivot, view(gamu, :, 2))

    # Set inviscid alpha = 0, 90 surface speeds
    @inbounds for i in 1:n
        q_unit[i, 1] = gamu[i, 1]
        q_unit[i, 2] = gamu[i, 2]
    end

    sol.valid.gamma_unit = true
    return sol
end

"""
    wake_unit_velocity!(sol)

Compute inviscid tangential velocity `q_unit` along the wake nodes for alpha = 0
and 90 degrees due to freestream and airfoil vorticity.
Fortran: `QWCALC` (xpanel.f)
"""
function wake_unit_velocity!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    nw = p.nw
    x = p.x
    y = p.y
    nx = p.nx
    ny = p.ny
    q_unit = inv.q_unit

    # First wake point matches TE
    q_unit[n + 1, 1] = q_unit[n, 1]
    q_unit[n + 1, 2] = q_unit[n, 2]

    # Rest of wake
    for i in (n + 2):(n + nw)
        streamfunction!(sol, i, x[i], y[i], nx[i], ny[i], false)
        q_unit[i, 1] = inv.qtan1
        q_unit[i, 2] = inv.qtan2
    end

    return sol
end

"""
    source_influence!(sol)

Compute the source-to-velocity influence coefficient matrix `dij` (dQtan/dSig)
for the current airfoil and wake geometry.
Fortran: `QDCALC` (xpanel.f)
"""
function source_influence!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    nw = p.nw
    x = p.x
    y = p.y
    nx = p.nx
    ny = p.ny

    aij = inv.aij
    pivot = inv.pivot
    bij = inv.bij
    cij = inv.cij
    dij = inv.dij
    dzdm = inv.dzdm
    dqdg = inv.dqdg
    dqdm = inv.dqdm

    if !sol.valid.dij_airfoil
        # Source influence matrix for airfoil surface
        for j in 1:n
            lu_solve!(aij, pivot, view(bij, :, j))
            @inbounds for i in 1:n
                dij[i, j] = bij[i, j]
            end
        end
        sol.valid.dij_airfoil = true
    end

    # dPsi/dm on airfoil surface from wake sources
    for i in 1:n
        wake_streamfunction!(sol, i, x[i], y[i], nx[i], ny[i])
        @inbounds for j in (n + 1):(n + nw)
            bij[i, j] = -dzdm[j]
        end
    end

    # Kutta condition has no direct wake source influence
    @inbounds for j in (n + 1):(n + nw)
        bij[n + 1, j] = zero(T)
    end

    # XFOIL quirk: zeroes sharp-TE row N for wake sources (ignores wake influence on bisector point)
    if p.sharp
        @inbounds for j in (n + 1):(n + nw)
            bij[n, j] = zero(T)
        end
    end

    # Multiply by inverse of factored dPsi/dGam matrix
    for j in (n + 1):(n + nw)
        lu_solve!(aij, pivot, view(bij, :, j))
    end

    # Airfoil velocity sensitivities to wake sources
    @inbounds for i in 1:n
        for j in (n + 1):(n + nw)
            dij[i, j] = bij[i, j]
        end
    end

    # Direct dQtan/dGam and dQtan/dSig at wake points
    for i in (n + 1):(n + nw)
        iw = i - n

        streamfunction!(sol, i, x[i], y[i], nx[i], ny[i], true)

        @inbounds for j in 1:n
            cij[iw, j] = dqdg[j]
        end

        @inbounds for j in 1:n
            dij[i, j] = dqdm[j]
        end

        wake_streamfunction!(sol, i, x[i], y[i], nx[i], ny[i])

        @inbounds for j in (n + 1):(n + nw)
            dij[i, j] = dqdm[j]
        end
    end

    # Indirect effect of sources on wake velocity via airfoil vorticity
    @inbounds for i in (n + 1):(n + nw)
        iw = i - n

        for j in 1:n
            s_acc = zero(T)
            for k in 1:n
                s_acc = s_acc + cij[iw, k] * dij[k, j]
            end
            dij[i, j] = dij[i, j] + s_acc
        end

        for j in (n + 1):(n + nw)
            s_acc = zero(T)
            for k in 1:n
                s_acc = s_acc + cij[iw, k] * bij[k, j]
            end
            dij[i, j] = dij[i, j] + s_acc
        end
    end

    # Match first wake point velocity sensitivity to trailing edge
    @inbounds for j in 1:(n + nw)
        dij[n + 1, j] = dij[n, j]
    end

    sol.valid.dij_wake = true
    return sol
end

"""
    trace_wake!(sol)

Trace the inviscid wake streamline behind the trailing edge, filling wake node
coordinates, arc lengths, normals, and panel angles in `sol.panels`.
Fortran: `XYWAKE` (xpanel.f)
"""
function trace_wake!(sol::Solver{T}) where {T}
    p = sol.panels
    n = p.n
    nw = p.nw
    x = p.x
    y = p.y
    s = p.s
    xs = p.xs
    ys = p.ys
    nx = p.nx
    ny = p.ny
    apanel = p.angle

    ds1 = T(0.5) * (s[2] - s[1] + s[n] - s[n - 1])
    snew = Vector{T}(undef, nw)
    expanding_spacing!(snew, ds1, sol.settings.wake_length * p.chord)

    p.x_te = T(0.5) * (x[1] + x[n])
    p.y_te = T(0.5) * (y[1] + y[n])

    # Place first wake point a tiny distance behind the TE
    i = n + 1
    sx = T(0.5) * (ys[n] - ys[1])
    sy = T(0.5) * (xs[1] - xs[n])
    smod = sqrt(sx^2 + sy^2)
    nx[i] = sx / smod
    ny[i] = sy / smod
    x[i] = p.x_te - T(0.0001) * ny[i]
    y[i] = p.y_te + T(0.0001) * nx[i]
    s[i] = s[n]

    # Streamfunction gradient at first wake point
    _, psi_x = streamfunction!(sol, i, x[i], y[i], one(T), zero(T), false)
    _, psi_y = streamfunction!(sol, i, x[i], y[i], zero(T), one(T), false)

    nx[i + 1] = -psi_x / sqrt(psi_x^2 + psi_y^2)
    ny[i + 1] = -psi_y / sqrt(psi_x^2 + psi_y^2)
    apanel[i] = atan(psi_y, psi_x)

    # March remaining wake points downstream along local streamline
    for i in (n + 2):(n + nw)
        ds = snew[i - n] - snew[i - n - 1]

        x[i] = x[i - 1] - ds * ny[i]
        y[i] = y[i - 1] + ds * nx[i]
        s[i] = s[i - 1] + ds

        if i == n + nw
            continue
        end

        _, psi_x = streamfunction!(sol, i, x[i], y[i], one(T), zero(T), false)
        _, psi_y = streamfunction!(sol, i, x[i], y[i], zero(T), one(T), false)

        nx[i + 1] = -psi_x / sqrt(psi_x^2 + psi_y^2)
        ny[i + 1] = -psi_y / sqrt(psi_x^2 + psi_y^2)
        apanel[i] = atan(psi_y, psi_x)
    end

    sol.valid.wake = true
    sol.op.alpha_wake = sol.op.alpha
    sol.valid.dij_wake = false
    return sol
end

"""
    find_stagnation!(sol)

Locate the stagnation point panel index `i_stag`, arc length `s_stag`, and its
sensitivities `s_stag_go`, `s_stag_gp` from the surface vorticity distribution `gamma`.
Fortran: `STFIND` (xpanel.f)
"""
function find_stagnation!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    n = p.n
    s = p.s
    gam = inv.gamma

    ist = 0
    for i in 1:(n - 1)
        if gam[i] >= zero(T) && gam[i + 1] < zero(T)
            ist = i
            break
        end
    end

    if ist == 0
        @debug "find_stagnation!: stagnation point not found, continuing with n ÷ 2"
        ist = n ÷ 2
    end

    inv.i_stag = ist
    dgam = gam[ist + 1] - gam[ist]
    ds = s[ist + 1] - s[ist]

    # Evaluate to minimize roundoff when gam[ist] or gam[ist+1] is tiny
    if gam[ist] < -gam[ist + 1]
        sst = s[ist] - ds * (gam[ist] / dgam)
    else
        sst = s[ist + 1] - ds * (gam[ist + 1] / dgam)
    end

    # Nudge stagnation point slightly off a node if needed
    if sst <= s[ist]
        sst = s[ist] + T(1e-7)
    end
    if sst >= s[ist + 1]
        sst = s[ist + 1] - T(1e-7)
    end

    inv.s_stag = sst
    inv.s_stag_go = (sst - s[ist + 1]) / dgam
    inv.s_stag_gp = (s[ist] - sst) / dgam
    return sol
end

"""
    map_stations!(sol)

Build the boundary-layer station to panel node map (`ipan`, `vti`, `ite`, `nbl`)
for top surface, bottom surface, and wake.
Fortran: `IBLPAN` (xpanel.f)
"""
function map_stations!(sol::Solver{T}) where {T}
    p = sol.panels
    bl = sol.bl
    n = p.n
    nw = p.nw
    ist = sol.inviscid.i_stag

    ipan = bl.ipan
    vti = bl.vti
    ite = bl.ite
    nbl = bl.nbl

    # Top surface
    is = 1
    ibl = 1
    for i in ist:-1:1
        ibl = ibl + 1
        ipan[ibl, is] = i
        vti[ibl, is] = one(T)
    end
    ite[is] = ibl
    nbl[is] = ibl

    # Bottom surface
    is = 2
    ibl = 1
    for i in (ist + 1):n
        ibl = ibl + 1
        ipan[ibl, is] = i
        vti[ibl, is] = -one(T)
    end
    ite[is] = ibl

    # Wake
    for iw in 1:nw
        i = n + iw
        ibl = ite[is] + iw
        ipan[ibl, is] = i
        vti[ibl, is] = -one(T)
    end
    nbl[is] = ite[is] + nw

    # Upper wake pointers (used for plotting / arc-length mirroring)
    for iw in 1:nw
        ipan[ite[1] + iw, 1] = ipan[ite[2] + iw, 2]
        vti[ite[1] + iw, 1] = one(T)
    end

    iblmax = max(ite[1], ite[2]) + nw
    if iblmax > size(ipan, 1)
        error("BL array overflow: need at least $iblmax stations")
    end

    sol.valid.ipan = true
    return sol
end

"""
    station_arc_lengths!(sol)

Compute boundary-layer arc-length coordinates `xi` along both airfoil sides and
the wake, and fill the trailing-edge dead-air thickness `wake_gap`.
Fortran: `XICALC` (xpanel.f)
"""
function station_arc_lengths!(sol::Solver{T}) where {T}
    p = sol.panels
    bl = sol.bl
    n = p.n
    nw = p.nw
    x = p.x
    y = p.y
    s = p.s
    xs = p.xs
    ys = p.ys
    wgap = p.wake_gap

    sst = sol.inviscid.s_stag
    xi = bl.xi
    ipan = bl.ipan
    ite = bl.ite
    nbl = bl.nbl

    xfeps = T(1e-7)
    xeps = xfeps * (s[n] - s[1])

    # Top surface
    is = 1
    xi[1, is] = zero(T)
    for ibl in 2:ite[is]
        i = ipan[ibl, is]
        xi[ibl, is] = max(sst - s[i], xeps)
    end

    # Bottom surface
    is = 2
    xi[1, is] = zero(T)
    for ibl in 2:ite[is]
        i = ipan[ibl, is]
        xi[ibl, is] = max(s[i] - sst, xeps)
    end

    # Wake arc lengths
    is1 = 1
    is2 = 2

    ibl1 = ite[is1] + 1
    xi[ibl1, is1] = xi[ibl1 - 1, is1]

    ibl2 = ite[is2] + 1
    xi[ibl2, is2] = xi[ibl2 - 1, is2]

    for ibl in (ite[is] + 2):nbl[is]
        i = ipan[ibl, is]
        dxssi = sqrt((x[i] - x[i - 1])^2 + (y[i] - y[i - 1])^2)

        ibl1 = ite[is1] + ibl - ite[is]
        ibl2 = ite[is2] + ibl - ite[is]
        xi[ibl1, is1] = xi[ibl1 - 1, is1] + dxssi
        xi[ibl2, is2] = xi[ibl2 - 1, is2] + dxssi
    end

    # Trailing-edge dead-air flap cubic parameters
    telrat = T(2.5)

    crosp = (xs[1] * ys[n] - ys[1] * xs[n]) /
            sqrt((xs[1]^2 + ys[1]^2) * (xs[n]^2 + ys[n]^2))
    dwdxte = crosp / sqrt(one(T) - crosp^2)

    dwdxte = max(dwdxte, -T(3) / telrat)
    dwdxte = min(dwdxte, T(3) / telrat)

    aa = T(3) + telrat * dwdxte
    bb = -T(2) - telrat * dwdxte

    if p.sharp
        for iw in 1:nw
            wgap[iw] = zero(T)
        end
    else
        is = 2
        ante = p.te_normal
        for iw in 1:nw
            ibl = ite[is] + iw
            zn = one(T) - (xi[ibl, is] - xi[ite[is], is]) / (telrat * ante)
            wgap[iw] = zero(T)
            if zn >= zero(T)
                wgap[iw] = ante * (aa + bb * zn) * zn^2
            end
        end
    end

    return sol
end

"""
    inviscid_edge_velocity!(sol)

Map inviscid panel tangential velocities `q` and `q_alpha` to boundary-layer
edge velocities `ue_inv` and `ue_inv_alpha`.
Fortran: `UICALC` (xpanel.f)
"""
function inviscid_edge_velocity!(sol::Solver{T}) where {T}
    inv = sol.inviscid
    bl = sol.bl
    q = inv.q
    q_alpha = inv.q_alpha
    ue_inv = bl.ue_inv
    ue_inv_alpha = bl.ue_inv_alpha
    vti = bl.vti
    ipan = bl.ipan
    nbl = bl.nbl

    for is in 1:2
        ue_inv[1, is] = zero(T)
        ue_inv_alpha[1, is] = zero(T)
        @inbounds for ibl in 2:nbl[is]
            i = ipan[ibl, is]
            ue_inv[ibl, is] = vti[ibl, is] * q[i]
            ue_inv_alpha[ibl, is] = vti[ibl, is] * q_alpha[i]
        end
    end

    return sol
end

"""
    panel_velocity!(sol)

Map boundary-layer viscous edge velocity `ue` back to panel tangential velocity `q_visc`.
Fortran: `QVFUE` (xpanel.f)
"""
function panel_velocity!(sol::Solver{T}) where {T}
    bl = sol.bl
    q_visc = sol.inviscid.q_visc
    ue = bl.ue
    vti = bl.vti
    ipan = bl.ipan
    nbl = bl.nbl

    for is in 1:2
        @inbounds for ibl in 2:nbl[is]
            i = ipan[ibl, is]
            q_visc[i] = vti[ibl, is] * ue[ibl, is]
        end
    end

    return sol
end

"""
    inviscid_velocity!(sol)

Superpose unit inviscid velocities `q_unit` for the current angle of attack `op.alpha`
to set `q` and `q_alpha` on airfoil and wake nodes.
Fortran: `QISET` (xpanel.f)
"""
function inviscid_velocity!(sol::Solver{T}) where {T}
    p = sol.panels
    inv = sol.inviscid
    q_unit = inv.q_unit
    q = inv.q
    q_alpha = inv.q_alpha

    cosa = cos(sol.op.alpha)
    sina = sin(sol.op.alpha)

    @inbounds for i in 1:(p.n + p.nw)
        q[i] = cosa * q_unit[i, 1] + sina * q_unit[i, 2]
        q_alpha[i] = -sina * q_unit[i, 1] + cosa * q_unit[i, 2]
    end

    return sol
end

"""
    gamma_from_velocity!(sol)

Copy viscous tangential velocity `q_visc` to `gamma` and `q_alpha` to `gamma_alpha`
on airfoil nodes.
Fortran: `GAMQV` (xpanel.f)
"""
function gamma_from_velocity!(sol::Solver{T}) where {T}
    inv = sol.inviscid
    gam = inv.gamma
    gam_a = inv.gamma_alpha
    q_visc = inv.q_visc
    q_alpha = inv.q_alpha

    @inbounds for i in 1:sol.panels.n
        gam[i] = q_visc[i]
        gam_a[i] = q_alpha[i]
    end

    return sol
end

"""
    move_stagnation!(sol)

Re-locate the stagnation point from `gamma` and, if it shifted to a different panel,
re-map boundary-layer stations, shift BL variables in place, and update `mass`.
Fortran: `STMOVE` (xpanel.f)
"""
function move_stagnation!(sol::Solver{T}) where {T}
    inv = sol.inviscid
    bl = sol.bl
    n = sol.panels.n

    istold = inv.i_stag
    find_stagnation!(sol)
    ist = inv.i_stag

    ctau = bl.ctau
    thet = bl.theta
    dstr = bl.dstar
    uedg = bl.ue
    mass = bl.mass
    xi = bl.xi
    vti = bl.vti
    ipan = bl.ipan
    nbl = bl.nbl
    itran = bl.itran
    q_visc = inv.q_visc
    gam = inv.gamma

    if istold == ist
        station_arc_lengths!(sol)
    else
        map_stations!(sol)
        inviscid_edge_velocity!(sol)
        station_arc_lengths!(sol)
        number_equations!(sol)

        if ist > istold
            # Top side (side 1) gained stations
            idif = ist - istold

            itran[1] = itran[1] + idif
            itran[2] = itran[2] - idif

            # Move top side BL variables downstream
            for ibl in nbl[1]:-1:(idif + 2)
                ctau[ibl, 1] = ctau[ibl - idif, 1]
                thet[ibl, 1] = thet[ibl - idif, 1]
                dstr[ibl, 1] = dstr[ibl - idif, 1]
                uedg[ibl, 1] = uedg[ibl - idif, 1]
            end

            # Fill BL variables between old and new stagnation points
            dudx = uedg[idif + 2, 1] / xi[idif + 2, 1]
            for ibl in (idif + 1):-1:2
                ctau[ibl, 1] = ctau[idif + 2, 1]
                thet[ibl, 1] = thet[idif + 2, 1]
                dstr[ibl, 1] = dstr[idif + 2, 1]
                uedg[ibl, 1] = dudx * xi[ibl, 1]
            end

            # Move bottom side BL variables upstream
            for ibl in 2:nbl[2]
                ctau[ibl, 2] = ctau[ibl + idif, 2]
                thet[ibl, 2] = thet[ibl + idif, 2]
                dstr[ibl, 2] = dstr[ibl + idif, 2]
                uedg[ibl, 2] = uedg[ibl + idif, 2]
            end
        else
            # Bottom side (side 2) gained stations
            idif = istold - ist

            itran[1] = itran[1] - idif
            itran[2] = itran[2] + idif

            # Move bottom side BL variables downstream
            for ibl in nbl[2]:-1:(idif + 2)
                ctau[ibl, 2] = ctau[ibl - idif, 2]
                thet[ibl, 2] = thet[ibl - idif, 2]
                dstr[ibl, 2] = dstr[ibl - idif, 2]
                uedg[ibl, 2] = uedg[ibl - idif, 2]
            end

            # Fill BL variables between old and new stagnation points
            dudx = uedg[idif + 2, 2] / xi[idif + 2, 2]
            for ibl in (idif + 1):-1:2
                ctau[ibl, 2] = ctau[idif + 2, 2]
                thet[ibl, 2] = thet[idif + 2, 2]
                dstr[ibl, 2] = dstr[idif + 2, 2]
                uedg[ibl, 2] = dudx * xi[ibl, 2]
            end

            # Move top side BL variables upstream
            for ibl in 2:nbl[1]
                ctau[ibl, 1] = ctau[ibl + idif, 1]
                thet[ibl, 1] = thet[ibl + idif, 1]
                dstr[ibl, 1] = dstr[ibl + idif, 1]
                uedg[ibl, 1] = uedg[ibl + idif, 1]
            end
        end

        # Keep Ue nonzero if stagnation point lands on a node
        ueps = T(1e-7)
        for is in 1:2
            for ibl in 2:nbl[is]
                i = ipan[ibl, is]
                if uedg[ibl, is] <= ueps
                    uedg[ibl, is] = ueps
                    q_visc[i] = vti[ibl, is] * ueps
                    # XFOIL quirk: Fortran writes GAM(I) even for wake nodes (I > N)
                    if i <= n
                        gam[i] = vti[ibl, is] * ueps
                    end
                end
            end
        end
    end

    # Recompute mass defect array after any Ue adjustment
    for is in 1:2
        @inbounds for ibl in 2:nbl[is]
            mass[ibl, is] = dstr[ibl, is] * uedg[ibl, is]
        end
    end

    return sol
end

"""
    edge_velocity_from_mass!(sol)

Compute viscous edge velocity `ue` from inviscid edge velocity `ue_inv` plus the
mass-defect source influence `dij * mass`.
Fortran: `UESET` (xpanel.f)
"""
function edge_velocity_from_mass!(sol::Solver{T}) where {T}
    bl = sol.bl
    dij = sol.inviscid.dij
    ue = bl.ue
    ue_inv = bl.ue_inv
    mass = bl.mass
    vti = bl.vti
    ipan = bl.ipan
    nbl = bl.nbl

    for is in 1:2
        @inbounds for ibl in 2:nbl[is]
            i = ipan[ibl, is]

            dui = zero(T)
            for js in 1:2
                for jbl in 2:nbl[js]
                    j = ipan[jbl, js]
                    ue_m = -vti[ibl, is] * vti[jbl, js] * dij[i, j]
                    dui = dui + ue_m * mass[jbl, js]
                end
            end

            ue[ibl, is] = ue_inv[ibl, is] + dui
        end
    end

    return sol
end
