# SPDX-License-Identifier: GPL-2.0-or-later

"""
    set_primary!(iv, xsi, ami, cti, thi, dsi, dswaki, uei)

Set the primary station-2 boundary layer variables from the given arc length,
amplification factor, shear stress coefficient, thicknesses, and incompressible
edge velocity. Fortran: `BLPRV` (xblsys.f)
"""
function set_primary!(iv::Interval{T}, xsi::Real, ami::Real, cti::Real, thi::Real,
                      dsi::Real, dswaki::Real, uei::Real) where {T}
    st2 = iv.s2
    tkbl = iv.tkbl
    tkbl_ms = iv.tkbl_ms
    qinfbl = iv.qinfbl
    ue = T(uei)

    st2.x = T(xsi)
    st2.ampl = T(ami)
    st2.s = T(cti)
    st2.t = T(thi)
    st2.d = T(dsi) - T(dswaki)
    st2.dw = T(dswaki)

    # Karman-Tsien compressible edge velocity and its sensitivities
    u2 = ue * (one(T) - tkbl) / (one(T) - tkbl * (ue / qinfbl)^2)
    u2_uei = (one(T) + tkbl * (2 * u2 * ue / qinfbl^2 - one(T))) /
             (one(T) - tkbl * (ue / qinfbl)^2)
    u2_ms = (u2 * (ue / qinfbl)^2 - ue) * tkbl_ms /
            (one(T) - tkbl * (ue / qinfbl)^2)

    st2.u = u2
    st2.u_uei = u2_uei
    st2.u_ms = u2_ms
    return nothing
end

"""
    kinematics!(iv)

Compute turbulence-independent secondary variables (edge Mach number, density,
shape parameters, viscosity, and momentum-thickness Reynolds number) and their
sensitivities at station 2. Fortran: `BLKIN` (xblsys.f)
"""
function kinematics!(iv::Interval{T}) where {T}
    st2 = iv.s2
    u2 = st2.u
    t2 = st2.t
    d2 = st2.d

    hstinv = iv.hstinv
    hstinv_ms = iv.hstinv_ms
    gm1bl = iv.gm1bl
    rstbl = iv.rstbl
    rstbl_ms = iv.rstbl_ms
    hvrat = iv.hvrat
    reybl = iv.reybl
    reybl_ms = iv.reybl_ms
    reybl_re = iv.reybl_re

    # Edge Mach number squared
    m2 = u2 * u2 * hstinv / (gm1bl * (one(T) - T(0.5) * u2 * u2 * hstinv))
    tr2 = one(T) + T(0.5) * gm1bl * m2
    m2_u2 = 2 * m2 * tr2 / u2
    m2_ms = u2 * u2 * tr2 / (gm1bl * (one(T) - T(0.5) * u2 * u2 * hstinv)) * hstinv_ms

    # Edge static density (isentropic relation)
    r2 = rstbl * tr2^(-one(T) / gm1bl)
    r2_u2 = -r2 / tr2 * T(0.5) * m2_u2
    r2_ms = -r2 / tr2 * T(0.5) * m2_ms +
            rstbl_ms * tr2^(-one(T) / gm1bl)

    # Shape parameter H = dstar / theta
    h2 = d2 / t2
    h2_d2 = one(T) / t2
    h2_t2 = -h2 / t2

    # Edge static-to-stagnation enthalpy ratio
    herat = one(T) - T(0.5) * u2 * u2 * hstinv
    he_u2 = -u2 * hstinv
    he_ms = -T(0.5) * u2 * u2 * hstinv_ms

    # Molecular viscosity (Sutherland's law)
    v2 = sqrt(herat^3) * (one(T) + hvrat) / (herat + hvrat) / reybl
    v2_he = v2 * (T(1.5) / herat - one(T) / (herat + hvrat))

    v2_u2 = v2_he * he_u2
    v2_ms = -v2 / reybl * reybl_ms + v2_he * he_ms
    v2_re = -v2 / reybl * reybl_re

    # Kinematic shape parameter
    hk2, hk2_h2, hk2_m2 = kinematic_shape(h2, m2)

    hk2_u2 = hk2_m2 * m2_u2
    hk2_t2 = hk2_h2 * h2_t2
    hk2_d2 = hk2_h2 * h2_d2
    hk2_ms = hk2_m2 * m2_ms

    # Momentum thickness Reynolds number
    rt2 = r2 * u2 * t2 / v2
    rt2_u2 = rt2 * (one(T) / u2 + r2_u2 / r2 - v2_u2 / v2)
    rt2_t2 = rt2 / t2
    rt2_ms = rt2 * (r2_ms / r2 - v2_ms / v2)
    rt2_re = rt2 * (-v2_re / v2)

    st2.m = m2
    st2.m_u = m2_u2
    st2.m_ms = m2_ms

    st2.r = r2
    st2.r_u = r2_u2
    st2.r_ms = r2_ms

    st2.h = h2
    st2.h_t = h2_t2
    st2.h_d = h2_d2

    st2.v = v2
    st2.v_u = v2_u2
    st2.v_ms = v2_ms
    st2.v_re = v2_re

    st2.hk = hk2
    st2.hk_u = hk2_u2
    st2.hk_t = hk2_t2
    st2.hk_d = hk2_d2
    st2.hk_ms = hk2_ms

    st2.rt = rt2
    st2.rt_u = rt2_u2
    st2.rt_t = rt2_t2
    st2.rt_ms = rt2_ms
    st2.rt_re = rt2_re
    return nothing
end

"""
    secondary_variables!(iv, ityp)

Compute closure-dependent secondary variables (energy and density shape
parameters, slip velocity, equilibrium shear coefficient, skin friction,
dissipation, and boundary layer thickness) and their sensitivities at station 2
for `ityp = 1` (laminar), `2` (turbulent), or `3` (wake). Fortran: `BLVAR` (xblsys.f)
"""
function secondary_variables!(iv::Interval{T}, ityp::Integer) where {T}
    st2 = iv.s2
    con = iv.con
    gbcon = con.gbcon
    gccon = con.gccon
    ctcon = con.ctcon
    cffac = con.cffac

    t2 = st2.t
    d2 = st2.d
    s2 = st2.s
    h2 = st2.h
    h2_t2 = st2.h_t
    h2_d2 = st2.h_d
    m2 = st2.m
    m2_u2 = st2.m_u
    m2_ms = st2.m_ms
    hk2 = st2.hk
    hk2_u2 = st2.hk_u
    hk2_t2 = st2.hk_t
    hk2_d2 = st2.hk_d
    hk2_ms = st2.hk_ms
    rt2 = st2.rt
    rt2_u2 = st2.rt_u
    rt2_t2 = st2.rt_t
    rt2_ms = st2.rt_ms
    rt2_re = st2.rt_re

    # XFOIL quirk: HK2 is clamped here without zeroing its derivatives HK2_*
    if ityp == 3
        hk2 = max(hk2, T(1.00005))
    end
    if ityp != 3
        hk2 = max(hk2, T(1.05000))
    end

    # Density thickness shape parameter (H**)
    hc2, hc2_hk2, hc2_m2 = density_shape(hk2, m2)
    hc2_u2 = hc2_hk2 * hk2_u2 + hc2_m2 * m2_u2
    hc2_t2 = hc2_hk2 * hk2_t2
    hc2_d2 = hc2_hk2 * hk2_d2
    hc2_ms = hc2_hk2 * hk2_ms + hc2_m2 * m2_ms

    # Kinetic energy thickness shape parameter (H*)
    if ityp == 1
        hs2, hs2_hk2, hs2_rt2, hs2_m2 = laminar_energy_shape(hk2, rt2, m2)
    else
        hs2, hs2_hk2, hs2_rt2, hs2_m2 = turbulent_energy_shape(hk2, rt2, m2)
    end

    hs2_u2 = hs2_hk2 * hk2_u2 + hs2_rt2 * rt2_u2 + hs2_m2 * m2_u2
    hs2_t2 = hs2_hk2 * hk2_t2 + hs2_rt2 * rt2_t2
    hs2_d2 = hs2_hk2 * hk2_d2
    hs2_ms = hs2_hk2 * hk2_ms + hs2_rt2 * rt2_ms + hs2_m2 * m2_ms
    hs2_re = hs2_rt2 * rt2_re

    # Normalized slip velocity Us
    us2 = T(0.5) * hs2 * (one(T) - (hk2 - one(T)) / (gbcon * h2))
    us2_hs2 = T(0.5) * (one(T) - (hk2 - one(T)) / (gbcon * h2))
    us2_hk2 = T(0.5) * hs2 * (-one(T) / (gbcon * h2))
    us2_h2 = T(0.5) * hs2 * (hk2 - one(T)) / (gbcon * h2^2)

    us2_u2 = us2_hs2 * hs2_u2 + us2_hk2 * hk2_u2
    us2_t2 = us2_hs2 * hs2_t2 + us2_hk2 * hk2_t2 + us2_h2 * h2_t2
    us2_d2 = us2_hs2 * hs2_d2 + us2_hk2 * hk2_d2 + us2_h2 * h2_d2
    us2_ms = us2_hs2 * hs2_ms + us2_hk2 * hk2_ms
    us2_re = us2_hs2 * hs2_re

    # XFOIL quirk: threshold is 0.95 while clamped value is 0.98
    if ityp <= 2 && us2 > T(0.95)
        us2 = T(0.98)
        us2_u2 = zero(T)
        us2_t2 = zero(T)
        us2_d2 = zero(T)
        us2_ms = zero(T)
        us2_re = zero(T)
    end

    if ityp == 3 && us2 > T(0.99995)
        us2 = T(0.99995)
        us2_u2 = zero(T)
        us2_t2 = zero(T)
        us2_d2 = zero(T)
        us2_ms = zero(T)
        us2_re = zero(T)
    end

    # Equilibrium wake layer shear coefficient sqrt(Ctau_eq)
    gcc = zero(T)
    hkc = hk2 - one(T)
    hkc_hk2 = one(T)
    hkc_rt2 = zero(T)
    if ityp == 2
        gcc = gccon
        hkc = hk2 - one(T) - gcc / rt2
        hkc_hk2 = one(T)
        hkc_rt2 = gcc / rt2^2
        if hkc < T(0.01)
            hkc = T(0.01)
            hkc_hk2 = zero(T)
            hkc_rt2 = zero(T)
        end
    end

    hkb = hk2 - one(T)
    usb = one(T) - us2
    cq2 = sqrt(ctcon * hs2 * hkb * hkc^2 / (usb * h2 * hk2^2))
    cq2_hs2 = ctcon * hkb * hkc^2 / (usb * h2 * hk2^2) * T(0.5) / cq2
    cq2_us2 = ctcon * hs2 * hkb * hkc^2 / (usb * h2 * hk2^2) / usb * T(0.5) / cq2
    cq2_hk2 = ctcon * hs2 * hkc^2 / (usb * h2 * hk2^2) * T(0.5) / cq2 -
              ctcon * hs2 * hkb * hkc^2 / (usb * h2 * hk2^3) * 2 * T(0.5) / cq2 +
              ctcon * hs2 * hkb * hkc / (usb * h2 * hk2^2) * 2 * T(0.5) / cq2 * hkc_hk2
    cq2_rt2 = ctcon * hs2 * hkb * hkc / (usb * h2 * hk2^2) * 2 * T(0.5) / cq2 * hkc_rt2
    cq2_h2 = -ctcon * hs2 * hkb * hkc^2 / (usb * h2 * hk2^2) / h2 * T(0.5) / cq2

    cq2_u2 = cq2_hs2 * hs2_u2 + cq2_us2 * us2_u2 + cq2_hk2 * hk2_u2
    cq2_t2 = cq2_hs2 * hs2_t2 + cq2_us2 * us2_t2 + cq2_hk2 * hk2_t2
    cq2_d2 = cq2_hs2 * hs2_d2 + cq2_us2 * us2_d2 + cq2_hk2 * hk2_d2
    cq2_ms = cq2_hs2 * hs2_ms + cq2_us2 * us2_ms + cq2_hk2 * hk2_ms
    cq2_re = cq2_hs2 * hs2_re + cq2_us2 * us2_re

    cq2_u2 = cq2_u2 + cq2_rt2 * rt2_u2
    cq2_t2 = cq2_t2 + cq2_h2 * h2_t2 + cq2_rt2 * rt2_t2
    cq2_d2 = cq2_d2 + cq2_h2 * h2_d2
    cq2_ms = cq2_ms + cq2_rt2 * rt2_ms
    cq2_re = cq2_re + cq2_rt2 * rt2_re

    # Skin friction coefficient Cf
    if ityp == 3
        cf2 = zero(T)
        cf2_hk2 = zero(T)
        cf2_rt2 = zero(T)
        cf2_m2 = zero(T)
    elseif ityp == 1
        cf2, cf2_hk2, cf2_rt2, cf2_m2 = laminar_friction(hk2, rt2, m2)
    else
        cf2, cf2_hk2, cf2_rt2, cf2_m2 = turbulent_friction(hk2, rt2, m2, cffac)
        cf2l, cf2l_hk2, cf2l_rt2, cf2l_m2 = laminar_friction(hk2, rt2, m2)
        if cf2l > cf2
            # Laminar Cf exceeds turbulent Cf (only at very small Rtheta)
            cf2 = cf2l
            cf2_hk2 = cf2l_hk2
            cf2_rt2 = cf2l_rt2
            cf2_m2 = cf2l_m2
        end
    end

    cf2_u2 = cf2_hk2 * hk2_u2 + cf2_rt2 * rt2_u2 + cf2_m2 * m2_u2
    cf2_t2 = cf2_hk2 * hk2_t2 + cf2_rt2 * rt2_t2
    cf2_d2 = cf2_hk2 * hk2_d2
    cf2_ms = cf2_hk2 * hk2_ms + cf2_rt2 * rt2_ms + cf2_m2 * m2_ms
    cf2_re = cf2_rt2 * rt2_re

    # Dissipation function 2 CD / H*
    if ityp == 1
        di2, di2_hk2, di2_rt2 = laminar_dissipation(hk2, rt2)

        di2_u2 = di2_hk2 * hk2_u2 + di2_rt2 * rt2_u2
        di2_t2 = di2_hk2 * hk2_t2 + di2_rt2 * rt2_t2
        di2_d2 = di2_hk2 * hk2_d2
        di2_s2 = zero(T)
        di2_ms = di2_hk2 * hk2_ms + di2_rt2 * rt2_ms
        di2_re = di2_rt2 * rt2_re
    elseif ityp == 2
        # Turbulent wall contribution
        cf2t, cf2t_hk2, cf2t_rt2, cf2t_m2 = turbulent_friction(hk2, rt2, m2, cffac)
        cf2t_u2 = cf2t_hk2 * hk2_u2 + cf2t_rt2 * rt2_u2 + cf2t_m2 * m2_u2
        cf2t_t2 = cf2t_hk2 * hk2_t2 + cf2t_rt2 * rt2_t2
        cf2t_d2 = cf2t_hk2 * hk2_d2
        cf2t_ms = cf2t_hk2 * hk2_ms + cf2t_rt2 * rt2_ms + cf2t_m2 * m2_ms
        cf2t_re = cf2t_rt2 * rt2_re

        di2 = (T(0.5) * cf2t * us2) * 2 / hs2
        di2_hs2 = -(T(0.5) * cf2t * us2) * 2 / hs2^2
        di2_us2 = (T(0.5) * cf2t) * 2 / hs2
        di2_cf2t = (T(0.5) * us2) * 2 / hs2

        di2_s2 = zero(T)
        di2_u2 = di2_hs2 * hs2_u2 + di2_us2 * us2_u2 + di2_cf2t * cf2t_u2
        di2_t2 = di2_hs2 * hs2_t2 + di2_us2 * us2_t2 + di2_cf2t * cf2t_t2
        di2_d2 = di2_hs2 * hs2_d2 + di2_us2 * us2_d2 + di2_cf2t * cf2t_d2
        di2_ms = di2_hs2 * hs2_ms + di2_us2 * us2_ms + di2_cf2t * cf2t_ms
        di2_re = di2_hs2 * hs2_re + di2_us2 * us2_re + di2_cf2t * cf2t_re

        # Minimum Hk for wake layer to still exist
        grt = log(rt2)
        hmin = one(T) + T(2.1) / grt
        hm_rt2 = -(T(2.1) / grt^2) / rt2

        # Factor DFAC correcting wall dissipation for very low Hk
        fl = (hk2 - one(T)) / (hmin - one(T))
        fl_hk2 = one(T) / (hmin - one(T))
        fl_rt2 = (-fl / (hmin - one(T))) * hm_rt2

        tfl = tanh(fl)
        dfac = T(0.5) + T(0.5) * tfl
        df_fl = T(0.5) * (one(T) - tfl^2)

        df_hk2 = df_fl * fl_hk2
        df_rt2 = df_fl * fl_rt2

        di2_s2 = di2_s2 * dfac
        di2_u2 = di2_u2 * dfac + di2 * (df_hk2 * hk2_u2 + df_rt2 * rt2_u2)
        di2_t2 = di2_t2 * dfac + di2 * (df_hk2 * hk2_t2 + df_rt2 * rt2_t2)
        di2_d2 = di2_d2 * dfac + di2 * (df_hk2 * hk2_d2)
        di2_ms = di2_ms * dfac + di2 * (df_hk2 * hk2_ms + df_rt2 * rt2_ms)
        di2_re = di2_re * dfac + di2 * (df_rt2 * rt2_re)
        di2 = di2 * dfac
    else
        # Zero wall contribution in wake
        di2 = zero(T)
        di2_s2 = zero(T)
        di2_u2 = zero(T)
        di2_t2 = zero(T)
        di2_d2 = zero(T)
        di2_ms = zero(T)
        di2_re = zero(T)
    end

    # Turbulent outer layer contribution
    if ityp != 1
        dd = s2^2 * (T(0.995) - us2) * 2 / hs2
        dd_hs2 = -s2^2 * (T(0.995) - us2) * 2 / hs2^2
        dd_us2 = -s2^2 * 2 / hs2
        dd_s2 = s2 * 2 * (T(0.995) - us2) * 2 / hs2

        di2 = di2 + dd
        di2_s2 = dd_s2
        di2_u2 = di2_u2 + dd_hs2 * hs2_u2 + dd_us2 * us2_u2
        di2_t2 = di2_t2 + dd_hs2 * hs2_t2 + dd_us2 * us2_t2
        di2_d2 = di2_d2 + dd_hs2 * hs2_d2 + dd_us2 * us2_d2
        di2_ms = di2_ms + dd_hs2 * hs2_ms + dd_us2 * us2_ms
        di2_re = di2_re + dd_hs2 * hs2_re + dd_us2 * us2_re

        # Laminar stress contribution to outer layer CD
        dd = T(0.15) * (T(0.995) - us2)^2 / rt2 * 2 / hs2
        dd_us2 = -T(0.15) * (T(0.995) - us2) * 2 / rt2 * 2 / hs2
        dd_hs2 = -dd / hs2
        dd_rt2 = -dd / rt2

        di2 = di2 + dd
        di2_u2 = di2_u2 + dd_hs2 * hs2_u2 + dd_us2 * us2_u2 + dd_rt2 * rt2_u2
        di2_t2 = di2_t2 + dd_hs2 * hs2_t2 + dd_us2 * us2_t2 + dd_rt2 * rt2_t2
        di2_d2 = di2_d2 + dd_hs2 * hs2_d2 + dd_us2 * us2_d2
        di2_ms = di2_ms + dd_hs2 * hs2_ms + dd_us2 * us2_ms + dd_rt2 * rt2_ms
        di2_re = di2_re + dd_hs2 * hs2_re + dd_us2 * us2_re + dd_rt2 * rt2_re
    end

    if ityp == 2
        di2l, di2l_hk2, di2l_rt2 = laminar_dissipation(hk2, rt2)
        if di2l > di2
            # Laminar CD exceeds turbulent CD (only at very small Rtheta)
            di2 = di2l
            di2_s2 = zero(T)
            di2_u2 = di2l_hk2 * hk2_u2 + di2l_rt2 * rt2_u2
            di2_t2 = di2l_hk2 * hk2_t2 + di2l_rt2 * rt2_t2
            di2_d2 = di2l_hk2 * hk2_d2
            di2_ms = di2l_hk2 * hk2_ms + di2l_rt2 * rt2_ms
            di2_re = di2l_rt2 * rt2_re
        end
    end

    if ityp == 3
        # Laminar wake CD
        di2l, di2l_hk2, di2l_rt2 = wake_laminar_dissipation(hk2, rt2, iv.fix_dilw)
        if di2l > di2
            di2 = di2l
            di2_s2 = zero(T)
            di2_u2 = di2l_hk2 * hk2_u2 + di2l_rt2 * rt2_u2
            di2_t2 = di2l_hk2 * hk2_t2 + di2l_rt2 * rt2_t2
            di2_d2 = di2l_hk2 * hk2_d2
            di2_ms = di2l_hk2 * hk2_ms + di2l_rt2 * rt2_ms
            di2_re = di2l_rt2 * rt2_re
        end
    end

    if ityp == 3
        # Double dissipation for the wake (two wake halves)
        di2 = di2 * 2
        di2_s2 = di2_s2 * 2
        di2_u2 = di2_u2 * 2
        di2_t2 = di2_t2 * 2
        di2_d2 = di2_d2 * 2
        di2_ms = di2_ms * 2
        di2_re = di2_re * 2
    end

    # Boundary layer thickness (Delta) from simplified Green's correlation
    de2 = (T(3.15) + T(1.72) / (hk2 - one(T))) * t2 + d2
    de2_hk2 = (-T(1.72) / (hk2 - one(T))^2) * t2

    de2_u2 = de2_hk2 * hk2_u2
    de2_t2 = de2_hk2 * hk2_t2 + (T(3.15) + T(1.72) / (hk2 - one(T)))
    de2_d2 = de2_hk2 * hk2_d2 + one(T)
    de2_ms = de2_hk2 * hk2_ms

    hdmax = T(12.0)
    if de2 > hdmax * t2
        de2 = hdmax * t2
        de2_u2 = zero(T)
        de2_t2 = hdmax
        de2_d2 = zero(T)
        de2_ms = zero(T)
    end

    st2.hk = hk2

    st2.hc = hc2
    st2.hc_u = hc2_u2
    st2.hc_t = hc2_t2
    st2.hc_d = hc2_d2
    st2.hc_ms = hc2_ms

    st2.hs = hs2
    st2.hs_u = hs2_u2
    st2.hs_t = hs2_t2
    st2.hs_d = hs2_d2
    st2.hs_ms = hs2_ms
    st2.hs_re = hs2_re

    st2.us = us2
    st2.us_u = us2_u2
    st2.us_t = us2_t2
    st2.us_d = us2_d2
    st2.us_ms = us2_ms
    st2.us_re = us2_re

    st2.cq = cq2
    st2.cq_u = cq2_u2
    st2.cq_t = cq2_t2
    st2.cq_d = cq2_d2
    st2.cq_ms = cq2_ms
    st2.cq_re = cq2_re

    st2.cf = cf2
    st2.cf_u = cf2_u2
    st2.cf_t = cf2_t2
    st2.cf_d = cf2_d2
    st2.cf_ms = cf2_ms
    st2.cf_re = cf2_re

    st2.di = di2
    st2.di_u = di2_u2
    st2.di_t = di2_t2
    st2.di_d = di2_d2
    st2.di_s = di2_s2
    st2.di_ms = di2_ms
    st2.di_re = di2_re

    st2.de = de2
    st2.de_u = de2_u2
    st2.de_t = de2_t2
    st2.de_d = de2_d2
    st2.de_ms = de2_ms
    return nothing
end

"""
    midpoint_friction!(iv, ityp)

Compute the midpoint skin friction coefficient `cfm` and its sensitivities
between stations 1 and 2 for `ityp = 1` (laminar), `2` (turbulent), or
`3` (wake). Fortran: `BLMID` (xblsys.f)
"""
function midpoint_friction!(iv::Interval{T}, ityp::Integer) where {T}
    st1 = iv.s1
    st2 = iv.s2
    cffac = iv.con.cffac

    hk2 = st2.hk
    hk2_t2 = st2.hk_t
    hk2_d2 = st2.hk_d
    hk2_u2 = st2.hk_u
    hk2_ms = st2.hk_ms
    rt2 = st2.rt
    rt2_t2 = st2.rt_t
    rt2_u2 = st2.rt_u
    rt2_ms = st2.rt_ms
    rt2_re = st2.rt_re
    m2 = st2.m
    m2_u2 = st2.m_u
    m2_ms = st2.m_ms

    # Set similarity variables if not yet defined
    if iv.simi
        hk1 = hk2
        hk1_t1 = hk2_t2
        hk1_d1 = hk2_d2
        hk1_u1 = hk2_u2
        hk1_ms = hk2_ms
        rt1 = rt2
        rt1_t1 = rt2_t2
        rt1_u1 = rt2_u2
        rt1_ms = rt2_ms
        rt1_re = rt2_re
        m1 = m2
        m1_u1 = m2_u2
        m1_ms = m2_ms

        st1.hk = hk1
        st1.hk_t = hk1_t1
        st1.hk_d = hk1_d1
        st1.hk_u = hk1_u1
        st1.hk_ms = hk1_ms
        st1.rt = rt1
        st1.rt_t = rt1_t1
        st1.rt_u = rt1_u1
        st1.rt_ms = rt1_ms
        st1.rt_re = rt1_re
        st1.m = m1
        st1.m_u = m1_u1
        st1.m_ms = m1_ms
    else
        hk1 = st1.hk
        hk1_t1 = st1.hk_t
        hk1_d1 = st1.hk_d
        hk1_u1 = st1.hk_u
        hk1_ms = st1.hk_ms
        rt1 = st1.rt
        rt1_t1 = st1.rt_t
        rt1_u1 = st1.rt_u
        rt1_ms = st1.rt_ms
        rt1_re = st1.rt_re
        m1 = st1.m
        m1_u1 = st1.m_u
        m1_ms = st1.m_ms
    end

    # Midpoint quantities
    hka = T(0.5) * (hk1 + hk2)
    rta = T(0.5) * (rt1 + rt2)
    ma = T(0.5) * (m1 + m2)

    # Midpoint skin friction coefficient (zero in wake)
    if ityp == 3
        cfm = zero(T)
        cfm_hka = zero(T)
        cfm_rta = zero(T)
        cfm_ma = zero(T)
    elseif ityp == 1
        cfm, cfm_hka, cfm_rta, cfm_ma = laminar_friction(hka, rta, ma)
    else
        cfm, cfm_hka, cfm_rta, cfm_ma = turbulent_friction(hka, rta, ma, cffac)
        cfml, cfml_hka, cfml_rta, cfml_ma = laminar_friction(hka, rta, ma)
        if cfml > cfm
            cfm = cfml
            cfm_hka = cfml_hka
            cfm_rta = cfml_rta
            cfm_ma = cfml_ma
        end
    end

    iv.cfm = cfm
    iv.cfm_u1 = T(0.5) * (cfm_hka * hk1_u1 + cfm_ma * m1_u1 + cfm_rta * rt1_u1)
    iv.cfm_t1 = T(0.5) * (cfm_hka * hk1_t1 + cfm_rta * rt1_t1)
    iv.cfm_d1 = T(0.5) * (cfm_hka * hk1_d1)

    iv.cfm_u2 = T(0.5) * (cfm_hka * hk2_u2 + cfm_ma * m2_u2 + cfm_rta * rt2_u2)
    iv.cfm_t2 = T(0.5) * (cfm_hka * hk2_t2 + cfm_rta * rt2_t2)
    iv.cfm_d2 = T(0.5) * (cfm_hka * hk2_d2)

    iv.cfm_ms = T(0.5) * (cfm_hka * hk1_ms + cfm_ma * m1_ms + cfm_rta * rt1_ms +
                          cfm_hka * hk2_ms + cfm_ma * m2_ms + cfm_rta * rt2_ms)
    iv.cfm_re = T(0.5) * (cfm_rta * rt1_re + cfm_rta * rt2_re)
    return nothing
end

"""
    check_transition!(iv)

Check whether free or forced transition occurs in the interval `s1..s2`.
Solves the implicit second-order amplification equation for `s2.ampl` and, if
transition occurs, sets `iv.xt`, its sensitivities, and the transition flags.
Fortran: `TRCHEK`, `TRCHEK2` (xblsys.f)
"""
function check_transition!(iv::Interval{T}) where {T}
    daeps = T(5.0e-5)

    st1 = iv.s1
    st2 = iv.s2

    # Save station-2 variables and sensitivities for restoration
    copy_station!(iv.save2, st2)

    x1 = st1.x
    t1 = st1.t
    d1 = st1.d
    u1 = st1.u
    ampl1 = st1.ampl
    hk1 = st1.hk
    hk1_t1 = st1.hk_t
    hk1_d1 = st1.hk_d
    hk1_u1 = st1.hk_u
    hk1_ms = st1.hk_ms
    rt1 = st1.rt
    rt1_t1 = st1.rt_t
    rt1_u1 = st1.rt_u
    rt1_ms = st1.rt_ms
    rt1_re = st1.rt_re

    x2 = st2.x
    t2 = st2.t
    d2 = st2.d
    u2 = st2.u
    ampl2 = st2.ampl
    hk2 = st2.hk
    rt2 = st2.rt

    amcrit = iv.amcrit
    xiforc = iv.xiforc
    idampv = iv.idampv

    # Initial average amplification rate AX over X1..X2
    ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hk2, ax_t2, ax_rt2, ax_a2 =
        average_amplification(hk1, t1, rt1, ampl1,
                              hk2, t2, rt2, ampl2, amcrit, idampv)

    # Initial guess for iterate N2 (AMPL2) at X2
    ampl2 = ampl1 + ax * (x2 - x1)

    # Variables carried out of the Newton loop for sensitivity calculation
    z = zero(T)
    amplt = z
    amplt_a2 = z
    wf1 = z; wf1_a1 = z; wf1_a2 = z; wf1_x1 = z; wf1_x2 = z; wf1_xf = z
    wf2 = z; wf2_a1 = z; wf2_a2 = z; wf2_x1 = z; wf2_x2 = z; wf2_xf = z
    xt = z
    xt_a2 = z; tt_a2 = z; dt_a2 = z; ut_a2 = z
    hkt_tt = z; hkt_dt = z; hkt_ut = z; hkt_ms = z
    rtt_tt = z; rtt_ut = z; rtt_ms = z; rtt_re = z
    ax_hkt = z; ax_tt = z; ax_rtt = z; ax_at = z
    da2 = z
    converged = false

    # Solve implicit system for amplification AMPL2
    for _ in 1:30
        # Weighting factors WF1, WF2 for defining "T" quantities from 1, 2
        if ampl2 <= amcrit
            # No transition yet: "T" is the same as "2"
            amplt = ampl2
            amplt_a2 = one(T)
            sfa = one(T)
            sfa_a1 = zero(T)
            sfa_a2 = zero(T)
        else
            # Transition in X1..X2: "T" is set from N1, N2
            amplt = amcrit
            amplt_a2 = zero(T)
            sfa = (amplt - ampl1) / (ampl2 - ampl1)
            sfa_a1 = (sfa - one(T)) / (ampl2 - ampl1)
            sfa_a2 = (-sfa) / (ampl2 - ampl1)
        end

        if xiforc < x2
            sfx = (xiforc - x1) / (x2 - x1)
            sfx_x1 = (sfx - one(T)) / (x2 - x1)
            sfx_x2 = (-sfx) / (x2 - x1)
            sfx_xf = one(T) / (x2 - x1)
        else
            sfx = one(T)
            sfx_x1 = zero(T)
            sfx_x2 = zero(T)
            sfx_xf = zero(T)
        end

        # Weighting factor from free or forced transition
        if sfa < sfx
            wf2 = sfa
            wf2_a1 = sfa_a1
            wf2_a2 = sfa_a2
            wf2_x1 = zero(T)
            wf2_x2 = zero(T)
            wf2_xf = zero(T)
        else
            wf2 = sfx
            wf2_a1 = zero(T)
            wf2_a2 = zero(T)
            wf2_x1 = sfx_x1
            wf2_x2 = sfx_x2
            wf2_xf = sfx_xf
        end

        wf1 = one(T) - wf2
        wf1_a1 = -wf2_a1
        wf1_a2 = -wf2_a2
        wf1_x1 = -wf2_x1
        wf1_x2 = -wf2_x2
        wf1_xf = -wf2_xf

        # Interpolate BL variables to XT
        xt = x1 * wf1 + x2 * wf2
        tt = t1 * wf1 + t2 * wf2
        dt = d1 * wf1 + d2 * wf2
        ut = u1 * wf1 + u2 * wf2

        xt_a2 = x1 * wf1_a2 + x2 * wf2_a2
        tt_a2 = t1 * wf1_a2 + t2 * wf2_a2
        dt_a2 = d1 * wf1_a2 + d2 * wf2_a2
        ut_a2 = u1 * wf1_a2 + u2 * wf2_a2

        # Temporarily overwrite station-2 primary variables with "T" for kinematics!
        st2.x = xt
        st2.t = tt
        st2.d = dt
        st2.u = ut

        kinematics!(iv)

        hkt = st2.hk
        hkt_tt = st2.hk_t
        hkt_dt = st2.hk_d
        hkt_ut = st2.hk_u
        hkt_ms = st2.hk_ms

        rtt = st2.rt
        rtt_tt = st2.rt_t
        rtt_ut = st2.rt_u
        rtt_ms = st2.rt_ms
        rtt_re = st2.rt_re

        # Restore clobbered station-2 variables, keeping current AMPL2
        copy_station!(st2, iv.save2)
        st2.ampl = ampl2

        # Average amplification rate AX over X1..XT
        ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hkt, ax_tt, ax_rtt, ax_at =
            average_amplification(hk1, t1, rt1, ampl1,
                                  hkt, tt, rtt, amplt, amcrit, idampv)

        # Exit early if there is no amplification here
        if ax <= zero(T)
            converged = true
            break
        end

        # Sensitivity of AX wrt AMPL2
        ax_a2 = (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_a2 +
                (ax_hkt * hkt_dt) * dt_a2 +
                (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_a2 +
                ax_at * amplt_a2

        # Residual for implicit AMPL2 equation
        res = ampl2 - ampl1 - ax * (x2 - x1)
        res_a2 = one(T) - ax_a2 * (x2 - x1)

        da2 = -res / res_a2

        rlx = one(T)
        dxt = xt_a2 * da2

        if rlx * abs(dxt / (x2 - x1)) > T(0.05)
            rlx = T(0.05) * abs((x2 - x1) / dxt)
        end
        if rlx * abs(da2) > one(T)
            rlx = one(T) * abs(one(T) / da2)
        end

        if abs(da2) < daeps
            converged = true
            break
        end

        if (ampl2 > amcrit && ampl2 + rlx * da2 < amcrit) ||
           (ampl2 < amcrit && ampl2 + rlx * da2 > amcrit)
            # Limit step so AMPL2 does not step across AMCRIT
            ampl2 = amcrit
        else
            ampl2 = ampl2 + rlx * da2
        end
    end

    if !converged
        @debug "TRCHEK2: N2 convergence failed" x1 xt x2 ampl1 amplt ampl2 ax da2
    end

    st2.ampl = ampl2
    iv.xt = xt

    # Test for free or forced transition
    trfree = ampl2 >= amcrit
    trforc = xiforc > x1 && xiforc <= x2
    tran = trforc || trfree

    iv.trfree = trfree
    iv.trforc = trforc
    iv.tran = tran

    if !tran
        return nothing
    end

    # Resolve if both forced and free transition occur in this interval
    if trfree && trforc
        trforc = xiforc < xt
        trfree = xiforc >= xt
        iv.trforc = trforc
        iv.trfree = trfree
    end

    if trforc
        # Forced transition: XT is prescribed
        iv.xt = xiforc
        iv.xt_a1 = zero(T)
        iv.xt_x1 = zero(T)
        iv.xt_t1 = zero(T)
        iv.xt_d1 = zero(T)
        iv.xt_u1 = zero(T)
        iv.xt_x2 = zero(T)
        iv.xt_t2 = zero(T)
        iv.xt_d2 = zero(T)
        iv.xt_u2 = zero(T)
        iv.xt_ms = zero(T)
        iv.xt_re = zero(T)
        iv.xt_xf = one(T)
        return nothing
    end

    # Free transition: sensitivities of XT
    xt_x1 = wf1
    tt_t1 = wf1
    dt_d1 = wf1
    ut_u1 = wf1

    xt_x2 = wf2
    tt_t2 = wf2
    dt_d2 = wf2
    ut_u2 = wf2

    xt_a1 = x1 * wf1_a1 + x2 * wf2_a1
    tt_a1 = t1 * wf1_a1 + t2 * wf2_a1
    dt_a1 = d1 * wf1_a1 + d2 * wf2_a1
    ut_a1 = u1 * wf1_a1 + u2 * wf2_a1

    xt_x1 = x1 * wf1_x1 + x2 * wf2_x1 + xt_x1
    tt_x1 = t1 * wf1_x1 + t2 * wf2_x1
    dt_x1 = d1 * wf1_x1 + d2 * wf2_x1
    ut_x1 = u1 * wf1_x1 + u2 * wf2_x1

    xt_x2 = x1 * wf1_x2 + x2 * wf2_x2 + xt_x2
    tt_x2 = t1 * wf1_x2 + t2 * wf2_x2
    dt_x2 = d1 * wf1_x2 + d2 * wf2_x2
    ut_x2 = u1 * wf1_x2 + u2 * wf2_x2

    xt_xf = x1 * wf1_xf + x2 * wf2_xf
    tt_xf = t1 * wf1_xf + t2 * wf2_xf
    dt_xf = d1 * wf1_xf + d2 * wf2_xf
    ut_xf = u1 * wf1_xf + u2 * wf2_xf

    # Sensitivities of AX(T1, D1, U1, A1, T2, D2, U2, A2, MS, RE)
    ax_t1 = ax_hk1 * hk1_t1 + ax_t1 + ax_rt1 * rt1_t1 +
            (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_t1
    ax_d1 = ax_hk1 * hk1_d1 +
            (ax_hkt * hkt_dt) * dt_d1
    ax_u1 = ax_hk1 * hk1_u1 + ax_rt1 * rt1_u1 +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_u1
    ax_a1 = ax_a1 +
            (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_a1 +
            (ax_hkt * hkt_dt) * dt_a1 +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_a1
    ax_x1 = (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_x1 +
            (ax_hkt * hkt_dt) * dt_x1 +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_x1

    ax_t2 = (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_t2
    ax_d2 = (ax_hkt * hkt_dt) * dt_d2
    ax_u2 = (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_u2
    ax_a2 = ax_at * amplt_a2 +
            (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_a2 +
            (ax_hkt * hkt_dt) * dt_a2 +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_a2
    ax_x2 = (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_x2 +
            (ax_hkt * hkt_dt) * dt_x2 +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_x2

    ax_xf = (ax_hkt * hkt_tt + ax_tt + ax_rtt * rtt_tt) * tt_xf +
            (ax_hkt * hkt_dt) * dt_xf +
            (ax_hkt * hkt_ut + ax_rtt * rtt_ut) * ut_xf

    ax_ms = ax_hkt * hkt_ms + ax_rtt * rtt_ms +
            ax_hk1 * hk1_ms + ax_rt1 * rt1_ms
    ax_re = ax_rtt * rtt_re +
            ax_rt1 * rt1_re

    # Sensitivities of residual RES = AMPL2 - AMPL1 - AX*(X2-X1)
    z_ax = -(x2 - x1)

    z_a1 = z_ax * ax_a1 - one(T)
    z_t1 = z_ax * ax_t1
    z_d1 = z_ax * ax_d1
    z_u1 = z_ax * ax_u1
    z_x1 = z_ax * ax_x1 + ax

    z_a2 = z_ax * ax_a2 + one(T)
    z_t2 = z_ax * ax_t2
    z_d2 = z_ax * ax_d2
    z_u2 = z_ax * ax_u2
    z_x2 = z_ax * ax_x2 - ax

    z_xf = z_ax * ax_xf
    z_ms = z_ax * ax_ms
    z_re = z_ax * ax_re

    # Sensitivities of XT with RES stationary for A2 constraint
    iv.xt_a1 = xt_a1 - (xt_a2 / z_a2) * z_a1
    iv.xt_t1 = -(xt_a2 / z_a2) * z_t1
    iv.xt_d1 = -(xt_a2 / z_a2) * z_d1
    iv.xt_u1 = -(xt_a2 / z_a2) * z_u1
    iv.xt_x1 = xt_x1 - (xt_a2 / z_a2) * z_x1
    iv.xt_t2 = -(xt_a2 / z_a2) * z_t2
    iv.xt_d2 = -(xt_a2 / z_a2) * z_d2
    iv.xt_u2 = -(xt_a2 / z_a2) * z_u2
    iv.xt_x2 = xt_x2 - (xt_a2 / z_a2) * z_x2
    iv.xt_ms = -(xt_a2 / z_a2) * z_ms
    iv.xt_re = -(xt_a2 / z_a2) * z_re
    iv.xt_xf = zero(T)
    return nothing
end

"""
    transition_equations!(iv)

Assemble the linearized Newton equations for a transition interval by splitting
`s1..s2` at `iv.xt` into a laminar sub-interval (`s1..xt`) and a turbulent
sub-interval (`xt..s2`) and summing their contributions. Fortran: `TRDIF` (xblsys.f)
"""
function transition_equations!(iv::Interval{T}) where {T}
    st1 = iv.s1
    st2 = iv.s2
    vs1 = iv.vs1
    vs2 = iv.vs2
    vsrez = iv.vsrez
    vsm = iv.vsm
    vsr = iv.vsr
    vsx = iv.vsx

    bl1 = iv.work1
    bl2 = iv.work2
    bt1 = iv.work3
    bt2 = iv.work4
    wv = iv.workv

    # Save station-1 and station-2 variables for restoration
    copy_station!(iv.save1, st1)
    copy_station!(iv.save2, st2)

    x1 = st1.x
    t1 = st1.t
    d1 = st1.d
    u1 = st1.u

    x2 = st2.x
    t2 = st2.t
    d2 = st2.d
    u2 = st2.u

    xt = iv.xt
    xt_a1 = iv.xt_a1
    xt_x1 = iv.xt_x1
    xt_x2 = iv.xt_x2
    xt_t1 = iv.xt_t1
    xt_t2 = iv.xt_t2
    xt_d1 = iv.xt_d1
    xt_d2 = iv.xt_d2
    xt_u1 = iv.xt_u1
    xt_u2 = iv.xt_u2
    xt_ms = iv.xt_ms
    xt_re = iv.xt_re
    xt_xf = iv.xt_xf

    # Weighting factors for linear interpolation to the transition point
    wf2 = (xt - x1) / (x2 - x1)
    wf2_xt = one(T) / (x2 - x1)

    wf2_a1 = wf2_xt * xt_a1
    wf2_x1 = wf2_xt * xt_x1 + (wf2 - one(T)) / (x2 - x1)
    wf2_x2 = wf2_xt * xt_x2 - wf2 / (x2 - x1)
    wf2_t1 = wf2_xt * xt_t1
    wf2_t2 = wf2_xt * xt_t2
    wf2_d1 = wf2_xt * xt_d1
    wf2_d2 = wf2_xt * xt_d2
    wf2_u1 = wf2_xt * xt_u1
    wf2_u2 = wf2_xt * xt_u2
    wf2_ms = wf2_xt * xt_ms
    wf2_re = wf2_xt * xt_re
    wf2_xf = wf2_xt * xt_xf

    wf1 = one(T) - wf2
    wf1_a1 = -wf2_a1
    wf1_x1 = -wf2_x1
    wf1_x2 = -wf2_x2
    wf1_t1 = -wf2_t1
    wf1_t2 = -wf2_t2
    wf1_d1 = -wf2_d1
    wf1_d2 = -wf2_d2
    wf1_u1 = -wf2_u1
    wf1_u2 = -wf2_u2
    wf1_ms = -wf2_ms
    wf1_re = -wf2_re
    wf1_xf = -wf2_xf

    # Part 1: laminar sub-interval X1..XT
    tt = t1 * wf1 + t2 * wf2
    tt_a1 = t1 * wf1_a1 + t2 * wf2_a1
    tt_x1 = t1 * wf1_x1 + t2 * wf2_x1
    tt_x2 = t1 * wf1_x2 + t2 * wf2_x2
    tt_t1 = t1 * wf1_t1 + t2 * wf2_t1 + wf1
    tt_t2 = t1 * wf1_t2 + t2 * wf2_t2 + wf2
    tt_d1 = t1 * wf1_d1 + t2 * wf2_d1
    tt_d2 = t1 * wf1_d2 + t2 * wf2_d2
    tt_u1 = t1 * wf1_u1 + t2 * wf2_u1
    tt_u2 = t1 * wf1_u2 + t2 * wf2_u2
    tt_ms = t1 * wf1_ms + t2 * wf2_ms
    tt_re = t1 * wf1_re + t2 * wf2_re
    tt_xf = t1 * wf1_xf + t2 * wf2_xf

    dt = d1 * wf1 + d2 * wf2
    dt_a1 = d1 * wf1_a1 + d2 * wf2_a1
    dt_x1 = d1 * wf1_x1 + d2 * wf2_x1
    dt_x2 = d1 * wf1_x2 + d2 * wf2_x2
    dt_t1 = d1 * wf1_t1 + d2 * wf2_t1
    dt_t2 = d1 * wf1_t2 + d2 * wf2_t2
    dt_d1 = d1 * wf1_d1 + d2 * wf2_d1 + wf1
    dt_d2 = d1 * wf1_d2 + d2 * wf2_d2 + wf2
    dt_u1 = d1 * wf1_u1 + d2 * wf2_u1
    dt_u2 = d1 * wf1_u2 + d2 * wf2_u2
    dt_ms = d1 * wf1_ms + d2 * wf2_ms
    dt_re = d1 * wf1_re + d2 * wf2_re
    dt_xf = d1 * wf1_xf + d2 * wf2_xf

    ut = u1 * wf1 + u2 * wf2
    ut_a1 = u1 * wf1_a1 + u2 * wf2_a1
    ut_x1 = u1 * wf1_x1 + u2 * wf2_x1
    ut_x2 = u1 * wf1_x2 + u2 * wf2_x2
    ut_t1 = u1 * wf1_t1 + u2 * wf2_t1
    ut_t2 = u1 * wf1_t2 + u2 * wf2_t2
    ut_d1 = u1 * wf1_d1 + u2 * wf2_d1
    ut_d2 = u1 * wf1_d2 + u2 * wf2_d2
    ut_u1 = u1 * wf1_u1 + u2 * wf2_u1 + wf1
    ut_u2 = u1 * wf1_u2 + u2 * wf2_u2 + wf2
    ut_ms = u1 * wf1_ms + u2 * wf2_ms
    ut_re = u1 * wf1_re + u2 * wf2_re
    ut_xf = u1 * wf1_xf + u2 * wf2_xf

    # Place primary "T" variables into station 2
    st2.x = xt
    st2.t = tt
    st2.d = dt
    st2.u = ut
    st2.ampl = iv.amcrit
    st2.s = zero(T)

    # Laminar secondary "T" variables, midpoint Cf, and finite-difference equations
    kinematics!(iv)
    secondary_variables!(iv, 1)
    midpoint_friction!(iv, 1)
    interval_equations!(iv, 1)

    # Convert laminar sensitivities wrt "T" variables into sensitivities wrt "1" and "2"
    @inbounds for k in 2:3
        wv[k, 1] = vsrez[k]
        wv[k, 2] = vsm[k] +
                   vs2[k, 2] * tt_ms +
                   vs2[k, 3] * dt_ms +
                   vs2[k, 4] * ut_ms +
                   vs2[k, 5] * xt_ms
        wv[k, 3] = vsr[k] +
                   vs2[k, 2] * tt_re +
                   vs2[k, 3] * dt_re +
                   vs2[k, 4] * ut_re +
                   vs2[k, 5] * xt_re
        wv[k, 4] = vsx[k] +
                   vs2[k, 2] * tt_xf +
                   vs2[k, 3] * dt_xf +
                   vs2[k, 4] * ut_xf +
                   vs2[k, 5] * xt_xf

        bl1[k, 1] = vs1[k, 1] +
                    vs2[k, 2] * tt_a1 +
                    vs2[k, 3] * dt_a1 +
                    vs2[k, 4] * ut_a1 +
                    vs2[k, 5] * xt_a1
        bl1[k, 2] = vs1[k, 2] +
                    vs2[k, 2] * tt_t1 +
                    vs2[k, 3] * dt_t1 +
                    vs2[k, 4] * ut_t1 +
                    vs2[k, 5] * xt_t1
        bl1[k, 3] = vs1[k, 3] +
                    vs2[k, 2] * tt_d1 +
                    vs2[k, 3] * dt_d1 +
                    vs2[k, 4] * ut_d1 +
                    vs2[k, 5] * xt_d1
        bl1[k, 4] = vs1[k, 4] +
                    vs2[k, 2] * tt_u1 +
                    vs2[k, 3] * dt_u1 +
                    vs2[k, 4] * ut_u1 +
                    vs2[k, 5] * xt_u1
        bl1[k, 5] = vs1[k, 5] +
                    vs2[k, 2] * tt_x1 +
                    vs2[k, 3] * dt_x1 +
                    vs2[k, 4] * ut_x1 +
                    vs2[k, 5] * xt_x1

        bl2[k, 1] = zero(T)
        bl2[k, 2] = vs2[k, 2] * tt_t2 +
                    vs2[k, 3] * dt_t2 +
                    vs2[k, 4] * ut_t2 +
                    vs2[k, 5] * xt_t2
        bl2[k, 3] = vs2[k, 2] * tt_d2 +
                    vs2[k, 3] * dt_d2 +
                    vs2[k, 4] * ut_d2 +
                    vs2[k, 5] * xt_d2
        bl2[k, 4] = vs2[k, 2] * tt_u2 +
                    vs2[k, 3] * dt_u2 +
                    vs2[k, 4] * ut_u2 +
                    vs2[k, 5] * xt_u2
        bl2[k, 5] = vs2[k, 2] * tt_x2 +
                    vs2[k, 3] * dt_x2 +
                    vs2[k, 4] * ut_x2 +
                    vs2[k, 5] * xt_x2
    end

    # Part 2: turbulent sub-interval XT..X2
    # Equilibrium shear coefficient CQT at transition point
    secondary_variables!(iv, 2)

    hk2 = st2.hk
    hk2_t2 = st2.hk_t
    hk2_d2 = st2.hk_d
    hk2_u2 = st2.hk_u
    hk2_ms = st2.hk_ms
    cq2 = st2.cq
    cq2_t2 = st2.cq_t
    cq2_d2 = st2.cq_d
    cq2_u2 = st2.cq_u
    cq2_ms = st2.cq_ms
    cq2_re = st2.cq_re

    ctrcon = iv.con.ctrcon
    ctrcex = iv.con.ctrcex

    # Initial shear stress coefficient ST at transition point
    ctr = ctrcon * exp(-ctrcex / (hk2 - one(T)))
    ctr_hk2 = ctr * ctrcex / (hk2 - one(T))^2

    st = ctr * cq2
    st_tt = ctr * cq2_t2 + cq2 * ctr_hk2 * hk2_t2
    st_dt = ctr * cq2_d2 + cq2 * ctr_hk2 * hk2_d2
    st_ut = ctr * cq2_u2 + cq2 * ctr_hk2 * hk2_u2
    st_ms = ctr * cq2_ms + cq2 * ctr_hk2 * hk2_ms
    st_re = ctr * cq2_re

    # Sensitivities of ST wrt actual "1" and "2" variables
    st_a1 = st_tt * tt_a1 + st_dt * dt_a1 + st_ut * ut_a1
    st_x1 = st_tt * tt_x1 + st_dt * dt_x1 + st_ut * ut_x1
    st_x2 = st_tt * tt_x2 + st_dt * dt_x2 + st_ut * ut_x2
    st_t1 = st_tt * tt_t1 + st_dt * dt_t1 + st_ut * ut_t1
    st_t2 = st_tt * tt_t2 + st_dt * dt_t2 + st_ut * ut_t2
    st_d1 = st_tt * tt_d1 + st_dt * dt_d1 + st_ut * ut_d1
    st_d2 = st_tt * tt_d2 + st_dt * dt_d2 + st_ut * ut_d2
    st_u1 = st_tt * tt_u1 + st_dt * dt_u1 + st_ut * ut_u1
    st_u2 = st_tt * tt_u2 + st_dt * dt_u2 + st_ut * ut_u2
    st_ms = st_tt * tt_ms + st_dt * dt_ms + st_ut * ut_ms + st_ms
    st_re = st_tt * tt_re + st_dt * dt_re + st_ut * ut_re + st_re
    st_xf = st_tt * tt_xf + st_dt * dt_xf + st_ut * ut_xf

    st2.ampl = zero(T)
    st2.s = st

    # Recalculate turbulent secondary "T" variables using proper initial shear stress
    secondary_variables!(iv, 2)

    # Move "T" variables to station 1 and restore saved turbulent station-2 variables
    copy_station!(st1, st2)
    copy_station!(st2, iv.save2)

    midpoint_friction!(iv, 2)
    interval_equations!(iv, 2)

    # Convert turbulent sensitivities wrt "T" variables into sensitivities wrt "1" and "2"
    @inbounds for k in 1:3
        wv[k, 5] = vsrez[k]
        wv[k, 6] = vsm[k] +
                   vs1[k, 1] * st_ms +
                   vs1[k, 2] * tt_ms +
                   vs1[k, 3] * dt_ms +
                   vs1[k, 4] * ut_ms +
                   vs1[k, 5] * xt_ms
        wv[k, 7] = vsr[k] +
                   vs1[k, 1] * st_re +
                   vs1[k, 2] * tt_re +
                   vs1[k, 3] * dt_re +
                   vs1[k, 4] * ut_re +
                   vs1[k, 5] * xt_re
        wv[k, 8] = vsx[k] +
                   vs1[k, 1] * st_xf +
                   vs1[k, 2] * tt_xf +
                   vs1[k, 3] * dt_xf +
                   vs1[k, 4] * ut_xf +
                   vs1[k, 5] * xt_xf

        bt1[k, 1] = vs1[k, 1] * st_a1 +
                    vs1[k, 2] * tt_a1 +
                    vs1[k, 3] * dt_a1 +
                    vs1[k, 4] * ut_a1 +
                    vs1[k, 5] * xt_a1
        bt1[k, 2] = vs1[k, 1] * st_t1 +
                    vs1[k, 2] * tt_t1 +
                    vs1[k, 3] * dt_t1 +
                    vs1[k, 4] * ut_t1 +
                    vs1[k, 5] * xt_t1
        bt1[k, 3] = vs1[k, 1] * st_d1 +
                    vs1[k, 2] * tt_d1 +
                    vs1[k, 3] * dt_d1 +
                    vs1[k, 4] * ut_d1 +
                    vs1[k, 5] * xt_d1
        bt1[k, 4] = vs1[k, 1] * st_u1 +
                    vs1[k, 2] * tt_u1 +
                    vs1[k, 3] * dt_u1 +
                    vs1[k, 4] * ut_u1 +
                    vs1[k, 5] * xt_u1
        bt1[k, 5] = vs1[k, 1] * st_x1 +
                    vs1[k, 2] * tt_x1 +
                    vs1[k, 3] * dt_x1 +
                    vs1[k, 4] * ut_x1 +
                    vs1[k, 5] * xt_x1

        bt2[k, 1] = vs2[k, 1]
        bt2[k, 2] = vs2[k, 2] +
                    vs1[k, 1] * st_t2 +
                    vs1[k, 2] * tt_t2 +
                    vs1[k, 3] * dt_t2 +
                    vs1[k, 4] * ut_t2 +
                    vs1[k, 5] * xt_t2
        bt2[k, 3] = vs2[k, 3] +
                    vs1[k, 1] * st_d2 +
                    vs1[k, 2] * tt_d2 +
                    vs1[k, 3] * dt_d2 +
                    vs1[k, 4] * ut_d2 +
                    vs1[k, 5] * xt_d2
        bt2[k, 4] = vs2[k, 4] +
                    vs1[k, 1] * st_u2 +
                    vs1[k, 2] * tt_u2 +
                    vs1[k, 3] * dt_u2 +
                    vs1[k, 4] * ut_u2 +
                    vs1[k, 5] * xt_u2
        bt2[k, 5] = vs2[k, 5] +
                    vs1[k, 1] * st_x2 +
                    vs1[k, 2] * tt_x2 +
                    vs1[k, 3] * dt_x2 +
                    vs1[k, 4] * ut_x2 +
                    vs1[k, 5] * xt_x2
    end

    # Sum laminar and turbulent parts into final system
    @inbounds begin
        vsrez[1] = wv[1, 5]
        vsrez[2] = wv[2, 1] + wv[2, 5]
        vsrez[3] = wv[3, 1] + wv[3, 5]
        vsm[1] = wv[1, 6]
        vsm[2] = wv[2, 2] + wv[2, 6]
        vsm[3] = wv[3, 2] + wv[3, 6]
        vsr[1] = wv[1, 7]
        vsr[2] = wv[2, 3] + wv[2, 7]
        vsr[3] = wv[3, 3] + wv[3, 7]
        vsx[1] = wv[1, 8]
        vsx[2] = wv[2, 4] + wv[2, 8]
        vsx[3] = wv[3, 4] + wv[3, 8]
        for l in 1:5
            vs1[1, l] = bt1[1, l]
            vs2[1, l] = bt2[1, l]
            vs1[2, l] = bl1[2, l] + bt1[2, l]
            vs2[2, l] = bl2[2, l] + bt2[2, l]
            vs1[3, l] = bl1[3, l] + bt1[3, l]
            vs2[3, l] = bl2[3, l] + bt2[3, l]
        end
    end

    # Restore station-1 variables (station 2 was already restored above)
    copy_station!(st1, iv.save1)
    return nothing
end

"""
    interval_equations!(iv, ityp)

Set up the finite-difference Newton system coefficients and residuals for an
interval of type `ityp = 0` (similarity), `1` (laminar), `2` (turbulent), or
`3` (wake). Fortran: `BLDIF` (xblsys.f)
"""
function interval_equations!(iv::Interval{T}, ityp::Integer) where {T}
    st1 = iv.s1
    st2 = iv.s2
    con = iv.con
    vs1 = iv.vs1
    vs2 = iv.vs2
    vsrez = iv.vsrez
    vsm = iv.vsm
    vsr = iv.vsr
    vsx = iv.vsx

    x1 = st1.x; u1 = st1.u; t1 = st1.t; d1 = st1.d; s1 = st1.s; ampl1 = st1.ampl; dw1 = st1.dw
    h1 = st1.h; h1_t1 = st1.h_t; h1_d1 = st1.h_d
    m1 = st1.m; m1_u1 = st1.m_u; m1_ms = st1.m_ms
    hk1 = st1.hk; hk1_u1 = st1.hk_u; hk1_t1 = st1.hk_t; hk1_d1 = st1.hk_d; hk1_ms = st1.hk_ms
    hs1 = st1.hs; hs1_u1 = st1.hs_u; hs1_t1 = st1.hs_t; hs1_d1 = st1.hs_d; hs1_ms = st1.hs_ms; hs1_re = st1.hs_re
    hc1 = st1.hc; hc1_u1 = st1.hc_u; hc1_t1 = st1.hc_t; hc1_d1 = st1.hc_d; hc1_ms = st1.hc_ms
    rt1 = st1.rt; rt1_u1 = st1.rt_u; rt1_t1 = st1.rt_t; rt1_ms = st1.rt_ms; rt1_re = st1.rt_re
    cf1 = st1.cf; cf1_u1 = st1.cf_u; cf1_t1 = st1.cf_t; cf1_d1 = st1.cf_d; cf1_ms = st1.cf_ms; cf1_re = st1.cf_re
    di1 = st1.di; di1_u1 = st1.di_u; di1_t1 = st1.di_t; di1_d1 = st1.di_d; di1_s1 = st1.di_s; di1_ms = st1.di_ms; di1_re = st1.di_re
    us1 = st1.us; us1_u1 = st1.us_u; us1_t1 = st1.us_t; us1_d1 = st1.us_d; us1_ms = st1.us_ms
    cq1 = st1.cq; cq1_u1 = st1.cq_u; cq1_t1 = st1.cq_t; cq1_d1 = st1.cq_d; cq1_ms = st1.cq_ms; cq1_re = st1.cq_re
    de1 = st1.de; de1_u1 = st1.de_u; de1_t1 = st1.de_t; de1_d1 = st1.de_d; de1_ms = st1.de_ms

    x2 = st2.x; u2 = st2.u; t2 = st2.t; d2 = st2.d; s2 = st2.s; ampl2 = st2.ampl; dw2 = st2.dw
    h2 = st2.h; h2_t2 = st2.h_t; h2_d2 = st2.h_d
    m2 = st2.m; m2_u2 = st2.m_u; m2_ms = st2.m_ms
    hk2 = st2.hk; hk2_u2 = st2.hk_u; hk2_t2 = st2.hk_t; hk2_d2 = st2.hk_d; hk2_ms = st2.hk_ms
    hs2 = st2.hs; hs2_u2 = st2.hs_u; hs2_t2 = st2.hs_t; hs2_d2 = st2.hs_d; hs2_ms = st2.hs_ms; hs2_re = st2.hs_re
    hc2 = st2.hc; hc2_u2 = st2.hc_u; hc2_t2 = st2.hc_t; hc2_d2 = st2.hc_d; hc2_ms = st2.hc_ms
    rt2 = st2.rt; rt2_u2 = st2.rt_u; rt2_t2 = st2.rt_t; rt2_ms = st2.rt_ms; rt2_re = st2.rt_re
    cf2 = st2.cf; cf2_u2 = st2.cf_u; cf2_t2 = st2.cf_t; cf2_d2 = st2.cf_d; cf2_ms = st2.cf_ms; cf2_re = st2.cf_re
    di2 = st2.di; di2_u2 = st2.di_u; di2_t2 = st2.di_t; di2_d2 = st2.di_d; di2_s2 = st2.di_s; di2_ms = st2.di_ms; di2_re = st2.di_re
    us2 = st2.us; us2_u2 = st2.us_u; us2_t2 = st2.us_t; us2_d2 = st2.us_d; us2_ms = st2.us_ms
    cq2 = st2.cq; cq2_u2 = st2.cq_u; cq2_t2 = st2.cq_t; cq2_d2 = st2.cq_d; cq2_ms = st2.cq_ms; cq2_re = st2.cq_re
    de2 = st2.de; de2_u2 = st2.de_u; de2_t2 = st2.de_t; de2_d2 = st2.de_d; de2_ms = st2.de_ms

    cfm = iv.cfm
    cfm_u1 = iv.cfm_u1; cfm_t1 = iv.cfm_t1; cfm_d1 = iv.cfm_d1
    cfm_u2 = iv.cfm_u2; cfm_t2 = iv.cfm_t2; cfm_d2 = iv.cfm_d2
    cfm_ms = iv.cfm_ms; cfm_re = iv.cfm_re

    if ityp == 0
        # Similarity logarithmic differences (prescribed)
        xlog = one(T)
        ulog = iv.bule
        tlog = T(0.5) * (one(T) - iv.bule)
        hlog = zero(T)
        ddlog = zero(T)
    else
        xlog = log(x2 / x1)
        ulog = log(u2 / u1)
        tlog = log(t2 / t1)
        hlog = log(hs2 / hs1)
        ddlog = one(T)
    end

    @inbounds for k in 1:4
        vsrez[k] = zero(T)
        vsm[k] = zero(T)
        vsr[k] = zero(T)
        vsx[k] = zero(T)
        for l in 1:5
            vs1[k, l] = zero(T)
            vs2[k, l] = zero(T)
        end
    end

    # Triggering constant for local upwinding
    hupwt = one(T)
    hdcon = T(5.0) * hupwt / hk2^2
    hd_hk1 = zero(T)
    hd_hk2 = -hdcon * 2 / hk2

    # Use less upwinding in the wake
    if ityp == 3
        hdcon = hupwt / hk2^2
        hd_hk1 = zero(T)
        hd_hk2 = -hdcon * 2 / hk2
    end

    # Local upwinding based on change in log(Hk - 1)
    arg = abs((hk2 - one(T)) / (hk1 - one(T)))
    hl = log(arg)
    hl_hk1 = -one(T) / (hk1 - one(T))
    hl_hk2 = one(T) / (hk2 - one(T))

    # UPW = 0.5 (trapezoidal) to 1.0 (backward Euler)
    # XFOIL quirk: UPW_HL is not zeroed when HL^2 is clamped at 15.0
    hlsq = min(hl^2, T(15.0))
    ehh = exp(-hlsq * hdcon)
    upw = one(T) - T(0.5) * ehh
    upw_hl = ehh * hl * hdcon
    upw_hd = T(0.5) * ehh * hlsq

    upw_hk1 = upw_hl * hl_hk1 + upw_hd * hd_hk1
    upw_hk2 = upw_hl * hl_hk2 + upw_hd * hd_hk2

    upw_u1 = upw_hk1 * hk1_u1
    upw_t1 = upw_hk1 * hk1_t1
    upw_d1 = upw_hk1 * hk1_d1
    upw_u2 = upw_hk2 * hk2_u2
    upw_t2 = upw_hk2 * hk2_t2
    upw_d2 = upw_hk2 * hk2_d2
    upw_ms = upw_hk1 * hk1_ms +
             upw_hk2 * hk2_ms

    # Equation 1: amplification (laminar/similarity) or shear lag (turbulent/wake)
    if ityp == 0
        # Leading-edge similarity station: zero amplification factor
        @inbounds begin
            vs2[1, 1] = one(T)
            vsr[1] = zero(T)
            vsrez[1] = -ampl2
        end
    elseif ityp == 1
        # Laminar amplification equation
        ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hk2, ax_t2, ax_rt2, ax_a2 =
            average_amplification(hk1, t1, rt1, ampl1,
                                  hk2, t2, rt2, ampl2, iv.amcrit, iv.idampv)

        rezc = ampl2 - ampl1 - ax * (x2 - x1)
        z_ax = -(x2 - x1)

        @inbounds begin
            vs1[1, 1] = z_ax * ax_a1 - one(T)
            vs1[1, 2] = z_ax * (ax_hk1 * hk1_t1 + ax_t1 + ax_rt1 * rt1_t1)
            vs1[1, 3] = z_ax * (ax_hk1 * hk1_d1)
            vs1[1, 4] = z_ax * (ax_hk1 * hk1_u1 + ax_rt1 * rt1_u1)
            vs1[1, 5] = ax
            vs2[1, 1] = z_ax * ax_a2 + one(T)
            vs2[1, 2] = z_ax * (ax_hk2 * hk2_t2 + ax_t2 + ax_rt2 * rt2_t2)
            vs2[1, 3] = z_ax * (ax_hk2 * hk2_d2)
            vs2[1, 4] = z_ax * (ax_hk2 * hk2_u2 + ax_rt2 * rt2_u2)
            vs2[1, 5] = -ax
            vsm[1] = z_ax * (ax_hk1 * hk1_ms + ax_rt1 * rt1_ms +
                             ax_hk2 * hk2_ms + ax_rt2 * rt2_ms)
            vsr[1] = z_ax * (ax_rt1 * rt1_re +
                             ax_rt2 * rt2_re)
            vsx[1] = zero(T)
            vsrez[1] = -rezc
        end
    else
        # Turbulent / wake shear lag equation
        sa = (one(T) - upw) * s1 + upw * s2
        cqa = (one(T) - upw) * cq1 + upw * cq2
        cfa = (one(T) - upw) * cf1 + upw * cf2
        hka = (one(T) - upw) * hk1 + upw * hk2

        usa = T(0.5) * (us1 + us2)
        rta = T(0.5) * (rt1 + rt2)
        dea = T(0.5) * (de1 + de2)
        da = T(0.5) * (d1 + d2)

        if ityp == 3
            # Increased dissipation length in wake
            ald = con.dlcon
        else
            ald = one(T)
        end

        # Equilibrium (1/Ue) dUe/dx
        if ityp == 2
            gcc = con.gccon
            hkc = hka - one(T) - gcc / rta
            hkc_hka = one(T)
            if hkc < T(0.01)
                hkc = T(0.01)
                hkc_hka = zero(T)
            end
        else
            hkc = hka - one(T)
            hkc_hka = one(T)
        end

        gacon = con.gacon
        gbcon = con.gbcon
        sccon = con.sccon
        duxcon = con.duxcon

        hr = hkc / (gacon * ald * hka)
        hr_hka = hkc_hka / (gacon * ald * hka) - hr / hka

        uq = (T(0.5) * cfa - hr^2) / (gbcon * da)
        uq_hka = -2 * hr * hr_hka / (gbcon * da)
        uq_cfa = T(0.5) / (gbcon * da)
        uq_da = -uq / da

        # XFOIL quirk: UQ_RTA and UQ_T1..UQ_RE are computed in BLDIF but never
        # used in assembling VS1/VS2/VSM/VSR below (omitting dUQ/dRTA and dSCC/dRE)
        scc = sccon * T(1.333) / (one(T) + usa)
        scc_usa = -scc / (one(T) + usa)

        slog = log(s2 / s1)
        dxi = x2 - x1

        rezc = scc * (cqa - sa * ald) * dxi -
               dea * 2 * slog +
               dea * 2 * (uq * dxi - ulog) * duxcon

        z_cfa = dea * 2 * uq_cfa * dxi * duxcon
        z_hka = dea * 2 * uq_hka * dxi * duxcon
        z_da = dea * 2 * uq_da * dxi * duxcon
        z_sl = -dea * 2
        z_ul = -dea * 2 * duxcon
        z_dxi = scc * (cqa - sa * ald) + dea * 2 * uq * duxcon
        z_usa = scc_usa * (cqa - sa * ald) * dxi
        z_cqa = scc * dxi
        z_sa = -scc * dxi * ald
        z_dea = 2 * ((uq * dxi - ulog) * duxcon - slog)

        z_upw = z_cqa * (cq2 - cq1) + z_sa * (s2 - s1) +
                z_cfa * (cf2 - cf1) + z_hka * (hk2 - hk1)
        z_de1 = T(0.5) * z_dea
        z_de2 = T(0.5) * z_dea
        z_us1 = T(0.5) * z_usa
        z_us2 = T(0.5) * z_usa
        z_d1 = T(0.5) * z_da
        z_d2 = T(0.5) * z_da
        z_u1 = -z_ul / u1
        z_u2 = z_ul / u2
        z_x1 = -z_dxi
        z_x2 = z_dxi
        z_s1 = (one(T) - upw) * z_sa - z_sl / s1
        z_s2 = upw * z_sa + z_sl / s2
        z_cq1 = (one(T) - upw) * z_cqa
        z_cq2 = upw * z_cqa
        z_cf1 = (one(T) - upw) * z_cfa
        z_cf2 = upw * z_cfa
        z_hk1 = (one(T) - upw) * z_hka
        z_hk2 = upw * z_hka

        @inbounds begin
            vs1[1, 1] = z_s1
            vs1[1, 2] = z_upw * upw_t1 + z_de1 * de1_t1 + z_us1 * us1_t1
            vs1[1, 3] = z_d1 + z_upw * upw_d1 + z_de1 * de1_d1 + z_us1 * us1_d1
            vs1[1, 4] = z_u1 + z_upw * upw_u1 + z_de1 * de1_u1 + z_us1 * us1_u1
            vs1[1, 5] = z_x1
            vs2[1, 1] = z_s2
            vs2[1, 2] = z_upw * upw_t2 + z_de2 * de2_t2 + z_us2 * us2_t2
            vs2[1, 3] = z_d2 + z_upw * upw_d2 + z_de2 * de2_d2 + z_us2 * us2_d2
            vs2[1, 4] = z_u2 + z_upw * upw_u2 + z_de2 * de2_u2 + z_us2 * us2_u2
            vs2[1, 5] = z_x2
            vsm[1] = z_upw * upw_ms + z_de1 * de1_ms + z_us1 * us1_ms +
                     z_de2 * de2_ms + z_us2 * us2_ms

            vs1[1, 2] = vs1[1, 2] + z_cq1 * cq1_t1 + z_cf1 * cf1_t1 + z_hk1 * hk1_t1
            vs1[1, 3] = vs1[1, 3] + z_cq1 * cq1_d1 + z_cf1 * cf1_d1 + z_hk1 * hk1_d1
            vs1[1, 4] = vs1[1, 4] + z_cq1 * cq1_u1 + z_cf1 * cf1_u1 + z_hk1 * hk1_u1

            vs2[1, 2] = vs2[1, 2] + z_cq2 * cq2_t2 + z_cf2 * cf2_t2 + z_hk2 * hk2_t2
            vs2[1, 3] = vs2[1, 3] + z_cq2 * cq2_d2 + z_cf2 * cf2_d2 + z_hk2 * hk2_d2
            vs2[1, 4] = vs2[1, 4] + z_cq2 * cq2_u2 + z_cf2 * cf2_u2 + z_hk2 * hk2_u2

            vsm[1] = vsm[1] + z_cq1 * cq1_ms + z_cf1 * cf1_ms + z_hk1 * hk1_ms +
                     z_cq2 * cq2_ms + z_cf2 * cf2_ms + z_hk2 * hk2_ms
            vsr[1] = z_cq1 * cq1_re + z_cf1 * cf1_re +
                     z_cq2 * cq2_re + z_cf2 * cf2_re
            vsx[1] = zero(T)
            vsrez[1] = -rezc
        end
    end

    # Equation 2: momentum integral equation
    ha = T(0.5) * (h1 + h2)
    ma = T(0.5) * (m1 + m2)
    xa = T(0.5) * (x1 + x2)
    ta = T(0.5) * (t1 + t2)
    hwa = T(0.5) * (dw1 / t1 + dw2 / t2)

    # Skin friction term using midpoint CFM for drag accuracy
    cfx = T(0.50) * cfm * xa / ta + T(0.25) * (cf1 * x1 / t1 + cf2 * x2 / t2)
    cfx_xa = T(0.50) * cfm / ta
    cfx_ta = -T(0.50) * cfm * xa / ta^2

    cfx_x1 = T(0.25) * cf1 / t1 + cfx_xa * T(0.5)
    cfx_x2 = T(0.25) * cf2 / t2 + cfx_xa * T(0.5)
    cfx_t1 = -T(0.25) * cf1 * x1 / t1^2 + cfx_ta * T(0.5)
    cfx_t2 = -T(0.25) * cf2 * x2 / t2^2 + cfx_ta * T(0.5)
    cfx_cf1 = T(0.25) * x1 / t1
    cfx_cf2 = T(0.25) * x2 / t2
    cfx_cfm = T(0.50) * xa / ta

    btmp = ha + 2 - ma + hwa

    rezt = tlog + btmp * ulog - xlog * T(0.5) * cfx
    z_cfx = -xlog * T(0.5)
    z_ha = ulog
    z_hwa = ulog
    z_ma = -ulog
    z_xl = -ddlog * T(0.5) * cfx
    z_ul = ddlog * btmp
    z_tl = ddlog

    z_cfm = z_cfx * cfx_cfm
    z_cf1 = z_cfx * cfx_cf1
    z_cf2 = z_cfx * cfx_cf2

    z_t1 = -z_tl / t1 + z_cfx * cfx_t1 + z_hwa * T(0.5) * (-dw1 / t1^2)
    z_t2 = z_tl / t2 + z_cfx * cfx_t2 + z_hwa * T(0.5) * (-dw2 / t2^2)
    z_x1 = -z_xl / x1 + z_cfx * cfx_x1
    z_x2 = z_xl / x2 + z_cfx * cfx_x2
    z_u1 = -z_ul / u1
    z_u2 = z_ul / u2

    @inbounds begin
        vs1[2, 2] = T(0.5) * z_ha * h1_t1 + z_cfm * cfm_t1 + z_cf1 * cf1_t1 + z_t1
        vs1[2, 3] = T(0.5) * z_ha * h1_d1 + z_cfm * cfm_d1 + z_cf1 * cf1_d1
        vs1[2, 4] = T(0.5) * z_ma * m1_u1 + z_cfm * cfm_u1 + z_cf1 * cf1_u1 + z_u1
        vs1[2, 5] = z_x1
        vs2[2, 2] = T(0.5) * z_ha * h2_t2 + z_cfm * cfm_t2 + z_cf2 * cf2_t2 + z_t2
        vs2[2, 3] = T(0.5) * z_ha * h2_d2 + z_cfm * cfm_d2 + z_cf2 * cf2_d2
        vs2[2, 4] = T(0.5) * z_ma * m2_u2 + z_cfm * cfm_u2 + z_cf2 * cf2_u2 + z_u2
        vs2[2, 5] = z_x2

        vsm[2] = T(0.5) * z_ma * m1_ms + z_cfm * cfm_ms + z_cf1 * cf1_ms +
                 T(0.5) * z_ma * m2_ms + z_cf2 * cf2_ms
        vsr[2] = z_cfm * cfm_re + z_cf1 * cf1_re +
                 z_cf2 * cf2_re
        vsx[2] = zero(T)
        vsrez[2] = -rezt
    end

    # Equation 3: kinetic energy shape parameter equation
    xot1 = x1 / t1
    xot2 = x2 / t2

    ha = T(0.5) * (h1 + h2)
    hsa = T(0.5) * (hs1 + hs2)
    hca = T(0.5) * (hc1 + hc2)
    hwa = T(0.5) * (dw1 / t1 + dw2 / t2)

    dix = (one(T) - upw) * di1 * xot1 + upw * di2 * xot2
    cfx = (one(T) - upw) * cf1 * xot1 + upw * cf2 * xot2
    dix_upw = di2 * xot2 - di1 * xot1
    cfx_upw = cf2 * xot2 - cf1 * xot1

    btmp = 2 * hca / hsa + one(T) - ha - hwa

    rezh = hlog + btmp * ulog + xlog * (T(0.5) * cfx - dix)
    z_cfx = xlog * T(0.5)
    z_dix = -xlog
    z_hca = 2 * ulog / hsa
    z_ha = -ulog
    z_hwa = -ulog
    z_xl = ddlog * (T(0.5) * cfx - dix)
    z_ul = ddlog * btmp
    z_hl = ddlog

    z_upw = z_cfx * cfx_upw + z_dix * dix_upw

    z_hs1 = -hca * ulog / hsa^2 - z_hl / hs1
    z_hs2 = -hca * ulog / hsa^2 + z_hl / hs2

    z_cf1 = (one(T) - upw) * z_cfx * xot1
    z_cf2 = upw * z_cfx * xot2
    z_di1 = (one(T) - upw) * z_dix * xot1
    z_di2 = upw * z_dix * xot2

    z_t1 = (one(T) - upw) * (z_cfx * cf1 + z_dix * di1) * (-xot1 / t1)
    z_t2 = upw * (z_cfx * cf2 + z_dix * di2) * (-xot2 / t2)
    z_x1 = (one(T) - upw) * (z_cfx * cf1 + z_dix * di1) / t1 - z_xl / x1
    z_x2 = upw * (z_cfx * cf2 + z_dix * di2) / t2 + z_xl / x2
    z_u1 = -z_ul / u1
    z_u2 = z_ul / u2

    z_t1 = z_t1 + z_hwa * T(0.5) * (-dw1 / t1^2)
    z_t2 = z_t2 + z_hwa * T(0.5) * (-dw2 / t2^2)

    @inbounds begin
        vs1[3, 1] = z_di1 * di1_s1
        vs1[3, 2] = z_hs1 * hs1_t1 + z_cf1 * cf1_t1 + z_di1 * di1_t1 + z_t1
        vs1[3, 3] = z_hs1 * hs1_d1 + z_cf1 * cf1_d1 + z_di1 * di1_d1
        vs1[3, 4] = z_hs1 * hs1_u1 + z_cf1 * cf1_u1 + z_di1 * di1_u1 + z_u1
        vs1[3, 5] = z_x1
        vs2[3, 1] = z_di2 * di2_s2
        vs2[3, 2] = z_hs2 * hs2_t2 + z_cf2 * cf2_t2 + z_di2 * di2_t2 + z_t2
        vs2[3, 3] = z_hs2 * hs2_d2 + z_cf2 * cf2_d2 + z_di2 * di2_d2
        vs2[3, 4] = z_hs2 * hs2_u2 + z_cf2 * cf2_u2 + z_di2 * di2_u2 + z_u2
        vs2[3, 5] = z_x2
        vsm[3] = z_hs1 * hs1_ms + z_cf1 * cf1_ms + z_di1 * di1_ms +
                 z_hs2 * hs2_ms + z_cf2 * cf2_ms + z_di2 * di2_ms
        vsr[3] = z_hs1 * hs1_re + z_cf1 * cf1_re + z_di1 * di1_re +
                 z_hs2 * hs2_re + z_cf2 * cf2_re + z_di2 * di2_re

        vs1[3, 2] = vs1[3, 2] + T(0.5) * (z_hca * hc1_t1 + z_ha * h1_t1) + z_upw * upw_t1
        vs1[3, 3] = vs1[3, 3] + T(0.5) * (z_hca * hc1_d1 + z_ha * h1_d1) + z_upw * upw_d1
        vs1[3, 4] = vs1[3, 4] + T(0.5) * (z_hca * hc1_u1) + z_upw * upw_u1
        vs2[3, 2] = vs2[3, 2] + T(0.5) * (z_hca * hc2_t2 + z_ha * h2_t2) + z_upw * upw_t2
        vs2[3, 3] = vs2[3, 3] + T(0.5) * (z_hca * hc2_d2 + z_ha * h2_d2) + z_upw * upw_d2
        vs2[3, 4] = vs2[3, 4] + T(0.5) * (z_hca * hc2_u2) + z_upw * upw_u2

        vsm[3] = vsm[3] + T(0.5) * (z_hca * hc1_ms) + z_upw * upw_ms +
                 T(0.5) * (z_hca * hc2_ms)

        vsx[3] = zero(T)
        vsrez[3] = -rezh
    end
    return nothing
end

"""
    assemble_interval!(iv)

Compute secondary variables and assemble the linearized boundary layer Newton
system for the current interval, converting edge-velocity sensitivities to
incompressible `Uei` and Mach number. Fortran: `BLSYS` (xblsys.f)
"""
function assemble_interval!(iv::Interval{T}) where {T}
    # Secondary BL variables and midpoint skin friction
    if iv.wake
        secondary_variables!(iv, 3)
        midpoint_friction!(iv, 3)
    elseif iv.turb || iv.tran
        secondary_variables!(iv, 2)
        midpoint_friction!(iv, 2)
    else
        secondary_variables!(iv, 1)
        midpoint_friction!(iv, 1)
    end

    # At the similarity station, station 1 and station 2 are identical
    if iv.simi
        copy_station!(iv.s1, iv.s2)
    end

    # Appropriate finite-difference system for this interval
    if iv.tran
        transition_equations!(iv)
    elseif iv.simi
        interval_equations!(iv, 0)
    elseif !iv.turb
        interval_equations!(iv, 1)
    elseif iv.wake
        interval_equations!(iv, 3)
    elseif iv.turb
        interval_equations!(iv, 2)
    end

    vs1 = iv.vs1
    vs2 = iv.vs2
    vsm = iv.vsm

    if iv.simi
        # At the similarity station, "1" variables are really "2" variables
        @inbounds for k in 1:4
            for l in 1:5
                vs2[k, l] = vs1[k, l] + vs2[k, l]
                vs1[k, l] = zero(T)
            end
        end
    end

    # Convert system to incompressible Uei and Mach number
    u1_uei = iv.s1.u_uei
    u1_ms = iv.s1.u_ms
    u2_uei = iv.s2.u_uei
    u2_ms = iv.s2.u_ms

    @inbounds for k in 1:4
        res_u1 = vs1[k, 4]
        res_u2 = vs2[k, 4]
        res_ms = vsm[k]

        vs1[k, 4] = res_u1 * u1_uei
        vs2[k, 4] = res_u2 * u2_uei
        vsm[k] = res_u1 * u1_ms + res_u2 * u2_ms + res_ms
    end
    return nothing
end

"""
    trailing_edge_equations!(iv, cte, tte, dte)

Set up the jump equations connecting the airfoil trailing edge (`cte, tte, dte`)
to the first wake station immediately behind it. Fortran: `TESYS` (xblsys.f)
"""
function trailing_edge_equations!(iv::Interval{T}, cte::Real, tte::Real, dte::Real) where {T}
    vs1 = iv.vs1
    vs2 = iv.vs2
    vsrez = iv.vsrez
    vsm = iv.vsm
    vsr = iv.vsr
    vsx = iv.vsx

    @inbounds for k in 1:4
        vsrez[k] = zero(T)
        vsm[k] = zero(T)
        vsr[k] = zero(T)
        vsx[k] = zero(T)
        for l in 1:5
            vs1[k, l] = zero(T)
            vs2[k, l] = zero(T)
        end
    end

    secondary_variables!(iv, 3)

    st2 = iv.s2
    @inbounds begin
        vs1[1, 1] = -one(T)
        vs2[1, 1] = one(T)
        vsrez[1] = T(cte) - st2.s

        vs1[2, 2] = -one(T)
        vs2[2, 2] = one(T)
        vsrez[2] = T(tte) - st2.t

        vs1[3, 3] = -one(T)
        vs2[3, 3] = one(T)
        vsrez[3] = T(dte) - st2.d - st2.dw
    end
    return nothing
end
