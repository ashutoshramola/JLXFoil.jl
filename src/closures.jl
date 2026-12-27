# SPDX-License-Identifier: GPL-2.0-or-later

"""
    kinematic_shape(h, msq)

Calculate Whitfield's kinematic shape parameter `hk` and its derivatives `(hk, hk_h, hk_msq)`
from total shape parameter `h` and squared edge Mach number `msq`.
Fortran: `HKIN` (xblsys.f)
"""
function kinematic_shape(h::Real, msq::Real)
    T = float(promote_type(typeof(h), typeof(msq)))
    h = T(h)
    msq = T(msq)

    hk = (h - T(0.29) * msq) / (one(T) + T(0.113) * msq)
    hk_h = one(T) / (one(T) + T(0.113) * msq)
    hk_msq = (-T(0.29) - T(0.113) * hk) / (one(T) + T(0.113) * msq)

    return hk, hk_h, hk_msq
end

"""
    laminar_dissipation(hk, rt)

Calculate the Falkner-Skan laminar dissipation function `2 CD / H*` and its derivatives
`(di, di_hk, di_rt)`.
Fortran: `DIL` (xblsys.f)
"""
function laminar_dissipation(hk::Real, rt::Real)
    T = float(promote_type(typeof(hk), typeof(rt)))
    hk = T(hk)
    rt = T(rt)

    if hk < T(4)
        di = (T(0.00205) * (T(4) - hk)^T(5.5) + T(0.207)) / rt
        di_hk = (-T(0.00205) * T(5.5) * (T(4) - hk)^T(4.5)) / rt
    else
        hkb = hk - T(4)
        den = one(T) + T(0.02) * hkb^2
        di = (-T(0.0016) * hkb^2 / den + T(0.207)) / rt
        di_hk = (-T(0.0016) * T(2) * hkb * (one(T) / den - T(0.02) * hkb^2 / den^2)) / rt
    end
    di_rt = -di / rt

    return di, di_hk, di_rt
end

"""
    wake_laminar_dissipation(hk, rt, corrected::Bool=false)

Calculate the laminar wake dissipation function `2 CD / H*` and its derivatives
`(di, di_hk, di_rt)`. Set `corrected=true` to fix XFOIL's sign error in `rcd_hk`.
Fortran: `DILW` (xblsys.f)
"""
function wake_laminar_dissipation(hk::Real, rt::Real, corrected::Bool=false)
    T = float(promote_type(typeof(hk), typeof(rt)))
    hk = T(hk)
    rt = T(rt)

    msq = zero(T)
    hs, hs_hk, hs_rt, _ = laminar_energy_shape(hk, rt, msq)

    rcd = T(1.10) * (one(T) - one(T) / hk)^2 / hk
    # XFOIL quirk: first term of rcd_hk has -1.10 instead of +1.10 in XFOIL 6.97
    c = corrected ? T(1.10) : -T(1.10)
    rcd_hk = c * (one(T) - one(T) / hk) * T(2) / hk^3 - rcd / hk

    di = T(2) * rcd / (hs * rt)
    di_hk = T(2) * rcd_hk / (hs * rt) - (di / hs) * hs_hk
    di_rt = -di / rt - (di / hs) * hs_rt

    return di, di_hk, di_rt
end

"""
    laminar_energy_shape(hk, rt, msq)

Calculate the laminar kinetic energy shape parameter `H*` and its derivatives
`(hs, hs_hk, hs_rt, hs_msq)`.
Fortran: `HSL` (xblsys.f)
"""
function laminar_energy_shape(hk::Real, rt::Real, msq::Real)
    T = float(promote_type(typeof(hk), typeof(rt), typeof(msq)))
    hk = T(hk)

    if hk < T(4.35)
        tmp = hk - T(4.35)
        hs = T(0.0111) * tmp^2 / (hk + one(T)) -
             T(0.0278) * tmp^3 / (hk + one(T)) + T(1.528) -
             T(0.0002) * (tmp * hk)^2
        hs_hk = T(0.0111) * (T(2) * tmp - tmp^2 / (hk + one(T))) / (hk + one(T)) -
                T(0.0278) * (T(3) * tmp^2 - tmp^3 / (hk + one(T))) / (hk + one(T)) -
                T(0.0002) * T(2) * tmp * hk * (tmp + hk)
    else
        hs = T(0.015) * (hk - T(4.35))^2 / hk + T(1.528)
        hs_hk = T(0.015) * T(2) * (hk - T(4.35)) / hk -
                T(0.015) * (hk - T(4.35))^2 / hk^2
    end

    hs_rt = zero(T)
    hs_msq = zero(T)

    return hs, hs_hk, hs_rt, hs_msq
end

"""
    laminar_friction(hk, rt, msq)

Calculate the Falkner-Skan laminar skin friction coefficient `Cf` and its derivatives
`(cf, cf_hk, cf_rt, cf_msq)`.
Fortran: `CFL` (xblsys.f)
"""
function laminar_friction(hk::Real, rt::Real, msq::Real)
    T = float(promote_type(typeof(hk), typeof(rt), typeof(msq)))
    hk = T(hk)
    rt = T(rt)

    if hk < T(5.5)
        tmp = (T(5.5) - hk)^3 / (hk + one(T))
        cf = (T(0.0727) * tmp - T(0.07)) / rt
        cf_hk = (-T(0.0727) * tmp * T(3) / (T(5.5) - hk) - T(0.0727) * tmp / (hk + one(T))) / rt
    else
        tmp = one(T) - one(T) / (hk - T(4.5))
        cf = (T(0.015) * tmp^2 - T(0.07)) / rt
        cf_hk = (T(0.015) * tmp * T(2) / (hk - T(4.5))^2) / rt
    end
    cf_rt = -cf / rt
    cf_msq = zero(T)

    return cf, cf_hk, cf_rt, cf_msq
end

"""
    turbulent_dissipation(hs, us, cf, st)

Calculate the turbulent dissipation function `2 CD / H*` and its derivatives
`(di, di_hs, di_us, di_cf, di_st)`.
Fortran: `DIT` (xblsys.f)
"""
function turbulent_dissipation(hs::Real, us::Real, cf::Real, st::Real)
    T = float(promote_type(typeof(hs), typeof(us), typeof(cf), typeof(st)))
    hs = T(hs)
    us = T(us)
    cf = T(cf)
    st = T(st)

    di = (T(0.5) * cf * us + st * st * (one(T) - us)) * T(2) / hs
    di_hs = -(T(0.5) * cf * us + st * st * (one(T) - us)) * T(2) / hs^2
    di_us = (T(0.5) * cf - st * st) * T(2) / hs
    di_cf = (T(0.5) * us) * T(2) / hs
    di_st = (T(2) * st * (one(T) - us)) * T(2) / hs

    return di, di_hs, di_us, di_cf, di_st
end

"""
    turbulent_energy_shape(hk, rt, msq)

Calculate the turbulent kinetic energy shape parameter `H*` and its derivatives
`(hs, hs_hk, hs_rt, hs_msq)`, including Whitfield's compressibility correction.
Fortran: `HST` (xblsys.f)
"""
function turbulent_energy_shape(hk::Real, rt::Real, msq::Real)
    T = float(promote_type(typeof(hk), typeof(rt), typeof(msq)))
    hk = T(hk)
    rt = T(rt)
    msq = T(msq)

    hsmin = T(1.500)
    dhsinf = T(0.015)

    # limited Rtheta dependence for Rtheta < 200
    if rt > T(400)
        ho = T(3) + T(400) / rt
        ho_rt = -T(400) / rt^2
    else
        ho = T(4)
        ho_rt = zero(T)
    end

    if rt > T(200)
        rtz = rt
        rtz_rt = one(T)
    else
        rtz = T(200)
        rtz_rt = zero(T)
    end

    if hk < ho
        # attached branch
        hr = (ho - hk) / (ho - one(T))
        hr_hk = -one(T) / (ho - one(T))
        hr_rt = (one(T) - hr) / (ho - one(T)) * ho_rt
        hs = (T(2) - hsmin - T(4) / rtz) * hr^2 * T(1.5) / (hk + T(0.5)) + hsmin +
             T(4) / rtz
        hs_hk = -(T(2) - hsmin - T(4) / rtz) * hr^2 * T(1.5) / (hk + T(0.5))^2 +
                (T(2) - hsmin - T(4) / rtz) * hr * T(2) * T(1.5) / (hk + T(0.5)) * hr_hk
        hs_rt = (T(2) - hsmin - T(4) / rtz) * hr * T(2) * T(1.5) / (hk + T(0.5)) * hr_rt +
                (hr^2 * T(1.5) / (hk + T(0.5)) - one(T)) * T(4) / rtz^2 * rtz_rt
    else
        # separated branch
        grt = log(rtz)
        hdif = hk - ho
        rtmp = hk - ho + T(4) / grt
        htmp = T(0.007) * grt / rtmp^2 + dhsinf / hk
        htmp_hk = -T(0.014) * grt / rtmp^3 - dhsinf / hk^2
        htmp_rt = -T(0.014) * grt / rtmp^3 * (-ho_rt - T(4) / grt^2 / rtz * rtz_rt) +
                  T(0.007) / rtmp^2 / rtz * rtz_rt
        hs = hdif^2 * htmp + hsmin + T(4) / rtz
        hs_hk = hdif * T(2) * htmp +
                hdif^2 * htmp_hk
        hs_rt = hdif^2 * htmp_rt - T(4) / rtz^2 * rtz_rt +
                hdif * T(2) * htmp * (-ho_rt)
    end

    # Whitfield's minor additional compressibility correction
    fm = one(T) + T(0.014) * msq
    hs = (hs + T(0.028) * msq) / fm
    hs_hk = hs_hk / fm
    hs_rt = hs_rt / fm
    hs_msq = T(0.028) / fm - T(0.014) * hs / fm

    return hs, hs_hk, hs_rt, hs_msq
end

"""
    turbulent_friction(hk, rt, msq, cffac)

Calculate Coles's turbulent skin friction coefficient `Cf` and its derivatives
`(cf, cf_hk, cf_rt, cf_msq)` scaled by `cffac`.
Fortran: `CFT` (xblsys.f)
"""
function turbulent_friction(hk::Real, rt::Real, msq::Real, cffac::Real)
    T = float(promote_type(typeof(hk), typeof(rt), typeof(msq), typeof(cffac)))
    hk = T(hk)
    rt = T(rt)
    msq = T(msq)
    cffac = T(cffac)

    # XFOIL quirk: ratio of specific heats is hardcoded to 1.4 here rather than using gamma_gas
    gam = T(1.4)
    gm1 = gam - one(T)
    fc = sqrt(one(T) + T(0.5) * gm1 * msq)
    grt = log(rt / fc)
    # XFOIL quirk: clamping grt and arg below is not reflected in cf_rt, cf_msq, cf_hk
    grt = max(grt, T(3))

    gex = -T(1.74) - T(0.31) * hk

    arg = -T(1.33) * hk
    arg = max(-T(20), arg)

    thk = tanh(T(4) - hk / T(0.875))

    cfo = cffac * T(0.3) * exp(arg) * (grt / T(2.3026))^gex
    cf = (cfo + T(1.1e-4) * (thk - one(T))) / fc
    cf_hk = (-T(1.33) * cfo - T(0.31) * log(grt / T(2.3026)) * cfo -
             T(1.1e-4) * (one(T) - thk^2) / T(0.875)) / fc
    cf_rt = gex * cfo / (fc * grt) / rt
    cf_msq = gex * cfo / (fc * grt) * (-T(0.25) * gm1 / fc^2) - T(0.25) * gm1 * cf / fc^2

    return cf, cf_hk, cf_rt, cf_msq
end

"""
    density_shape(hk, msq)

Calculate Whitfield's density-thickness shape parameter `H**` and its derivatives
`(hc, hc_hk, hc_msq)`.
Fortran: `HCT` (xblsys.f)
"""
function density_shape(hk::Real, msq::Real)
    T = float(promote_type(typeof(hk), typeof(msq)))
    hk = T(hk)
    msq = T(msq)

    hc = msq * (T(0.064) / (hk - T(0.8)) + T(0.251))
    hc_hk = msq * (-T(0.064) / (hk - T(0.8))^2)
    hc_msq = T(0.064) / (hk - T(0.8)) + T(0.251)

    return hc, hc_hk, hc_msq
end

"""
    amplification_rate(hk, th, rt)

Calculate the envelope `e^N` spatial amplification rate `dN/dx` and its derivatives
`(ax, ax_hk, ax_th, ax_rt)`.
Fortran: `DAMPL` (xblsys.f)
"""
function amplification_rate(hk::Real, th::Real, rt::Real)
    T = float(promote_type(typeof(hk), typeof(th), typeof(rt)))
    hk = T(hk)
    th = T(th)
    rt = T(rt)

    dgr = T(0.08)

    hmi = one(T) / (hk - one(T))
    hmi_hk = -hmi^2

    # log10(Critical Rth) - H correlation for Falkner-Skan profiles
    aa = T(2.492) * hmi^T(0.43)
    aa_hk = (aa / hmi) * T(0.43) * hmi_hk

    bb = tanh(T(14) * hmi - T(9.24))
    bb_hk = (one(T) - bb * bb) * T(14) * hmi_hk

    grcrit = aa + T(0.7) * (bb + one(T))
    grc_hk = aa_hk + T(0.7) * bb_hk

    gr = log10(rt)
    gr_rt = one(T) / (T(2.3025851) * rt)

    if gr < grcrit - dgr
        # no amplification for Rtheta < Rcrit
        ax = zero(T)
        ax_hk = zero(T)
        ax_th = zero(T)
        ax_rt = zero(T)
    else
        # steep cubic ramp turning on ax smoothly between -dgr < log10(Rtheta/Rcrit) < dgr
        rnorm = (gr - (grcrit - dgr)) / (T(2) * dgr)
        rn_hk = -grc_hk / (T(2) * dgr)
        rn_rt = gr_rt / (T(2) * dgr)

        if rnorm >= one(T)
            rfac = one(T)
            rfac_hk = zero(T)
            rfac_rt = zero(T)
        else
            rfac = T(3) * rnorm^2 - T(2) * rnorm^3
            rfac_rn = T(6) * rnorm - T(6) * rnorm^2

            rfac_hk = rfac_rn * rn_hk
            rfac_rt = rfac_rn * rn_rt
        end

        # amplification envelope slope correlation for Falkner-Skan
        arg = T(3.87) * hmi - T(2.52)
        arg_hk = T(3.87) * hmi_hk

        ex = exp(-arg^2)
        ex_hk = ex * (-T(2) * arg * arg_hk)

        dadr = T(0.028) * (hk - one(T)) - T(0.0345) * ex
        dadr_hk = T(0.028) - T(0.0345) * ex_hk

        # m(H) correlation
        af = -T(0.05) + T(2.7) * hmi - T(5.5) * hmi^2 + T(3) * hmi^3
        af_hmi = T(2.7) - T(11) * hmi + T(9) * hmi^2
        af_hk = af_hmi * hmi_hk

        ax = (af * dadr / th) * rfac
        ax_hk = (af_hk * dadr / th + af * dadr_hk / th) * rfac +
                (af * dadr / th) * rfac_hk
        ax_th = -ax / th
        ax_rt = (af * dadr / th) * rfac_rt
    end

    return ax, ax_hk, ax_th, ax_rt
end

"""
    amplification_rate2(hk, th, rt)

Calculate the modified envelope `e^N` spatial amplification rate `dN/dx` (with separated-
profile Orr-Sommerfeld blending for `hk > 3.5`) and its derivatives `(ax, ax_hk, ax_th, ax_rt)`.
Fortran: `DAMPL2` (xblsys.f)
"""
function amplification_rate2(hk::Real, th::Real, rt::Real)
    T = float(promote_type(typeof(hk), typeof(th), typeof(rt)))
    hk = T(hk)
    th = T(th)
    rt = T(rt)

    dgr = T(0.08)
    hk1 = T(3.5)
    hk2 = T(4)

    hmi = one(T) / (hk - one(T))
    hmi_hk = -hmi^2

    # log10(Critical Rth) -- H correlation for Falkner-Skan profiles
    aa = T(2.492) * hmi^T(0.43)
    aa_hk = (aa / hmi) * T(0.43) * hmi_hk

    bb = tanh(T(14) * hmi - T(9.24))
    bb_hk = (one(T) - bb * bb) * T(14) * hmi_hk

    grc = aa + T(0.7) * (bb + one(T))
    grc_hk = aa_hk + T(0.7) * bb_hk

    gr = log10(rt)
    gr_rt = one(T) / (T(2.3025851) * rt)

    if gr < grc - dgr
        # no amplification for Rtheta < Rcrit
        ax = zero(T)
        ax_hk = zero(T)
        ax_th = zero(T)
        ax_rt = zero(T)
    else
        # steep cubic ramp turning on ax smoothly between -dgr < log10(Rtheta/Rcrit) < dgr
        rnorm = (gr - (grc - dgr)) / (T(2) * dgr)
        rn_hk = -grc_hk / (T(2) * dgr)
        rn_rt = gr_rt / (T(2) * dgr)

        if rnorm >= one(T)
            rfac = one(T)
            rfac_hk = zero(T)
            rfac_rt = zero(T)
        else
            rfac = T(3) * rnorm^2 - T(2) * rnorm^3
            rfac_rn = T(6) * rnorm - T(6) * rnorm^2

            rfac_hk = rfac_rn * rn_hk
            rfac_rt = rfac_rn * rn_rt
        end

        # envelope amplification rate with respect to Rtheta
        arg = T(3.87) * hmi - T(2.52)
        arg_hk = T(3.87) * hmi_hk

        ex = exp(-arg^2)
        ex_hk = ex * (-T(2) * arg * arg_hk)

        dadr = T(0.028) * (hk - one(T)) - T(0.0345) * ex
        dadr_hk = T(0.028) - T(0.0345) * ex_hk

        # conversion factor from d/d(Rtheta) to d/dx
        brg = -T(20) * hmi
        af = -T(0.05) + T(2.7) * hmi - T(5.5) * hmi^2 + T(3) * hmi^3 + T(0.1) * exp(brg)
        af_hmi = T(2.7) - T(11) * hmi + T(9) * hmi^2 - T(2) * exp(brg)
        af_hk = af_hmi * hmi_hk

        # amplification rate with respect to x
        ax = (af * dadr / th) * rfac
        ax_hk = (af_hk * dadr / th + af * dadr_hk / th) * rfac +
                (af * dadr / th) * rfac_hk
        ax_th = -ax / th
        ax_rt = (af * dadr / th) * rfac_rt
    end

    if hk < hk1
        return ax, ax_hk, ax_th, ax_rt
    end

    # non-envelope max-amplification correction for separated profiles
    hnorm = (hk - hk1) / (hk2 - hk1)
    hn_hk = one(T) / (hk2 - hk1)

    # blending fraction hfac = 0..1 over hk1 < hk < hk2
    if hnorm >= one(T)
        hfac = one(T)
        hf_hk = zero(T)
    else
        hfac = T(3) * hnorm^2 - T(2) * hnorm^3
        hf_hk = (T(6) * hnorm - T(6) * hnorm^2) * hn_hk
    end

    # normal envelope amplification rate ax1
    ax1 = ax
    ax1_hk = ax_hk
    ax1_th = ax_th
    ax1_rt = ax_rt

    # modified amplification rate ax2
    gr0 = T(0.30) + T(0.35) * exp(-T(0.15) * (hk - T(5)))
    gr0_hk = -T(0.35) * exp(-T(0.15) * (hk - T(5))) * T(0.15)

    tnr = tanh(T(1.2) * (gr - gr0))
    tnr_rt = (one(T) - tnr^2) * T(1.2) * gr_rt
    tnr_hk = -(one(T) - tnr^2) * T(1.2) * gr0_hk

    ax2 = (T(0.086) * tnr - T(0.25) / (hk - one(T))^T(1.5)) / th
    ax2_hk = (T(0.086) * tnr_hk + T(1.5) * T(0.25) / (hk - one(T))^T(2.5)) / th
    ax2_rt = (T(0.086) * tnr_rt) / th
    ax2_th = -ax2 / th

    if ax2 < zero(T)
        ax2 = zero(T)
        ax2_hk = zero(T)
        ax2_rt = zero(T)
        ax2_th = zero(T)
    end

    # blend the two amplification rates
    ax = hfac * ax2 + (one(T) - hfac) * ax1
    ax_hk = hfac * ax2_hk + (one(T) - hfac) * ax1_hk + hf_hk * (ax2 - ax1)
    ax_rt = hfac * ax2_rt + (one(T) - hfac) * ax1_rt
    ax_th = hfac * ax2_th + (one(T) - hfac) * ax1_th

    return ax, ax_hk, ax_th, ax_rt
end

"""
    average_amplification(hk1, t1, rt1, a1, hk2, t2, rt2, a2, acrit, idampv)

Calculate the RMS-averaged amplification rate `ax` over interval 1..2 (selecting `DAMPL`
for `idampv == 0` or `DAMPL2` otherwise) and all its sensitivities
`(ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hk2, ax_t2, ax_rt2, ax_a2)`.
Fortran: `AXSET` (xblsys.f)
"""
function average_amplification(hk1::Real, t1::Real, rt1::Real, a1::Real,
                               hk2::Real, t2::Real, rt2::Real, a2::Real,
                               acrit::Real, idampv::Integer)
    T = float(promote_type(typeof(hk1), typeof(t1), typeof(rt1), typeof(a1),
                           typeof(hk2), typeof(t2), typeof(rt2), typeof(a2),
                           typeof(acrit)))
    hk1 = T(hk1); t1 = T(t1); rt1 = T(rt1); a1 = T(a1)
    hk2 = T(hk2); t2 = T(t2); rt2 = T(rt2); a2 = T(a2)
    acrit = T(acrit)

    if idampv == 0
        ax1, ax1_hk1, ax1_t1, ax1_rt1 = amplification_rate(hk1, t1, rt1)
        ax2, ax2_hk2, ax2_t2, ax2_rt2 = amplification_rate(hk2, t2, rt2)
    else
        ax1, ax1_hk1, ax1_t1, ax1_rt1 = amplification_rate2(hk1, t1, rt1)
        ax2, ax2_hk2, ax2_t2, ax2_rt2 = amplification_rate2(hk2, t2, rt2)
    end

    # rms-average version
    axsq = T(0.5) * (ax1^2 + ax2^2)
    if axsq <= zero(T)
        axa = zero(T)
        axa_ax1 = zero(T)
        axa_ax2 = zero(T)
    else
        axa = sqrt(axsq)
        axa_ax1 = T(0.5) * ax1 / axa
        axa_ax2 = T(0.5) * ax2 / axa
    end

    # small additional term to ensure dN/dx > 0 near N = Ncrit
    arg = min(T(20) * (acrit - T(0.5) * (a1 + a2)), T(20))
    if arg <= zero(T)
        exn = one(T)
        exn_a1 = zero(T)
        exn_a2 = zero(T)
    else
        exn = exp(-arg)
        # XFOIL quirk: exn_a1 and exn_a2 are not zeroed when arg is clamped at 20.0
        exn_a1 = T(20) * T(0.5) * exn
        exn_a2 = T(20) * T(0.5) * exn
    end

    dax = exn * T(0.002) / (t1 + t2)
    dax_a1 = exn_a1 * T(0.002) / (t1 + t2)
    dax_a2 = exn_a2 * T(0.002) / (t1 + t2)
    dax_t1 = -dax / (t1 + t2)
    dax_t2 = -dax / (t1 + t2)

    ax = axa + dax

    ax_hk1 = axa_ax1 * ax1_hk1
    ax_t1 = axa_ax1 * ax1_t1 + dax_t1
    ax_rt1 = axa_ax1 * ax1_rt1
    ax_a1 = dax_a1

    ax_hk2 = axa_ax2 * ax2_hk2
    ax_t2 = axa_ax2 * ax2_t2 + dax_t2
    ax_rt2 = axa_ax2 * ax2_rt2
    ax_a2 = dax_a2

    return ax, ax_hk1, ax_t1, ax_rt1, ax_a1, ax_hk2, ax_t2, ax_rt2, ax_a2
end
