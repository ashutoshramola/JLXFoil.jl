# SPDX-License-Identifier: GPL-2.0-or-later

"""
    gauss_solve!(z, r)

Solve the `n x n` linear system `z[1:n, 1:n] * x = r` (with `n = length(r)`) by Gaussian
elimination with partial pivoting. Overwrites `z` and replaces `r` with the solution.
Fortran: `GAUSS` (xsolve.f)
"""
function gauss_solve!(z::AbstractMatrix{T}, r::AbstractVector{T}) where {T}
    nn = length(r)
    if size(z, 1) < nn || size(z, 2) < nn
        throw(DimensionMismatch("gauss_solve!: matrix z ($(size(z))) smaller than rhs length $nn"))
    end

    @inbounds for np in 1:(nn - 1)
        np1 = np + 1

        # find max pivot index nx
        nx = np
        for n in np1:nn
            if abs(z[n, np]) - abs(z[nx, np]) > zero(T)
                nx = n
            end
        end

        pivot = one(T) / z[nx, np]

        # switch pivots
        z[nx, np] = z[np, np]

        # switch rows and normalize pivot row
        for l in np1:nn
            temp = z[nx, l] * pivot
            z[nx, l] = z[np, l]
            z[np, l] = temp
        end

        temp = r[nx] * pivot
        r[nx] = r[np]
        r[np] = temp

        # forward eliminate everything
        for k in np1:nn
            ztmp = z[k, np]
            for l in np1:nn
                z[k, l] = z[k, l] - ztmp * z[np, l]
            end
            r[k] = r[k] - ztmp * r[np]
        end
    end

    # solve for last row
    @inbounds r[nn] = r[nn] / z[nn, nn]

    # back substitute everything
    @inbounds for np in (nn - 1):-1:1
        np1 = np + 1
        for k in np1:nn
            r[np] = r[np] - z[np, k] * r[k]
        end
    end

    return r
end

"""
    lu_factor!(a, pivot)

Factor a square matrix `a` in place into LU form using Crout's algorithm with implicit
row-scaled partial pivoting, storing row interchanges in `pivot`.
Fortran: `LUDCMP` (xsolve.f)
"""
function lu_factor!(a::AbstractMatrix{T}, pivot::AbstractVector{Int}) where {T}
    n = size(a, 1)
    if size(a, 2) != n || length(pivot) != n
        throw(DimensionMismatch("lu_factor!: expected $n x $n matrix and pivot of length $n"))
    end

    vv = Vector{T}(undef, n)

    @inbounds for i in 1:n
        aamax = zero(T)
        for j in 1:n
            aamax = max(abs(a[i, j]), aamax)
        end
        vv[i] = one(T) / aamax
    end

    @inbounds for j in 1:n
        for i in 1:(j - 1)
            s = a[i, j]
            for k in 1:(i - 1)
                s = s - a[i, k] * a[k, j]
            end
            a[i, j] = s
        end

        aamax = zero(T)
        imax = j
        for i in j:n
            s = a[i, j]
            for k in 1:(j - 1)
                s = s - a[i, k] * a[k, j]
            end
            a[i, j] = s

            dum = vv[i] * abs(s)
            if dum >= aamax
                imax = i
                aamax = dum
            end
        end

        if j != imax
            for k in 1:n
                dum = a[imax, k]
                a[imax, k] = a[j, k]
                a[j, k] = dum
            end
            vv[imax] = vv[j]
        end

        pivot[j] = imax
        if j != n
            dum = one(T) / a[j, j]
            for i in (j + 1):n
                a[i, j] = a[i, j] * dum
            end
        end
    end

    return a
end

"""
    lu_solve!(a, pivot, b)

Solve `A * x = b` using the LU factorization `a` and row permutation `pivot` produced by
`lu_factor!`. Replaces `b` with the solution.
Fortran: `BAKSUB` (xsolve.f)
"""
function lu_solve!(a::AbstractMatrix{T}, pivot::AbstractVector{Int},
                   b::AbstractVector{T}) where {T}
    n = length(b)
    if size(a, 1) < n || size(a, 2) < n || length(pivot) < n
        throw(DimensionMismatch("lu_solve!: dimensions do not match rhs length $n"))
    end

    ii = 0
    @inbounds for i in 1:n
        ll = pivot[i]
        s = b[ll]
        b[ll] = b[i]
        if ii != 0
            for j in ii:(i - 1)
                s = s - a[i, j] * b[j]
            end
        elseif s != zero(T)
            ii = i
        end
        b[i] = s
    end

    @inbounds for i in n:-1:1
        s = b[i]
        if i < n
            for j in (i + 1):n
                s = s - a[i, j] * b[j]
            end
        end
        b[i] = s / a[i, i]
    end

    return b
end

"""
    solve_newton_system!(sol)

Solve the coupled viscous-inviscid block-structured global Newton system stored in
`sol.newton` for the two right-hand sides in `sol.newton.vdel`.
Fortran: `BLSOLV` (xsolve.f)
"""
function solve_newton_system!(sol::Solver{T}) where {T}
    newton = sol.newton
    bl = sol.bl
    s = sol.panels.s
    n = sol.panels.n

    va = newton.va
    vb = newton.vb
    vdel = newton.vdel
    vm = newton.vm
    vz = newton.vz

    nsys = bl.nsys
    isys = bl.isys
    ite = bl.ite
    vaccel = sol.settings.vaccel

    ivte1 = isys[ite[1], 1]

    vacc1 = vaccel
    vacc2 = vaccel * T(2) / (s[n] - s[1])
    vacc3 = vaccel * T(2) / (s[n] - s[1])

    @inbounds for iv in 1:nsys
        ivp = iv + 1

        # ====== Invert VA(IV) block

        # normalize first row
        pivot = one(T) / va[1, 1, iv]
        va[1, 2, iv] = va[1, 2, iv] * pivot
        for l in iv:nsys
            vm[1, l, iv] = vm[1, l, iv] * pivot
        end
        vdel[1, 1, iv] = vdel[1, 1, iv] * pivot
        vdel[1, 2, iv] = vdel[1, 2, iv] * pivot

        # eliminate lower first column in VA block
        for k in 2:3
            vtmp = va[k, 1, iv]
            va[k, 2, iv] = va[k, 2, iv] - vtmp * va[1, 2, iv]
            for l in iv:nsys
                vm[k, l, iv] = vm[k, l, iv] - vtmp * vm[1, l, iv]
            end
            vdel[k, 1, iv] = vdel[k, 1, iv] - vtmp * vdel[1, 1, iv]
            vdel[k, 2, iv] = vdel[k, 2, iv] - vtmp * vdel[1, 2, iv]
        end

        # normalize second row
        pivot = one(T) / va[2, 2, iv]
        for l in iv:nsys
            vm[2, l, iv] = vm[2, l, iv] * pivot
        end
        vdel[2, 1, iv] = vdel[2, 1, iv] * pivot
        vdel[2, 2, iv] = vdel[2, 2, iv] * pivot

        # eliminate lower second column in VA block
        k = 3
        vtmp = va[k, 2, iv]
        for l in iv:nsys
            vm[k, l, iv] = vm[k, l, iv] - vtmp * vm[2, l, iv]
        end
        vdel[k, 1, iv] = vdel[k, 1, iv] - vtmp * vdel[2, 1, iv]
        vdel[k, 2, iv] = vdel[k, 2, iv] - vtmp * vdel[2, 2, iv]

        # normalize third row
        pivot = one(T) / vm[3, iv, iv]
        for l in ivp:nsys
            vm[3, l, iv] = vm[3, l, iv] * pivot
        end
        vdel[3, 1, iv] = vdel[3, 1, iv] * pivot
        vdel[3, 2, iv] = vdel[3, 2, iv] * pivot

        # eliminate upper third column in VA block
        vtmp1 = vm[1, iv, iv]
        vtmp2 = vm[2, iv, iv]
        for l in ivp:nsys
            vm[1, l, iv] = vm[1, l, iv] - vtmp1 * vm[3, l, iv]
            vm[2, l, iv] = vm[2, l, iv] - vtmp2 * vm[3, l, iv]
        end
        vdel[1, 1, iv] = vdel[1, 1, iv] - vtmp1 * vdel[3, 1, iv]
        vdel[2, 1, iv] = vdel[2, 1, iv] - vtmp2 * vdel[3, 1, iv]
        vdel[1, 2, iv] = vdel[1, 2, iv] - vtmp1 * vdel[3, 2, iv]
        vdel[2, 2, iv] = vdel[2, 2, iv] - vtmp2 * vdel[3, 2, iv]

        # eliminate upper second column in VA block
        vtmp = va[1, 2, iv]
        for l in ivp:nsys
            vm[1, l, iv] = vm[1, l, iv] - vtmp * vm[2, l, iv]
        end
        vdel[1, 1, iv] = vdel[1, 1, iv] - vtmp * vdel[2, 1, iv]
        vdel[1, 2, iv] = vdel[1, 2, iv] - vtmp * vdel[2, 2, iv]

        if iv == nsys
            continue
        end

        # ====== Eliminate VB(IV+1) block, rows 1 -> 3
        for k in 1:3
            vtmp1 = vb[k, 1, ivp]
            vtmp2 = vb[k, 2, ivp]
            vtmp3 = vm[k, iv, ivp]
            for l in ivp:nsys
                vm[k, l, ivp] = vm[k, l, ivp] -
                    (vtmp1 * vm[1, l, iv] +
                     vtmp2 * vm[2, l, iv] +
                     vtmp3 * vm[3, l, iv])
            end
            vdel[k, 1, ivp] = vdel[k, 1, ivp] -
                (vtmp1 * vdel[1, 1, iv] +
                 vtmp2 * vdel[2, 1, iv] +
                 vtmp3 * vdel[3, 1, iv])
            vdel[k, 2, ivp] = vdel[k, 2, ivp] -
                (vtmp1 * vdel[1, 2, iv] +
                 vtmp2 * vdel[2, 2, iv] +
                 vtmp3 * vdel[3, 2, iv])
        end

        if iv == ivte1
            # eliminate VZ block coupling upper TE to first wake station
            ivz = isys[ite[2] + 1, 2]

            for k in 1:3
                vtmp1 = vz[k, 1]
                vtmp2 = vz[k, 2]
                for l in ivp:nsys
                    vm[k, l, ivz] = vm[k, l, ivz] -
                        (vtmp1 * vm[1, l, iv] +
                         vtmp2 * vm[2, l, iv])
                end
                vdel[k, 1, ivz] = vdel[k, 1, ivz] -
                    (vtmp1 * vdel[1, 1, iv] +
                     vtmp2 * vdel[2, 1, iv])
                vdel[k, 2, ivz] = vdel[k, 2, ivz] -
                    (vtmp1 * vdel[1, 2, iv] +
                     vtmp2 * vdel[2, 2, iv])
            end
        end

        if ivp == nsys
            continue
        end

        # ====== Eliminate lower VM column
        for kv in (iv + 2):nsys
            vtmp1 = vm[1, iv, kv]
            vtmp2 = vm[2, iv, kv]
            vtmp3 = vm[3, iv, kv]

            if abs(vtmp1) > vacc1
                for l in ivp:nsys
                    vm[1, l, kv] = vm[1, l, kv] - vtmp1 * vm[3, l, iv]
                end
                vdel[1, 1, kv] = vdel[1, 1, kv] - vtmp1 * vdel[3, 1, iv]
                vdel[1, 2, kv] = vdel[1, 2, kv] - vtmp1 * vdel[3, 2, iv]
            end

            if abs(vtmp2) > vacc2
                for l in ivp:nsys
                    vm[2, l, kv] = vm[2, l, kv] - vtmp2 * vm[3, l, iv]
                end
                vdel[2, 1, kv] = vdel[2, 1, kv] - vtmp2 * vdel[3, 1, iv]
                vdel[2, 2, kv] = vdel[2, 2, kv] - vtmp2 * vdel[3, 2, iv]
            end

            if abs(vtmp3) > vacc3
                for l in ivp:nsys
                    vm[3, l, kv] = vm[3, l, kv] - vtmp3 * vm[3, l, iv]
                end
                vdel[3, 1, kv] = vdel[3, 1, kv] - vtmp3 * vdel[3, 1, iv]
                vdel[3, 2, kv] = vdel[3, 2, kv] - vtmp3 * vdel[3, 2, iv]
            end
        end
    end

    @inbounds for iv in nsys:-1:2
        # eliminate upper VM columns
        vtmp = vdel[3, 1, iv]
        for kv in (iv - 1):-1:1
            vdel[1, 1, kv] = vdel[1, 1, kv] - vm[1, iv, kv] * vtmp
            vdel[2, 1, kv] = vdel[2, 1, kv] - vm[2, iv, kv] * vtmp
            vdel[3, 1, kv] = vdel[3, 1, kv] - vm[3, iv, kv] * vtmp
        end

        vtmp = vdel[3, 2, iv]
        for kv in (iv - 1):-1:1
            vdel[1, 2, kv] = vdel[1, 2, kv] - vm[1, iv, kv] * vtmp
            vdel[2, 2, kv] = vdel[2, 2, kv] - vm[2, iv, kv] * vtmp
            vdel[3, 2, kv] = vdel[3, 2, kv] - vm[3, iv, kv] * vtmp
        end
    end

    return sol
end
