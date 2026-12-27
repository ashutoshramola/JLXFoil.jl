# SPDX-License-Identifier: GPL-2.0-or-later
# Random airfoils and conditions. Every case can be repeated from its number.
using Random

pick(r, xs...) = rand(r, xs)

"""
Airfoil, settings and three points for case number `c`. Everything that influences the solution varies: shape, Reynolds and Mach number
from 5e4 to 5e7 and from 0 to 0.6, transition, panels, and the laws for fixed lift.
"""
function random_case(c)
    r = Xoshiro(c)
    foil = rand(r) < 0.8 ? 1000rand(r, 0:6) + 100rand(r, 2:6) + rand(r, 5:21) : pick(r, 21000, 22000, 23000, 24000, 25000) + rand(r, 6:21)
    rand(r) < 0.15 && (foil = rand(r, 5:21))
    settings = (; reynolds = 10.0^(4.7 + 3rand(r)), mach = rand(r) < 0.5 ? 0.0 : 0.6rand(r), ncrit = pick(r, 9.0, 9.0, 4.0, 1.0, 12.0),
                npanel = pick(r, 160, 160, 100, 220, 131), xtrip = rand(r) < 0.7 ? (1.0, 1.0) : (rand(r), rand(r)),
                re_type = pick(r, 1, 1, 1, 2, 3), mach_type = pick(r, 1, 1, 1, 2), amplification_model = pick(r, 0, 0, 1),
                wake_length = pick(r, 1.0, 1.0, 2.0), te_density = pick(r, 0.15, 0.15, 0.3), xref = pick(r, 0.25, 0.0))
    start = 16rand(r) - 6
    points = [rand(r) < 0.8 ? (:alpha, start + k) : (:cl, 1.4rand(r) - 0.2) for k in 0:2]
    return foil, settings, points
end
