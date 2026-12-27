# SPDX-License-Identifier: GPL-2.0-or-later
# Is the package well made? This runs no tests of its functions, but looks at the package and its code:
#   - Aqua checks the package as a whole, for example for missing version bounds, unused dependencies and ambiguous methods.
#   - JET follows the code of every public function like the compiler does. It looks for calls that would fail, such as one with a value that
#     can be `nothing`, and for values whose type the compiler cannot tell, which makes code slow.
#
#     julia --project=quality -e 'using Pkg; Pkg.instantiate()'
#     julia --project=quality quality/run.jl
using JLXFoil, Aqua, JET, Test

const TEXT = MIME"text/plain"
const ONLY_HERE = (; target_modules = (JLXFoil,))       # not in the packages that this one uses

"Every public function with the types of its arguments. An anonymous function stands for a call with keyword arguments."
function public_calls(T)
    airfoil, solver, results = Airfoil{T}, Solver{T}, Vector{Result{T}}
    return [
        naca_airfoil => (Int,),
        read_airfoil => (String,),
        unit_chord => (airfoil,),
        deflect_flap => (a -> deflect_flap(a, 5; x = 0.7), airfoil),
        set_te_gap => (airfoil, Float64),
        nose_radius => (airfoil,),
        scale_nose_radius => (airfoil, Float64),
        thickness_camber => (airfoil,),
        set_thickness_camber => (a -> set_thickness_camber(a; thickness = 0.1), airfoil),
        scale_thickness_camber => (a -> scale_thickness_camber(a; camber = 0.5), airfoil),
        move_thickness_camber => (a -> move_thickness_camber(a; x_thickness = 0.4), airfoil),
        Solver => (airfoil, Settings{T}),
        solve_alpha! => (solver, Float64),
        solve_cl! => (solver, Float64),
        iterate! => (solver,),
        polar! => (solver, typeof(0:0.5:1)),
        cl_polar! => (solver, Vector{Float64}),
        restart! => (solver,),
        set_reynolds! => (solver, Float64),
        set_mach! => (solver, Float64),
        pressures => (solver,),
        boundary_layer => (solver,),
        save_airfoil => (IOBuffer, solver),
        save_polar => (IOBuffer, solver, results),
        save_boundary_layer => (IOBuffer, solver),
        save_pressures => (IOBuffer, solver),
        show => (IOBuffer, TEXT, Result{T}),
        show => (IOBuffer, TEXT, results),
        show => (IOBuffer, TEXT, solver),
        show => (IOBuffer, TEXT, airfoil),
        show => (IOBuffer, TEXT, Settings{T}),
    ]
end

@testset "quality" begin
    # Logging is used by the extension for Makie, where Aqua does not look
    @testset "Aqua" Aqua.test_all(JLXFoil; stale_deps = (; ignore = [:Logging]))

    @testset "JET, whole package" JET.test_package(JLXFoil; ONLY_HERE..., toplevel_logger = nothing)

    @testset "every public function is in the list" begin
        functions = filter(f -> f isa Function && f !== explore, getglobal.(Ref(JLXFoil), names(JLXFoil)))      # `explore` is in the extension
        @test issubset(functions, first.(public_calls(Float64)))
    end

    @testset "JET, $name, $T" for T in (Float64, Float32), (name, call) in public_calls(T)
        f, types = first(call) isa Function ? (first(call), Base.tail(call)) : (name, call)
        JET.test_call(f, types; ONLY_HERE...)
        JET.test_opt(f, types; ONLY_HERE...)
    end
end
