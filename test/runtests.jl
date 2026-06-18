using James2
using Test
using Rotations
using LinearAlgebra
using GeometryBasics
using StaticArrays

const N_RAND_TESTS = 10
const ERR = sqrt(eps())

rand_angle() = (2pi - eps()) * rand() - (pi - eps())

@testset "RotAxis construction" begin
    axis = RotAxis([3, 4, 0], [1, 2, 3])
    @test collect(axis.v) ≈ [3/5, 4/5, 0] atol = ERR
    @test collect(axis.p) == [1, 2, 3]
end

@testset "RotAxis action" begin
    axis = RotAxis([0, 0, 1], [0, 1, 0])
    p = [1, 0, 0]
    trans = axis(pi / 4)
    @test collect(trans(p)) ≈ [sqrt(2), 1, 0] atol = ERR
end

@testset "angle between vetors" begin
    @test angle([0, 0, 1], [1, 1, 1]) ≈ atan(sqrt(2)) atol = ERR
    for _ = 1:N_RAND_TESTS
        a = randn(3)
        true_angle = rand_angle()
        b = AngleAxis(true_angle, cross(a, randn(3))...) * a
        @test angle(a, b) ≈ abs(true_angle) atol = ERR
    end
end

@testset "trigonometric equation solution" begin
    @test collect(James2.solve_trig_eq(0, 1, 1/sqrt(2))) ≈ [pi/4, 3pi/4] atol = ERR
    @test collect(James2.solve_trig_eq(0, 1, 1)) ≈ [pi/2, pi/2] atol = ERR
    @test_throws DomainError James2.solve_trig_eq(1, 1, 2)
    for _ = 1:N_RAND_TESTS
        a, b = randn(2)
        x = rand_angle()
        c = a * cos(x) + b * sin(x)
        x1, x2 = James2.solve_trig_eq(a, b, c)
        @test a * cos(x1) + b * sin(x1) ≈ c atol = ERR
        @test a * cos(x2) + b * sin(x2) ≈ c atol = ERR
        x_min = James2.solve_trig_eq(a, b, c, nearest = true)
        x_min_true = abs(x1) < abs(x2) ? x1 : x2
        @test x_min ≈ x_min_true atol = ERR
    end
end

@testset "rotation equation solution" begin
    @test collect(James2.solve_rot_eq([0, 0, 1], [1, 0, 0], [0, 1, 0], 1/sqrt(2))) ≈
          [pi/4, 3pi/4] atol = ERR
    @test collect(James2.solve_rot_eq([0, 0, 1], [1, 0, 0], [0, 1, 0], 1)) ≈ [pi/2, pi/2] atol =
        ERR
    @test_throws DomainError James2.solve_rot_eq([0, 0, 1], [1, 0, 0], [0, 1, 0], 2)
    for _ = 1:N_RAND_TESTS
        a, b, c = [randn(3) for _ = 1:3]
        d = dot(AngleAxis(rand_angle(), a...) * b, c)
        x1, x2 = James2.solve_rot_eq(a, b, c, d)
        @test dot(AngleAxis(x1, a...) * b, c) ≈ d atol = ERR
        @test dot(AngleAxis(x2, a...) * b, c) ≈ d atol = ERR
    end
end

@testset "reflection equation solution" begin
    @test collect(James2.solve_reflection([0, 0, 1], [0, 0, 0], [0, 1, 0])) ≈ [0, 0] atol =
        ERR
    @test sort(collect(James2.solve_reflection([0, 0, 1], [0, 1, 0], [1, 0, 0]))) ≈
          [pi/6, 5pi/6] atol = ERR
    @test_throws DomainError James2.solve_reflection([0, 0, 1], [3, 0, 0], [1, 0, 0])
    for _ = 1:N_RAND_TESTS
        axis, k = [randn(3) for _ = 1:2]
        q = AngleAxis(rand_angle(), axis...) * k - k
        x1, x2 = James2.solve_reflection(axis, q, k)
        @test norm(k + AngleAxis(x1, axis...) * q) ≈ norm(k) atol = ERR
        @test norm(k + AngleAxis(x2, axis...) * q) ≈ norm(k) atol = ERR
    end
end

@testset "orientation solution" begin
    sol = collect(James2.solve_orientation([0, 0, 1], [1, 0, 0], [1, 1, 0], [0, 0, 1]))
    sort!(sol, by = first)
    @test collect(sol[1]) ≈ [-3pi/4, -pi/2] atol = ERR
    @test collect(sol[2]) ≈ [pi/4, pi/2] atol = ERR
    for _ = 1:N_RAND_TESTS
        axis1, axis2, from = [randn(3) for _ = 1:3]
        to = AngleAxis(rand_angle(), axis2...) * AngleAxis(rand_angle(), axis1...) * from
        (x1, y1), (x2, y2) = James2.solve_orientation(axis1, axis2, from, to)
        @test AngleAxis(y1, axis2...) * AngleAxis(x1, axis1...) * from ≈ to atol = ERR
        @test AngleAxis(y2, axis2...) * AngleAxis(x2, axis1...) * from ≈ to atol = ERR
    end
end

@testset "model: hkl <--> xy" begin
    for _ = 1:N_RAND_TESTS
        model = Model(
            Beam(randn(Vec3d)),
            Crystal(randn(Mat3d), randn(Point3d)),
            Detector(randn(Vec3d), randn(Vec3d), randn(Point3d)),
            RotAxis(randn(Vec3d), randn(Point3d)),
        )
        xy = randn(Point2d)
        hkl = xy2hkl(model, xy)
        @test collect(hkl2xy(model, hkl)) ≈ xy atol = ERR
    end
end

# @testset "loading image ty5" begin
#     file = joinpath(@__DIR__, "data", "Cu_Far100mm_13_8.img")
#     @test_nowarn open(James2.read_oxdimage_ty5, file)
# end

# @testset "loading image 2" begin
#     file = joinpath(@__DIR__, "data", "Mo_Far110mm_8_9.rod_img")
#     @test_nowarn open(James2.read_oxdimage, file)
# end

# @testset "reading model" begin
#     file = joinpath(@__DIR__, "data", "Si_01.cif")
#     @test_nowarn James2.Model(file)
# end

# @testset "peak positions and hkls" begin
#     model = James2.Model{Float64}(joinpath(@__DIR__, "data", "Si_01.cif"))
#     for _ = 1:100
#         var = James2.ModelVar{Float64}(
#             phi = pi * rand(),
#             kappa = pi * rand(),
#             omega_start = 0,
#             omega_stop = 0,
#             distance = abs(rand()),
#             two_theta = pi * rand(),
#         )
#         hkl = rand(3)
#         coords = James2.hkl_coords(model, var, hkl)
#         if isnothing(coords)
#             continue
#         end
#         for (xy, omega) in coords
#             if ismissing(xy)
#                 continue
#             end
#             _hkl = James2.coord_hkl(model, var, xy, omega)
#             @test all(isapprox.(_hkl, hkl, atol = 1e-10))
#         end
#     end
# end
