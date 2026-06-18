export Beam, Crystal, Detector, Model, hkl2xy, xy2hkl

struct Beam{T<:Real} <: RigidObject
    k::Vec3{T}
end

struct Crystal{T<:Real} <: RigidObject
    ub::Mat3{T}
    p::Point3{T}
end

struct Detector{T<:Real} <: RigidObject
    ex::Vec3{T}
    ey::Vec3{T}
    p::Point3{T}
end

struct Model{T<:Real}
    beam::Beam{T}
    cryst::Crystal{T}
    detect::Detector{T}
    axis::RotAxis{T}
end
Model(args...; kwargs...) = Model{Float64}(args...; kwargs...)

function hkl2xy(m::Model{T}, hkl::AbstractVector) where {T}
    c = m.cryst.p
    q = m.cryst.ub * hkl
    k = m.beam.k + q
    if !(norm(k) ≈ norm(m.beam.k))
        angle = solve_reflection(m.axis.v, q, m.beam.k, nearest = true)
        t = m.axis(angle)
        k = m.beam.k + transform_deriv(t, c) * q
        c = t(c)
    end
    x, y, d = [-m.detect.ex -m.detect.ey k] \ (m.detect.p - c)
    d > 0 ? Point2(x, y) : error("Ray doesn't intersect detector")
end

function xy2hkl(m::Model{T}, xy::AbstractVector) where {T}
    p = m.detect.p + [m.detect.ex m.detect.ey] * xy
    q = norm(m.beam.k) * normalize(p - m.cryst.p) - m.beam.k
    Vec3(m.cryst.ub \ q)
end
