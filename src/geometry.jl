"""
Abstract type to separate transformations of Vec3 and Point3.
"""
abstract type RigidObject end

(t::LinearMap)(obj::T) where {T<:RigidObject} = T(
    (
        fieldtype(T, name) <: Union{RigidObject,Vec3,Mat3} ? t(getfield(obj, name)) :
        getfield(obj, name) for name in fieldnames(T)
    )...,
)
(t::Translation)(obj::T) where {T<:RigidObject} = T(
    (
        fieldtype(T, name) <: Union{RigidObject,Point3} ? t(getfield(obj, name)) :
        getfield(obj, name) for name in fieldnames(T)
    )...,
)

export RotAxis

"""
    RotAxis{T<:Real}

Affine rotation axis. Uses function-like argument to generate affine transformation.
"""
struct RotAxis{T<:Real} <: RigidObject
    v::Vec3{T}
    p::Point3{T}
    RotAxis{T}(v::AbstractVector, p::AbstractVector = zero(Point3{T})) where {T} =
        new{T}(Vec3{T}(normalize(v)), Point3{T}(p))
end
RotAxis(args...; kwargs...) = RotAxis{Float64}(args...; kwargs...)

# axis rotation generation
function (axis::RotAxis{T})(angle::Real) where {T}
    recenter(AngleAxis{T}(angle, axis.v..., false), axis.p)
end

"""
    angle(a::AbstractVector, b::AbstractVector)

Returns angle between vectors.
"""
function Base.angle(a::AbstractVector, b::AbstractVector)
    atan(norm(cross(a, b)), dot(a, b))
end

"""
    solve_trig_eq(a::Number, b::Number, c::Number; sort::Bool = true)

Solves equation `a * cos(x) + b * sin(x) == c``.
"""
function solve_trig_eq(a::Number, b::Number, c::Number; nearest = false)
    if nearest
        d = copysign(sqrt(a^2 + b^2 - c^2), b)
        atan(b*c - a*d, a*c + b*d)
    else
        d = sqrt(a^2 + b^2 - c^2)
        atan(b*c - a*d, a*c + b*d), atan(b*c + a*d, a*c - b*d)
    end
end

"""
    solve_rot_eq(a::AbstractVector, b::AbstractVector, c::AbstractVector, d::Number)

Solves equation `(AngleAxis(x, a...) * b) ⋅ c == d`.
"""
function solve_rot_eq(
    a::AbstractVector,
    b::AbstractVector,
    c::AbstractVector,
    d::Number;
    nearest = false,
)
    baac = dot(b, a) * dot(a, c) / dot(a, a)
    solve_trig_eq(dot(b, c) - baac, dot(a, cross(b, c)) / norm(a), d - baac; nearest)
end

"""
    solve_reflection(k::AbstractVector, q::AbstractVector, axis::AbstractVector)

Solves equation `norm(AngleAxis(x, a...) * q + k) == norm(k)`.
"""
function solve_reflection(
    a::AbstractVector,
    q::AbstractVector,
    k::AbstractVector;
    nearest = false,
)
    solve_rot_eq(a, q, k, -dot(q, q) / 2; nearest)
end

"""
    solve_orientation(from::AbstractVector, to::AbstractVector, axis₁::AbstractVector, axis₂::AbstractVector)

Solves equation `AngleAxis(x₂, axis₂...) * AngleAxis(x₁, axis₁...) * from = to`.
"""
function solve_orientation(
    axis₁::AbstractVector,
    axis₂::AbstractVector,
    from::AbstractVector,
    to::AbstractVector,
)
    k = norm(from) / norm(to)
    α1, α2 = solve_rot_eq(axis₁, from, axis₂, dot(to, axis₂) * k; nearest = false)
    β1, β2 = solve_rot_eq(-axis₂, to, axis₁, dot(from, axis₁) / k; nearest = false)
    (α1, β1), (α2, β2)
end
