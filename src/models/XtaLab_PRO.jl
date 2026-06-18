@kwdef struct Model{T<:Real}
    k::AbstractVector{T}
    dk1::T
    dk2::T
    sigma::T = 1.5e-3
    c::AbstractVector{T} = [0, 0, 0]
    ub::AbstractMatrix{T}
    phi::RotAxis{T} = RotAxis{T}(0, 0, -1)
    kappa::RotAxis{T}
    omega::RotAxis{T} = RotAxis{T}(0, 0, -1)
    p::AbstractVector{T}
    e::AbstractMatrix{T}
    distance::AbstractVector{T} = [-1, 0, 0]
    two_theta::RotAxis{T} = RotAxis{T}(0, 0, -1)
end

Model{T}(
    ub::AbstractMatrix;
    lambda1 = 0.70931715,
    lambda2 = 0.713607,
    lambda = (2lambda1 + lambda2) / 3,
    alpha = deg2rad(49.9852),
    px = 0.172,
    xc = 246.2823,
    yc = 176.8224,
) where {T<:Real} = Model{T}(;
    ub = ub / lambda,
    k = [-1, 0, 0] / lambda,
    dk1 = lambda / lambda1 - 1,
    dk2 = lambda / lambda2 - 1,
    kappa = RotAxis{T}(sin(alpha), 0, -cos(alpha)),
    p = [0, -px * xc, -px * yc],
    e = [0 0; px 0; 0 px],
)

function Model{T}(path::AbstractString; kwargs...) where {T}
    block = only(Cif(path))[2]
    ub = zeros(3, 3)
    for i in CartesianIndices(ub)
        str = block["_diffrn_orient_matrix_UB_$(i[1])$(i[2])"]
        ub[i] = parse(Float64, only(str))
    end
    a = det(ub)^(1/3)
    ub = nearest_rotation(ub * a) * a
    Model{T}(circshift(ub, (0, 2)); kwargs...)
end

model(args...; kwargs...) = Model{Float64}(args...; kwargs...)

@kwdef struct ModelVar{T<:Real}
    phi::T = 0
    kappa::T = 0
    omega_start::T = 0
    omega_stop::T = 0
    distance::T = 0
    two_theta::T = 0
end

function model_var(; indegrees = true, kwargs...)
    vals = []
    for (name, val) in kwargs
        if !hasfield(ModelVar, name)
            continue
        elseif name != :distance && indegrees
            push!(vals, name => deg2rad(val))
        else
            push!(vals, name => val)
        end
    end
    ModelVar{Float64}(; vals...)
end

function simplify(model::Model{T}, var::ModelVar) where {T}
    phi_rot = rotmat(model.phi, var.phi)
    kappa_rot = rotmat(model.kappa, var.kappa)
    omega_rot = rotmat(model.kappa, var.omega)
    two_theta_rot = rotmat(model.two_theta, var.two_theta)

    c = rotate_point(model.phi, model.c, phi_rot)
    c = rotate_point(model.kappa, c, kappa_rot)
    p = model.p + model.distance * var.distance
    p = rotate_point(model.two_theta, p, two_theta_rot)
    e = two_theta_rot * model.e
    ub = omega_rot * kappa_rot * phi_rot * model.ub

    SimpleModel{T}(;
        c,
        ub,
        p,
        e,
        k = model.k,
        dk1 = model.dk1,
        dk2 = model.dk2,
        sigma = model.sigma,
        axis = model.omega,
    )
end
