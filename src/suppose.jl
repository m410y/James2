export fixedkappa_hkl_angles, frid_exper, bond_exper, eccentr_exper

function fixedkappa_hkl_vars(
    model::Model{T},
    hkl::AbstractVector,
    kappa::Real;
    delta = zero(T),
    distance = one(T),
) where {T}
    vars = ModelVar{T}[]
    kappa_rot = rotmat(model.kappa, kappa)
    q0 = kappa_rot * model.ub * hkl
    phi_axis = RotAxis{T}(
        kappa_rot * model.phi.v,
        rotate_point(model.kappa, model.phi.p, kappa_rot),
    )
    phis = solve_rot_eq(phi_axis.v, q0, model.omega.v, zero(T))
    if isnothing(phis) || norm(q0) > 2norm(model.k)
        return vars
    end
    for phi in phis
        phi_rot = rotmat(phi_axis, phi)
        q = phi_rot * q0
        two_theta_0 = 2asin(norm(q) / 2norm(model.k))
        for omega in solve_reflection(model.omega.v, q, model.k)
            omega_rot = rotmat(model.omega, omega)
            k = model.k + omega_rot * q
            two_theta = two_theta_0 * sign(-k[2] * model.two_theta.v[3])
            var = ModelVar{T}(;
                phi,
                kappa,
                omega_start = omega - delta / 2,
                omega_stop = omega + delta / 2,
                distance,
                two_theta,
            )
            push!(vars, var)
        end
    end
    vars
end

function pair_hkl_vars(
    model::Model{T},
    hkl1::AbstractVector,
    hkl2::AbstractVector;
    delta = zero(T),
    distance = one(T),
) where {T}
    vars_pair = (ModelVar{T}[], ModelVar{T}[])
    n = cross(model.ub * hkl1, model.ub * hkl2)
    for (phi, kappa) in
        solve_orientation(model.phi.v, model.kappa.v, n, model.omega.v, pair = true)
        for (hkl, vars) in zip([hkl1, hkl2], vars_pair)
            phi_rot = rotmat(model.phi, phi)
            kappa_rot = rotmat(model.kappa, kappa)
            q = kappa_rot * phi_rot * model.ub * hkl
            two_theta_0 = 2asin(norm(q) / 2norm(model.k))
            for omega in solve_reflection(model.omega.v, q, model.k)
                omega_rot = rotmat(model.omega, omega)
                k = model.k + omega_rot * q
                two_theta = two_theta_0 * sign(-k[2] * model.two_theta.v[3])
                var = ModelVar{T}(;
                    phi,
                    kappa,
                    omega_start = omega - delta / 2,
                    omega_stop = omega + delta / 2,
                    distance,
                    two_theta,
                )
                push!(vars, var)
            end
        end
    end
    vars_pair
end

function exper_valid(var::ModelVar)
    r = RoundNearest
    omega_min, omega_max = minmax(var.omega_start, var.omega_stop)
    deg2rad(-82) ≤ rem2pi(var.kappa, r) ≤ deg2rad(82) &&
        deg2rad(-50) ≤ rem2pi(var.two_theta, r) ≤ deg2rad(85) &&
        deg2rad(57) ≤ rem2pi(omega_min, r) &&
        rem2pi(omega_max, r) ≤ deg2rad(90) + var.two_theta
end

function var2human(var::ModelVar; indegrees = true)
    angles = (
        omega = var.omega_start,
        theta = var.two_theta,
        kappa = var.kappa,
        phi = var.phi,
        # scanwidth = var.omega_stop - var.omega_start,
    )
    indegrees ? map(rad2deg, angles) : angles
end

function fixedkappa_hkl_angles(
    model::Model,
    hkls;
    indegrees = true,
    kappa = 82,
    delta = 4,
    distance = 114.9,
    invalids = false,
    lauegroup = "m-3m",
    kwargs...,
)
    hkls_sym = []
    for op in pointgroup(lauegroup), hkl in hkls
        push!(hkls_sym, Int.(op[1:3, 1:3]) * hkl)
    end
    unique!(hkls_sym)
    df = DataFrame()
    kappa = indegrees ? deg2rad(kappa) : kappa
    delta = indegrees ? deg2rad(delta) : delta
    for hkl in hkls_sym,
        var in fixedkappa_hkl_vars(model, hkl, kappa; delta, distance, kwargs...)

        settings = var2human(var; indegrees)
        valid = exper_valid(var)
        if invalids
            push!(df, (; hkl, settings..., valid))
        elseif valid
            push!(df, (; hkl, settings...))
        end
    end
    unique!(df)
    df
end

function hklpos(hkl::AbstractVector)
    hkl[findfirst(!iszero, hkl)] > 0
end

function frid_exper(df::DataFrame; fix = [:kappa])
    innerjoin(
        df[hklpos.(df.hkl), :],
        transform(df, :hkl => -, renamecols = false),
        on = [:hkl, :theta, fix...],
        renamecols = "_pos" => "_neg",
    )
end

function bond_exper(df::DataFrame; fix = [:kappa])
    innerjoin(
        df[df.theta .> 0, :],
        transform(df, :theta => -, renamecols = false),
        on = [:theta, fix...],
        renamecols = "_pos" => "_neg",
    )
end

function eccentr_exper(df::DataFrame; fix = [:kappa])
    bond_exper(frid_exper(df; fix); fix)
end
