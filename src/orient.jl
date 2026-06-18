function prelim_transform(ps)
    t = mean(ps)
    L = Diagonal([maximum(p -> abs(p[i]), ps) for i in eachindex(t)])
    inv(AffineMap(L, t))
end

function intdir(q::AbstractVector, tol::Real)
    n = normalize(q)
    m = argmax(abs.(n))
    idx = (i + (i ≥ m) for i = 1:(length(q)-1))
    v = (1 + round(Int, (n[i] * sign(n[m]) + sqrt(0.5)) / tol) for i in idx)
    m, v...
end

function floatdir(iv, tol::Real)
    m, v... = iv
    n = Tuple((a - 0.5) * tol - sqrt(0.5) for a in v)
    x_max = sqrt(1 - sum(abs2, n))
    if m == firstindex(iv)
        Vec(x_max, n...)
    elseif m == lastindex(iv)
        Vec(n..., x_max)
    else
        Vec(n[begin:(m-1)]..., x_max, n[m:end]...)
    end
end

function direction_clusters(ps, pc::AbstractVector, tol::Real)
    dirs = Dict{NTuple{length(pc),Int},Vector{Float64}}()
    for pk in ps
        q = pk - pc
        d = norm(q)
        if d < tol
            continue
        end
        dir = intdir(q, tol)
        row = get!(dirs, dir, Float64[])
        push!(row, d)
    end
    dirs
end

function max_equidistant(ds, tol::Real; k_max::Integer = 5)
    ranges = [d / (k + s * tol) => s for d in ds for k in reverse(1:k_max) for s in (1, -1)]
    sort!(ranges, by = first)
    lasts = map(last, ranges)
    maximum(cumsum(lasts))
end

function best_dirs(
    ps,
    Ndirs::Integer,
    dirtol::Real,
    disttol::Real;
    type::Symbol = :smart,
    k_max::Integer = 5,
    row_min::Integer = 3,
)
    N = 1 + round(Int, sqrt(2) / dirtol)
    dir_distr = zeros(Int, length(first(ps)), N, N)
    for pc in ps, (dir, row) in direction_clusters(ps, pc, dirtol)
        dir_distr[CartesianIndex(dir)] +=
            type == :naive ? 1 :
            type == :smart ? max_equidistant(row, disttol; k_max) ≥ row_min :
            error("wrong type")
    end
    idxs = partialsortperm(vec(dir_distr), 1:Ndirs, rev = true)
    idirs = (Tuple(CartesianIndices(dir_distr)[i]) for i in idxs)
    [floatdir(idir, dirtol) for idir in idirs]
end

function perp_projection(dir::AbstractVector)
    m = argmax(abs.(dir))
    N = length(dir)
    idx = (i + (i ≥ m) for i = 1:(N-1))
    P = [j != m ? i == j : -dir[i] / dir[m] for i in idx, j in eachindex(dir)]
    LinearMap(SMatrix{N-1,N,Float64}(P))
end

function radix_clusters(f, ps, step::Real)
    rows = Dict{CartesianIndex{length(f(first(ps)))},Vector{Any}}()
    for p in ps
        key = CartesianIndex(round.(Int, f(p) / step)...)
        row = get!(rows, key, [])
        push!(row, p)
    end
    rows
end
radix_clusters(ps, step::Real) = radix_clusters(identity, ps, step::Real)

function merge_radix_clusters!(
    rows::AbstractDict{K},
    tol::Real;
    metric = norm,
) where {K<:CartesianIndex}
    shifts = CartesianIndices(Tuple(-1:1 for _ = 1:length(K)))
    peaks = Dict{K,Any}()
    for (key, row) in rows
        is_peak = all(shifts) do shift
            near = key + shift
            length(row) ≥ length(get(rows, near, []))
        end
        if is_peak
            peaks[key] = mean(row)
        end
    end
    for (key, c) in peaks, shift in shifts
        near = key + shift
        if iszero(shift) || !haskey(rows, near)
            continue
        end
        row = rows[near]
        to_merge = findall(metric(p - c) < tol for p in row)
        append!(rows[key], row[to_merge])
        deleteat!(row, to_merge)
        if isempty(row)
            delete!(rows, near)
        end
        delete!(peaks, near)
    end
    rows
end

function frequentsorted(v, tol::Real; by = identity, lt = isless, rev = false)
    near_range(x) = searchsorted(v, x; by, rev, lt = (x, y) -> lt(x + tol, y))
    x = argmax(length ∘ near_range, v)
    near_range(x)
end

function row_group(row, q::AbstractVector, tol::Real)
    m = argmax(abs.(q))
    shifts = map(p -> rem(p[m] / q[m], 1, RoundDown), row)
    perm = sortperm(shifts)
    r = frequentsorted(shifts[perm], tol)
    row[perm[r]]
end

function select_group(ps, dir::AbstractVector, clustertol::Real, disttol::Real)
    plane_proj = perp_projection(dir)
    rows = radix_clusters(plane_proj, ps, clustertol)
    merge_radix_clusters!(rows, clustertol, metric = norm ∘ plane_proj)
    ds = [norm(row[i] - row[j]) for row in values(rows) for i in eachindex(row) for j = 1:(i-1)]
    if isempty(ds)
        return dir, empty(ps)
    end
    sort!(ds)
    d = median(ds[frequentsorted(ds, disttol)])
    q = normalize(dir) * d
    groups = (row_group(row, q, disttol) for row in values(rows))
    union(groups...)
end

function dafi(
    ps;
    ε1 = 0.1,
    ε2 = 0.1,
    ε3 = 0.1,
    Ndirs = 1,
    type::Symbol = :smart,
    k_max::Integer = 5,
    row_min::Integer = 3,
)
    pre_trans = prelim_transform(ps)
    ps = map(pre_trans ∘ Vec3, collect(ps))
    dirs = best_dirs(ps, Ndirs, ε1, ε2; type, k_max, row_min)
    map(dirs) do dir
        trans = inv(pre_trans)
        group = select_group(ps, dir, ε3, ε2)
        map(trans, group)
    end
end

function vector_difference(ps, tol::Real)
    N = length(first(ps))
    diffs = (Vec{N}(ps[i] - ps[j]) for i in eachindex(ps) for j in 1:i-1)
    clusts = radix_clusters(diffs, tol)
    merge_radix_clusters!(clusts, tol)
    qs = map(1:N) do _
        c = argmax(key -> length(clusts[key]), keys(clusts))
        mean(pop!(clusts, c))
    end
    Mat{N,N}(hcat(qs...))
end
