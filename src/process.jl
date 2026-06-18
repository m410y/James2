export fit_peak

function doublet_gauss((x, y), (bg, A1, A2, x1, y1, x2, y2, dx, dy))
    bg +
    A1 * exp(-((x-x1)/dx)^2/2 - ((y-y1)/dy)^2/2) +
    A2 * exp(-((x-x2)/dx)^2/2 - ((y-y2)/dy)^2/2)
end

function fit_peak(
    img::AbstractMatrix,
    box::CartesianIndices;
    sigma = 1,
    reltol = 1e-15,
    verbose = false,
    draw = false,
    neg = false,
)
    boxed = Float64.(img[box])
    bg = median(img)
    A1, xy1 = findmax(boxed)
    A2, xy2 = if neg
        findmax(boxed[begin:(xy1[1]-3sigma), :])
    else
        findmax(boxed[(xy1[1]+3sigma):end, :])
    end
    u0 = Float64[bg, A1, A2, xy1.I..., xy2.I..., sigma, sigma]
    # u0 = Float64[bg, A1, A1/2, xy1.I..., xy1[1] + (neg ? 1 : -1), xy1[2], sigma, sigma]
    verbose && @show u0
    resid = (u, p) -> sum(CartesianIndices(p)) do i
        abs2(p[i] - doublet_gauss(i.I, u))
    end
    optf = OptimizationFunction(resid, SecondOrder(AutoForwardDiff(), AutoForwardDiff()))
    prob = OptimizationProblem(optf, u0, boxed)
    cb = (state, loss_val) -> begin
        @show loss_val
        false
    end
    sol =
        verbose ? solve(prob, Newton(alphaguess = 0.001); reltol, callback = cb) :
        solve(prob, Newton(alphaguess = 0.001); reltol)
    verbose && @show sol
    if draw
        fitted = map(CartesianIndices(boxed)) do i
            doublet_gauss(i.I, sol.u)
        end
        Plots.heatmap((boxed .- fitted)')
    else
        bg, A1, A2, x1, y1, x2, y2, dx, dy = sol.u
        x0, y0 = first(box).I .- 1
        (A = A1, xy = SVector(x0 + x1, y0 + y1)), (A = A2, xy = SVector(x0 + x2, y0 + y2))
    end
end
