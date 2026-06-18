function script()
    dir = raw"C:\Users\RNF_lap\data"
    box = CartesianIndices(((246-20):(246+20), (177-10):(177+10)))
    Si_a = 5.43104
    Si_hkl = [4, 4, 8]
    BGO_hkl = [6, 0, 18]
    lambdas = (0.70931715, 0.713607)
    BGO_a = Float64[]
    @threads for _ in (1:1000)
        BGO_fit = let
            m = model(joinpath(dir, "BGO.cif"))
            img = Float64.(
                read_rodimage(
                    joinpath(
                        dir,
                        "BGO_hkl",
                        "6_0_m18_141p35_79p8385_m63p7_119p9_144p9_4_3600s.rod_img",
                    ),
                ).img,
            )
            img[box] += randn(size(box)) .* sqrt.(abs.(img[box]))
            fit_peak(img, box, verbose = false, reltol = 1e-14, draw = false)
        end
        Si_fit = let
            m = model(joinpath(dir, "Si_01.cif"))
            img = Float64.(
                read_rodimage(
                    joinpath(
                        dir,
                        "Si_hkl",
                        "m4_m4_m8_120p784_79p8385_m63p7_46p883_4_3600s.rod_img",
                    ),
                ).img,
            )
            img[box] += randn(size(box)) .* sqrt.(abs.(img[box]))
            fit_peak(img, box, verbose = false, reltol = 1e-14, draw = false)
        end
        Si_tth = map(lambdas) do lambda
            2asin(lambda * norm(Si_hkl) / 2Si_a)
        end
        gamma = (Si_tth[1] - Si_tth[2]) / (Si_fit[1].xy[1] - Si_fit[2].xy[1])
        BGO_tth1 =
            Si_tth[1] +
            (BGO_fit[1].xy[1] - Si_fit[1].xy[1] + randn() * 0.05 / 0.172) * gamma
        a = norm(BGO_hkl) * lambdas[1] / 2sin(BGO_tth1 / 2)
        @show a
        push!(BGO_a, a)
    end
    println("BGO_a = $(mean(BGO_a)) ± $(std(BGO_a))")
end

function script2()
    dir = raw"C:\Users\RNF_lap\data"
    box = CartesianIndices(((246-20):(246+20), (177-10):(177+10)))
    hkl = [4, 1, -5]
    lambdas = (0.70931715, 0.713607)
    m = model(joinpath(dir, "BGO.cif"))
    pos_fit = let
        img1 = Float64.(read_rodimage(joinpath(dir, "BGO_hkl", "4_1_m5_bond_pos.rod_img")).img)
        img2 = Float64.(
            read_rodimage(joinpath(dir, "BGO_hkl", "4_1_m5_bond_pos_2.rod_img")).img,
        )
        img = img1 + img2
        img[box] += randn(size(box)) .* sqrt.(abs.(img[box]))
        fit_peak(img, box)
    end
    neg_fit = let
        img1 = Float64.(read_rodimage(joinpath(dir, "BGO_hkl", "m4_m1_5_bond_neg.rod_img")).img)
        img2 = Float64.(
            read_rodimage(joinpath(dir, "BGO_hkl", "m4_m1_5_bond_neg_2.rod_img")).img,
        )
        img = img1 + img2
        img[box] += randn(size(box)) .* sqrt.(abs.(img[box]))
        fit_peak(img, box, neg = true)
    end
    @show pos_fit
    @show neg_fit
    gamma = 0.172 / 114.9
    tthD = deg2rad(25.32)
    tth = tthD - gamma * (pos_fit[1].xy[1] - neg_fit[1].xy[1]) / 2
    a = lambdas[1] * hypot(hkl...) / 2sin(tth/2)
    @show a
end
