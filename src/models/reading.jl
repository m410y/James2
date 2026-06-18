export read_hkl, read_rodimage

struct RODFrame
    img::AbstractArray
    hdr::AbstractDict
end

function read_rodimage(io::IO)
    seekstart(io)
    header = Dict()
    ascii_buf = IOBuffer(read(io, 256))
    key = "VERSION"
    while !eof(ascii_buf)
        str = readuntil(ascii_buf, '=')
        raw, new_key = strip.(rsplit(str, limit = 2))
        val = key == "TIME" ? DateTime(raw, dateformat"e u d H:M:S Y") : tryparse(Int, raw)
        header[key] = something(val, raw)
        key = new_key
    end
    seek(io, header["NHEADER"])
    data = zeros(Int32, header["NX"], header["NY"])
    compression = header["COMPRESSION"][1:3]
    if compression == "TY1"
        data8 = zeros(UInt8, size(data))
        data16 = zeros(Int16, header["OI"])
        data32 = zeros(Int32, header["OL"])
        read!(io, data8)
        read!(io, data16)
        read!(io, data32)
        data .= data8 .- 127
        data[data8 .== 254] .= data16
        data[data8 .== 255] .= data32
        data = reshape(cumsum(vec(data)), size(data))
    elseif compression == "TY5"
        for i in CartesianIndices(data)
            val = read(io, UInt8)
            diff = val == 255 ? read(io, Int32) : val == 254 ? read(io, Int16) : val - 127
            data[i] = i[1] == 1 ? diff : data[i[1]-1, i[2]] + diff
        end
    else
        @error "unsupported compression type $(hdr["COMPRESSION"])"
    end
    reverse!(data, dims = 1)
    RODFrame(data, header)
end
read_rodimage(path::AbstractString) = open(read_rodimage, path)

function read_hkl(io::IO)
    data = Dict()
    for line in eachline(io)
        hkl = parse.(Int, (line[1:4], line[5:8], line[9:12]))
        if all(iszero.(hkl))
            break
        end
        row = map(split(line[13:end])) do str
            val = tryparse(Int, str)
            if !isnothing(val)
                return val
            end
            parse(Float64, str)
        end
        I = row[1]
        if !iszero(I)
            data[hkl] = I
        end
    end
    data
end
read_hkl(path::AbstractString) = open(read_hkl, path)
