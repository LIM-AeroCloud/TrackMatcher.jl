### Helper functions for system scans, data checks and corrections

## File system scans and data processing

"""
    findfiles!(
        pathdict::OrderedDict{String,OrderedDict},
        roots::Union{AbstractString,Vector{<:AbstractString}},
        ext::Union{AbstractString,Vector{<:AbstractString}}
    ) -> Vector{@NamedTuple{root::String,files::Vector{String}}}

Find all files with the given extension(s) `ext` in the given `roots` folder(s) and return a
vector of named tuples with the root and the found files. Assign a unique ID to each new root
in `pathdict`.
"""
function findfiles!(
    pathdict::OrderedDict{String,OrderedDict},
    roots::Union{AbstractString,Vector{<:AbstractString}},
    ext::Union{AbstractString,Vector{<:AbstractString}}
)::Vector{@NamedTuple{root::String,files::Vector{String}}}
    paths = @NamedTuple{root::String,files::Vector{String}}[]
    roots isa Vector || (roots = [roots])
    for root in roots
        files = scandir(root, ext)
        haskey(pathdict["roots"], root) || (pathdict["roots"][root] = length(pathdict["roots"]) + 1)
        for file in files
            haskey(pathdict["files"], file) || (pathdict["files"][file] = length(pathdict["files"]) + 1)
        end
        push!(paths, (; root, files))
    end
    return paths
end


"""
    scandir(root::AbstractString, ext::Union{AbstractString,Vector{<:AbstractString}}) -> Vector{String}

Scan `root` recursively for any files with the given extension(s) `ext` and return a vector of
strings with file paths relative to `root`.
"""
function scandir(root::AbstractString, ext::Union{AbstractString,Vector{<:AbstractString}})::Vector{String}
    # Setup
    ext isa Vector || (ext = [ext])
    root = realpath(root) # ℹ ensures path exists
    datafiles = String[]
    # Scan directory recursively for files with given extension(s)
    for (path, _, files) in walkdir(root)
        rpath = relpath(path, root)
        rpath == "." && (rpath = "")
        append!(datafiles, filter(e -> splitext(e)[2] in ext, joinpath.(rpath, files)))
    end
    # Return found data files
    return datafiles
end


"""
    sat_datafiles!(files::Vector{String}, type::SatProduct) -> SatProduct

Determine the satellite data type from `type` or, if type is `undef`, from the given files
names and clean `files` of other data types.
Returns the detected data type as a `SatProduct` (`CPro` or `CLay`).
"""
function sat_datafiles!(files::Vector{String}, type::SatProduct)::SatProduct
    # Determine satellite data type
    if type === unknown
        nclay = count(occursin.("CLay", files))
        ncpro = count(occursin.("CPro", files))
        if nclay == ncpro == 0
            @warn "no satellite data files found, TrackMatcher requires CALIOP data"
            empty!(files)
            return type
        end
        type = ncpro ≥ nclay ? cpro : clay
        @info "satellite data type auto-detected as $type"
    end
    # Clean files from other data types
    i = findall(!contains(string(type)), lowercase.(files))
    if length(i) > 0
        @warn "the given folder contains $(length(i)) non-$type files which will be ignored"
        deleteat!(files, i)
    end
    if length(files) == 0
        @warn "no $type data files found, TrackMatcher requires CALIOP data"
    end
    return type
end


"""
    remdup!(data::DataFrame, use_lon::Bool)

Remove entries with duplicate x and y (`lat`/`lon` or `lon`/`lat`) values from
`data` or increase `x` by an infinitessimal number if `x` data is identical, but
`y` data is not.
"""
function remdup!(data::DataFrame, use_lon::Bool)
    # Define x and y data
    x, y = use_lon ? (:lon, :lat) : (:lat, :lon)
    # Initialise
    i = 1
    iEnd = size(data, 1)
    # Loop over entries in vector
    while i < iEnd
        j = i + 1 # index for next consecutive line
        while j ≤ iEnd && isapprox(data[i, x], data[j, x], atol = eps(data[j, x]))
            if isapprox(data[j-1, y], data[j, y], atol = eps(data[j, y]))
                # Delete datarow, if x and y are identical
                data[j, x] = data[j-1, x]
                deleteat!(data, j-1)
                # Decrease the counter for the end of the arrays
                iEnd -= 1
            else
                # If x values are equal but y values differ,
                # add infinitessimal small increment to x value
                data[j, x] = nextfloat(data[j-1, x])
                j += 1 # set to next index
            end
        end
        i += 1 # increase line counter
    end
end #function remdup!


"""
    findflex(x::AbstractArray{<:Union{V,T} where V where T})
      -> Vector{ NamedTuple{(:range, :min, :max), Tuple{UnitRange, T, T}}} where T<:AbstractFloat

Find inflection points in `x` and return a vector of named tuples with index ranges
between inflection points and corresponding extrema.
"""
function findflex(x::AbstractArray{<:Union{V,T} where V where T})
    # Save starting index
    flex = Int[1]
    # Loop over data points
    for i = 2:length(x)-1
        # Find and save inflection points
        if x[i-1] > x[i] < x[i+1] || x[i-1] < x[i] > x[i+1]
            push!(flex, i)
        end
    end
    T = eltype(x)
    # Save end index
    push!(flex, length(x))
    # Initialise a vector for ranges between flex points, and min/max values
    ranges = NamedTuple{(:range, :min, :max), Tuple{UnitRange{Int}, T, T}}[]
    # Loop over saved inflection points
    for i = 2:length(flex)
        # Evaluate ascending/descending order of data and save extrema and range,
        # if it range contains more than one data point
        xmin, xmax = x[flex[i-1]] < x[flex[i]] ? (x[flex[i-1]], x[flex[i]]) :
        (x[flex[i]], x[flex[i-1]])
        flex[i] - flex[i-1] > 1 && push!(ranges, (range=flex[i-1]:flex[i], min=xmin, max=xmax))
    end

    # Return all ranges between flex points together with the corresponding extrema
    return Tuple(ranges)
end #function findflex


## Data checks and corrections

"""
    checklimits(data::Vector, min, max, property::AbstractString) -> Bool

Return `true`, if all values in `data` are between `min` and `max` or throw an ArgumentError.
The `property` name is used for the error message.
"""
function checklimits(data::Vector, min, max, property::AbstractString)::Bool
    # Return true if all values are missing (valid case for optional data)
    all(ismissing, data) && return true
    success = all(min .≤ skipmissing(data) .≤ max)
    success || throw(ArgumentError("$property values are out of range\n"*
        "got: [$(minimum(skipmissing(data))) ... $(maximum(skipmissing(data)))], expected: [$min ... $max]"))
end


"""
    checklimits(data, min, max, property::AbstractString) -> Bool

Scalar variant of `checklimits` for single values. Return `true`, if `data` is between
`min` and `max` or throw an ArgumentError. `missing` and `NaN` represent absent data
and are always valid. The `property` name is used for the error message.
"""
function checklimits(data::Union{Missing,Real,DateTime}, min, max, property::AbstractString)::Bool
    (ismissing(data) || (data isa AbstractFloat && isnan(data))) && return true
    min ≤ data ≤ max || throw(ArgumentError("$property value is out of range\n"*
        "got: $data, expected: [$min ... $max]"))
end


## Prepare trajectory for interpolation and analysis of intersections

"""
    preptrack(flight::DataFrame) -> flight, flex, use_lon

Use the `flight` data to prepare the track for interpolation. Find the predominant
flight direction and inflection (flex) points in the flight track.

Return a tidied flight data from which duplicate entries are removed together
with the `flex` points in the x data for interpolation and a boolean `use_lon`,
which is true for longitude values used x data in the track interpolation.
"""
function preptrack!(trajectory::DataFrame)
    # calculate area covered by flight
    lp = any(trajectory.lon .≥ 0) ? maximum(filter(l -> l ≥ 0, trajectory.lon)) -
        minimum(filter(l -> l ≥ 0, trajectory.lon)) : 0
    ln = any(trajectory.lon .< 0) ? maximum(filter(l -> l < 0, trajectory.lon)) -
        minimum(filter(l -> l < 0, trajectory.lon)) : 0
    # Determine main direction of trajectory (N<>S, E<>W) and use it as x values
    # for trajectory interpolation (info stored as bool use_lon)
    use_lon = maximum(trajectory.lat) - minimum(trajectory.lat) ≤ (lp + ln) *
        cosd(stats.mean(trajectory.lat)) ? true : false
    # Adjust for duplicate entries and
    remdup!(trajectory, use_lon)
    # find flex points to cut data in segments needed for the interpolation
    flex = use_lon ? findflex(trajectory.lon) : findflex(trajectory.lat)

    return flex, use_lon
end #function preptrack


"""
    closest_points(arr::Vector{T}) where T<:AbstractFloat -> Tuple{Int,Int}

Return the indices of the elements in `arr` with the minimum value and the adjacent
next larger value.

Vector `arr` consists of distances between coinciding coordinate pairs of different tracks.
"""
function closest_points(arr::Vector{T})::Tuple{Int,Int} where T<:Real
    m1 = argmin(abs.(arr))
    m2 = if m1 == 1
        2
    elseif m1 == length(arr)
        m1 - 1
    elseif arr[m1-1] < arr[m1+1]
        m1-1
    else
        m1+1
    end
    return m1, m2
end #function closest_points


"""
    lonextrema(lon::AbstractVector{T}) where T<:AbstractFloat

Find extrema in `lon`gitude values for eastern and western hemisphere.
"""
function lonextrema(lon::AbstractVector{T}) where T<:AbstractFloat
    # Initialize extrema for eastern and western hemispheres
    emin, emax, wmin, wmax = T(Inf), T(-Inf), T(Inf), T(-Inf)
    for x in lon
        x ≥ 0 ? (emin=min(emin, x); emax=max(emax, x)) :
        (wmin=min(wmin, x); wmax=max(wmax, x))
    end
    nan(a, b) = isinf(a) ? (T(NaN), T(NaN)) : (a, b)
    (nan(emin, emax)..., nan(wmin, wmax)...)
end



"""
    withinlimits(area::NamedTuple, track, atol::Real=0.1) -> Vector{Bool}

Compares the coordinate pairs in columns `lat` and `lon` of the `DataFrame` `track`
to the `area` bounds `latmin`, `latmax`, `elonmin`, `elonmax`, `wlonmin`, and `wlonmax`
of the given `area`. Coordinates are allowed to exceed the `area` by `atol` degrees.
"""
function withinlimits(area::NamedTuple, track, atol::Real=0.1)
    if isnan(area.elonmin) || isnan(area.elonmax)
        (area.latmin - atol .≤ track.lat .≤ area.latmax + atol) .&
        (area.wlonmin - atol .≤ track.lon .≤ area.wlonmax + atol)
    elseif isnan(area.wlonmin) || isnan(area.wlonmax)
        (area.latmin - atol .≤ track.lat .≤ area.latmax + atol) .&
        (area.elonmin - atol .≤ track.lon .≤ area.elonmax + atol)
    else
        (area.latmin - atol .≤ track.lat .≤ area.latmax + atol) .&
        ((area.elonmin - atol .≤ track.lon .≤ area.elonmax + atol) .|
        (area.wlonmin - atol .≤ track.lon .≤ area.wlonmax + atol))
    end
end #function withinlimits


"""
    withinlimits(area::NamedTuple, atol::Real=0.1) -> function (track) -> Vector{Bool}

Generates a function that takes a `DataFrame` `track` with columns `lat` and `lon`
and compares the coordinate pairs in columns `lat` and `lon` to the boundaries
`latmin`, `latmax`, `elonmin`, `elonmax`, `wlonmin`, and `wlonmax` of the given
`area`. Coordinates are allowed to exceed the `area` by `atol` degrees.
"""
withinlimits(area::NamedTuple, atol::Real=0.1) = track -> withinlimits(area, track, atol)
