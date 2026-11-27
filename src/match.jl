### functions related to track-matching/finding intersections

"""
    find_intersections(
        track::PrimaryTrack,
        primtracks::Vector,
        altmin::Real,
        sat::SatSet,
        sectracks::Vector,
        dataset::AbstractString,
        trackID::Union{Missing,Int,AbstractString},
        maxtimediff::Int,
        stepwidth::Real,
        Xradius::Real,
        lidarprofile::NamedTuple,
        lidarrange::Tuple{Real,Real},
        primspan::Int,
        secspan::Int,
        expdist::Real,
        savedir::Union{String,Bool},
        savesecondsattype::Bool,
        Float::DataType=Float32
    ) -> Tuple{DataFrame,DataFrame,DataFrame}

Using the interpolated flight or cloud `primtracks` and satellite `sectracks`,
add new spatial and temporal coordinates of all intersections of the current primary
track with the satellite secondary track to `Xdata`, if the overpass of the aircraft/cloud
and the satellite at the intersection is within `maxtimediff` minutes and above `altmin`
 in meters.
Additionally, save the measured flight/cloud `track` and `sat` track data near the intersection
(±`primspan`/±`secspan` datapoints of the intersection) in a `observations` DataFrame
and information about the `accuracy` in another DataFrame.

When `savesecondsattype` is set to `true`, the additional satellite data type not
used to derive the intersections from the `SatData` is stored as well in `Intersection`.
Satellite column data is stored over the `lidarrange` as defined by the `lidarprofile`.

The algorithm finds intersections, by finding roots of a distance function
`d(x) = primtrack(x) - sectrack(x)` with the `IntervalRootFinding` package.
Therefore, flight/cloud `primtracks` and satellite `sectracks` are interpolated
using the defined `stepwidth`. For duplicate intersection finds within an `Xradius`,
only the one with the highest accuracy (lowest `accuracy.intersection`) is saved
unless the distance to the nearest measured track point exceeds the maximum
`expdist` threshold of either track.

All floating point numbers are saved with single precision unless otherwise
specified by `Float`. The `dataset` and `trackID` identifiers are used for
the identification of associated data in the different dataframes of `Intersection`
and as flags in error messages.
"""
function find_intersections(
    track::PrimaryTrack,
    primtracks::Vector,
    altmin::Real,
    sat::SatSet,
    sectracks::Vector,
    dataset::AbstractString,
    track_id::Union{Missing,Int32,AbstractString},
    maxtimediff::Int,
    stepwidth::Real,
    Xradius::Real,
    lidarprofile::NamedTuple,
    lidarrange::Tuple{Real,Real},
    primspan::Int,
    secspan::Int,
    expdist::Real,
    savedir::Union{String,Bool},
    savesecondsattype::Bool,
    Float::DataType=Float32
)
    # Initialise DataFrames for current flight
    Xdata = DataFrame(id=String[], lat=Float[], lon=Float[],
        alt=Union{Missing,Float}[], tdiff=Dates.CompoundPeriod[], tprim = DateTime[],
        tsec = DateTime[], atmos_state = Enum{UInt16}[])
    observations = DataFrame(id=String[], primary=PrimaryTrack[], CPro=CPro[], CLay=CLay[])
    accuracy = DataFrame(id=String[], intersection=Float[], primdist=Float[],
        secdist=Float[], primtime=Dates.CompoundPeriod[], sectime=Dates.CompoundPeriod[])
    counter = 1 # for intersections within the same flight used in the id

     # Loop over sat and flight tracks
    for st in sectracks, (n, pt) in enumerate(primtracks)
        # Continue only for sufficient overlap between flight/sat data
        pt.min < st.max && pt.max > st.min || continue
        # Find intersection coordinates
        Xp, Xs = findXcoords(pt, st, stepwidth, track.metadata.use_lon, Float)
        for i = 1:length(Xp)
        # Get precision of Intersection
        dx = dist.haversine(Xp[i], Xs[i], earthradius(Xp[i][1])) |> Float
        # Determine time difference between aircraf/satellite at intersection
        # Use only the current flight segment for the time interpolation
        # from the flex data in the flight metadata, which coincides with the flighttracks
        # For each flight segment between flex points, one interpolated flight-track exists
        tmf = interpolate_time(track, Xp[i], n)
        tms, obsindex = interpolate_time(sat, st.timeindex, Xs[i])
        dt = Dates.canonicalize(Dates.CompoundPeriod(tms-tmf))
        # Skip intersections that exceed allowed time difference
        abs(tmf - tms) < Dates.Minute(maxtimediff) || continue
        # Add intersection and nearby measurements
        id = string(dataset,-,track_id,-,counter)
        counter = track isa FlightTrack ?
            add_intersections!(Xdata, observations, accuracy, track, sat, Xp[i], Xs[i],
            obsindex, counter, id, dx, dt, tmf, tms, primspan, secspan, altmin, track_id,
            Xradius, expdist, lidarprofile, lidarrange, savedir, savesecondsattype) :
            add_intersections!(Xdata, observations, accuracy, sat, Xp[i], Xs[i],
            obsindex, counter, id, dx, dt, tmf, tms, secspan, altmin, track_id,
            Xradius, expdist, lidarprofile, lidarrange, savedir, savesecondsattype)
        end #loop over intersections of current flight
    end #loop over flight and sat tracks
    # Return intersection data of current flight
    return Xdata, observations, accuracy
end #function find_intersections


"""
    function findoverlap(
        primtrack::PrimaryTrack,
        sectrack::SatSet,
        maxtimediff::Int,
        atol::Real=0.1
    ) -> Tuple{Vector{Vector{DataFrame}},UnitRange{Int}}

Find all track segments in `sectrack` that are within the time frame ± `maxtimediff` of the
`primtrack` and within the spatial bounding box of `primtrack` and an absolute tolerance `atol`.
"""
function findoverlap(
    primtrack::PrimaryTrack,
    sectrack::SatSet,
    maxtimediff::Int,
    atol::Real=0.1
)
    # Without satellite granules, there is nothing to overlap
    if isempty(sectrack.granules)
        @warn "no sufficient satellite data for primary track $(primtrack.metadata.id)"
        return DataFrame[], 0:-1
    end
    # Get granule start and stop times from satellite metadata
    tdiff = Dates.Minute(maxtimediff)
    secdata = StructArray((
            start = granule.date.start,
            stop = granule.date.stop,
            inarea = !(granule.area.elonmin - atol > primtrack.metadata.area.elonmax ||
                granule.area.elonmax + atol < primtrack.metadata.area.elonmin ||
                granule.area.wlonmin - atol > primtrack.metadata.area.wlonmax ||
                granule.area.wlonmax + atol < primtrack.metadata.area.wlonmin)
        ) for granule in sectrack.granules.metadata
    )
    # TODO: Add unit test for findoverlap considering maxtimediff
    # Skip granules that do not overlap with the primary track time frame
    if primtrack.metadata.date.stop < secdata.start[begin] - tdiff ||
        primtrack.metadata.date.start > secdata.stop[end] + tdiff
        @warn "no overlapping primary and secondary track data for primary track $(primtrack.metadata.id)"
        return DataFrame[], 0:-1
    end
    # Select granules within flight time frame ± tolerance
    t1 = findlast(primtrack.metadata.date.start - tdiff .≥ secdata.start)
    t2 = findfirst(primtrack.metadata.date.stop + tdiff .≤ secdata.stop)
    isnothing(t1) && (t1 = 1)
    isnothing(t2) && (t2 = length(sectrack.granules))
    # Ensure t1 is less than or equal to t2
    t1 > t2 && ((t1, t2) = (t2, t1))
    # Filter granules without an overlapping area
    segments = StructArray((time = granule.time, lat = granule.lat, lon = granule.lon)
                           for granule in sectrack.granules[t1:t2][secdata.inarea[t1:t2]])
    # filter granules for segments within a bounding box of the flight track
    segments = map(segments) do seg
        mask = withinlimits(primtrack.metadata.area, atol)(seg)
        (time=seg.time[mask], lat=seg.lat[mask], lon=seg.lon[mask])
    end |> s -> filter(s -> length(s.time) > 1, s)
    # Return the segments and the range of granules considered
    return segments, t1:t2
end #function findoverlap


"""
    interpolate_trackdata(track::PrimaryTrack)

Using the `track` data, construct a PCHIP polynomial and return it together with
the x data range (`min`/`max` values).
"""
function interpolate_trackdata(track::PrimaryTrack)

    # Define x and y data based on use_lon
    x, y = track.metadata.use_lon ?
        (track.lon, track.lat) : (track.lat, track.lon)
    # Interpolate tracks and times for all segments
    idata = []
    for f in track.metadata.flex
        # Interpolate track data with PCHIP
        pf = pchip(x[f.range],y[f.range])
        # Save the interpolating polynomial to a vector
        first(x[f.range]) < last(x[f.range]) ?
        push!(idata, (track = interpolate(pf), min = first(x[f.range]), max = last(x[f.range]))) :
        push!(idata, (track = interpolate(pf), min = last(x[f.range]), max = first(x[f.range])))
    end

    # Return the interplated data
    return idata
end #function interpolate_trackdata


"""
    interpolate_satdata(
        trackdata::StructVector{<:NamedTuple{(:time,:lat,:lon),<:Tuple{Vector{DateTime},Vector{<:AbstractFloat},Vector{<:AbstractFloat}}}},
        isat::UnitRange{Int},
        use_lon::Bool
    ) -> Vector{Any}

Interpolate `trackdata` with a PCHIP polynomial and define the range of the x data
(`min`/`max` values). X data is defined by the prevailing flight direction from the
`use_lon` flag. Save the time index `isat` of the satellite track for later retrieval
of the observation data.
"""
function interpolate_satdata(
    trackdata::StructVector{<:NamedTuple{(:time,:lat,:lon),<:Tuple{Vector{DateTime},Vector{<:AbstractFloat},Vector{<:AbstractFloat}}}},
    isat::UnitRange{Int},
    use_lon::Bool
)
    # Define x and y data based on use_lon
    x, y = use_lon ? (:lon, :lat) : (:lat, :lon)

    # Interpolate satellite tracks and flight times for all segments of interest
    idata = []
    # Loop over satellite data
    for segment in trackdata
        xdata, ydata = getproperty(segment, x), getproperty(segment, y)
        # Split track in segments with monotonic x data
        seg = findall((xdata[1:end-2] .< xdata[2:end-1] .> xdata[3:end]) .|
            (xdata[1:end-2] .> xdata[2:end-1] .< xdata[3:end])) .+ 1
        pushfirst!(seg, 1); push!(seg, length(xdata))
        # Interpolate track segments with PCHIP and save all interpolated segments together with min/max
        for i = 2:length(seg)
            xseg, yseg = xdata[seg[i-1]:seg[i]], ydata[seg[i-1]:seg[i]]
            ps = pchip(xseg, yseg)
            x0, x1 = xseg[1] < xseg[end] ? (xseg[1], xseg[end]) : (xseg[end], xseg[1])
            push!(idata, (track = interpolate(ps), min = x0, max = x1, timeindex = isat))
        end
    end #loop over sat ranges

    # Return a vector with interpolation functions for each dataset
    return idata
end #function interpolate_satdata


"""
    pchip_difference_callbacks(xdata::Vector{Float64}, ydata::Vector{Float64})

Construct a PCHIP interpolant for sampled difference data and return callbacks for
evaluating the difference and its derivative at scalar points and intervals.

The wrapper function is needed for clarity of the source code and to provide a consistent
interface for testing.
"""
function pchip_difference_callbacks(xdata::Vector{Float64}, ydata::Vector{Float64})
    pc = pchip(xdata, ydata)

    #=
    Compute the derivative of the PCHIP polynomial piece `i` at the point `x`
    p(u) = au^3 + bu^2 + cu + d, where u = x - xdata[i].
    Its derivative is used by the root contractor to narrow root candidates.
    =#
    function pchip_derivative(i::Int, x::Real)
        a, b, c = pc.coeffs[i, 1:3]
        u = x - xdata[i]
        return 3a*u^2 + 2b*u + c
    end

    #=
    Compute the interval enclosure of the derivative of the PCHIP polynomial over the interval `x`.
    This is used to conservatively estimate the range of the derivative of the difference function `d'(x)`.
    Test for all potential extrema within the interval to ensure no roots are missed.
    =#
    function coorddist_derivative(x::intar.Interval)::intar.Interval{Float64}
        xlo, xhi = intar.inf(x), intar.sup(x)
        first_segment = clamp(searchsortedlast(xdata, xlo), 1, length(xdata) - 1)
        last_segment = clamp(searchsortedlast(xdata, xhi), 1, length(xdata) - 1)
        values = Float64[]
        for i in first_segment:last_segment
            lo, hi = max(xlo, xdata[i]), min(xhi, xdata[i+1])
            push!(values, pchip_derivative(i, lo), pchip_derivative(i, hi))
            a, b = pc.coeffs[i, 1:2]
            iszero(a) && continue
            extremum = -b / (3a) + xdata[i]
            lo ≤ extremum ≤ hi && push!(values, pchip_derivative(i, extremum))
        end
        return minimum(values) .. maximum(values)
    end

    # Scalar derivative required when the contractor evaluates a midpoint.
    function coorddist_derivative(x::Real)::Float64
        i = clamp(searchsortedlast(xdata, x), 1, length(xdata) - 1)
        return pchip_derivative(i, x)
    end

    #=
    Compute the interval enclosure of the PCHIP polynomial over the interval `x`.
    This is used to conservatively estimate the range of the difference function `d(x)`.
    Test for all potential extrema within the interval to ensure no roots are missed.
    =#
    function coorddist(x::intar.Interval)::intar.Interval{Float64}
        xlo, xhi = intar.inf(x), intar.sup(x)
        first_segment = clamp(searchsortedlast(xdata, xlo), 1, length(xdata) - 1)
        last_segment = clamp(searchsortedlast(xdata, xhi), 1, length(xdata) - 1)
        values = Float64[]
        for i in first_segment:last_segment
            lo, hi = max(xlo, xdata[i]), min(xhi, xdata[i + 1])
            push!(values, interpolate(pc, lo), interpolate(pc, hi))
            a, b, c = pc.coeffs[i, 1:3]
            discriminant = b^2 - 3a * c
            extrema = iszero(a) ? (iszero(b) ? () : (-c / (2b),)) :
                discriminant < 0 ? () : ((-b - sqrt(discriminant)) / (3a),
                    (-b + sqrt(discriminant)) / (3a))
            for u in extrema
                lo - xdata[i] ≤ u ≤ hi - xdata[i] && push!(values, interpolate(pc, xdata[i] + u))
            end
        end
        return minimum(values) .. maximum(values)
    end

    # Evaluate the PCHIP difference at a scalar point.
    coorddist(x::Real)::Float64 = interpolate(pc, x)

    return coorddist, coorddist_derivative
end


"""
    function findXcoords(
        track::NamedTuple,
        sat::NamedTuple,
        stepwidth::Real,
        use_lon::Bool,
        Float::DataType=Float32
    ) -> Xp::, Xs::Tuple{Float,Float}[]

From the interpolated primary `track` and `sat` track (PCHIP polynomial), construct
a function `track - sat` using the PCHIP method on interpolated data points constructed
from both PCHIP polynomials in the common track range with the defined `stepwidth`.
X data is defined by the flag `use_lon` (true for longitude as x data) depending on
the prevailing primary track direction.

Find all intersections between both tracks by finding all roots in the defined
function using the `IntervalRootFinding` package. The root solver evaluates the
function both at scalar points and over intervals. For an interval spanning one
or more PCHIP pieces, the function and its derivative are conservatively
enclosed by evaluating each covered piece at its endpoints and internal extrema.
This prevents the solver from discarding an interval that contains an
intersection between its outer endpoints.

Floating point numbers are of the precision set by `Float`, by default `Float32`.
"""
function findXcoords(
    track::NamedTuple,
    sat::NamedTuple,
    stepwidth::Real,
    use_lon::Bool,
    Float::DataType=Float32
)
    # Define common interpolated x and y data
    xstart, xend = max(track.min, sat.min), min(track.max, sat.max)
    xdata = xstart < xend ? collect(Float, xstart:stepwidth:xend) : collect(Float, xend:stepwidth:xstart)
    ydata = track.track(xdata) .- sat.track(xdata)

    length(xdata) > 1 || return Tuple{Float,Float}[], Tuple{Float,Float}[]

    # Use double precision for intersection finding
    xdata, ydata = Float64.(xdata), Float64.(ydata)
    coorddist, coorddist_derivative = pchip_difference_callbacks(xdata, ydata)

    # Find all zeroes of d(x); the exact scalar and conservative interval methods
    # let IntervalRootFinding contract candidates without excluding true roots.
    roots = root.roots(coorddist, xdata[1] .. xdata[end], derivative=coorddist_derivative,
        infer_root_type=false)
    X = Float.([intar.mid(r.region) for r in roots])

    # Return Vector with coordinate pairs
    Xp, Xs = Tuple{Float,Float}[], Tuple{Float,Float}[]
    for x in X
        isnan(x) && continue
        if use_lon
            push!(Xp, (track.track(x), x))
            push!(Xs, (sat.track(x), x))
        else
            push!(Xp, (x, track.track(x)))
            push!(Xs, (x, sat.track(x)))
        end
    end

    return Xp, Xs
end #function findXcoords
