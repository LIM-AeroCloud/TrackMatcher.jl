## Types related to Intersection

"""
# struct XMetadata

Immutable struct with additional information of intersection data:

- `maxtimediff::Int`: maximum time difference in minutes allowed between
  satellite overpass and aircraft passing at intersection
- `stepwidth::T`: stepwidth (in meters, partially internally converted to degrees at equator)
  used to interpolate track data
- `Xradius::T`: radius in meters around an intersection in which further intersections
  will be removed as duplicates due to the interpolation algorithm
- `expdist::T`: threshold for the allowed minimum distance of a calculated intersection
  to the nearest measured track point
- `atol::T`: tolerance in degrees to search outside the bounding boxes of primary tracks
- `lidarrange::NamedTuple{(:top,:bottom),Tuple{Real,Real}}`: user defined level thresholds
  for top/bottom heights for which CALIPSO data is considered
- `lidarprofile::NamedTuple`: CALIPSO lidar height levels used in the current dataset
- `sattype::Symbol`: cloud layer or profile data types used for the satellite date
- `satdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}}`: date range of
  satellite data
- `altmin::T`: minimum threshold for which flight data is considered
- `flightdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}}`: date range
  of flight data
- `created::Union{DateTime,ZonedDateTime}`: time of creation of database
- `loadtime::Dates.CompoundPeriod`: time it took to find intersections and load it to the struct
- `attachments::Any`: any additional data or comments that can be attached to the database

XMetadata can be instantiated using a `Tuple` or `NamedTuple` for the `lidarrange`
"""
struct XMetadata{T} <: IntersectionSet{T}
    maxtimediff::Int
    stepwidth::T
    Xradius::T
    expdist::T
    atol::T
    lidarrange::NamedTuple{(:top,:bottom),Tuple{T,T}}
    lidarprofile::NamedTuple
    satproduct::SatProduct
    satdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}}
    altmin::T
    flightdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}}
    created::Union{DateTime,ZonedDateTime}
    loadtime::Dates.CompoundPeriod
    attachments

    #* Internal constructor with tuple for lidarrange
    function XMetadata{T}(
        maxtimediff::Int,
        stepwidth::Real,
        Xradius::Real,
        expdist::Real,
        atol::Real,
        lidarrange::Tuple{Real,Real},
        lidarprofile::NamedTuple,
        satproduct::SatProduct,
        satdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}},
        altmin::Real,
        flightdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}},
        created::Union{DateTime,ZonedDateTime},
        loadtime::Dates.CompoundPeriod,
        attachments
    ) where T
        new{T}(maxtimediff, stepwidth, Xradius, expdist, atol,
            (top=T(lidarrange[1]), bottom=T(lidarrange[2])), lidarprofile,
            satproduct, satdates, altmin, flightdates, created, loadtime, attachments)
    end #constructor 1 XMetaData

    #* Unmodified internal constructor with named tuple for lidarrange
    function XMetadata{T}(
        maxtimediff::Int,
        stepwidth::Real,
        Xradius::Real,
        expdist::Real,
        atol::Real,
        lidarrange::NamedTuple{(:top,:bottom),Tuple{T,T}},
        lidarprofile::NamedTuple,
        satproduct::SatProduct,
        satdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}},
        altmin::Real,
        flightdates::NamedTuple{(:start,:stop),Tuple{DateTime,DateTime}},
        created::Union{DateTime,ZonedDateTime},
        loadtime::Dates.CompoundPeriod,
        attachments=nothing
    ) where T
        new{T}(maxtimediff, stepwidth, Xradius, expdist, atol, lidarrange, lidarprofile,
            satproduct, satdates, altmin, flightdates, created, loadtime, attachments)
    end #constructor 2 XMetaData
end #struct XMetaData

#* Default constructor for Float32 precision
XMetadata(args...) = XMetadata{Float32}(args...)

#* Constructor for type promotion from XMetadata with different float precision
XMetadata{T}(meta::XMetadata) where T = XMetadata{T}(
    meta.maxtimediff,
    T(meta.stepwidth),
    T(meta.Xradius),
    T(meta.expdist),
    T(meta.atol),
    (top = T(meta.lidarrange.top), bottom = T(meta.lidarrange.bottom)),
    (coarse = T.(meta.lidarprofile.coarse), fine = T.(meta.lidarprofile.fine),
        i = meta.lidarprofile.i),
    meta.satproduct,
    meta.satdates,
    T(meta.altmin),
    meta.flightdates,
    meta.created,
    meta.loadtime,
    copy_for_promotion(meta.attachments)
)


"""
# struct XData{T<:AbstractFloat} <: Intersection{T}

Location, time, and atmospheric conditions of a single intersection between a primary
(flight or cloud) track and a secondary (satellite) track with fields:

- `id::String`: unique intersection identifier
- `lat::T`: latitude of intersection in degrees
- `lon::T`: longitude of intersection in degrees
- `alt::Union{Missing,T}`: altitude of intersection in meters
  (`missing` if below lidar range, `NaN` if unknown)
- `tdiff::Dates.Millisecond`: time difference between flight and satellite overpass
- `tprim::DateTime`: time of the primary track at the intersection
- `tsec::DateTime`: time of the satellite at the intersection
- `atmos_state::Enum{UInt16}`: atmospheric conditions at the intersection

The inner constructor checks for a non-empty `id` and valid ranges of `lat`, `lon`, `alt`,
`tprim`, and `tsec`. Floating point input is converted to precision `T`.
If `T` is omitted, it is derived from the type of `lat` and `lon`.

See also: [`XSet`](@ref), [`XObservation`](@ref), and [`XAccuracy`](@ref)
"""
struct XData{T<:AbstractFloat} <: Intersection{T}
    id::String
    lat::T
    lon::T
    alt::Union{Missing,T}
    tdiff::Dates.Millisecond
    tprim::DateTime
    tsec::DateTime
    atmos_state::Enum{UInt16}

    #* Internal constructor with data checks
    function XData{T}(
        id::AbstractString,
        lat::Real,
        lon::Real,
        alt::Union{Missing,Real},
        tdiff::Dates.Millisecond,
        tprim::DateTime,
        tsec::DateTime,
        atmos_state::Enum{UInt16}
    ) where T<:AbstractFloat
        isempty(id) && throw(ArgumentError("intersection id must not be empty"))
        (isfinite(lat) && isfinite(lon)) ||
            throw(ArgumentError("latitude and longitude of intersection $id must be finite"))
        checklimits(lat, -90, 90, "latitude")
        checklimits(lon, -180, 180, "longitude")
        checklimits(alt, 0, Inf, "altitude")
        checklimits(tprim, DateTime(2000), Dates.now(), "primary time")
        checklimits(tsec, DateTime(2000), Dates.now(), "secondary time")
        new{T}(id, lat, lon, ismissing(alt) ? missing : alt, tdiff, tprim, tsec, atmos_state)
    end
end

#* Constructor with type promotion
XData(id::AbstractString, lat::T1, lon::T2, args...) where {T1<:AbstractFloat, T2<:AbstractFloat} =
    XData{promote_type(T1, T2)}(id, lat, lon, args...)

#* Constructor for floating point type promotion
XData{T}(x::XData) where T<:AbstractFloat = XData{T}(
    x.id, T(x.lat), T(x.lon), x.alt, x.tdiff, x.tprim, x.tsec, x.atmos_state
)


"""
# struct XObservation{T<:AbstractFloat} <: Intersection{T}

Original track data in the vicinity of a single intersection with fields:

- `id::String`: unique intersection identifier
- `primary::PrimaryTrack{T}`: `FlightData` or `CloudData` near the intersection
- `CPro::CPro{T}`: `CPro` CALIOP profile data near the intersection
- `CLay::CLay{T}`: `CLay` CALIOP layer data near the intersection

Empty tracks/observations are stored, if the data is not saved. The inner constructor
checks for a non-empty `id` and enforces that all fields have consistent floating point
precision `T`.

See also: [`XSet`](@ref), [`XData`](@ref), and [`XAccuracy`](@ref)
"""
struct XObservation{T<:AbstractFloat} <: Intersection{T}
    id::String
    primary::PrimaryTrack{T}
    CPro::CPro{T}
    CLay::CLay{T}

    #* Internal constructor with id check
    function XObservation{T}(
        id::AbstractString,
        primary::PrimaryTrack{T},
        cpro::CPro{T},
        clay::CLay{T}
    ) where T<:AbstractFloat
        isempty(id) && throw(ArgumentError("intersection id must not be empty"))
        new{T}(id, primary, cpro, clay)
    end
end

#* Default constructor with floating point precision derived from the arguments
XObservation(
    id::AbstractString, primary::PrimaryTrack{T}, cpro::CPro{T}, clay::CLay{T}
) where T<:AbstractFloat = XObservation{T}(id, primary, cpro, clay)

#* Constructor for floating point type promotion
XObservation{T}(x::XObservation) where T<:AbstractFloat = XObservation{T}(
    x.id,
    x.primary isa FlightTrack ? FlightData{T}(x.primary) : CloudData{T}(x.primary),
    CPro{T}(x.CPro),
    CLay{T}(x.CLay)
)


"""
# struct XAccuracy{T<:AbstractFloat} <: Intersection{T}

Measures about the accuracy of the calculation of a single intersection and the quality
of the track data with fields:

- `id::String`: unique intersection identifier
- `intersection::T`: accuracy of the intersection calculation in meters
- `primdist::T`: distance of the nearest tracked primary data to the intersection in meters
- `secdist::T`: distance of the nearest tracked satellite data to the intersection in meters
- `primtime::Union{Missing,Dates.Millisecond}`: time difference between the nearest tracked
  primary data and the calculated time of the primary track at the intersection
- `sectime::Union{Missing,Dates.Millisecond}`: time difference between the nearest tracked
  satellite data and the calculated time of the satellite at the intersection

The inner constructor checks for a non-empty `id` and non-negative distances
(`NaN` marks unknown values). Floating point input is converted to precision `T`.
If `T` is omitted, it is derived from `intersection`, `primdist`, and `secdist`.

See also: [`XSet`](@ref), [`XData`](@ref), and [`XObservation`](@ref)
"""
struct XAccuracy{T<:AbstractFloat} <: Intersection{T}
    id::String
    intersection::T
    primdist::T
    secdist::T
    primtime::Union{Missing,Dates.Millisecond}
    sectime::Union{Missing,Dates.Millisecond}

    #* Internal constructor with data checks
    function XAccuracy{T}(
        id::AbstractString,
        intersection::Real,
        primdist::Real,
        secdist::Real,
        primtime::Union{Missing,Dates.Millisecond},
        sectime::Union{Missing,Dates.Millisecond}
    ) where T<:AbstractFloat
        isempty(id) && throw(ArgumentError("intersection id must not be empty"))
        checklimits(intersection, 0, Inf, "intersection accuracy")
        checklimits(primdist, 0, Inf, "primary distance")
        checklimits(secdist, 0, Inf, "secondary distance")
        new{T}(id, intersection, primdist, secdist, primtime, sectime)
    end
end

#* Default constructor with type promotion
XAccuracy(id::AbstractString, intersection::T1, primdist::T2, secdist::T3, args...) where {T1<:AbstractFloat, T2<:AbstractFloat, T3<:AbstractFloat} =
    XAccuracy{promote_type(T1, T2, T3)}(id, intersection, primdist, secdist, args...)

#* Constructor for floating point type promotion
XAccuracy{T}(x::XAccuracy) where T<:AbstractFloat = XAccuracy{T}(
    x.id, T(x.intersection), T(x.primdist), T(x.secdist), x.primtime, x.sectime
)


"""
# struct XSet{T<:AbstractFloat} <: IntersectionSet{T}

Intersection-related data with fields

- `data::StructArray{XData{T}}`
- `observations::StructArray{XObservation{T}}`
- `accuracy::StructArray{XAccuracy{T}}`
- `metadata::XMetadata{T}`

All three `StructArray`s have the same length with one row per intersection and matching
`id`s. Fields of the row types are accessed as columns, e.g., `X.data.lat`.


## data

Data related to spatial and temporal coordinates of intersections between satellite
and primary (flight or cloud) tracks and the meteorological conditions at the intersections
(see [`XData`](@ref)).

`StructArray` columns are (see [`XData`](@ref) for details):

- `id::Vector{String}`: unique intersection identifier
- `lat::Vector{T}`: latitude of intersection
- `lon::Vector{T}`: longitude of intersection
- `alt::Vector{Union{Missing,T}}`: altitude of intersection (missing if below lidar range)
- `tdiff::Vector{Dates.Millisecond}`: time difference between flight and satellite overpass
- `tprim::Vector{DateTime}`: time of aircraft at intersection
- `tsec::Vector{DateTime}`: time of satellite at intersection
- `atmos_state::Vector{Enum{UInt16}}`: atmospheric conditions at intersection


## observations

Original track data in the vicinity of the intersection (see [`XObservation`](@ref)).

`StructArray` columns are:

- `id::Vector{String}`: unique intersection identifier
- `primary::Vector{<:PrimaryTrack{T}}`: `PrimaryTrack` data in the vicinity of the intersection
- `CPro::Vector{CPro{T}}`: `CPro` CALIOP profile data in the vicinity of the intersection
- `CLay::Vector{CLay{T}}`: `CLay` CALIOP layer data in the vicinity of the intersection


## accuracy

Measures about the accuracy of the intersection calculations and the quality of the track data
(see [`XAccuracy`](@ref)).

`StructArray` columns are:

- `id::Vector{String}`: unique intersection identifier
- `intersection::Vector{T}`: accuracy of the intersection calculation in meters
- `primdist::Vector{T}`: distance of nearest tracked primary data
  to calculated intersection in meters
- `secdist::Vector{T}`: distance of nearest tracked sat data
  to calculated intersection in meters
- `primtime::Vector{Dates.Millisecond}`: time difference between measurement
  of nearest tracked flight data and calculated time of aircraft at intersection
- `sectime::Vector{Dates.Millisecond}`: time difference between measurement
  of nearest tracked sat data and calculated time of satellite at intersection


# Instantiation

    XSet{T}(
        tracks::PrimarySet,
        sat::SatSet,
        savesecondsattype::Bool=false;
        maxtimediff::Int=30,
        primspan::Int=0,
        secspan::Int=15,
        lidarrange::Tuple{Real,Real}=(15_000,-Inf),
        stepwidth::Real=0.01,
        Xradius::Real=20_000,
        expdist::Real=Inf,
        atol::Real=0.1,
        saveobs::Bool=true,
        attachments=nothing
    ) where T

Construct `XSet` from the preloaded `PrimarySet` and `SatSet` with the option
to save the other satellite data type not used in `sat` (either `CLay` or `CPro`),
when `savesecondsattype` is set to `true`. Folder structure and file names must
be identical only with `CLay`/`CPro` interchanged for this option to work.

The following parameters can be set to influence intersection calculations or
data saved to the struct:

- `maxtimediff::Int=30`: maximum time difference allowed between aircraft passage
  and satellite overpass at intersection
- `primspan::Int=0`: Number of additional data points of original track data
  saved in the vicinity of the intersection and stored in `XSet.observations.primary`
- `secspan::Int=15`: Number of additional data points of original track data
  saved in the vicinity of the intersection and stored in `XSet.observations.CPro`
  and `XSet.observations.CLay`
- `lidarrange::Tuple{Real,Real}=(15_000,-Inf)`: lidar measurements saved for column heights
  between `(max, min)` (set to `Inf`/`-Inf` to store all values up to top/bottom)
- `stepwidth::Real=1000`: step width of interpolation in flight and sat tracks
  in meters (partially internally converted to degrees at equator)
- `expdist::Real=Inf`: threshold for maximum distant to nearest measured track point;
  if intersection is above threshold, it will be ignored
- `Xradius::Real=20_000`: radius in meters within which multiple finds of an
  intersection are disregarded and only the most accurate is counted
- `atol::Real=0.1`: absolute tolerance in degrees to consider satellite track points outside
  the bounding box of the primary track for intersection calculations
- `attachments=nothing`: any data or attachments attached to the metadata

If `T<:AbstractFloat` is omitted, the precision is promoted from `tracks` and `sat`.
Use `IntersectionSet` as an alias constructor.

Or construct `XSet` by directly handing over the different `StructArray`s together with the metadata:

    function XSet{T}(
        data::StructArray{XData{T}},
        observations::StructArray{XObservation{T}},
        accuracy::StructArray{XAccuracy{T}},
        metadata::XMetadata{T}
    ) -> XSet{T}

The inner constructor checks that all arrays have the same length and identical,
unique `id`s.
"""
struct XSet{T<:AbstractFloat} <: IntersectionSet{T}
    data::StructArray{XData{T}}
    observations::StructArray{XObservation{T}}
    accuracy::StructArray{XAccuracy{T}}
    metadata::XMetadata{T}

    #* Internal constructor with data checks
    function XSet{T}(
        data::StructArray{XData{T}},
        observations::StructArray{XObservation{T}},
        accuracy::StructArray{XAccuracy{T}},
        metadata::XMetadata{T}
    ) where T<:AbstractFloat
        length(data) == length(observations) == length(accuracy) ||
            throw(DimensionMismatch("XSet data, observations, and accuracy must have equal length"))
        data.id == observations.id == accuracy.id ||
            throw(ArgumentError("XSet data, observations, and accuracy must have identical ids"))
        allunique(data.id) || throw(ArgumentError("XSet intersection ids must be unique"))
        new{T}(data, observations, accuracy, metadata)
    end
end

#* Constructor from plain vectors of rows
XSet{T}(
    data::AbstractVector{XData{T}},
    observations::AbstractVector{XObservation{T}},
    accuracy::AbstractVector{XAccuracy{T}},
    metadata::XMetadata{T}
) where T<:AbstractFloat = XSet{T}(
    StructArray(data), StructArray(observations), StructArray(accuracy), metadata
)

#* Constructor for empty XSet
XSet{T}(metadata::XMetadata{T}) where T<:AbstractFloat = XSet{T}(
    StructArray{XData{T}}(undef, 0),
    StructArray{XObservation{T}}(undef, 0),
    StructArray{XAccuracy{T}}(undef, 0),
    metadata
)


#* Main constructor with some automated calculations of the flight intersection data.
function XSet{T}(
    tracks::PrimarySet{T1},
    sat::SatSet{T2},
    savesecondsattype::Bool=false;
    maxtimediff::Int=30,
    primspan::Int=0,
    secspan::Int=15,
    lidarrange::Tuple{Real,Real}=(15_000,-Inf),
    stepwidth::Real=0.01,
    Xradius::Real=20_000,
    expdist::Real=Inf,
    atol::Real=0.1,
    saveobs::Bool=true,
    attachments=nothing
) where {T<:AbstractFloat, T1, T2}
    # Initialise StructArrays with Intersection data and monitor start time
    tstart = Dates.now()
    maxtdiff = Dates.Minute(maxtimediff)
    Xdata = StructArray{XData{T}}(undef, 0)
    observations = StructArray{XObservation{T}}(undef, 0)
    accuracy = StructArray{XAccuracy{T}}(undef, 0)
    # Check input types and promote to correct precision
    T1 == T || (tracks = PrimarySet{T}(tracks))
    T2 == T || (sat = SatSet{T}(sat))
    # Combine all flight datasets and find intersections
    trackdata = tracks isa FlightSet ?
        vcat(getfield.(Ref(tracks), propertynames(tracks)[1:end-1])...) : tracks.tracks
    # Get lidar altitude levels
    lidarprofile = get_lidarheights(lidarrange, T)
    # Loop over data from different datasets and interpolate track data and time, throw error on failure
    prog = pm.Progress(length(trackdata), desc = "find intersections...", enabled=progress_enabled())
    for (i, track) in enumerate(trackdata)
        # Get dataset source and ID
        dataset = track isa FlightTrack ? trackdata[i].metadata.source : "C"
        id = trackdata[i].metadata.id
        try
            # Find sat tracks in the vicinity of flight tracks, where intersections are possible
            overlap, isat = findoverlap(track, sat, maxtdiff, atol)
            if isempty(overlap)
                pm.next!(prog, showvalues = [(:hits, length(Xdata.id)),
                    (:featured, count(s -> s ≠ invalid && s ≠ no_signal && s ≠ clear, Xdata.atmos_state))])
                continue
            end
            # Interpolate trajectories with PCHIP method
            primtracks = interpolate_trackdata(track)
            sectracks = interpolate_satdata(overlap, isat, trackdata[i].metadata.use_lon)
            # Calculate intersections and store data and metadata in StructArrays
            currdata, currobs, curraccuracy = find_intersections(track, primtracks,
                tracks.metadata.altmin, sat, sectracks, dataset, id, maxtdiff,
                stepwidth, Xradius, lidarprofile, lidarrange, primspan, secspan,
                expdist, saveobs, savesecondsattype, T)
            append!(Xdata, currdata); append!(observations, currobs)
            append!(accuracy, curraccuracy)
        catch err
            @debug "primary track ID: $id" exception=(err, catch_backtrace())
            # Issue warning on failure of interpolating track or time data
            @warn("Track data and/or time could not be interpolated. Data ignored.",
                dataset, id)
        end
        # Monitor progress for progress bar
        pm.next!(prog, showvalues = [(:hits, length(Xdata.id)),
            (:featured, count(s -> s ≠ invalid && s ≠ no_signal && s ≠ clear, Xdata.atmos_state))])
    end #loop over flights
    pm.finish!(prog)
    # Calculate load time
    tend = Dates.now()
    tc = tz.ZonedDateTime(tend, tz.localzone())
    loadtime = Dates.canonicalize(tend - tstart)
    # Return Intersections after completion
    @info string("Intersection data ($(length(Xdata)) matches) loaded in ",
        "$(join(loadtime.periods[1:min(2,length(loadtime.periods))], ", ")) to",
        "\n▪ data\n▪ observations\n▪ accuracy\n▪ metadata")
    XSet{T}(Xdata, observations, accuracy, XMetadata{T}(maxtimediff, stepwidth, Xradius,
        expdist, atol, lidarrange, lidarprofile, sat.metadata.product, sat.metadata.date,
        tracks.metadata.altmin, tracks.metadata.date, tc, loadtime, attachments))
end #constructor 2 XSet

#* Constructor for type promotion from XSet with different float precision
XSet{T}(X::XSet) where T<:AbstractFloat = XSet{T}(
    XData{T}.(X.data),
    XObservation{T}.(X.observations),
    XAccuracy{T}.(X.accuracy),
    XMetadata{T}(X.metadata)
)

#* Constructor for type promtion with different precisions for primary and secondary data
function XSet(
    tracks::PrimarySet{T1},
    sat::SatSet{T2},
    savesecondsattype::Bool=false;
    kwargs...
) where {T1, T2}
    T = promote_type(T1, T2)
    tracks isa PrimarySet{T} || (tracks = PrimarySet{T}(tracks))
    sat isa SatSet{T} || (sat = SatSet{T}(sat))
    XSet{T}(tracks, sat, savesecondsattype; kwargs...)
end

#* Alias constructors for `XSet{T}`
IntersectionSet(args...; kwargs...) = XSet(args...; kwargs...)
IntersectionSet{T}(args...; kwargs...) where T = XSet{T}(args...; kwargs...)



## Overall combined data for one-step data loading and intersection calculation

"""
# struct MeasuredData

Store all relevant primary and secondary track data depending on the primary source to fields:

- `flight::Union{Nothing,FlightSet{T}}`
- `cloud::Union{Nothing,CloudSet{T}}`
- `sat::Union{Nothing,SatData{T}}`

# Instantiate

Construct `MeasuredData` from the individual fields or use a modified constructor to load
all necessary data from the file names given in a vector of pairs with the following
`String` keywords for the different databases:

- `"volpe"`: VOLPE AEDT database
- `"flightaware"`: FlightAware commercial data
- `"webdata"`: FlightAware web content
- `"cloudtracks"`: cloud track data
- `"sat"`: CALIPSO satellite track data

Furthermore, the keyword arguments for `FlightSet`, `CloudSet`, and `SatSet` are passed on.

- `satproduct::SatProduct=unknown`,
- `altmin::Real=5000`
- `delim::Union{Nothing,Char,String}=nothing`
- `attachments::Vector{<:Pair{String,<:Any}}=Pair{String,Any}[]`

For attachments, a vector of pairs is used again to differentiate
between the different datasets:

- `"flights"`: flight data (all sources within `FlightSet`)
- `"clouds"`: cloud track data
- `"sat"`: CALIPSO satellite data
- `"Xflight"`: calculated intersections using flight data as primary source
- `"Xcloud"`: calculated intersections using cloud data as primary source
"""
struct MeasuredData{T} <: MeasuredSet{T}
    flight::Union{Nothing,FlightSet{T}}
    cloud::Union{Nothing,CloudSet{T}}
    sat::Union{Nothing,SatSet{T}}
end

#* Main constructor for `MeasuredData`
function MeasuredData{T}(
    folders::Vector{<:Pair{String,<:Any}};
    satproduct::SatProduct=unknown,
    altmin::Real=5000,
    delim::Union{Nothing,Char,String}=nothing,
    attachments::Vector{<:Pair{String,<:Any}}=Pair{String,Any}[]
) where T
    # Process function arguments that need to be distributed to several structs
    folders = init_dict(folders, String[])
    attachments = init_dict(attachments, nothing)

    # Load data
    flights = FlightSet{T}(;
        volpe = folders["volpe"],
        flightaware = folders["flightaware"],
        webdata = folders["webdata"],
        altmin, delim, attachments=attachments["flights"]
    )
    @debug trim_vec!.([flights.volpe, flights.flightaware, flights.webdata], 300)
    clouds = CloudSet{T}(folders["cloudtracks"]...; attachments = attachments["clouds"])
    sat = SatSet{T}(
        folders["sat"]...;
        type = satproduct,
        attachments = attachments["sat"]
    )
    # Instantiate
    MeasuredData{T}(flights, clouds, sat)
end # modified constructor for MeasuredData

#* Default constructor for `MeasuredData` with single floating point precision
MeasuredData(args...; kwargs...) = MeasuredData{Float32}(args...; kwargs...)

#* Constructor for type promotion from `MeasuredData` with different float precision
MeasuredData{T}(data::MeasuredData) where T = MeasuredData{T}(
    FlightSet{T}(data.flight),
    CloudSet{T}(data.cloud),
    SatSet{T}(data.sat)
)

#* Alias constructors for `MeasuredData{T}`
MeasuredSet{T}(args...; kwargs...) where T = MeasuredData{T}(args...; kwargs...)
MeasuredSet(args...; kwargs...) = MeasuredSet{Float32}(args...; kwargs...)


"""
# struct Data

Store all relevant primary and secondary track data and calculated intersections
depending on the primary source to fields:

- `trackdata::MeasuredData{T}`
- `intersection::NamedTuple{(:flight,:cloud), Tuple{XSet{T},XSet{T}}}`

# Instantiate

Construct `Data` from the individual fields or use a modified constructor to load
all necessary data from the file names given in a vector of pairs with the following
`String` keywords for the different databases:

- `"volpe"`: VOLPE AEDT database
- `"flightaware"`: FlightAware commercial data
- `"webdata"`: FlightAware web content
- `"cloudtracks"`: cloud track data
- `"sat"`: CALIPSO satellite track data

Furthermore, the keyword arguments for `FlightSet`, `CloudSet`, `SatSet`, and
`XSet` are passed on.

- `savesecondsattype::Bool=false`
- `satproduct::SatProduct=unknown`,
- `altmin::Real=5000`
- `delim::Union{Nothing,Char,String}=nothing`
- `maxtimediff::Int=30`
- `primspan::Int=0`
- `secspan::Int=15`
- `lidarrange::Tuple{Real,Real}=(15_000,-Inf)`
- `stepwidth::Real=0.01`
- `Xradius::Real=20_000`
- `expdist::Real=Inf`
- `attachments::Vector{<:Pair{String,<:Any}}=Pair{String,Any}[]`

For attachments, a vector of pairs is used again to differentiate
between the different datasets:

- `"flight"`: flight data (all sources within `FlightSet`)
- `"cloud"`: cloud track data
- `"sat"`: CALIPSO satellite data
- `"Xflight"`: calculated intersections using flight data as primary source
- `"Xcloud"`: calculated intersections using cloud data as primary source
"""
struct Data{T} <: DataSet{T}
    trackdata::MeasuredData{T}
    intersection::NamedTuple{(:flight,:cloud), Tuple{XSet{T},XSet{T}}}
end# unmodified constructor for Data

#* Main constructor for `Data` with auto loading and intersection calculation from file names
function Data{T}(
    folders::Vector{<:Pair{String,<:Any}},
    savesecondsattype::Bool=false;
    satproduct::SatProduct=unknown,
    altmin::Real=5000,
    delim::Union{Nothing,Char,String}=nothing,
    maxtimediff::Int=30,
    primspan::Int=0,
    secspan::Int=15,
    lidarrange::Tuple{Real,Real}=(15_000,-Inf),
    stepwidth::Real=0.01,
    Xradius::Real=20_000,
    expdist::Real=Inf,
    atol::Real=0.1,
    saveobs::Bool=true,
    attachments::Vector{<:Pair{String,<:Any}}=Pair{String,Any}[]
) where T

    # Load data
    tracks = MeasuredSet{T}(folders; satproduct, altmin, delim, attachments)

    # Process function arguments that need to be distributed to several structs
    folders = init_dict(folders, String[])
    attachments = init_dict(attachments, nothing)

    # Calculate Intersections
    intersections = (
    flight=XSet{T}(
        tracks.flight, tracks.sat, savesecondsattype;
        maxtimediff, primspan, secspan, lidarrange,
        stepwidth, Xradius, expdist, atol, saveobs,
        attachments = attachments["Xflight"]
    ),
    cloud = XSet{T}(
        tracks.cloud, tracks.sat, savesecondsattype;
        maxtimediff, primspan, secspan, lidarrange,
        stepwidth, Xradius, expdist, atol, saveobs,
        attachments = attachments["Xcloud"]
    ))

    # Instantiate
    Data{T}(tracks, intersections)
end

#* Default constructor for `Data` with single floating point precision
Data(args...; kwargs...) = Data{Float32}(args...; kwargs...)

#* Constructor for type promotion from `Data` with different float precision
Data{T}(data::Data) where T = Data{T}(
    MeasuredSet{T}(data.trackdata),
    (flight = IntersectionSet{T}(data.intersection.flight),
        cloud = IntersectionSet{T}(data.intersection.cloud))
)

#* Alias constructors for `Data{T}`
DataSet{T}(args...; kwargs...) where T = Data{T}(args...; kwargs...)
DataSet(args...; kwargs...) = DataSet{Float32}(args...; kwargs...)
