### Routines related to loading cloud track data

"""
    load_cloudtracks!(
        pathdict::OrderedDict{String,OrderedDict},
        paths::Vector{String},
        structname::String="filtered_trajectories",
        Float::DataType=Float32
    )

Load cloud track data from mat files in the given `paths` and store in Julia format as
`CloudTrack` structs. Mat file data can be accessed via the top-layer `structname`.
Set the floating point precision to `Float` (default: `Float32`).
The root and file name mappings for new files is updated in the `pathdict`.
"""
function load_cloudtracks!(
    pathdict::OrderedDict{String,OrderedDict},
    paths::Vector{String},
    structname::String="filtered_trajectories",
    Float::DataType=Float32
)
    # Initialise
    cloudtracks = StructArray{CloudData{Float}}(undef, 0)
    # Loop over all mat files
    ntracks = length(paths)
    prog = pm.Progress(ntracks, desc="load cloud tracks...", enabled=progress_enabled())
    for file in paths
        # Read data from mat files
        tracks = matread(file, structname, Float)
        # Store data in Julia format as Vector of CloudTrack structs
        id = Int32(length(cloudtracks))
        matsave!(cloudtracks, pathdict, tracks, id, file, Float)
        pm.next!(prog)
    end #loop over files
    pm.finish!(prog)

    return cloudtracks
end #function load_cloudtracks


"""
    matread(file::AbstractString, structname::String="cloud", Float::DataType=Float32)

Read cloud track data from a mat `file`. The saved struct has the top level `structname`.
For floats, the precision defined by `Float` is used (default: `Float32`).
"""
function matread(file::AbstractString, structname::String="cloud", Float::DataType=Float32)
    # Read data from mat file
    data = MAT.matread(file)
    # Setup named tuple with time and lat/lon data
    records = length(data[structname]["timestamp"])
    tracks = (time = Vector{Vector{DateTime}}(), lat = Vector{Vector{Float}}(), lon = Vector{Vector{Float}}())
    sizehint!(tracks.time, records)
    sizehint!(tracks.lat, records)
    sizehint!(tracks.lon, records)

    # Loop over records and convert data to Julia format
    for i = 1:records
        t = vec(DateTime.(data[structname]["timestamp"][i], "yyyymmddHHMM"))
        lat, lon = collect.(Float, eachcol(data[structname]["centrLatLon"][i]))
        push!(tracks.time, t)
        push!(tracks.lat, lat)
        push!(tracks.lon, lon)
    end
    # Return data
    return tracks
end


"""
    matsave!(
        tracks::StructArray{<:CloudData},
        pathdict::OrderedDict,
        trackdata::NamedTuple{(:time,:lat,:lon)},
        id::Int32,
        file::AbstractString,
        Float::DataType=Float32
    )

Append the vector with cloud `tracks` by timestamps `t` and coordinates `lat` and `lon` from
`trackdata` using the floating point precision set by `Float` (default: `Float32`). Pass on
`id` and `file` to the metadata and update file name and root mappings in `pathdict`.
"""
function matsave!(
    tracks::StructArray{<:CloudData},
    pathdict::OrderedDict,
    trackdata::NamedTuple{(:time,:lat,:lon)},
    id::Int32,
    file::AbstractString,
    Float::DataType=Float32
)::Nothing
    # Transform MATLAB data into Julia Format and store as CloudTrack struct in a vector
    for i = 1:length(trackdata.time)
        # Determine predominant trajectory direction, inflection points, and remove duplicate entries
        data = DataFrame(
            time = trackdata.time[i],
            lat = trackdata.lat[i],
            lon = trackdata.lon[i]
        )
        flex, use_lon = preptrack!(data)
        isempty(flex) && continue
        # Update root and file IDs in pathdict
        filename, dir = splitdir(file)
        rootid = get!(pathdict["roots"], dir, length(pathdict["roots"])+1)
        fileid = get!(pathdict["files"], filename, length(pathdict["files"])+1)
        id += Int32(1)
        push!(tracks, CloudData{Float}(data, CloudMetadata{Float}(
            data, id, flex, use_lon, rootid, fileid
        )))
    end
    return
end #function matsave!
