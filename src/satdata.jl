## Helper functions to import satellite data

## Sat set parsing

"""
    load_satdata!(
        granules::StructArray{SatData{T}},
        file::AbstractString,
        roots::OrderedDict{String,UInt16}
    )

Load satellite data from an HDF5 `file` and append it to the `granules` array after transforming
time and coordinates to the TrackMatcher format. Save new `roots` to the `roots` dictionary.
"""
function load_satdata!(
    granules::StructArray{SatData{T}},
    file::AbstractString,
    roots::OrderedDict{String,UInt16}
)::Nothing where T<:AbstractFloat
    # Open HDF5 file and read relevant datasets
    t, lat, lon = h5.h5open(file, "r") do data
        read(data, "Profile_UTC_Time")[2, :],
        read(data, "Latitude")[2, :],
        read(data, "Longitude")[2, :]
    end
    # Convert data to TrackMatcher format
    time = convert_utc.(t)
    lat, lon = convert(Vector{T}, lat), convert(Vector{T}, lon)
    # Update roots dictionary
    rootid = get!(roots, dirname(file), length(roots) + 1)
    # Construct sat data and metadata
    metadata = SatMetadata{T}(time, lat, lon, file, rootid)
    sat = SatData{T}(time, lat, lon, metadata)
    # Count successfully loaded file
    push!(granules, sat)
    return
end


"""
    init_satimport(type::SatProduct, folders::String...) -> SatProduct, Dict

Initialize satellite import by scanning the specified `folders` for HDF5 files and
categorizing them based on the satellite product `type`. Returns a dictionary containing
file information for each product type.
"""
function init_satimport(type::SatProduct, folders::Tuple{Vararg{AbstractString}})
    # Init file dictionary for each product type
    valuedict = Dict(
        "version"=>SortedSet{String}(),
        "resolution"=>SortedSet{String}(),
        "sources" => Vector{String}()
    )
    file_dict = Dict(
        unknown => deepcopy(valuedict),
        cpro => deepcopy(valuedict),
        clay => deepcopy(valuedict)
    )
    # Scan folders for satellite data files and remove duplicate input
    files = findfiles!(folders, (".h5",))
    for file in files
        add_file!(file_dict, file)
    end
    # Find and return product type with most files
    filter_files(file_dict, type)
end


"""
    add_file!(filedict::Dict, path::String)

Add the given `path` to the `filedict` under the appropriate satellite product type
determined from the file name.
"""
function add_file!(filedict::Dict, path::String)::Nothing
    regex = r"""
        ^(?:[^_]+_)*?                        # leading tokens, e.g., CAL_LID_L2_ or 1_
        (\d+(?:km|m))?                       # 1: resolution
        ([A-Za-z]+)                          # 2: product
        (?:-(?![Vv]\d)[A-Za-z][A-Za-z0-9]*)* # qualifiers, e.g., -Standard, but not -V4
        (?:[-_]?[Vv])?[-_]?                  # version marker
        (\d+(?:[-.]\d{1,2})?)?               # 3: version
        (?:_\d+)?                            # file index
        (?:\..*)?$                           # time stamp and extension
    """x
    # root, file = splitdir(file)
    matches = match(regex, basename(path))
    # Handle unknown file name format
    if isnothing(matches)
        push!(filedict[unknown]["sources"], path)
        return
    end
    # Derive product type, version, and resolution from file name
    type = isnothing(matches.captures[2]) ? nothing : Symbol(lowercase(matches.captures[2]))
    product = !isnothing(type) && type in Symbol.(instances(SatProduct)) ? eval(type) : unknown
    captures = map(x -> isnothing(x) ? nothing : String(x), matches.captures)
    # Add file information to the file dictionary
    !isnothing(captures[1]) && push!(filedict[product]["resolution"], captures[1])
    !isnothing(captures[3]) && push!(filedict[product]["version"], captures[3])
    push!(filedict[product]["sources"], path)
    return
end


"""
    create_satset(
        granules::StructArray{SatData{T}},
        product::SatProduct,
        filedict::Dict,
        roots::OrderedDict{UInt16,String},
        t0::DateTime,
        attachments
    ) -> SatSet{T} where T<:AbstractFloat

Create a `SatSet` from the provided `granules` of satellite data and the respective sat set
metadata – the satellite `product`, the file information `filedict`, root directory mapping
`roots`, start time `t0`, and any additional `attachments`. Return the final `SatSet` object.
"""
function create_satset(
    granules::StructArray{SatData{T}},
    product::SatProduct,
    filedict::Dict,
    roots::OrderedDict{UInt16,String},
    t0::DateTime,
    attachments
)::SatSet{T} where T<:AbstractFloat
    # Ensure correct order of granules
    granules = sort(granules)
    # Derive covered time span from sat data
    tend = Dates.now()
    date = if isempty(granules)
        (start=DateTime(9999), stop=DateTime(9999))
    else
        tstart = [meta.date.start for meta in granules.metadata]
        tstop = [meta.date.stop for meta in granules.metadata]
        (start=minimum(tstart), stop=maximum(tstop))
    end
    # Return SatSet
    return SatSet{T}(granules, SecondaryMetadata{T}(
        roots,
        unbox(filedict["resolution"]),
        product,
        unbox(filedict["version"]),
        date,
        tz.ZonedDateTime(tend, tz.localzone()),
        Dates.canonicalize(tend - t0),
        attachments
    ))
end


## Data processing and management helpers

"""
    Base.sort(granules::StructVector{<:SatData})

Sort the provided `granules` by their start and stop times, removing duplicates (same start and stop time).
Keeps the last occurrence of each unique time interval, which typically corresponds to the highest version.
"""
function Base.sort(granules::StructVector{<:SatData})
    # Sort granules by time and drop duplicates (same start and stop time), e.g., from copies
    # of the same data in different folders
    by(m) = (m.date.start, m.date.stop, basename(m.file), m.root, m.file)
    issorted(granules.metadata; by) || (granules = granules[sortperm(granules.metadata; by)])
    meta = granules.metadata
    keep = (reverse∘unique)(i -> meta[i].date, Iterators.reverse(eachindex(meta))) # ℹ keep last (highest version)
    if length(keep) < length(meta)
        @warn "$(length(meta) - length(keep)) duplicate granules skipped"
        # Same time but different file names point to different product versions or renamed data files
        kept = Dict(meta[i].date => basename(meta[i].file) for i in keep)
        any(i -> basename(meta[i].file) ≠ kept[meta[i].date], setdiff(eachindex(meta), keep)) &&
            @warn "duplicate granules differ in file names (different product versions?); last one kept"
        granules = granules[keep]
    end
    return granules
end


"""
    filter_files(filedict::Dict, type::SatProduct) -> SatProduct, Dict

Filter the provided `filedict` for files of the given satellite `type`. If `type` is `unknown`,
the function tries to determine the product type with the most files and returns it along with the
corresponding file information.
"""
function filter_files(filedict::Dict, type::SatProduct)::Tuple{SatProduct,Dict}
    # Auto-detect unknown product types
    if type === unknown
        prods = instances(SatProduct)[2:end]
        filecounts = [length(filedict[p]["sources"]) for p in prods]
        if all(isequal(0), filecounts)
            @warn "no valid satellite product files found"
            return unknown, Dict(
                "version"=>SortedSet{String}(),
                "resolution"=>SortedSet{String}(),
                "sources" => Vector{String}()
            )
        end
        type = prods[argmax(filecounts)]
    end
    # Warn about files of other products that will be ignored
    for t in instances(SatProduct)
        n = length(filedict[t]["sources"])
        if t ≠ type && n > 0
            @warn "$n files for $t product ignored"
        end
    end
    # Load selected type
    n = length(filedict[type]["sources"])
    if n > 0
        @info "loading $n $type satellite files"
    else
        @warn "no valid $type satellite files found"
    end
    return type, filedict[type]
end


"""
    unbox(v::Union{AbstractVector,AbstractSet})

Return the single element contained in the collection `v`, if it has exactly one element,
otherwise return the collection itself.
"""
unbox(v::Union{AbstractVector,AbstractSet}) = length(v) == 1 ? only(v) : v



## Parsing satellite metadata

"""
    parse_satmetadata(f::HDF5.File, attr::String="coremetadata") -> OrderedDict

Parse the metadata from the `HDF5.File` object `f` stored in the attribute `attr` and
return it as an `OrderedDict`.
"""
function parse_satmetadata(f::h5.File, attr::String="coremetadata")::OrderedDict
    # Read metadata from the HDF5 attribute and store in array of Strings without whitespace
    meta = h5.read_attribute(f, attr)
    lines = split(meta, '\n', keepempty=false) .|> strip
    # Init loop over metadata
    i = 1
    metadata, keys = OrderedDict(), String[]
    key, value = "", ""
    while i ≤ length(lines)
        # Get current line, skip empty exit on END
        line = lines[i]
        line == "END" && break
        # Parse key, value pairs
        data = split(line, "=", limit=2) .|> strip
        key, value = length(data) == 2 ? data : ("", data)
        if key == "GROUP"
            # Add new section to dict for groups
            push!(keys, value)
            setnested!(metadata, keys, OrderedDict())
        elseif key == "END_GROUP"
            # Close dict section at end of group
            pop!(keys)
        elseif key == "OBJECT"
            # Add new objects as sub-dict entries
            save_object(metadata, value, keys, lines, i)
        end
        i += 1
    end
    # Remove outer dict layer and return dictionary data
    length(metadata) == 1 && (metadata = first(values(metadata)))
    return metadata
end


"""
    save_object(
        metadata::OrderedDict,
        obj_value::String,
        keys::Vector{String},
        lines::Vector{String},
        i::Int
    ) -> Int

Parse and save an object data (`obj_value`) from the metadata `lines` into the nested
`metadata` `OrderedDict`. Index `i` points to the current line in `lines` and `keys` are used
to navigate the nested `metadata` dict.
"""
function save_object(
    metadata::OrderedDict,
    obj_value::AbstractString,
    keys::Vector{<:AbstractString},
    lines::Vector{<:AbstractString},
    i::Int
)::Int
    # Init loop over object
    key, value = "", ""
    last_index = i + findfirst(startswith("END_OBJECT"), lines[i+2:end])
    while key ≠ "END_OBJECT" && value ≠ obj_value
        # Set line counter and skip empty lines
        i += 1
        isempty(lines[i]) && continue
        # Process key/value pairs
        key, value = split(lines[i], "=", limit=2) .|> strip
        if key == "NUM_VAL"
            # Only parse scalar values
            len = tryparse(Int, value)
            len == 1 || return last_index
        elseif key == "CLASS"
            # Ignore class objects
            return last_index
        elseif key == "VALUE"
            # Parse value and covert to appropriate type
            value = if startswith(value, "\"")
                value = strip(value, '"')
                try
                    DateTime(strip(value, 'Z'), Dates.dateformat"y-m-dTH:M:S")
                catch
                    value
                end
            else
                v = tryparse(Int, value)
                isnothing(v) ? parse(Float64, value) : v
            end
            # Save parsed object in metadata dict
            setnested!(metadata, [keys; obj_value], value)
            return last_index
        end
    end
end


"""
    getnested(dict, keys) -> Any

Retrieve the value from the nested `dict` using the hierarchy from the `keys` vector.
"""
getnested(dict, keys) = foldl(getindex, keys; init=dict)


"""
    setnested!(dict, keys, value) -> Nothing

Set the `value` in the nested `dict` using the hierarchy from the `keys` vector.
"""
function setnested!(dict, keys, value)
    d = getnested(dict, keys[1:(end-1)])
    d[keys[end]] = value
end
