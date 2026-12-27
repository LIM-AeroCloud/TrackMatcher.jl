### Helper functions for type, format and unit conversions

## Type conversions

"""
    copy_for_promotion(x)

Create a distinct copy of mutable state so promotion constructors do not share
containers with the original object.
"""
copy_for_promotion(x) = x
copy_for_promotion(x::AbstractDict) = deepcopy(x)
copy_for_promotion(x::NamedTuple) = map(copy_for_promotion, x)
copy_for_promotion(x::Tuple) = map(copy_for_promotion, x)
copy_for_promotion(x::AbstractArray{<:AbstractArray}) = [copy_for_promotion(v) for v in x]
copy_for_promotion(x::AbstractArray) = copy(x)
copy_for_promotion(x::AbstractSet) = copy(x)

"""
    cast_missing(::Type{T}, v) where T -> Vector{Union{Missing, T}}

Convert all elements of vector `v` to type `T`, preserving `missing` values.
"""
cast_missing(::Type{T}, v) where T = Union{Missing,T}[ismissing(x) ? missing : T(x) for x in v]


## Time format conversion of satellite data

"""
    convert_utc(t::AbstractFloat) -> DateTime

Convert the CALIOP Profile UTC time (`t`) to a `DateTime`.
"""
function convert_utc(t::AbstractFloat)::DateTime
    # Split date (integer part) and time (fractional part of day)
    t, d = modf(t)
    # Split year, month, and day from the integer part of the date
    y, md = divrem(Int(d), 10_000)
    m, d = divrem(md, 100)
    # Compose DateTime from date and fractional day
    DateTime(2000 + y, m, d) + Dates.Millisecond(round(Int, 86_400_000t))
end


## Data/unit conversion

"""
    earthradius(lat::T<:AbstractFloat) -> Float64

Calculate the Earth's radius `R` as function of the current `lat`itude
considering the ellipsoidal shape of the Earth due to the rotational flattening.
"""
function earthradius(lat::T)::Float64 where T<:AbstractFloat
    lat = Float64(lat) # ¡ ensure double precision for calculations
    req, rpol = 6378137., 6356752.  # ℹ equatorial and polar radius in meters
    √(((req^2*cosd(lat))^2 + (rpol^2*sind(lat))^2) / ((req*cosd(lat))^2 + (rpol*sind(lat))^2))
end #function earthradius


"""Convert feet to meters"""
function ft2m(ft::T)::T  where T<:Union{Missing,AbstractFloat}
    0.3048ft
end #function ft2m


"""Convert feet/min to m/s"""
function ftpmin2mps(ftpmin::T)::T  where T<:Union{Missing,AbstractFloat}
    0.00508ftpmin
end #function ftpmin2mps


"""Convert knots to m/s"""
function knot2mps(knot::T)::T  where T<:Union{Missing,AbstractFloat}
    1.852knot/3.6
end #function knot2mps
