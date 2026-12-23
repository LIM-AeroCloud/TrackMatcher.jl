# ¡ Needs general test data from init.jl and helper functions from setup.jl

## Test sets

@testset "intersections" begin

    # Run intercept finding routines
    xf_cpro = IntersectionSet(flight, sat_cpro, expdist=80_000) # ℹ reused in constructor testset
    xf64 = IntersectionSet{Float64}(xf_cpro)
    xf64_promoted = IntersectionSet(flight64, sat_cpro, true, expdist=80_000)
    xf64_forced = XSet{Float64}(flight, sat_cpro, expdist=80_000)
    xc_pro = XSet(cloud, sat_cpro)
    xc_lay = XSet(cloud, sat_clay)
    xf_empty = XSet(flight_empty, sat_cpro)
    # Test results
    @testset "PCHIP interpolation" begin
        # Interpolation of scalar points
        coorddist, coorddist_derivative = TrackMatcher.pchip_difference_callbacks(
            [0.0, 1.0, 2.0], [0.0, 1.0, 4.0])
        x = 0.5

        @test coorddist(x) ∈ coorddist(x .. x)
        @test coorddist_derivative(x) ∈ coorddist_derivative(x .. x)

        # Interpolation of interval enclosure
        primary = (track=x -> zero.(x), min=0.0, max=2.0)
        secondary = (track=x -> 1 .- 2 .* (x .- 1) .^ 2, min=0.0, max=2.0)

        primary_coords, secondary_coords = TrackMatcher.findXcoords(
            primary, secondary, 1.0, true, Float64)

        @test length(primary_coords) == 2
        @test length(secondary_coords) == 2
        @test all(0.0 .< getindex.(primary_coords, 2) .< 2.0)
        @test all(abs.(getindex.(primary_coords, 1) .- getindex.(secondary_coords, 1)) .≤ 1e-6)
    end
    @testset "data integrity" begin
        overlap, isat = TrackMatcher.findoverlap(flight.volpe[2], sat_cpro, Minute(30))
        lon_tracks = TrackMatcher.interpolate_trackdata(flight.volpe[2])
        lon_sat_tracks = TrackMatcher.interpolate_satdata(overlap, isat, true)
        lon_primary, lon_secondary = TrackMatcher.findXcoords(
            lon_tracks[1], lon_sat_tracks[1], 0.01, true, Float32)
        @test !isempty(lon_primary)
        @test !isempty(lon_secondary)
        @test xresults(xf_cpro, flight, obs=[true, true, false], approx=false)
        @test all(id -> !startswith(id, "V-44"), xf_cpro.data.id)
        @test xf64 isa XSet{Float64}
        @test xf64 ≈ xf_cpro
        @test xf64_promoted isa XSet{Float64}
        @test xdata_matches(xf64_promoted, xf64, [true, true, true], accuracy_atol=1)
        @test xf64_forced isa XSet{Float64}
        @test xf64_forced.data.id == xf64.data.id
        @test isapprox(xf64_forced.data.lat, xf64.data.lat; atol=1e-3)
        @test isapprox(xf64_forced.data.lon, xf64.data.lon; atol=1e-3)
        @test xf64_forced.data.tprim == xf64.data.tprim
        @test xf64_forced.data.tsec == xf64.data.tsec
        @test xf64_forced.data.atmos_state == xf64.data.atmos_state
        @test isempty(xf_empty)
        @test xc_lay isa XSet{Float32}
        @test xc_pro isa XSet{Float32}
        test_logger = Test.TestLogger()
        xf_clay = with_logger(test_logger) do
            XSet(flight, sat_clay, true, expdist=80_000)
        end
        @test test_logger.logs[1].message == "maximum distance of intersection to next track point exceeded; data excluded"
        @test test_logger.logs[1].kwargs[:trackID] == 42
        @test test_logger.logs[1].level == Logging.Info
        @test startswith(test_logger.logs[2].message, "Intersection data (4 matches) loaded")
        @test xresults(xf_clay, flight, approx=false)
    end
    @testset "promotion constructors preserve original data" begin
        original_data = deepcopy(xf_cpro.data)
        original_observations = deepcopy(xf_cpro.observations)
        original_accuracy = deepcopy(xf_cpro.accuracy)
        original_metadata = deepcopy(xf_cpro.metadata)

        promoted = XSet{Float64}(xf_cpro)

        @test xf_cpro.data == original_data
        @test xf_cpro.observations == original_observations
        @test xf_cpro.accuracy == original_accuracy
        @test xf_cpro.metadata == original_metadata
        @test promoted isa XSet{Float64}
        @test promoted.observations.primary[1] !== xf_cpro.observations.primary[1]

        track = flight.volpe[1]
        promoted_track = FlightData{Float64}(track)
        @test promoted_track.time !== track.time
        @test promoted_track.lat !== track.lat
        @test promoted_track.metadata !== track.metadata

        sat = sat_cpro.granules[1]
        promoted_sat = SatData{Float64}(sat)
        @test promoted_sat.time !== sat.time
        @test promoted_sat.lat !== sat.lat

        cpro_obs = xf_cpro.observations.CPro[1]
        promoted_cpro = CPro{Float64}(cpro_obs)
        @test promoted_cpro.time !== cpro_obs.time
        @test promoted_cpro.lat !== cpro_obs.lat

        clay_obs = CLay{Float32}()
        promoted_clay = CLay{Float64}(clay_obs)
        @test promoted_clay.time !== clay_obs.time
        @test promoted_clay.lat !== clay_obs.lat
    end
    @testset "constructors" begin
        # Instantiate with convenience constructors
        mdata = MeasuredData([
            "volpe" => joinpath(@__DIR__, "data", "volpe"),
            "cloudtracks" => joinpath(@__DIR__, "data", "cloud"),
            "sat" => cpro_src
        ])
        mset = MeasuredSet([
            "volpe" => joinpath(@__DIR__, "data", "volpe"),
            "cloudtracks" => joinpath(@__DIR__, "data", "cloud"),
            "sat" => cpro_src
        ])
        mdata64 = MeasuredData{Float64}(mdata)
        data = Data([
            "volpe" => joinpath(@__DIR__, "data", "volpe"),
            "cloudtracks" => joinpath(@__DIR__, "data", "cloud"),
            "sat" => cpro_src
        ])
        dset = DataSet([
            "volpe" => joinpath(@__DIR__, "data", "volpe"),
            "cloudtracks" => joinpath(@__DIR__, "data", "cloud"),
            "sat" => cpro_src
        ])
        data64 = Data{Float64}(data)
        # Test convenience constructors
        @test mdata == mset
        @test mdata.flight.volpe isa StructArray{FlightData{Float32}} && length(mdata.flight.volpe) == 3
        @test mdata.flight.flightaware isa StructArray{FlightData{Float32}} && isempty(mdata.flight.flightaware)
        @test mdata.flight.webdata isa StructArray{FlightData{Float32}} && isempty(mdata.flight.webdata)
        @test mdata.cloud.tracks isa StructArray{CloudData{Float32}} && length(mdata.cloud.tracks) == 3
        @test mdata.sat.granules isa StructArray{SatData{Float32}} && length(mdata.sat.granules) == 7

        @test mdata64 isa MeasuredData{Float64}
        @test mdata64.flight.volpe isa StructArray{FlightData{Float64}} && length(mdata64.flight.volpe) == 3
        @test mdata64.flight.flightaware isa StructArray{FlightData{Float64}} && isempty(mdata64.flight.flightaware)
        @test mdata64.flight.webdata isa StructArray{FlightData{Float64}} && isempty(mdata64.flight.webdata)
        @test mdata64.cloud.tracks isa StructArray{CloudData{Float64}} && length(mdata64.cloud.tracks) == 3
        @test mdata64.sat.granules isa StructArray{SatData{Float64}} && length(mdata64.sat.granules) == 7

        @test data == dset
        @test data.trackdata.flight.volpe isa StructArray{FlightData{Float32}} &&
            length(data.trackdata.flight.volpe) == 3
        @test data.trackdata.flight.flightaware isa StructArray{FlightData{Float32}} &&
            isempty(data.trackdata.flight.flightaware)
        @test data.trackdata.flight.webdata isa StructArray{FlightData{Float32}} &&
            isempty(data.trackdata.flight.webdata)
        @test data.trackdata.cloud.tracks isa StructArray{CloudData{Float32}} &&
            length(data.trackdata.cloud.tracks) == 3
        @test data.trackdata.sat.granules isa StructArray{SatData{Float32}} &&
            length(data.trackdata.sat.granules) == 7
        @test data.intersection.flight isa XSet{Float32} && length(data.intersection.flight.data) == 5 &&
            length(data.intersection.flight.observations) == 5 && length(data.intersection.flight.accuracy) == 5
        @test data.intersection.cloud isa XSet{Float32} && length(data.intersection.cloud.data) == 2 &&
            length(data.intersection.cloud.observations) == 2 && length(data.intersection.cloud.accuracy) == 2

        @test data64 isa Data{Float64}
        @test data64.trackdata.flight.volpe isa StructArray{FlightData{Float64}} &&
            length(data64.trackdata.flight.volpe) == 3
        @test data64.trackdata.flight.flightaware isa StructArray{FlightData{Float64}} &&
            isempty(data64.trackdata.flight.flightaware)
        @test data64.trackdata.flight.webdata isa StructArray{FlightData{Float64}} &&
            isempty(data64.trackdata.flight.webdata)
        @test data64.trackdata.cloud.tracks isa StructArray{CloudData{Float64}} &&
            length(data64.trackdata.cloud.tracks) == 3
        @test data64.trackdata.sat.granules isa StructArray{SatData{Float64}} &&
            length(data64.trackdata.sat.granules) == 7
        @test data64.intersection.flight isa XSet{Float64} && data64.intersection.cloud isa XSet{Float64}

        @test XMetadata(getfield.(Ref(xf_cpro.metadata), fieldnames(XMetadata))...) isa XMetadata{Float32}
    end
    @testset "type tree" begin
        @test IntersectionSet <: ComputedSet && ComputedSet <: DataSet
        @test Intersection <: IntersectionSet
        @test XSet <: IntersectionSet && !(XSet <: Intersection)
        @test XMetadata{Float32} <: IntersectionSet && !(XMetadata{Float32} <: Intersection)
        @test all(T -> T <: Intersection, (XData, XObservation, XAccuracy))
        @test !(XObservation <: ObservationSet)
        @test IntersectionSet(flight_empty, sat_cpro) isa XSet{Float32}
        @test IntersectionSet{Float64}(flight_empty, sat_cpro) isa XSet{Float64}
    end
    @testset "row constructors and data checks" begin
        t = DateTime(2012, 2, 6)
        period = Millisecond(8_000)
        row(; id="X-1", lat=10f0, lon=20f0, alt=1000f0, tprim=t, tsec=t) =
            XData(id, lat, lon, alt, period, tprim, tsec, clear)
        @test row() isa XData{Float32}
        @test XData{Float64}("X-1", 10f0, 20f0, missing, period, t, t, clear) isa XData{Float64}
        @test row(alt=NaN32) isa XData{Float32} # NaN marks unknown values
        @test row(alt=missing) isa XData{Float32}
        @test XData{Float64}(row()) isa XData{Float64}
        @test_throws ArgumentError row(id="")
        @test_throws ArgumentError row(lat=91f0)
        @test_throws ArgumentError row(lon=-181f0)
        @test_throws ArgumentError row(lat=NaN32)
        @test_throws ArgumentError row(alt=-1f0)
        @test_throws ArgumentError row(tprim=DateTime(1999))
        @test_throws ArgumentError row(tsec=Dates.now() + Dates.Year(1))

        accuracy(; id="X-1", dx=0f0, pd=10f0, sd=NaN32) = XAccuracy(id, dx, pd, sd, period, period)
        @test accuracy() isa XAccuracy{Float32}
        @test XAccuracy{Float64}(accuracy()) isa XAccuracy{Float64}
        @test_throws ArgumentError accuracy(id="")
        @test_throws ArgumentError accuracy(dx=-1f0)
        @test_throws ArgumentError accuracy(pd=-1f0)
        @test_throws ArgumentError accuracy(sd=-1f0)

        track, cp, cl = flight.volpe[1], CPro{Float32}(), CLay{Float32}()
        @test XObservation("X-1", track, cp, cl) isa XObservation{Float32}
        obs64 = XObservation{Float64}(XObservation("X-1", track, cp, cl))
        @test obs64 isa XObservation{Float64} && obs64.primary isa FlightData{Float64}
        @test_throws ArgumentError XObservation("", track, cp, cl)
        @test_throws MethodError XObservation{Float32}("X-1", FlightData{Float64}(track), cp, cl)
        @test XObservation("X-1", track, cp, cl) isa XObservation{Float32}

        # XSet requires consistent StructArrays
        meta = xf_cpro.metadata
        rows = (data=[row(id="X-1"), row(id="X-2")], accuracy=[accuracy(id="X-1"), accuracy(id="X-2")],
            observations=[XObservation("X-1", track, cp, cl), XObservation("X-2", track, cp, cl)])
        xset(; data=rows.data, obs=rows.observations, acc=rows.accuracy) = XSet{Float32}(data, obs, acc, meta)
        @test xset() isa XSet{Float32} && length(xset().data) == 2
        @test xset().data isa StructArray{XData{Float32}}
        @test isempty(XSet{Float32}(meta))
        @test isempty(XSet{Float32}(XData{Float32}[], XObservation{Float32}[], XAccuracy{Float32}[], meta).data.id)
        @test_throws DimensionMismatch xset(obs=rows.observations[1:1])
        @test_throws ArgumentError xset(acc=[accuracy(id="X-2"), accuracy(id="X-1")])
        @test_throws ArgumentError xset(
            data=[row(id="X-1"), row(id="X-1")],
            obs=[XObservation("X-1", track, cp, cl), XObservation("X-1", track, cp, cl)],
            acc=[accuracy(id="X-1"), accuracy(id="X-1")]
        )
    end
    @testset "exception handling" begin
        # Force an exception in the interpolation path
        TrackMatcher.interpolate_trackdata(::FlightTrack) =
            throw(ErrorException("forced failure"))
        mock = which(TrackMatcher.interpolate_trackdata, Tuple{FlightTrack})
        try
            @test_logs min_level = Debug match_mode = :any (
                :debug, "primary track ID: 42"
            ) (
                :warn, r"Track data and/or time could not be interpolated"
            ) (
                :info, r"Intersection data \(0 matches\) loaded"
            ) begin
                x = XSet(flight, sat_cpro, true)
                @test x isa XSet
                @test isempty(x)
            end
        finally
            Base.delete_method(mock)
        end
        overlap, range = @test_logs (
            :warn, r"no sufficient satellite data"
        ) TrackMatcher.findoverlap(flight.volpe[1], SatSet(), Minute(30), 0.1)
        @test overlap isa Vector{DataFrame} && isempty(overlap)
        @test range == 0:-1
        @test @test_logs(
            (:warn, "no overlapping primary and secondary track data for primary track "),
            TrackMatcher.findoverlap(FlightData(), sat_cpro, Dates.Minute(30))
        ) == (DataFrame[], 0:-1)
    end
    @testset "exception handling for secondary sat data" begin
        # Force an exception loading the secondary CPro data (primary type CLay)
        TrackMatcher.CPro{Float32}(files::Vector{String}, timeindex::Vector{UnitRange{Int64}},
            lidarprofile::NamedTuple, saveobs::Bool) = throw(ErrorException("forced failure"))
        mock_cpro = which(TrackMatcher.CPro{Float32},
            Tuple{Vector{String},Vector{UnitRange{Int64}},NamedTuple,Bool})
        try
            logger = Test.TestLogger()
            xclay = Logging.with_logger(logger) do
                XSet(flight, sat_clay, true, expdist=80_000)
            end
            warns = filter(r -> r.message == "could not load additional profile data", logger.logs)
            @test !isempty(warns)
            @test all(r -> r.kwargs[:trackID] in (Int32(42), Int32(43)), warns)
            @test all(c -> isempty(c.time), xclay.observations.CPro)
        finally
            Base.delete_method(mock_cpro)
        end

        # Force an exception loading the secondary CLay data (primary type CPro)
        TrackMatcher.CLay{Float32}(files::Vector{String}, timeindex::Vector{UnitRange{Int64}},
            lidarrange::Tuple{Real,Real}, altmin::Real) = throw(ErrorException("forced failure"))
        mock_clay = which(TrackMatcher.CLay{Float32},
            Tuple{Vector{String},Vector{UnitRange{Int64}},Tuple{Real,Real},Real})
        try
            logger = Test.TestLogger()
            xcpro = Logging.with_logger(logger) do
                XSet(flight, sat_cpro, true, expdist=80_000)
            end
            warns = filter(r -> r.message == "could not load additional layer data", logger.logs)
            @test !isempty(warns)
            @test all(r -> r.kwargs[:trackID] in (Int32(42), Int32(43)), warns)
            @test all(c -> isempty(c.time), xcpro.observations.CLay)
        finally
            Base.delete_method(mock_clay)
        end
    end
end
