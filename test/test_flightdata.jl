# ¡ Needs general test data from init.jl

@testset "flight data" begin
    @testset "VOLPE" begin
        flight16 = FlightSet{Float16}(flight64)
        t1 = now()
        flight_nothing = FlightSet(volpe=joinpath(@__DIR__, "data", "caliop", "CLay"))
        @testset "data integrity" begin
            @test length(flight.volpe) == 3
            @test isempty(flight.flightaware) && isempty(flight.webdata)
            @test minimum([flight.volpe.alt...;]) ≥ 5000
            @test all(length.(getproperty.(Ref(flight.volpe[1]), propertynames(flight.volpe))[1:end-1]) .== 29)
            @test all(length.(getproperty.(Ref(flight.volpe[2]), propertynames(flight.volpe))[1:end-1]) .== 10)
            @test all(length.(getproperty.(Ref(flight.volpe[3]), propertynames(flight.volpe))[1:end-1]) .== 10)
            @test flight.volpe.time isa Vector{<:Vector{DateTime}}
            @test flight.volpe.lat isa Vector{<:Vector{Float32}}
            @test flight.volpe.lon isa Vector{<:Vector{Float32}}
            @test flight.volpe.alt isa Vector{<:Vector{<:Union{Missing,Float32}}}
            @test [f.id for f in flight.volpe.metadata] == [42, 43, 44]
            @test [f.use_lon for f in flight.volpe.metadata] == [false, true, true]
            no_overlap, _ = TrackMatcher.findoverlap(flight.volpe[3], sat_cpro, Minute(30))
            @test isempty(no_overlap)
            @test isempty(flight_empty)
            @test t0 ≤ flight_empty.metadata.date.start == flight_empty.metadata.date.stop ≤
                DateTime(flight_empty.metadata.created)
            @test isempty(flight_nothing)
            @test t1 ≤ flight_nothing.metadata.date.start == flight_nothing.metadata.date.stop ≤
                DateTime(flight_nothing.metadata.created)
        end
        @testset "data precision" begin
            @test flight64.volpe.time isa Vector{<:Vector{DateTime}}
            @test flight64.volpe.lat isa Vector{<:Vector{Float64}}
            @test flight16.volpe.lat isa Vector{<:Vector{Float16}}
            @test flight64.volpe.lon isa Vector{<:Vector{Float64}}
            @test flight16.volpe.lon isa Vector{<:Vector{Float16}}
            @test flight64.volpe.alt isa Vector{<:Vector{<:Union{Missing,Float64}}}
            @test flight16.volpe.alt isa Vector{<:Vector{<:Union{Missing,Float16}}}
            @test flight ≈ flight64 atol = 1e-3
        end
        @testset "constructors" begin
            # Define datasets
            fields, fields64 = [], []
            for field in fieldnames(FlightData)
                push!(fields, getproperty(flight.volpe[1], field))
                push!(fields64, getproperty(flight64.volpe[1], field))
            end
            primary = PrimarySet(volpe=joinpath(@__DIR__, "data", "volpe"))
            primary64 = PrimarySet{Float64}(volpe=joinpath(@__DIR__, "data", "volpe"))
            flightprimary = PrimarySet{Float64}(flight)
            track = FlightTrack(fields...)
            track64 = FlightTrack{Float64}(fields64...)
            track_converted = FlightTrack{Float64}(track)
            track_empty = FlightTrack()
            flighttrack = FlightData(fields...)
            primmeta = PrimaryMetadata()
            flightmeta = FlightMetadata()

            # Test constructors and datasets
            @test primary isa FlightSet{Float32}
            @test primary64 isa FlightSet{Float64}
            @test flightprimary isa FlightSet{Float64}
            @test primary == flight
            @test primary64 == flight64
            @test flightprimary ≈ flight64 atol = 1e-3
            @test track isa FlightData{Float32}
            @test track64 isa FlightData{Float64}
            @test track_converted isa FlightData{Float64}
            @test track == flight.volpe[1]
            @test track64 ≈ flight64.volpe[1] atol = 1e-3
            @test track_converted ≈ flight64.volpe[1] atol = 1e-3
            @test track_empty isa FlightData{Float32}
            @test isempty(track_empty)
            @test flighttrack isa FlightData{Float32}
            @test flighttrack == flight.volpe[1]
            @test flighttrack.lat isa Vector{Float32} && flighttrack.lon isa Vector{Float32} &&
                flighttrack.alt isa Vector{<:Union{Missing,Float32}}
            @test primmeta isa PrimaryMetadata{Float32}
            @test flightmeta isa FlightMetadata{Float32}
            @test isempty(flightmeta.id)
            # Inner FlightSet constructor checks for missing mappings
            lookup = OrderedDict{String,AbstractDict}("sources" => OrderedDict("V" => "VOLPE"),
                "roots" => OrderedDict{UInt16,String}(), "files" => OrderedDict{UInt16,String}())
            meta = PrimaryMetadata{Float32}(flight.metadata.altmin, flight.metadata.date, lookup,
                flight.metadata.created, flight.metadata.loadtime, nothing)
            @test_throws ArgumentError FlightSet{Float32}(copy(flight.volpe), copy(flight.flightaware),
                copy(flight.webdata), meta)
            # Valid roots but missing file ids
            files_missing = OrderedDict{String,AbstractDict}("sources" => OrderedDict("V" => "VOLPE"),
                "roots" => flight.metadata.lookup["roots"], "files" => OrderedDict{UInt16,String}())
            meta = PrimaryMetadata{Float32}(flight.metadata.altmin, flight.metadata.date, files_missing,
                flight.metadata.created, flight.metadata.loadtime, nothing)
            @test_throws ArgumentError FlightSet{Float32}(copy(flight.volpe), copy(flight.flightaware),
                copy(flight.webdata), meta)
            # Test corrections of wrongly saved flight types
            flight_all = FlightSet(
                volpe=joinpath(@__DIR__, "data", "volpe"),
                flightaware=joinpath(@__DIR__, "data", "archive", "new"),
                webdata=joinpath(@__DIR__, "data", "webdata", "ok")
            )
            flights_volpe = StructArray([flight_all.volpe...; flight_all.flightaware[1]])
            flights_fa = StructArray([flight_all.flightaware...; flight_all.webdata[1:2]...])
            flights_web = StructArray([flight_all.webdata...; flight_all.volpe...])
            flight_all = @test_logs(
                (:warn, "removing 1 non-VOLPE entries from volpe dataset"),
                (:warn, "removing 2 non-FlightAware entries from flightaware dataset"),
                (:warn, "removing 3 non-WebData entries from webdata dataset"),
                FlightSet{Float32}(flights_volpe, flights_fa, flights_web, flight_all.metadata)
            )
            @test length(flight_all.volpe) == 3
            @test length(flight_all.flightaware) == 3
            @test length(flight_all.webdata) == 3
        end
    end
    @testset "FlightAware" begin
        flight_old = FlightSet(flightaware=joinpath(@__DIR__, "data", "archive", "old"))
        flight_new = FlightSet(flightaware=joinpath(@__DIR__, "data", "archive", "new"))
        @test length(flight_old.flightaware) == 9
        @test isempty(flight_old.volpe) && isempty(flight_old.webdata)
        @test minimum(skipmissing([flight_old.flightaware.alt...;])) ≥ 5000
        @test length(flight_new.flightaware) == 3
        @test isempty(flight_new.volpe) && isempty(flight_new.webdata)
        @test minimum(skipmissing([flight_new.flightaware.alt...;])) ≥ 5000
        @test flight_old.flightaware.lat isa Vector{<:Vector{Float32}} &&
            flight_old.flightaware.lon isa Vector{<:Vector{Float32}} &&
            flight_old.flightaware.alt isa Vector{<:Vector{<:Union{Missing,Float32}}}
        @test flight_new.flightaware.lat isa Vector{<:Vector{Float32}} &&
            flight_new.flightaware.lon isa Vector{<:Vector{Float32}} &&
            flight_new.flightaware.alt isa Vector{<:Vector{<:Union{Missing,Float32}}}
    end
    @testset "web data" begin
        # Load web data
        web_ok, web_incorrect, web_delim = nothing, nothing, nothing
        @testset "error handling and logs" begin
            # Test that loading files with incorrect names produces warnings and skips data
            web_incorrect = @test_logs(
                (:error, "Unable to parse date. Data skipped."),
                (:error, r"Unknown file format"),
                (:warn, r"Unknown time zone."),
                (:warn, r"Unknown time zone format"),
                (:error, "Invalid file name format. Data skipped."),
                (:error, r"Error reading file. Try to specify column delimiter"),
                (:info, r"FlightSet loaded"),
                FlightSet(webdata=[
                    joinpath(@__DIR__, "data", "webdata", "incorrect"),
                    joinpath(@__DIR__, "data", "webdata", "delim"),
                ])
            )
            web_ok = @test_logs(
                (:info, r"FlightSet loaded"),
                FlightSet(webdata=joinpath(@__DIR__, "data", "webdata", "ok"))
            )
            web_delim = @test_logs(
                (:info, r"FlightSet loaded"),
                FlightSet(webdata=joinpath(@__DIR__, "data", "webdata", "delim"), delim='\t')
            )
        end
        # Test data integrity and metadata
        @testset "data integrity and metadata" begin
            @test length(web_incorrect.webdata) == 2
            @test isempty(web_incorrect.volpe) && isempty(web_incorrect.flightaware)
            @test length(web_ok.webdata) == 3
            @test minimum(skipmissing([web_ok.webdata.alt...;])) ≥ 5000
            @test web_delim.webdata[1] == web_ok.webdata[2]
            @test web_ok.webdata.lat isa Vector{<:Vector{Float32}} &&
                web_ok.webdata.lon isa Vector{<:Vector{Float32}} &&
                web_ok.webdata.alt isa Vector{<:Vector{<:Union{Missing,Float32}}}
            @test web_delim.webdata.lat isa Vector{<:Vector{Float32}} &&
                web_delim.webdata.lon isa Vector{<:Vector{Float32}} &&
                web_delim.webdata.alt isa Vector{<:Vector{<:Union{Missing,Float32}}}
            @test web_incorrect.webdata.metadata[1].flight_num == "ABC123"
            @test web_incorrect.webdata.metadata[1].route.orig == "ABCD" &&
                web_incorrect.webdata.metadata[1].route.dest == "EFGH"

            @test web_ok.webdata.metadata[1].date.start == DateTime(2010, 6, 6, 7, 40, 40) &&
                web_ok.webdata.metadata[1].date.stop == DateTime(2010, 6, 6, 12, 36, 29)
            @test web_incorrect.webdata.metadata[1].date.start ==
                DateTime(ZonedDateTime(2016, 09, 24, 2, 28, 41, localzone()), UTC) &&
                web_incorrect.webdata.metadata[1].date.stop ==
                DateTime(ZonedDateTime(2016, 09, 24, 7, 27, 07, localzone()), UTC)
        end
    end
    flight_all = FlightSet(
        volpe=joinpath(@__DIR__, "data", "volpe"),
        flightaware=joinpath(@__DIR__, "data", "archive", "new"),
        webdata=joinpath(@__DIR__, "data", "webdata", "ok"), delim='\t'
    )
    @test length(flight_all.volpe) == 3 && length(flight_all.flightaware) == 3 && length(flight_all.webdata) == 3
end
