## Test satellite data
# ¡ Needs general test data from init.jl and helper functions from setup.jl

@testset "read sat data" begin
    # Target files for loading satellite data
    empty_files = String[]
    cpro_files = [joinpath("data", "caliop", "correct", "Level1", "CPro1.h5"),
        joinpath("data", "caliop", "correct", "Level1", "Level2", "CPro2.h5")]
    clay_files = [joinpath("data", "caliop", "correct", "Level1", "CLay.h5")]
    mixed_files = [joinpath("data", "caliop", "correct", "Level1", "CLay.h5"),
        joinpath("data", "caliop", "correct", "Level1", "CPro1.h5"),
        joinpath("data", "caliop", "correct", "Level1", "Level2", "CPro2.h5")]

    # Tests
    @test TrackMatcher.findfiles!((joinpath("data", "caliop", "correct"),), (".h5",)) == mixed_files
    @test TrackMatcher.findfiles!((joinpath("data", "caliop", "correct"),), (".h5", ".hdf")) == mixed_files
    @test isempty(TrackMatcher.findfiles!((joinpath("data", "caliop", "no_satdata"),), (".h5",)))
    @test @test_logs(
        (:info, "satellite data type auto-detected as cpro"),
        (:warn, "the given folder contains 1 non-cpro files which will be ignored"),
        test_sat_datafiles(mixed_files, unknown, cpro_files, cpro)
    )
    @test @test_logs(
        (:warn, "the given folder contains 1 non-cpro files which will be ignored"),
        test_sat_datafiles(mixed_files, cpro, cpro_files)
    )
    @test @test_logs(
        (:warn, "the given folder contains 2 non-clay files which will be ignored"),
        test_sat_datafiles(mixed_files, clay, clay_files)
    )
    @test test_sat_datafiles(cpro_files, cpro, cpro_files)
    @test @test_logs(
        (:warn, "the given folder contains 2 non-clay files which will be ignored"),
        (:warn, "no clay data files found, TrackMatcher requires CALIOP data"),
        test_sat_datafiles(cpro_files, clay, empty_files)
    )
    @test @test_logs(
        (:warn, "no satellite data files found, TrackMatcher requires CALIOP data"),
        test_sat_datafiles(empty_files, unknown, empty_files, unknown)
    )
end

@testset "SatSet" begin
    # ℹ Use match_mode=:any in log tests to allow other warnings like deprecation warnings
    @testset "CPro" begin
        @test length(sat_cpro.granules) == 7
        @test sat_cpro.granules.lat isa Vector{Vector{Float32}}
        @test sat_cpro.granules.lon isa Vector{Vector{Float32}}
        @test sat_cpro.metadata.roots[0x0001] == realpath(cpro_src)
        @test metadata(sat_cpro.metadata)
        @test sat_cpro.metadata.product == cpro
        @test SatMetadata() == SatMetadata{Float32}()
        @test sat_cpro.granules.metadata[1] ==
            SatMetadata(getfield.(Ref(sat_cpro.granules.metadata[1]), fieldnames(SatMetadata))...)
        mktempdir() do root
            HDF5.h5open(joinpath(root, "1_05kmCPro_V1-23.h5"), "w") do file
            end
            sat = @test_logs(
                (:info, "loading 1 cpro satellite files"),
                (:warn, "read error; data skipped"),
                match_mode=:any,
                SatSet(root, type=cpro)
            )
            @test sat.metadata.date == (start=DateTime(9999), stop=DateTime(9999))
        end
    end
    @testset "CLay" begin
        @test length(sat_clay.granules) == 7
        @test sat_clay.granules.lat isa Vector{Vector{Float32}}
        @test sat_clay.granules.lon isa Vector{Vector{Float32}}
        @test sat_clay.metadata.roots[0x0001] == realpath(clay_src)
        @test metadata(sat_clay.metadata)
        @test sat_clay.metadata.product == clay
        mktempdir() do root
            HDF5.h5open(joinpath(root, "1_05kmCLay_V1-23.h5"), "w") do file
            end
            sat = @test_logs(
                (:info, "loading 1 clay satellite files"),
                (:warn, "read error; data skipped"),
                match_mode=:any,
                SatSet(root, type=clay)
            )
            @test sat.metadata.date == (start=DateTime(9999), stop=DateTime(9999))
        end
    end
    @testset "mixed satellite data" begin
        #* Mixed satellite products
        sat = SatSet(clay_src, cpro_src, type=cpro)
        @test length(sat.granules) == 7
        @test sat.metadata.roots == OrderedDict(0x0001 => realpath(cpro_src))
        @test all(m -> m.root == 0x0001, sat.granules.metadata)
        #* Multiple satellite file versions
        # Same granule time in two versions: the higher version is kept and both versions are reported
        versions_src = joinpath(@__DIR__, "data", "caliop", "versions", "CPro")
        sat = @test_logs(
            (:info, "loading 8 cpro satellite files"),
            (:warn, "1 duplicate granules skipped"),
            (:warn, "duplicate granules differ in file names (different product versions?); last one kept"),
            match_mode=:any,
            SatSet(cpro_src, versions_src, type=cpro)
        )
        @test length(sat.granules) == 7
        @test sat.metadata.version == SortedSet(["1-23", "3-21"])
        @test sat.metadata.roots == OrderedDict(0x0001 => realpath(cpro_src), 0x0002 => realpath(versions_src))
        kept = filter(m -> m.date == sat.granules.metadata[2].date, sat.granules.metadata)
        @test basename.(getfield.(kept, :file)) == ["2_05kmCPro_V3-21.h5"]

        # Verify that promotion constructors do not modify the original version set
        sat64 = SatSet{Float64}(sat)
        @test sat.metadata.version == sat64.metadata.version
        @test sat.metadata.version !== sat64.metadata.version
        @test typeof(sat.metadata.version) == typeof(sat64.metadata.version)
    end
    @testset "constructors" begin
        sat = SatSet()
        @test isempty(sat)
        sat = SatData()
        @test isempty(sat)
        cpro_root_wrong = joinpath(@__DIR__, "data", "caliop")
        cpro_file_wrong = joinpath("CPro", "1_05kmCPro_V1-23.h5")
        @test_throws ArgumentError SatData(cpro_file_wrong, cpro_root_wrong)
        cpro_root = joinpath(@__DIR__, "data", "caliop", "CPro")
        cpro_file = "1_05kmCPro_V1-23.h5"
        sd = SatData(cpro_file, cpro_root)
        st = SatTrack(cpro_file, cpro_root)
        st32 = SatTrack{Float32}(cpro_file, cpro_root)
        @test sd == st == st32
        sat = SecondaryMetadata()
        @test sat.product == unknown
        @test isempty(sat.version) && isempty(sat.resolution)
        @test isempty(sat.roots)
        @test isempty(sat.loadtime.periods)
        @test isnothing(sat.attachments)
        @test sat.date == (start=DateTime(9999), stop=DateTime(9999))
        s64 = SatSet{Float64}(sat_cpro)
        sat64 = SatSet{Float64}(cpro_src, type=cpro)
        sec64 = SecondarySet{Float64}(cpro_src, type=cpro)
        sec32 = SecondarySet(cpro_src, type=cpro)
        @test s64 == sat64 == sec64
        @test sec32 ≈ sec64 atol = 1e-6
        @test sat64.granules.lat isa Vector{Vector{Float64}}
        @test sat64.granules.lon isa Vector{Vector{Float64}}
        @test s64.granules.lat isa Vector{Vector{Float64}}
        @test s64.granules.lon isa Vector{Vector{Float64}}
        @test sec32.granules.lat isa Vector{Vector{Float32}}
        @test sec32.granules.lon isa Vector{Vector{Float32}}
        @test metadata(sat64.metadata)
        @test sat64.metadata.product == cpro
    end

    @testset "error handling" begin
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
        @test TrackMatcher.filter_files(file_dict, unknown) == (unknown, file_dict[unknown])
        @test TrackMatcher.filter_files(file_dict, cpro) == (cpro, file_dict[cpro])
        @test TrackMatcher.filter_files(file_dict, clay) == (clay, file_dict[clay])
        granules = copy(sat_cpro.granules)
        append!(granules, granules[1:4])
        args = cpro, valuedict, sat_cpro.metadata.roots, Dates.now(), nothing
        @test_logs (:warn, "no valid clay satellite files found") TrackMatcher.filter_files(file_dict, clay)
        @test_logs min_level=Logging.Info TrackMatcher.add_file!(file_dict, "test/data/caliop/naming/file.h5")
        @test file_dict[unknown]["sources"] == ["test/data/caliop/naming/file.h5"] &&
            isempty(file_dict[unknown]["resolution"]) && isempty(file_dict[unknown]["version"])
        # File names not matching the naming pattern at all
        @test_logs min_level=Logging.Info TrackMatcher.add_file!(file_dict, "test/data/caliop/naming/123.h5")
        @test file_dict[unknown]["sources"] == ["test/data/caliop/naming/file.h5", "test/data/caliop/naming/123.h5"] &&
            isempty(file_dict[unknown]["resolution"]) && isempty(file_dict[unknown]["version"])
        @test @test_logs (:warn, "4 duplicate granules skipped") begin
            TrackMatcher.create_satset(granules, args...) ==
                TrackMatcher.create_satset(sat_cpro.granules, args...)
        end
        @test_throws ArgumentError TrackMatcher.create_satset(sat_cpro.granules, cpro, valuedict,
            OrderedDict{UInt16,String}(), Dates.now(), nothing)
        TrackMatcher.add_file!(file_dict, "test/data/caliop/CLay/1_05kmCLay_V1-23.h5")
        @test @test_logs(min_level=Logging.Info,
            (:warn, "2 files for unknown product ignored"),
            (:warn, "1 files for clay product ignored"),
            (:warn, "no valid cpro satellite files found"),
            TrackMatcher.filter_files(file_dict, cpro)
        ) == (cpro, file_dict[cpro])
        TrackMatcher.add_file!(file_dict, "test/data/caliop/CLay/1_05kmCPro_V1-23.h5")
        @test @test_logs(min_level=Logging.Info,
            (:warn, "2 files for unknown product ignored"),
            (:warn, "1 files for clay product ignored"),
            (:info, "loading 1 cpro satellite files"),
            TrackMatcher.filter_files(file_dict, cpro)
        ) == (cpro, file_dict[cpro])
    end
end

@testset "Observations" begin
    # Target results
    utc = [
        DateTime(2012, 2, 6, 0, 13, 5, 668),
        DateTime(2012, 2, 6, 0, 13, 6, 412),
        DateTime(2012, 2, 6, 0, 13, 7, 156),
        DateTime(2012, 2, 6, 0, 13, 7, 900),
        DateTime(2012, 2, 6, 0, 13, 8, 644),
        DateTime(2012, 2, 6, 0, 13, 9, 388),
        DateTime(2012, 2, 6, 0, 13, 10, 132),
        DateTime(2012, 2, 6, 0, 13, 10, 876),
        DateTime(2012, 2, 6, 0, 13, 11, 620),
        DateTime(2012, 2, 6, 0, 13, 12, 364),
        DateTime(2012, 2, 6, 0, 13, 13, 108),
        DateTime(2012, 2, 6, 0, 13, 13, 852),
        DateTime(2012, 2, 6, 0, 13, 14, 596),
        DateTime(2012, 2, 6, 0, 13, 15, 340),
        DateTime(2012, 2, 6, 0, 13, 16, 084),
        DateTime(2012, 2, 6, 0, 13, 16, 828),
        DateTime(2012, 2, 6, 0, 13, 17, 572),
        DateTime(2012, 2, 6, 0, 13, 18, 316),
        DateTime(2012, 2, 6, 0, 13, 19, 060),
        DateTime(2012, 2, 6, 0, 13, 19, 804),
        DateTime(2012, 2, 6, 0, 13, 20, 548),
        DateTime(2012, 2, 6, 0, 13, 21, 292),
        DateTime(2012, 2, 6, 0, 13, 22, 036),
        DateTime(2012, 2, 6, 0, 13, 22, 780),
        DateTime(2012, 2, 6, 0, 13, 23, 524),
        DateTime(2012, 2, 6, 0, 13, 24, 267),
        DateTime(2012, 2, 6, 0, 13, 25, 011),
        DateTime(2012, 2, 6, 0, 13, 25, 755),
        DateTime(2012, 2, 6, 0, 13, 26, 499),
        DateTime(2012, 2, 6, 0, 13, 27, 243),
        DateTime(2012, 2, 6, 0, 13, 27, 987)
    ]
    lat = Float32[6.2779856, 6.233021, 6.188323, 6.1434226, 6.0986094, 6.053796, 6.0087543, 5.9637613,
        5.918778, 5.8737893, 5.8287735, 5.7838264, 5.7388263, 5.693794, 5.648815, 5.604101, 5.559198,
        5.514163, 5.4691825, 5.424208, 5.3792043, 5.3341794, 5.289179, 5.2441573, 5.1991415, 5.1542006,
        5.109221, 5.064237, 5.019097, 4.973801, 4.928818]
    lon = Float32[23.687, 23.67742, 23.667685, 23.657978, 23.648378, 23.638838, 23.629349, 23.619642,
        23.609898, 23.600185, 23.59066, 23.580997, 23.571411, 23.561863, 23.552141, 23.54242, 23.53282,
        23.523283, 23.513565, 23.504055, 23.494406, 23.484657, 23.47527, 23.465548, 23.4559, 23.446463,
        23.436754, 23.427029, 23.417404, 23.40788, 23.398176]

    # Run tests
    @testset "CPro" begin
        cpro_empty = CPro([joinpath(@__DIR__, "data", "caliop", "CPro", "CPro_4.h5")],
            timeindex, lidarprofile, false)
        cpro64 = CPro{Float64}(cpro_data)
        @testset "data integrity" begin
            @test cpro_data.time == utc
            @test cpro_data.lat == lat
            @test cpro_data.lon == lon
            @test cpro_data.atmos_state isa Vector{Vector{Enum{UInt16}}} && length(cpro_data.atmos_state) == 31
            @test cpro_data.EC532 isa Vector{Vector{<:Union{Missing,Float32}}} && length(cpro_data.EC532) == 31
            @test cpro_data.h_tropo isa Vector{Float32} && length(cpro_data.h_tropo) == 31
            @test cpro_data.temp isa Vector{<:Vector{<:Union{Missing,Float32}}} && length(cpro_data.temp) == 31
            @test cpro_data.pressure isa Vector{<:Vector{<:Union{Missing,Float32}}} && length(cpro_data.pressure) == 31
            @test cpro_data.rH isa Vector{<:Vector{<:Union{Missing,Float32}}} && length(cpro_data.rH) == 31
            @test cpro_data.IWC isa Vector{<:Vector{<:Union{Missing,Float32}}} && length(cpro_data.IWC) == 31
            @test cpro_data.deltap isa Vector{<:Vector{<:Union{Missing,Float32}}} && length(cpro_data.deltap) == 31
            @test cpro_data.CADscore isa Vector{<:Vector{<:Union{Missing,Int8}}} && length(cpro_data.CADscore) == 31
            @test cpro_data.night isa BitVector && length(cpro_data.night) == 31
            @test isempty(cpro_empty.time) && isempty(cpro_empty.lat) && isempty(cpro_empty.lon) && isempty(cpro_empty.atmos_state) &&
                isempty(cpro_empty.EC532) && isempty(cpro_empty.h_tropo) && isempty(cpro_empty.temp) &&
                isempty(cpro_empty.pressure) && isempty(cpro_empty.rH) && isempty(cpro_empty.IWC) &&
                isempty(cpro_empty.deltap) && isempty(cpro_empty.CADscore) && isempty(cpro_empty.night)
            @test cpro64.lat ≈ cpro_data.lat && cpro64.lat isa Vector{Float64}
        end
        @testset "data precision" begin
            @test cpro64 ≈ cpro_data atol = 1e-6
            @test cpro64.lat isa Vector{Float64} && cpro64.lon isa Vector{Float64} &&
                cpro64.EC532 isa Vector{<:Vector{<:Union{Missing,Float64}}} &&
                cpro64.temp isa Vector{<:Vector{<:Union{Missing,Float64}}} &&
                cpro64.pressure isa Vector{<:Vector{<:Union{Missing,Float64}}} &&
                cpro64.rH isa Vector{<:Vector{<:Union{Missing,Float64}}} &&
                cpro64.IWC isa Vector{<:Vector{<:Union{Missing,Float64}}} &&
                cpro64.deltap isa Vector{<:Vector{<:Union{Missing,Float64}}}
        end
        @testset "error handling" begin
            sat = @test_logs(
                (:error, "ReadError: profile observations could not be read from file, skipping"),
                CPro([joinpath(@__DIR__, "data", "caliop", "incorrect", "CPro.h5")], timeindex, lidarprofile)
            )
            @test isempty(sat)

            @test_throws "all per-time-step profile vectors must have consistent lengths in CPro data" CPro{Float32}(
                [DateTime(2020, 1, 1)],
                Float32[0],
                Float32[0],
                [Enum{UInt16}[TrackMatcher.invalid, TrackMatcher.clear]],
                [Union{Missing,Float32}[1]],
                Float32[10_000],
                [Union{Missing,Float32}[1, 1]],
                [Union{Missing,Float32}[800, 800]],
                [Union{Missing,Float32}[0.5, 0.5]],
                [Union{Missing,Float32}[0.1, 0.1]],
                [Union{Missing,Float32}[0.2, 0.2]],
                [Union{Missing,Int8}[10, 11]],
                BitVector([true])
            )
            file = joinpath(@__DIR__, "data", "caliop", "naming", "file.h5")
            h5open(file, "r") do f
                meta = parse_satmetadata(f)
                @test sort(collect(keys(meta))) == ["GEOMINMAX", "GRANULE", "GRING", "METADATA", "ORBITPATH", "QA", "TEMPORALINFORMATION"]
                @test meta["TEMPORALINFORMATION"]["START_DATE"]==round(TrackMatcher.convert_utc(read(f, "Profile_UTC_Time")[1]), Dates.Second)
                @test meta["TEMPORALINFORMATION"]["STOP_DATE"]==round(TrackMatcher.convert_utc(read(f, "Profile_UTC_Time")[end]), Dates.Second)
                @test meta["GRANULE"]["GRANULENAME"] == "file.hdf"
            end
        end
        @testset "atmospheric info" begin
            @test TrackMatcher.atmosphericinfo(cpro_data, lidarprofile.fine, 16, missing, Int32(1)) == invalid
            @test TrackMatcher.atmosphericinfo(cpro_data, Float32[], 16, 10_000, Int32(1)) == invalid
            @test (@test_logs(
                (:warn, "insufficient altitudes for lidar data saved; invalid used for feature in intersections of flight 1"),
                TrackMatcher.atmosphericinfo(cpro_data, lidarprofile.fine, 16, 15_067, Int32(1))
            )) == invalid
            @test (@test_logs(
                (:error, "failed to retrieve atmospheric state for flight 1 at altitude 9977.261; setting to 'invalid'"),
                TrackMatcher.atmosphericinfo(cpro_data, lidarprofile.fine, 42, 10_000, Int32(1))
            )) == invalid
            @test TrackMatcher.atmosphericinfo(cpro_data, lidarprofile.fine, 16, 13960, Int32(1)) == ci
            @test TrackMatcher.atmosphericinfo(cpro_data, lidarprofile.fine, 16, 13959, Int32(1)) == clear
        end
        @testset "extract timespan" begin
            # Test loading of observational data from granules
            @test TrackMatcher.find_timespan(sat_cpro, (file=2, timeindex=1015)) == DataFrame(
                time=[1000:1030], file=[2]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=1, timeindex=4220)) == DataFrame(
                time=[4205:4224, 1:11], file=[1, 2]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=2, timeindex=3)) == DataFrame(
                time=[4212:4224, 1:18], file=[1, 2]
            )
            # Window ends exactly at a granule boundary: no additional granule required
            @test TrackMatcher.find_timespan(sat_cpro, (file=2, timeindex=16)) == DataFrame(
                time=[1:31], file=[2]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=1, timeindex=4209)) == DataFrame(
                time=[4194:4224], file=[1]
            )
            # Window overshoots a granule boundary by exactly one sample
            @test TrackMatcher.find_timespan(sat_cpro, (file=2, timeindex=15)) == DataFrame(
                time=[4224:4224, 1:30], file=[1, 2]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=1, timeindex=4210)) == DataFrame(
                time=[4195:4224, 1:1], file=[1, 2]
            )
            # Overshoot by one sample at the edges of the data set
            @test TrackMatcher.find_timespan(sat_cpro, (file=1, timeindex=15)) == DataFrame(
                time=[1:30], file=[1]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=7, timeindex=4210)) == DataFrame(
                time=[4195:4224], file=[7]
            )
            # Window size is always 2 * dataspan + 1 away from the data set edges
            for (file, timeindex) in ((2, 14), (2, 15), (2, 16), (1, 4209), (1, 4210), (1, 4211))
                span = TrackMatcher.find_timespan(sat_cpro, (; file, timeindex))
                @test sum(length, span.time) == 31
            end
            @test TrackMatcher.find_timespan(sat_cpro, (file=3, timeindex=3), 10_000) ==  DataFrame(
                time=[1:4224, 1:3728, 1:4224, 1:3744, 1:2035],
                file=[1, 2, 3, 4, 5]
            )
            @test TrackMatcher.find_timespan(sat_cpro, (file=6, timeindex=3), 10_000) == DataFrame(
                time=[2195:4224, 1:3744, 1:4224, 1:3728, 1:4224], file=[3, 4, 5, 6, 7]
            )
        end
    end
    @testset "CLay" begin
        clay_empty = CLay([joinpath(@__DIR__, "data", "caliop", "CLay", "CLay_4.h5")],
            timeindex, (15_000, -Inf), 5000, false)
        clay64 = CLay{Float64}(clay_data)
        @testset "data integrity" begin
            @test clay_data.time == utc
            @test clay_data.lat == lat
            @test clay_data.lon == lon
            @test clay_data.layer_top isa Vector{Vector{Float32}} && length(clay_data.layer_top) == 31
            @test clay_data.layer_base isa Vector{Vector{Float32}} && length(clay_data.layer_base) == 31
            @test clay_data.atmos_state isa Vector{Vector{Enum{UInt16}}} && length(clay_data.atmos_state) == 31
            @test clay_data.OD isa Vector{Vector{Union{Missing,Float32}}} && length(clay_data.OD) == 31
            @test clay_data.IWP isa Vector{Vector{Union{Missing,Float32}}} && length(clay_data.IWP) == 31
            @test clay_data.Ttop isa Vector{Vector{Union{Missing,Float32}}} && length(clay_data.Ttop) == 31
            @test clay_data.h_tropo isa Vector{Float32} && length(clay_data.h_tropo) == 31
            @test clay_data.night isa BitVector && length(clay_data.night) == 31
            @test clay_data.averaging isa Vector{Int8} && length(clay_data.averaging) == 31
            @test isempty(clay_empty)
        end
        @testset "data precision" begin
            @test clay64 ≈ clay_data atol = 1e-6
            @test clay64.lat isa Vector{Float64} && clay64.lon isa Vector{Float64} &&
                clay64.layer_top isa Vector{Vector{Float64}} &&
                clay64.layer_base isa Vector{Vector{Float64}} &&
                clay64.OD isa Vector{Vector{Union{Missing,Float64}}} &&
                clay64.IWP isa Vector{Vector{Union{Missing,Float64}}} &&
                clay64.Ttop isa Vector{Vector{Union{Missing,Float64}}} &&
                clay64.h_tropo isa Vector{Float64}
        end
        @testset "error handling" begin
            sat = @test_logs(
                (:error, "ReadError: layer observations could not be read from file, skipping"),
                CLay([joinpath(@__DIR__, "data", "caliop", "incorrect", "CLay.h5")], timeindex, (15_000, -Inf))
            )
            @test isempty(sat)

            @test_throws "DimensionMismatch: all input vectors must have the same length in CLay data" CLay{Float32}(
                [DateTime(2020, 1, 1)],
                Float32[0],
                Float32[0],
                [Float32[7_000, 8_000]],
                [Float32[6_500]],
                [cloud, ci],
                [Float32[0.1, 0.1]],
                [Union{Missing,Float32}[1, 1]],
                [Float32[-40, -39]],
                Float32[10_000],
                BitVector([true]),
                Int8[5]
            )
        end
        @testset "atmospheric info" begin
            @test TrackMatcher.atmosphericinfo(clay_data, 16, missing, "test flight") == invalid
            @test (@test_logs(
                (:error, "failed to retrieve atmospheric state for flight test flight at altitude 10000; setting to 'invalid'"),
                TrackMatcher.atmosphericinfo(clay_data, 42, 10_000, "test flight")
            )) == invalid
            @test TrackMatcher.atmosphericinfo(clay_data, 16, 13989, "test flight") == ci
            @test TrackMatcher.atmosphericinfo(clay_data, 16, 13988, "test flight") == invalid
            @test TrackMatcher.atmosphericinfo(clay_data, 1, 10_000, "test flight") == invalid
            @test TrackMatcher.atmosphericinfo(clay_data, 1, 40_000, "test flight") == invalid
        end
    end
end
