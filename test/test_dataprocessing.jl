@testset "conversions" begin
    # Define input data
    t_pre2010 = 60612.03728585648
    t_post2010 = 190102.00791336806
    t_1000ms = 120205.0310648125
    @testset "UTC" begin
        @test TrackMatcher.convert_utc(t_pre2010) == DateTime(2006,6,12,0,53,41,498)
        @test TrackMatcher.convert_utc(t_post2010) == DateTime(2019,1,2,0,11,23,715)
        # Test correct time processing, if rounding would lead to 1000ms
        @test TrackMatcher.convert_utc(t_1000ms) == DateTime(2012,2,5,0,44,44,0)
    end
    @testset "earth radius" begin
        @test TrackMatcher.earthradius(Float32(0.)) ≈ 6.378137e6 atol=0.5
        @test TrackMatcher.earthradius(Float16(30)) ≈ 6.372824e6 atol=0.5
        @test TrackMatcher.earthradius(Float32(30)) ≈ 6.372824e6 atol=0.5
        @test TrackMatcher.earthradius(Float64(30)) ≈ 6.372824e6 atol=0.5
        @test typeof(TrackMatcher.earthradius(Float16(30))) == Float64
        @test typeof(TrackMatcher.earthradius(Float32(30))) == Float64
        @test typeof(TrackMatcher.earthradius(Float64(30))) == Float64
        @test TrackMatcher.earthradius(Float32(45)) ≈ 6.367489e6 atol=0.5
        @test TrackMatcher.earthradius(Float32(60)) ≈ 6.362132e6 atol=0.5
        @test TrackMatcher.earthradius(Float32(90)) ≈ 6.356752e6 atol=0.5
    end
    @testset "units" begin
        @test TrackMatcher.ft2m(Float32(1000.)) ≈ Float32(304.8)
        @test TrackMatcher.ft2m(Float64(1000.)) ≈ Float64(304.8)
        @test typeof(TrackMatcher.ft2m(Float32(1000.))) == Float32
        @test typeof(TrackMatcher.ft2m(Float64(1000.))) == Float64
        @test TrackMatcher.ft2m(missing) === missing
        @test TrackMatcher.ft2m(Float32(40_000.)) ≈ 12192.0
        @test TrackMatcher.ftpmin2mps(Float32(100.)) ≈ 0.508
        @test TrackMatcher.ftpmin2mps(Float64(100.)) ≈ 0.508
        @test typeof(TrackMatcher.ftpmin2mps(Float32(100.))) == Float32
        @test typeof(TrackMatcher.ftpmin2mps(Float64(100.))) == Float64
        @test TrackMatcher.ftpmin2mps(missing) === missing
        @test TrackMatcher.ftpmin2mps(Float32(6000.)) ≈ 30.48
        @test TrackMatcher.knot2mps(Float32(10.)) ≈ 5.14444
        @test TrackMatcher.knot2mps(Float64(10.)) ≈ 5.14444 atol=5e-6
        @test typeof(TrackMatcher.knot2mps(Float32(10.))) == Float32
        @test typeof(TrackMatcher.knot2mps(Float64(10.))) == Float64
        @test TrackMatcher.knot2mps(missing) === missing
        @test TrackMatcher.knot2mps(Float32(180.)) ≈ 92.59992
    end
    @testset "helper functions" begin
        # Test data/setup
        input_df = DataFrame(
            lat=[1.00, 1.00, 1.00, 1.00, 1.00, 2.00, 3.00],
            lon=[1.00, 1.00, 1.00000001, 1.00, 1.00, 2.50, 4.00]
        )
        output_df = copy(input_df)
        TrackMatcher.remdup!(output_df, false)
        # Run testset
        @test TrackMatcher.trim_vec!(collect(1:10), 5) == collect(1:5)
        @test TrackMatcher.trim_vec!(collect(1:10), 11) == collect(1:10)
        @test size(output_df) == (4, 2)
        @test output_df.lat == [1.0, nextfloat(1.0), 2.0, 3.0]
        @test output_df.lon == input_df.lon[[1,3,6,7]]
    end
end
