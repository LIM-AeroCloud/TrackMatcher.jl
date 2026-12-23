@testset "data checks" begin
    @testset "withinlimits: hemisphere checks" begin
        # Area with only western hemisphere longitudes (all negative)
        area = (latmin=-10.0f0, latmax=10.0f0,
                elonmin=NaN32, elonmax=NaN32,
                wlonmin=-120.0f0, wlonmax=-60.0f0)
        track = (lat=Float32[5.0, 0.0, -5.0], lon=Float32[-90.0, -100.0, -80.0])
        result = TrackMatcher.withinlimits(area, track)
        @test result == [true, true, true]
        # Area with only eastern hemisphere longitudes (all positive)
        area = (latmin=-10.0f0, latmax=10.0f0,
                elonmin=60.0f0, elonmax=120.0f0,
                wlonmin=NaN32, wlonmax=NaN32)
        track = (lat=Float32[5.0, 0.0, -5.0], lon=Float32[90.0, 100.0, 80.0])
        result = TrackMatcher.withinlimits(area, track)
        @test result == [true, true, true]
    end
    @testset "withinlimits: antimeridian crossing" begin
        # Area with BOTH eastern and western hemisphere longitudes (crosses antimeridian)
        area = (latmin=-10.0f0, latmax=10.0f0,
                elonmin=100.0f0, elonmax=180.0f0,
                wlonmin=-180.0f0, wlonmax=-100.0f0)

        # Track with points in eastern hemisphere, western hemisphere, and outside
        track = (lat=Float32[0.0, 5.0, -5.0, 15.0, 0.0],
                 lon=Float32[140.0, -140.0, 150.0, 5.0, -170.0])
        result = TrackMatcher.withinlimits(area, track)

        @test result[1] == true   # 140.0 is in eastern range [100, 180]
        @test result[2] == true   # -140.0 is in western range [-180, -100]
        @test result[3] == true   # 150.0 is in eastern range
        @test result[4] == false  # 5.0 is outside both ranges
        @test result[5] == true   # -170.0 is in western range

        # Test tolerance parameter with antimeridian-crossing area
        area = (latmin=0.0f0, latmax=10.0f0,
                elonmin=100.0f0, elonmax=180.0f0,
                wlonmin=-180.0f0, wlonmax=-100.0f0)

        # Points just outside the area should be accepted with tolerance
        track = (lat=Float32[5.0, 5.0, 5.0, 5.0],
                 lon=Float32[99.5, 180.5, -99.5, -180.5])

        result_no_tol = TrackMatcher.withinlimits(area, track, 0.0)
        result_with_tol = TrackMatcher.withinlimits(area, track, 1.0)

        @test result_no_tol == [false, false, false, false]
        @test result_with_tol == [true, true, true, true]
    end

    @testset "withinlimits: closure" begin
        # Test the closure-returning version of withinlimits
        area = (latmin=-10.0f0, latmax=10.0f0,
                elonmin=100.0f0, elonmax=180.0f0,
                wlonmin=-180.0f0, wlonmax=-100.0f0)

        filter_fn = TrackMatcher.withinlimits(area, 0.1)
        track = (lat=Float32[0.0, 5.0], lon=Float32[140.0, -140.0])
        result = filter_fn(track)

        @test result == [true, true]
    end

    @testset "lonextrema" begin
        # Test eastern only
        lon_e = Float32[10.0, 50.0, 90.0]
        emin, emax, wmin, wmax = TrackMatcher.lonextrema(lon_e)
        @test emin ≈ 10.0f0
        @test emax ≈ 90.0f0
        @test isnan(wmin) && isnan(wmax)

        # Test western only
        lon_w = Float32[-170.0, -120.0, -30.0]
        emin, emax, wmin, wmax = TrackMatcher.lonextrema(lon_w)
        @test isnan(emin) && isnan(emax)
        @test wmin ≈ -170.0f0
        @test wmax ≈ -30.0f0

        # Test both hemispheres (antimeridian crossing)
        lon_both = Float32[-170.0, -100.0, 100.0, 170.0]
        emin, emax, wmin, wmax = TrackMatcher.lonextrema(lon_both)
        @test emin ≈ 100.0f0
        @test emax ≈ 170.0f0
        @test wmin ≈ -170.0f0
        @test wmax ≈ -100.0f0
    end

    @testset "closest_points" begin
        # Test closest_points through a realistic haversine distance scenario
        # This simulates finding the two closest track points to an intersection

        using Distances

        # Create a simple north-south flight path
        lat_track = Float32[20.0, 21.0, 22.0, 23.0, 24.0]
        lon_track = Float32[-100.0, -100.0, -100.0, -100.0, -100.0]

        # Test case 1: Intersection near the start of track
        # Calculate distances from each track point to a point near the first track point
        X_start = (20.1f0, -100.0f0)
        d_start = [Distances.haversine((lat, lon), X_start) for (lat, lon) in zip(lat_track, lon_track)]
        m1_s, m2_s = TrackMatcher.closest_points(d_start)
        @test m1_s == 1  # Closest is first point
        @test m2_s == 2  # Next closest is second point

        # Test case 2: Intersection near the end of track (exercises elseif m1 == length(arr) branch)
        # This is the uncovered case we're testing
        X_end = (23.9f0, -100.0f0)
        d_end = [Distances.haversine((lat, lon), X_end) for (lat, lon) in zip(lat_track, lon_track)]
        m1_e, m2_e = TrackMatcher.closest_points(d_end)
        @test m1_e == length(lat_track)  # Closest is last point
        @test m2_e == length(lat_track) - 1  # Next closest is second-to-last

        # Test case 3: Intersection in the middle of track
        X_mid = (22.0f0, -100.0f0)
        d_mid = [Distances.haversine((lat, lon), X_mid) for (lat, lon) in zip(lat_track, lon_track)]
        m1_m, m2_m = TrackMatcher.closest_points(d_mid)
        @test m1_m == 3  # Closest is middle point
        # Second closest could be either neighbor, depending on exact distances
        @test m2_m in [2, 4]
    end

    @testset "findflex" begin
        # findflex identifies inflection points (peaks/valleys) and returns ranges
        # between consecutive flex points that have length > 1

        # Case 1: Strictly monotonic 5-element sequence
        # flex points: [1, 5], gap = 4 > 1 -> one range
        x1 = Float32[1.0, 2.0, 3.0, 4.0, 5.0]
        flex1 = TrackMatcher.findflex(x1)
        @test length(flex1) == 1
        @test flex1[1].range == 1:5

        # Case 2: 3-point monotonic sequence
        # flex points: [1, 3], gap = 2 > 1 -> one range
        x2 = Float32[1.0, 2.0, 3.0]
        flex2 = TrackMatcher.findflex(x2)
        @test length(flex2) == 1
        @test flex2[1].range == 1:3

        # Case 3: 2-point sequence (edge case)
        # flex points: [1, 2], gap = 1, NOT > 1 -> no ranges
        x3 = Float32[1.0, 2.0]
        flex3 = TrackMatcher.findflex(x3)
        @test length(flex3) == 0
    end
end
