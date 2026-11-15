# Globally used test data
flight = FlightSet(volpe=joinpath(@__DIR__, "data", "volpe"))
flight64 = FlightSet{Float64}(volpe=joinpath(@__DIR__, "data", "volpe"))
t0 = now()
flight_empty = FlightSet()
cloud = CloudSet(joinpath(@__DIR__, "data", "cloud"))

cpro_src = joinpath(@__DIR__, "data", "caliop", "CPro")
clay_src = joinpath(@__DIR__, "data", "caliop", "CLay")
sat_cpro = SatSet(cpro_src, type=cpro)
sat_clay = SatSet(clay_src, type=clay)
sat_clay.granules
sat_cpro.granules

timeindex = [2035:2065]
lidarprofile = TrackMatcher.get_lidarheights((15_000, -Inf), Float32)
cpro = CPro([joinpath(@__DIR__, "data", "caliop", "CPro", "4_05kmCPro_V1-23.h5")], timeindex, lidarprofile)
clay = CLay([joinpath(@__DIR__, "data", "caliop", "CLay", "4_05kmCLay_V1-23.h5")], timeindex, (15_000, -Inf))
