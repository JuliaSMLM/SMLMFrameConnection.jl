using Test, SMLMFrameConnection, SMLMData
include("test_helpers.jl")

@testset "Types" begin
    @testset "FrameConnectInfo" begin
        # Create minimal test data
        emitters = [SMLMData.Emitter2DFit{Float64}(
            5.0, 5.0, 1000.0, 10.0, 0.02, 0.02, 0.0, 10.0, 1.0, 1, 1, 1, 1
        )]
        camera = SMLMData.IdealCamera(1:64, 1:64, 0.1)
        smld = BasicSMLD(emitters, camera, 1, 1, Dict{String,Any}())

        info = FrameConnectInfo{Float64}(
            smld, 10, 5, 5, 0, 0.5, 0.01, 0.05, 0.02, 1.5, :lap, 3, nothing, [0.8, 0.1], 1.1
        )

        @test info isa FrameConnectInfo{Float64}
        @test info.connected === smld
        @test info.n_input == 10
        @test info.n_tracks == 5
        @test info.n_combined == 5
        @test info.n_filtered == 0
        @test info.k_off == 0.5
        @test info.p_miss == 0.05
        @test info.k_off_sigma == 0.01 && info.p_miss_sigma == 0.02
        @test info.elapsed_s == 1.5
        @test info.algorithm == :lap
        @test info.n_preclusters == 3
        @test info.calibration === nothing
        @test info.gap_probabilities == [0.8, 0.1]
        @test info.uncertainty_scale == 1.1
    end
end
