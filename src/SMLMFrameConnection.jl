module SMLMFrameConnection

using SMLMData
import SMLMData: AbstractSMLMConfig, AbstractSMLMInfo
using Hungarian
using NearestNeighbors
using Optim
using StatsBase
using Statistics

export frameconnect, defineidealFC, combinelocalizations
export FrameConnectConfig, FrameConnectInfo
export CalibrationConfig, CalibrationResult

include("structdefinitions.jl")
include("connectinfo.jl")
include("precluster.jl")
include("defineidealFC.jl")
include("organizeclusters.jl")
include("computeclusterinfo.jl")
include("estimateparams.jl")
include("estimatedensities.jl")
include("linking.jl")
include("compress_connectID.jl")
include("combinelocalizations.jl")
include("calibration.jl")
include("frameconnect.jl")


end