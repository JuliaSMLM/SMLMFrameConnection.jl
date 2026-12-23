"""
    compress_connectID!(connectID::Vector{Int32})

Make `connectID` consists of the set of integers `1:length(unique(connectID))``
"""
function compress_connectID!(connectID::Vector{Int64})
    # Force `connectID` to consist of the integers 
    # `1:length(unique(connectID))` without skipping any integers.
    ids = sort!(unique(connectID))
    map!(id -> searchsortedfirst(ids, id), connectID, connectID)

    return connectID
end

"""
    connectID = compress_connectID(connectID::Vector{Int32})

Make `connectID` consists of the set of integers `1:length(unique(connectID))``
"""
function compress_connectID(connectID::Vector{Int64})
    return compress_connectID!(deepcopy(connectID))
end