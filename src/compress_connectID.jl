"""
    compress_connectID!(connectID::Vector{Int32})

Make `connectID` consists of the set of integers `1:length(unique(connectID))``
"""
function compress_connectID!(connectID::Vector{Int64})
    # Force `connectID` to consist of the integers 
    # `1:length(unique(connectID))` without skipping any integers.
    # The IDs may be sparse, so nothing is allocated over their range.
    sortindices = sortperm(connectID)
    newID = 0
    previous = 0
    for i in sortindices
        if newID == 0 || connectID[i] != previous
            newID += 1
            previous = connectID[i]
        end
        connectID[i] = newID
    end

    return connectID
end

"""
    connectID = compress_connectID(connectID::Vector{Int32})

Make `connectID` consists of the set of integers `1:length(unique(connectID))``
"""
function compress_connectID(connectID::Vector{Int64})
    return compress_connectID!(deepcopy(connectID))
end