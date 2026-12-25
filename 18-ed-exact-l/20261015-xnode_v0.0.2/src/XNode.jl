module XNode
using LinearAlgebra
using Serialization
using SHA
using TOML
include("partition.jl")
include("operator.jl")
include("vector.jl")
include("action.jl")
include("shards.jl")
export ChannelSpec, Tile, RankLayout, OwnerPartition, owner_partition, partition_channels,
       channel_specs, channel_costs, local_length, global_length, pack_owned!, unpack_owned!,
       RankOperator, compile_rank, memory_report, rank_scratch, local_mul!,
       AbstractTransport, SerialTransport, DistContext, DistVector, allreduce_sum,
       transport_rank, transport_size, allgather_packed!, packed_workspace,
       DistributedAction, choose_partition, write_shards, read_shard
end
