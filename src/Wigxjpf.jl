module Wigxjpf

include("prime_table.jl")
include("mwi.jl")
include("workspace.jl")
include("wigner3j.jl")
include("wigner6j.jl")
include("wigner9j.jl")
include("recurrence.jl")

function __init__()
    _init_thread_workspaces!()
    return nothing
end

export wig_table_init, wig_temp_init, wig_thread_temp_init,
    wig3jj, wig6jj, wig9jj,
    wig3jj_all_j3, wig3jj_all_j3!,
    wig6jj_all_j6, wig6jj_all_j6!,
    wig_table_free, wig_temp_free

end
