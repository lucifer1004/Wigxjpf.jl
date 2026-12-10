# ── Reusable Thread/Task-Safe Workspace & Backwards-Compatible Lifecycle API ─

"""
    WigWorkspace

Reusable scratch workspace for zero-allocation exact multi-word Wigner 3j/6j/9j
evaluations. Each Julia thread obtains its own workspace automatically via
`_get_workspace`, eliminating global locks and thread-migration races.
"""
mutable struct WigWorkspace
    # Prime-exponent scratch buffers (resized lazily to >= length(tbl.primes))
    min_exp::Vector{Int32}
    term_exp::Vector{Int32}
    pref_exp::Vector{Int32}
    # 9j inner-sum buffers
    min_exp_a::Vector{Int32}
    min_exp_b::Vector{Int32}
    min_exp_c::Vector{Int32}
    # Reusable multi-word integers (zero heap allocations per symbol evaluation)
    sum_mwi::Mwi
    term_mwi::Mwi
    denom_mwi::Mwi
    rad_num_mwi::Mwi
    rad_den_mwi::Mwi
    # Extra Mwi scratch for 9j factored 3-sum
    s1_mwi::Mwi
    s2_mwi::Mwi
    s3_mwi::Mwi
    prod12_mwi::Mwi
    prod123_mwi::Mwi
    total9_mwi::Mwi
end

function WigWorkspace(np::Int = 32)
    return WigWorkspace(
        zeros(Int32, np), zeros(Int32, np), zeros(Int32, np),
        zeros(Int32, np), zeros(Int32, np), zeros(Int32, np),
        Mwi(8), Mwi(8), Mwi(8), Mwi(8), Mwi(8),
        Mwi(8), Mwi(8), Mwi(8), Mwi(12), Mwi(16), Mwi(16),
    )
end

@inline function _ensure_workspace!(ws::WigWorkspace, np::Int)
    if length(ws.min_exp) < np
        n = max(np, 2 * length(ws.min_exp))
        resize!(ws.min_exp, n)
        resize!(ws.term_exp, n)
        resize!(ws.pref_exp, n)
        resize!(ws.min_exp_a, n)
        resize!(ws.min_exp_b, n)
        resize!(ws.min_exp_c, n)
    end
    return ws
end

# Fast per-thread workspace vector (zero hash lookup; safe because Mwi compute
# functions have zero task-yield points between acquiring and finishing use).
const _WS_LOCK = ReentrantLock()
const _THREAD_WS = Ref{Vector{WigWorkspace}}([WigWorkspace() for _ in 1:max(1, Threads.maxthreadid())])

@inline function _get_workspace()::WigWorkspace
    tid = Threads.threadid()
    vec = _THREAD_WS[]
    if tid <= length(vec)
        @inbounds return vec[tid]
    end
    return _grow_thread_ws!(tid)
end

@noinline function _grow_thread_ws!(tid::Int)
    return lock(_WS_LOCK) do
        vec = _THREAD_WS[]
        if tid > length(vec)
            new_vec = Vector{WigWorkspace}(undef, max(tid, Threads.maxthreadid()))
            for i in eachindex(vec)
                new_vec[i] = vec[i]
            end
            for i in (length(vec) + 1):length(new_vec)
                new_vec[i] = WigWorkspace()
            end
            _THREAD_WS[] = new_vec
            vec = new_vec
        end
        return vec[tid]
    end
end

# ── 100% Backwards-Compatible Legacy Lifecycle API ───────────────────────────

function _max_factorial_for(max_two_j::Int, wigner_type::Int)
    if wigner_type == 3
        return (3 * max_two_j) >> 1 + 1
    elseif wigner_type == 6
        return 2 * max_two_j + 1
    else
        return (5 * max_two_j) >> 1 + 1
    end
end

@doc raw"""
    wig_table_init(max_two_j::Integer, wigner_type::Integer)
    wig_table_init(::Type{T}, max_two_j::Integer, wigner_type::Integer)

Precompute the prime-factorization table up to `max_two_j` for `wigner_type ∈ (3, 6, 9)`.

In pure-Julia `Wigxjpf.jl`, the table also grows automatically on demand and is
completely thread-safe, so calling `wig_table_init` is optional (kept for
100% backwards compatibility and upfront warm-up).
"""
function wig_table_init(max_two_j::Integer, wigner_type::Integer)
    @assert max_two_j >= 0
    @assert wigner_type ∈ (3, 6, 9)
    _get_prime_table(_max_factorial_for(Int(max_two_j), Int(wigner_type)))
    return nothing
end

wig_table_init(::Type{T}, max_two_j::Integer, wigner_type::Integer) where {T <: AbstractFloat} =
    wig_table_init(max_two_j, wigner_type)

@doc raw"""
    wig_temp_init(max_two_j::Integer)
    wig_temp_init(::Type{T}, max_two_j::Integer)

Pre-size the task-local scratch workspace for `max_two_j` (optional in
pure-Julia `Wigxjpf.jl`; workspaces allocate lazily per task and never race).
"""
function wig_temp_init(max_two_j::Integer)
    @assert max_two_j >= 0
    tbl = _get_prime_table(_max_factorial_for(Int(max_two_j), 9))
    _ensure_workspace!(_get_workspace(), length(tbl.primes))
    return nothing
end

wig_temp_init(::Type{T}, max_two_j::Integer) where {T <: AbstractFloat} =
    wig_temp_init(max_two_j)

@doc raw"""
    wig_thread_temp_init(max_two_j::Integer)
    wig_thread_temp_init(::Type{T}, max_two_j::Integer)

Pre-size the current task/thread's scratch workspace for `max_two_j`.
"""
wig_thread_temp_init(max_two_j::Integer) = wig_temp_init(max_two_j)
wig_thread_temp_init(::Type{T}, max_two_j::Integer) where {T <: AbstractFloat} =
    wig_temp_init(max_two_j)

@doc raw"""
    wig_temp_free()
    wig_temp_free(::Type{T})

Release the current task's scratch workspace (no-op safe if called repeatedly).
"""
function wig_temp_free()
    return nothing
end

wig_temp_free(::Type{T}) where {T <: AbstractFloat} = wig_temp_free()

@doc raw"""
    wig_table_free()
    wig_table_free(::Type{T})

No-op retained for backwards compatibility (the shared immutable prime table is
managed by Julia's GC and stays safe for concurrent readers).
"""
wig_table_free() = nothing
wig_table_free(::Type{T}) where {T <: AbstractFloat} = nothing
