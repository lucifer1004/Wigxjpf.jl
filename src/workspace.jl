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

# Atomic per-thread workspace vector for zero-allocation primitive IEEE floats
# (Float64/Float32/Float16 have zero yield points inside Mwi compute).
# For generic AbstractFloat types (which may allocate/yield), use task_local_storage!
const _WS_LOCK = ReentrantLock()
const _THREAD_WS = _AtomicRef{Vector{WigWorkspace}}([WigWorkspace()])
const _TLS_WS_KEY = :_wigxjpf_task_workspace

function _init_thread_workspaces!()
    return lock(_WS_LOCK) do
        n = max(1, Threads.maxthreadid())
        vec = @atomic :acquire _THREAD_WS.val
        if length(vec) < n
            new_vec = Vector{WigWorkspace}(undef, n)
            for i in eachindex(vec)
                new_vec[i] = vec[i]
            end
            for i in (length(vec) + 1):n
                new_vec[i] = WigWorkspace()
            end
            @atomic :release _THREAD_WS.val = new_vec
        end
        return nothing
    end
end

@inline function _get_workspace(::Type{T} = Float64)::WigWorkspace where {T <: AbstractFloat}
    if T === Float64 || T === Float32 || T === Float16
        tid = Threads.threadid()
        vec = @atomic :acquire _THREAD_WS.val
        if tid <= length(vec)
            @inbounds return vec[tid]
        end
        return _grow_thread_ws!()
    end
    tls = task_local_storage()
    ws = get(tls, _TLS_WS_KEY, nothing)
    if ws === nothing
        ws = WigWorkspace()
        tls[_TLS_WS_KEY] = ws
    end
    return ws::WigWorkspace
end

@noinline function _grow_thread_ws!()
    return lock(_WS_LOCK) do
        # Re-read threadid AFTER lock acquisition so task migration cannot alias another thread!
        tid = Threads.threadid()
        vec = @atomic :acquire _THREAD_WS.val
        if tid > length(vec)
            new_vec = Vector{WigWorkspace}(undef, max(tid, Threads.maxthreadid()))
            for i in eachindex(vec)
                new_vec[i] = vec[i]
            end
            for i in (length(vec) + 1):length(new_vec)
                new_vec[i] = WigWorkspace()
            end
            @atomic :release _THREAD_WS.val = new_vec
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
    max_two_j >= 0 || throw(ArgumentError("max_two_j must be >= 0 (got $max_two_j)"))
    wigner_type ∈ (3, 6, 9) || throw(ArgumentError("wigner_type must be 3, 6, or 9 (got $wigner_type)"))
    _get_prime_table(_max_factorial_for(Int(max_two_j), Int(wigner_type)))
    return nothing
end

wig_table_init(::Type{T}, max_two_j::Integer, wigner_type::Integer) where {T <: AbstractFloat} =
    wig_table_init(max_two_j, wigner_type)

@doc raw"""
    wig_temp_init(max_two_j::Integer)
    wig_temp_init(::Type{T}, max_two_j::Integer)

Pre-size the scratch workspace for `max_two_j` (optional in pure-Julia
`Wigxjpf.jl`; workspaces resize automatically on demand and are thread-safe).
"""
function wig_temp_init(max_two_j::Integer)
    max_two_j >= 0 || throw(ArgumentError("max_two_j must be >= 0 (got $max_two_j)"))
    tbl = _get_prime_table(_max_factorial_for(Int(max_two_j), 9))
    _ensure_workspace!(_get_workspace(Float64), length(tbl.primes))
    return nothing
end

function wig_temp_init(::Type{T}, max_two_j::Integer) where {T <: AbstractFloat}
    max_two_j >= 0 || throw(ArgumentError("max_two_j must be >= 0 (got $max_two_j)"))
    tbl = _get_prime_table(_max_factorial_for(Int(max_two_j), 9))
    _ensure_workspace!(_get_workspace(T), length(tbl.primes))
    return nothing
end

@doc raw"""
    wig_thread_temp_init(max_two_j::Integer)
    wig_thread_temp_init(::Type{T}, max_two_j::Integer)

Pre-size the current thread/task's scratch workspace for `max_two_j`.
"""
wig_thread_temp_init(max_two_j::Integer) = wig_temp_init(max_two_j)
wig_thread_temp_init(::Type{T}, max_two_j::Integer) where {T <: AbstractFloat} =
    wig_temp_init(T, max_two_j)

@doc raw"""
    wig_temp_free()
    wig_temp_free(::Type{T})

No-op for primitive IEEE floats (per-thread workspaces are reused safely);
releases any task-local workspace for generic `AbstractFloat` types.
"""
function wig_temp_free()
    delete!(task_local_storage(), _TLS_WS_KEY)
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
