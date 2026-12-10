# ── Prime Factorization Table & Exact Binomial Lookup Table ──────────────────

# Exact binomial table C(n, k) for 0 <= k <= n <= 66 (C(66, 33) = 7.22e18 < 2^63).
# Flat column-major storage: row k+1, col n+1 for cache-local access.
const _BINOM_MAX_N = 66
const _BINOM_TABLE = let
    tbl = zeros(UInt64, _BINOM_MAX_N + 1, _BINOM_MAX_N + 1)
    for n in 0:_BINOM_MAX_N
        tbl[1, n + 1] = UInt64(1)
        tbl[n + 1, n + 1] = UInt64(1)
        for k in 1:(n - 1)
            tbl[k + 1, n + 1] = tbl[k, n] + tbl[k + 1, n]
        end
    end
    tbl
end

# Bit-length upper bound of C(n, k) for fast Int128 overflow check (0 <= n <= 66).
const _BINOM_MAX_BITS = let
    bits = zeros(Int, _BINOM_MAX_N + 1)
    for n in 0:_BINOM_MAX_N
        v = _BINOM_TABLE[(n >> 1) + 1, n + 1]
        bits[n + 1] = 64 - leading_zeros(v)
    end
    bits
end

@inline function _binom_u64(n::Int, k::Int)
    @inbounds return _BINOM_TABLE[k + 1, n + 1]
end

"""
    PrimeTable

Immutable precomputed prime table and column-major factorial prime-exponent
table `fact_exp[ip, n + 1] = v_{p_ip}(n!)` for `0 <= n <= max_fact`.
"""
struct PrimeTable
    max_fact::Int
    primes::Vector{Int32}
    # fact_exp[ip, n + 1] = exponent of primes[ip] in n!
    fact_exp::Matrix{Int32}
    # n_primes_for[n + 1] = number of primes p <= n
    n_primes_for::Vector{Int32}
    # max_mul_limit[ip] = typemax(UInt64) ÷ UInt64(primes[ip]) for batched multiply
    mul_limit::Vector{UInt64}
    # Precomputed powers p^e < 2^64 for every prime (eliminates inner while loops!)
    pow_offset::Vector{Int32}
    pow_max_e::Vector{Int32}
    pow_vals::Vector{UInt64}
end

function _sieve_primes(n::Int)
    n < 2 && return Int32[]
    is_prime = trues(n)
    is_prime[1] = false
    r = isqrt(n)
    @inbounds for p in 2:r
        if is_prime[p]
            for m in (p * p):p:n
                is_prime[m] = false
            end
        end
    end
    primes = Int32[]
    @inbounds for p in 2:n
        is_prime[p] && push!(primes, Int32(p))
    end
    return primes
end

function build_prime_table(max_fact::Int)
    mf = max(16, max_fact)
    primes = _sieve_primes(mf)
    np = length(primes)
    fact_exp = zeros(Int32, np, mf + 1)
    n_primes_for = zeros(Int32, mf + 1)
    mul_limit = Vector{UInt64}(undef, np)

    @inbounds for ip in 1:np
        p = Int(primes[ip])
        mul_limit[ip] = div(typemax(UInt64), UInt64(p))
        # Legendre's formula incrementally across n = 1..mf
        for n in 1:mf
            # v_p(n!) = v_p((n-1)!) + v_p(n)
            e = fact_exp[ip, n]
            if n % p == 0
                q = n
                while q % p == 0
                    e += Int32(1)
                    q = div(q, p)
                end
            end
            fact_exp[ip, n + 1] = e
        end
    end

    cnt = Int32(0)
    @inbounds for n in 0:mf
        if cnt < np && Int(primes[cnt + 1]) <= n
            cnt += Int32(1)
        end
        n_primes_for[n + 1] = cnt
    end

    # Precompute flat prime-power table: pow_vals[pow_offset[ip] + e] == p^e for 1 <= e <= pow_max_e[ip]
    pow_offset = Vector{Int32}(undef, np)
    pow_max_e = Vector{Int32}(undef, np)
    pow_vals = UInt64[]
    sizehint!(pow_vals, 4 * np)
    @inbounds for ip in 1:np
        pow_offset[ip] = Int32(length(pow_vals))
        p = UInt64(primes[ip])
        lim = mul_limit[ip]
        v = p
        e = Int32(1)
        push!(pow_vals, v)
        while v <= lim
            v *= p
            e += Int32(1)
            push!(pow_vals, v)
        end
        pow_max_e[ip] = e
    end

    return PrimeTable(
        mf, primes, fact_exp, n_primes_for, mul_limit,
        pow_offset, pow_max_e, pow_vals
    )
end

mutable struct _AtomicRef{T}
    @atomic val::T
end

const _GLOBAL_TABLE_LOCK = ReentrantLock()
const _GLOBAL_PRIME_TABLE = _AtomicRef{PrimeTable}(build_prime_table(64))

@inline function _get_prime_table(needed_fact::Int)
    tbl = @atomic :acquire _GLOBAL_PRIME_TABLE.val
    if needed_fact <= tbl.max_fact
        return tbl
    end
    return _grow_prime_table!(needed_fact)
end

@noinline function _grow_prime_table!(needed_fact::Int)
    return lock(_GLOBAL_TABLE_LOCK) do
        tbl = @atomic :acquire _GLOBAL_PRIME_TABLE.val
        if needed_fact > tbl.max_fact
            new_max = max(needed_fact, 2 * tbl.max_fact)
            tbl = build_prime_table(new_max)
            @atomic :release _GLOBAL_PRIME_TABLE.val = tbl
        end
        return tbl
    end
end
