# ── Zero-Allocation Multi-Word Integer (Mwi) Arithmetic ──────────────────────

"""
    Mwi

Mutable, reusable arbitrary-precision signed integer stored in little-endian
`UInt64` limbs (`len == 0` represents zero). Designed for zero heap allocations
in WIGXJPF prime-factorized exact Racah summations.
"""
mutable struct Mwi
    limbs::Vector{UInt64}
    len::Int
    neg::Bool
end

Mwi(cap::Int = 8) = Mwi(zeros(UInt64, max(4, cap)), 0, false)

@inline function _mwi_ensure!(x::Mwi, n::Int)
    if length(x.limbs) < n
        resize!(x.limbs, max(n, 2 * length(x.limbs)))
    end
    return x
end

@inline function mwi_set_zero!(x::Mwi)
    x.len = 0
    x.neg = false
    return x
end

@inline function mwi_set_one!(x::Mwi, neg::Bool = false)
    _mwi_ensure!(x, 1)
    @inbounds x.limbs[1] = UInt64(1)
    x.len = 1
    x.neg = neg
    return x
end

@inline function mwi_set_u64!(x::Mwi, v::UInt64, neg::Bool = false)
    if v == 0
        x.len = 0
        x.neg = false
        return x
    end
    _mwi_ensure!(x, 1)
    @inbounds x.limbs[1] = v
    x.len = 1
    x.neg = neg
    return x
end

@inline function mwi_copy!(dst::Mwi, src::Mwi)
    n = src.len
    _mwi_ensure!(dst, n)
    @inbounds for i in 1:n
        dst.limbs[i] = src.limbs[i]
    end
    dst.len = n
    dst.neg = src.neg
    return dst
end

# Bit-shift Mwi left by `bits` (exact multiplication by 2^bits in O(limbs) ops!)
@inline function mwi_shl!(x::Mwi, bits::Int)
    (x.len == 0 || bits <= 0) && return x
    word_shift = bits >> 6
    bit_shift = bits & 63
    n = x.len
    limbs = x.limbs
    if bit_shift == 0
        new_n = n + word_shift
        _mwi_ensure!(x, new_n)
        limbs = x.limbs
        @inbounds for i in n:-1:1
            limbs[i + word_shift] = limbs[i]
        end
        @inbounds for i in 1:word_shift
            limbs[i] = UInt64(0)
        end
        x.len = new_n
        return x
    end
    rshift = 64 - bit_shift
    top_carry = @inbounds limbs[n] >> rshift
    new_n = n + word_shift + (top_carry != 0 ? 1 : 0)
    _mwi_ensure!(x, new_n)
    limbs = x.limbs
    if top_carry != 0
        @inbounds limbs[new_n] = top_carry
    end
    @inbounds for i in n:-1:2
        limbs[i + word_shift] = (limbs[i] << bit_shift) | (limbs[i - 1] >> rshift)
    end
    @inbounds limbs[1 + word_shift] = limbs[1] << bit_shift
    @inbounds for i in 1:word_shift
        limbs[i] = UInt64(0)
    end
    x.len = new_n
    return x
end

# Multiply Mwi in-place by UInt64 scalar using native 64×64 -> 128 bit carry
@inline function mwi_mul_u64!(x::Mwi, factor::UInt64)
    n = x.len
    (n == 0 || factor == 1) && return x
    if factor == 0
        x.len = 0
        x.neg = false
        return x
    end
    limbs = x.limbs
    if n == 1
        @inbounds prod = UInt128(limbs[1]) * UInt128(factor)
        @inbounds limbs[1] = prod % UInt64
        hi = (prod >> 64) % UInt64
        if hi != 0
            _mwi_ensure!(x, 2)
            @inbounds x.limbs[2] = hi
            x.len = 2
        end
        return x
    end
    f128 = UInt128(factor)
    carry = UInt64(0)
    @inbounds for i in 1:n
        prod = UInt128(limbs[i]) * f128 + UInt128(carry)
        limbs[i] = prod % UInt64
        carry = (prod >> 64) % UInt64
    end
    if carry != 0
        _mwi_ensure!(x, n + 1)
        @inbounds x.limbs[n + 1] = carry
        x.len = n + 1
    end
    return x
end

# Multiply Mwi in-place by ∏_{ip=1}^{np} primes[ip]^exps[ip] (for exps[ip] > 0):
# - p == 2 (ip == 1) handled in O(limbs) via bit-shift mwi_shl!
# - odd primes p >= 3 use precomputed UInt64 prime-power table + UInt128 batching!
function mwi_mul_prime_powers!(x::Mwi, tbl::PrimeTable, exps::Vector{Int32}, np::Int)
    (x.len == 0 || np == 0) && return x
    @inbounds e2 = Int(exps[1])
    primes = tbl.primes
    limits = tbl.mul_limit
    poff = tbl.pow_offset
    pmax = tbl.pow_max_e
    pvals = tbl.pow_vals

    acc = UInt64(1)
    @inbounds for ip in 2:np
        e = exps[ip]
        e <= 0 && continue
        if e == Int32(1)
            p = UInt64(primes[ip])
            if acc <= limits[ip]
                acc *= p
            else
                mwi_mul_u64!(x, acc)
                acc = p
            end
        else
            me = pmax[ip]
            off = poff[ip]
            while e > me
                mwi_mul_u64!(x, pvals[off + me])
                e -= me
            end
            pf = pvals[off + e]
            prod = UInt128(acc) * UInt128(pf)
            if (prod >> 64) == 0
                acc = prod % UInt64
            else
                mwi_mul_u64!(x, acc)
                acc = pf
            end
        end
    end
    acc > 1 && mwi_mul_u64!(x, acc)
    e2 > 0 && mwi_shl!(x, e2)
    return x
end

# Multiply dst = a * b (dst must not alias a or b)
function mwi_mul!(dst::Mwi, a::Mwi, b::Mwi)
    na, nb = a.len, b.len
    if na == 0 || nb == 0
        dst.len = 0
        dst.neg = false
        return dst
    end
    n = na + nb
    _mwi_ensure!(dst, n)
    dl = dst.limbs
    al = a.limbs
    bl = b.limbs
    @inbounds for i in 1:n
        dl[i] = UInt64(0)
    end
    @inbounds for i in 1:na
        ai = UInt128(al[i])
        carry = UInt64(0)
        for j in 1:nb
            idx = i + j - 1
            prod = ai * UInt128(bl[j]) + UInt128(dl[idx]) + UInt128(carry)
            dl[idx] = prod % UInt64
            carry = (prod >> 64) % UInt64
        end
        dl[i + nb] = carry
    end
    len = n
    @inbounds while len > 0 && dl[len] == 0
        len -= 1
    end
    dst.len = len
    dst.neg = (len > 0) && (a.neg != b.neg)
    return dst
end

# Unsigned magnitude comparison: -1 if |a| < |b|, 0 if |a| == |b|, +1 if |a| > |b|
@inline function _mwi_cmp_mag(a::Mwi, b::Mwi)
    na, nb = a.len, b.len
    na != nb && return na < nb ? -1 : 1
    al, bl = a.limbs, b.limbs
    @inbounds for i in na:-1:1
        ai, bi = al[i], bl[i]
        ai != bi && return ai < bi ? -1 : 1
    end
    return 0
end

# Unsigned in-place a += b
function _mwi_add_mag!(a::Mwi, b::Mwi)
    na, nb = a.len, b.len
    n = max(na, nb)
    _mwi_ensure!(a, n + 1)
    al, bl = a.limbs, b.limbs
    carry = UInt64(0)
    @inbounds for i in 1:n
        ai = i <= na ? al[i] : UInt64(0)
        bi = i <= nb ? bl[i] : UInt64(0)
        s = UInt128(ai) + UInt128(bi) + UInt128(carry)
        al[i] = s % UInt64
        carry = (s >> 64) % UInt64
    end
    if carry != 0
        @inbounds al[n + 1] = carry
        a.len = n + 1
    else
        a.len = n
    end
    return a
end

# Unsigned in-place a = |a| - |b| assuming |a| >= |b|
function _mwi_sub_mag_ge!(a::Mwi, b::Mwi)
    na, nb = a.len, b.len
    al, bl = a.limbs, b.limbs
    borrow = UInt64(0)
    @inbounds for i in 1:na
        ai = al[i]
        bi = i <= nb ? bl[i] : UInt64(0)
        diff = UInt128(ai) - UInt128(bi) - UInt128(borrow)
        al[i] = diff % UInt64
        borrow = (diff >> 127) % UInt64
    end
    len = na
    @inbounds while len > 0 && al[len] == 0
        len -= 1
    end
    a.len = len
    len == 0 && (a.neg = false)
    return a
end

# Unsigned in-place a = |b| - |a| assuming |b| > |a|
function _mwi_sub_mag_lt!(a::Mwi, b::Mwi)
    na, nb = a.len, b.len
    _mwi_ensure!(a, nb)
    al, bl = a.limbs, b.limbs
    borrow = UInt64(0)
    @inbounds for i in 1:nb
        bi = bl[i]
        ai = i <= na ? al[i] : UInt64(0)
        diff = UInt128(bi) - UInt128(ai) - UInt128(borrow)
        al[i] = diff % UInt64
        borrow = (diff >> 127) % UInt64
    end
    len = nb
    @inbounds while len > 0 && al[len] == 0
        len -= 1
    end
    a.len = len
    return a
end

# Signed in-place a += b
function mwi_add!(a::Mwi, b::Mwi)
    b.len == 0 && return a
    if a.len == 0
        return mwi_copy!(a, b)
    end
    if a.neg == b.neg
        _mwi_add_mag!(a, b)
    else
        c = _mwi_cmp_mag(a, b)
        if c == 0
            a.len = 0
            a.neg = false
        elseif c > 0
            _mwi_sub_mag_ge!(a, b)
        else
            _mwi_sub_mag_lt!(a, b)
            a.neg = b.neg
        end
    end
    return a
end

# ── Exact Mantissa + Binary Exponent Extraction (Never Overflows Float64!) ───

# Extract `(mantissa::Float64, exp2::Int)` such that `x ≈ mantissa * 2^exp2`
# with full 53-bit IEEE-754 precision (0.5 ULP) and ZERO overflow even for 10,000-bit Mwi!
function mwi_to_mantissa_exp(::Type{Float64}, x::Mwi)
    n = x.len
    n == 0 && return 0.0, 0
    limbs = x.limbs
    @inbounds if n == 1
        v = Float64(limbs[1])
        return x.neg ? -v : v, 0
    elseif n == 2
        hi = limbs[2]
        lo = limbs[1]
        lz = leading_zeros(hi)
        # Shift top 64 significant bits into a UInt64 for faithful Float64 rounding
        if lz == 0
            top64 = hi
            rem_bits = lo
            shift = 64
        else
            top64 = (hi << lz) | (lo >> (64 - lz))
            rem_bits = lo << lz
            shift = 64 - lz
        end
        # Sticky bit in LSB of top64 for round-to-nearest-even
        if rem_bits != 0
            top64 |= UInt64(1)
        end
        v = Float64(top64)
        return (x.neg ? -v : v), shift
    else
        hi = limbs[n]
        mid = limbs[n - 1]
        lz = leading_zeros(hi)
        if lz == 0
            top64 = hi
            sticky = mid != 0
            shift = 64 * (n - 1)
        else
            top64 = (hi << lz) | (mid >> (64 - lz))
            sticky = (mid << lz) != 0
            shift = 64 * (n - 1) - lz
        end
        if !sticky
            for i in 1:(n - 2)
                if limbs[i] != 0
                    sticky = true
                    break
                end
            end
        end
        sticky && (top64 |= UInt64(1))
        v = Float64(top64)
        return (x.neg ? -v : v), shift
    end
end

# Generic high-precision extraction (Float128, Double64, BigFloat, Arb, etc.):
# accumulates top limbs scaled to [1, 2) with exact binary exponent `exp2`!
function mwi_to_mantissa_exp(::Type{T}, x::Mwi) where {T <: AbstractFloat}
    n = x.len
    n == 0 && return zero(T), 0
    limbs = x.limbs
    # Number of 64-bit limbs needed to exceed precision(T) + 64 guard bits
    prec_bits = try
        precision(T)
    catch
        128
    end
    n_take = min(n, cld(prec_bits + 64, 64))
    inv2_64 = ldexp(one(T), -64)
    acc = zero(T)
    @inbounds for i in (n - n_take + 1):n
        acc = acc * inv2_64 + T(limbs[i])
    end
    # acc equals value * 2^(-64*(n - 1))
    exp2 = 64 * (n - 1)
    return (x.neg ? -acc : acc), exp2
end

# Compute exact signed value of `S / D * sqrt(P / Q)` in type `T` with full
# exponent tracking (zero intermediate overflow/underflow even for 1e-300..1e300!).
function _eval_rational_radical(
        ::Type{T}, S::Mwi, D::Mwi, P::Mwi, Q::Mwi,
        flip_sign::Bool
    ) where {T <: AbstractFloat}
    S.len == 0 && return zero(T)
    s_m, s_e = mwi_to_mantissa_exp(T, S)
    d_m, d_e = mwi_to_mantissa_exp(T, D)
    p_m, p_e = mwi_to_mantissa_exp(T, P)
    q_m, q_e = mwi_to_mantissa_exp(T, Q)

    # Make sqrt exponent difference even: p_e - q_e = 2 * half_e + rem
    de_rad = p_e - q_e
    if isodd(de_rad)
        p_m *= T(2)
        de_rad -= 1
    end
    half_e = de_rad >> 1
    val = (s_m / d_m) * sqrt(p_m / q_m)
    if flip_sign
        val = -val
    end
    return ldexp(val, (s_e - d_e) + half_e)
end
