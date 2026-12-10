# ── Pure-Julia Exact Wigner 3-j Symbol ───────────────────────────────────────

# Exact Float64 factorial table for n = 0..170 (170! = 7.26e306 < typemax(Float64))
const _FACT_F64 = let
    f = Vector{Float64}(undef, 171)
    f[1] = 1.0
    for n in 1:170
        f[n + 1] = f[n] * Float64(n)
    end
    f
end

@inline function _wig3jj_check(
        tj1::Int, tj2::Int, tj3::Int,
        tm1::Int, tm2::Int, tm3::Int
    )
    (tj1 < 0 || tj2 < 0 || tj3 < 0) && return false
    (tm1 < -tj1 || tm1 > tj1 || tm2 < -tj2 || tm2 > tj2 || tm3 < -tj3 || tm3 > tj3) && return false
    (tm1 + tm2 + tm3 != 0) && return false
    # Parity checks: (tj_i - tm_i) even and (tj1 + tj2 + tj3) even
    (((tj1 - tm1) | (tj2 - tm2) | (tj3 - tm3) | (tj1 + tj2 + tj3)) & 1) != 0 && return false
    # Triangle inequalities
    (tj1 + tj2 < tj3 || tj1 + tj3 < tj2 || tj2 + tj3 < tj1) && return false
    return true
end

# Tier-1 hardware Int128 binomial fast path for Float64 (zero allocations, exact 1-2 ULP)
@inline function _wig3jj_fast_f64(
        a1::Int, a2::Int, a3::Int, J::Int,
        p1::Int, q1::Int, p2::Int, q2::Int, p3::Int, q3::Int,
        kmin::Int, kmax::Int, flip_sign::Bool
    )
    S = Int128(0)
    neg_k = isodd(kmin)
    @inbounds for k in kmin:kmax
        t = Int128(_binom_u64(a1, k)) * Int128(_binom_u64(a2, q1 - k)) *
            Int128(_binom_u64(a3, p2 - k))
        S = neg_k ? (S - t) : (S + t)
        neg_k = !neg_k
    end
    S == 0 && return 0.0
    # Balanced Float64 factorial ratios (J + 1 <= 170 => every factor in _FACT_F64, zero overflow!)
    @inbounds begin
        r1 = (_FACT_F64[p1 + 1] / _FACT_F64[J + 2]) * (_FACT_F64[q1 + 1] / _FACT_F64[a1 + 1])
        r2 = (_FACT_F64[p2 + 1] / _FACT_F64[a2 + 1]) * (_FACT_F64[q2 + 1] / _FACT_F64[a3 + 1])
        r3 = _FACT_F64[p3 + 1] * _FACT_F64[q3 + 1]
    end
    rad = sqrt(r1 * r2 * r3)
    if !isfinite(rad) || rad == 0.0
        # Rare extreme scale fallback to exact Mwi
        return _wig3jj_mwi(Float64, a1, a2, a3, J, p1, q1, p2, q2, p3, q3, kmin, kmax, flip_sign)
    end
    val = Float64(S) * rad
    return flip_sign ? -val : val
end

# Tier-2 exact Johansson-Forssén (2016) prime-factorized Mwi path (any j, any AbstractFloat)
function _wig3jj_mwi(
        ::Type{T}, a1::Int, a2::Int, a3::Int, J::Int,
        p1::Int, q1::Int, p2::Int, q2::Int, p3::Int, q3::Int,
        kmin::Int, kmax::Int, flip_sign::Bool
    ) where {T <: AbstractFloat}
    max_f = J + 1
    tbl = _get_prime_table(max_f)
    np = Int(tbl.n_primes_for[max_f + 1])
    ws = _ensure_workspace!(_get_workspace(T), np)

    fe = tbl.fact_exp
    max_e = ws.min_exp   # stores max denominator exponent across k = kmin..kmax
    term_e = ws.term_exp
    pref_e = ws.pref_exp

    d2 = a2 - q1 # = j3 - j2 + m1
    d3 = a3 - p2 # = j3 - j1 - m2

    # Restrict k-sum prime loops strictly to primes <= max factorial inside k-sum!
    max_k_arg = max(kmax, a1 - kmin, q1 - kmin, p2 - kmin, kmax + d2, kmax + d3)
    np_sum = Int(tbl.n_primes_for[max_k_arg + 1])

    # Pass 1: find maximum prime exponent among all 6-factorial denominators
    @inbounds for ip in 1:np_sum
        max_e[ip] = typemin(Int32)
    end
    @inbounds for ip in (np_sum + 1):np
        max_e[ip] = Int32(0)
    end
    @inbounds for k in kmin:kmax
        c0 = k + 1
        c1 = a1 - k + 1
        c2 = q1 - k + 1
        c3 = p2 - k + 1
        c4 = k + d2 + 1
        c5 = k + d3 + 1
        @simd for ip in 1:np_sum
            e = fe[ip, c0] + fe[ip, c1] + fe[ip, c2] + fe[ip, c3] + fe[ip, c4] + fe[ip, c5]
            max_e[ip] = max(max_e[ip], e)
        end
    end

    # Pass 2: exact signed Mwi Racah sum
    sum_mwi = mwi_set_zero!(ws.sum_mwi)
    term_mwi = ws.term_mwi
    neg_k = isodd(kmin)
    @inbounds for k in kmin:kmax
        c0 = k + 1
        c1 = a1 - k + 1
        c2 = q1 - k + 1
        c3 = p2 - k + 1
        c4 = k + d2 + 1
        c5 = k + d3 + 1
        @simd for ip in 1:np_sum
            term_e[ip] = max_e[ip] - (
                fe[ip, c0] + fe[ip, c1] + fe[ip, c2] +
                    fe[ip, c3] + fe[ip, c4] + fe[ip, c5]
            )
        end
        mwi_set_one!(term_mwi, neg_k)
        mwi_mul_prime_powers!(term_mwi, tbl, term_e, np_sum)
        mwi_add!(sum_mwi, term_mwi)
        neg_k = !neg_k
    end
    sum_mwi.len == 0 && return zero(T)

    # Combine prefactor prime exponents with -2 * max_e[ip] and split rational / radical
    # Reuse pref_e (num), term_e (den), min_exp_a (rad_num), min_exp_b (rad_den)
    den_e = ws.term_exp
    rnum_e = ws.min_exp_a
    rden_e = ws.min_exp_b

    ia1, ia2, ia3, iJ1 = a1 + 1, a2 + 1, a3 + 1, J + 2
    ip1, iq1, ip2, iq2, ip3, iq3 = p1 + 1, q1 + 1, p2 + 1, q2 + 1, p3 + 1, q3 + 1
    @inbounds for ip in 1:np
        tot = (
            fe[ip, ia1] + fe[ip, ia2] + fe[ip, ia3] +
                fe[ip, ip1] + fe[ip, iq1] + fe[ip, ip2] + fe[ip, iq2] +
                fe[ip, ip3] + fe[ip, iq3] - fe[ip, iJ1]
        ) - Int32(2) * max_e[ip]
        q = div(tot, Int32(2))
        r = tot - Int32(2) * q
        pref_e[ip] = q > 0 ? q : Int32(0)
        den_e[ip] = q < 0 ? -q : Int32(0)
        rnum_e[ip] = r > 0 ? Int32(1) : Int32(0)
        rden_e[ip] = r < 0 ? Int32(1) : Int32(0)
    end

    mwi_mul_prime_powers!(sum_mwi, tbl, pref_e, np)
    denom_mwi = mwi_set_one!(ws.denom_mwi)
    mwi_mul_prime_powers!(denom_mwi, tbl, den_e, np)
    rnum_mwi = mwi_set_one!(ws.rad_num_mwi)
    mwi_mul_prime_powers!(rnum_mwi, tbl, rnum_e, np)
    rden_mwi = mwi_set_one!(ws.rad_den_mwi)
    mwi_mul_prime_powers!(rden_mwi, tbl, rden_e, np)

    return _eval_rational_radical(T, sum_mwi, denom_mwi, rnum_mwi, rden_mwi, flip_sign)
end

@doc raw"""
    wig3jj([::Type{T}=Float64], two_j1, two_j2, two_j3, two_m1, two_m2, two_m3) -> T

Evaluate the Wigner 3-j symbol
``\begin{pmatrix} j_1 & j_2 & j_3 \\ m_1 & m_2 & m_3 \end{pmatrix}``
in floating-point precision `T` (defaults to `Float64`; supports `Float128`,
`Double64`, `BigFloat`, and any `AbstractFloat` on all platforms).

All arguments are twice the actual `j` or `m` values to represent half-integers
exactly.
"""
function wig3jj(
        ::Type{T}, two_j1::Integer, two_j2::Integer, two_j3::Integer,
        two_m1::Integer, two_m2::Integer, two_m3::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2, tj3 = Int(two_j1), Int(two_j2), Int(two_j3)
    tm1, tm2, tm3 = Int(two_m1), Int(two_m2), Int(two_m3)
    _wig3jj_check(tj1, tj2, tj3, tm1, tm2, tm3) || return zero(T)

    a1 = (tj1 + tj2 - tj3) >> 1
    a2 = (tj1 - tj2 + tj3) >> 1
    a3 = (-tj1 + tj2 + tj3) >> 1
    J = (tj1 + tj2 + tj3) >> 1
    p1 = (tj1 + tm1) >> 1
    q1 = (tj1 - tm1) >> 1
    p2 = (tj2 + tm2) >> 1
    q2 = (tj2 - tm2) >> 1
    p3 = (tj3 + tm3) >> 1
    q3 = (tj3 - tm3) >> 1

    kmin = max(0, q1 - a2, p2 - a3)
    kmax = min(a1, q1, p2)
    kmin > kmax && return zero(T)

    flip_sign = isodd((tj1 - tj2 - tm3) >> 1)

    if T === Float64 && J <= 169 && a1 <= _BINOM_MAX_N && a2 <= _BINOM_MAX_N && a3 <= _BINOM_MAX_N
        @inbounds bits = _BINOM_MAX_BITS[a1 + 1] + _BINOM_MAX_BITS[a2 + 1] +
            _BINOM_MAX_BITS[a3 + 1] + (64 - leading_zeros(UInt64(kmax - kmin + 1)))
        if bits <= 125
            return _wig3jj_fast_f64(
                a1, a2, a3, J, p1, q1, p2, q2, p3, q3,
                kmin, kmax, flip_sign
            )
        end
    end

    return _wig3jj_mwi(T, a1, a2, a3, J, p1, q1, p2, q2, p3, q3, kmin, kmax, flip_sign)
end

@inline wig3jj(
    two_j1::Integer, two_j2::Integer, two_j3::Integer,
    two_m1::Integer, two_m2::Integer, two_m3::Integer
) =
    wig3jj(Float64, two_j1, two_j2, two_j3, two_m1, two_m2, two_m3)
