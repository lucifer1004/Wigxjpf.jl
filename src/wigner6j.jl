# ── Pure-Julia Exact Wigner 6-j Symbol ───────────────────────────────────────

@inline function _tri_valid(ta::Int, tb::Int, tc::Int)
    (ta < 0 || tb < 0 || tc < 0) && return false
    isodd(ta + tb + tc) && return false
    return (ta + tb >= tc) && (ta + tc >= tb) && (tb + tc >= ta)
end

@inline function _wig6jj_check(tj1::Int, tj2::Int, tj3::Int,
                               tj4::Int, tj5::Int, tj6::Int)
    return _tri_valid(tj1, tj2, tj3) &&
           _tri_valid(tj1, tj5, tj6) &&
           _tri_valid(tj4, tj2, tj6) &&
           _tri_valid(tj4, tj5, tj3)
end

@inline function _tri_f64(ta::Int, tb::Int, tc::Int)
    a = (ta + tb - tc) >> 1
    b = (ta - tb + tc) >> 1
    c = (-ta + tb + tc) >> 1
    s = (ta + tb + tc) >> 1
    @inbounds return (_FACT_F64[a + 1] * _FACT_F64[b + 1] * _FACT_F64[c + 1]) /
                     _FACT_F64[s + 2]
end

# Tier-1 hardware Int128 binomial fast path for Float64 6j
@inline function _wig6jj_fast_f64(tj1::Int, tj2::Int, tj3::Int,
                                  tj4::Int, tj5::Int, tj6::Int,
                                  sa::Int, sb::Int, sc::Int, sd::Int,
                                  t1::Int, t2::Int, t3::Int,
                                  kmin::Int, kmax::Int)
    d1 = t1 - sa
    d2 = t2 - sb
    d3 = t3 - sc
    S = Int128(0)
    neg_k = isodd(kmin)
    sd1 = sd + 1
    @inbounds for k in kmin:kmax
        term = Int128(_binom_u64(k + 1, sd1)) *
               Int128(_binom_u64(d1, k - sa)) *
               Int128(_binom_u64(d2, k - sb)) *
               Int128(_binom_u64(d3, k - sc))
        S = neg_k ? (S - term) : (S + term)
        neg_k = !neg_k
    end
    S == 0 && return 0.0
    # Compute exact prefactor in Float64 (all triangles <= 1, all factorials <= 66!)
    tri_prod = _tri_f64(tj1, tj2, tj3) * _tri_f64(tj1, tj5, tj6) *
               _tri_f64(tj4, tj2, tj6) * _tri_f64(tj4, tj5, tj3)
    @inbounds ratio = _FACT_F64[sd1 + 1] /
                      (_FACT_F64[d1 + 1] * _FACT_F64[d2 + 1] * _FACT_F64[d3 + 1])
    return Float64(S) * (sqrt(tri_prod) * ratio)
end

# Shared exact prime-factorized 6j Racah sum into `(sum_mwi, min_e)` (used by both 6j & 9j!)
# Evaluates Σ_{k=kmin}^{kmax} (-1)^k (k+1)! / [(k-s1)!(k-s2)!(k-s3)!(k-s4)!(t1-k)!(t2-k)!(t3-k)!]
# = sum_mwi * ∏_{ip=1}^{np} p_ip^{min_e[ip]}
function _racah_6j_sum_mwi!(sum_mwi::Mwi, min_e::Vector{Int32}, term_mwi::Mwi,
                            term_e::Vector{Int32}, tbl::PrimeTable, np::Int,
                            s1::Int, s2::Int, s3::Int, s4::Int,
                            t1::Int, t2::Int, t3::Int,
                            kmin::Int, kmax::Int)
    fe = tbl.fact_exp
    @inbounds for ip in 1:np
        min_e[ip] = typemax(Int32)
    end
    @inbounds for k in kmin:kmax
        ck = k + 2
        c1 = k - s1 + 1
        c2 = k - s2 + 1
        c3 = k - s3 + 1
        c4 = k - s4 + 1
        d1 = t1 - k + 1
        d2 = t2 - k + 1
        d3 = t3 - k + 1
        for ip in 1:np
            e = fe[ip, ck] - (fe[ip, c1] + fe[ip, c2] + fe[ip, c3] + fe[ip, c4] +
                              fe[ip, d1] + fe[ip, d2] + fe[ip, d3])
            e < min_e[ip] && (min_e[ip] = e)
        end
    end

    mwi_set_zero!(sum_mwi)
    neg_k = isodd(kmin)
    @inbounds for k in kmin:kmax
        ck = k + 2
        c1 = k - s1 + 1
        c2 = k - s2 + 1
        c3 = k - s3 + 1
        c4 = k - s4 + 1
        d1 = t1 - k + 1
        d2 = t2 - k + 1
        d3 = t3 - k + 1
        for ip in 1:np
            e = fe[ip, ck] - (fe[ip, c1] + fe[ip, c2] + fe[ip, c3] + fe[ip, c4] +
                              fe[ip, d1] + fe[ip, d2] + fe[ip, d3])
            term_e[ip] = e - min_e[ip]
        end
        mwi_set_one!(term_mwi, neg_k)
        mwi_mul_prime_powers!(term_mwi, tbl, term_e, np)
        mwi_add!(sum_mwi, term_mwi)
        neg_k = !neg_k
    end
    return sum_mwi
end

@inline function _add_tri_exp!(acc::Vector{Int32}, fe::Matrix{Int32}, np::Int,
                               ta::Int, tb::Int, tc::Int, mult::Int32 = Int32(1))
    ia = ((ta + tb - tc) >> 1) + 1
    ib = ((ta - tb + tc) >> 1) + 1
    ic = ((-ta + tb + tc) >> 1) + 1
    is1 = ((ta + tb + tc) >> 1) + 2
    @inbounds for ip in 1:np
        acc[ip] += mult * (fe[ip, ia] + fe[ip, ib] + fe[ip, ic] - fe[ip, is1])
    end
    return acc
end

function _wig6jj_mwi(::Type{T}, tj1::Int, tj2::Int, tj3::Int,
                     tj4::Int, tj5::Int, tj6::Int,
                     s1::Int, s2::Int, s3::Int, s4::Int,
                     t1::Int, t2::Int, t3::Int,
                     kmin::Int, kmax::Int) where {T<:AbstractFloat}
    max_f = max(kmax + 1, s1 + 1, s2 + 1, s3 + 1, s4 + 1)
    tbl = _get_prime_table(max_f)
    np = Int(tbl.n_primes_for[max_f + 1])
    ws = _ensure_workspace!(_get_workspace(), np)

    sum_mwi = _racah_6j_sum_mwi!(ws.sum_mwi, ws.min_exp, ws.term_mwi, ws.term_exp,
                                 tbl, np, s1, s2, s3, s4, t1, t2, t3, kmin, kmax)
    sum_mwi.len == 0 && return zero(T)

    fe = tbl.fact_exp
    min_e = ws.min_exp
    pref_e = ws.pref_exp
    @inbounds for ip in 1:np
        pref_e[ip] = Int32(2) * min_e[ip]
    end
    _add_tri_exp!(pref_e, fe, np, tj1, tj2, tj3)
    _add_tri_exp!(pref_e, fe, np, tj1, tj5, tj6)
    _add_tri_exp!(pref_e, fe, np, tj4, tj2, tj6)
    _add_tri_exp!(pref_e, fe, np, tj4, tj5, tj3)

    num_e = ws.min_exp_c
    den_e = ws.term_exp
    rnum_e = ws.min_exp_a
    rden_e = ws.min_exp_b
    @inbounds for ip in 1:np
        tot = pref_e[ip]
        q = div(tot, Int32(2))
        r = tot - Int32(2) * q
        num_e[ip] = q > 0 ? q : Int32(0)
        den_e[ip] = q < 0 ? -q : Int32(0)
        rnum_e[ip] = r > 0 ? Int32(1) : Int32(0)
        rden_e[ip] = r < 0 ? Int32(1) : Int32(0)
    end

    mwi_mul_prime_powers!(sum_mwi, tbl, num_e, np)
    denom_mwi = mwi_set_one!(ws.denom_mwi)
    mwi_mul_prime_powers!(denom_mwi, tbl, den_e, np)
    rnum_mwi = mwi_set_one!(ws.rad_num_mwi)
    mwi_mul_prime_powers!(rnum_mwi, tbl, rnum_e, np)
    rden_mwi = mwi_set_one!(ws.rad_den_mwi)
    mwi_mul_prime_powers!(rden_mwi, tbl, rden_e, np)

    return _eval_rational_radical(T, sum_mwi, denom_mwi, rnum_mwi, rden_mwi, false)
end

@doc raw"""
    wig6jj([::Type{T}=Float64], two_j1, two_j2, two_j3, two_j4, two_j5, two_j6) -> T

Evaluate the Wigner 6-j symbol
``\begin{Bmatrix} j_1 & j_2 & j_3 \\ j_4 & j_5 & j_6 \end{Bmatrix}``
in floating-point precision `T` (defaults to `Float64`; supports `Float128`,
`Double64`, `BigFloat`, and any `AbstractFloat` on all platforms).

All arguments are twice the actual `j` values to represent half-integers exactly.
"""
function wig6jj(::Type{T}, two_j1::Integer, two_j2::Integer, two_j3::Integer,
                two_j4::Integer, two_j5::Integer, two_j6::Integer) where {T<:AbstractFloat}
    tj1, tj2, tj3 = Int(two_j1), Int(two_j2), Int(two_j3)
    tj4, tj5, tj6 = Int(two_j4), Int(two_j5), Int(two_j6)
    _wig6jj_check(tj1, tj2, tj3, tj4, tj5, tj6) || return zero(T)

    s1 = (tj1 + tj2 + tj3) >> 1
    s2 = (tj1 + tj5 + tj6) >> 1
    s3 = (tj4 + tj2 + tj6) >> 1
    s4 = (tj4 + tj5 + tj3) >> 1
    t1 = (tj1 + tj2 + tj4 + tj5) >> 1
    t2 = (tj2 + tj3 + tj5 + tj6) >> 1
    t3 = (tj3 + tj1 + tj6 + tj4) >> 1

    kmin = max(s1, s2, s3, s4)
    kmax = min(t1, t2, t3)
    kmin > kmax && return zero(T)

    if T === Float64 && kmax + 1 <= _BINOM_MAX_N
        # Pick sd = kmin = max(s1..s4) so binom(k+1, sd+1) stays minimal!
        sa, sb, sc, sd = if kmin == s4
            s1, s2, s3, s4
        elseif kmin == s1
            s4, s2, s3, s1
        elseif kmin == s2
            s1, s4, s3, s2
        else
            s1, s2, s4, s3
        end
        d1 = t1 - sa
        d2 = t2 - sb
        d3 = t3 - sc
        if d1 <= _BINOM_MAX_N && d2 <= _BINOM_MAX_N && d3 <= _BINOM_MAX_N
            # Tight upper bound on binom(kmax+1, sd+1)
            b_top = min(sd + 1, kmax - sd)
            top_bits = b_top == 0 ? 1 : (64 - leading_zeros(_binom_u64(kmax + 1, b_top)))
            @inbounds bits = top_bits + _BINOM_MAX_BITS[d1 + 1] +
                             _BINOM_MAX_BITS[d2 + 1] + _BINOM_MAX_BITS[d3 + 1] +
                             (64 - leading_zeros(UInt64(kmax - kmin + 1)))
            if bits <= 125
                return _wig6jj_fast_f64(tj1, tj2, tj3, tj4, tj5, tj6,
                                        sa, sb, sc, sd, t1, t2, t3, kmin, kmax)
            end
        end
    end

    return _wig6jj_mwi(T, tj1, tj2, tj3, tj4, tj5, tj6,
                       s1, s2, s3, s4, t1, t2, t3, kmin, kmax)
end

@inline wig6jj(two_j1::Integer, two_j2::Integer, two_j3::Integer,
               two_j4::Integer, two_j5::Integer, two_j6::Integer) =
    wig6jj(Float64, two_j1, two_j2, two_j3, two_j4, two_j5, two_j6)
