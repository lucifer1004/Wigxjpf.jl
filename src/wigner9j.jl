# ── Pure-Julia Exact Wigner 9-j Symbol (Johansson & Forssén 2016 Factored 3-Sum)

@inline function _wig9jj_check(
        tj1::Int, tj2::Int, tj3::Int,
        tj4::Int, tj5::Int, tj6::Int,
        tj7::Int, tj8::Int, tj9::Int
    )
    return _tri_valid(tj1, tj2, tj3) &&
        _tri_valid(tj4, tj5, tj6) &&
        _tri_valid(tj7, tj8, tj9) &&
        _tri_valid(tj1, tj4, tj7) &&
        _tri_valid(tj2, tj5, tj8) &&
        _tri_valid(tj3, tj6, tj9)
end

# Factorize integer v > 0 into prime-exponent increments on acc
@inline function _add_int_exp!(acc::Vector{Int32}, tbl::PrimeTable, np::Int, v::Int)
    primes = tbl.primes
    rem_v = v
    @inbounds for ip in 1:np
        p = Int(primes[ip])
        p * p > rem_v && break
        while rem_v % p == 0
            acc[ip] += Int32(1)
            rem_v = div(rem_v, p)
        end
    end
    if rem_v > 1
        lo, hi = 1, np
        @inbounds while lo <= hi
            mid = (lo + hi) >> 1
            pm = Int(primes[mid])
            if pm == rem_v
                acc[mid] += Int32(1)
                break
            elseif pm < rem_v
                lo = mid + 1
            else
                hi = mid - 1
            end
        end
    end
    return acc
end

# Single-pass exact factored 3-sum for 9j using dynamic global minimum exponent
# scaling (zero redundant Pass 1, exact local prime-count pruning per 6j block!)
function _wig9jj_core(
        ::Type{T}, tj1::Int, tj2::Int, tj3::Int,
        tj4::Int, tj5::Int, tj6::Int,
        tj7::Int, tj8::Int, tj9::Int,
        tx_min::Int, tx_max::Int, flip_sign::Bool
    ) where {T <: AbstractFloat}
    max_f = max(
        (tj1 + tj2 + tj3) >> 1, (tj4 + tj5 + tj6) >> 1, (tj7 + tj8 + tj9) >> 1,
        (tj1 + tj4 + tj7) >> 1, (tj2 + tj5 + tj8) >> 1, (tj3 + tj6 + tj9) >> 1,
        (tj1 + tj9 + tx_max) >> 1, (tj4 + tj8 + tx_max) >> 1, (tj2 + tj6 + tx_max) >> 1,
        (tj1 + tj4 + tj8 + tj9) >> 1, (tj8 + tj2 + tj6 + tj4) >> 1, (tj6 + tj9 + tj1 + tj2) >> 1,
        (tj4 + tj7 + tj9 + tx_max) >> 1, (tj7 + tj1 + tx_max + tj8) >> 1,
        (tj2 + tj5 + tj4 + tx_max) >> 1, (tj5 + tj8 + tx_max + tj6) >> 1,
        (tj3 + tj6 + tx_max + tj1) >> 1, (tj9 + tj3 + tj2 + tx_max) >> 1,
        tx_max + 1,
    ) + 1

    tbl = _get_prime_table(max_f)
    np = Int(tbl.n_primes_for[max_f + 1])
    ws = _ensure_workspace!(_get_workspace(T), np)
    fe = tbl.fact_exp

    s1_1 = (tj1 + tj4 + tj7) >> 1
    t1_1 = (tj1 + tj4 + tj8 + tj9) >> 1
    s2_1 = (tj2 + tj5 + tj8) >> 1
    t2_3 = (tj8 + tj2 + tj6 + tj4) >> 1
    s3_1 = (tj3 + tj6 + tj9) >> 1
    t3_2 = (tj6 + tj9 + tj1 + tj2) >> 1
    s1_4 = (tj8 + tj9 + tj7) >> 1
    s2_3 = (tj4 + tj5 + tj6) >> 1
    s3_2 = (tj3 + tj1 + tj2) >> 1

    gmin = ws.min_exp
    e_a = ws.min_exp_a
    e_b = ws.min_exp_b
    e_c = ws.min_exp_c
    rescale_tot = ws.pref_exp
    term_e = ws.term_exp

    total9 = mwi_set_zero!(ws.total9_mwi)
    s1_mwi = ws.s1_mwi
    s2_mwi = ws.s2_mwi
    s3_mwi = ws.s3_mwi
    p12 = ws.prod12_mwi
    p123 = ws.prod123_mwi
    term_mwi = ws.term_mwi

    has_term = false
    for tx in tx_min:2:tx_max
        s1_2 = (tj1 + tj9 + tx) >> 1
        s1_3 = (tj8 + tj4 + tx) >> 1
        t1_2 = (tj4 + tj7 + tj9 + tx) >> 1
        t1_3 = (tj7 + tj1 + tx + tj8) >> 1
        k1_min = max(s1_1, s1_2, s1_3, s1_4)
        k1_max = min(t1_1, t1_2, t1_3)
        k1_min > k1_max && continue

        s2_2 = (tj2 + tx + tj6) >> 1
        s2_4 = (tj4 + tx + tj8) >> 1
        t2_1 = (tj2 + tj5 + tj4 + tx) >> 1
        t2_2 = (tj5 + tj8 + tx + tj6) >> 1
        k2_min = max(s2_1, s2_2, s2_3, s2_4)
        k2_max = min(t2_1, t2_2, t2_3)
        k2_min > k2_max && continue

        s3_3 = (tx + tj6 + tj2) >> 1
        s3_4 = (tx + tj1 + tj9) >> 1
        t3_1 = (tj3 + tj6 + tx + tj1) >> 1
        t3_3 = (tj9 + tj3 + tj2 + tx) >> 1
        k3_min = max(s3_1, s3_2, s3_3, s3_4)
        k3_max = min(t3_1, t3_2, t3_3)
        k3_min > k3_max && continue

        # Tight local prime counts + Tier-1/1.5 Int128/UInt256 inner 6j fast sums!
        np1 = Int(tbl.n_primes_for[k1_max + 2])
        _racah_6j_sum_fast!(
            s1_mwi, e_a, term_mwi, term_e, tbl, np1,
            s1_1, s1_2, s1_3, s1_4, t1_1, t1_2, t1_3, k1_min, k1_max
        )
        s1_mwi.len == 0 && continue

        np2 = Int(tbl.n_primes_for[k2_max + 2])
        _racah_6j_sum_fast!(
            s2_mwi, e_b, term_mwi, term_e, tbl, np2,
            s2_1, s2_2, s2_3, s2_4, t2_1, t2_2, t2_3, k2_min, k2_max
        )
        s2_mwi.len == 0 && continue

        np3 = Int(tbl.n_primes_for[k3_max + 2])
        _racah_6j_sum_fast!(
            s3_mwi, e_c, term_mwi, term_e, tbl, np3,
            s3_1, s3_2, s3_3, s3_4, t3_1, t3_2, t3_3, k3_min, k3_max
        )
        s3_mwi.len == 0 && continue

        # Merge e_a, e_b, e_c over np_x = max prime needed for this tx
        max_x_f = max(k1_max + 1, k2_max + 1, k3_max + 1, s1_2 + 1, s1_3 + 1, s2_2 + 1, tx + 1)
        np_x = Int(tbl.n_primes_for[max_x_f + 1])
        @inbounds for ip in (np1 + 1):np_x
            e_a[ip] = Int32(0)
        end
        @inbounds for ip in 1:np2
            e_a[ip] += e_b[ip]
        end
        @inbounds for ip in 1:np3
            e_a[ip] += e_c[ip]
        end

        _add_tri_exp!(e_a, fe, np_x, tj1, tj9, tx, Int32(1))
        _add_tri_exp!(e_a, fe, np_x, tj4, tj8, tx, Int32(1))
        _add_tri_exp!(e_a, fe, np_x, tj2, tj6, tx, Int32(1))
        _add_int_exp!(e_a, tbl, np_x, tx + 1)

        mwi_mul!(p12, s1_mwi, s2_mwi)
        mwi_mul!(p123, p12, s3_mwi)
        if isodd(tx)
            p123.neg = !p123.neg
        end

        if !has_term
            @inbounds for ip in 1:np_x
                gmin[ip] = e_a[ip]
            end
            @inbounds for ip in (np_x + 1):np
                gmin[ip] = Int32(0)
            end
            mwi_copy!(total9, p123)
            has_term = true
        else
            # Dynamically adjust common minimum exponent gmin without a second pass!
            need_rescale_tot = false
            need_rescale_cur = false
            @inbounds for ip in 1:np_x
                ea = e_a[ip]
                gm = gmin[ip]
                if ea < gm
                    rescale_tot[ip] = gm - ea
                    term_e[ip] = Int32(0)
                    gmin[ip] = ea
                    need_rescale_tot = true
                elseif ea > gm
                    rescale_tot[ip] = Int32(0)
                    term_e[ip] = ea - gm
                    need_rescale_cur = true
                else
                    rescale_tot[ip] = Int32(0)
                    term_e[ip] = Int32(0)
                end
            end
            @inbounds for ip in (np_x + 1):np
                gm = gmin[ip]
                if gm > 0
                    rescale_tot[ip] = gm
                    term_e[ip] = Int32(0)
                    gmin[ip] = Int32(0)
                    need_rescale_tot = true
                elseif gm < 0
                    rescale_tot[ip] = Int32(0)
                    term_e[ip] = -gm
                    need_rescale_cur = true
                else
                    rescale_tot[ip] = Int32(0)
                    term_e[ip] = Int32(0)
                end
            end
            need_rescale_tot && mwi_mul_prime_powers!(total9, tbl, rescale_tot, np)
            need_rescale_cur && mwi_mul_prime_powers!(p123, tbl, term_e, np)
            mwi_add!(total9, p123)
        end
    end
    (!has_term || total9.len == 0) && return zero(T)

    # Combine 6 outer triangle square roots with 2 * gmin[ip]
    pref_e = ws.pref_exp
    @inbounds for ip in 1:np
        pref_e[ip] = Int32(2) * gmin[ip]
    end
    _add_tri_exp!(pref_e, fe, np, tj1, tj2, tj3)
    _add_tri_exp!(pref_e, fe, np, tj4, tj5, tj6)
    _add_tri_exp!(pref_e, fe, np, tj7, tj8, tj9)
    _add_tri_exp!(pref_e, fe, np, tj1, tj4, tj7)
    _add_tri_exp!(pref_e, fe, np, tj2, tj5, tj8)
    _add_tri_exp!(pref_e, fe, np, tj3, tj6, tj9)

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

    mwi_mul_prime_powers!(total9, tbl, num_e, np)
    denom_mwi = mwi_set_one!(ws.denom_mwi)
    mwi_mul_prime_powers!(denom_mwi, tbl, den_e, np)
    rnum_mwi = mwi_set_one!(ws.rad_num_mwi)
    mwi_mul_prime_powers!(rnum_mwi, tbl, rnum_e, np)
    rden_mwi = mwi_set_one!(ws.rad_den_mwi)
    mwi_mul_prime_powers!(rden_mwi, tbl, rden_e, np)

    return _eval_rational_radical(T, total9, denom_mwi, rnum_mwi, rden_mwi, flip_sign)
end

@doc raw"""
    wig9jj([::Type{T}=Float64], two_j1, two_j2, two_j3,
           two_j4, two_j5, two_j6, two_j7, two_j8, two_j9) -> T

Evaluate the Wigner 9-j symbol
``\begin{Bmatrix} j_1 & j_2 & j_3 \\ j_4 & j_5 & j_6 \\ j_7 & j_8 & j_9 \end{Bmatrix}``
in floating-point precision `T` (defaults to `Float64`; supports `Float128`,
`Double64`, `BigFloat`, and any `AbstractFloat` on all platforms) using the
exact prime-factorized triple-sum algorithm of Johansson & Forssén (2016).

All arguments are twice the actual `j` values to represent half-integers exactly.
"""
function wig9jj(
        ::Type{T}, two_j1::Integer, two_j2::Integer, two_j3::Integer,
        two_j4::Integer, two_j5::Integer, two_j6::Integer,
        two_j7::Integer, two_j8::Integer, two_j9::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2, tj3 = Int(two_j1), Int(two_j2), Int(two_j3)
    tj4, tj5, tj6 = Int(two_j4), Int(two_j5), Int(two_j6)
    tj7, tj8, tj9 = Int(two_j7), Int(two_j8), Int(two_j9)
    _wig9jj_check(tj1, tj2, tj3, tj4, tj5, tj6, tj7, tj8, tj9) || return zero(T)

    # Pick the even/odd row-or-column permutation minimizing the x-summation length!
    # Permutation 0 (identity): pairs (1,9), (4,8), (2,6)
    lo0 = max(abs(tj1 - tj9), abs(tj4 - tj8), abs(tj2 - tj6))
    hi0 = min(tj1 + tj9, tj4 + tj8, tj2 + tj6)
    len0 = hi0 - lo0
    len0 < 0 && return zero(T)

    # Permutation 1 (cyclic column shift: cols (2,3,1), even): pairs (2,7), (5,9), (3,4)
    lo1 = max(abs(tj2 - tj7), abs(tj5 - tj9), abs(tj3 - tj4))
    hi1 = min(tj2 + tj7, tj5 + tj9, tj3 + tj4)
    len1 = hi1 - lo1
    len1 < 0 && return zero(T)

    # Permutation 2 (cyclic column shift: cols (3,1,2), even): pairs (3,8), (6,7), (1,5)
    lo2 = max(abs(tj3 - tj8), abs(tj6 - tj7), abs(tj1 - tj5))
    hi2 = min(tj3 + tj8, tj6 + tj7, tj1 + tj5)
    len2 = hi2 - lo2
    len2 < 0 && return zero(T)

    # Permutation 3 (swap col 1 & 2, sign (-1)^Σj): pairs (2,9), (5,7), (1,6)
    lo3 = max(abs(tj2 - tj9), abs(tj5 - tj7), abs(tj1 - tj6))
    hi3 = min(tj2 + tj9, tj5 + tj7, tj1 + tj6)
    len3 = hi3 - lo3
    len3 < 0 && return zero(T)

    # Permutation 4 (swap col 2 & 3, sign (-1)^Σj): pairs (1,8), (4,9), (3,5)
    lo4 = max(abs(tj1 - tj8), abs(tj4 - tj9), abs(tj3 - tj5))
    hi4 = min(tj1 + tj8, tj4 + tj9, tj3 + tj5)
    len4 = hi4 - lo4
    len4 < 0 && return zero(T)

    # Permutation 5 (swap col 1 & 3, sign (-1)^Σj): pairs (3,7), (6,8), (2,4)
    lo5 = max(abs(tj3 - tj7), abs(tj6 - tj8), abs(tj2 - tj4))
    hi5 = min(tj3 + tj7, tj6 + tj8, tj2 + tj4)
    len5 = hi5 - lo5
    len5 < 0 && return zero(T)

    best_len = min(len0, len1, len2, len3, len4, len5)
    odd_sum = isodd((tj1 + tj2 + tj3 + tj4 + tj5 + tj6 + tj7 + tj8 + tj9) >> 1)

    if best_len == len0
        return _wig9jj_core(T, tj1, tj2, tj3, tj4, tj5, tj6, tj7, tj8, tj9, lo0, hi0, false)
    elseif best_len == len1
        return _wig9jj_core(T, tj2, tj3, tj1, tj5, tj6, tj4, tj8, tj9, tj7, lo1, hi1, false)
    elseif best_len == len2
        return _wig9jj_core(T, tj3, tj1, tj2, tj6, tj4, tj5, tj9, tj7, tj8, lo2, hi2, false)
    elseif best_len == len3
        return _wig9jj_core(T, tj2, tj1, tj3, tj5, tj4, tj6, tj8, tj7, tj9, lo3, hi3, odd_sum)
    elseif best_len == len4
        return _wig9jj_core(T, tj1, tj3, tj2, tj4, tj6, tj5, tj7, tj9, tj8, lo4, hi4, odd_sum)
    else
        return _wig9jj_core(T, tj3, tj2, tj1, tj6, tj5, tj4, tj9, tj8, tj7, lo5, hi5, odd_sum)
    end
end

@inline wig9jj(
    two_j1::Integer, two_j2::Integer, two_j3::Integer,
    two_j4::Integer, two_j5::Integer, two_j6::Integer,
    two_j7::Integer, two_j8::Integer, two_j9::Integer
) =
    wig9jj(Float64, two_j1, two_j2, two_j3, two_j4, two_j5, two_j6, two_j7, two_j8, two_j9)
