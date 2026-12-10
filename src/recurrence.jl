# ── Schulten–Gordon (1975) Bidirectional Three-Term Recurrences (3-j & 6-j) ──
# Evaluates ALL Wigner 3-j or 6-j symbols across their allowed range in O(j)
# flops with exponential stability (inward from both wings + 2-point overlap).

@inline function _sg_A(::Type{T}, j1::T, j2::T, m3::T, j3::T) where {T <: AbstractFloat}
    j3_sq = j3 * j3
    d12 = j1 - j2
    s12 = j1 + j2 + one(T)
    f1 = j3_sq - d12 * d12
    f2 = s12 * s12 - j3_sq
    f3 = j3_sq - m3 * m3
    (f1 > zero(T) && f2 > zero(T) && f3 > zero(T)) || return zero(T)
    # Factored sqrt avoids degree-6 overflow on Float32 for large j
    return sqrt(f1) * sqrt(f2) * sqrt(f3)
end

@inline function _sg_B(
        ::Type{T}, j1::T, j2::T, m1::T, m2::T, m3::T, j3::T
    ) where {T <: AbstractFloat}
    return -(T(2) * j3 + one(T)) * (
        j1 * (j1 + one(T)) * m3 - j2 * (j2 + one(T)) * m3 -
            j3 * (j3 + one(T)) * (m2 - m1)
    )
end

@inline function _sg_thresholds(::Type{T}) where {T <: AbstractFloat}
    # ~floatmax(T)^(1/4) guarantees ratio & branch rescaling never overflow!
    hi = ldexp(one(T), max(4, exponent(floatmax(T)) >> 2))
    return hi, one(T) / hi
end

@doc raw"""
    wig3jj_all_j3!(out::AbstractVector{T}, two_j1, two_j2, two_m1, two_m2) -> (two_j3_min, two_j3_max)

Evaluate ALL Wigner 3-j symbols
``\begin{pmatrix} j_1 & j_2 & j_3 \\ m_1 & m_2 & -(m_1 + m_2) \end{pmatrix}``
for `two_j3 = two_j3_min : 2 : two_j3_max` in `O(j)` flops using the
bidirectional three-term recurrence of Schulten & Gordon (1975, *J. Math. Phys.*
**16**, 1961–1970).

Writes results into `out[1:n]` where `n = (two_j3_max - two_j3_min) ÷ 2 + 1`,
with `out[k]` holding `two_j3 = two_j3_min + 2 * (k - 1)`. Returns
`(two_j3_min, two_j3_max)` (or `(1, -1)` if no valid `j3` exists).
"""
function wig3jj_all_j3!(
        out::AbstractVector{T}, two_j1::Integer, two_j2::Integer,
        two_m1::Integer, two_m2::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2 = Int(two_j1), Int(two_j2)
    tm1, tm2 = Int(two_m1), Int(two_m2)
    if tj1 < 0 || tj2 < 0 || tm1 < -tj1 || tm1 > tj1 || tm2 < -tj2 || tm2 > tj2 ||
            (((tj1 - tm1) | (tj2 - tm2)) & 1) != 0
        return (1, -1)
    end
    tm3 = -(tm1 + tm2)
    tj3_min = max(abs(tj1 - tj2), abs(tm3))
    tj3_max = tj1 + tj2
    tj3_min > tj3_max && return (1, -1)

    n = ((tj3_max - tj3_min) >> 1) + 1
    length(out) >= n ||
        throw(DimensionMismatch("output vector length ($(length(out))) < required $n"))

    # Narrow floats (< Float32, e.g. Float16) run cleanly in Float64 and round once!
    if T === Float16
        buf64 = Vector{Float64}(undef, n)
        res = wig3jj_all_j3!(buf64, tj1, tj2, tm1, tm2)
        @inbounds for i in 1:n
            out[i] = Float16(buf64[i])
        end
        return res
    end

    target_sign_max = isodd((tj1 - tj2 - tm3) >> 1) ? -one(T) : one(T)

    if n == 1
        @inbounds out[1] = target_sign_max / sqrt(T(tj3_max + 1))
        return (tj3_min, tj3_max)
    end

    j1 = T(tj1) * T(0.5)
    j2 = T(tj2) * T(0.5)
    m1 = T(tm1) * T(0.5)
    m2 = T(tm2) * T(0.5)
    m3 = T(tm3) * T(0.5)
    hi_thresh, lo_thresh = _sg_thresholds(T)

    # Ultra-fast exact 2-term recurrence for m1 == m2 == m3 == 0 (Gaunt coefficients!)
    if tm1 == 0 && tm2 == 0
        @inbounds for idx in 1:n
            out[idx] = zero(T)
        end
        val = target_sign_max
        @inbounds out[n] = val
        norm2 = T(tj3_max + 1) * val * val
        idx = n
        tj = tj3_max
        @inbounds while idx >= 3
            j = T(tj) * T(0.5)
            jm1 = j - one(T)
            Aj = _sg_A(T, j1, j2, zero(T), j)
            Ajm1 = _sg_A(T, j1, j2, zero(T), jm1)
            val = -(jm1 * Aj) / (j * Ajm1) * val
            if abs(val) > hi_thresh || (val != zero(T) && abs(val) < lo_thresh)
                scale = one(T) / abs(val)
                for r in idx:2:n
                    out[r] *= scale
                end
                val *= scale
                norm2 *= scale * scale
            end
            idx -= 2
            tj -= 4
            out[idx] = val
            norm2 += T(tj + 1) * val * val
        end
        inv_norm = one(T) / sqrt(norm2)
        @inbounds for r in idx:2:n
            out[r] *= inv_norm
        end
        return (tj3_min, tj3_max)
    end

    # General bidirectional Schulten–Gordon recurrence with 2-point overlap matching:
    # Only rescale for underflow when TWO consecutive iterates are < lo_thresh so an
    # accidental single nodal zero never amplifies earlier iterates to Inf!
    k_mid = if tj3_min == 0
        1
    else
        @inbounds out[1] = one(T)
        k_stop = (n + 1) >> 1
        k_up = 1
        prev_v = zero(T)
        cur_v = one(T)
        @inbounds while k_up < k_stop
            tj = tj3_min + 2 * (k_up - 1)
            j = T(tj) * T(0.5)
            A_next = _sg_A(T, j1, j2, m3, j + one(T))
            A_next == zero(T) && break
            A_cur = _sg_A(T, j1, j2, m3, j)
            B_cur = _sg_B(T, j1, j2, m1, m2, m3, j)
            next_v = -(B_cur * cur_v + (j + one(T)) * A_cur * prev_v) / (j * A_next)
            peak2 = max(abs(cur_v), abs(next_v))
            if peak2 > hi_thresh || (peak2 > zero(T) && peak2 < lo_thresh)
                sc = one(T) / peak2
                for r in 1:k_up
                    out[r] *= sc
                end
                cur_v *= sc
                next_v *= sc
            end
            k_up += 1
            out[k_up] = next_v
            prev_v = cur_v
            cur_v = next_v
            if k_up >= 3 && abs(cur_v) < abs(prev_v)
                break
            end
        end
        k_up
    end

    # Save 2 consecutive upward values (u0, u1) at (k_mid - 1, k_mid) before downward sweep
    u0 = k_mid >= 2 ? (@inbounds out[k_mid - 1]) : zero(T)
    u1 = @inbounds out[k_mid]
    down_stop = k_mid >= 2 ? (k_mid - 1) : 1

    # Downward sweep from idx = n (tj3_max) down to down_stop
    @inbounds out[n] = one(T)
    next_v = zero(T)
    cur_v = one(T)
    @inbounds for idx in n:-1:(down_stop + 1)
        tj = tj3_min + 2 * (idx - 1)
        j = T(tj) * T(0.5)
        A_cur = _sg_A(T, j1, j2, m3, j)
        A_next = _sg_A(T, j1, j2, m3, j + one(T))
        B_cur = _sg_B(T, j1, j2, m1, m2, m3, j)
        prev_v = -(j * A_next * next_v + B_cur * cur_v) / ((j + one(T)) * A_cur)
        peak2 = max(abs(cur_v), abs(prev_v))
        if peak2 > hi_thresh || (peak2 > zero(T) && peak2 < lo_thresh)
            sc = one(T) / peak2
            for r in idx:n
                out[r] *= sc
            end
            cur_v *= sc
            prev_v *= sc
        end
        out[idx - 1] = prev_v
        next_v = cur_v
        cur_v = prev_v
    end

    # Glue upward branch [1 : k_mid - 2] onto downward branch [k_mid - 1 : n]
    # Scale downward branch by 1/dmax and upward branch by (su0*sd0 + su1*sd1)/(su0^2 + su1^2)/umax
    # so BOTH multipliers stay strictly bounded and never overflow!
    if k_mid >= 3
        d0 = @inbounds out[k_mid - 1]
        d1 = @inbounds out[k_mid]
        umax = max(abs(u0), abs(u1))
        dmax = max(abs(d0), abs(d1))
        if umax > zero(T) && dmax > zero(T)
            inv_d = one(T) / dmax
            @inbounds for r in (k_mid - 1):n
                out[r] *= inv_d
            end
            su0 = u0 / umax
            su1 = u1 / umax
            sd0 = d0 * inv_d
            sd1 = d1 * inv_d
            # Scale upward branch so its overlap equals (sd0, sd1)
            up_scale = (su0 * sd0 + su1 * sd1) / (su0 * su0 + su1 * su1)
            inv_u = up_scale / umax
            @inbounds for r in 1:(k_mid - 2)
                out[r] *= inv_u
            end
        end
    end

    # Normalize via exact orthogonality Σ_{j3} (2*j3 + 1) * f(j3)^2 == 1
    max_a = zero(T)
    @inbounds for r in 1:n
        a = abs(out[r])
        a > max_a && (max_a = a)
    end
    inv_max = one(T) / max_a
    norm2 = zero(T)
    @inbounds for r in 1:n
        v = out[r] * inv_max
        tj = tj3_min + 2 * (r - 1)
        norm2 += T(tj + 1) * v * v
    end
    sign_fix = (@inbounds out[n] >= zero(T)) ? target_sign_max : -target_sign_max
    scale = sign_fix * inv_max / sqrt(norm2)
    @inbounds for r in 1:n
        out[r] *= scale
    end
    return (tj3_min, tj3_max)
end

@doc raw"""
    wig3jj_all_j3([::Type{T}=Float64], two_j1, two_j2, two_m1, two_m2) -> (two_j3_min, two_j3_max, values::Vector{T})

Allocating convenience wrapper around [`wig3jj_all_j3!`](@ref) returning the
full vector of Wigner 3-j symbols across `two_j3_min : 2 : two_j3_max`.
"""
function wig3jj_all_j3(
        ::Type{T}, two_j1::Integer, two_j2::Integer,
        two_m1::Integer, two_m2::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2 = Int(two_j1), Int(two_j2)
    tm1, tm2 = Int(two_m1), Int(two_m2)
    if tj1 < 0 || tj2 < 0 || tm1 < -tj1 || tm1 > tj1 || tm2 < -tj2 || tm2 > tj2 ||
            (((tj1 - tm1) | (tj2 - tm2)) & 1) != 0
        return (1, -1, T[])
    end
    tm3 = -(tm1 + tm2)
    tj3_min = max(abs(tj1 - tj2), abs(tm3))
    tj3_max = tj1 + tj2
    tj3_min > tj3_max && return (1, -1, T[])
    out = Vector{T}(undef, ((tj3_max - tj3_min) >> 1) + 1)
    wig3jj_all_j3!(out, tj1, tj2, tm1, tm2)
    return (tj3_min, tj3_max, out)
end

wig3jj_all_j3(two_j1::Integer, two_j2::Integer, two_m1::Integer, two_m2::Integer) =
    wig3jj_all_j3(Float64, two_j1, two_j2, two_m1, two_m2)

# ── Schulten–Gordon (1975) Bidirectional Three-Term Recurrence for Wigner 6-j ─

@inline function _sg6_E(::Type{T}, j1::T, j2::T, j4::T, j5::T, j6::T) where {T <: AbstractFloat}
    j6_sq = j6 * j6
    d15 = j1 - j5
    s15 = j1 + j5 + one(T)
    d24 = j2 - j4
    s24 = j2 + j4 + one(T)
    f1 = j6_sq - d15 * d15
    f2 = s15 * s15 - j6_sq
    f3 = j6_sq - d24 * d24
    f4 = s24 * s24 - j6_sq
    (f1 > zero(T) && f2 > zero(T) && f3 > zero(T) && f4 > zero(T)) || return zero(T)
    # Factored sqrt avoids degree-8 overflow on Float32
    return (sqrt(f1) * sqrt(f2)) * (sqrt(f3) * sqrt(f4))
end

@inline function _sg6_F(
        ::Type{T}, j1::T, j2::T, j3::T, j4::T, j5::T, j6::T
    ) where {T <: AbstractFloat}
    J1 = j1 * (j1 + one(T))
    J2 = j2 * (j2 + one(T))
    J3 = j3 * (j3 + one(T))
    J4 = j4 * (j4 + one(T))
    J5 = j5 * (j5 + one(T))
    J6 = j6 * (j6 + one(T))
    return (T(2) * j6 + one(T)) * (
        J6 * (-J6 + J1 + J5 + J2 + J4 - T(2) * J3) - (J1 - J5) * (J2 - J4)
    )
end

@doc raw"""
    wig6jj_all_j6!(out::AbstractVector{T}, two_j1, two_j2, two_j3, two_j4, two_j5) -> (two_j6_min, two_j6_max)

Evaluate ALL Wigner 6-j symbols
``\begin{Bmatrix} j_1 & j_2 & j_3 \\ j_4 & j_5 & j_6 \end{Bmatrix}``
for `two_j6 = two_j6_min : 2 : two_j6_max` in `O(j)` flops using the
bidirectional three-term recurrence of Schulten & Gordon (1975, *J. Math. Phys.*
**16**, 1961–1970).

Writes results into `out[1:n]` where `n = (two_j6_max - two_j6_min) ÷ 2 + 1`,
with `out[k]` holding `two_j6 = two_j6_min + 2 * (k - 1)`. Returns
`(two_j6_min, two_j6_max)` (or `(1, -1)` if no valid `j6` exists).
"""
function wig6jj_all_j6!(
        out::AbstractVector{T}, two_j1::Integer, two_j2::Integer,
        two_j3::Integer, two_j4::Integer, two_j5::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2, tj3 = Int(two_j1), Int(two_j2), Int(two_j3)
    tj4, tj5 = Int(two_j4), Int(two_j5)
    (_tri_valid(tj1, tj2, tj3) && _tri_valid(tj4, tj5, tj3)) || return (1, -1)

    tj6_min = max(abs(tj1 - tj5), abs(tj2 - tj4))
    tj6_max = min(tj1 + tj5, tj2 + tj4)
    tj6_min > tj6_max && return (1, -1)

    n = ((tj6_max - tj6_min) >> 1) + 1
    length(out) >= n ||
        throw(DimensionMismatch("output vector length ($(length(out))) < required $n"))

    if T === Float16
        buf64 = Vector{Float64}(undef, n)
        res = wig6jj_all_j6!(buf64, tj1, tj2, tj3, tj4, tj5)
        @inbounds for i in 1:n
            out[i] = Float16(buf64[i])
        end
        return res
    end

    target_sign_max = isodd((tj1 + tj2 + tj4 + tj5) >> 1) ? -one(T) : one(T)
    twj3_p1 = T(tj3 + 1)

    if n == 1
        @inbounds out[1] = target_sign_max / sqrt(T(tj6_max + 1) * twj3_p1)
        return (tj6_min, tj6_max)
    end

    j1 = T(tj1) * T(0.5)
    j2 = T(tj2) * T(0.5)
    j3 = T(tj3) * T(0.5)
    j4 = T(tj4) * T(0.5)
    j5 = T(tj5) * T(0.5)
    hi_thresh, lo_thresh = _sg_thresholds(T)

    k_mid = if tj6_min == 0
        1
    else
        @inbounds out[1] = one(T)
        k_stop = (n + 1) >> 1
        k_up = 1
        prev_v = zero(T)
        cur_v = one(T)
        @inbounds while k_up < k_stop
            tj = tj6_min + 2 * (k_up - 1)
            j = T(tj) * T(0.5)
            E_next = _sg6_E(T, j1, j2, j4, j5, j + one(T))
            E_next == zero(T) && break
            E_cur = _sg6_E(T, j1, j2, j4, j5, j)
            F_cur = _sg6_F(T, j1, j2, j3, j4, j5, j)
            next_v = -(F_cur * cur_v + (j + one(T)) * E_cur * prev_v) / (j * E_next)
            peak2 = max(abs(cur_v), abs(next_v))
            if peak2 > hi_thresh || (peak2 > zero(T) && peak2 < lo_thresh)
                sc = one(T) / peak2
                for r in 1:k_up
                    out[r] *= sc
                end
                cur_v *= sc
                next_v *= sc
            end
            k_up += 1
            out[k_up] = next_v
            prev_v = cur_v
            cur_v = next_v
            if k_up >= 3 && abs(cur_v) < abs(prev_v)
                break
            end
        end
        k_up
    end

    u0 = k_mid >= 2 ? (@inbounds out[k_mid - 1]) : zero(T)
    u1 = @inbounds out[k_mid]
    down_stop = k_mid >= 2 ? (k_mid - 1) : 1

    # Downward sweep from idx = n (tj6_max) down to down_stop
    @inbounds out[n] = one(T)
    next_v = zero(T)
    cur_v = one(T)
    @inbounds for idx in n:-1:(down_stop + 1)
        tj = tj6_min + 2 * (idx - 1)
        j = T(tj) * T(0.5)
        E_cur = _sg6_E(T, j1, j2, j4, j5, j)
        E_next = _sg6_E(T, j1, j2, j4, j5, j + one(T))
        F_cur = _sg6_F(T, j1, j2, j3, j4, j5, j)
        prev_v = -(j * E_next * next_v + F_cur * cur_v) / ((j + one(T)) * E_cur)
        peak2 = max(abs(cur_v), abs(prev_v))
        if peak2 > hi_thresh || (peak2 > zero(T) && peak2 < lo_thresh)
            sc = one(T) / peak2
            for r in idx:n
                out[r] *= sc
            end
            cur_v *= sc
            prev_v *= sc
        end
        out[idx - 1] = prev_v
        next_v = cur_v
        cur_v = prev_v
    end

    if k_mid >= 3
        d0 = @inbounds out[k_mid - 1]
        d1 = @inbounds out[k_mid]
        umax = max(abs(u0), abs(u1))
        dmax = max(abs(d0), abs(d1))
        if umax > zero(T) && dmax > zero(T)
            inv_d = one(T) / dmax
            @inbounds for r in (k_mid - 1):n
                out[r] *= inv_d
            end
            su0 = u0 / umax
            su1 = u1 / umax
            sd0 = d0 * inv_d
            sd1 = d1 * inv_d
            up_scale = (su0 * sd0 + su1 * sd1) / (su0 * su0 + su1 * su1)
            inv_u = up_scale / umax
            @inbounds for r in 1:(k_mid - 2)
                out[r] *= inv_u
            end
        end
    end

    # Normalize via exact 6-j orthogonality: Σ_{j6} (2j6 + 1)(2j3 + 1) g(j6)^2 == 1
    max_a = zero(T)
    @inbounds for r in 1:n
        a = abs(out[r])
        a > max_a && (max_a = a)
    end
    inv_max = one(T) / max_a
    norm2 = zero(T)
    @inbounds for r in 1:n
        v = out[r] * inv_max
        tj = tj6_min + 2 * (r - 1)
        norm2 += T(tj + 1) * v * v
    end
    norm2 *= twj3_p1
    sign_fix = (@inbounds out[n] >= zero(T)) ? target_sign_max : -target_sign_max
    scale = sign_fix * inv_max / sqrt(norm2)
    @inbounds for r in 1:n
        out[r] *= scale
    end
    return (tj6_min, tj6_max)
end

@doc raw"""
    wig6jj_all_j6([::Type{T}=Float64], two_j1, two_j2, two_j3, two_j4, two_j5) -> (two_j6_min, two_j6_max, values::Vector{T})

Allocating convenience wrapper around [`wig6jj_all_j6!`](@ref) returning the
full vector of Wigner 6-j symbols across `two_j6_min : 2 : two_j6_max`.
"""
function wig6jj_all_j6(
        ::Type{T}, two_j1::Integer, two_j2::Integer,
        two_j3::Integer, two_j4::Integer, two_j5::Integer
    ) where {T <: AbstractFloat}
    tj1, tj2, tj3 = Int(two_j1), Int(two_j2), Int(two_j3)
    tj4, tj5 = Int(two_j4), Int(two_j5)
    (_tri_valid(tj1, tj2, tj3) && _tri_valid(tj4, tj5, tj3)) || return (1, -1, T[])
    tj6_min = max(abs(tj1 - tj5), abs(tj2 - tj4))
    tj6_max = min(tj1 + tj5, tj2 + tj4)
    tj6_min > tj6_max && return (1, -1, T[])
    out = Vector{T}(undef, ((tj6_max - tj6_min) >> 1) + 1)
    wig6jj_all_j6!(out, tj1, tj2, tj3, tj4, tj5)
    return (tj6_min, tj6_max, out)
end

wig6jj_all_j6(
    two_j1::Integer, two_j2::Integer, two_j3::Integer,
    two_j4::Integer, two_j5::Integer
) =
    wig6jj_all_j6(Float64, two_j1, two_j2, two_j3, two_j4, two_j5)
