# ── Schulten–Gordon (1975) Bidirectional Three-Term Recurrence for Wigner 3-j ─
# Evaluates ALL Wigner 3-j symbols (j1 j2 j3; m1 m2 m3) for j3 ∈ [j3_min, j3_max]
# simultaneously in O(j) flops with exponential stability (inward from both wings).

@inline function _sg_A(::Type{T}, j1::T, j2::T, m3::T, j3::T) where {T <: AbstractFloat}
    j3_sq = j3 * j3
    d12 = j1 - j2
    s12 = j1 + j2 + one(T)
    val = (j3_sq - d12 * d12) * (s12 * s12 - j3_sq) * (j3_sq - m3 * m3)
    return val > zero(T) ? sqrt(val) : zero(T)
end

@inline function _sg_B(::Type{T}, j1::T, j2::T, m1::T, m2::T, m3::T, j3::T) where {T <: AbstractFloat}
    # Schulten & Gordon (1975) Eq. (3):
    # j3 * A(j3+1) * f(j3+1) + B(j3) * f(j3) + (j3+1) * A(j3) * f(j3-1) = 0
    return -(T(2) * j3 + one(T)) * (
        j1 * (j1 + one(T)) * m3 - j2 * (j2 + one(T)) * m3 -
            j3 * (j3 + one(T)) * (m2 - m1)
    )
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
    tm3 = -(tm1 + tm2)
    if tj1 < 0 || tj2 < 0 || abs(tm1) > tj1 || abs(tm2) > tj2 ||
            (((tj1 - tm1) | (tj2 - tm2)) & 1) != 0
        return (1, -1)
    end
    tj3_min = max(abs(tj1 - tj2), abs(tm3))
    tj3_max = tj1 + tj2
    tj3_min > tj3_max && return (1, -1)

    n = ((tj3_max - tj3_min) >> 1) + 1
    length(out) >= n ||
        throw(DimensionMismatch("output vector length ($(length(out))) < required $n"))

    # Exact sign of f(j3_max) = (-1)^(j1 - j2 - m3)
    target_sign_max = isodd((tj1 - tj2 - tm3) >> 1) ? -one(T) : one(T)

    if n == 1
        # Single allowed j3: orthogonality gives (2*j3 + 1) * f^2 == 1
        @inbounds out[1] = target_sign_max / sqrt(T(tj3_max + 1))
        return (tj3_min, tj3_max)
    end

    j1 = T(tj1) * T(0.5)
    j2 = T(tj2) * T(0.5)
    m1 = T(tm1) * T(0.5)
    m2 = T(tm2) * T(0.5)
    m3 = T(tm3) * T(0.5)

    # Ultra-fast exact 2-term recurrence for m1 == m2 == m3 == 0 (Gaunt coefficients!)
    if tm1 == 0 && tm2 == 0
        @inbounds for idx in 1:n
            out[idx] = zero(T)
        end
        # Non-zero only when (j1 + j2 + j3) is even; j3_max = j1 + j2 always has even sum!
        # Step downward by 2 from idx = n using exact ratio:
        # (j3) * A(j3+1) * f(j3+1) + (j3+1) * A(j3) * f(j3-1) = 0
        # Setting j3 = j - 1: (j - 1) * A(j) * f(j) + j * A(j - 1) * f(j - 2) = 0
        # => f(j - 2) = - ((j - 1) * A(j)) / (j * A(j - 1)) * f(j)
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
            # Rescale dynamically if magnitude grows/shrinks to prevent overflow/underflow
            if abs(val) > T(1.0e100) || (val != zero(T) && abs(val) < T(1.0e-100))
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

    # General bidirectional Schulten–Gordon recurrence:
    # 1. Sweep UPWARD from j3_min until reaching a local maximum (or midpoint)
    # 2. Sweep DOWNWARD from j3_max down to that matching index k_mid
    # 3. Match ratio at k_mid, normalize by Σ (2j3 + 1) f(j3)^2 == 1, anchor sign at j3_max!
    hi_thresh = T(1.0e100)
    lo_thresh = T(1.0e-100)

    # Special case: if tj3_min == 0 (only when j1 == j2 and m3 == 0, m1 = -m2 != 0),
    # A(0) == 0 and j3 == 0 gives B(0)*f(0) + A(1)*f(-1) = 0? No: B(0) = 0 too!
    # At j3 = 0, use exact ratio f(1) / f(0) = -(m1 - m2) / sqrt(j1*(j1+1) * ...)?
    # Even simpler: when tj3_min == 0, j3 = 0 -> exact formula f(0) = (-1)^(j1-m1) / sqrt(2j1+1),
    # and the downward sweep from j3_max all the way to j3 = 1 reaches j3 = 0 cleanly via j3 = 1:
    # 1 * A(2) * f(2) + B(1) * f(1) + 2 * A(1) * f(0) = 0!
    k_mid = if tj3_min == 0
        1 # pure downward sweep from j3_max to j3_min == 0 (100% exact, avoids 0/0 at j3=0)
    else
        # Upward sweep from idx = 1 (tj3_min) while growing, stopping at peak or n÷2 + 1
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
            if abs(next_v) > hi_thresh || (next_v != zero(T) && abs(next_v) < lo_thresh)
                sc = one(T) / abs(next_v)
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
            # Stop once we pass the classically forbidden rising wing
            if k_up >= 3 && abs(cur_v) < abs(prev_v)
                break
            end
        end
        k_up
    end

    # Downward sweep from idx = n (tj3_max) down to k_mid
    up_at_mid = @inbounds out[k_mid]
    @inbounds out[n] = one(T)
    next_v = zero(T)
    cur_v = one(T)
    @inbounds for idx in n:-1:(k_mid + 1)
        tj = tj3_min + 2 * (idx - 1)
        j = T(tj) * T(0.5)
        A_cur = _sg_A(T, j1, j2, m3, j)
        A_next = _sg_A(T, j1, j2, m3, j + one(T))
        B_cur = _sg_B(T, j1, j2, m1, m2, m3, j)
        prev_v = -(j * A_next * next_v + B_cur * cur_v) / ((j + one(T)) * A_cur)
        if abs(prev_v) > hi_thresh || (prev_v != zero(T) && abs(prev_v) < lo_thresh)
            sc = one(T) / abs(prev_v)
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

    # Glue upward branch [1:k_mid-1] onto downward branch [k_mid:n]
    if k_mid > 1
        down_at_mid = @inbounds out[k_mid]
        if abs(up_at_mid) > zero(T)
            ratio = down_at_mid / up_at_mid
            @inbounds for r in 1:(k_mid - 1)
                out[r] *= ratio
            end
        else
            # Fallback: if up_at_mid happened to hit a nodal zero, continue downward to 1!
            next_v = @inbounds out[k_mid + 1]
            cur_v = down_at_mid
            @inbounds for idx in k_mid:-1:2
                tj = tj3_min + 2 * (idx - 1)
                j = T(tj) * T(0.5)
                A_cur = _sg_A(T, j1, j2, m3, j)
                A_next = _sg_A(T, j1, j2, m3, j + one(T))
                B_cur = _sg_B(T, j1, j2, m1, m2, m3, j)
                prev_v = -(j * A_next * next_v + B_cur * cur_v) / ((j + one(T)) * A_cur)
                out[idx - 1] = prev_v
                next_v = cur_v
                cur_v = prev_v
            end
        end
    end

    # Normalize via exact orthogonality Σ_{j3} (2*j3 + 1) * f(j3)^2 == 1
    # Use max-abs pre-scaling to prevent overflow/underflow in sum of squares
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
    tm3 = -(tm1 + tm2)
    if tj1 < 0 || tj2 < 0 || abs(tm1) > tj1 || abs(tm2) > tj2 ||
            (((tj1 - tm1) | (tj2 - tm2)) & 1) != 0
        return (1, -1, T[])
    end
    tj3_min = max(abs(tj1 - tj2), abs(tm3))
    tj3_max = tj1 + tj2
    tj3_min > tj3_max && return (1, -1, T[])
    out = Vector{T}(undef, ((tj3_max - tj3_min) >> 1) + 1)
    wig3jj_all_j3!(out, tj1, tj2, tm1, tm2)
    return (tj3_min, tj3_max, out)
end

wig3jj_all_j3(two_j1::Integer, two_j2::Integer, two_m1::Integer, two_m2::Integer) =
    wig3jj_all_j3(Float64, two_j1, two_j2, two_m1, two_m2)
