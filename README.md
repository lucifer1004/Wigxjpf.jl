# Wigxjpf.jl

[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://lucifer1004.github.io/Wigxjpf.jl/stable)
[![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://lucifer1004.github.io/Wigxjpf.jl/dev)
[![Build Status](https://github.com/lucifer1004/Wigxjpf.jl/workflows/CI/badge.svg)](https://github.com/lucifer1004/Wigxjpf.jl/actions)
[![Coverage](https://codecov.io/gh/lucifer1004/Wigxjpf.jl/branch/master/graph/badge.svg)](https://codecov.io/gh/lucifer1004/Wigxjpf.jl)

# Introduction

[Wigxjpf.jl](https://github.com/lucifer1004/Wigxjpf.jl) is a **pure-Julia, zero-dependency** implementation of the [WIGXJPF](http://fy.chalmers.se/subatom/wigxjpf/) algorithm (Johansson & Forssén 2016), evaluating Wigner 3-j, 6-j, and 9-j symbols accurately using prime factorization and zero-allocation multi-word integer arithmetic — plus the Schulten–Gordon (1975) bidirectional three-term recurrences (`wig3jj_all_j3` / `wig3jj_all_j3!` and `wig6jj_all_j6` / `wig6jj_all_j6!`) for vectorized sweeps.

- **Zero binary dependencies**: no `Wigxjpf_jll` or C library required; works identically on Linux, macOS (Intel & Apple Silicon), Windows, and ARM64.
- **Arbitrary floating-point precision on all platforms**: `Float64`, `Float128` (`Quadmath.jl`), `Double64` (`DoubleFloats.jl`), `BigFloat`, or any `AbstractFloat` — including `Float128` on macOS and ARM64.
- **Thread-safe & zero-allocation**: per-thread workspaces and automatic on-demand prime-table growth; legacy `wig_table_init` / `wig_temp_init` / `wig_thread_temp_init` / `wig_temp_free` / `wig_table_free` remain 100% supported (and optional).
- **Faster than C `Wigxjpf_jll` across 3-j, 6-j, and 9-j**: hardware `Int128` binomial fast paths for small/medium `j` + batched `UInt128` multi-word prime arithmetic for large `j`.

# Examples

## Standard (`Float64`) Precision

```julia
using Wigxjpf

# Optional warm-up (tables also grow automatically on demand)
wig_table_init(200, 9)
wig_temp_init(200)

val3j = wig3jj(2 * 10, 2 * 15, 2 * 10, 2 * (-3), 2 * 12, 2 * (-9))
val6j = wig6jj(2 * 10, 2 * 15, 2 * 10, 2 * 7, 2 * 7, 2 * 9)
val9j = wig9jj(1, 2, 3, 4, 6, 8, 3, 6, 9)
```

## Vectorized Sweeps (Schulten–Gordon 3-j & 6-j Recurrences)

Evaluate all allowed `two_j3 ∈ two_j3_min:2:two_j3_max` or `two_j6 ∈ two_j6_min:2:two_j6_max` in a single `O(j)` pass (with a dedicated 2-term fast path for `m₁ = m₂ = 0` Gaunt coefficients):

```julia
using Wigxjpf

lo3, hi3, vals3 = wig3jj_all_j3(2 * 30, 2 * 40, 2 * 2, 2 * (-5))
lo6, hi6, vals6 = wig6jj_all_j6(2 * 25, 2 * 30, 2 * 15, 2 * 20, 2 * 35)

# Zero-allocation in-place versions for hot loops
buf = zeros(Float64, 200)
lo3, hi3 = wig3jj_all_j3!(buf, 2 * 30, 2 * 40, 0, 0)
lo6, hi6 = wig6jj_all_j6!(buf, 2 * 25, 2 * 30, 2 * 15, 2 * 20, 2 * 35)
```

## High Precision (`Float128`, `BigFloat`, `Double64`, ...) on All Platforms

```julia
using Wigxjpf, Quadmath

val3j_f128 = wig3jj(Float128, 400, 400, 400, -20, 120, -100)
val6j_big  = setprecision(256) do
    wig6jj(BigFloat, 400, 400, 400, 400, 400, 400)
end
```

# References

- H. T. Johansson and C. Forssén, *Fast and Accurate Evaluation of Wigner 3j, 6j, and 9j Symbols Using Prime Factorization and Multiword Integer Arithmetic*, SIAM J. Sci. Comput. **38**(1), A376–A384 (2016), [doi:10.1137/15M1021908](https://doi.org/10.1137/15M1021908).
- K. Schulten and R. G. Gordon, *Exact recursive evaluation of 3j- and 6j-coefficients for quantum-mechanical coupling of angular momenta*, J. Math. Phys. **16**, 1961–1970 (1975), [doi:10.1063/1.522426](https://doi.org/10.1063/1.522426).
