```@meta
CurrentModule = Wigxjpf
```

# Introduction

[Wigxjpf.jl](https://github.com/lucifer1004/Wigxjpf.jl) is a **pure-Julia, zero-dependency** implementation of the [WIGXJPF](http://fy.chalmers.se/subatom/wigxjpf/) algorithm (Johansson & Forssén 2016) for exact evaluation of Wigner 3-j, 6-j, and 9-j symbols using prime factorization and zero-allocation multi-word integer arithmetic, plus the Schulten–Gordon (1975) bidirectional three-term recurrences (`wig3jj_all_j3!` and `wig6jj_all_j6!`) for vectorized sweeps.

# API Reference

```@index
```

```@autodocs
Modules = [Wigxjpf]
```

# Usage

## Standard (`Float64`) Precision

Tables and per-thread workspaces grow automatically on demand, so calling `wig_table_init` / `wig_temp_init` is optional (kept for 100% backwards compatibility and optional upfront warm-up):

```julia
using Wigxjpf

val3j = wig3jj(2 * 10, 2 * 15, 2 * 10, 2 * (-3), 2 * 12, 2 * (-9))
val6j = wig6jj(2 * 10, 2 * 15, 2 * 10, 2 * 7, 2 * 7, 2 * 9)
val9j = wig9jj(1, 2, 3, 4, 6, 8, 3, 6, 9)
```

## Vectorized Sweeps (Schulten–Gordon 3-j & 6-j Recurrences)

```julia
using Wigxjpf

lo3, hi3, vals3 = wig3jj_all_j3(2 * 30, 2 * 40, 2 * 2, 2 * (-5))
lo6, hi6, vals6 = wig6jj_all_j6(2 * 25, 2 * 30, 2 * 15, 2 * 20, 2 * 35)

# Zero-allocation in-place versions
buf = zeros(Float64, 200)
lo3, hi3 = wig3jj_all_j3!(buf, 2 * 30, 2 * 40, 0, 0)
lo6, hi6 = wig6jj_all_j6!(buf, 2 * 25, 2 * 30, 2 * 15, 2 * 20, 2 * 35)
```

## High Precision (`Float128`, `Double64`, `BigFloat`, ...) on All Platforms

Because the rational-radical evaluation is pure Julia, arbitrary floating-point types work natively across **Linux, macOS (Intel & Apple Silicon), Windows, and ARM64** without any binary extension:

```julia
using Wigxjpf, Quadmath

val3j_f128 = wig3jj(Float128, 400, 400, 400, -20, 120, -100)
val6j_f128 = wig6jj(Float128, 400, 400, 400, 400, 400, 400)
val9j_f128 = wig9jj(Float128, 200, 160, 100, 100, 200, 140, 120, 100, 200)

val3j_big = setprecision(256) do
    wig3jj(BigFloat, 400, 400, 400, -20, 120, -100)
end
```

## Multi-threading

All evaluation routines are lock-free on the hot path and safe across concurrent threads (including `Threads.@threads` and `Threads.@spawn`) without manual per-thread setup or cleanup:

```julia
using Wigxjpf

results = Vector{Float64}(undef, 100)
Threads.@threads for i in 1:100
    results[i] = wig3jj(2 * i, 2 * 10, 2 * 15, 0, 0, 0)
end
```

# References

- H. T. Johansson and C. Forssén, *Fast and Accurate Evaluation of Wigner 3j, 6j, and 9j Symbols Using Prime Factorization and Multiword Integer Arithmetic*, SIAM J. Sci. Comput. **38**(1), A376–A384 (2016), [doi:10.1137/15M1021908](https://doi.org/10.1137/15M1021908).
- K. Schulten and R. G. Gordon, *Exact recursive evaluation of 3j- and 6j-coefficients for quantum-mechanical coupling of angular momenta*, J. Math. Phys. **16**, 1961–1970 (1975), [doi:10.1063/1.522426](https://doi.org/10.1063/1.522426).
