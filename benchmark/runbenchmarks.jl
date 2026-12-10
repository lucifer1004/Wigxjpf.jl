using Pkg
using Printf

# Add Wigxjpf_jll only inside a temporary benchmark environment so core Wigxjpf stays zero-dep.
Pkg.activate(; temp = true)
Pkg.develop(PackageSpec(; path = dirname(@__DIR__)))
Pkg.add("Wigxjpf_jll")

using Wigxjpf
using Wigxjpf_jll

ccall((:wig_table_init, libwigxjpf), Cvoid, (Int32, Int32), 460, 9)
ccall((:wig_temp_init, libwigxjpf), Cvoid, (Int32,), 460)
c3(a, b, c, d, e, f) = ccall(
    (:wig3jj, libwigxjpf), Cdouble,
    (Int32, Int32, Int32, Int32, Int32, Int32), a, b, c, d, e, f
)
c6(a, b, c, d, e, f) = ccall(
    (:wig6jj, libwigxjpf), Cdouble,
    (Int32, Int32, Int32, Int32, Int32, Int32), a, b, c, d, e, f
)
c9(a, b, c, d, e, f, g, h, i) = ccall(
    (:wig9jj, libwigxjpf), Cdouble,
    (Int32, Int32, Int32, Int32, Int32, Int32, Int32, Int32, Int32),
    a, b, c, d, e, f, g, h, i
)

wig_table_init(460, 9)
wig_temp_init(460)

function bench_pair(f_jl, f_c, N::Int)
    v_jl = f_jl()
    v_c = f_c()
    if v_c != 0.0
        rel = abs(v_jl - v_c) / abs(v_c)
        rel < 1.0e-13 || error("Accuracy regression: jl=$v_jl c=$v_c rel=$rel")
    else
        v_jl == 0.0 || error("Zero regression: jl=$v_jl c=0.0")
    end
    alloc = @allocated f_jl()
    alloc == 0 || error("Allocation regression: $alloc bytes")

    # Take minimum of 3 timed batches to suppress CI runner jitter
    best_jl = Inf
    best_c = Inf
    for _ in 1:3
        t0 = time_ns()
        sj = 0.0
        for _ in 1:N
            sj += f_jl()
        end
        dj = (time_ns() - t0) / N
        dj < best_jl && (best_jl = dj)

        t1 = time_ns()
        sc = 0.0
        for _ in 1:N
            sc += f_c()
        end
        dc = (time_ns() - t1) / N
        dc < best_c && (best_c = dc)
        isfinite(sj + sc) || error("Non-finite checksum")
    end
    return (jl_ns = best_jl, c_ns = best_c, speedup = best_c / best_jl, alloc = alloc)
end

function fmt_time(ns::Float64)
    return ns >= 1000.0 ? @sprintf("%.2f us", ns / 1000.0) : @sprintf("%.1f ns", ns)
end

cases = [
    ("3j zero (pruned)", () -> wig3jj(10, 12, 30, 2, -2, 0), () -> c3(10, 12, 30, 2, -2, 0), 500_000),
    ("3j small (3,3,2,3,-1,-2)", () -> wig3jj(3, 3, 2, 3, -1, -2), () -> c3(3, 3, 2, 3, -1, -2), 500_000),
    ("3j med (30,60,80,4,4,-8)", () -> wig3jj(30, 60, 80, 4, 4, -8), () -> c3(30, 60, 80, 4, 4, -8), 200_000),
    ("3j large (400,400,400,-20,120,-100)", () -> wig3jj(400, 400, 400, -20, 120, -100), () -> c3(400, 400, 400, -20, 120, -100), 2_000),
    ("6j small (4,4,2,4,2,2)", () -> wig6jj(4, 4, 2, 4, 2, 2), () -> c6(4, 4, 2, 4, 2, 2), 500_000),
    ("6j med (40,40,40,40,40,40)", () -> wig6jj(40, 40, 40, 40, 40, 40), () -> c6(40, 40, 40, 40, 40, 40), 100_000),
    ("6j u256 (80,80,80,80,80,80)", () -> wig6jj(80, 80, 80, 80, 80, 80), () -> c6(80, 80, 80, 80, 80, 80), 20_000),
    ("6j large (400,400,400,400,400,400)", () -> wig6jj(400, 400, 400, 400, 400, 400), () -> c6(400, 400, 400, 400, 400, 400), 1_000),
    ("9j small (2,4,6,6,4,8,4,6,10)", () -> wig9jj(2, 4, 6, 6, 4, 8, 4, 6, 10), () -> c9(2, 4, 6, 6, 4, 8, 4, 6, 10), 100_000),
    ("9j med (40,40,80,40,40,80,40,40,80)", () -> wig9jj(40, 40, 80, 40, 40, 80, 40, 40, 80), () -> c9(40, 40, 80, 40, 40, 80, 40, 40, 80), 10_000),
    ("9j large (200,160,100,...)", () -> wig9jj(200, 160, 100, 100, 200, 140, 120, 100, 200), () -> c9(200, 160, 100, 100, 200, 140, 120, 100, 200), 200),
]

io = IOBuffer()
println(io, "## Wigxjpf.jl Benchmark (Pure Julia vs C `Wigxjpf_jll`)\n")
println(io, "| Case | Pure Julia | C `Wigxjpf_jll` | Speedup | Allocs |")
println(io, "|---|---:|---:|---:|---:|")
for (name, f_jl, f_c, N) in cases
    r = bench_pair(f_jl, f_c, N)
    sp = isfinite(r.speedup) && r.speedup < 1.0e4 ? @sprintf("**%.2fx**", r.speedup) : "**>1000x**"
    println(io, "| `", name, "` | ", fmt_time(r.jl_ns), " | ", fmt_time(r.c_ns), " | ", sp, " | ", r.alloc, " B |")
end

# Schulten-Gordon vectorized recurrence benchmarks
buf = zeros(Float64, 512)
function bench_sg3(name, tj1, tj2, tm1, tm2, N)
    lo, hi = wig3jj_all_j3!(buf, tj1, tj2, tm1, tm2)
    for (k, tj3) in enumerate(lo:2:hi)
        ref = wig3jj(tj1, tj2, tj3, tm1, tm2, -(tm1 + tm2))
        abs(buf[k] - ref) < 1.0e-12 || error("wig3jj_all_j3! accuracy regression at tj3=$tj3")
    end
    alloc = @allocated wig3jj_all_j3!(buf, tj1, tj2, tm1, tm2)
    alloc == 0 || error("wig3jj_all_j3! allocation regression: $alloc B")
    t0 = time_ns()
    for _ in 1:N
        wig3jj_all_j3!(buf, tj1, tj2, tm1, tm2)
    end
    dt_sg = (time_ns() - t0) / N
    n_lp = max(1, N ÷ 50)
    s = 0.0
    t1 = time_ns()
    for _ in 1:n_lp
        for tj3 in lo:2:hi
            s += wig3jj(tj1, tj2, tj3, tm1, tm2, -(tm1 + tm2))
        end
    end
    dt_lp = (time_ns() - t1) / n_lp
    isfinite(s) || error("Non-finite checksum")
    return println(
        io, "| `", name, "` | ", fmt_time(dt_sg), " | ", fmt_time(dt_lp),
        " (loop) | **", @sprintf("%.1fx", dt_lp / dt_sg), "** | ", alloc, " B |"
    )
end

function bench_sg6(name, tj1, tj2, tj3, tj4, tj5, N)
    lo, hi = wig6jj_all_j6!(buf, tj1, tj2, tj3, tj4, tj5)
    for (k, tj6) in enumerate(lo:2:hi)
        ref = wig6jj(tj1, tj2, tj3, tj4, tj5, tj6)
        abs(buf[k] - ref) < 1.0e-12 || error("wig6jj_all_j6! accuracy regression at tj6=$tj6")
    end
    alloc = @allocated wig6jj_all_j6!(buf, tj1, tj2, tj3, tj4, tj5)
    alloc == 0 || error("wig6jj_all_j6! allocation regression: $alloc B")
    t0 = time_ns()
    for _ in 1:N
        wig6jj_all_j6!(buf, tj1, tj2, tj3, tj4, tj5)
    end
    dt_sg = (time_ns() - t0) / N
    n_lp = max(1, N ÷ 50)
    s = 0.0
    t1 = time_ns()
    for _ in 1:n_lp
        for tj6 in lo:2:hi
            s += wig6jj(tj1, tj2, tj3, tj4, tj5, tj6)
        end
    end
    dt_lp = (time_ns() - t1) / n_lp
    isfinite(s) || error("Non-finite checksum")
    return println(
        io, "| `", name, "` | ", fmt_time(dt_sg), " | ", fmt_time(dt_lp),
        " (loop) | **", @sprintf("%.1fx", dt_lp / dt_sg), "** | ", alloc, " B |"
    )
end

println(io, "\n### Schulten-Gordon Vectorized Sweeps (`wig3jj_all_j3!` / `wig6jj_all_j6!`)\n")
println(io, "| Sweep | Recurrence | Pointwise Loop | Speedup | Allocs |")
println(io, "|---|---:|---:|---:|---:|")
bench_sg3("wig3jj_all_j3! Gaunt m=0 (2j=100, 101 vals)", 100, 100, 0, 0, 20_000)
bench_sg3("wig3jj_all_j3! General (2j=100, m=10,-30)", 100, 100, 10, -30, 10_000)
bench_sg6("wig6jj_all_j6! (2j=140, 121 vals)", 120, 140, 80, 100, 120, 10_000)

report = String(take!(io))
print(report)

summary_path = get(ENV, "GITHUB_STEP_SUMMARY", "")
if !isempty(summary_path)
    open(summary_path, "a") do f
        write(f, report)
    end
end

report_path = get(ENV, "BENCHMARK_REPORT_PATH", "")
if !isempty(report_path)
    write(report_path, report)
end

ccall((:wig_temp_free, libwigxjpf), Cvoid, ())
ccall((:wig_table_free, libwigxjpf), Cvoid, ())
