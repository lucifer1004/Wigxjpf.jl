using Wigxjpf
using Test

# Load Quadmath if available for Float128 tests
using Quadmath

@testset "Wigxjpf.jl" begin
    Wigxjpf.wig_table_init(400, 9)
    Wigxjpf.wig_temp_init(400)

    @testset "Evaluate Wigner 3-j symbols" begin
        @test begin
            Wigxjpf.wig3jj(3, 3, 2, 3, -1, -2) ≈ -0.316227766016838
        end
        @test begin
            Wigxjpf.wig3jj(2, 4, 8, 2, -4, 2) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig3jj(2, 4, 2, 2, 2, -4) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig3jj(2, 4, 6, 1, -1, 0) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig3jj(2, 2, 2, 2, 0, -2) ≈ -0.408248290463863
        end
        @test begin
            Wigxjpf.wig3jj(6, 6, 6, -2, -2, 4) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig3jj(7, 5, 4, 7, -3, -4) ≈ -0.235702260395516
        end
        @test begin
            Wigxjpf.wig3jj(15, 15, 0, 3, -3, 0) ≈ 0.25
        end
        @test begin
            Wigxjpf.wig3jj(16, 11, 9, 4, -7, 3) ≈ -0.120622637445762
        end
        @test begin
            Wigxjpf.wig3jj(16, 14, 12, 6, 0, -6) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig3jj(30, 60, 80, 4, 4, -8) ≈ -0.0190815797991916
        end
        @test begin
            Wigxjpf.wig3jj(60, 60, 60, 0, 30, -30) ≈ -0.0152857154897839
        end
        @test begin
            Wigxjpf.wig3jj(286, 200, 120, -20, 120, -100) ≈ 4.16710792865494e-10
        end
        @test begin
            Wigxjpf.wig3jj(320, 200, 120, -20, 120, -100) ≈ 3.81124616116626e-21
        end
        @test begin
            Wigxjpf.wig3jj(400, 400, 400, -20, 120, -100) ≈ 0.000749392731398951
        end
        @test begin
            Wigxjpf.wig3jj(140, 150, 160, 40, -80, 40) ≈ -0.00845794815539587
        end
    end

    @testset "Evaluate Wigner 6-j symbols" begin
        @test begin
            Wigxjpf.wig6jj(4, 4, 2, 4, 2, 2) ≈ -0.1
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 0, 4, 4, 2) ≈ 0.258198889747161
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 2, 4, 4, 2) ≈ -0.223606797749979
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 4, 4, 4, 2) ≈ 0.152752523165195
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 0, 4, 4, 4) ≈ -0.258198889747161
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 0, 4, 4, 2) ≈ 0.258198889747161
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 2, 4, 4, 4) ≈ 0.074535599249993
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 2, 4, 4, 2) ≈ -0.223606797749979
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 4, 4, 4, 4) ≈ 0.152752523165195
        end
        @test begin
            Wigxjpf.wig6jj(2, 2, 4, 4, 4, 2) ≈ 0.152752523165195
        end
        @test begin
            Wigxjpf.wig6jj(4, 4, 2, 4, 2, 4) ≈ 0.152752523165195
        end
        @test begin
            Wigxjpf.wig6jj(7, 6, 3, 2, 3, 6) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig6jj(8, 8, 2, 8, 6, 2) ≈ -0.0277777777777778
        end
        @test begin
            Wigxjpf.wig6jj(12, 12, 8, 9, 7, 11) ≈ 0.0378232878232878
        end
        @test begin
            Wigxjpf.wig6jj(13, 12, 3, 6, 7, 12) ≈ 0.0
        end
        @test begin
            Wigxjpf.wig6jj(16, 16, 16, 16, 14, 14) ≈ 0.020221595293569
        end
        @test begin
            Wigxjpf.wig6jj(16, 16, 16, 16, 16, 16) ≈ -0.0126520807231535
        end
        @test begin
            Wigxjpf.wig6jj(40, 40, 40, 40, 40, 40) ≈ -0.00502940645686796
        end
        @test begin
            Wigxjpf.wig6jj(256, 240, 144, 224, 96, 160) ≈ 1.19377022891155e-17
        end
        @test begin
            Wigxjpf.wig6jj(460, 160, 300, 380, 460, 240) ≈ 2.42701001304468e-24
        end
        @test begin
            Wigxjpf.wig6jj(400, 400, 400, 400, 400, 400) ≈ 0.000155903212413242
        end
        @test begin
            Wigxjpf.wig6jj(160, 140, 120, 120, 140, 160) ≈ 0.000271672365647525
        end
    end
    @testset "Evaluate Wigner 9-j symbols" begin
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 2, 4, 6, 0, 4, 4) ≈ 0.03614031611621
        end
        @test begin
            Wigxjpf.wig9jj(1, 3, 4, 3, 1, 4, 2, 2, 0) ≈ 0.0645497224367903
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 4, 6, 10) ≈ -0.00141609931936472
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 4, 8, 10) ≈ 0.00793146728313409
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 6, 4, 10) ≈ 0.00759958641837765
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 6, 6, 10) ≈ 0.00851133416822978
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 8, 2, 10) ≈ 0.0108588135723727
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 8, 4, 10) ≈ 0.00335110262166189
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 8, 6, 10) ≈ -0.0050301051199454
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 6, 4, 8, 8, 8, 10) ≈ 0.00012246297616039
        end
        @test begin
            Wigxjpf.wig9jj(2, 4, 6, 4, 6, 8, 6, 8, 10) ≈ -0.000922146636432351
        end
        @test begin
            Wigxjpf.wig9jj(2, 6, 4, 3, 5, 4, 1, 1, 0) ≈ -0.0281718084909506
        end
        @test begin
            Wigxjpf.wig9jj(6, 8, 4, 7, 7, 4, 1, 1, 2) ≈ 0.0230021853114118
        end
        @test begin
            Wigxjpf.wig9jj(2, 6, 8, 1, 7, 6, 1, 1, 2) ≈ -0.00595238095238095
        end
        @test begin
            Wigxjpf.wig9jj(6, 7, 7, 5, 6, 7, 1, 1, 2) ≈ -0.00215400852516591
        end
        @test begin
            Wigxjpf.wig9jj(17, 19, 14, 25, 16, 17, 16, 21, 19) ≈
                0.000281298301912545
        end
        @test begin
            Wigxjpf.wig9jj(30, 30, 30, 30, 6, 30, 30, 36, 20) ≈
                -7.78324615309539e-5
        end
        @test begin
            Wigxjpf.wig9jj(90, 60, 40, 90, 30, 70, 180, 90, 90) ≈
                -6.51130967998823e-7
        end
        @test begin
            Wigxjpf.wig9jj(120, 140, 260, 100, 140, 240, 120, 100, 80) ≈
                5.35253924139905e-16
        end
        @test begin
            Wigxjpf.wig9jj(200, 160, 100, 100, 200, 140, 120, 100, 200) ≈
                1.05597798065761e-7
        end
        @test begin
            Wigxjpf.wig9jj(10, 1, 9, 10, 1, 11, 18, 2, 20) ≈ 0.00257786760370727
        end
        @test begin
            Wigxjpf.wig9jj(30, 30, 60, 30, 6, 30, 30, 36, 60) ≈
                0.000168384777511567
        end
        @test begin
            Wigxjpf.wig9jj(40, 20, 60, 60, 60, 120, 20, 40, 60) ≈
                0.000268744961031981
        end
        @test begin
            Wigxjpf.wig9jj(60, 40, 20, 60, 20, 40, 120, 60, 60) ≈
                0.000268744961031981
        end
        @test begin
            Wigxjpf.wig9jj(90, 60, 40, 90, 30, 70, 180, 90, 90) ≈
                -6.51130967998823e-7
        end
        @test begin
            Wigxjpf.wig9jj(100, 102, 104, 106, 108, 110, 112, 114, 116) ≈
                4.18840599233205e-6
        end
        @test begin
            Wigxjpf.wig9jj(148, 134, 120, 164, 120, 140, 20, 40, 60) ≈
                4.94488048916531e-6
        end
        @test begin
            Wigxjpf.wig9jj(168, 180, 122, 120, 128, 80, 104, 80, 60) ≈
                -7.94917060961424e-8
        end
        @test begin
            Wigxjpf.wig9jj(188, 134, 172, 122, 146, 104, 140, 120, 160) ≈
                -1.86808574631986e-7
        end
        @test begin
            Wigxjpf.wig9jj(120, 140, 230, 100, 140, 220, 120, 100, 80) ≈
                -1.36799650122649e-6
        end
        @test begin
            Wigxjpf.wig9jj(200, 160, 100, 100, 200, 140, 120, 100, 200) ≈
                1.05597798065761e-7
        end
        @test begin
            Wigxjpf.wig9jj(40, 40, 80, 40, 40, 80, 40, 40, 80) ≈
                0.000111633558388972
        end
    end

    Wigxjpf.wig_temp_free()
    Wigxjpf.wig_table_free()

    @testset "Multi-threading support" begin
        # Test thread-safety (regression test for old Windows threading bug)
        Wigxjpf.wig_table_init(400, 9)

        # Each thread needs its own temp storage
        results = Vector{Float64}(undef, Threads.nthreads())

        Threads.@threads for i in 1:Threads.nthreads()
            # Initialize thread-local temp storage
            Wigxjpf.wig_thread_temp_init(400)

            # Compute different values in each thread
            if i % 3 == 1
                results[i] = Wigxjpf.wig3jj(3, 3, 2, 3, -1, -2)
            elseif i % 3 == 2
                results[i] = Wigxjpf.wig6jj(4, 4, 2, 4, 2, 2)
            else
                results[i] = Wigxjpf.wig9jj(2, 4, 6, 2, 4, 6, 0, 4, 4)
            end

            # Clean up thread-local storage
            Wigxjpf.wig_temp_free()
        end

        # Verify results are correct (no corruption from threading issues)
        for i in 1:Threads.nthreads()
            if i % 3 == 1
                @test results[i] ≈ -0.316227766016838
            elseif i % 3 == 2
                @test results[i] ≈ -0.1
            else
                @test results[i] ≈ 0.03614031611621
            end
        end

        Wigxjpf.wig_table_free()
    end

    @testset "Float128 precision (all platforms, pure Julia)" begin
        # Initialize both Float64 and Float128 (now works natively on macOS/ARM64/Linux/Windows!)
        Wigxjpf.wig_table_init(400, 9)
        Wigxjpf.wig_temp_init(400)
        wig_table_init(Float128, 400, 9)
        wig_temp_init(Float128, 400)

        @testset "Wigner 3-j with Float128" begin
            result_f64 = Wigxjpf.wig3jj(3, 3, 2, 3, -1, -2)
            result_f128 = Wigxjpf.wig3jj(Float128, 3, 3, 2, 3, -1, -2)

            @test result_f128 isa Float128
            @test Float64(result_f128) ≈ result_f64 rtol = 1.0e-15

            result_f128 = Wigxjpf.wig3jj(Float128, 400, 400, 400, -20, 120, -100)
            @test result_f128 isa Float128
            @test abs(Float64(result_f128) - 0.000749392731398951) < 1.0e-15
        end

        @testset "Wigner 6-j with Float128" begin
            result_f64 = Wigxjpf.wig6jj(4, 4, 2, 4, 2, 2)
            result_f128 = Wigxjpf.wig6jj(Float128, 4, 4, 2, 4, 2, 2)

            @test result_f128 isa Float128
            @test Float64(result_f128) ≈ result_f64 rtol = 1.0e-15

            result_f128 = Wigxjpf.wig6jj(Float128, 400, 400, 400, 400, 400, 400)
            @test result_f128 isa Float128
            @test abs(Float64(result_f128) - 0.000155903212413242) < 1.0e-15
        end

        @testset "Wigner 9-j with Float128" begin
            result_f64 = Wigxjpf.wig9jj(2, 4, 6, 2, 4, 6, 0, 4, 4)
            result_f128 = Wigxjpf.wig9jj(Float128, 2, 4, 6, 2, 4, 6, 0, 4, 4)

            @test result_f128 isa Float128
            @test Float64(result_f128) ≈ result_f64 rtol = 1.0e-15

            result_f128 = Wigxjpf.wig9jj(Float128, 200, 160, 100, 100, 200, 140, 120, 100, 200)
            @test result_f128 isa Float128
            @test abs(Float64(result_f128) - 1.05597798065761e-7) < 1.0e-20
        end

        Wigxjpf.wig_temp_free()
        Wigxjpf.wig_table_free()
        wig_temp_free(Float128)
        wig_table_free(Float128)
    end

    @testset "BigFloat arbitrary precision & zero-init auto-growth" begin
        bf3 = setprecision(256) do;
            wig3jj(BigFloat, 400, 400, 400, -20, 120, -100)
        end
        f128_3 = wig3jj(Float128, 400, 400, 400, -20, 120, -100)
        @test abs(BigFloat(f128_3) - bf3) / abs(bf3) < 1.0e-32

        bf6 = setprecision(256) do;
            wig6jj(BigFloat, 400, 400, 400, 400, 400, 400)
        end
        f128_6 = wig6jj(Float128, 400, 400, 400, 400, 400, 400)
        @test abs(BigFloat(f128_6) - bf6) / abs(bf6) < 1.0e-32
    end

    @testset "Schulten-Gordon recurrence wig3jj_all_j3 / wig3jj_all_j3!" begin
        test_pairs = [
            (2, 2, 2, 0),
            (3, 3, 3, -1),
            (10, 10, 0, 0),          # m1 = m2 = 0 (2-term Gaunt fast path!)
            (40, 60, 0, 0),          # large m1 = m2 = 0
            (20, 20, 4, -4),         # tj3_min == 0 (m3 = 0, m1 = -m2 != 0)
            (30, 60, 4, 4),          # general asymmetric integers
            (31, 45, -7, 13),        # general half-integers
            (120, 140, -20, 40),     # large j3 sweep (121 values!)
            (200, 200, -20, 120),    # huge j3 sweep (151 values!)
        ]
        for (tj1, tj2, tm1, tm2) in test_pairs
            tm3 = -(tm1 + tm2)
            lo, hi, vals = wig3jj_all_j3(tj1, tj2, tm1, tm2)
            @test lo == max(abs(tj1 - tj2), abs(tm3))
            @test hi == tj1 + tj2
            # Verify orthogonality Σ (2j3 + 1) f(j3)^2 == 1
            ortho = sum((lo + 2 * (k - 1) + 1) * vals[k]^2 for k in eachindex(vals))
            @test isapprox(ortho, 1.0; rtol = 1.0e-13)
            # Cross-check EVERY j3 against exact prime-factorized wig3jj!
            for (k, tj3) in enumerate(lo:2:hi)
                ref = wig3jj(tj1, tj2, tj3, tm1, tm2, tm3)
                @test isapprox(vals[k], ref; atol = 1.0e-13, rtol = 1.0e-12)
            end
        end

        # Zero-allocation in-place wig3jj_all_j3! + Float128 recurrence accuracy
        buf = zeros(Float64, 200)
        wig3jj_all_j3!(buf, 60, 80, 4, -10)
        @test (@allocated wig3jj_all_j3!(buf, 60, 80, 4, -10)) == 0

        lo128, hi128, v128 = wig3jj_all_j3(Float128, 30, 60, 4, 4)
        for (k, tj3) in enumerate(lo128:2:hi128)
            ref128 = wig3jj(Float128, 30, 60, tj3, 4, 4, -8)
            @test abs(v128[k] - ref128) < Float128(1.0e-30)
        end

        # Nodal-zero at meeting point regression test (e.g. (6, 6, 6; -2, 4, -2) == 0)
        for (tj1, tj2, tm1, tm2) in [(6, 6, -2, 4), (8, 10, -2, 4), (10, 12, 2, 0), (10, 14, -2, 4)]
            lo_n, hi_n, vn = wig3jj_all_j3(tj1, tj2, tm1, tm2)
            for (k, tj3) in enumerate(lo_n:2:hi_n)
                @test isapprox(vn[k], wig3jj(tj1, tj2, tj3, tm1, tm2, -(tm1 + tm2)); atol = 1.0e-13, rtol = 1.0e-12)
            end
        end

        # Float32 precision support (floatmax-safe rescaling thresholds)
        lo32, hi32, v32 = wig3jj_all_j3(Float32, 30, 60, 4, 4)
        @test eltype(v32) === Float32 && all(isfinite, v32)
        for (k, tj3) in enumerate(lo32:2:hi32)
            @test isapprox(Float64(v32[k]), wig3jj(30, 60, tj3, 4, 4, -8); atol = 1.0e-5, rtol = 1.0e-4)
        end

        # Invalid inputs return empty range (1, -1)
        @test wig3jj_all_j3(4, 4, 6, 0) == (1, -1, Float64[])
        @test wig3jj_all_j3(4, 4, 1, 0) == (1, -1, Float64[])
    end

    @testset "Schulten-Gordon recurrence wig6jj_all_j6 / wig6jj_all_j6!" begin
        test_tuples = [
            (4, 4, 2, 4, 2),         # small integers
            (2, 2, 0, 4, 4),         # j3 = 0
            (4, 4, 4, 4, 4),         # tj6_min == 0!
            (12, 12, 8, 9, 7),       # half-integers
            (16, 16, 16, 16, 14),    # medium symmetric
            (40, 40, 40, 40, 40),    # medium (41 values, tj6_min == 0)
            (50, 60, 30, 40, 70),    # asymmetric integers
            (31, 45, 22, 37, 29),    # asymmetric half-integers
            (120, 140, 80, 100, 120), # large 6j sweep (121 values!)
        ]
        for (tj1, tj2, tj3, tj4, tj5) in test_tuples
            lo, hi, vals = wig6jj_all_j6(tj1, tj2, tj3, tj4, tj5)
            @test lo == max(abs(tj1 - tj5), abs(tj2 - tj4))
            @test hi == min(tj1 + tj5, tj2 + tj4)
            # Orthogonality: Σ (2j6 + 1)(2j3 + 1) g(j6)^2 == 1
            ortho = sum((lo + 2 * (k - 1) + 1) * (tj3 + 1) * vals[k]^2 for k in eachindex(vals))
            @test isapprox(ortho, 1.0; rtol = 1.0e-12)
            for (k, tj6) in enumerate(lo:2:hi)
                ref = wig6jj(tj1, tj2, tj3, tj4, tj5, tj6)
                @test isapprox(vals[k], ref; atol = 1.0e-13, rtol = 1.0e-11)
            end
        end

        buf = zeros(Float64, 200)
        wig6jj_all_j6!(buf, 50, 60, 30, 40, 70)
        @test (@allocated wig6jj_all_j6!(buf, 50, 60, 30, 40, 70)) == 0

        lo128, hi128, v128 = wig6jj_all_j6(Float128, 30, 40, 20, 34, 26)
        for (k, tj6) in enumerate(lo128:2:hi128)
            ref128 = wig6jj(Float128, 30, 40, 20, 34, 26, tj6)
            @test abs(v128[k] - ref128) < Float128(1.0e-29)
        end

        # Nodal-zero 6-j meeting point regression tests
        for (tj1, tj2, tj3, tj4, tj5) in [(4, 6, 4, 8, 6), (4, 12, 14, 18, 12), (4, 22, 20, 22, 6), (6, 8, 12, 12, 12)]
            lo_n, hi_n, vn = wig6jj_all_j6(tj1, tj2, tj3, tj4, tj5)
            for (k, tj6) in enumerate(lo_n:2:hi_n)
                @test isapprox(vn[k], wig6jj(tj1, tj2, tj3, tj4, tj5, tj6); atol = 1.0e-13, rtol = 1.0e-12)
            end
        end

        @test wig6jj_all_j6(2, 2, 10, 4, 4) == (1, -1, Float64[])
    end

    @testset "Adversarial edge cases (Float16/Float32, typemin, ArgumentError, UInt256 rounding)" begin
        # Float16 & Float32 exactness (no NaN / underflow corruption)
        @test isapprox(Float64(wig3jj(Float16, 30, 60, 80, 4, 4, -8)), wig3jj(30, 60, 80, 4, 4, -8); rtol = 5.0e-3)
        @test isapprox(Float64(wig3jj(Float16, 400, 400, 400, -20, 120, -100)), wig3jj(400, 400, 400, -20, 120, -100); rtol = 5.0e-3)
        @test isapprox(Float64(wig6jj(Float16, 40, 40, 40, 40, 40, 40)), wig6jj(40, 40, 40, 40, 40, 40); rtol = 5.0e-3)
        _, _, v16_3 = wig3jj_all_j3(Float16, 16, 16, 0, 0)
        @test all(isfinite, v16_3)
        _, _, v16_6 = wig6jj_all_j6(Float16, 10, 10, 10, 10, 10)
        @test all(isfinite, v16_6)
        _, _, v32_3 = wig3jj_all_j3(Float32, 200, 200, 180, -140)
        @test all(isfinite, v32_3)
        _, _, v32_6 = wig6jj_all_j6(Float32, 460, 160, 300, 380, 460)
        @test all(isfinite, v32_6)

        # typemin(Int) & typemin(Int128) safety
        @test wig3jj_all_j3(4, 4, typemin(Int), 0) == (1, -1, Float64[])
        @test wig3jj(4, 4, 4, typemin(Int), 0, 0) == 0.0
        m = Wigxjpf.Mwi()
        Wigxjpf.mwi_set_i128!(m, typemin(Int128))
        @test m.neg && m.len == 2 && m.limbs[1] == 0 && m.limbs[2] == (UInt64(1) << 63)

        # _u256_to_f64 single-rounded exactness
        u = (0x8f7dbd3f379ee8d1, 0x0b335fb6e2bb7dc8, 0xa53f8facaf896bf4, 0x0000000000000001)
        exact_u = Float64(
            BigInt(u[1]) + (BigInt(u[2]) << 64) + (BigInt(u[3]) << 128) + (BigInt(u[4]) << 192)
        )
        @test Wigxjpf._u256_to_f64(u) == exact_u

        # Public input validation throws ArgumentError
        @test_throws ArgumentError wig_table_init(-1, 3)
        @test_throws ArgumentError wig_table_init(10, 5)
        @test_throws ArgumentError wig_temp_init(-1)
    end
end
