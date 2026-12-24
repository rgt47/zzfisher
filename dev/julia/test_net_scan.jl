# Tests for net_scan.jl. Usage: julia dev/julia/test_net_scan.jl
using Test
include("net_scan.jl")

const REFERENCE = joinpath(@__DIR__, "../../inst/tinytest/exact_rx2.txt")
ints(s) = parse.(Int, split(s, ","))

function reference_errors(T)
  err = Float64[]
  for line in eachline(REFERENCE)
    _, p, y, r = split(line)
    x = [ints(y) ints(r) .- ints(y)]
    exact = parse(BigFloat, p)
    exact > 1e-290 || continue
    # Float64 refuses tables with larger totals.
    T == Float64 && sum(x) > 1000 && continue
    push!(err, abs(net_scan(x, T) / exact - 1))
  end
  err
end

@testset "net_scan" begin
  err = reference_errors(BigInt)
  @test length(err) == 489
  @test maximum(err) < 1e-15
  err = reference_errors(Float64)
  println("Float64: ", length(err), " tables, largest relative error ",
          maximum(err))
  @test maximum(err) < 1e-12
  x = [3 1; 0 6; 5 2; 2 2]
  @test net_scan(x[4:-1:1, 2:-1:1]) == net_scan(x)
  @test net_scan([x; 0 0]) == net_scan(x)
  for x in ([530 470; 5 24], [300 250; 200 350])
    p = try net_scan(x, Float64) catch e e end
    @test p isa ErrorException || abs(p / net_scan(x) - 1) < 1e-10
  end
  @test_throws ErrorException net_scan([530 470; 5 24], Float64)
  @test net_scan([0 2; 0 3]) == 1
  @test net_scan([2 0; 3 0]) == 1
end
