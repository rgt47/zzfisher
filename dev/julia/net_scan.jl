# Fisher's exact test for an m x 2 table: exact bounds plus merging.
#
# A version of dev/python/net_scan.py. Rows are placed one at a time. A
# partial table is settled at once if all or none of its completions
# count, and partial tables with the same remaining problem and the same
# product are merged.
#
# x: matrix of counts with two columns. With T = BigInt, the default, all
# arithmetic is on integers and only the final division rounds. With
# T = Float64 it is faster but rounds, and it stops with an error on
# tables too large for it (a total above about 1000).
#
#   net_scan([3 1; 0 6; 5 2])
#   net_scan([3 1; 0 6; 5 2], Float64)

function net_scan(x, T = BigInt)
  r, m, c = vec(sum(x, dims = 2)), size(x, 1), sum(x[:, 1])
  left = [sum(r[k:end]) for k in 1:m+1]
  choose(n, y) = T(binomial(big(n), y))
  all = choose(left[1], c)
  g = [[choose(n, y) for y in 0:n] for n in r]
  t = prod(g[k][x[k, 1] + 1] for k in 1:m)
  t += t * 345254 ÷ 10^12
  isfinite(all) && isfinite(t) || error("table too large for $T; use BigInt")
  child(k, a) = max(0, a - left[k + 1]):min(r[k], a)
  hi, lo = [ones(T, m + 1, c + 1) for _ in 1:2]
  for k in m:-1:1, a in 0:min(c, left[k])
    ends(z) = (g[k][y + 1] * z[k + 1, a - y + 1] for y in child(k, a))
    hi[k, a + 1], lo[k, a + 1] = maximum(ends(hi)), minimum(ends(lo))
  end
  total, states = zero(T), Dict((c, one(T)) => one(T))
  for k in 1:m
    new = empty(states)
    for ((a, q), w) in states, y in child(k, a)
      b, v = a - y, q * g[k][y + 1]
      if v * hi[k + 1, b + 1] <= t
        total += w * v * choose(left[k + 1], b)
      elseif v * lo[k + 1, b + 1] <= t
        new[b, v] = get(new, (b, v), zero(T)) + w
      end
    end
    states = new
  end
  Float64(total / all)
end
