p='b3_probe.cpp'
s=open(p).read()
a="bool finish = true, int drop = 0, int frev = 0, IntegerVector perm = IntegerVector(0)) {"
assert s.count(a)==1
s=s.replace(a,"bool finish = true, int drop = 0, int frev = 0, IntegerVector perm = IntegerVector(0), bool tswap = false) {")
a="  if (perm.size() == (int)cols.size())"
assert s.count(a)==1
s=s.replace(a,"  if (tswap) std::swap(rows, cols);\n"+a)
open(p,'w').write(s)
