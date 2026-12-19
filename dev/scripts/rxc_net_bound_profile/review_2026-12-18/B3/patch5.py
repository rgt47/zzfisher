p='b3_orient.cpp'
s=open(p).read()
a="SEXP nettree_switch(IntegerMatrix dat, bool settle = true,\n                    bool finish = true, bool stats = false) {"
assert s.count(a)==1
s=s.replace(a,"SEXP b3_orient(IntegerMatrix dat, bool tswap = false, bool settle = true,\n                    bool finish = true, bool stats = false) {")
i=s.index("SEXP b3_orient")
j=s.index("BoundNetwork2 net(", i)
print(s[i:j+80])
s=s[:j]+"if (tswap) std::swap(rows, cols);\n  "+s[j:]
open(p,'w').write(s)
