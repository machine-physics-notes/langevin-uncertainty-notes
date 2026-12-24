import sys
p=sys.argv[1]; s=open(p).read()
s=s.replace("sinp = (T(p) - T(p).T)/2j;","sinp = p*(T(p) - T(p).T)/2j;   # -V' = A p sin(p x); factor p was missing in run 1\n    ").replace("    \n     cosn","\n    cosn").replace("    cosn","cosn") if "p*(T(p)" not in s else s
s=s.replace("run 1\ncosn","run 1\n    cosn").replace("run 1\n cosn","run 1\n    cosn")
open(p,"w",newline="\n").write(s)
