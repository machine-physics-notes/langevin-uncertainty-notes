import json
from closed import acd, window
gs=(.05,.1,.2,.5,1,2,4,8,16)
j={"W1":dict(verdict="CONFIRMED",claimed="even orders only",value="same",proof="complete"),
"W2":dict(verdict="CONFIRMED",claimed="table at g=1,.2,4",value={g:acd(g) for g in (1,.2,4)},proof="closed form proved; numbers by 3 routes"),
"W3":dict(verdict="CONFIRMED",claimed="window -0.59664..-0.29720, min -0.108609",value=[window(1),acd(1)[2]-acd(1)[1]**2/4/acd(1)[0]],proof="complete, for all g>0"),
"W4":dict(verdict="REFUTED",claimed="-0.30, -0.12",value="ends -> 0 linearly: -1.1675057 g, -0.4282634 g",proof="complete"),
"W5":dict(verdict="CONFIRMED",claimed="limits",value="same; relative corrections O(1/g^2)",proof="complete"),
"W6":dict(verdict="CONFIRMED",note="structure exact; quoted coefficient off by 0.1 percent",claimed="1.998",value=1.9958627,proof="scaling and selection rule proved; coefficient numerical"),
"W7":dict(verdict="CONFIRMED",claimed="a>0",value="a=J2/g^7>0",proof="complete"),
"table":{g:dict(zip(("a","c","d","r1","r2"),acd(g)+window(g))) for g in gs}}
json.dump(j,open(__file__.replace("verdicts.py","verdicts.json"),"w"),indent=1)
