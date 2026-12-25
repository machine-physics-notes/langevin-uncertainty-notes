import sys; sys.path.insert(0, '../low2'); import cert_low as c
R = c.integrals()
print('g0=.15, gD=.2440:', c.final(R, 3, 20, c.Q(2440, 10000))[0].str(6))
c.ak = -c.ak; R2 = c.integrals(); c.ak = -c.ak
c.Q0 = c.Q
R3 = dict(R); R3['mean'] = -R['mean']; print('sign of <w> flipped:', c.final(R3, 1, 10, c.Q(221412, 1000000))[0].str(6))
c.ak = -c.ak; print('a_k sign flipped consistently:', c.final(R2, 1, 10, c.Q(221412, 1000000))[0].str(6))
for z in ('0.1','0.05'): pass
