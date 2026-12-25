import sys; sys.path.insert(0, '../low2'); sys.dont_write_bytecode = True
import certD, time; t = time.time(); f, lo, hi, tot = certD.bound(1, 80, 64, 1000); print('gD(1/80)', f, lo.str(12), hi.str(12), time.time() - t)
