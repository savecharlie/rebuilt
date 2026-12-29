"""Does the side of a flat throw foretell the steep one? His reference naan at 38 deg against the baguette, by balance angle.
python3 steep.py SLOPE"""
import sys, numpy as np, bread as B
ca = float(sys.argv[1]); Z = (-4, 0, 2, 3, 4, 6, 9, 12); out = []
for z in Z:
    r, y, b = B.paired(38, 1200, seed=11, naan=dict(B.NAAN, cm0=-ca*np.radians(z), cm=ca/2)); out.append(100*(r > b).mean())
print(f'{ca:4.2f}  ' + ''.join(f'{o:6.0f}%' for o in out))
