"""Check Henry Briggs's 54 square roots of ten, one line at a time. Needs mpmath. Runs in a second.
(Searched GitHub and the web on Dec 29 2026 for an existing check of this table and found none; Ian Bruce's notes compare
eleven of the lines with the true roots.)

own   = his line minus the true square root of his line above, in units of his last figure: what went wrong HERE
total = his line minus the true root of ten, in the same units: what has piled up
"""
from decimal import Decimal as D, getcontext
from mpmath import mp, mpf, sqrt, log, nstr
mp.dps, getcontext().prec = 70, 80

rows = {}
for line in open('table_1624.txt', encoding='utf-8'):
    if line[0] != '#':
        k, d = line.split(); rows[int(k)] = d.replace(',', '')
val = {k: mpf(d[0] + '.' + d[1:]) for k, d in rows.items()}
unit = {k: mpf(10) ** -(len(d) - 1) for k, d in rows.items()}
true = {k: mpf(10) ** (mpf(1) / 2 ** k) for k in rows}

print('line  places        own       total')
above, bad = mpf(10), []
for k in range(1, 55):
    own = (val[k] - sqrt(above)) / unit[k]
    if abs(own) > 6: bad.append(k)
    print(f'{k:3d}   {len(rows[k])-1:3d}   {nstr(own, 5):>12s}  {nstr((val[k] - true[k]) / unit[k], 5):>12s}' + ('   <--' if abs(own) > 6 else ''))
    above = val[k]
assert bad == [2, 5], bad

b1, b2 = (D(rows[k][0] + '.' + rows[k][1:]) for k in (1, 2))
print('\nline 1          ', b1, '\nline 2, squared ', (b2 * b2).quantize(D('1e-28')), '\ndifference      ', (b1 - b2 * b2).quantize(D('1e-28')))
assert (b1 - D('1e-19')).sqrt().quantize(D('1e-26')) == b2        # the exact root of a number 1 too small in the 19th place
b4, b5 = (D(rows[k][0] + '.' + rows[k][1:]) for k in (4, 5))
assert b4.sqrt().quantize(D('1e-28')) == b5 - D('1e-27')            # and line 5 is 1 too big in the 27th

# From line 2 down it is a table for this number, not for ten:
other = mpf(str(b2 ** 4)); print('\nline 2 to the 4th', nstr(other, 24))
for k in (3, 10, 20, 40): print(f'line {k:2d}: against that {nstr((val[k] - other ** (mpf(1) / 2 ** k)) / unit[k], 4)}, against ten {nstr((val[k] - true[k]) / unit[k], 4)}')

# The multiplier at the end (p. 11): 2^-54 over what is left of line 54, with the extra figures he gives in the text.
his, exact, stop = mpf('1.27819149320032344165e-16'), true[54] - 1, mpf(1) / 2 ** 54
print('\nmultiplier, his           ', nstr(stop / his, 21), '\n  exact, stopping at 54   ', nstr(stop / exact, 21), '\n  1/ln 10                 ', nstr(1 / log(10), 21))
gap = stop / his - stop / exact
slip = (val[2] - sqrt(val[1])) / val[2] / 2 ** 52
print('what he divided, low by   ', nstr(exact - his, 4), '\nprinted line 54, high by  ', nstr(val[54] - true[54], 4))
print('stopping at 54 costs      ', nstr(stop / exact - 1 / log(10), 4), '\nleft over                 ', nstr(gap, 4), '\nshare of that from line 2 ', nstr(slip / (his - exact), 3))
# Relative to what is being measured, the slip never shrinks:
for k in (2, 20, 54):
    e = (val[2] - sqrt(val[1])) / val[2] / 2 ** (k - 2)
    print(f'line {k:2d}: slip / (root - 1) = {nstr(e / (true[k] - 1), 3)}')
