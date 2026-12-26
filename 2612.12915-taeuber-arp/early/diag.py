import sys; from search import *
for r in map(int,sys.argv[1:]):
    O,o=run(r,2000)
    T=canon(cut((F(0),F(2),F(0),F(2),F(1),F(3)),0,F(1))[0])
    print(r,'half',len(o(T,r//2)), 'sample', [[tuple(map(str,t)) for t in S] for S in list(o(T,r//2))[:1]][:1])
    if r==24:
        R=(F(0),F(2),F(0),F(2),F(1),F(3))
        for k in range(1,24):
            c=solve(R,0,k*F(1,4))
            if c is not None:
                a,b=cut(R,0,c); print('k',k,'c',c,len(o(canon(a),k)),len(o(canon(b),24-k)))
