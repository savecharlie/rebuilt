"""Print the rational equal-area cuttings of r pieces, with the smallest n that puts them on the grid."""
import pickle,sys
from math import lcm
from forms import *
r=int(sys.argv[1])
for c,Rs,mn,rk,S in pickle.load(open(f'runs/forms_r{r}.pkl','rb')):
    if all(rat(x) is not None for x in c):
        ex=lambda R:(lambda L:max(v[i:]+v[:i] for t in[(L[4],L[2],L[1],L[5],L[3],L[0])] for v in(t,t[::-1]) for i in range(6)))(lens(tuple(rat(x) for x in R)));d=[ex(R) for R in Rs];n=lcm(*[rat(x).denominator for R in Rs for x in R])
        print('n =',n,'area',6*n*n/r,'different',len(set(d)),'slack',round(float(mn),4),[tuple(int(x*n) for x in t) for t in d])
