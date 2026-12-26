import sys,numpy as np
from scipy.spatial import cKDTree
def rd(p):
    rows={l for l in open(p) if l.startswith('S ') and l.endswith('\n')}
    L=[np.fromstring(l[2:],sep=' ') for l in rows];m=max(map(len,L));return np.unique(np.array([x for x in L if len(x)==m]),axis=0)
def uniq(X):  # merge rounding twins
    t=cKDTree(X);p=t.query_pairs(12,output_type='ndarray');k=np.ones(len(X),bool);k[p[:,1]]=False if len(p) else k[p[:,1]];return X[k]
a,b=(uniq(rd(p)) for p in sys.argv[1:3])
f=lambda x,y:x[np.isinf(cKDTree(y).query(x,distance_upper_bound=12)[0])]
A,B=f(a,b),f(b,a);print(sys.argv[1:3],'distinct',len(a),len(b),'only first',len(A),'only second',len(B))
if len(sys.argv)>3:np.save(sys.argv[3],B)
