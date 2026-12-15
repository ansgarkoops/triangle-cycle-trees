# timing.py  version 1.1  (2026-12-13: relative paths for the public release)
import os
import sys, time, random
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '.')); sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)), '../uniform')); sys.setrecursionlimit(1000000)
from ps_sampler import sample
from tct_rec import encode
from collections import defaultdict, deque
def bfs(adj, s, t=None):
    d={s:0};q=deque([s])
    while q:
        u=q.popleft()
        if u==t: return d
        for v in adj[u]:
            if v not in d: d[v]=d[u]+1;q.append(v)
    return d
def bibfs(adj,s,t):
    if s==t: return 0
    ds,dt={s:0},{t:0}; fs,ft=[s],[t]
    while fs and ft:
        if len(fs)>len(ft): ds,dt,fs,ft=dt,ds,ft,fs
        nf=[]; best=None
        for u in fs:
            for v in adj[u]:
                if v in dt:
                    c=ds[u]+1+dt[v]; best=c if best is None else min(best,c)
                if v not in ds: ds[v]=ds[u]+1; nf.append(v)
        if best is not None: return best
        fs=nf
for n in (10000,100000):
    rng=random.Random(0); faces=[tuple(f) for f in sample(n,rng)]
    nb=defaultdict(set)
    for a,b,c in faces: nb[a]|={b,c};nb[b]|={a,c};nb[c]|={a,b}
    r=rng.choice(sorted(nb)); v0=next(iter(nb[r]))
    t0=time.time(); REC={}; encode(faces,r,v0,REC=REC); t_enc=time.time()-t0
    t0=time.time()
    dr=bfs(nb,r); vtc={r:None}
    for t,walk in REC['walks'].items():
        for v in walk: vtc.setdefault(v,t)
    ring=defaultdict(lambda: defaultdict(set))
    for f,t,k in REC['faces']:
        a,b,c=f; ring[t][a]|={b,c}; ring[t][b]|={a,c}; ring[t][c]|={a,b}
    up={v:min(w for w in ring[vtc[v]][v] if dr[w]==dr[v]-1) for v in nb if v!=r}
    t_prep=time.time()-t0
    def chain(v):
        out=[]
        while v!=r: out.append((vtc[v],v)); v=up[v]
        return out
    def bound(u,v,all_levels=True):
        cu=chain(u); au={t:x for t,x in cu}; best=dr[u]+dr[v]
        common=[(t,y) for t,y in chain(v) if t in au]
        for t,y in (common if all_levels else common[:1]):
            x=au[t]; dx=bfs(ring[t],x,y); best=min(best,(dr[u]-dr[x])+dx[y]+(dr[v]-dr[y]))
        return best
    def tree(u,v):
        a=[x for _,x in chain(u)]+[r]; b=[x for _,x in chain(v)]+[r]; p={x:i for i,x in enumerate(a)}
        j=next(i for i,x in enumerate(b) if x in p); return p[b[j]]+j
    V=[x for x in nb if x!=r]; pairs=[(rng.choice(V),rng.choice(V)) for _ in range(300)]
    T={}
    for name,fn in (('TCT bound, all levels',lambda u,v:bound(u,v)),('TCT bound, split TC only',lambda u,v:bound(u,v,False)),('BFS-tree bound',tree),('exact: BFS from u',lambda u,v:bfs(nb,u,v)[v]),('exact: bidirectional BFS',lambda u,v:bibfs(nb,u,v))):
        t0=time.time()
        for u,v in pairs: fn(u,v)
        T[name]=(time.time()-t0)/len(pairs)*1000
    print('n=%d  encode %.1f s, index (rungs, ring adjacency) %.1f s' % (n,t_enc,t_prep))
    for k,v in T.items(): print('   %-26s %8.3f ms/pair' % (k,v))
