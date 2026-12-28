#!/usr/bin/env python3
# valley_yardstick.py: the shape of valley floors, real against the joined reaches of `stacksim` (issue #2516). Plain Python.
#   real <square>...   main streams of real squares ($STACK_CACHE/real/<square>.height.fld, 10 m) to real-<square>.pkl, here
#   edges <name>,..    how straight and cornered river lines and floor edges are, real (real-*.pkl here) against runs `name`
#   mouths <name>,..   side inlets of the floor per 100 river widths, their width at the mouth and their length
# A run `name`: $STACK_CACHE/hills/s3-<seed>/<name>.{height.fld,line.txt}, seeds 7 42 1234 2024 3, joined reach, box=5000.
# Squares: wvA wvB wv16 oh16 ohio pa16 oz16 or16 ill book (19 reaches of 15 streams of 20 to 200 km2 in five of them are long enough).
# Real numbers, 2026-12-27 (5630 widths; W: river_width.h; spread: 10th to 90th percentile of the reaches)
#   edges (mean of the reaches), windows of 6 W:  river line straight 34 % (18-58)
#     floor edge 2 m over the river: straight 32 % (18-48), half in runs of 5.5 W or more, corners 2.3 /100 W, tight 7.6 %
#     floor edge 4 m over:           straight 32 % (16-53), 5.4 W, corners 2.2 /100 W, tight 6.6 %
#   mouths, per 100 W (disk r = 1 W):  4 m edge 6.1 (2.0-14.2), mouth 0.97 W, length 1.5 W, floor 4.3 W wide
#                                      2 m edge 7.3 (1.7-15.7), mouth 1.08 W, length 1.7 W, floor 2.4 W wide
#     (r = 0.5 W: 4.7 at 4 m, 6.6 at 2 m. A mouth's width is a count of 10 m cells: good to a cell or so.)
import sys,math,heapq,pickle,glob,struct,array,os
from multiprocessing import Pool
Q=os.path.expanduser(os.environ.get('STACK_CACHE','~/rg-sandbox/cache/stack'))+'/'
LO,HI=8e6/100,400e6/100 # cells of 10 m: 8 to 400 km2
class F:
    def __init__(s,p):
        b=open(p,'rb').read(); _,_,_,s.i0,s.j0,s.w,s.h,s.c,_=struct.unpack_from('<8sQQqqiiii',b,0); s.a=array.array('i'); s.a.frombytes(b[56:])
    def near(s,x,y):
        i=min(max(int((x+s.c//2)//s.c)-s.i0,0),s.w-1); j=min(max(int((y+s.c//2)//s.c)-s.j0,0),s.h-1); return s.a[j*s.w+i]
    def bil(s,x,y):
        fx=x/s.c-s.i0; fy=y/s.c-s.j0; i=min(max(int(fx),0),s.w-2); j=min(max(int(fy),0),s.h-2); u=min(max(fx-i,0),1); v=min(max(fy-j,0),1); k=j*s.w+i; a=s.a; w=s.w
        return (a[k]*(1-u)+a[k+1]*u)*(1-v)+(a[k+w]*(1-u)+a[k+w+1]*u)*v
def flow(H):
    w,h,a=H.w,H.h,H.a; N=w*h; seen=bytearray(N); to=[-1]*N; o=[]; q=[]; border=bytearray(N)
    for i in range(N):
        x,y=i%w,i//w
        if x in(0,w-1) or y in(0,h-1): seen[i]=1; border[i]=1; q.append((a[i],i))
    heapq.heapify(q); push,pop=heapq.heappush,heapq.heappop; nb=(1,-1,w,-w,w+1,w-1,1-w,-w-1)
    while q:
        z,i=pop(q); o.append(i)
        for d in nb:
            k=i+d
            if 0<=k<N and not seen[k]: seen[k]=1; to[k]=i; push(q,(max(z,a[k]),k))
    A=[1]*N; up=[-1]*N
    for i in reversed(o):
        t=to[i]
        if t>=0:
            A[t]+=A[i]
            if up[t]<0 or A[i]>A[up[t]]: up[t]=i
    return A,up,to
def run(n):
    H=F(Q+n+'.height.fld'); w,h,a=H.w,H.h,H.a; N=w*h; A,up,to=flow(H); out=[]
    ends=[i for i in range(N) if LO<=A[i]<HI and (to[i]<0 or A[to[i]]>=HI or up[to[i]]!=i)]
    for e in ends:
        p=[]; i=e; head=e
        while i>=0:
            if A[i]>=LO: p.append(i)
            head=i; i=up[i]
        p.reverse()
        if len(p)<150: continue
        x,y=head%w,head//w; rim=min(x,y,w-1-x,h-1-y)<30
        z=[a[i]/1000 for i in p]
        for k in range(1,len(z)): z[k]=min(z[k],z[k-1])
        out.append(('%s@%d,%d'%(n,(e%w)*10,(e//w)*10),[(((i%w)+H.i0)*10,((i//w)+H.j0)*10,q,A[i]/1e4) for i,q in zip(p,z)],rim))
    pickle.dump(out,open('real-%s.pkl'%n,'wb')); return n,[(r[0],len(r[1]),round(r[1][0][3]),round(r[1][-1][3]),round(r[1][0][2]-r[1][-1][2]),r[2]) for r in out]
def rule(area,fall): return 25*(area/45)**.375*(max(.3,min(50,fall))/6)**(-.1875) # fall permille
def resample(P,d):
    out=[P[0]]; left=d
    for (a,b),(c,e) in zip(P,P[1:]):
        l=math.hypot(c-a,e-b); t=left
        while t<=l: out.append((a+(c-a)*t/l,b+(e-b)*t/l)); t+=d
        left=t-l
    return out
def smooth(P,closed=False):
    g=[math.exp(-k*k/8) for k in range(-6,7)]; n=len(P); R=[]
    for i in range(n):
        sx=sy=s=0
        r=6 if closed else min(6,i,n-1-i)
        for k in range(-r,r+1): a,b=P[(i+k)%n]; w=g[k+6]; sx+=a*w; sy+=b*w; s+=w
        R.append((sx/s,sy/s))
    return R
def dev(P,i,j):
    (a,b),(c,d)=P[i],P[j]; ux,uy=c-a,d-b; l=math.hypot(ux,uy)
    if l<.5*(j-i)*STEP: return 9e9
    return max(abs((P[k][0]-a)*uy-(P[k][1]-b)*ux) for k in range(i+1,j))/l
STEP=0
def measure(lines,W,least=12):
    global STEP; STEP=W/4; tot=st=win=0; runs=[]; corners=tight=0
    for P in lines:
        if len(P)<3: continue
        R=resample(P,W/4)
        if len(R)<least*4: continue
        R=smooth(R); R=smooth(R) if False else R; n=len(R); L=(n-1)/4; tot+=L
        S4=[dev(R,i,i+16)<W/4 for i in range(n-16)]
        for i in range(n-24): win+=1; st+=dev(R,i,i+24)<W/4
        i=0
        while i<n-1: # greedy runs
            j=min(i+2,n-1)
            while j+1<n and dev(R,i,j+1)<W/4: j+=1
            runs.append((j-i)/4); i=j
        A=[math.atan2(b[1]-a[1],b[0]-a[0]) for a,b in zip(R,R[1:])]
        T=[math.remainder(b-a,math.tau) for a,b in zip(A,A[1:])] # turn at point k+1
        turn=[abs(sum(T[i:i+8])) for i in range(len(T)-7)]; last=-99
        for i,t in enumerate(turn):
            tight+=t>math.radians(60)
            if t>math.radians(60) and i-last>=12 and t==max(turn[max(0,i-6):i+7]):
                b=i; e=i+9
                if (0<=b-16 and S4[b-16]) or (e<len(S4) and S4[e]): corners+=1; last=i
    if not win: return None
    runs.sort(reverse=True); s=0; half=sum(runs)/2; n50=0
    for r in runs:
        s+=r
        if s>=half: n50=r; break
    return dict(len=tot,straight=100*st/win,n50=n50,top=runs[0],corners=100*corners/tot,tight=100*tight/(4*tot))
def contour(H,line,W,t,far=12):
    """pieces of the line `height over the river nearest by = t`, within far widths of it"""
    c=H.c; near={}; R=int(far*W/c)
    pts=[]; 
    for p in line:
        k=(round(p[0]/c)-H.i0,round(p[1]/c)-H.j0)
        if not pts or pts[-1][0]!=k: pts.append((k,p[2]))
    # nearest by growing rings: brute force over thinned points in buckets
    B={}
    for (i,j),z in pts: B.setdefault((i//R,j//R),[]).append((i,j,z))
    cells=set()
    for (bi,bj) in list(B):
        for y in range((bj-1)*R,(bj+2)*R):
            for x in range((bi-1)*R,(bi+2)*R):
                if 0<=x<H.w and 0<=y<H.h: cells.add((x,y))
    V={}
    for x,y in cells:
        best=R*R+1; z=None
        for a in(-1,0,1):
            for b in(-1,0,1):
                for i,j,q in B.get((x//R+a,y//R+b),()):
                    d=(x-i)**2+(y-j)**2
                    if d<best: best=d; z=q
        if z is not None: V[x,y]=H.a[y*H.w+x]/1000-z-t+1e-6
    # floor: the ground under t joined to the river
    seen=set(k for k,_ in pts if V.get(k,1)<=0); go=list(seen)
    for x,y in go:
        for a,b in((1,0),(-1,0),(0,1),(0,-1)):
            k=(x+a,y+b)
            if k not in seen and V.get(k,1)<=0: seen.add(k); go.append(k)
    area=len(seen)*c*c
    for k in V:
        if V[k]<=0 and k not in seen: V[k]=.01 # other low ground
    # marching squares
    nx={}
    def cut(p,q): u=V[p]/(V[p]-V[q]); return ((p[0]+(q[0]-p[0])*u+H.i0)*c,(p[1]+(q[1]-p[1])*u+H.j0)*c)
    pos={}; adj={}
    for x,y in V:
        q=[(x,y),(x+1,y),(x+1,y+1),(x,y+1)]
        if any(k not in V for k in q): continue
        e=[]
        for a,b in((0,1),(1,2),(2,3),(3,0)):
            p1,p2=q[a],q[b]
            if (V[p1]<=0)!=(V[p2]<=0): k=(min(p1,p2),max(p1,p2)); pos.setdefault(k,cut(p1,p2)); e.append(k)
        for a,b in zip(e[::2],e[1::2]): adj.setdefault(a,[]).append(b); adj.setdefault(b,[]).append(a)
    out=[]; used=set()
    for start in sorted(adj,key=lambda k:(len(adj[k]),k)):
        if start in used: continue
        P=[start]; used.add(start)
        while True:
            for k in adj[P[-1]]:
                if k not in used: used.add(k); P.append(k); break
            else: break
        out.append([pos[k] for k in P])
    return out,area
def say(name,W,L,m): print('%-26s W %3.0f  %5.0f W long  straight %3.0f%%  run N50 %4.1f top %4.1f  corners/100W %4.1f  tight %4.1f%%'%(name,W,m['len'],m['straight'],m['n50'],m['top'],m['corners'],m['tight']))
def one(a):
    name,path,line,W=a; H=F(path); xy=[p[:2] for p in line]; L=sum(math.dist(p,q) for p,q in zip(xy,xy[1:])); out={}
    out['line']=measure([xy],W); s=smooth(resample(xy,W/4)); far=10*W; sl=sum(math.dist(p,q) for p,q in zip(s,s[1:]))
    k=int(80); out['sinu']=sum(1 for _ in s) and sum(k/4*W for i in range(0,len(s)-k,k))/max(1,sum(math.dist(s[i],s[i+k]) for i in range(0,len(s)-k,k)))
    for t in(2,4):
        E,ar=contour(H,line,W,t); out['e%d'%t]=measure(E,W); out['w%d'%t]=ar/L/W
    return name,W,L,out
def table(R):
    print('%-20s %4s %5s %5s | river: str N50 top corn tight | floor W (2 m, 4 m) | edge 2 m: len str N50 top corn tight | edge 4 m: same'%('','W m','L/W','sinu'))
    f=lambda m:'%4.0f %4.1f %4.1f %4.1f %4.1f'%(m['straight'],m['n50'],m['top'],m['corners'],m['tight']) if m else '   -    -    -    -    -'
    for n,W,L,o in R: print('%-20s %4.0f %5.0f %5.2f | %s | %4.1f %4.1f | %4.0f %s | %4.0f %s'%(n,W,L/W,o['sinu'],f(o['line']),o['w2'],o['w4'],o['e2']['len'] if o['e2'] else 0,f(o['e2']),o['e4']['len'] if o['e4'] else 0,f(o['e4'])))
def pool(R,key): # length-weighted mean
    M=[o[key] for _,_,_,o in R if o[key]]; T=sum(m['len'] for m in M) or 1
    return {k:(sum(m[k]*m['len'] for m in M)/T if k!='len' else T) for k in M[0]} if M else None
def real(lo=20,wk=1.0):
    J=[]
    for p in sorted(glob.glob('real-*.pkl')):
        for n,L,rim in pickle.load(open(p,'rb')):
            for a,b in((lo,60),(60,200)):
                l=[q for q in L if a<=q[3]<b]
                if len(l)<100: continue
                d=sum(math.dist(u[:2],v[:2]) for u,v in zip(l,l[1:])); fall=(l[0][2]-l[-1][2])/d*1000; W=rule(sorted(q[3] for q in l)[len(l)//2],fall)*wk
                if d<40*W: continue
                J.append((n+'/%d %.0f‰'%(a,fall),Q+'real/%s.height.fld'%n.split('@')[0],l,W))
    return J
def ourline(s,n): return [tuple(map(float,l.split())) for l in open(Q+'hills/s3-%s/%s.line.txt'%(s,n))]
def ours(names,wk=1.0):
    J=[]
    for n in names:
        for s in('7','42','1234','2024','3'):
            L=ourline(s,n); W=sorted(p[4] for p in L)[len(L)//2]*wk; J.append(('%s %s'%(s,n),Q+'hills/s3-%s/%s.height.fld'%(s,n),[(x,y,z/1000,a/1000) for x,y,z,a,*_ in L],W))
    return J
def dem(a): # our river as the real ones are found: by routing over the ground, from the point nearest to the line's start to its end
    name,path,line,W=a; H=F(path); A,up,to=flow(H); at=lambda p:(round(p[1]/H.c)-H.j0)*H.w+round(p[0]/H.c)-H.i0
    best=max((A[(k+dx)+dy*H.w],(k+dx)+dy*H.w) for k in[at(line[-12])] for dx in range(-3,4) for dy in range(-3,4))[1]; p=[]; i=best; e=line[0]
    while i>=0:
        x,y=(i%H.w+H.i0)*H.c,(i//H.w+H.j0)*H.c; p.append((x,y,H.a[i]/1000,0)); 
        if math.hypot(x-e[0],y-e[1])<40: break
        i=up[i]
    p.reverse(); z=1e9; q=[]
    for x,y,h,a in p: z=min(z,h); q.append((x,y,z,a))
    return name+' dem',path,q,W
def floor(H,line,W,t,far=8):
    c=H.c; R=int(far*W/c)+1; B={}; pts=[]
    for x,y,z,*_ in line:
        i,j=round(x/c)-H.i0,round(y/c)-H.j0; B.setdefault((i//R,j//R),[]).append((i,j,z)); pts.append((i,j))
    cells=set()
    for bi,bj in B:
        cells.update((x,y) for y in range(max(0,(bj-1)*R),min(H.h,(bj+2)*R)) for x in range(max(0,(bi-1)*R),min(H.w,(bi+2)*R)))
    low=set(); on={}
    for x,y in cells:
        best=R*R+1; z=None
        for a in(-1,0,1):
            for b in(-1,0,1):
                for i,j,q in B.get((x//R+a,y//R+b),()):
                    d=(x-i)**2+(y-j)**2
                    if d<best: best=d; z=q
        if z is not None and H.a[y*H.w+x]/1000-z<=t: low.add((x,y)); on[x,y]=math.sqrt(best)
    seen={p for p in pts if p in low}; go=list(seen)
    for x,y in go:
        for k in((x+1,y),(x-1,y),(x,y+1),(x,y-1)):
            if k in low and k not in seen: seen.add(k); go.append(k)
    return seen,on
def disk(r): n=int(r); return [(a,b) for a in range(-n,n+1) for b in range(-n,n+1) if a*a+b*b<=r*r]
def inlets(S,on,c,W,r):
    rc=r*W/c; D=disk(rc); ring=[(1,0),(-1,0),(0,1),(0,-1)]
    edge=[(x,y) for x,y in S if any((x+a,y+b) not in S for a,b in ring)]
    gone=set()
    for x,y in edge: gone.update((x+a,y+b) for a,b in D)
    core=S-gone # eroded
    main={k for k in S if on[k]<=rc}
    for x,y in core:
        if any((x+a,y+b) not in core for a,b in ring): main.update((x+a,y+b) for a,b in D if (x+a,y+b) in S)
    main|=core
    # steps (4 neighbours) from the main floor through the floor; the first step is left out, as a fringe lies all along the edge
    dist={k:0 for k in main}; q=list(main)
    for x,y in q:
        for a,b in ring:
            k=(x+a,y+b)
            if k in S and k not in dist: dist[k]=dist[x,y]+1; q.append(k)
    rest={k for k,d in dist.items() if d>=2}; out=[]; used=set()
    for s in sorted(rest):
        if s in used: continue
        comp=[s]; used.add(s)
        for x,y in comp:
            for a,b in ring:
                k=(x+a,y+b)
                if k in rest and k not in used: used.add(k); comp.append(k)
        neck=[k for k in comp if dist[k]==2]
        L=max(dist[k] for k in comp)*c/W
        if neck and L>=1: out.append((L,len(neck)*c/W,comp,neck))
    return out,main
def one_mouths(a):
    name,path,line,W=a; H=F(path); xy=[p[:2] for p in line]; n=sum(math.dist(p,q) for p,q in zip(xy,xy[1:]))/W
    P=resample(xy,H.c); zs=[]; k=0
    for x,y in P:
        while k<len(xy)-2 and math.dist((x,y),xy[k+1])<=H.c: k+=1
        zs.append((x,y,line[k][2]))
    res={}
    for t in(2,4):
        S,on=floor(H,zs,W,t)
        for r in(.5,1):
            I,main=inlets(S,on,H.c,W,r)
            res[t,r]=(len(I),[i[0] for i in I],[i[1] for i in I],len(S)*H.c**2/(n*W*W))
    return name,W,n,res
def row(label,R,key):
    n=sum(x[2] for x in R); N=sum(x[3][key][0] for x in R); L=[v for x in R for v in x[3][key][1]]; w=[v for x in R for v in x[3][key][2]]
    each=sorted(100*x[3][key][0]/x[2] for x in R)
    print('%-12s %6.0f W  inlets/100W %5.1f (%4.1f..%4.1f)  mouth width W med %4.2f  under half a W %3.0f%%  length W med %4.1f  floor width %4.1f W'%(label,n,100*N/n,each[len(each)//10],each[-1-len(each)//10],med(w),100*sum(v<.5 for v in w)/max(1,len(w)),med(L),sum(x[3][key][3]*x[2] for x in R)/n))
med=lambda v: sorted(v)[len(v)//2] if v else 0
if __name__=='__main__':
    cmd,args=sys.argv[1],sys.argv[2:]
    with Pool(8) as p:
        if cmd=='real':
            for l in p.imap(run,args): print(l,flush=True)
        elif cmd=='edges':
            R=p.map(one,real(),1); R.sort(); print('REAL'); table(R)
            for key in('line','e2','e4'): print('pooled',key,{a:round(b,1) for a,b in pool(R,key).items()})
            for n in args[0].split(','): T=p.map(one,ours([n]),1); print(n); table(T); [print('pooled',k,{a:round(b,1) for a,b in pool(T,k).items()}) for k in('line','e2','e4')]
        else:
            R=p.map(one_mouths,real(),1); runs={n:p.map(one_mouths,ours([n]),1) for n in args[0].split(',')}
            for key in((4,1),(4,.5),(2,1),(2,.5)):
                print('edge %d m, r %.1f W'%key); row('real',R,key)
                for n,T in runs.items():
                    row(n,T,key)
                    for x in T: row('  '+x[0],[x],key)
