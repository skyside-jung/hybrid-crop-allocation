import numpy as np, struct, csv, json
from pathlib import Path
from read_inputs import sheets,matrix
ROOT=Path(__file__).parent
class VBRng:
    # VB6-compatible recurrence and initialization, see Microsoft VBMath source.
    def __init__(self, seed):
        bits=struct.unpack('<I',struct.pack('<f',-1.0))[0];self.state=(bits+(bits>>24))&0xffffff;self.next()
        hi=struct.unpack('<II',struct.pack('<d',float(seed)))[1];self.state=(self.state&255)|(((hi&65535)^(hi>>16))<<8)
    def next(self):
        self.state=(1140671485*self.state+12820163)&0xffffff;return self.state/16777216

def load(path):
    sh=sheets(path); r=sh['result'][0];v=sh['variable'][0]
    return (matrix(r,2,3,110,1).ravel().astype(float),matrix(sh['adaptibility'][0],3,2,110,18).astype(int),matrix(sh['environment'][0],3,2,110,110).astype(float),matrix(v,12,3,18,1).ravel().astype(float),matrix(v,12,4,18,1).ravel().astype(float),matrix(r,31,12,400,110).astype(int),int(v['B7']))

def run(A,S,W,T,E,seed,steps=400,threshold=.04,copy_adapt=True,random=True):
    rng=VBRng(seed); c=np.argmax(np.where(T>0,S,-1),axis=1); initial=c.copy(); a=S[np.arange(len(A)),c].copy(); history=[]; transitions=[]
    for t in range(steps):
        best=0.; source=None; crop=None
        for j in range(len(T)):
            ids=np.flatnonzero(c==j); total=0
            for i in ids:total=round(total+float(A[i])) # VBA Integer assignment, round-to-even
            if total>T[j] and len(ids):
                ratio=(float(np.float32(rng.next()*total)) if random else total)/(T[j]+1)
                if ratio>best:best=ratio; source=ids[np.argmin(a[ids])];crop=j
        donor=None; max_score=0.
        if source is not None:
            for k in range(len(A)):
                if c[k]!=crop and W[source,k]>threshold:
                    val=W[source,k]*(rng.next() if random else 1)*A[k]*a[k]*E[c[k]]
                    if val>max_score:max_score=val;donor=k
            if donor is not None:
                c[source]=c[donor]; a[source]=a[donor] if copy_adapt else S[source,c[source]]
        history.append(c.copy()+1);transitions.append((t,None if source is None else int(source+1),None if donor is None else int(donor+1)))
    return initial+1,np.array(history),transitions,a

def metrics(c,A,S,W,T,E,threshold=.04):
    j=c-1; a=S[np.arange(len(A)),j]; totals=np.bincount(j,weights=A,minlength=len(T));mask=np.triu(W>threshold,1); ii,kk=np.where(mask);eq=c[ii]==c[kk];weights=W[ii,kk];return [float(np.abs(totals-T).sum()),float(np.average(a,weights=A)),float(np.sum(A*a*E[j])),float(np.mean(eq)) if len(eq) else np.nan,float(np.average(eq,weights=weights)) if len(eq) else np.nan]

if __name__=='__main__':
    import sys
    A,S,W,T,E,H,seed=load(sys.argv[1]);init,P,trans,a=run(A,S,W,T,E,seed)
    print('seed',seed,'initial vs stored0',np.sum(init==H[0]),'match cells',np.mean(P==H),'exact rows',np.sum(np.all(P==H,axis=1)));print('first divergence',np.flatnonzero(np.any(P!=H,axis=1))[:10]);print('final match',np.sum(P[-1]==H[-1]));print('last attributes',a[:10]);print('areas',A.sum(),T.sum());print('initial',metrics(init,A,S,W,T,E),'stored0',metrics(H[0],A,S,W,T,E),'stored399',metrics(H[-1],A,S,W,T,E));print('first transitions',trans[:8]);print('first observed',[(t,np.flatnonzero(H[t]!= (init if t==0 else H[t-1])).tolist()) for t in range(8)])
    np.savez_compressed(ROOT/'private_inputs.npz',area=A,suitability=S,connectivity=W,target=T,economic=E,history=H,seed=seed)
    np.savetxt(ROOT/'reproduced_history.csv',P,fmt='%d',delimiter=',');np.savetxt(ROOT/'archived_history.csv',H,fmt='%d',delimiter=',');np.savetxt(ROOT/'initial_allocation.csv',init,fmt='%d',delimiter=',')
