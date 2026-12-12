"""Read local Basis Set Exchange JSON data. Explicit capability checks, no guessed parameters."""
import json,hashlib,math
from pathlib import Path
from functools import lru_cache
import numpy as np
from basis_data import BASES as OLD,Z as OLDZ
SYMBOLS='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split()
Z={e:i+1 for i,e in enumerate(SYMBOLS)}
BASES={k:dict(v) for k,v in OLD.items()}; PROVENANCE={}
def load_bse(path):
    raw=Path(path).read_bytes(); d=json.loads(raw); sha=hashlib.sha256(raw).hexdigest(); name='bse-'+sha[:16]; data={}; rejected={}
    for key,entry in d['elements'].items():
        z=int(key)
        if not 1<=z<=118: raise ValueError('Invalid atomic number')
        el=SYMBOLS[z-1]
        try:
            if entry.get('ecp_potentials') or entry.get('ecp_electrons',0): raise ValueError('ECP not implemented')
            sh=[]
            for shell in entry['electron_shells']:
                if not shell['function_type'].startswith('gto'): raise ValueError('Non-Gaussian basis')
                ls=shell['angular_momentum']; ex=np.array(shell['exponents'],float); cs=shell['coefficients']
                if not len(ex) or not np.isfinite(ex).all() or np.min(ex)<=0: raise ValueError('Invalid exponent')
                if len(ls)==1: ls=ls*len(cs)
                if len(ls)!=len(cs): raise ValueError('Ambiguous combined shell')
                for l,c in zip(ls,cs):
                    if l not in (0,1,2,3,4): raise ValueError('Angular momentum above g not supported')
                    c=np.array(c,float)
                    if len(c)!=len(ex) or not np.isfinite(c).all() or not np.any(c): raise ValueError('Invalid contraction')
                    sh.append((ex[c!=0].tolist(),c[c!=0].tolist(),l))
            if not sh: raise ValueError('Empty basis')
            data[el]=sh
        except (ValueError,KeyError,TypeError) as e: rejected[el]=str(e)
    if not data: raise ValueError(f'No supported elements: {rejected}')
    BASES[name]=data;PROVENANCE[name]=dict(sha256=sha,name=d.get('name'),version=d.get('version'),source=str(path),accepted=sorted(data,key=Z.get),rejected=rejected,convention='Cartesian shells (6d, 10f, 15g)');return name
@lru_cache(maxsize=32)
def basis(elements,name):
    A=[];L=[];e=[];w=[];ns=[]
    for a,el in enumerate(elements):
        if el not in BASES[name]: raise ValueError(f'{el}: no supported basis in {name}')
        for ex,co,l in BASES[name][el]:
            angs=[(i,j,l-i-j) for i in range(l,-1,-1) for j in range(l-i,-1,-1)]
            # match historic order, important for regression
            if l==2: angs=[(2,0,0),(0,2,0),(0,0,2),(1,1,0),(1,0,1),(0,1,1)]
            for ang in angs:
                ex=np.array(ex);co=np.array(co);fac=math.prod(math.prod(range(1,2*a,2)) for a in ang);ww=co*(2*ex/math.pi)**.75*(4*ex)**(l/2)/math.sqrt(fac)
                s=sum(ww[i]*ww[j]*(math.pi/(ex[i]+ex[j]))**1.5*fac/(2*(ex[i]+ex[j]))**l for i in range(len(ex)) for j in range(len(ex)))
                if not np.isfinite(s) or s<=1e-20:raise ValueError('Invalid contraction norm')
                A.append(a);L.append(ang);ns.append(len(ex));e.append(ex);w.append(ww/math.sqrt(s))
    n=max(ns);return np.array(A),np.array(L),np.array([np.pad(v,(0,n-len(v))) for v in e]),np.array([np.pad(v,(0,n-len(v))) for v in w]),np.array(ns)

# New elements copied from EMSL/BSE STO-3G tabulation preserved by Debian libint2.
# Historical entries are never overwritten. Source:
# https://sources.debian.org/data/main/libi/libint2/2.7.2-1/lib/basis/sto-3g.g94
# Values retain the tabulation precision; no fitted or invented exponents.
for el,core,val in [
 ('Li',[16.1195750,2.9362007,.7946505],[.6362897,.1478601,.0480887]),
 ('Be',[30.1678710,5.4951153,1.4871927],[1.3148331,.3055389,.0993707]),
 ('B',[48.7911130,8.8873622,2.4052670],[2.2369561,.5198205,.1690618]),
 ('Ne',[207.0156100,37.7081510,10.2052970],[8.2463151,1.9162662,.6232293])]:
 BASES['sto-3g'][el]=[(core,[.15432897,.53532814,.44463454],0),(val,[-.09996723,.39951283,.70011547],0),(val,[.15591627,.60768372,.39195739],1)]
for el,core,inner,val in [
 ('Mg',[299.2374000,54.5064700,14.7515800],[15.1218200,3.5139870,1.1428570],[1.3954480,.3893260,.1523800]),
 ('P',[468.3656378,85.31338559,23.08913156],[28.03263958,6.514182577,2.118614352],[1.7431032310,.4863213771,.1903428909]),
 ('S',[533.1257359,97.10951830,26.28162542],[33.32975173,7.745117521,2.518952599],[2.0291942740,.5661400518,.2215833792]),
 ('Ar',[674.4465184,122.8512753,33.24834945],[45.16424392,10.49519900,3.413364448],[2.6213665180,.7313546050,.2862472356])]:
 BASES['sto-3g'][el]=[(core,[.1543289673,.5353281423,.4446345422],0),(inner,[-.09996722919,.39951282610,.70011546890],0),(inner,[.1559162750,.6076837186,.3919573931],1),(val,[-.2196203690,.2255954336,.9003984260],0),(val,[.01058760429,.59516700530,.46200101200],1)]
