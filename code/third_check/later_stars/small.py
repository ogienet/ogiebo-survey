# same-size small star versus planet (K about 0), second eclipse + velocities, likelihood ratio; run with SKSET=7 for the first seven
import sys; sys.path.insert(0,'/home/claude/skeptic3/code16'); from cfg16 import *; from rv import lnK,V
S=pd.read_csv(O+'second_small.csv'); q=S[S.samesize]; out=[]
for r in q.itertuples():
    P,T0,D=EP[r.tic]; L=np.load(f'{O}rvL_{r.tic}.npz'); T,LL=L['T'],L['L']; s=LL.sum(0); j=s.argmax(); st=s[j]-np.median(s); rv=GR.loc[r.tic].radial_velocity; erv=GR.loc[r.tic].radial_velocity_error
    G=np.arange(V[j]-48,V[j]+49,4.); K=np.arange(-60,151,3.); Z=lnK(T,LL,P,T0,K,G); pk=np.log(np.exp(Z-Z.max()).sum(1)); d0=np.interp(0.2,K,pk)-np.interp(r.K,K,pk); kb=K[pk.argmax()]
    ok=np.isfinite(rv) and abs(V[j]-rv)<30; c=r.dchi2sec+(2*d0 if ok else 0); out.append((r.tic,NAME[r.tic],r.Rp,r.m,r.pred,r.s,r.es,r.dchi2sec,r.K,d0,ok,c)); print(f"{NAME[r.tic]} {r.tic}: Rp {r.Rp:.2f} RJ, {r.m:.3f} Msun; second eclipse {r.pred:.3f}% expected, {r.s:+.3f}+-{r.es:.3f} seen (dchi2 {r.dchi2sec:+.1f}); spectra strength {st:.0f}, stack v {V[j]:.0f} vs Gaia {rv:.0f}; best K {kb:.0f}, star needs {r.K:.0f}: lnL planet minus star {d0:+.1f}{'' if ok else ' (NOT USED: no reliable velocity)'} | planet favoured by total dchi2 {c:+.1f} = {np.sign(c)*np.sqrt(abs(c)):.1f} sigma")
pd.DataFrame(out,columns=['tic','name','Rp','m','pred','s','es','dsec','K','dlnL','rvok','tot']).to_csv(O+'small.csv',index=False)
