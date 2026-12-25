# third check: how much better a planet fits than a same-size small star (sigma) and than a hidden pair (delta chi2)
import re, pandas as pd, glob, os
s=open('/home/claude/skeptic3/results.md').read(); ID={'Ogiebo-1':165157353,'Ogiebo-2':393946979,'Ogiebo-3':289920797,'Ogiebo-4':156784318,'Ogiebo-5':400409254,'Ogiebo-6':103654754,'Ogiebo-7':257063503,'Ogiebo-8':252953399,'Ogiebo-9':10059391,'Ogiebo-10':406537067,'Ogiebo-11':137479581,'Ogiebo-12':459766716,'Ogiebo-13':252905402,'Ogiebo-14':14826370}
S={}
for l in s.split('\n'):
    m=re.match(r'\|\s*\**(Ogiebo-\d+|TIC \d+|\d{6,})\**\s*\|\s*([\d.]+) = ([\d.]+)\s*(?:Msun)?\s*\|',l)
    if not m: continue
    c=[x.strip() for x in l.strip().strip('|').split('|')]; t=ID.get(m[1]) or int(m[1].replace('TIC ','')); sg=[x for x in c if re.fullmatch(r'\**[+-][\d.]+ sig\**( .*)?',x) or re.match(r'\**[+-][\d.]+ sig',x)]
    if sg: S[t]=float(re.match(r'\**([+-][\d.]+)',sg[-1])[1])
f=sorted(glob.glob('/home/claude/skeptic3/hidden_all*.csv'),key=os.path.getmtime)[-1]; H=pd.read_csv(f).drop_duplicates('tic',keep='last').set_index('tic'); HP={int(t):float(H.loc[t].dchi2_with_second_eclipse) if pd.notna(H.loc[t].dchi2_with_second_eclipse) else float(H.loc[t].dchi2_dip_only) for t in H.index}
if __name__=='__main__':
    print(f,len(S),len(HP)); 
    for t in HP: print(t,'small star',S.get(t),'hidden pair %.1f'%HP[t],bool(H.loc[t].pair_of_stars_excluded))
