from gaia import tapdf; import pandas as pd
pd.set_option('display.width',250); pd.set_option('display.max_columns',60)
f=pd.read_csv('work/finalists.csv').drop_duplicates('tic').set_index('tic'); s=int(f.loc[149395591].dr4); g3=int(f.loc[149395591].gaia); print(s,g3)
d=tapdf(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={s}").T; print(d[d[0].notna()].to_string()[:6000])
