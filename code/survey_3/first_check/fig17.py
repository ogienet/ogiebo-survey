# Figure 4: transits of the added candidates, drawn with the code of Figure 1
import sys, os; sys.path.insert(0,'/home/claude/v2'); sys.path.insert(0,'/home/claude/n17')
import pandas as pd, figs2, mktables as M
figs2.BASE['n17']='/home/claude/n17/work'; T=M.T.copy(); T['base']='n17'; figs2.T=T; figs2.NAME=M.NAME
figs2.grid(M.ORDER,sys.argv[1],ncol=4); print(len(M.ORDER),[ (M.NAME[t],t) for t in M.ORDER])
