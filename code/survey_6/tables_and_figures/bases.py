# the batches of full checks of Survey VI: folder of our own tests -> (second check, third check)
import os
B={'np12':('skeptic26','skeptic27'),'np13':('skeptic28','skeptic29'),'np14':('skeptic30','skeptic31'),'np15':('skeptic32','skeptic33'),'np16':('skeptic34','skeptic35')}
B={k:v for k,v in B.items() if os.path.exists(f'/home/claude/{k}/work/final3.csv')}
