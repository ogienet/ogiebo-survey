# the batches of full checks of Survey V: folder of our own tests -> (second check, third check)
import os
B={'np5':('skeptic12','skeptic13'),'np6':('skeptic14','skeptic15'),'np7':('skeptic16','skeptic17'),'np8':('skeptic18','skeptic19'),'np9':('skeptic20','skeptic21'),'np10':('skeptic22','skeptic23'),'np11':('skeptic24','skeptic25'),'np12':('skeptic26','skeptic27')}
B={k:v for k,v in B.items() if os.path.exists(f'/home/claude/{k}/work/final3.csv')}
