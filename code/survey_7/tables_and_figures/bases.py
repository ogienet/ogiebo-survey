# the batches of full checks of Survey VII: folder of our own tests -> (second check, third check)
import os
B={f'np{n}':(f'skeptic{2*n+2}',f'skeptic{2*n+3}') for n in range(17,42)}
B={k:v for k,v in B.items() if os.path.exists(f'/home/claude/{k}/work/final3.csv')}
