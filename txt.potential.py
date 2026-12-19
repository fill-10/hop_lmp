import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

fin = '../pure/log_rigid_slab0.txt'
fout = '../pure/pot_eng_slab0.txt'

# read data
df = pd.read_csv(fin , comment='S', sep=r'\s+' , header= None )

with open( fin, 'r') as f:
    first_line = f.readline()
columns = [s for s in first_line.split() ] 
columns = [c.split('.')[-1] for c in columns ]


df.columns = columns
df.to_csv(fout, columns=['timestep', 'potential_energy'], sep=' ', index=False, header= False )

