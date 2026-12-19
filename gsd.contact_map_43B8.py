import numpy as np
import sys
import os
#parentdir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..' ) )
#sys.path.append(parentdir)
from class_data import *
from class_oneframe import *
from util_ff import *
import matplotlib.pyplot as plt

d1 = data(savemem=0)
d1.read_all_gsd('../50_50/rigid_slab.gsd') #print(d1.allframes[-1].L_atom)
for frame in d1.allframes:
    #frame.L_atom['res'] = frame.L_atom['type']
    #frame.L_atom['type'] = ['C'] * frame.Natom
    # nm to A
    frame.L_atom.loc[:, ['x', 'y', 'z' ] ] *= 10.
    frame.deltaX *= 10
    frame.deltaY *= 10
    frame.deltaZ *= 10
    frame.xhi *= 10
    frame.yhi *= 10
    frame.zhi *= 10
    frame.xlo *= 10
    frame.ylo *= 10
    frame.zlo *= 10
    # recover molid 
    Nchain0 = 50
    NAperCh0 = 148 + 1
    Nchain1 = 50
    NAperCh1 = 196 + 2
    col_mol = []
    for i in range(0, Nchain0):
        col_mol += [ i+1 for j in range(0,  NAperCh0 ) ]
    for i in range(Nchain0, Nchain0+Nchain1):
        col_mol += [ i+1 for j in range(0,  NAperCh1 ) ]

    frame.L_atom['mol' ] = col_mol

    # drop rigid body center of mass
    mask = (frame.L_atom['type'] != 'rbody0' ) \
        &  (frame.L_atom['type'] != 'rbody1' ) \
        &  (frame.L_atom['type'] != 'rbody2' ) \
        &  (frame.L_atom['type'] != 'rbody3' )
    frame.L_atom = frame.L_atom[mask]
    frame.L_atom = frame.L_atom.reset_index( drop= True )
    frame.L_atom['id'] = frame.L_atom.index + 1

d1.allframes = d1.allframes[ -400 : ] # last x frames
Nframe = len ( d1.allframes )
print("number of frames: ", Nframe )

d1.gen_dcut( hps = './stats_module.dat' )

#frame = d1.allframes[-1]
mol0 = [ i for i in range(1,51) ]
mol1 = [ i for i in range(51,101) ]
#H = H / Nframe / Nchain # normalize

# TDP-43 HSPB8
H, x, y = d1.contact_map(L_mol0=mol0, L_mol1=mol1)
np.savetxt( '../50_50/cmap_Hhalf_TDP43-HSPB8.txt', H, fmt='%.6f' )
np.savetxt( '../50_50/cmap_axis0_TDP43-HSPB8.txt', x, fmt='%d' )
np.savetxt( '../50_50/cmap_axis1_TDP43-HSPB8.txt', y, fmt='%d' )
print (H, x, y)
print (H.shape)
print (x.shape)
print (y.shape)
