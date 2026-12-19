import numpy as np
import sys
import os
#parentdir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..' ) )
#sys.path.append(parentdir)
from class_data import *
from class_oneframe import *
from util_ff import *
import matplotlib.pyplot as plt

def proc_cmap( L_fn_in, fn_out_pre, L_Nchain=[], N_last = 110, N_every = 1 ):
    #L_Nchain = [[Nchain1, NAperCh1], [...], [...]]
    d1 = data(savemem=0)
    for fn in L_fn_in:
        d2 = data(savemem=0)
        d2.read_all_gsd(fn) #print(d1.allframes[-1].L_atom)
        d2.allframes = d2.allframes[ -N_last : : N_every] # discard first 1 us
        #print(len(d2.allframes) )
        d1.allframes += d2.allframes
    Nframe = len ( d1.allframes )
    print("number of frames: ", Nframe )
    print(d2.allframes[-1].L_atom.shape)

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
        col_mol = []
        acc_Nchain = 0
        for t_chain in L_Nchain: # iterate each type of mol
            Nchain = t_chain[0]
            NAperCh = t_chain[1]
            for i in range(acc_Nchain+0, acc_Nchain+Nchain):
                col_mol += [ i+1 for j in range(0,  NAperCh ) ]
            acc_Nchain  += Nchain
        frame.L_atom['mol' ] = col_mol

        # drop rigid body center of mass
        mask = ~frame.L_atom['type'].str.contains( 'rbody' )
        frame.L_atom = frame.L_atom[mask]
        frame.L_atom = frame.L_atom.reset_index( drop= True )
        frame.L_atom['id'] = frame.L_atom.index + 1
        d1.gen_dcut( hps = './stats_module.dat' )
    #print(d2.allframes[-1].L_atom.shape)
    #print(d2.allframes[-1].L_atom['type'])
    #print(d2.allframes[-1].L_atom['mol'])
    print(d2.allframes[-1].L_atom[d2.allframes[-1].L_atom['mol']==1].shape)
    mol0 = [ i for i in range(1, 1 + L_Nchain[0][0] ) ]
    if len ( L_Nchain ) > 1: # two types of mol, is_diff=True
        mol1 = [ i for i in range(1 + L_Nchain[0][0], 1 + L_Nchain[0][0] + L_Nchain[1][0] ) ]
        H, x, y = d1.contact_map(L_mol0=mol0, L_mol1=mol1)
    else :
        print('same mol type')
        H, x, y = d1.contact_map(L_mol0=mol0) # same type

    #H = H / Nframe / Nchain # normalize
    #save 
    np.savetxt( fn_out_pre + '_H.txt', H, fmt='%.6f' )
    np.savetxt( fn_out_pre + '_x.txt', x, fmt='%d' )
    np.savetxt( fn_out_pre + '_y.txt', y, fmt='%d' )
    return 0

if __name__ == '__main__' :
    #d1.read_all_lmp( 'rigid_slab.dump')
    #L_fn_in = [ f'../2rigid_beta_only_3pb/rigid_slab{i}_uconn.gsd' for i in range(0,8) ]
    L_fn_in = [ f'../pure/rigid_slab0.gsd' ]
    fn_out_pre = '../pure/cmap_slab0_text'
    _ = proc_cmap( L_fn_in, fn_out_pre, [[100, 148+1]], 400 , 1)
