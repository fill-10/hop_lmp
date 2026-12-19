from class_data import *
import copy
def gsd2lmp(fn, N_last = 100, N_every = 1):
    # Load the GSD trajectory
    d = data()
    d.read_all_gsd(fn)
    d_single= data()
    d.allframes = d.allframes[-N_last :  : N_every ]
    for frame in d.allframes:
        frame.L_atom['id'] = frame.L_atom.index + 1
        frame.L_atom['res'] = frame.L_atom['type']
        frame.L_atom['type'] = ['C'] * frame.Natom
        mask = ~frame.L_atom['res'].str.contains( 'rbody' )
        frame.L_atom = frame.L_atom[mask]
        frame.L_atom = frame.L_atom.reset_index( drop= True )
        frame.L_atom['id'] = frame.L_atom.index + 1
        frame.Natom = frame.L_atom.shape[0]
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
        #for vmd only
        frame.L_atom[ 'x' ] += frame.deltaX *0.5
        frame.L_atom[ 'y' ] += frame.deltaY *0.5
        frame.L_atom[ 'z' ] += frame.deltaZ *0.5
        # recover molid 
        Nchain = 50
        Nperchain = int(frame.Natom / Nchain )
        col_mol = []
        for i in range(0, Nchain):
            #col_mol += [ i+1 ] * Nperchain
            col_mol += [ i+1 for j in range(0,  Nperchain ) ]
        frame.L_atom['mol' ] = col_mol
    # save each dimer into one frame
    for frame in d.allframes:
        Nchain = 50
        Nperchain = int(frame.Natom / Nchain )
        print(Nperchain)
        for i in range(1 , Nchain+1 ):
            mask = (frame.L_atom[ 'mol' ]  == i )
            sel =frame.L_atom[ mask ]
            d_single.allframes.append( copy.deepcopy(frame ) ) # must deep copy
            d_single.allframes[-1].L_atom = sel
            d_single.allframes[-1].L_atom.reset_index(drop = True )
            d_single.allframes[-1].L_atom['id'] = [j for j in range(1, 1+Nperchain ) ]
            d_single.allframes[-1].Natom = Nperchain
    #d_single.unwrapall_L()

    d_single.export_all_lmptrj( fn+'_single_4_rmsd.dump' )
    
if __name__ == '__main__':
    #gsd2lmp('../1rigid/rigid_cube.gsd')
    #gsd2lmp('../1rigid/rigid_500K_uconn.gsd')
    #gsd2lmp('../1rigid_beta_only/rigid_em.gsd')
    #gsd2lmp('../1rigid_beta_only/rigid_cube.gsd')
    #gsd2lmp('../1rigid_beta_only/rigid_slab_uconn.gsd')
    #gsd2lmp('../2rigid_beta_only/rigid_em.gsd')
    #gsd2lmp('../2rigid_beta_only/slab_init.gsd')
    #gsd2lmp('../2rigid_beta_only/rigid_cube.gsd')
    #gsd2lmp('../2rigid_beta_only/rigid_slab_uconn.gsd')
    #gsd2lmp('../2rigid_beta_only/rigid_T500_uconn.gsd')
    #gsd2lmp('../2rigid_beta_only/rigid_T450_uconn.gsd')
    gsd2lmp('../2rigid_beta_only/rigid_cool_uconn.gsd', 10000)
    #gsd2lmp('../2rigid_beta_only/rigid_anneal_uconn.gsd')
    #gsd2lmp('../11rigid/rigid_cube.gsd')
    #gsd2lmp('../6rigid/rigid_cube.gsd')
    #gsd2lmp('../6rigid/rigid_slab_uconn.gsd')
    #gsd2lmp('../6rigid/rigid_T500_uconn.gsd')
    #gsd2lmp('../6rigid/rigid_T450_uconn.gsd')
    #gsd2lmp('../6rigid/rigid_anneal_uconn.gsd', 87 , 1 )
    #gsd2lmp('../6rigid/rigid_anneal_T800_uconn.gsd')
    #gsd2lmp('../6rigid/rigid_anneal_T800_uconn.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube0.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube1.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube2.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube3.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube4.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube5.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube6.gsd')
    #gsd2lmp('../2rigid_beta_only_3pb/rigid_cube7.gsd')
    #for i in range(0,8):
    #    #gsd2lmp('../2rigid_beta_only_3pb/slab_init'+str(i)+'.gsd')
    #    gsd2lmp('../2rigid_beta_only_3pb/rigid_slab'+str(i)+'_uconn.gsd')
