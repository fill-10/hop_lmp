import pandas as pd
import sys
import os

if __name__ == "__main__":
    fn = '../log_rigid_cube.txt'
    fout = './log_latest.txt'
    table = pd.read_csv( fn , sep='\\s+', header= 0)
    # make column names short
    short_col = [ col.split('.')[-1] for col in table.columns]
    table.columns = short_col
    # total mass
    # load modules
    import gsd, gsd.hoomd, gsd.pygsd
    parentdir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..' ) )
    sys.path.append(parentdir)
    from util_ff  import *
    from util_gsd import *
    # load ff nb data base
    ff_atomwise = read_ff_file( '../stats_module.dat' )
    # load struture and topology
    gsdframe = pdb2gsd( '../AF_2N3X_AF_CA.pdb', ff_atomwise )
    # mass of box
    Nchain = 100
    mass_box =  sum(gsdframe.particles.mass ) * Nchain  # grams /mol 
    # density 
    density = mass_box / 602.2 / table['volume']  # grams / cc
    table['Rho_g_cc'] = density
    table['T_K'] = table['kinetic_temperature'] / .008314
    table = table.round( {'Rho_g_cc': 6 , 'T_K': 2} )
    table.to_csv( fout, sep = ' ' )
