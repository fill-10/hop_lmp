import numpy as np
import matplotlib.pyplot as plt
import sys
import os
#parentdir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..' ) )
#sys.path.append(parentdir)
from class_data import *
from class_oneframe import *

if __name__ == '__main__' :
    import time as timer
    start = timer.perf_counter()

    plt.figure( figsize=(16, 12) )

    d1=data(savemem = 0 )
    d1.read_all_lmp( '../pure/trj_slab0_stack.dump')
    d1.allframes = d1.allframes[ -100 : : 2 ]
    Nframe = len(d1.allframes)
    
    # find global max of stack size
    global_max_size = 1
    for frame in d1.allframes:
        labels = frame.L_atom['mol']
        _, counts = np.unique( labels, return_counts = True )
        global_max_size = max(global_max_size , np.max(counts, axis = None ))
    
    # histogram for each frame
    bin_edges = np.arange(0.5 , global_max_size + 1.5 , 1.0 )
    
    y_eval = np.arange(1, global_max_size + 1 )

    for frame_idx, frame in enumerate(d1.allframes):
        x_center = frame_idx + 1 
        labels = frame.L_atom['mol']
        _, planes_per_stack = np.unique( labels, return_counts = True )
        density , _ = np.histogram( planes_per_stack, bins = bin_edges, density = True )
        widths  =  (density / density.max() ) * 0.2

        plt.fill_betweenx( 
            y_eval,
            x_center - widths ,
            x_center + widths , 
            facecolor = 'grey', 
            edgecolor = 'blue' ,
            alpha = 0.85,
            zorder = 3,
        )
        
        median_size = np.median(planes_per_stack)
        m_width = int(np.clip(np.round(median_size) - 1, 0, len(widths) - 1))
        avg_size  = np.mean(planes_per_stack)
        m_width = int(np.clip(np.round(avg_size) - 1, 0, len(widths) - 1))

        plt.plot(
            [ x_center - 0.1 , x_center + 0.1 ],
            [avg_size, avg_size],
            color = 'r' , 
            linewidth = 2.5 ,
            zorder = 4
        )
    plt.grid(axis='y', linestyle = '--', alpha = 0.5 , zorder = 0)
    plt.tight_layout()
    #plt.show()
    plt.savefig('violin0.png', dpi=450, transparent= True )
    plt.close()

    """
    raw_Nplane_per = []
    res_plt_x = []
    res_plt_y = []
    for frame in d1.allframes:
        time = frame.time
        stack_labels = frame.L_atom['mol']
        #print(stack_labels)
        _, planes_per_stack = np.unique( stack_labels, return_counts= True )
        print(planes_per_stack)
        raw_Nplane_per +=  planes_per_stack.tolist()
        #unique_sizes, stack_counts = np.unique(planes_per_stack, return_counts = True )
        #max_size = np.max( raw_Nplane_per, axis= None )
        max_size = 100
        bin_edges = np.arange( 0.5 , max_size + 1.5 , 1 )
        counts, _ = np.histogram(np.array(raw_Nplane_per).reshape(-1), bins = bin_edges, density = True )
        print(counts)
    """
    stop  = timer.perf_counter()
    print('time used in sec: ', stop - start )


