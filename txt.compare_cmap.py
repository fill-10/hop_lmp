import numpy as np
import matplotlib.pyplot as plt
# plot
fig, ax = plt.subplots()
# read data
H = np.loadtxt('cmap_H.txt', dtype= np.float16 )
x = np.loadtxt('cmap_x.txt', dtype= np.int16   )
y = np.loadtxt('cmap_y.txt', dtype= np.int16   )
print( 'cmap H max: ', np.max(H))

H0 = np.loadtxt('../../2N3X/hop_lmp/cmap_H.txt', dtype= np.float16 )
print( 'cmap H0 max: ', np.max(H0))

dH = H - H0
print( 'cmap dH min, max: ', np.min(dH), np.max(dH))

#mask hist=0 for transparency 0
##dH = np.ma.masked_where( dH == 0 , dH )
mesh = ax.pcolormesh( x, y, dH, vmin= -0.01, vmax= 0.01 , shading='auto')#, cmap='gray_r')
cbar = fig.colorbar(mesh, ax=ax)
###cbar.set_label("Counts")
ax.set_xlabel("Res 1")
ax.set_ylabel("Res 2")
plt.savefig('compare_cmap_color_raw.png', transparent=True, dpi=300)

