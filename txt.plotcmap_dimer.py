import numpy as np
import matplotlib.pyplot as plt
# plot
fig, ax = plt.subplots()
# read data
#Hhalf_43B8 = np.loadtxt('cmap_Hhalf_TDP43-HSPB8.txt', dtype= np.float32 )
Hhalf_4343 = np.loadtxt('../2rigid_beta_only_3pb/cmap_0-7_text_H.txt', dtype= np.float32 )
#Hhalf_B8B8 = np.loadtxt('cmap_Hhalf_HSPB8-HSPB8.txt', dtype= np.float32 )
#print( Hhalf_43B8.shape, Hhalf_4343.shape, Hhalf_B8B8.shape)
print(  Hhalf_4343.shape)
x_43 = np.loadtxt('../2rigid_beta_only_3pb/cmap_0-7_text_x.txt', dtype= np.int16   )
y_43 = np.loadtxt('../2rigid_beta_only_3pb/cmap_0-7_text_y.txt', dtype= np.int16   )
#x_B8 = np.loadtxt('cmap_axis0_HSPB8-HSPB8.txt', dtype= np.int16   )
#y_B8 = np.loadtxt('cmap_axis1_HSPB8-HSPB8.txt', dtype= np.int16   )
#x_B8 += np.max(x_43)
#y_B8 += np.max(y_43)

#x = np.concat( [x_43[:-1], x_B8], axis = 0 )
#y = np.concat( [y_43[:-1], y_B8], axis = 0 )
x = x_43[: int(len(x_43)/2+1) ]
y = x_43[: int(len(y_43)/2+1) ]
print(x, y)

#H_4343 = Hhalf_4343 + Hhalf_4343.T
new_dimx= int(Hhalf_4343.shape[0]/2 )
new_dimy= int(Hhalf_4343.shape[1]/2 )
print('dimer reduction shape: ', new_dimx, new_dimy)
Hhalf_4343 = Hhalf_4343[: new_dimx, : new_dimy] + Hhalf_4343[new_dimx:, new_dimy:] \
        +    Hhalf_4343[: new_dimx, new_dimy:] + Hhalf_4343[new_dimx:, :new_dimy]
H_4343 = Hhalf_4343 + Hhalf_4343.T
#H_B8B8 = Hhalf_B8B8 + Hhalf_B8B8.T
#H_43B8 = Hhalf_43B8
#H_B843 = Hhalf_43B8.T

N43 = H_4343.shape[0]
#NB8 = H_B8B8.shape[0]
#print(N43)

#H = np.zeros( shape= ( N43+NB8, N43+NB8 ) )
H = np.zeros( shape= ( N43, N43 ) )

print('global H shape: ', H.shape)

H[0:N43, 0:N43] = H_4343
#H[N43:N43+NB8, N43: N43+NB8] = H_B8B8
#H[0:N43, N43:N43+NB8] = H_43B8
#H[N43:N43+NB8, 0:N43] = H_B843

np.savetxt( '../2rigid_beta_only_3pb/cmap_H_global.txt' , H, fmt='%.6f')
np.savetxt( '../2rigid_beta_only_3pb/cmap_x_global.txt' , x, fmt='%d')
np.savetxt( '../2rigid_beta_only_3pb/cmap_y_global.txt' , y, fmt='%d')

# 80 frame  100 chains
H = H/400/100
print( H.shape )
print( x.shape )
print( y.shape )
print( 'cmap max: ', np.max(H))

#mask hist=0 for transparency 0
##H = np.ma.masked_where( H == 0 , H )
mesh = ax.pcolormesh( x, y, H, vmin= 0., vmax= 0.1 , shading='auto')#, cmap='gray_r')
cbar = fig.colorbar(mesh, ax=ax)
###cbar.set_label("Counts")
ax.set_xlabel("Res 1")
ax.set_ylabel("Res 2")
plt.savefig('../2rigid_beta_only_3pb/cmap_color_raw.png', transparent=True, dpi=300)
#print(H, x, y)
#print(H.shape, x.shape, y.shape)

# 
# (X[i+1, j], Y[i+1, j])       (X[i+1, j+1], Y[i+1, j+1])
#                       ●╶───╴●
#                       │     │
#                       ●╶───╴●
#     (X[i, j], Y[i, j])       (X[i, j+1], Y[i, j+1])
