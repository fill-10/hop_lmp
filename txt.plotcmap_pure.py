import numpy as np
import matplotlib.pyplot as plt
# plot
fig, ax = plt.subplots()
# read data
#Hhalf_43B8 = np.loadtxt('cmap_Hhalf_TDP43-HSPB8.txt', dtype= np.float32 )
Hhalf_4343 = np.loadtxt('../pure/cmap_slab0_text_H.txt', dtype= np.float32 )
#Hhalf_B8B8 = np.loadtxt('cmap_Hhalf_HSPB8-HSPB8.txt', dtype= np.float32 )
#print( Hhalf_43B8.shape, Hhalf_4343.shape, Hhalf_B8B8.shape)
print(  Hhalf_4343.shape)
x_43 = np.loadtxt('../pure/cmap_slab0_text_x.txt', dtype= np.int16   )
y_43 = np.loadtxt('../pure/cmap_slab0_text_y.txt', dtype= np.int16   )
x = x_43
y = x_43
print(x, y)

H_4343 = Hhalf_4343 + Hhalf_4343.T

N43 = H_4343.shape[0]
H = np.zeros( shape= ( N43, N43 ) )

print('H shape: ', H.shape)

H[0:N43, 0:N43] = H_4343

# 200 frame  100 chains
H = H/400/100
print(H.shape)
print(x.shape)
print(y.shape)
print( 'cmap max: ', np.max(H))

#mask hist=0 for transparency 0
##H = np.ma.masked_where( H == 0 , H )
mesh = ax.pcolormesh( x, y, H, vmin= 0., vmax= 1.3 , shading='auto', cmap='gray_r')
cbar = fig.colorbar(mesh, ax=ax)
###cbar.set_label("Counts")
ax.set_xlabel("Res 1")
ax.set_ylabel("Res 2")
plt.savefig('../pure/cmap_slab0_grey.png', transparent=True, dpi=300)
#print(H, x, y)
#print(H.shape, x.shape, y.shape)

# 
# (X[i+1, j], Y[i+1, j])       (X[i+1, j+1], Y[i+1, j+1])
#                       ●╶───╴●
#                       │     │
#                       ●╶───╴●
#     (X[i, j], Y[i, j])       (X[i, j+1], Y[i, j+1])
