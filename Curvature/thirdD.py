import numpy as np
import matplotlib.pyplot as plt

n = 300
r_val = np.linspace(0, 1, n) * 20
r_n = r_val/20
phi_val = np.linspace(0, 2*np.pi, n)

r, phi = np.meshgrid(r_val,phi_val)
X = r*np.cos(phi)
Y = r*np.sin(phi)

# Constants for optical system
# in mm
F =  250
C40 = 5e2
ld = 0.525*1e-3 # wavelength
tilt_arc = 9000
tilt = np.radians(tilt_arc/3600)

# Wavefront
W_0 = r**2/(2*F)
W_d = C40 * ld * (r_n**2 - 1)*np.sqrt(3)
W_t = tilt*(r_n)*np.cos(phi)
W = W_0+W_t

# Figure
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1,1,1])


# normal to the surface
nf = 0
for i in range(n):
	ns = 0
	for j in range(n):

		# Массивы, которые характеризуют линию
		r_0 = r_val[j]
		phi_0 = phi_val[i]
		r_val_0 = np.linspace(-20, 20)
		# Частные производные:
		gr_r = np.gradient(W[i,:], r_val)
		gr_phi = np.gradient(W[:, j], phi_val)

		z = -(r_val_0*np.cos(phi_0) - r_0*np.cos(phi_0))
		z = z/(gr_r[j]*np.cos(phi_0) - gr_phi[i]*np.sin(phi_0)/r_0) + W[i,j]

		_idx_to_remove = np.where(np.logical_or(z < W[i,j], z > 1.1*F))
		z[_idx_to_remove] = np.nan

		X_s = r_val_0 * np.cos(phi_0)
		Y_s = r_val_0 * np.sin(phi_0)
		if nf%30 == 0 and ns%30 == 0:
			ax.plot3D(X_s, Y_s, z, 'r-', linewidth = 0.1)
		ns+=1
	nf += 1
ax.grid(False)
ax.view_init(elev=0, azim=90)
ax.plot3D([0,0],[0,0],[0,F*4], 'k--', linewidth = 2)
ax.plot3D([-20,20],[0,0],[F,F], 'k--', linewidth = 2)

ax.set_xlabel("X, мм")
ax.set_ylabel("Y, мм")
ax.set_zlabel("Z, мм")
# ax.plot_surface(X,Y,W, cmap=plt.cm.YlGnBu_r)
plt.tight_layout()
plt.show()