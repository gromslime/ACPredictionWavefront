import numpy as np
import matplotlib.pyplot as plt

n = 100
R = 19.5
r_val = np.linspace(0, 1, n) * R
r_n = r_val/R
phi_val = np.linspace(0, 2*np.pi, n)

r, phi = np.meshgrid(r_val,phi_val)
X = r*np.cos(phi)
Y = r*np.sin(phi)

# Constants for optical system
# in mm
F =  250
C40 = 0.017
ld = 0.525e-3 # wavelength in mm

flag = 0


def plot_wave(tilt_arc:float, ax):
    global flag
    defocus_list_z = np.array([])
    defocus_list_x = np.array([])
    defocus_list_y = np.array([])
    tilt = np.radians(tilt_arc / 3600)
    # Wavefront
    W_0 = F - np.sqrt(F**2 - r**2)
    W_d = (C40 + 539*tilt**2) * ld * (2*r_n**2 - 1)*np.sqrt(3)
    W_t = tilt*r*np.cos(phi)
    W_a = (-277*tilt**2)*ld* np.sqrt(6)* r_n**2* np.cos(2*phi)
    W_s = -0.01461829 * ld * np.sqrt(5) * (6*r_n**4 - 6*r_n**2 + 1)
    W_c = (-0.00001855/np.radians(0.72))*tilt*np.sqrt(8)*r_n**3*np.sin(3*phi)
    W = W_0 + W_t + W_a + W_d

    A = -277*tilt**2*ld*np.sqrt(6)
    D = (C40 + 539*tilt**2)*ld * np.sqrt(3)
    Wr_p =  r/np.sqrt(F**2 - r**2) + tilt*np.cos(phi) + D*4*r_n/R  - A*2*r_n/R*np.cos(2*phi)
    W_f = -tilt*r*np.sin(phi) - 2*A*(r/R)**2*np.sin(2*phi)






    Wr = Wr_p  # dW/dr
    Wphi = W_f  # dW/dphi
    for i in range(n):
        ns = 0
        for j in range(n):
            r_0 = r_val[j]
            phi_0 = phi_val[i]

            if r_0 < 1e-6:
                continue



            grad_r = Wr[i,j]
            grad_phi = Wphi[i,j]

            z = np.linspace(249.6, 249.99, 100)
            # normal to the surface
            t = z - W[i,j]

            x = r_0*np.cos(phi_0) - t*(grad_r*np.cos(phi_0) - grad_phi*np.sin(phi_0)/r_0)
            y = r_0*np.sin(phi_0) - t*(grad_r*np.sin(phi_0) + grad_phi*np.cos(phi_0)/r_0)
            z = z

            if (ns%10 == 0) and flag == 0:
                ax.plot3D(x,y,z, 'k-', linewidth = 0.08)



            # RMS find
            if len(defocus_list_x) == 0:
                defocus_list_x = x
                defocus_list_y = y
                defocus_list_z = z
            else:
                defocus_list_x = np.vstack([defocus_list_x, x])
                defocus_list_y = np.vstack([defocus_list_y, y])
                defocus_list_z = np.vstack([defocus_list_z, z])
            ns += 1



    idx_f = np.argmin(np.abs(defocus_list_z - F), axis = 1)
    print("X:" ,np.mean(defocus_list_x[:, idx_f]))
    std_x = np.std(defocus_list_x, axis = 0)
    std_y = np.std(defocus_list_y, axis = 0)
    R2 = np.sqrt(std_x**2 + std_y**2)
    _idx = np.argmin(R2)
    x_mean = np.mean(defocus_list_x[:, _idx])
    z_mean = np.mean(defocus_list_z[:, _idx])
    # ax.plot_wireframe(X,Y,W)


    return x_mean, z_mean

# Figure
fig = plt.figure()
ax = fig.add_subplot(111, projection='3d')
ax.set_box_aspect([1,1,1])
plt.axis('equal')

angle_lin = np.linspace(0, 2600, 10)

x_list = []
z_list = []
for i in angle_lin:
    x,z = plot_wave(i, ax)
    x_list.append(np.radians(i/3600)*F)
    z_list.append(z)
    print(z)

    ax.grid(False)
    ax.view_init(elev=0, azim=90)
    ax.plot3D([0,0],[0,0],[0,F*4], 'k--', linewidth = 2)
    ax.plot3D([-R,R],[0,0],[F,F], 'k--', linewidth = 2)



    ax.set_xlabel("X, мм")
    ax.set_ylabel("Y, мм")
    ax.set_zlabel("Z, мм")
    plt.tight_layout()
ax.plot3D(x_list, np.zeros_like(x_list), z_list, 'r.-', linewidth = 1, markersize = 10)
x_list, z_list = np.array(x_list), np.array(z_list)
fig2, ax2 = plt.subplots()
a2,a1,a0 = np.polyfit(x_list, z_list, 2)
ax2.plot(x_list, z_list)
ax.set_zlim(-235, 255)
ax.set_xlim(-10,10 )
ax.set_ylim(-10, 10)


print("curvative : ", 1/(2*a2) )
plt.show()

