import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D  # важно для старых версий
import numpy as np

fig = plt.figure()
ax = fig.add_subplot()


n = 100
ld = 0.525e-3
R = 20 #aperture
r = np.linspace(0, 1,n)*R
phi = np.linspace(0, 2*np.pi,n)
r,phi = np.meshgrid(r,phi)
def wave(shift: float, angle_rad: float):
    R = 20 # aperture
    X = r*np.cos(phi)
    Y = r*np.sin(phi)

    X_shift = (X-shift)

    _idx = ((X**2 + Y**2) <= R**2) & ((X_shift**2 + Y**2) <= R**2)

    # ax.plot_surface(X,Y,W)
    grad = ((539*angle_rad**2 + 0.001)*np.sqrt(3)*ld*4*X/(R**2)) + X/np.sqrt(F**2 -(X**2+Y**2))



    value = -np.sum(((250*grad[_idx])*r[_idx]))/np.sum(r[_idx])/4.5e-3

    return value


for distance in [200, 500, 1000, 1200, 1500, 2000]:
    X_l = list()
    W_l = list()
    for i in np.linspace(-1300,1300, 25):
        F = 250
        shift = (distance*np.tan(2*np.radians(i/3600)))
        value =  wave(shift, 2*np.radians(i/3600))
        value = value

        X_l.append(F*np.tan(2*np.radians(i/3600))/4.5e-3)
        W_l.append(value)

    X_l = np.array(X_l)
    W_l = np.array(W_l)
    a1,a0 = np.polyfit(X_l, W_l,1)
    W_l = W_l - (a1*X_l + a0)
    plt.plot(X_l, -W_l)
plt.show()
