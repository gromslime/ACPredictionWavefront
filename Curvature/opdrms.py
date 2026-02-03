import numpy as np
import matplotlib.pyplot as plt

n = 200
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
C40 = -0.02553009
ld = 0.525e-3 # wavelength in mm

flag = 0


def plot_wave(tilt_arc:float, ax):
    global flag
    tilt = np.radians(tilt_arc / 3600)
    # Wavefront deviation
    W_d = (C40 + 572*tilt**2) * ld * (2*r_n**2 - 1)*np.sqrt(3)
    W_a = (293*tilt**2)*ld* np.sqrt(6)* r_n**2* np.cos(2*phi)
    W_s = -0.01457 * ld * np.sqrt(5) * (6*r_n**4 - 6*r_n**2 + 1)
    W_c = (-0.00001855 / np.radians(0.72)) * tilt * np.sqrt(8) * r_n ** 3 * np.sin(3 * phi)*ld
    W = W_a + W_d + W_s + W_c

    W_r_array = np.array([])
    defocus_list = np.linspace(-0.12, 0.12, 1000)
    for i in defocus_list:
        Wr = W - i*np.sqrt(3)*ld*(2*r_n**2 - 1)
        W_r_array = np.append(W_r_array, np.sqrt(np.sum(Wr**2*r_n)/np.sum(r_n)))

    min_idx = np.argmin(W_r_array)

    x = F*np.tan(tilt)
    w = defocus_list[min_idx]
    print(w)
    return x,w

X,W = [], []
for i in np.linspace(0,2600, 10):
    x,w = plot_wave(i, 0)
    X.append(x)
    W.append(w)
    print(i/2600*100, "%")
Dz = 4*np.sqrt(3)*ld*W[-1]*(F**2)/(R**2)   # мм
Rf = X[-1]**2/(2*Dz)                      # мм

print(Rf)

