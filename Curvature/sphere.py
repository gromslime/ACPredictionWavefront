import numpy as np
import matplotlib.pyplot as plt
fig, ax = plt.subplots()
curvature_list_W = []
curvature_list_X = []

ld = 525e-6
C40 = 0.013
a20 = 493 # waves/rad
a62 = -252.5

def plot_wave(angle_arc):
    n = 100
    r = 20
    F = 250
    X = np.linspace(-r,r, n)
    angle = np.radians(angle_arc/3600)
    dx = F*np.tan(angle)
    W = -(X-dx)**2/(2*F)

    # Defocus
    C_d = (C40 + a20*angle**2)*np.sqrt(3)
    C_a = a62*angle**2*np.sqrt(6)
    xn = X/r
    Wd = C_d* ld*(2*xn**2-1) + C_a*ld*xn**2

    # Defocus + lens wavefront
    W = W+Wd

    diffW = np.gradient(W)
    diffX = np.gradient(X)

    # array of Wn (x = -F)
    x_p = []

    diff = diffW/diffX
    diff = np.delete(diff, [0, -1])
    X = np.delete(X, [0, -1])
    W = np.delete(W, [0, -1])

    # array for finding best focus Y
    best_X = np.array([])
    best_W = np.array([])
    for index, i in enumerate(W):
        Wn = -1/diff[index]*(X-X[index]) + W[index]
        Wn_F = Wn+F

        Ws = np.linspace(-255,-250.35, 10000)
        Xs = Ws - W[index]
        Xs = Xs*(-diff[index])+X[index]
        if len(best_W) == 0:
            best_W = Ws
            best_X = Xs
        else:
            best_W = np.vstack((best_W,Ws))
            best_X = np.vstack((best_X,Xs))



        _idx = np.argmin(np.abs(Wn_F))
        x_p.append(X[_idx])
        ax.plot(X,Wn, 'k--', linewidth = 0.2)
    x_p = np.array(x_p)

    # finding best focus
    _idx = np.argmin(np.std(best_X, axis = 0))
    best_focus_W = best_W[0][_idx]
    best_focus_X = np.mean(best_X, axis = 0)[_idx]
    curvature_list_W.append(best_focus_W)
    curvature_list_X.append(best_focus_X)
    print(best_focus_W, "best focus for", angle_arc)

    # print(np.mean(x_p), dx)
    ax.set_aspect("equal")
    ax.plot(X,W)
    ax.set_ylim([-F,0])
    ax.grid()

    # plot focal coordinate
    plt.plot([dx,dx],[-F,0], 'k--')
    plt.plot([-r,r],[-F,-F], 'k--')
for i in np.linspace(0, 2600,10):
    plot_wave(i)
curvature_list_X = np.array(curvature_list_X)
a2,a1,a0 = np.polyfit(curvature_list_X,curvature_list_W,2)

approx_W = a2*curvature_list_X**2 + a1* curvature_list_X + a0
radius_curvature = 1/(2*a2)
print("Curvature radius = ", radius_curvature)
plt.plot(curvature_list_X, approx_W, 'bo--')

plt.show()
