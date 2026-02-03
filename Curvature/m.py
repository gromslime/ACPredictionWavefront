import numpy as np
import matplotlib.pyplot as plt


fig, ax = plt.subplots()
n = 1000
F = 250
R = 19
ld = 0.525e-3
pixel_size = 4.5e-3 # mm
global_x_list = np.array([])
global_i_list = np.array([])
def read(distance:float):

    # folder = f"../expdata/{distance}"
    folder = f"../expdata"
    distance = distance + 3
    X_lir = []
    Y_ac = []
    with open(f"{folder}/ac{distance}.txt", 'r', encoding='utf-8') as f:
        lines = f.readlines()
        for i in lines:
            a = i.split(" ")
            try:
                b = float(a[0].replace(",", ".").replace("\"", ""))
            except:
                continue
            Y_ac.append(b)
    with open(f"{folder}/lir{distance}.txt", 'r', encoding='utf-8') as f:
        lines = f.readlines()
        for i in lines:
            a = i.split("\t")
            try:
                b = float(a[0].replace(",", ".").replace("\"", ""))
            except:
                continue
            X_lir.append(b)
    a1,a0 = np.polyfit(X_lir, Y_ac, 1)
    X_lir = np.array(X_lir)
    Y_ac = np.array(Y_ac)
    Y_ac = X_lir*a1 + a0 - Y_ac
    plt.plot(X_lir, Y_ac, label = f"exp {distance}")


def wave(angle_rad,distance):
    global global_x_list, global_i_list
    angle_rad = angle_rad
    x = np.linspace(-1, 1, n)
    shift = distance*np.tan(2*angle_rad)
    _idx = []
    ra_left = max(-R, -R + shift)/R
    ra_right = min(R,R+shift)/R
    _idx = np.where(np.logical_and(x > ra_left, x < ra_right))
    x_r = x*R
    xf = F * np.tan(2 * angle_rad)
    a_shift = 300
    angle_rad = angle_rad - np.radians(a_shift/3600)
    W = (-0.0249 + ((0.065322+0.0249)/np.radians(0.72)**2)*4*(angle_rad)**2)*ld*np.sqrt(3)*(2*x**2-1) + 277*4*(angle_rad)**2*ld*np.sqrt(3)*(2*x**2-1)
    angle_rad = angle_rad + np.radians(a_shift / 3600)
    dW = np.gradient(W,x_r)
    x = x[_idx]
    W = W[_idx]
    dW = dW[_idx]
    x_r = x_r[_idx]



    z = np.linspace(0, F, 2)
    xlist = list()
    for index, i in enumerate(W):
        if index == 0 or index == len(x)-1:
            continue
        x_value = dW[index]*F*np.sqrt(1-x[index]**2)
        xlist.append(x_value)
    global_x_list = np.append(global_x_list, np.sum(xlist)/np.sum(np.sqrt(1-x**2)))
    global_i_list = np.append(global_i_list, np.degrees(angle_rad)*3600)


for distance in [ 1000, 1250]:
    for i in np.linspace(-1300, 1300,40):
        rad = np.radians(i/3600)
        wave(rad , distance)
    # plt.plot([-R, R], [F,F], 'k--')
    # plt.plot([0, 0], [0,F], 'k--')
    # ax.set_aspect('equal')
    # plt.show()
    global_x_list = np.array(global_x_list)/pixel_size*2.14
    global_i_list = np.array(global_i_list)
    a1,a0 = np.polyfit(global_i_list, global_x_list,1)


    global_x_list = global_x_list - (a1*global_i_list + a0)
    plt.plot(global_i_list,global_x_list, label = distance)
    global_x_list = np.array([])
    global_i_list = np.array([])
    read(distance)
    plt.show()
plt.legend()
plt.grid()
