import numpy as np
from numpy import sin, cos, sqrt
import sympy as sp
from IPython.display import Math, display
from sympy.physics.vector.printing import vlatex

import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np
import matplotlib.animation as animation

mpl.rcParams['axes.spines.top'] = False
mpl.rcParams['axes.spines.right'] = False
mpl.rcParams['xtick.minor.visible'] = True
mpl.rcParams['ytick.minor.visible'] = True
mpl.rcParams['xtick.major.size'] = 6
mpl.rcParams['xtick.minor.size'] = 3
mpl.rcParams['ytick.major.size'] = 6
mpl.rcParams['ytick.minor.size'] = 3
mpl.rcParams['xtick.direction'] = "in"
mpl.rcParams['ytick.direction'] = "in"

mpl.rcParams['figure.dpi'] = 100

## 2D Rotations
def rot2(th):
    R = np.array([  [cos(th), sin(th)], 
                    [-sin(th), cos(th)]])
    return clean_rotation_matrix(R)

## 3D Transformations
def rotx(th):
    R = np.array([  [1, 0, 0], 
                    [0, cos(th), sin(th)], 
                    [0, -sin(th), cos(th)]])
    return clean_rotation_matrix(R)

def roty(th):
    R = np.array([  [cos(th), 0, -sin(th)], 
                    [0, 1, 0], 
                    [sin(th), 0, cos(th)]])
    return clean_rotation_matrix(R)

def rotz(th):
    R = np.array([  [cos(th), sin(th), 0], 
                    [-sin(th), cos(th), 0], 
                    [0, 0, 1]])
    return clean_rotation_matrix(R)

# inverse of rotation matrix 
def rot_inv(R: np.ndarray):
    return R.transpose()

## 2D Rotations
def rot2sp(th):
    R = sp.Matrix([ [sp.cos(th), sp.sin(th)], 
                    [-sp.sin(th), sp.cos(th)]])
    return R

## 3D Transformations
def rotxsp(th: sp.Symbol) ->sp.ImmutableDenseMatrix:
    R = sp.Matrix([ [1, 0, 0], 
                    [0, sp.cos(th), sp.sin(th)], 
                    [0, -sp.sin(th), sp.cos(th)]])
    return R

def rotysp(th: sp.Symbol) ->sp.ImmutableDenseMatrix:
    R = sp.Matrix([ [sp.cos(th), 0, -sp.sin(th)], 
                    [0, 1, 0], 
                    [sp.sin(th), 0, sp.cos(th)]])
    return R

def rotzsp(th: sp.Symbol) ->sp.ImmutableDenseMatrix:
    R = sp.Matrix([ [sp.cos(th), sp.sin(th), 0], 
                    [-sp.sin(th), sp.cos(th), 0], 
                    [0, 0, 1]])
    return R

# inverse of rotation matrix 
def rot_invsp(R: sp.ImmutableDenseMatrix) ->sp.ImmutableDenseMatrix:
    return R.transpose()

def clean_rotation_matrix(R, eps=1e-12):
    for i in range(R.shape[0]):
        for j in range(R.shape[1]):
            if np.abs(R[i, j]) < eps:
                R[i, j] = 0.
            elif np.abs(R[i, j] - 1) < eps:
                R[i, j] = 1.
    return R

def vpprint(input, label=None):
    input = sp.simplify(input)
    input = sp.trigsimp(input)
    input = sp.expand(input)

    if label is None:
        display(Math(vlatex(input)))
    else:
        display(Math(f"{label}" + vlatex(input)))

def animate_data(num_rows, data, ylabels, xlabels, num_frames, update_interval = 5):

    fig, axs = plt.subplots(num_rows, 1)

    xdata_all = data["x"]
    ydata_all = data["y"]

    lines = []

    shared_x = False
    if not isinstance(xlabels, list):
        shared_x = True
    
    x_datas = []
    y_datas = []

    for i, ax in enumerate(axs):
        lines.append(ax.plot([],[])[0])
        ax.set_ylabel(ylabels[i])
        y_datas.append([])
        if not shared_x:
            ax.set_xlabel(xlabels[i])
            x_datas.append([])
    
    if shared_x:
        axs[-1].set_xlabel(xlabels)

    def animate(frame):
        for i, (y_data, line, ax) in enumerate(zip(y_datas, lines, axs)):
            if shared_x:
                x_data = x_datas
                x_data_src = xdata_all
            else:
                x_data = x_datas[i]
                x_data_src = xdata_all[i]

            y_data_src = ydata_all[i]
            
            if shared_x and i == 0:
                x_data.append(x_data_src[frame])
            elif not shared_x:
                x_data.append(x_data_src[frame])
            y_data.append(y_data_src[frame])
            
            line.set_data(x_data, y_data)
            ax.relim()  # Rescale axes
            ax.autoscale_view()
        return lines

    ani = animation.FuncAnimation(fig, animate, frames=num_frames, interval=update_interval, blit=False)
    plt.show()
