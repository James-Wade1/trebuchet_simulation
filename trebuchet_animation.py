from matplotlib import pyplot as plt
from matplotlib import patches as mpatches
from matplotlib.widgets import Button
import numpy as np
# if you are having difficulty with the graphics,
# try using one of the following backends
# See https://matplotlib.org/stable/users/explain/backends.html
import matplotlib
# matplotlib.use('qtagg')  # requires pyqt or pyside
# matplotlib.use('ipympl')  # requires ipympl
# matplotlib.use('gtk3agg')  # requires pyGObject and pycairo
# matplotlib.use('gtk4agg')  # requires pyGObject and pycairo
# matplotlib.use('gtk3cairo')  # requires pyGObject and pycairo
# matplotlib.use('gtk4cairo')  # requires pyGObject and pycairo
matplotlib.use('tkagg')  # requires TkInter
# matplotlib.use('wxagg')  # requires wxPython

radius = 1
base_size = 2
weight_w = 2

class TrebuchetAnimation:
    def __init__(self, y0, x_lim, params):
        '''
        Inputs:
            y0: initial y position of projectile
            x_lim: 1/2 the width of the initial plot (20 is a good default)
            params: dictionary with all parameters in the system. Keys must be strings of the variable names, values are the float values
                ex) params = {
                        "mp": mp_num,
                        "ma": 150,
                        "mw": mw_num,
                        "Iao": 1466,
                        "Iwg": 6750,
                        "l": 6,
                        "dr": 8,
                        "da": 1.5,
                        "dw": dw_num,
                        "dg": 1.5,
                        "h": 6,
                        "mu": 2,
                        "g": 9.81
                    }
        '''

        self.x_lim = x_lim

        self.params = params

        self.plot_string = True

        self.flag_init = True  # Used to indicate initialization
        # Initialize a figure and axes object
        self.fig, self.ax = plt.subplots(figsize=(15,7.5))
        # Initializes a list of objects (patches and lines)
        self.handle = []
        # Specify the x,y axis limits
        plt.axis([-2*x_lim, 2*x_lim, 1.1*y0, -4*y0])
        # Draw line for the ground
        plt.plot([-2*x_lim, 2*x_lim], [y0-radius, y0-radius], 'k-')
        plt.plot([-2*base_size, 2*base_size], [-base_size/2,-base_size/2], "k-")
        base = mpatches.Rectangle((-base_size/2, -base_size/2), base_size, base_size, fc="gray", ec="black")
        self.ax.add_patch(base)
        pivot = mpatches.Circle((0,0), base_size/4, fc="brown", zorder=100)
        self.ax.add_patch(pivot)
        # label axes
        plt.xlabel('x')

        # Create exit button
        self.button_ax = plt.axes([0.8, 0.805, 0.1, 0.075])  # [left, bottom, width, height]
        self.exit_button = Button(self.button_ax, label='Exit', color='r',)
        self.exit_button.label.set_fontweight('bold')
        self.exit_button.label.set_fontsize(18)
        self.exit_button.on_clicked(lambda event: exit())
        self.ax.axis('equal')

    def update(self, state):
        x = state[0]  # Angle of arm
        y = state[1]  # Angle of weight
        theta = state[2] # x position of projectile
        phi = state[3] # y position of projectile
        # draw plot elements: cart, bob, rod
        self.draw_projectile(x, y)
        self.draw_arm(theta)
        self.draw_weight(phi, theta)
        if self.plot_string:
            self.draw_string(x, y, theta)

        self.ax.relim()  # Recompute limits based on elements
        self.ax.autoscale_view()  # Apply new limits

        self.fig.canvas.draw_idle()  # Refresh the plot

        # Set initialization flag to False after first call
        if self.flag_init == True:
            self.flag_init = False

    def draw_projectile(self, x, y):
        # specify center of circle
        center = (x, y)
        # create circle on first call, update on subsequent calls
        if self.flag_init is True:
            # Create the CirclePolygon patch and append its handle
            # to the handle list
            self.handle.append(
                mpatches.CirclePolygon(center, radius=radius,
                                       resolution=15, fc='limegreen', ec='black'))
            # Add the patch to the axes
            self.ax.add_patch(self.handle[-1])
        else:
            self.handle[0].xy = center

    def draw_arm(self, theta):
        # specify x-y points of the rod
        X = [-self.params["dw"]*np.cos(theta), self.params["dr"]*np.cos(theta)]
        Y = [-self.params["dw"]*np.sin(theta), self.params["dr"]*np.sin(theta)]
        # create rod on first call, update on subsequent calls
        if self.flag_init is True:
            # Create the line object and append its handle
            # to the handle list.
            line, = self.ax.plot(X, Y, lw=5, c='black')
            self.handle.append(line)
        else:
            self.handle[1].set_xdata(X)
            self.handle[1].set_ydata(Y)

    def draw_weight(self, phi, theta):
        pivot = (-self.params["dw"]*np.cos(theta), -self.params["dw"]*np.sin(theta))
        x = pivot[0] - weight_w/2*np.cos(phi) + self.params["dg"]*2*np.sin(phi)
        y = pivot[1] - weight_w/2*np.sin(phi) - self.params["dg"]*2*np.cos(phi)
        corner = (x,y)

        if self.flag_init is True:
            # Create the Rectangle patch and append its handle
            # to the handle list
            self.handle.append(
                mpatches.Rectangle(corner, weight_w, self.params["dg"]*2, fc='blue', ec='black', angle=np.rad2deg(phi)))

            # Add the patch to the axes
            self.ax.add_patch(self.handle[-1])
        else:
            self.handle[2].set_xy(corner)  # Update patch
            self.handle[2].angle = np.rad2deg(phi)

    def draw_string(self, x, y, theta):
        X = [x, self.params["dr"]*np.cos(theta)]
        Y = [y, self.params["dr"]*np.sin(theta)]
        if self.flag_init is True:
            # Create the line object and append its handle
            # to the handle list.
            line, = self.ax.plot(X, Y, lw=2, c='black')
            self.handle.append(line)
        else:
            self.handle[3].set_xdata(X)
            self.handle[3].set_ydata(Y)

    def remove_string(self):
        self.plot_string = False
        self.handle[3].remove()

if __name__ == "__main__":
    theta0 = np.deg2rad(20)
    x0 = -10
    y0 = -10
    phi0 = np.deg2rad(40)

    dr_num = 20

    l_num = np.sqrt((dr_num*np.cos(theta0)-x0)**2 + (dr_num*np.sin(theta0)-y0)**2)

    mp_num = 30
    mw_num = 3000
    dw_num = 1.5

    params = {
        "mp": mp_num,
        "ma": 150,
        "mw": mw_num,
        "Iao": 1466,
        "Iwg": 6750,
        "l": 6,
        "dr": 8,
        "da": 1.5,
        "dw": dw_num,
        "dg": 1.5,
        "h": 6,
        "mu": 2,
        "g": 9.81
    }

    animation = TrebuchetAnimation(y0, dr_num, params)
    animation.update([theta0, phi0, x0, y0])
    plt.pause(0.01)

    plt.waitforbuttonpress()
    plt.close()