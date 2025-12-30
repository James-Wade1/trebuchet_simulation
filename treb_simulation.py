# %%
import sympy as sp
from sympy.physics.vector import dynamicsymbols
from sympy import sin, cos
from IPython.display import display, Math
from sympy.physics.vector.printing import vlatex
from sympy.solvers.solveset import linear_eq_to_matrix
import numpy as np
from scipy.integrate import solve_ivp
from trebuchet_animation import TrebuchetAnimation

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

mpl.rcParams['figure.dpi'] = 150

params_str = {}
slope_tol = 0.7

# Rotation about z-axis
def rotzsp(th: sp.Symbol) ->sp.ImmutableDenseMatrix:
    R = sp.Matrix([ [sp.cos(th), sp.sin(th), 0],
                    [-sp.sin(th), sp.cos(th), 0],
                    [0, 0, 1]])
    return R

# Function to print sympy expressions
def vpprint(expr, label=None):
    if label is None:
        display(Math(vlatex(expr)))
    else:
        display(Math(f"{label} = {vlatex(expr)}"))

def print_stats(stats: dict[str, float], t: np.ndarray, x: np.ndarray, y: np.ndarray):
    stats_labels = ["mp", "Range", "Flight time", "Height", "Liftoff", "Release"]

    stats["Height"] = np.max(y) + params_str["h"]

    liftoff_index = np.where(t == stats["Release"])[0][0]

    landing_index = np.where((y <= -params_str["h"]) & (np.arange(len(y)) > liftoff_index))[0][0]

    stats["Range"] = x[landing_index]
    stats["Flight time"] = t[landing_index]

    for label in stats_labels:
        print(f"{label}: {stats[label]}")

# Calculate the M, F, a, and dadt matrices, as well as functions ofr T and N
def calc_matrices(theta0, phi0, x0, y0, mp_num, mw_num, dw_num, verbose: bool = False):
    # print("Getting matrices")

    # Defining parameters
    global params_str
    t, mp, ma, mw, Iao, Iwg, l, dr, da, dw, dg, h, mu, g, N = sp.symbols("t m_P m_A m_W I_{AO} I_{WG} l d_R d_A d_W d_G h mu g N")
    lambda1, lambda2 = sp.symbols("lambda_1 lambda_2")
    theta, phi, x, y = dynamicsymbols("theta phi x y")

    thetad = theta.diff(t)
    phid = phi.diff(t)
    xd = x.diff(t)
    yd = y.diff(t)

    q = sp.Matrix([x, y, theta, phi]).reshape(4,1)
    qd = q.diff(t)
    qdd = qd.diff(t)

    g_vec = sp.Matrix([0, g, 0])

    lambdas = sp.Matrix([lambda1, lambda2]).reshape(2,1)

    # Projectile Lagrange
    rp = sp.Matrix([x, y, 0]).reshape(3,1)
    vp = rp.diff(t)

    Tp = .5*mp*vp.dot(vp)
    Vp = mp*g_vec.dot(rp)
    Lp = Tp - Vp
    if verbose: vpprint(Lp, "L_p")

    # Arm Lagrange
    ra = (rotzsp(theta).T)@sp.Matrix([da, 0, 0]).reshape(3,1)
    Ta = .5*Iao*theta.diff(t)**2
    Va = ma*g_vec.dot(ra)
    La = Ta - Va
    if verbose: vpprint(La, "L_a")

    # Weight Lagrange
    rw = sp.simplify(rotzsp(theta).T@sp.Matrix([[-dw], [0], [0]]) + rotzsp(phi).T@sp.Matrix([[0], [-dg], [0]]))
    vw = rw.diff(t)
    Tw = sp.simplify(.5*mw*vw.dot(vw) + .5*Iwg*phi.diff(t)**2)
    Vw = mw*g_vec.dot(rw)
    Lw = sp.simplify(Tw - Vw)
    if verbose: vpprint(Lw, "L_w")

    # Calculate F and M
    L = sp.simplify(Lp + La + Lw)

    if verbose: vpprint(L, "L")

    LHS = sp.simplify(L.diff(qd).diff(t) - L.diff(q))

    if verbose: vpprint(LHS, "LHS")

    RHS = sp.Matrix([0, 0, 0, 0]) # Assumes xd is always positive when in contact with ground

    M, F = linear_eq_to_matrix(list(LHS-RHS), list(qdd))

    if verbose: vpprint(M, "M")
    if verbose: vpprint(F, "F")

    # Calculate constraints, a, and dadt matrices
    r_ropeo = rotzsp(theta).T@sp.Matrix([[dr],[0],[0]])
    l_eq = r_ropeo - rp
    C1 = l_eq[0,0]**2 + l_eq[1,0]**2 + l_eq[2,0]**2 -l**2
    C2 = y+h

    constraints = sp.Matrix([C1, C2])
    a = sp.simplify(constraints.diff(t).jacobian(qd))
    if verbose: vpprint(a, "a")

    dadt = sp.simplify(a.diff(t))
    if verbose: vpprint(dadt, r"\dot{a}")

    if verbose: vpprint(sp.simplify(a.T@lambdas), r"[a]^T{\lambda}")

    # Calculate N and T based on langrangian multipliers
    N_eq = lambda2
    if verbose: vpprint(N_eq, "N")

    T_eq = sp.simplify(sp.expand((sp.sqrt((a[0,0]*lambda1)**2 + (a[0,1]*lambda1)**2))))
    if verbose: vpprint(T_eq, "T")

    params = {
        mp: mp_num,
        ma: 150,
        mw: mw_num,
        Iao: 1466,
        Iwg: 6750,
        l: 6,
        dr: 8,
        da: 1.5,
        dw: dw_num,
        dg: 1.5,
        h: 6,
        mu: 2,
        g: 9.81
    }

    params_str = {
        "ma": params[ma],
        "Iao": params[Iao],
        "Iwg": params[Iwg],
        "l": params[l],
        "dr": params[dr],
        "da": params[da],
        "dg": params[dg],
        "mu": params[mu],
        "g": params[g],
        "mp": mp_num,
        "mw": mw_num,
        "dw": dw_num,
        "h": params[h]
    }

    # Find substituted expressions
    M_subs = M.subs(params)
    F_subs = F.subs(params)
    a_subs = a.subs(params)
    dadt_subs = dadt.subs(params)
    N_subs = N_eq.subs(params)
    T_subs = T_eq.subs(params)

    state = [x, y, theta, phi, xd, yd, thetad, phid]

    # Convert expressions into functions
    M_func = sp.lambdify([state], M_subs)
    F_func = sp.lambdify([state], F_subs)
    a_func = sp.lambdify([state], a_subs)
    dadt_func = sp.lambdify([state], dadt_subs)
    N_func = sp.lambdify([state, [lambda1, lambda2]], N_subs)
    T_func = sp.lambdify([state, [lambda1, lambda2]], T_subs)

    return M_func, F_func, a_func, dadt_func, N_func, T_func, lambdas.shape[0]

def simulate_trebuchet_motion(theta0: float, phi0: float, x0: float, y0: float, t: np.ndarray, mp: float, mw: float, dw: float):
    global params_str
    global slope_tol

    # Convert ICs to radians
    theta0 = np.deg2rad(theta0)
    phi0 = np.deg2rad(phi0)

    # Get functions for M, F, a, dadt, N, and T
    print("Getting symbolic matrices")
    M_func, F_func, a_func, dadt_func, N_func, T_func, p_num = calc_matrices(theta0, phi0, x0, y0, mp, mw, dw, verbose=False)
    print("Numerically simulating")

    # Number of initial constraints
    p = p_num

    # Set initial state
    state0=np.array([x0, y0, theta0, phi0, 0, 0, 0, 0])

    # These variables will be lists of tuples, (t_curr, lambdai_current)
    lambda1s = []
    lambda2s = []
    mode = 0

    dr = params_str["dr"]

    stats = {}
    stats["mp"] = mp

    # ODE for entire motion
    def ode(t, state: np.ndarray):
        def arm_slope(theta):
            return dr*np.sin(theta)/(dr*np.cos(theta))
        def rope_slope(x, y, theta):
            return (y-dr*np.sin(theta))/(x-dr*np.cos(theta))

        nonlocal p
        nonlocal mode
        nonlocal dr
        qd = state[4:].reshape(-1,1)
        zeros = np.zeros((p,p))

        M = M_func(state)
        a = a_func(state)
        F = F_func(state)
        dadt = dadt_func(state)

        # Adds friction force to x (q1)
        if t == 0:
            F[0,0] += -params_str["mp"]*params_str["g"]*params_str["mu"]
        if mode == 0 and t != 0:
            F[0,0] += -lambda2s[-1][1]*params_str["mu"]

        x = state[0]
        y = state[1]
        theta = state[2]

        # Depending on the mode, augment M and F matrices
        if mode == 2:
            matrix = M
            vector = F
        else:
            if mode == 1:
                a = a[:1]
                dadt = dadt[:1]
            matrix = np.vstack((np.hstack((M, -a.T)), np.hstack((-a, zeros))))
            vector = np.vstack((F, dadt@qd))

        result = np.linalg.solve(matrix, vector)

        # Extract variables
        if mode == 2:
            qdd = result
            lambda1s.append((t,0))
            lambda2s.append((t,0))
        if mode == 1:
            qdd = result[:-p, :]
            lambda1s.append((t, result[-1, :].item()))
            lambda2s.append((t,0))
        if mode == 0:
            qdd = result[:-p, :]
            lambda1s.append((t, result[-2, :].item()))
            lambda2s.append((t, result[-1,:].item()))

        # Determine if a new mode has been entered
        k_arm = arm_slope(theta)
        k_rope = rope_slope(x, y, theta)
        if mode == 1 and abs(k_arm-k_rope)/abs(k_arm) < slope_tol:
            mode = 2
            p = 0
            stats["Release"] = t
            # print("Mode 2", t)

        elif mode == 0 and lambda2s[-1][1] <= 0:
            p = 1
            mode = 1
            lambda2s[-1] = (t, 0)
            stats["Liftoff"] = t
            # print("Mode 1", t)

        return np.vstack((qd, qdd)).ravel()

    t_span = (t[0], t[-1])
    t_eval = t

    # print("Numerically solving EoM")
    sol = solve_ivp(ode, t_span=t_span, y0=state0, t_eval=t_eval, rtol=1e-12, atol=1e-15, method="RK45")

    xs = sol.y[0]
    ys = sol.y[1]
    thetas = sol.y[2]
    thetas_deg = np.rad2deg(thetas)
    phis = sol.y[3]
    phis_deg = np.rad2deg(phis)
    ts = sol.t

    lambda1s = []
    lambda2s = []
    mode = 0
    p = p_num
    for t_sim, state in zip(ts, sol.y.T):
        ode(t_sim, state)

    Ns = []
    Ts = []
    # Ts2 = []
    _, lambda1_list = zip(*lambda1s)
    _, lambda2_list = zip(*lambda2s)

    for state, lambda1, lambda2 in zip(sol.y.T, lambda1_list, lambda2_list):
        Ns.append(N_func(state, [lambda1, lambda2]))
        Ts.append(T_func(state, [lambda1, lambda2]))

    return thetas_deg, phis_deg, xs, ys, Ns, Ts

if __name__ == "__main__":
    dr = 8
    l = 6
    h = 6

    theta0 = -45
    phi0 = 0
    x0 = dr*np.cos(np.deg2rad(theta0)) - np.sqrt(l**2 - (dr*np.sin(np.deg2rad(theta0)) + h)**2)
    y0 = -h

    state0 = [x0, y0, theta0, phi0]

    mp = 30
    mw = 3000
    dw = 1.5

    t_span = (0,12)
    ts = np.arange(0, 12, 0.001)
    thetas_deg, phis_deg, xs, ys, Ns, Ts = simulate_trebuchet_motion(theta0=state0[2], phi0=state0[3], x0=state0[0], y0=state0[1], t=ts, mp=mp, mw=mw, dw=dw)

    thetas = np.deg2rad(thetas_deg)
    phis = np.deg2rad(phis_deg)

    def arm_slope(theta):
        return dr*np.sin(theta)/(dr*np.cos(theta))
    def rope_slope(x, y, theta):
        return (y-dr*np.sin(theta))/(x-dr*np.cos(theta))

    # Plot all time variables
    fig, axs = plt.subplots(4,1)
    axs[0].set_title("State Variables")
    axs[0].plot(ts, xs)
    axs[0].set_ylabel("x (m)")
    axs[1].plot(ts, ys)
    axs[1].set_ylabel("y (m)")
    axs[2].plot(ts, thetas_deg)
    axs[2].set_ylabel(r"$\theta$ (deg)")
    axs[3].plot(ts, phis_deg)
    axs[3].set_ylabel(r"$\phi$ (deg)")
    axs[3].set_xlabel("Time (s)")

    # Plot N and T
    fig, axs = plt.subplots(2,1)
    axs[0].set_title("Normal and Tension Forces")
    axs[0].plot(ts, Ns)
    axs[0].set_ylabel("Normal Force (N)")
    axs[1].plot(ts, Ts)
    axs[1].set_ylabel("Tension Force (N)")
    axs[1].set_xlabel("Time (s)")

    # Plot spatial movement
    fig, ax = plt.subplots()
    ax.set_title("Spatial Position")
    ax.plot(xs, ys)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_aspect("equal")

    plt.show()

    animation = TrebuchetAnimation(state0[1], 20, params=params_str)

    T_sim_span = 0.05
    last_t = 0
    string_removed = False
    for t, theta, phi, x, y in zip(ts, thetas, phis, xs, ys):
        if t == 0 or t - last_t > T_sim_span:
            animation.update([x, y, theta, phi])
            plt.pause(0.01)
            print(t)
            last_t = t
        if string_removed == False and abs(np.tan(theta) - (y-dr*np.sin(theta))/(x-dr*np.cos(theta)))/abs(np.tan(theta)) < slope_tol:
            animation.remove_string()
            string_removed = True

    plt.waitforbuttonpress()
    plt.close()

