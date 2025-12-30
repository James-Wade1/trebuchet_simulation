# Trebuchet Simulation

A physics-based simulation of a trebuchet using Lagrangian mechanics to model the dynamics of the projectile, arm, and counterweight system. This project provides both numerical simulation and real-time visualization of trebuchet motion.

## Features

- **Physics-Based Modeling**: Uses Lagrangian mechanics with SymPy to derive equations of motion
- **Three-Phase Motion**: Simulates ground contact, rope tension, and projectile flight phases
- **Real-Time Animation**: Visual representation of trebuchet motion with interactive controls
- **Performance Analysis**: Calculates range, height, flight time, and other statistics
- **Force Analysis**: Tracks normal and tension forces throughout the motion
- **Configurable Parameters**: Adjust projectile mass, counterweight mass, arm dimensions, and more

## Physics Model

The simulation models three distinct phases:

1. **Mode 0 (Ground Contact)**: Projectile remains in contact with ground, subject to normal and friction forces
2. **Mode 1 (Rope Tension)**: Projectile lifts off but remains connected via rope to the arm
3. **Mode 2 (Free Flight)**: Projectile releases from rope and follows ballistic trajectory

The system uses Lagrangian formulation with constraints to handle:
- Rope length constraint connecting projectile to arm
- Ground contact constraint
- Energy transfer from counterweight to projectile

## Installation

### Requirements

- Python 3.x
- NumPy
- SciPy
- SymPy
- Matplotlib
- IPython

### Setup

```bash
# Clone the repository
git clone <repository-url>
cd trebuchet_simulation

# Install dependencies
pip install numpy scipy sympy matplotlib ipython
```

## Usage

### Basic Simulation

Run the main simulation script:

```bash
python treb_simulation.py
```

This will:
1. Simulate the trebuchet motion with default parameters
2. Display plots of state variables (x, y, θ, φ) over time
3. Show normal and tension forces
4. Display spatial trajectory
5. Launch an interactive animation

### Customizing Parameters

Edit the parameters in `treb_simulation.py`:

```python
# Initial conditions
theta0 = -45  # Initial arm angle (degrees)
phi0 = 0      # Initial weight angle (degrees)

# Physical parameters
mp = 30       # Projectile mass (kg)
mw = 3000     # Counterweight mass (kg)
dw = 1.5      # Distance from pivot to counterweight CG (m)
dr = 8        # Distance from pivot to rope attachment (m)
l = 6         # Rope length (m)
h = 6         # Initial height above ground (m)
```

### Animation Controls

- The animation window includes an **Exit** button to close the simulation
- Animation updates every 0.05 seconds of simulated time
- The rope disappears automatically when the projectile releases

## File Structure

- **treb_simulation.py**: Main simulation script with physics calculations and plotting
- **trebuchet_animation.py**: Animation class for visualizing trebuchet motion
- **util.py**: Utility functions for rotation matrices and mathematical operations

## Output

The simulation provides:

1. **State Variable Plots**: Time evolution of position (x, y) and angles (θ, φ)
2. **Force Plots**: Normal and tension forces throughout the motion
3. **Trajectory Plot**: Spatial path of the projectile
4. **Statistics**:
   - Projectile mass
   - Maximum range
   - Flight time
   - Maximum height
   - Liftoff time
   - Release time

## Theory

The simulation uses:
- **Lagrangian Mechanics**: L = T - V (kinetic minus potential energy)
- **Constraint Forces**: Implemented via Lagrange multipliers
- **Numerical Integration**: RK45 method with tight tolerances (rtol=1e-12, atol=1e-15)
- **Mode Detection**: Automatic switching between phases based on constraint forces and geometry

## Configuration

The animation backend can be adjusted in `trebuchet_animation.py` if you encounter graphics issues. Uncomment one of the alternative backends:

```python
# matplotlib.use('qtagg')    # requires pyqt or pyside
# matplotlib.use('ipympl')   # requires ipympl
# matplotlib.use('gtk3agg')  # requires pyGObject and pycairo
matplotlib.use('tkagg')      # default, requires TkInter
```