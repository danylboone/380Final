import numpy as np
import matplotlib.pyplot as plt

G_M_s = 4 * np.pi**2            # G times solar mass, in AU^3/year^2

dt = 0.002                      # Time step in years
t_max = 5.0                     # Total simulation time in years
n_steps = int(t_max / dt)       # Number of steps to take

x = 1.0                         # Initial parameters
y = 0.0
vx = 0.0
vy = 2 * np.pi

x_history = []                  # Stores position at each time step
y_history = []


for i in range(n_steps):        # Loops 5/0.002 = 2500 times
    x_history.append(x)         # Store current position first
    y_history.append(y)
    
    r = np.sqrt(x**2 + y**2)    # Sun-Earth distance
    
    ax = -G_M_s * x / r**3      # Centripetal acceleration components
    ay = -G_M_s * y / r**3
    
    vx = vx + ax * dt           # Update velocities using current acceleration
    vy = vy + ay * dt
    
    x = x + vx * dt             # Update positions using new velocities
    y = y + vy * dt
    

plt.figure(figsize=(12, 12))
plt.plot(x_history, y_history, 'b-', linewidth=0.5, label='Earth orbit')    # Blue line = Earth
plt.plot(0, 0, 'yo', markersize=20, label='Sun')                            # Yellow dot at origin
plt.xlabel('x (AU)')
plt.ylabel('y (AU)')
plt.title('Earth Orbit Around the Sun (Two-Body Problem)')
plt.axis('equal')                                                           # Circles, not ovals
plt.grid(True, alpha=0.3)
plt.legend()
plt.savefig('Problem1.png', dpi=150)
plt.show()