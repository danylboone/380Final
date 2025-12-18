import numpy as np
import matplotlib.pyplot as plt

def run_three_body_full(mass_multiplier=1.0, dt=0.001, t_max=40.0):     # Jupiter's mass multipler, time step, total time
    
    G_Msun = 4 * np.pi**2       # G times solar mass, in AU^3/year^2
    M_sun = 1.0                 # Sun, unit of mass
    M_earth = 3.0e-6            # Earth in solar masses
    M_jupiter = 0.001 * mass_multiplier       # Jupiter in solar masses
    n_steps = int(t_max / dt)   # Number of steps to take
    
    x_s_i = 0.0                 # Initial positions
    y_s_i = 0.0
    x_e_i = 1.0
    y_e_i = 0.0
    x_j_i = 5.2
    y_j_i = 0.0
        
    total_m = M_sun + M_earth + M_jupiter   # Center of mass
    x_cm = (M_sun * x_s_i + M_earth * x_e_i + M_jupiter * x_j_i) / total_m
    y_cm = (M_sun * y_s_i + M_earth * y_e_i + M_jupiter * y_j_i) / total_m
        
    x_s = x_s_i - x_cm          # Shift to COM frame
    y_s = y_s_i - y_cm
    x_e = x_e_i - x_cm
    y_e = y_e_i - y_cm
    x_j = x_j_i - x_cm
    y_j = y_j_i - y_cm
        
    vx_s_i = 0.0                # Initial velocities
    vx_e_i = 0.0
    vy_e_i = 2 * np.pi
    vx_j_i = 0.0
    vy_j_i = 2 * np.pi * x_j_i / 12   # Circumference over orbital period
    
    vy_s_i = -(M_earth * vy_e_i + M_jupiter * vy_j_i) / M_sun   # Conservation of momentum
    
    vx_s = vx_s_i
    vy_s = vy_s_i
    vx_e = vx_e_i
    vy_e = vy_e_i
    vx_j = vx_j_i
    vy_j = vy_j_i
    
    x_s_history = []            # Stores position at each time step
    y_s_history = []
    x_e_history = []
    y_e_history = []
    x_j_history = []
    y_j_history = []
    
    
    for i in range(n_steps):
        x_s_history.append(x_s)                                 # Store current position first
        y_s_history.append(y_s)
        x_e_history.append(x_e)
        y_e_history.append(y_e)
        x_j_history.append(x_j)
        y_j_history.append(y_j)
        
        r_se = np.sqrt((x_e - x_s)**2 + (y_e - y_s)**2)         # Sun-Earth distance
        r_sj = np.sqrt((x_j - x_s)**2 + (y_j - y_s)**2)         # Sun-Jupiter distance
        r_ej = np.sqrt((x_e - x_j)**2 + (y_e - y_j)**2)         # Earth-Jupiter distance
        
        ax_s = (-G_Msun * M_earth * (x_s - x_e) / r_se**3 - G_Msun * M_jupiter * (x_s - x_j) / r_sj**3)   # Total acceleration on Sun
        ay_s = (-G_Msun * M_earth * (y_s - y_e) / r_se**3 - G_Msun * M_jupiter * (y_s - y_j) / r_sj**3)
        
        ax_e = (-G_Msun * M_sun * (x_e - x_s) / r_se**3 - G_Msun * M_jupiter * (x_e - x_j) / r_ej**3)     # Total acceleration on Earth
        ay_e = (-G_Msun * M_sun * (y_e - y_s) / r_se**3 - G_Msun * M_jupiter * (y_e - y_j) / r_ej**3)
        
        ax_j = (-G_Msun * M_sun * (x_j - x_s) / r_sj**3 - G_Msun * M_earth * (x_j - x_e) / r_ej**3)       # Total acceleration on Jupiter
        ay_j = (-G_Msun * M_sun * (y_j - y_s) / r_sj**3 - G_Msun * M_earth * (y_j - y_e) / r_ej**3)
        
        vx_s += ax_s * dt                                       # Update velocities using old positions
        vy_s += ay_s * dt
        vx_e += ax_e * dt
        vy_e += ay_e * dt
        vx_j += ax_j * dt
        vy_j += ay_j * dt
        
        x_s += vx_s * dt                                        # Update positions using new velocities
        y_s += vy_s * dt
        x_e += vx_e * dt
        y_e += vy_e * dt
        x_j += vx_j * dt
        y_j += vy_j * dt
        
        
    
    plt.figure(figsize=(12, 12))
    plt.plot(x_s_history, y_s_history, 'y-', linewidth=1.0, label='Sun')       # Yellow line = Sun
    plt.plot(x_e_history, y_e_history, 'b-', linewidth=0.5, label='Earth')     # Blue line = Earth
    plt.plot(x_j_history, y_j_history, 'r-', linewidth=0.5, label='Jupiter')   # Red line = Jupiter
    plt.plot(x_s_history[0], y_s_history[0], 'yo', markersize=15)              # Starting positions
    plt.plot(x_e_history[0], y_e_history[0], 'bo', markersize=8)
    plt.plot(x_j_history[0], y_j_history[0], 'ro', markersize=10)
    plt.xlabel('x (AU)')
    plt.ylabel('y (AU)')
            
    if mass_multiplier == 1.0:                                                 # Bookkeeping
        title = 'Three-Body Problem: Normal Jupiter Mass'
        filename = 'Problem3_J_mass_1.png'
    elif mass_multiplier == 10.0:
        title = f'Three-Body Problem: Jupiter Mass × {mass_multiplier}'
        filename = 'Problem3_J_mass_10.png'
    elif mass_multiplier == 1000.0:
        title = f'Three-Body Problem: Jupiter Mass × {mass_multiplier}'
        if dt == 0.0001:
            filename = 'Problem3_J_mass_1000_dt_0_0001.png'
        else:
            filename = 'Problem3_J_mass_1000.png'
    else:
        title = f'Three-Body Problem: Jupiter Mass × {mass_multiplier}'
        filename = f'Problem3_J_mass_{mass_multiplier}.png'
    
    if dt != 0.001:
        title += f' (dt = {dt})'
    
    plt.title(title)
    plt.axis('equal')
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.savefig(filename, dpi=150)
    plt.show()
            
    return x_s_history, y_s_history, x_e_history, y_e_history, x_j_history, y_j_history


print("Running three-body simulation: Normal mass")
run_three_body_full(mass_multiplier=1.0, dt=0.001, t_max=40.0)

print("Running full three-body simulation: 10x mass")
run_three_body_full(mass_multiplier=10.0, dt=0.001, t_max=40.0)

print("Running full three-body simulation: 1000x mass")
run_three_body_full(mass_multiplier=1000.0, dt=0.001, t_max=40.0)

print("Running full three-body simulation: 1000x mass with fine timestep")
run_three_body_full(mass_multiplier=1000.0, dt=0.0001, t_max=40.0)