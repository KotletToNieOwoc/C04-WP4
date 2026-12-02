import numpy as np
import math

# ----- Inputs -----

# Position of each fastener with respect to origin at centroid of backup plate [m]
fastener_pos = np.array([[-0.02171425, 0.00428575], # x, z
                            [-0.02171425, -0.00428575],
                            [0.02171425, 0.00428575],
                            [0.02171425, -0.00428575]])

# Area of each fastener [m^2]
fastener_areas = np.array([1.44256E-05, 
                           1.44256E-05, 
                           1.44256E-05,
                           1.44256E-05])

# Applied forces [N]
# F_x = 5.594 * 10 ^(-3)
# F_y = 7.271 * 10 ^(-3)
# F_z = -1.9934
# LAUNCH FOCES------
F_x = 266
F_z = 753
F_y = 266
M_z = -6.153e-3

# Backup plate fastener hole diameter [m]
D_2 = 0.005454546
e_1 = 1.5*D_2

# Backup plate thickness [m]
t_2 = 0.5

# Fastener diameters [m]
D_fo = 0.008141
D_fi = 0.005427

# Wall thickness [m]
t_3 = 0.3


# Number of fasteners (calculated automatically)
n_f = len(fastener_areas)
# Bearing strength of backup plate
bearing_strength_backup = 100
# Yield stress of backup plate
yield_stress_backup = 100
# Bearing strength of backup vechicle
bearing_strength_vehicle = 100
# Yield stress of sc wall
yield_stress_wall = 100


# ----- Analysis calculation functions -----

# ----- Bearing check -----
# 4.5 - Calculate fastener cg
def calc_cg():
    x_cg = np.sum(np.multiply(fastener_areas, fastener_pos[:,0])) / np.sum(fastener_areas)
    z_cg = np.sum(np.multiply(fastener_areas, fastener_pos[:,1])) / np.sum(fastener_areas)

    print("CG position of the fasteners is ", x_cg, z_cg)

    return (x_cg, z_cg)


# 4.6 - Calculate resultant moment when force vector on backup plate centroid is moved to fastener cg
def calc_M_y(x_cg, z_cg):
    M_y = -(F_x * z_cg) + (F_z * x_cg)

    print("M_y is ", M_y, "Nm")
    return M_y


# 4.6 - Find forces on fasteners from net forces and moment
def calc_in_plane_forces(M_y, x_cg, z_cg):
    # Force from in-plane applied forces
    F_fx = F_x / n_f # incorrect if different areas of fasteners
    F_fz = F_z / n_f

    # Force from moment M_y
    cg_pos = np.array([x_cg, z_cg])
    pos = fastener_pos - cg_pos
    moment_arm = np.linalg.norm(pos, axis=1)
    F_M_magnitude = M_y * ((fastener_areas * moment_arm) / np.sum(fastener_areas * np.square(moment_arm)))
    F_M_unit_vector = np.flip(pos / moment_arm[:, np.newaxis], 1)
    F_M_unit_vector[:, 1] *= -1

    # Combine magnitude and direction of the force vector
    F_M = F_M_magnitude[:, np.newaxis] * F_M_unit_vector

    # Add up the forces
    F_f_tot = F_M.copy()
    F_f_tot[:,0] += F_fx
    F_f_tot[:,1] += F_fz

    for i, F in enumerate(F_f_tot):
            print(f'Fastener {i}: F_in_plane = {np.linalg.norm(F_f_tot[i]):.2f} N')
    print('\n')
    
    return F_f_tot


# 4.7 - Calculate bearing stress
def calc_bearing_stress(F_f, D, t):
    return np.linalg.norm(F_f, axis=1) / (D * t)


# 4.7 - Bearing strength check
def check_bearing(s_bear, bearing_strength):
    return s_bear <= bearing_strength



# ----- Pull through check -----
# 4.8 - Calculate forces on fasteners from net forces and moment
def calc_out_plane_forces(M_z,x_cg):
    F_fy = F_y / n_f # incorrect with different fastener areas
    x_delta_pos = fastener_pos[:,0] - x_cg
    F_M_z = ((M_z * fastener_areas * x_delta_pos) / np.sum(fastener_areas * np.square(x_delta_pos)))
    F_f_tot = F_fy + F_M_z

    in_tension = F_f_tot > 0
    F_tension = np.where(in_tension, F_f_tot, 0.0)

    for i, F in enumerate(F_f_tot):
        print(f'Fastener {i}: F_y = {F:.2f} N, {'tension' if in_tension[i] else 'compression (no pull-through)'}')

    return F_tension


# 4.9 - Von Mises criterion check
D_shear_backup = 0.00425
D_shear_wall = 0.00425

# Use the factor of safety required by your project.
# 1.0 means checking directly against yield stress.
FS_pull_through = 1.0

def calc_min_pull_through_thickness_backup(
        F_pull_f, D_shear_backup, D_fi, D_fo, yield_stress_backup, FS_pull_through):

    # Annular contact area [m^2]
    A_contact = (math.pi / 4) * (D_fo**2 - D_fi**2)

    # Normal stress on the outer surface [Pa]
    sigma_normal = np.abs(F_pull_f) / A_contact

    # Allowable equivalent stress [Pa]
    sigma_allow = yield_stress_backup / FS_pull_through

    # Von Mises criterion(after rearranging it):
    tau_2 = np.sqrt((sigma_allow**2 - sigma_normal**2)/3)

    if np.any(tau_2 <= 0):
        raise ValueError(
            "Normal stress alone reaches or exceeds the allowable stress. "
            "Increasing thickness cannot satisfy this check."
        )

    # Solve for thickness using(it has been rearranged for t):
    # tau = F_pull_f / (pi * D_shear * t)
    t_2_min = (
        np.sqrt(3) * np.abs(F_pull_f)
        / (math.pi * D_shear_backup * np.sqrt(tau_2))
    )

    # The plate must satisfy the most heavily loaded fastener
    return np.max(t_2_min), tau_2

def calc_min_pull_through_thickness_wall(
        F_pull_f, D_shear_wall, D_fi, D_fo, yield_stress_wall, FS_pull_through):

    # Annular contact area [m^2]
    A_contact = (math.pi / 4) * (D_fo**2 - D_fi**2)

    # Normal stress on the outer surface [Pa]
    sigma_normal = np.abs(F_pull_f) / A_contact

    # Allowable equivalent stress [Pa]
    sigma_allow = yield_stress_wall / FS_pull_through

    # Von Mises criterion(after rearranging it):
    tau_3 = np.sqrt((sigma_allow**2 - sigma_normal**2)/3)

    if np.any(tau_3 <= 0):
        raise ValueError(
            "Normal stress alone reaches or exceeds the allowable stress. "
            "Increasing thickness cannot satisfy this check."
        )

    # Solve for thickness using(it has been rearranged for t):
    # tau = F_pull_f / (pi * D_shear * t)
    t_3_min = (
        np.sqrt(3) * np.abs(F_pull_f)
        / (math.pi * D_shear_backup * np.sqrt(tau_3))
    )

    # The plate must satisfy the most heavily loaded fastener
    return np.max(t_3_min), tau_3









# ----- Analysis program -----
np.set_printoptions(precision=2)
print("\n")
x_cg, z_cg = calc_cg()
M_y = calc_M_y(x_cg=x_cg, z_cg=z_cg)
F_plane_f = calc_in_plane_forces(M_y, x_cg, z_cg)
s_bear_backup = calc_bearing_stress(F_plane_f, D_2, t_2)
s_bear_vehicle = calc_bearing_stress(F_plane_f, D_2, t_3)
F_pull_f = calc_out_plane_forces(M_z, x_cg)
t2_min, tau_2 = calc_min_pull_through_thickness_backup(
    F_pull_f, D_shear_backup, D_fi, D_fo,
    yield_stress_backup, FS_pull_through
)

t3_min, tau_3 = calc_min_pull_through_thickness_wall(
    F_pull_f, D_shear_wall, D_fi, D_fo,
    yield_stress_wall, FS_pull_through
)




print('\n----------------------- Analysis results -----------------------\n')
print('Bearing stresses (on backup wall):\n', s_bear_backup)
print('Bearing strength check: ', check_bearing(s_bear_backup, bearing_strength_backup))
print(f"ultimate load: {F_plane_f}")
print('Pull through shear stresses (on backup wall):\n', tau_2)
print('The backup plate thickness dimension is:\n', t2_min)
print('\n')
print('Bearing stresses (on vehicle wall):\n', s_bear_vehicle)
print('Bearing strength check: ', check_bearing(s_bear_vehicle, bearing_strength_vehicle))
print('The wall plate thickness dimension is:\n', t3_min)
print('\n----------------------------------------------------------------')