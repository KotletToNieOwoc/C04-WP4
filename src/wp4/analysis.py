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
F_x = 266
F_y = 753
F_z = 266
M_z = -6.153e-3

# Backup plate fastener hole diameter [m]
D_2 = 0.00545454

# Backup plate thickness [m]
t_2 = 0

# Fastener diameters [m]
D_fo = 0.008141
D_fi = 0.005472

# Wall thickness [m]
t_3 = 0


# Number of fasteners (calculated automatically)
n_f = len(fastener_areas)
# Bearing strength of backup plate
bearing_strength_backup = 1.4*503000000
# Yield stress of backup plate
yield_stress_backup = 503000000
# Bearing strength of backup vechicle
bearing_strength_vehicle = 1.4*503000000
# Yield stress of sc wall
yield_stress_wall = 503000000


safety_factor = 1.5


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


# 4.9 - Calculate shear stress due to pull forces
def calc_pull_through_stress(F_pull_f, D_fi, D_fo, t):
    #A_contact = (math.pi / 4) * ( (D_fo ** 2) - (D_fi ** 2) )
    #normal_stress = F_f / contact_area
    A_shear = math.pi * D_fi * t
    A_contact = (math.pi / 4) * (D_fo**2 - D_fi**2)
    tau = F_pull_f / A_shear
    sigma = F_pull_f / A_contact

    return tau, sigma


# 4.9 - Von Mises criterion check
def check_von_mises(tau, sigma, sigma_yield):
    Y = np.sqrt(np.square(sigma) + 3 * (tau**2))
    return Y, Y <= sigma_yield







# ----- Analysis program -----
def analyse_failures():
    x_cg, z_cg = calc_cg()
    M_y = calc_M_y(x_cg=x_cg, z_cg=z_cg)
    F_plane_f = calc_in_plane_forces(M_y, x_cg, z_cg)
    s_bear_backup = calc_bearing_stress(F_plane_f, D_2, t_2)
    s_bear_vehicle = calc_bearing_stress(F_plane_f, D_2, t_3)
    F_pull_f = calc_out_plane_forces(M_z, x_cg)
    s_shear_backup, s_normal_backup = calc_pull_through_stress(F_pull_f, D_fi, D_fo, t_2)
    s_shear_vehicle, s_normal_vehicle = calc_pull_through_stress(F_pull_f, D_fi, D_fo, t_3)

    backup_bearing_pass = check_bearing(s_bear_backup, bearing_strength_backup / safety_factor)
    backup_pull_pass = check_von_mises(s_shear_backup, s_normal_backup, yield_stress_backup / safety_factor)[1]

    wall_bearing_pass = check_bearing(s_bear_vehicle, bearing_strength_vehicle / safety_factor)
    wall_pull_pass = check_von_mises(s_shear_vehicle, s_normal_vehicle, yield_stress_wall/ safety_factor)[1]

    return backup_bearing_pass, backup_pull_pass, wall_bearing_pass, wall_pull_pass

# Optimization of thickness
t_step = 0.0000001

np.set_printoptions(precision=2)
print("\n")

run = True
while run:
    b_bear, b_pull, w_bear, w_pull = analyse_failures()

    if not (all(b_bear) and all(b_pull)):
        t_2 += t_step

    if not (all(w_bear) and all(w_pull)):
        t_3 += t_step

    if all((all(b_bear), all(b_pull), all(w_bear), all(w_pull))):
        run = False


print('\n----------------------- Analysis results -----------------------\n')
print("backup thickness = ",t_2)
print("wall thickness = ", t_3)
# print('Bearing stresses (on backup wall):\n', s_bear_backup)
# print('Bearing strength check: ', check_bearing(s_bear_backup, bearing_strength_backup))
# print('Pull through shear stresses (on backup wall):\n', s_shear_backup)
# print('Von Mises: ', check_von_mises(s_shear_backup, s_normal_backup, yield_stress_backup))
# print('\n')
# print('Bearing stresses (on vehicle wall):\n', s_bear_vehicle)
# print('Bearing strength check: ', check_bearing(s_bear_vehicle, bearing_strength_vehicle))
# print('Pull through shear stresses (on vehicle wall):\n', s_shear_vehicle)
# print('Von Mises: ', check_von_mises(s_shear_vehicle, s_normal_vehicle, yield_stress_wall))
print('\n----------------------------------------------------------------')