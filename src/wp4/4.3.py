import math

axial_comp = 0
transvers_comp = 0

def compute_Pu_Pbru_Ptu(k_t, k_bru, k_tu, ult_tens_str, A_t, A_br):
    Pu = k_t * ult_tens_str * A_t
    Pbru = k_bru * ult_tens_str * A_br
    Ptu = k_tu * ult_tens_str * A_br

    return Pu, Pbru, Ptu

def compute_Ra_Rtr(axial_comp, transverse_comp, k_t, k_bru, k_tu, ult_tens, A_t, A_br):
    """
    returns R_a, R_tr, and Margin of Safety
    """

    P_u, P_bru, P_tu = compute_Pu_Pbru_Ptu(k_t, k_bru, k_tu, ult_tens, A_t, A_br)

    Ra = axial_comp / min(P_u, P_bru)
    Rtr = transverse_comp / P_tu
    margin_of_safety = 1 / (Ra**1.6 + Rtr**1.6)**0.625 -1

    with open("./4_3_output.txt", "w") as f:
        f.write("GIVEN\n")
        f.write(f"Force, axial: {axial_comp} / transv.: {transverse_comp}\n")
        f.write(f"Material ultimate tensile stress: {ult_tens}\n")
        f.write(f"Area, net tension: {A_t} \n shear-bearing: {A_br}\n")
        f.write(f"K_t: {k_t} / K_bru: {k_bru}\n\n")

        f.write("COMPUTED\n")
        f.write(f"P_u: {P_u}\n")
        f.write(f"P_bru: {P_bru}\n")
        f.write(f"P_tu: {P_tu}\n")
        f.write(f"R_a: {Ra}\n")
        f.write(f"R_tr: {Rtr}\n")
        f.write(f"M.S.: {margin_of_safety}\n")

        return Ra, Rtr, margin_of_safety
        

if __name__ == "__main__":

    choice = dict()
    choice_keys = ['axial_comp', 'transv_comp', 'diam', 'width', 'thickness', 'e', 'ult_stress']

    with open("./input_4.3.txt", "r") as f:
        lines = f.readlines()
        for i, val in enumerate(lines):
            choice[choice_keys[i]] = float(val)

    print(f"W/D: {choice['width']/choice['diam']}")
    print(f"e/D: {choice['e']/choice['diam']}")
    print(f"D/t: {choice['diam']/choice['thickness']}")

    A_t = (choice['width']-choice['diam']) * choice['thickness']

    A1 = (choice['width']/2 - (choice['diam']/2) * math.sqrt(2)/2)*choice['thickness']
    A2 = (choice['width']/2 - choice['diam']/2) * choice['thickness']
    A_av = 6/(4/A1 + 2/A2)
    A_br = choice['diam'] * choice['thickness']

    print(f"A_av/A_br: {A_av/A_br}")

    k_t = float(input("k_t: "))
    k_bru = float(input("k_bru: "))
    k_tu = float(input("k_tu: "))

    compute_Ra_Rtr(choice['axial_comp'], choice['transv_comp'], k_t, k_bru, k_tu, choice['ult_stress'], A_t, A_br)


    