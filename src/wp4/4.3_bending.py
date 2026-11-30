import numpy as np
import matplotlib.pyplot as plt

L = 0.03
t = 0.004
d = 0.006
Fx = 265.753
Fz = 752.967
yield_stress = 430000000/1.5

w = np.linspace(d+0.01, 0.08, 10)

def calc_max_stress(w):
    Mx = Fz * L
    Mz = -Fx * L

    Izz = 1/12*w*t**3
    Ixx = 1/12*t*w**3
    print(f"Ixx: {Ixx}, Izz: {Izz}")
    points = [[-t/2, w/2], [t/2, w/2], [t/2, -w/2], [-t/2, -w/2]]

    stress_y = 0

    for pt in points:
        stress_y = max(abs(stress_y), abs((Mx*Izz*pt[1]-Mz*Ixx*pt[0])/(Ixx*Izz)))

    return stress_y

stresses = [calc_max_stress(val) for val in w]
print(calc_max_stress(0.036))

plt.axhline(y=yield_stress, color="r", linestyle="--")

plt.plot(w, stresses)
plt.show()
