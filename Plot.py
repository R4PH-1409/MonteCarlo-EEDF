import numpy as np
import matplotlib.pyplot as plt

# My MC
mc     = np.loadtxt("C:/Users/rafae/OneDrive/Desktop/MEFT/1st Year/AdvncPhysics/Physics/eedf.txt", comments="#")
eps_mc = mc[:, 0]
f_mc   = mc[:, 1]

# LoKI-MC
loki     = np.loadtxt("C:/Users/rafae/Downloads/LoKI-MC_v1_release/LoKI-MC_release_v1/Code/Output/swarm_CO2/reducedElecField_100/eedf.txt", skiprows=1)
eps_loki = loki[:, 0]
f_loki   = loki[:, 1] * np.sqrt(loki[:, 0])  # convert eV^(-3/2) to eV^(-1)

# Plot
plt.figure()
plt.plot(eps_mc,   f_mc,   label="My MC")
plt.plot(eps_loki, f_loki, label="LoKI-MC", linestyle="--")
plt.xlabel("Energy (eV)")
plt.ylabel("f(ε) (eV^{-3/2})")
plt.title("EEDF - CO2, 100 Td")
plt.yscale("log")
plt.legend()
plt.grid(True)
plt.savefig("eedf_comparison.png")
plt.show()