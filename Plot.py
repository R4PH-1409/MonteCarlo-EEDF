# -*- coding: utf-8 -*-
"""
Created on Tue Mar 24 01:19:02 2026

@author: rafae
"""

import numpy as np
import matplotlib.pyplot as plt

data = np.loadtxt("C:/Users/rafae/OneDrive/Desktop/MEFT/1st Year/AdvncPhysics/Physics/eedf.txt", comments="#")
eps  = data[:, 0]
f    = data[:, 1]

plt.figure()
plt.plot(eps, f)
plt.xlabel("Energy (eV)")
plt.ylabel("f(ε) (eV⁻¹)")
plt.title("EEDF - CO2, 100 Td")
plt.yscale("log")  # log scale é standard para EEDF
plt.grid(True)
plt.savefig("eedf.png")
plt.show()