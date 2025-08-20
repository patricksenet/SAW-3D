# Libraries
import math
import time
from scipy.spatial import distance
import numpy as np
import scipy as sci
from scipy import stats

# Calculer le centre géométrique
def calculate_center(x, y, z):
    num_atoms = len(x)
    center_x = sum(x) / num_atoms
    center_y = sum(y) / num_atoms
    center_z = sum(z) / num_atoms
    return center_x, center_y, center_z

atom = "CA  "
# Random numbers on a sphere 
N = 140
N = 62
number = str(N)
# bond length between two nodes
Lb = 3.85
# Cut-off distance for the SAW construction
Rcut = 4.0
#Rcut =0.0 correspondsto a random walk

pi = 4.0 * math.atan(1.0)
anglecritic = 2 * math.asin(Rcut / (2 * Lb))
anglecritic = 360 * anglecritic / 2 / pi

# Thresholds
print("Rcut {:3f}".format(Rcut))
print("Critical minimum angle {:3f}".format(anglecritic))

# Configuration loop
Nconf = 200000
Ntrials = 500
file_name = str(N) + '_' + str(Nconf) + '_'

with open("D_xyz/" + file_name + "chain_SAW.xyz", "w") as fileout_SAW:
    # for each configuration, generate a SAW
    for iconf in range(Nconf):
        bx = []
        by = []
        bz = []
        x = np.zeros(N)
        y = np.zeros(N)
        z = np.zeros(N)
        vat = []  # Initialize vat to store coordinates
        itrial = []
        # Loop on each node
        for i in range(N):
            it=0
            while True:
                # Random angles
                phi = np.random.uniform(0, 1) * (2.0 * pi)
                costheta = 1.0 - 2.0 * np.random.uniform(0, 1)

                # Vectors
                theta = math.acos(costheta)
                x_new = math.cos(phi) * math.sin(theta)
                y_new = math.sin(phi) * math.sin(theta)
                z_new = costheta

                bx.append(x_new)
                by.append(y_new)
                bz.append(z_new)

                # Bond unit vector
                vb = np.array([bx, by, bz])
                vb = vb * Lb  # Scale of the bond vector

                # Previous values
                xold = x
                yold = y
                zold = z

                # Update the Cartesian coordinates
                x = np.cumsum(vb[0])
                y = np.cumsum(vb[1])
                z = np.cumsum(vb[2])

                # Store the coordinates up to i
                vat = [[x[k], y[k], z[k]] for k in range(i+1)]

                # Compute the distance matrix
                Y = distance.cdist(vat, vat, 'euclidean')
                Y = np.array(Y)

                # Create a mask to exclude diagonals and neighbors (i, i+1), (i, i-1)
                masque_exclusion = np.eye(Y.shape[0], dtype=bool) | np.eye(Y.shape[0], k=1, dtype=bool) | np.eye(Y.shape[0], k=-1, dtype=bool)

                # Apply the mask by setting excluded values to np.inf
                Y[masque_exclusion] = np.inf

                # Find the minimum value after exclusion
                indices_min = np.unravel_index(np.argmin(Y), Y.shape)
                testmin = Y[indices_min]

                # Test if the chain is a SAW as defined by Rcut
                if testmin >= Rcut or it==Ntrials:
                    break

                # If collision detected, revert the last bond and retry
                bx.pop()
                by.pop()
                bz.pop()
                x = xold
                y = yold
                z = zold
                # number of trials for one vector
                it += 1
            itrial.append(it)
        # Exclude an incomplete frame due to too much failures (max of trials reached)
        # maximum = maximum number of failures
        if len(itrial) == 0:
          maximum=0
        else:
          maximum=max(itrial)
#        print('All Frame',iconf,maximum)
        if maximum == Ntrials:
           print(itrial)
           print(iconf)
        if maximum != Ntrials:
#         print('Stored Frame',iconf,maximum)
        # calcul du centre géométrique
        # de la frame
         center_x, center_y, center_z = calculate_center(x, y, z)
        # Write the chain to the output file
         fileout_SAW.write("{} \n".format(number))
         fileout_SAW.write("Chain SAW {:d} \n".format(iconf))
         for i in range(N):
        #    fileout_SAW.write("{:<4s} {:6.3f} {:6.3f} {:6.3f}\n".format(atom, x[i], y[i], z[i]))
             adjusted_x = x[i] - center_x
             adjusted_y = y[i] - center_y
             adjusted_z = z[i] - center_z
             fileout_SAW.write("{:<4s} {:6.3f} {:6.3f} {:6.3f}\n".format(atom, adjusted_x, adjusted_y, adjusted_z))

print("fin")
