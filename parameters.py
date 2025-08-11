import numpy as np


#mass axions
mH=2.5 *10**(-6)  #eV
mL=0.1 *mH  #eV

#decay constants
fH=(10**11)*10**9 #eV
fL= fH*20 #eV

#charge matrix
Q = np.array([[1,1],[0,1]])

#intial condition normalized by the decay constant
InitialCond = [0.4*np.pi,0.8*np.pi,0,0]