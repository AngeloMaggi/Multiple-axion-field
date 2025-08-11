from scipy import interpolate
import numpy as np
import matplotlib.pyplot as plt
import math
from scipy.integrate import odeint
from scipy.optimize import root
import timeit

#import my class
from Constants import *
from parameters import *
from Integration_func import *
from Hubble import *



#redefining mass and decay constant dimensionless
mH_d = mH*t_0
mL_d = mL*t_0
fH_d = fH*t_0
fL_d = fL*t_0




time_new = np.logspace(np.log10(time_dimensionless[6500]),np.log10(time_dimensionless[7800]),30000)


#calling numerical integration
phi= odeint(integrate,InitialCond,time_new,args=(mH_d,mL_d,fH_d,fL_d))



a_file = open("NumSolution.txt", "w")

np.savetxt(a_file, np.transpose([phi[:,0]/t_0*fH,phi[:,1]/t_0*fL,phi[:,2]/t_0*fH,phi[:,3]/t_0*fL,time_new]))
a_file.close()
#%%

plt.plot(time_new,phi[:,1])
plt.plot(time_new,phi[:,0])
plt.xscale("log")
plt.show()