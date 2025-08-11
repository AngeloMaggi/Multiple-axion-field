import numpy as np
from scipy.optimize import root
from Constants import *
from parameters import *
#from Integration_func import C1,C2
from scipy import interpolate
import scipy
import numpy as np
import matplotlib.pyplot as plt
import math


Time, Temp, gstar= np.loadtxt("TimeTemp.txt", delimiter=' ', unpack=True)


gstar_interp=interpolate.interp1d(Temp,gstar, kind="cubic")



#hubble function generic
def hubble(T):
   return np.sqrt(np.pi**2* gstar_interp(T)/(90*Mpl**2))*(T)**2


def ScalarF(T):
    return 3*hubble(T)- mH


T_osc= root(ScalarF,10**5).x[0]




T_0 = T_osc*10**3

t_0= np.sqrt(90/(np.pi**2*gstar_interp(T_0)*T_0**4))*Mpl/2 #t_0 in eV^-1


#Redefinition of Time and Temperature array in order to get dimensionless parameters


time_dimensionless = Time/t_0
Temp_dimensionless = Temp*t_0

#Interpolating gstar with dimensionless temperature
gstar_dimensionless = interpolate.interp1d(Temp_dimensionless,gstar, kind="linear")



def Hubble_dimensionless(T):
    return np.sqrt(np.pi**2* gstar_dimensionless(T)/(90*Mpl**2))*(T)**2


Hubble_interp = interpolate.interp1d(time_dimensionless,Hubble_dimensionless(Temp_dimensionless), kind="cubic")

plt.loglog(Temp,hubble(Temp))

plt.show()