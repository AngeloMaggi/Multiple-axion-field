import scipy
from scipy import interpolate
import numpy as np
import matplotlib.pyplot as plt
import math
from scipy.integrate import odeint
from scipy.integrate import RK45
import pylab as pl
import timeit

from parameters import *
from Fitting import *
from MassBasis import *
from Hubble import *
#from RelicDensity import *






#########################################################################################################################################################

#loading numerical solution

file= np.loadtxt("NumSolution.txt", delimiter=' ', unpack=True) 

phiH= file[0]
phiL= file[1]
dphiH= file[2]
dphiL = file[3]
time= file[4]


mH_d = mH*t_0
mL_d = mL*t_0
fH_d = fH*t_0
fL_d = fL*t_0

fH=float(fH)
fL=float(fL)


#########################################################################################################################################################


def potential(phiH,phiL):
    return mH**2 *fH**2*(1-np.cos(phiH+ phiL)) + mL**2* fL**2*(1-np.cos(phiL))



#########################################################################################################################################################
#Energy density from numerical solution phi1,phi2 basis
#the multiplication in the potential is because in the N-integration I put a dimensionless phi/f 

rho_N =  0.5*dphiH**2 + 0.5*dphiL**2 + potential(phiH*t_0/fH,phiL*t_0/fL)

kin_N=  0.5*dphiH**2 + 0.5*dphiL**2
pot_N = potential(phiH*t_0/fH,phiL*t_0/fL)


#########################################################################################################################################################
#Energy density from analytical solution phi1,phi2 basis
#the multiplication in the potential is because in the N-integration I put a dimensionless phi/f    


rho_A =  0.5*dphiH_A(timenew)**2 + 0.5*dphiL_A(timenew)**2 + potential(phiAnalyticH*t_0/fH,phiAnalyticL*t_0/fL) 




#########################################################################################################################################################

#Energy density mass basis using the Numerical solution. rho = 1/2 dv^2/dt + 1/2 m^2v^2



rho_md = 0.5*dnuH(dphiH,dphiL)**2 + 0.5*dnuL(dphiH,dphiL)**2 + mH**2*nuH(phiH/fH_d,phiL/fL_d)**2 +  mL**2*nuL(phiH/fH_d,phiL/fL_d)**2

rho1_m = 0.5*dnuH(dphiH,dphiL)**2 + mH**2*nuH(phiH,phiL)**2

rho2_m =  0.5*dnuL(dphiH,dphiL)**2 +mL**2*nuL(phiH,phiL)**2




rho_mass_N_num=rho1_m +rho2_m 

############################################
#Energy density mass basis in the approx case m^2 phi^2

print(mH,fH,t_0)

def VD(phiH,phiL,mH,fH,mL,fL):
    return mH**2.*fH**2.*(1.-np.cos(phiH/fH+phiL/fL))+mL**2.*fL**2.*(1.-np.cos(phiL/fL))

phiHD = t_0*phiH # make phi have units eV, it had eV2 before
phiLD = t_0*phiL

rho_D = 0.5*dphiH**2 + 0.5*dphiL**2+VD(phiHD,phiLD,mH,fH,mL,fL)

nuHD=cos*(phiHD-2.*np.pi*fH)+sin*phiLD
nuLD=cos*phiLD-sin*(phiHD-2.*np.pi*fH)
dnuHD=cos*dphiH+sin*dphiL
dnuLD=cos*dphiL-sin*dphiH


rho_m_approx = 0.5*dnuHD**2.+ 0.5*dnuLD**2.+0.5*mH**2.*nuHD**2.+0.5*mL**2.*nuLD**2.

rho1_m =0.5*dnuHD**2.+0.5*mH**2.*nuHD**2.
rho2_m =0.5*dnuLD**2.+0.5*mL**2.*nuLD**2.

rho_mass_N_approx=rho1_m +rho2_m 


############################################
#Energy density using the same implementation of phi used in the full potential  phi * t_0/f



Kin_m =  fH**2*0.5*dnuH(dphiH/fH*t_0,dphiL/fL*t_0)**2/t_0**2 +  fL**2* 0.5*dnuL(dphiH/fH*t_0,dphiL/fL*t_0)**2/t_0**2

pot_m= fH**2*mH**2*nuH(phiH*t_0/fH,phiL*t_0/fL)**2/t_0**2 + fL**2*mL**2*nuL(phiH*t_0/fH,phiL*t_0/fL)**2/t_0**2




#########################################################################################################################################################
#Conserved quantiy check. n/s in mass and interaction basis



Time, Temp, gstar = np.loadtxt("TimeTemp.txt", delimiter=' ', unpack=True) # in the following order [time_eV,Temp_eV,gstar]


Temp_t= interpolate.interp1d(Time,Temp, kind="cubic")


gstar_t= interpolate.interp1d(Time,gstar, kind="cubic")


s= 2*np.pi/45 * gstar_t(time)*Temp_t(time)**3 



fig = plt.figure(figsize = (5, 7))
ax = fig.add_subplot(2, 1, 2)

ax.plot(time,kin_N,color="Purple",label="Kinetic")
ax.plot(time,pot_N,color="Orange",label="Potential")
ax.set_xlabel(r"$t/t_0$",size=15)
ax.set_ylabel(r"$\rho$ $[eV^4]$ ",size=15)
ax.set_yscale("log")
ax.set_xscale('log')
#ax.set_xlim(10**t_min,10**t_max)
#ax.set_ylim(5.0*10**26,2.8*10**27)
ax.legend()


fig.savefig('Kin_vs_Pot.png', dpi=300, bbox_inches='tight')

