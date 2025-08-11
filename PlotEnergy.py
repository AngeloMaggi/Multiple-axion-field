import scipy
import numpy as np
import matplotlib.pyplot as plt
import math
from parameters import *
from EnergyDensity import *
#########################################################################################################################################################
#import font for plots



from matplotlib import rcParams
rc = rcParams # Font structure is called rc now
rc['text.usetex'] = True # Tex fonts
rc['font.family'] = 'serif'
rc['font.serif'].insert(0,'cm') # Default font is computer modern for latex


#########################################################################################################################################################
#import colors for plots


Blue_light= '#2e86ab'
Purple ='#a23b72'
Orange ='#f18f01'
Sinopia='#c73e1d'
Blue_dark ='#141b41'


#########################################################################################################################################################
#PLOT

#Energy density in the phi1,phi2 basis for Numerical and Analytical case.


fig = plt.figure(figsize = (5, 7))
ax = fig.add_subplot(2, 1, 2)

ax.plot(time,rho_N,color="Purple",label="Numerical")
ax.plot(timenew,rho_A,color="Orange",label="Analytical")
ax.set_xlabel(r"$t/t_0$",size=15)
ax.set_ylabel(r"$\rho$ $[eV^4]$ ",size=15)
ax.set_yscale("log")
ax.set_xscale('log')
#ax.set_xlim(10**t_min,10**t_max)
#ax.set_ylim(5.0*10**26,2.8*10**27)
ax.legend()
fig.savefig('Plot/Energy_density_FULL.png', dpi=300, bbox_inches='tight')
 


file1 = open("EnergyinterBasisNumerical.txt", "w")

#Save to file all in eV, expept for time which is dimensionless

np.savetxt(file1, np.transpose([time,rho_N]))
file1.close()



#file2 = open("EnergyinterBasisAnalytic.txt", "w")

#Save to file all in eV, expept for time which is dimensionless

#np.savetxt(file2, np.transpose([timenew,rho_A]))
#file2.close()

#########################################################################################################################################################
#PLOT

#Energy density in the mass basis compared to phi1,phi2 basis (only late time)

x3= np.arange(1.3e9, 1.7e9, 0.1e9)

fig2 = plt.figure(figsize = (5, 7))
ax2 = fig2.add_subplot(2, 1, 2)
     
#ax2.set_title(r"$\phi_2$, fit vs numerical ")
#ax2.plot(time,rho_mass_N_num,color="Orange", label =r"$\nu$")
ax2.plot(time,rho_mass_N_approx,color="k", label =r"$\nu$")

#ax2.plot(time,rho_N, color="Purple",label =r"$\phi$")

ax2.set_xlabel(r"$t/t_0$",size=15)
ax2.set_ylabel(r"$ \rho$ $[eV^4]$ ",size=15)
ax2.set_xscale('log')
ax2.set_yscale('log')
#ax2.set_xlim(1.28e9,1.74e9,auto=bool())
#ax2.set_ylim(0.1*10**24,2.0*10**28)
ax2.set_xticks(x3)
ax2.legend(loc=3)

#fig2.savefig('Plot/Energy_density_mass.png', dpi=300, bbox_inches='tight')
 
file3 = open("EnergyMassBasis.txt", "w")

#Save to file all in eV, expept for time which is dimensionless

np.savetxt(file3,np.transpose([time,rho_mass_N_approx,rho_N]))
file3.close()
