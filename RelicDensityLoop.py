import scipy
import numpy as np
import matplotlib.pyplot as plt
import math


from parameters import *
from Constants import *
from MassBasis import *
from Hubble import gstar_interp
from Fitting import *
from EnergyDensity import *




from matplotlib.ticker import (MultipleLocator,
                               FormatStrFormatter,
                               AutoMinorLocator)


import matplotlib
#matplotlib.rcParams['mathtext.fontset'] = 'stix'
#matplotlib.rcParams['text.usetex'] = True
matplotlib.rcParams['font.family'] = 'serif'
matplotlib.rcParams['font.serif'].insert(0,'cm') 
matplotlib.pyplot.title(r'ABC123 vs $\mathrm{ABC123}^{123}$')




#########################################################################################################################################################

#loading numerical solution

file= np.loadtxt("NumSolution.txt", delimiter=' ', unpack=True) #return all dimensionless
phiH= file[0]
phiL= file[1]
dphiH= file[2]
dphiL = file[3]
time= file[4]





file2= np.loadtxt("TimeTemp.txt", delimiter=' ', unpack=True) #return Temp in GeV and gstar

time_full= file2[0]
Temp= file2[1]



#########################################################################################################################################################




T_t = interpolate.interp1d(time_full,Temp, kind="cubic")




#########################################################################################################################################################
n=7

mHH=mH
mLL=mL

rho1_today= np.empty(n)
rho2_today= np.empty(n)
mH = np.linspace(mHH,10*n*mHH,n)
mL = np.linspace(mLL,10*n*mLL,n)


print(mH)

rho_dm= 3*MH**2*Mpl**2*0.12 #eV^4
    
    
    
T_today = 1e-4 #eV
    
T_final = T_t(time[-1])
#T_final =1e8
gstar_f = gstar_interp(T_final)
gstar_today = 3.36
    
for i in range(n):
   
    #  print(mH,mL,i)
            
    
    rho1= rho_mass1(dphiH,dphiL,phiH/fH,phiL/fL,mH[i])
    rho2= rho_mass2(dphiH,dphiL,phiH/fH,phiL/fL,mL[i])
   
   
    
    rho1_today[i]=rho1[-1]*gstar_today*T_today**3./(gstar_f*T_final**3.)
    
    rho2_today[i]= rho2[-1]*(gstar_today*T_today**3.0)/(gstar_f*T_final**3.0)
    
    H_DM = rho1_today[i]  /( 3.*MH**2.*Mpl**2.)
    
    L_DM = rho2_today[i] /( 3.*MH**2.*Mpl**2.)
    
                
    print(r"\Omega_H=",H_DM ,r"\Omega_L=",L_DM)



#########################################################################################################################################################

#Coupling constants


alpha=1/137


gH= alpha/(2*np.pi*fH) #coupling constant phi1
gL= alpha/(2*np.pi*fL) #coupling constant phi2





t_today_eV=13.8*10**9*365*24*60*60/6.582119*10**16 #time today eV^-1

t_today = t_today_eV/(t_0)  #dimensionlesstime

t_final= time[-1] #latest time in the evolution (no time today)



p=-3/4



g1= gH*np.cos(eta) - gL*np.sin(eta)  #expect, needs to be put into GH_exp

g2= gL*np.cos(eta) + gH*np.sin(eta)  #expect, needs to be put into GL_exp


GH_exp=  (g1*np.sqrt(2*rho1_today)/mH)*mH/np.sqrt(rho_dm)

GL_exp= (g2*np.sqrt(2*rho2_today)/mL)*mL/np.sqrt(rho_dm)



GH_get=(gH*A + gL* B)*t_final**p  * mH/np.sqrt(rho_dm)*(gstar_today*T_today**3./(gstar_f*T_final**3.))**(1./2.)


GL_get= gH*D*t_final**p * mL/np.sqrt(rho_dm)*(gstar_today*T_today**3./(gstar_f*T_final**3.))**(1./2.)



print("\n",GH_exp/GH_get,GL_exp/GL_get)



#########################################################################################################################################################
#Plot of (g,m)



fig55 = plt.figure(figsize = (5, 7))
ax55 = fig55.add_subplot(2, 1, 2)


#ax4.set_titlele("Phase space $$")
ax55.plot(mH,np.abs(GH_exp*10**9),'o',label=r"$g_H^{exp}$")
ax55.plot(mL,np.abs(GL_exp*10**9),'o',label=r"$g_L^{exp}$")
ax55.plot(mH,np.abs(GH_get*10**9),'o',label=r"$g_H^{get}$")
ax55.plot(mL,np.abs(GL_get*10**9),'o',label=r"$g_L^{get}$")
ax55.set_xlabel(r"$m [eV]$",size=15)
ax55.set_ylabel(r"$g $ $[GeV^{-1}]$ ",size=15)
ax55.set_yscale("log")
#ax4.set_xscale('log')
#ax44.set_xlim(10**t_min,10**t_max)
#ax4.set_ylim(-0.00001,0.00002)
ax55.legend(loc=9)
#fig55.savefig('Plot/gvsm.png', dpi=300, bbox_inches='tight')


#########################################################################################################################################################
# Random Crap



GH_rot= (gH*np.cos(eta) - gL*np.sin(eta) )*np.sqrt(2*rho1_today)/mH #expect, needs to be put into GH_exp

GL_rot= (gL*np.cos(eta) + gH*np.sin(eta))*np.sqrt(2*rho1_today)/mL  #expect, needs to be put into GL_exp

GH=(gH*A + gL* B)*t_final**p 

GL= gH*D*t_final**p 


#print(GH_rot, GL_rot, GH,GL)



rho1_mean=np.mean(rho1[28000:-1])

g1= gH*np.cos(eta)   #expect, needs to be put into GH_exp

g2= gL*np.cos(eta) + gH*np.sin(eta)  #expect, needs to be put into GL_exp


GH_exp=  gH*np.cos(eta)   *    np.sqrt(2*rho1[-1])/mH
GH_get=gH   *  A* t_final**p

#print(GH_exp/GH_get)

#print(A *t_final**p,np.sqrt(2*rho1[-1])/mH)

    
#print(np.mean(rho1[29500:-1]),rho1[-1])

#plt.plot(time,rho1)
#plt.xscale("log")
#plt.yscale("log")
#plt.show()

