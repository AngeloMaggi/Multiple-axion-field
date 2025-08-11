import scipy
import numpy as np
import matplotlib.pyplot as plt
import math
from parameters import *
from Fitting import *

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

#loading numerical solution

file= np.loadtxt("NumSolution.txt", delimiter=' ', unpack=True) #return Temp in GeV and gstar

phiH= file[0]
phiL= file[1]
dphiH= file[2]
dphiL = file[3]
time= file[4]



#########################################################################################################################################################
#PLOT

#Comparison of Analycal and numerical results for phi1 and phi2 at late time

#%%

fig = plt.figure(figsize = (5, 7))
ax = fig.add_subplot(2, 1, 2)
     
#ax.set_title(r"$\phi_1$, fit vs numerical ")
ax.plot(timenew,phiAnalyticH, color="Purple",label ="Analytic")
ax.plot(timenew,phiHnew-phiHmean, color= "Orange" ,markersize=0.5, label="Numerical")
ax.set_xlabel(r"$t/t_0$",size=15)
ax.set_ylabel(r"$ \phi_1$ [eV] ",size=15)
ax.set_xscale('log')
#ax.set_xticks(x1)
ax.set_xlim(10**t_min,10**t_max)
#ax2.set_ylim(-0.5e15,0.5e15)
ax.legend()
fig.savefig('Plot/FitHeavy.png', dpi=300, bbox_inches='tight')




fig2 = plt.figure(figsize = (5, 7))
ax2 = fig2.add_subplot(2, 1, 2)
     
#ax2.set_title(r"$\phi_2$, fit vs numerical ")
ax2.plot(timenew,phiAnalyticL, color=Purple,label ="Analytic")
ax2.plot(timenew,phiLnew,color= Orange,markersize=0.5, label="Numerical")
ax2.set_xlabel(r"$t/t_0$",size=15)
ax2.set_ylabel(r"$ \phi_2$ $[eV]$ ",size=15)
ax2.set_xscale('log')
#ax.set_xticks(x1)
ax2.set_xlim(10**t_min,10**t_max)
#ax2.set_ylim(-0.5e15,0.5e15)
ax2.legend()
fig2.savefig('Plot/FitLight.png', dpi=300, bbox_inches='tight')



file4 = open("phiHfit.txt", "w")

#Save to file all in eV, expept for time which is dimensionless

np.savetxt(file4,np.transpose([timenew,phiAnalyticH,phiHnew-phiHmean]))
file4.close()



file5 = open("phiLfit.txt", "w")

#Save to file all in eV, expept for time which is dimensionless

np.savetxt(file5,np.transpose([timenew,phiAnalyticL,phiLnew]))
file5.close()

#%%
#########################################################################################################################################################
#Resigual of the fit


import statistics as st


varianceL = st.variance(phiLnew)

residual= (phiLnew-phiAnalyticL)/np.sqrt(varianceL)

#plt.title("Residual light")
#plt.plot(timenew,residual,label="light")
#plt.xlim(10**t_min,10**t_max)
#plt.xscale("log")
#plt.xlabel(r"$t/t_0$",size=15)
#plt.ylabel(r"$(N-A)/\sqrt{\sigma}$",size=15)
#plt.ylim(-0.2,0.2)
#plt.legend()
#plt.show()


varianceH = st.variance(phiHnew-phiHmean)

residual2= (phiHnew-phiHmean-phiAnalyticH)/np.sqrt(varianceH)

#plt.title("Residual heavy")
#plt.plot(timenew,residual2,label="heavy")
#plt.xlim(10**t_min,10**t_max)
#plt.xlabel(r"$t/t_0$",size=15)
#plt.ylabel(r"$(N-A)/\sqrt{\sigma}$",size=15)
#plt.xscale("log")
#plt.legend()
#plt.show()



print(varianceH, varianceL)