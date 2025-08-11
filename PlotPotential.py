import scipy
import numpy as np
import matplotlib.pyplot as plt
import math



from parameters import *
from EnergyDensity import potential, t_0

#########################################################################################################################################################
#import font for plots

from matplotlib import rcParams
rc = rcParams # Font structure is called rc now
rc['text.usetex'] = True # Tex fonts
rc['font.family'] = 'serif'
rc['font.serif'].insert(0,'cm') # Default font is computer modern for latex

#########################################################################################################################################################
#import colors for plots


Baby_blue= '97dffc'
Terra_cotta ='#e26d5a'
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

#Field evolution for both, normalized at the decay constant to display both on the same plot


n=1000

    
mycmap2 = plt.get_cmap('cool')

phi1=np.linspace(-3*np.pi,3*np.pi,300)
phi2=np.linspace(-3*np.pi,3*np.pi,300)
phi_1 , phi_2 = np.meshgrid(phi1 , phi2)

    
fig1, ax = plt.subplots(constrained_layout=True)
CS = ax.contourf( phi_1,phi_2,potential(phi_1,phi_2),n,cmap=mycmap2)
cbar = fig1.colorbar(CS)
ax.set_ylabel(r"$\phi_2/f_2$",fontsize=15)
ax.set_xlabel(r"$\phi_1/f_1$ ",fontsize=15)
cbar.ax.set_ylabel(r"$V(\phi_1/f_1,\phi_2/f_2)$ $[eV^4]$",size=15)
ax.plot(phiH*t_0/fH,phiL*t_0/fL,color="k")
#ax.set_title(r"$m_l=0.8$")
ax.set_xlim(0,8)
ax.set_ylim(-2,4)

fig1.savefig('Plot/Contour.png', dpi=300, bbox_inches='tight')


