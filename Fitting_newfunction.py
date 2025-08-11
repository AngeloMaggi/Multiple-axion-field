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
import FindnewTheta as NewInterval

from scipy.optimize import curve_fit
from Hubble import *
from MassBasis import eta


#Loading the numerical solution in eV

file= np.loadtxt("NumSolution.txt", delimiter=' ', unpack=True) #return all in eV exept for time dimensionless

phiH= file[0]
phiL= file[1]
dphiH= file[2]
dphiL = file[3]
time= file[4]

Npoint = len(time)




#########################################################################################################################################################


#redefining mass and decay constant dimensionless
mH_d = mH*t_0
mL_d = mL*t_0
fH_d = fH*t_0
fL_d = fL*t_0




#########################################################################################################################################################



# Taking 1 complete oscillation in the second oscillation

t_min = 9.1
t_max =9.25



dphinew= NewInterval.newtheta(Npoint,t_min,t_max,time,dphiH,dphiL)       

timenew= dphinew[2]       
dphiHnew = dphinew[0]
dphiLnew = dphinew[1]



phinew= NewInterval.newtheta(Npoint,t_min,t_max,time,phiH,phiL)       
timenew= phinew[2]       
phiHnew = phinew[0]
phiLnew = phinew[1]


#taking the value of the final minimum for phiH to subtract to the phiH full in order to have an oscillation around zero and having an easy fit
phiHmean = 2*np.pi/t_0*fH




#########################################################################################################################################################




# Defining the analytical function for the two fields. 


def Analytic_Heavy(t,A,B,omega1,omega2,k1,k2,p):
    return (A * np.cos(omega1*t+k1) + B * np.cos(omega2*t+k2))* t**(p)

def Analytic_Light(t,D,C,omega2,omega3,k3,k4,p):
    return (D * np.cos(omega2*t+k3)+ C * np.cos(omega3*t+k4) )* t**(p)



#########################################################################################################################################################

#defining parameters for the fit. This is my guess and below the range of allowed values




 #             D,    C,     omega2,   omega3,   k3,  k4   p 
guessL = [ 2e28 ,  7.5e24,  mL_d    , mH_d ,   3.5,  3.9, -3/4]


C0= [1e23,1e25]
D0 = [3.4803603352846336e+27,6.803603352846336e+29 ]

w30=[mL_d-1,mL_d+1]
w40=[-np.inf,np.inf]
k30=[-2*np.pi,2*np.pi]
k40=[-2*np.pi,2*np.pi]
p=[-3,3]



#########################################################################################################################################################


#Fit functions taking the guess and range of parameters

def LightFit(time_sec,theta_secL):

    parametersL, covarianceL = curve_fit(Analytic_Light,time_sec,theta_secL,p0=guessL,method='trf',bounds=((D0[0],C0[0],w30[0],w40[0],k30[0],k40[0],p[0]),(D0[1],C0[1],w30[1],w40[1],k30[1],k40[1],p[1])))
    return parametersL







#########################################################################################################################################################


# Derivative of the analytical solution Light field

def dAnalytic_Light(t,D,C,omega2,omega3,k3,k4,p):
    
    return (p*t**(p-1)*(D*np.cos(omega2 * t + k3) + C*np.cos(omega3 * t + k4)) - t**p*(D*omega2*np.sin(omega2 * t + k3)+ C*omega3*np.sin(omega3 * t + k4)))  

    
#calling the Fit function with dAnalytic_light
    
def dLightFit(time_sec,dtheta_secL):

    parametersL, covarianceL = curve_fit(dAnalytic_Light,time_sec,dtheta_secL,p0=guessL,method='trf',bounds=((D0[0],C0[0],w30[0],w40[0],k30[0],k40[0],p[0]),(D0[1],C0[1],w30[1],w40[1],k30[1],k40[1],p[1])))
    return parametersL



par_fitL = dLightFit(timenew,dphiLnew)




D= par_fitL[0]
C=par_fitL[1]
w_3 =par_fitL[2]
w_4= par_fitL[3]
k_3 =par_fitL[4]
k_4=par_fitL[5]
p=par_fitL[6]


dphiAnalyticL=dAnalytic_Light(timenew,D,C,w_3,w_4,k_3,k_4,p)
phiAnalyticL= Analytic_Light(timenew,D,C,w_3,w_4,k_3,k_4,p)


fig = plt.figure(figsize = (5, 7))
ax = fig.add_subplot(2, 1, 2)
     
#ax.set_title(r"$\phi_1$, fit vs numerical ")
ax.plot(timenew,dphiAnalyticL, color="Purple",label ="Analytic")
ax.plot(timenew,dphiLnew, color= "Orange" ,markersize=0.5, label="Numerical")
ax.set_xlabel(r"$t/t_0$",size=15)
ax.set_ylabel(r"$ d\phi_2$ [eV] ",size=15)
ax.set_xscale('log')
#ax.set_xticks(x1)
#ax.set_xlim(10**t_min,10**t_max)
#ax.set_xlim(1.38e9,1.45e9)
#ax.set_ylim(1.5e13,2.5e13)
ax.legend()
#fig.savefig('Plot/FitHeavy.png', dpi=300, bbox_inches='tight')


print("D=",D,"\nC=",C,"\nC=",D,"\nw_3=",w_3,"\nw_4=",w_4,"\nk_3=",k_3,"\nk_4=",k_4)







#########################################################################################################################################################
def Phi1(t,nuH,nuL,k1,k2):
    return np.cos(eta)*np.cos(mH_d*t+k1) * nuH - np.sin(eta)*np.cos(mL_d*t+k2) * nuL


guess=[2e19,2.5e21,2,3.5]

def Phi1Fit(time_sec,phiH):

    parametersL, covarianceL = curve_fit(Phi1,time_sec,phiH,p0=guess,method='trf')
    return parametersL

par_fitPhi1 = Phi1Fit(timenew,phiHnew-phiHmean)

nuH= par_fitPhi1[0]
nuL= par_fitPhi1[1]
k1=par_fitPhi1[2]
k2=par_fitPhi1[3]

phi1 = Phi1(timenew,nuH,nuL,k1,k2)











fig2 = plt.figure(figsize = (5, 7))
ax2 = fig2.add_subplot(2, 1, 2)
     
#ax.set_title(r"$\phi_1$, fit vs numerical ")
ax2.plot(timenew,phiHnew-phiHmean, color="Purple", label="Numerical")
ax2.plot(timenew,phi1, color= "Orange" ,markersize=0.5,label ="Rotation")
ax2.set_xlabel(r"$t/t_0$",size=15)
ax2.set_ylabel(r"$ \phi_1$ [eV] ",size=15)
ax2.set_xscale('log')
#ax.set_xticks(x1)
#ax.set_xlim(10**t_min,10**t_max)
#ax.set_xlim(1.38e9,1.45e9)
#ax.set_ylim(1.5e13,2.5e13)
ax2.legend()
#fig.savefig('Plot/FitHeavy.png', dpi=300, bbox_inches='tight')













#########################################################################################################################################################





def Phi2(t,nuH,nuL,k3,k4):
    return np.sin(eta)*np.cos(mH_d*t+k3) * nuH + np.cos(eta)*np.cos(mL_d*t+k4) * nuL


guess2=[2e19,2.5e21,2,3.5]

def Phi2Fit(time_sec,phiL):

    parametersL, covarianceL = curve_fit(Phi2,time_sec,phiL,p0=guess,method='trf')
    return parametersL

par_fitPhi2 = Phi2Fit(timenew,phiLnew)

nuH= par_fitPhi2[0]
nuL= par_fitPhi2[1]
k3=par_fitPhi2[2]
k4=par_fitPhi2[3]

phi2 = Phi2(timenew,nuH,nuL,k3,k4)











fig3 = plt.figure(figsize = (5, 7))
ax3 = fig3.add_subplot(2, 1, 2)
     
#ax.set_title(r"$\phi_1$, fit vs numerical ")
ax3.plot(timenew,phiLnew, color="Purple", label="Numerical")
ax3.plot(timenew,phi2, color= "Orange" ,markersize=0.5,label ="Rotation")
ax3.set_xlabel(r"$t/t_0$",size=15)
ax3.set_ylabel(r"$ \phi_2$ [eV] ",size=15)
ax3.set_xscale('log')
#ax.set_xticks(x1)
#ax.set_xlim(10**t_min,10**t_max)
#ax.set_xlim(1.38e9,1.45e9)
#ax.set_ylim(1.5e13,2.5e13)
ax3.legend()
#fig.savefig('Plot/FitHeavy.png', dpi=300, bbox_inches='tight')


