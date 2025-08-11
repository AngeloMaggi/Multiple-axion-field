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



#Loading the numerical solution in eV

file= np.loadtxt("NumSolution.txt", delimiter=' ', unpack=True) #return all in eV exept for time dimensionless

phiH= file[0]
phiL= file[1]
dphiH= file[2]
dphiL = file[3]
time_dimensionless= file[4]

time= time_dimensionless*t_0

Npoint = len(time)




#########################################################################################################################################################


#redefining mass and decay constant dimensionless
mH_d = mH*t_0
mL_d = mL*t_0
fH_d = fH*t_0
fL_d = fL*t_0




#########################################################################################################################################################



# Defining the analytical function for the two fields. 


def Analytic_Heavy(t,A,B,omega1,omega2,k1,k2,p):
    return (A * np.cos(omega1*t+k1) + B * np.cos(omega2*t+k2))* t**(p)

def Analytic_Light(t,D,omega2,k3,p):
    return D * np.cos(omega2*t+k3) * t**(p)



#########################################################################################################################################################

#defining parameters for the fit. This is my guess and below the range of allowed values

#         A,              B,        omega1,  omega2,  k1,   k2
guessH = [ 1*10**27,  1.3*10**26,  mL_d,       mH_d,      0.4,    4,-3/4]
 #             D,              omega2,     k3,    
guessL = [ 2e28 ,  mL_d ,      3.5,-3/4]




A0= [2*10**26,3*10**29]
B0= [10**25,7*10**27]
D0 = [3.4803603352846336e+27,6.803603352846336e+29 ]
w10=[mH_d-.05,mH_d+0.5]
w20=[mL_d-0.1,mL_d+0.1]
w30=[mL_d-1,mL_d+1]
k10=[-2*np.pi,2*np.pi]
k20=[-2*np.pi,2*np.pi]
k30=[-2*np.pi,2*np.pi]

p=[-3,3]



#########################################################################################################################################################


#Fit functions taking the guess and range of parameters

def HeavyFit(time_sec,theta_secH):
    
    parametersH, covarianceH = curve_fit(Analytic_Heavy,time_sec,theta_secH,
                                  p0=guessH,method='trf',bounds=((A0[0],B0[0],w10[0],w20[0],k10[0],k20[0],p[0]),(A0[1],B0[1],w10[1],w20[1],k10[1],k20[1],p[1])))
    return parametersH

def LightFit(time_sec,theta_secL):

    parametersL, covarianceL = curve_fit(Analytic_Light,time_sec,theta_secL,p0=guessL,method='trf',bounds=((D0[0],w30[0],k30[0],p[0]),(D0[1],w30[1],k30[1],p[1])))
    return parametersL






#########################################################################################################################################################


# Taking 1 complete oscillation in the second oscillation

t_min = 9.1
t_max =9.25


phinew= NewInterval.newtheta(Npoint,t_min,t_max,time,phiH,phiL)       

timenew= phinew[2]       
phiHnew = phinew[0]
phiLnew = phinew[1]




#taking the value of the final minimum for phiH to subtract to the phiH full in order to have an oscillation around zero and having an easy fit
phiHmean = 2*np.pi/t_0*fH




#########################################################################################################################################################

#calling the fit function


par_fitH = HeavyFit(timenew,phiHnew-phiHmean)  #parfitH[0] A,parfitH[1] omegaH,parfitH[2] k1 
par_fitL = LightFit(timenew,phiLnew)



#saving the parameters of the fit

A=par_fitH[0]
B=par_fitH[1]
w_1=par_fitH[2]
w_2=par_fitH[3]
k_1=par_fitH[4]
k_2=par_fitH[5]
D= par_fitL[0]
w_3 =par_fitL[1]
k_3 =par_fitL[2]
p=par_fitH[6]

print(A)


#filling the analytical function

phiAnalyticH=Analytic_Heavy(timenew,A,B,w_1,w_2,k_1,k_2,p)
phiAnalyticL=Analytic_Light(timenew,D,w_3,k_3,p)


print("Heavy:\n""A=",A,"\nB=",B,"\nw_1=",w_1,"\nw_2=",w_2,"\nk_1=",k_1,"\nk_2=",k_2,"\n")


#print("Light:\n","D=",D,"\nw_3=",w_3,"\nk_3=",k_3,"\np=",p)
 






# Derivative of the analytical solution


dphiH_A= lambda t: (p*t**(p-1)*(A*np.cos(w_1 * t + k_1) + B*np.cos(w_2 * t + k_2)) - t**p*(A*w_1*np.sin(w_1 * t + k_1)+ B*w_2*np.sin(w_2 * t + k_2)))  

dphiL_A= lambda t: (p*t**(p-1)*D*np.cos(w_3*t+k_3) - t**p*w_3*D*np.sin(w_3*t+k_3))


