import scipy
import numpy as np
import matplotlib.pyplot as plt
import math




from parameters import *
from Constants import *
from Hubble import *


#########################################################################################################################################################
#Def dimensionless mass ad decay constant

mH_d = mH*t_0
mL_d = mL*t_0
fH_d = fH*t_0
fL_d = fL*t_0



#########################################################################################################################################################
#Definition of the quantity used in the mass basis (look at paper)


A =1-(mL_d/mH_d)**2 - (fL_d/fH_d)**(-2)

sin = (1/np.sqrt(2))*   ( 1-        A  /  np.sqrt(4*(fL_d/fH_d)**(-2.)+(A)**2.))**(1./2.)

eta = math.asin(sin)

#print(np.cos(eta), np.sin(eta))

m0 =  0.5 * mH**2 *(1 + (mL_d/mH_d)**2 + (fH_d/fL_d)**2 )
deltam =   0.5 * mH**2 *(1 - (mL_d/mH_d)**2 - (fH_d/fL_d)**2 ) * 1/np.cos(2*eta)

mH_m = m0 + deltam  #This is mass^2
mL_m = m0 - deltam  #This is mass^2

#print("mL",mL_d**2,mL_m,"\nmH",mH_d**2,mH_m)

cos = (1 - sin**2)**(1/2)



#########################################################################################################################################################
#Definition fields in mass basis

def nuH(phiH,phiL):
    return phiH*cos  + phiL*sin

def nuL(phiH,phiL):
    return  -phiH*sin + phiL*cos



#########################################################################################################################################################
#Definition Derivative of the fields in mass basis

def dnuH(dphiH,dphiL):
    return dphiH*cos  + dphiL*sin

def dnuL(dphiH,dphiL):
    return  -dphiH*sin + dphiL*cos


#########################################################################################################################################################
#Definition of the potential in mass basis

def PotMass1(phiH,phiL,m):
    return  m**2* nuH(phiH,phiL)**2 

def PotMass2(phiH,phiL,m):
    return  m**2*nuL(phiH,phiL)**2




#########################################################################################################################################################
#Definition energy density for the two fields. 

def rho_mass1(dphiH,dphiL,phiH,phiL,m):
    
   return 0.5*dnuH(dphiH,dphiL)**2  + PotMass1(phiH,phiL,m) 

def rho_mass2(dphiH,dphiL,phiH,phiL,m):
    
   return 0.5*dnuL(dphiH,dphiL)**2 + PotMass2(phiH,phiL,m) 











