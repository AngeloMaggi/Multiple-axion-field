import numpy as np
from parameters import *
from Hubble import *
import timeit


#########################################################################################################################################################

#Pot der by phiH, normalized by fH, and take as input phi/f

def gradV1(phiH,phiL,mH,fH):

    V= mH**2*fH**2*np.sin(phiH+ phiL)/fH

    return V



#########################################################################################################################################################


#Pot der by phiL, normalized by fL, and take as input phi/f
def gradV2(phiH,phiL,mH,mL,fH,fL):

    V= mH**2*fH**2*np.sin(phiH+ phiL)/fL + fL**2*mL**2*np.sin(phiL)/fL

    return V

#########################################################################################################################################################
#Integration function. takes as argument time dimensioless, phi dimensionless 
#and all the other parameters are dimensionless m*t_0, f*t_0. 
#where t_0 is time some order of magnitute before T_osc (see hubble.py)




def integrate(y0,t,mH,mL,fH,fL):
    
    phi1 =y0[0]
    phi2 =y0[1]
    dphi1=y0[2]
    dphi2=y0[3]
    
    ddphi1 = -3*Hubble_interp(t)*dphi1 - gradV1(phi1,phi2,mH,fH)/fH #heavy field equation
    ddphi2 = -3*Hubble_interp(t)*dphi2 - gradV2(phi1,phi2,mH,mL,fH,fL)/fL #light field equation
    
     
            #theta1,theta2, dtheta1,dtheta2
    return [dphi1,dphi2,ddphi1,ddphi2]


