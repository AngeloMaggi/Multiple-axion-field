import scipy
from scipy import interpolate
import numpy as np
import matplotlib.pyplot as plt
import math
from scipy.integrate import odeint
from scipy.integrate import RK45
import pylab as pl
import timeit






span = np.empty(2)

def FindPosTime(Npoint,ti,tf,timess):
    temp = np.empty(Npoint)
    count=0
    for i in range(0,Npoint):
            
            if(np.log10(timess[i]) >= ti and np.log10(timess[i]) < tf):

                temp[count]= timess[i]

                count +=1
  
                if(count==1): 
                            span[0] = i 
                        
            elif(np.log10(timess[i])>=tf):     
                span[1] = i
                
                break
            
            
    return [span[0],span[1],temp]



    
def newtheta(Npoint,ti,tf,time,thetaH,thetaL):
   
    interval= FindPosTime(Npoint,ti,tf,time) #finding the time range
    start = int(interval[0]) #assining the intial position
    stop=int(interval[1]) #assining the final position
    
    theta_secH = np.empty(stop-start,dtype=float)   
    theta_secL = np.empty(stop-start,dtype=float)   
    
    
    time_sec = np.empty(stop-start,dtype=float)   
    

    
    count=0
    for i in range(start,stop):
             #filling up theta_tot with linear comb of theta1,2 
            theta_secH[count]= thetaH[i] 
            theta_secL[count]= thetaL[i] 
            time_sec[count]= time[i]
            count+=1
    return theta_secH,theta_secL, time_sec