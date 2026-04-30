# -*- coding: utf-8 -*-
"""
Created on Thu Mar 31 08:40:40 2022

@author: apeni
"""

import numpy as np
import scipy.linalg as lina
import matplotlib.pyplot as plt

def init(N,det):
    j = np.arange(0,N+1)
    return det*(j-N/2)

def Vharmo(N,det):
    x = init(N,det)
    V = det**2*x**2
    return V

def Matharmo(N,det):
    M1 = -np.eye(N+1,k=1)-np.eye(N+1,k=-1)
    Mdiag = np.diag( 2 + Vharmo(N,det) )    
    M = M1 + Mdiag
    return M
    
def norm(vecp,delta):
    return vecp/(np.sqrt(delta))

def propre(N,det,delta):
    (valpro ,vecp) = lina.eigh(Matharmo(N,det))
    vecpro = norm(vecp,delta)
    return (valpro[:5]/(2*det**2),vecpro[:,:5])

def psithé0(N,det,sigma):
    x = init(N,det)
    return (1/(sigma**2*np.pi))**(1/4)*np.exp(-(x**2)/2)
    
def psithé1(N,det,sigma):
    x = init(N,det)
    return (1/(sigma**2*np.pi))**(1/4)*x*np.exp(-(x**2)/2)*np.sqrt(2)
    
def psithé2(N,det,sigma):
    x = init(N,det)
    return (1/(sigma**2*np.pi))**(1/4)*(4*x**2-2)*np.exp(-x**2/2)/np.sqrt(8)

def psithé3(N,det,sigma):
    x = init(N,det)
    return (1/(sigma**2*np.pi))**(1/4)*(8*x**3-12*x)*np.exp(-x**2/2)/np.sqrt(48)

def psithé4(N,det,sigma):
    x = init(N,det)
    return (1/(sigma**2*np.pi))**(1/4)*(16*x**4-48*x**2+12)*np.exp(-x**2/2)/np.sqrt(384)

sigma = 0.7
N = 200
a = -3.5
b = 3.5
delta = (b-a)/N
det = delta/sigma

valp , vecp = propre(N,det,delta)

plt.figure()
plt.plot(init(N,det),vecp[:,0],"r",linewidth = 4.5)
plt.plot(init(N,det),psithé0(N,det,sigma),"b")
plt.xlabel("Position normalisée ")
plt.ylabel("Fonction d’onde normalisée")
plt.title("Premier niveau d’énergie de la particule")

plt.figure()
plt.plot(init(N,det),-vecp[:,1],"r",linewidth = 4.5)
plt.plot(init(N,det),psithé1(N,det,sigma),"b")
plt.xlabel("Position normalisée ")
plt.ylabel("Fonction d’onde normalisée")
plt.title("Deuxième niveau d’énergie de la particule")

plt.figure()
plt.plot(init(N,det),vecp[:,2],"r",linewidth = 4.5)
plt.plot(init(N,det),psithé2(N,det,sigma),"b")
plt.xlabel("Position normalisée ")
plt.ylabel("Fonction d’onde normalisée ")
plt.title("Troisième niveau d’énergie de la particule")

plt.figure()
plt.plot(init(N,det),-vecp[:,3],"r",linewidth = 4.5)
plt.plot(init(N,det),psithé3(N,det,sigma),"b")
plt.xlabel("Position normalisée ")
plt.ylabel("Fonction d’onde normalisée ")
plt.title("Quatrième niveau d’énergie de la particule")

plt.figure()
plt.plot(init(N,det),vecp[:,4],"r",linewidth = 4.5)
plt.plot(init(N,det),psithé4(N,det,sigma),"b")
plt.xlabel("Position normalisée ")
plt.ylabel("Fonction d’onde normalisée")
plt.title("Cinquième niveau d’énergie de la particule")



#code de l’évolution des valeurs propres en fonction de N
Nrec = np.arange(10,500,10)
n0 = np.ones((5,len(Nrec)))

for j in range(0,5):
    for i in range(0,len(Nrec)):
        Ni = Nrec[i]
        deltai = (b-a)/Ni
        deti = deltai/sigma
        valpi,vecpi = propre(Ni,deti,deltai)
        n0[j,i] = valpi[j]-1/2

for i in range(5):
    plt.figure()
    plt.plot(Nrec,n0[i,:],"r")
    plt.plot(Nrec,i*np.ones(len(Nrec)),"b")
    plt.xlabel("Nombre de pas de discrétisation N")
    plt.ylabel("Niveau d’énergie de l’onde")
    plt.title("Convergence du niveau d’énergie en fonction du nombre de pas")


