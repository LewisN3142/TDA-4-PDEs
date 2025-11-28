
import math
import numpy as np
import pandas as pd
import gudhi as gd
from pylab import *
import matplotlib.pyplot as plt
from scipy.stats import truncnorm

# Would be nice to make code which produces data from generating function...
# Maybe repeat sampling and filtering step until we retain a certain number of points?


# Fix domain in t
tMin = 0;
tMax = 3;

# Fix X
#xFixed = 1.41;
#xFixed = 1.415;
xFixed = -2;
#xFixed = 0;
#xFixed = 2;
#xFixed = 3;

# Jet Space (0 or 1)
jetDimension = 1;
# Number of bars (0 for all)
bars = 0;
# Number of samples (initial)
samples = 300;

# Sample c  (more active sampling for X positive... awkward as for X=2, need points near c=0,2 but not c=1)
# Uniform distribution
cArray = np.linspace(xFixed - tMax * math.exp(-1* min(0,xFixed)**(2)),xFixed,samples);

# Define t in terms of c and some fixed X
tArray = np.multiply((xFixed - cArray) ,(np.exp(np.square(cArray))));

# Remove oversampling
cArray = cArray.tolist();
tArray = tArray.tolist();

filtered_cList = [];
filtered_tList = [];

for c in cArray:
    if((tArray[cArray.index(c)]>=tMin) and (tArray[cArray.index(c)]<=tMax)):
        filtered_tList.append(tArray[cArray.index(c)]);
        filtered_cList.append(c);
        
cArray = np.array(filtered_cList);
tArray = np.array(filtered_tList);


# Define u in terms of c
uArray = np.exp(-1 * np.square(cArray));

# Array to store points
submanifoldPointsArray = []

# Collect points in J1 Case
# Define u_x and u_t in terms of t and u (may not know there are two branches a priori...)
if (jetDimension == 1):
    # Minus branch derivatives
    uxArrayMinus = np.divide(
        2 * np.multiply(uArray,np.sqrt(-1*np.log(uArray))), 
        2 * np.multiply(np.multiply(uArray,tArray),np.sqrt(-1*np.log(uArray))) + 1);
    utArrayMinus = np.multiply(uArray,uxArrayMinus);
    
    # Plus branch derivatives
    uxArrayPlus = np.divide(
        2 * np.multiply(uArray,np.sqrt(-1*np.log(uArray))), 
        2 * np.multiply(np.multiply(uArray,tArray),np.sqrt(-1*np.log(uArray))) - 1);
    utArrayPlus = np.multiply(uArray,uxArrayPlus);
    
    # Check that derivatives are valid and collect points into single array
    # Note this relies on knowing the function u in terms of x and t and that it has branches (probably ok if used generating function...)
    branchCheckArray = xFixed - np.multiply(tArray, uArray);
    
    xDerivativePlotPoints = []
    tDerivativePlotPoints = []

    for i in range(0,len(branchCheckArray)):
        if(branchCheckArray[i]>0): # Plus branch of solution
            submanifoldPointsArray.append((tArray[i],uArray[i],uxArrayPlus[i],utArrayPlus[i]));
            xDerivativePlotPoints.append((uArray[i],uxArrayPlus[i]));
            tDerivativePlotPoints.append((uArray[i],utArrayPlus[i]));
        if(branchCheckArray[i]<0): # Minus branch of solution
            submanifoldPointsArray.append((tArray[i],uArray[i],uxArrayMinus[i],utArrayMinus[i]));
            xDerivativePlotPoints.append((uArray[i],uxArrayMinus[i]));
            tDerivativePlotPoints.append((uArray[i],utArrayMinus[i]));
      
# Collect points in J0 case      
elif(jetDimension == 0):
    for i in range (0,len(uArray)):
        submanifoldPointsArray.append((tArray[i],uArray[i]));

submanifoldPointsArray = np.array(submanifoldPointsArray);


# TDA step
rips_complex = gd.RipsComplex(points=submanifoldPointsArray); 
rips_simplex_tree = rips_complex.create_simplex_tree();

barCodes_rips = rips_simplex_tree.persistence();

codesRadii = [];
codesRadiiDiff = [];

for i in barCodes_rips:
    #print(i);
    codesRadii.append(i[1][1]); ## Get values of radii at which homology changes
    
for i in range(1,len(codesRadii)):
    codesRadiiDiff.insert(0,(codesRadii[i-1] - codesRadii[i]));
    print(codesRadiiDiff[0]); ## Compute difference between radii at which homology changes
    
plt.barh(range(0,len(codesRadiiDiff)),codesRadiiDiff);

# Plots
if (jetDimension == 0):
    figure, axis = plt.subplots(1);
    plt.tight_layout()

    axis.plot(uArray,tArray,'o')
    axis.set_title("Solution To Burgers Vortex")
    axis.set_xlabel('u')
    axis.set_ylabel('t')

elif (jetDimension == 1):
    figure, axis = plt.subplots(1,3);
    plt.tight_layout();
    
    axis[0].plot(uArray,tArray,'o')
    axis[0].set_title("Solution To Burgers Vortex")
    axis[0].set_xlabel('u')
    axis[0].set_ylabel('t')
    
    axis[1].plot(*zip(*xDerivativePlotPoints),'o')
    axis[1].set_title("x Derivative of Solution")
    axis[1].set_xlabel('u')
    axis[1].set_ylabel('u_x')

    axis[2].plot(*zip(*tDerivativePlotPoints),'o')
    axis[2].set_title("t Derivative of Solution")
    axis[2].set_xlabel('u')
    axis[2].set_ylabel('u_t')


gd.plot_persistence_barcode(barCodes_rips, max_intervals=bars);
plt.show();
