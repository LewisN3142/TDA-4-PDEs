
import math
import numpy as np
import pandas as pd
import gudhi as gd
from pylab import *
import matplotlib.pyplot as plt
from scipy.stats import truncnorm

# Fix domain in x
xMin = 0;
xMax = 2;
numPoints = 3;

slope = 2;
yIntercept = xMax * slope;

# Sample x 
xArray = np.linspace(xMin, xMax,numPoints)
#xArray = np.delete(xArray, np.where(xArray==(xMax / 2))[0])
xArray = xArray.tolist();

yArray = [];
yPrimeArray = [];

# Compute y and y'
for x in xArray:
    if( x <= (xMax /2)):
        yArray.append(slope*x);
        yPrimeArray.append(slope);
    elif( x > (xMax/ 2)):
        yArray.append(yIntercept - slope*x);
        yPrimeArray.append(-1 * slope);

print(xArray)
print(yArray)
print(yPrimeArray)
      
yArray = np.array(yArray);
yPrimeArray = np.array(yPrimeArray);
xArray = np.array(xArray);

# Collect desired slice etc.
submanifoldPointsArray = []

for i in range (0,len(xArray)):
    submanifoldPointsArray.append((xArray[i],yArray[i]));
    
submanifoldPointsArray = np.array(submanifoldPointsArray);

plot(xArray,yArray,'o');

# TDA step
rips_complex = gd.RipsComplex(points=submanifoldPointsArray); 
rips_simplex_tree = rips_complex.create_simplex_tree();

barCodes_rips = rips_simplex_tree.persistence();
for i in barCodes_rips:
    print(i);

# Plots
gd.plot_persistence_barcode(barCodes_rips);
plt.show();
