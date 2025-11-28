import math
import numpy as np
import pandas as pd
import gudhi as gd
from pylab import *
import matplotlib.pyplot as plt
from scipy.stats import truncnorm

# Would be nice to make code which produces data from generating function...
# Reactive sampling - use a binary search to identify regions with valid points?

## Tricomi solution with fixed y coordinate
# Note: need to replace phi with its legendre dual to get solution to Von Karman in (x,y)
# but topology determined by derivatives, so is fine...


# Fix domain in u
uMin = 2;
uMax = 4;

# Fix v to fix y
vFixed = 2;

# Sample u  (more active sampling for X positive... awkward as for X=2, need points near c=0,2 but not c=1)
# Uniform distribution
sampleSize = 250;

'''
uArray = np.concatenate([np.linspace(uMin,uMax,sampleSize),np.linspace(-uMax,-uMin,sampleSize)]);

# Set other parameters (x and y given by derivatives of phi wrt u and v)
yFixed = vFixed / 6;
xArray = 3* np.square(uArray);

phiArray = np.power(uArray,3) + 3 * vFixed**2;

# Make array of points for slice of submanifold
submanifoldPointsArray = [];

# Can use sampleSize here as no points rejected...
for i in range(0,sampleSize):
    submanifoldPointsArray.append((xArray[i],phiArray[i],uArray[i],vFixed));

submanifoldPointsArray = np.array(submanifoldPointsArray);


# TDA step
rips_complex = gd.RipsComplex(points=submanifoldPointsArray); 
rips_simplex_tree = rips_complex.create_simplex_tree();

barCodes_rips = rips_simplex_tree.persistence();
for i in barCodes_rips:
    print(i);

# Plots
figure, axis = plt.subplots(1,1);
plt.tight_layout()

axis.plot(xArray,phiArray,'o')
axis.set_title("Tricomi Solution")
axis.set_xlabel('x')
axis.set_ylabel('phi')

gd.plot_persistence_barcode(barCodes_rips, max_intervals=30);
plt.show();
'''




## Now try with x fixed (note fixing x gives two values for u, so need to know we have branches... for generalised solutions, fixing base slices is hard...)

xFixed = 5;

vMin = -1;
vMax = 1;

uPlus = math.sqrt(xFixed / 3);
uMinus = -1 * uPlus;

vArray = np.linspace(vMin,vMax,sampleSize);
yArray = vArray * 6;

phiArrayPlus = uPlus**3 + 3*np.square(vArray);
phiArrayMinus = uMinus**3 + 3*np.square(vArray);

# Make array of points for slice of submanifold
submanifoldPointsArray2 = [];

# Can use sampleSize here as no points rejected...
for i in range(0,sampleSize):
    submanifoldPointsArray2.append((yArray[i],phiArrayPlus[i],uPlus,vArray[i]));
    submanifoldPointsArray2.append((yArray[i],phiArrayMinus[i],uMinus,vArray[i]));

submanifoldPointsArray2 = np.array(submanifoldPointsArray2);

# TDA step
rips_complex2 = gd.RipsComplex(points=submanifoldPointsArray2); 
rips_simplex_tree2 = rips_complex2.create_simplex_tree();

barCodes_rips2 = rips_simplex_tree2.persistence();
for i in barCodes_rips2:
    print(i);

# Plots
figure2, axis2 = plt.subplots(1,1);
plt.tight_layout()

axis2.plot(yArray,phiArrayPlus,'o')
axis2.plot(yArray,phiArrayMinus,'o')
axis2.set_title("Tricomi Solution")
axis2.set_xlabel('y')
axis2.set_ylabel('phi')

gd.plot_persistence_barcode(barCodes_rips2, max_intervals=30);
plt.show();