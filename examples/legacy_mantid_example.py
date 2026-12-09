"""Version-0 interface (``import laue``) in Mantid Workbench: YbGG image from OrientExpress.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
"""
# import mantid algorithms, numpy and matplotlib
from mantid.simpleapi import config
import numpy as np
import matplotlib.pyplot as plt 
import matplotlib
import os
import sys
sys.path.append("/path/to/ill-in5-laue")       # <- this repository
import laue as lib
from importlib import reload
reload(lib)


config.appendDataSearchDir('/home/ollivier/serdon/il/251/orient/exp_4-05-915/rawdata/')

data_path = '/home/ollivier/serdon/il/251/orient/exp_4-05-915/rawdata/'

config["defaultsave.directory"] = os.getcwd()

# Is not better than thw version 1`

# # # YbGG (4-05-915 - 251) with (1 -1 0) // ki 
# datafile = "../data/009105.nxs"
# ciffile = '../data/icsd_YbGG_23851.cif'
# # theta,phi,gamma = 0.0,45.0,54.735
# # theta,phi,gamma = -90.0, 135.0, 54.7356
# U, W = [1,-1,0], [1,1,1]

# # YbGG (4-05-915 - 251) with (1 1 -2) // ki ---> (theta, phi, gamma)_theorique =  45.0, 54.735, 90.0
# datafile = "data/009106.nxs"
datafile = data_path + "009079.nxs"
ciffile = 'data/icsd_YbGG_23851.cif'
U, W = [1,1,-2], [1,1,1]

lib.Laue(
           # cif_file=ciffile,
           data_file=datafile,
           crystal_axes = (U, W),
           rotation = (0.,0.,0.)
           )



# _=[print(x.get_label()) for x in plt.gca().lines if '_cross' in x.get_label()]

