### DSA Plot Generator v1.0

# For more information, check the publication by Vreman et al
# "The application and implications of novel deterministic sensitivity analysis methods"

# Copyright (C) 2019, Rick Vreman
# This program is free software: you can redistribute it and/or modify it under
# the terms of the GNU General Public License as published by the
# Free Software Foundation, either version 3 of the License, 
# or (at your option) any later version.

# This program is distributed in the hope that it will be useful, 
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. 
# See the MIT License for more details 

library('ggplot2')
library('ggpubr')
library('stringr')
library('forcats')
library('directlabels')
library('ggrepel')

### ---------------------  Data to be used as input. ---------------------- ### 
# Your raw data should have the following characteristics 

# - Saved as a .csv file
# - Eight colums, in this order:
# -   1) 'Scenario': Number of scenario (starting with 1, 2, 3, ...)
# -   2) 'Parameter': Short parameter name
# -   3) 'ScenarioNumb': Scenario per parameter 
# (this goes from 1 to 21 for each parameter, 1 being the lowest)
# -   4) 'Bound': whether this scenario is 'lower', 'upper' or 'base case' 
# -   5) 'ICER': value of the ICER for each scenario
# -   6) 'Labels': at scenario number 1, 11 (base case) and 21 for each 
# parameter, the applicable values for the parameter
# -   7) 'TypeRange': the range that is applied 
# (e.g. 95% CI, -50% to +50%, or others)
# -   8) 'FullName': the full parameter name to be displayed in the graph

# Then, prepare to load your data:

# - set the filename of your raw datafile, do not forget the .csv 
# (e.g. "c://mydocuments/DSA/datainput.csv") )
# - set whether your data has a header (ie, column names, this should be TRUE)
# - set the type of decimal seperator (, or . within " ")
# - set the column separator used for your .csv file (within " "). 
# You can see the seperator when opening your csv file with, for example, Excel. 


##-----------------end of script----------------------##
