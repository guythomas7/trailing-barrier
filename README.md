GETTING STARTED IN R

Save both R files in your R working directory and run:

install.packages("pracma")  # Only required once
source("trailing_barrier_price_delta.R")
source("trailing_barrier_MC_check.R")
trailing_put_MC_check()

This will print a 3-line table with of Monte Carlo prices converging on the Laplace price 
as expected. Then read the introductory comments in the file, play around with the 
parameters a bit. See, it always works! Magic!

CONTENTS

This repository contains three code files:
  
1/ trailing_barrier_MC_check.R

Independent Monte Carlo verification of trailing-barrier put prices calculated by Laplace 
inversion. Includes standard errors, confidence intervals and comparisons at progressively 
finer time discretisations. A suggested starting point for readers wishing to experiment 
with the valuation formulas.


2/ trailing_barrier_price_delta.R

Gives functions for all of the following: 
  
trailing_put_price()	           Valuation at inception (i.e when the asset is at its 
                                 running maximum).

trailing_put_price_state()       Valuation at any admissible intermediate state

trailing_put_delta_state()       Analytical delta at any admissible state, including inception

trailing_put_price_delta_state() Combined valuation and delta (outputs one-row data frame 
                                 numeric values only)
                                 
trailing_put_price_check()	     Comparison of valuations using different Laplace inversion shifts

trailing_put_delta_check()	     Comparison of analytical deltas using different inversion shifts, 
                                 and with a finite-difference delta


The valuation and delta functions include checks on the validity of inputs and outputs, and 
automatically attempt alternative Laplace inversion shifts where necessary. Failed calculations
return NA.

3/ trailing_barrier_laplace.py 

Valuation at inception in Python, using arbitrary-precision arithmetic and three alternative 
Laplace inversion algorithms. This may be particularly useful as a check on cases with extreme
parameters. Requires the Python package mpmath.

Get started in Python by placing the files in a suitable directory and then running the following
at a Windows command prompt when in that directory:

pip install mpmath

python trailing_barrier_laplace.py
