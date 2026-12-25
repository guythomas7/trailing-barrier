This repository contains three files:
  
1/ trailing_barrier_MC_check.R

Independent Monte Carlo verification of trailing-barrier put prices calculated by Laplace 
inversion. Includes standard errors, confidence intervals and comparisons at progressively 
finer time discretisations. A suggested starting point for readers wishing to experiment 
with the valuation formulas.


2/ trailing_barrier_price_delta.R

Calculates all of the following: 
  
trailing_put_price()	           Valuation at inception (i.e when S0 = m).

trailing_put_price_state()       Valuation at any admissible intermediate state

trailing_put_delta_state()       Analytical delta at any admissible state, including inception

trailing_put_price_delta_state() Combined valuation and delta (outputs one-row dataframe, 
                                  numeric values only)
trailing_put_price_check()	      Comparison of valuations using different Laplace inversion shifts

trailing_put_delta_check()	      Comparison of analytical deltas using different inversion shifts, 
                                  and with a finite-difference delta



3/ trailing_barrier_laplace.py 

Valuation at inception in Python. This is arbitrary-precision, so can be used as a check on cases 
with extreme parameters (but these are unlikely to arise for NNEG valuation).

