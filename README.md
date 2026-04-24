# AUC Generalization and Benchmarking under an Estimand Framework

This repository contains reproducible code for the methods and experiments in **An Estimand-Focused Approach for AUC Generalization and Cross-Study Benchmarking**

## Contents

- Functions prepared for simulation study:
	- `cw_est1.R` (another way to get CW weights as backup plan)
 	- `cw_est2.R` (CW)
 	- `est_dr.R` (OM, OM+RWD, ACW, AIPSW)
 	- `est_naive.R` (naive)
  - `trun_cw.R` (handle extreme weights for both CW and IPSW)
  - `est_fun_sim.R`
- Primary R script for simulation study: `2_sim_auc.R` (need to load all the above functions)
- Data generating and scenarios setup:
	- `1_scenario.R` (simulation setting)
 	- `gen_superpop_new.R` (important function to generate data)
- Other:
	- `0_get_naive.R` (help to understand the naive estimates for different scenarios)
 	- `0_get_true.R` (help to get the AUC in a very large superpopulation)
 
## Data availability

The POWER trial data are not publicly available due to data-sharing restrictions. 
Simulated data are provided and are generated in `2_sim_auc.R` for different scenarios.

## How to reproduce

To reproduce results, you can run the `0_get_true.R` to have an initial understanding of the oracle AUC in huge target population and use `1_scenario.R` to generate a setup file. Then, implement `2_sim_auc.R` for the simulation studies, where you would like to load all the functions for estimators.

## Contact

For questions or feedback, please contact:

**Jiajun Liu**  
Duke University  
Email: jiajun.liu@duke.edu  
