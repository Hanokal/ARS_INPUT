# ARS_INPUT

This folder includes simulation inputs for the submitted paper "Bayesian optimization of accelerator-radiator scheme for efficient X-ray generation."

template_input_ars.py -- template for Smilei (4.8) simulation, 256 -- 384 CPUs were used to conduct these simulations under 24 h 
 
input_para_sqrt.csv -- parametric coordinates acquired during physics-informed BO, can be directly copied and pasted to the input script

input_para_lin.csv -- parametric coordinates, for BO used for comparison in appendix B

Chi_tes -- folder containing 2 simulation inputs, carried out to study effects of lower $\chi$ on the the conversion effeciency
        -- they are set to save a checkpoint after 46 h of computational time, 2-3 reruns are required to complete the simulations
