# epigenetic_age_with_uncertainty
Code and data needed to replicate false killer whale methylation-based age clock training, including comparison of methods

This repository holds all of the code and formatted data needed to replicate the 
analyses presented in the manuscript entitled "Epigenetic age estimation for 
Hawaiian false killer whales (Pseudorca crassidens) in the absence of ‘known age’ individuals."

To train models using generalized additive models (gam), elastic net regression 
(glmnet), random forest (rf), or support vector machines (svm), run the script in 
the corresponding subfolder in the folder R/. Data will be loaded from the R objects
stored in the folder /data. Results will be written to the source folder for
each script. Prior to training models with elastic net regression or random forest, 
you must first run the scripts in glmnet_tuning and rf_tuning, respectively.
