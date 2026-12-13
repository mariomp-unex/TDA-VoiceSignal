Integrating Topological and Acoustic Features for Parkinson's Disease Detection from Voice Signals
===================================================================================================

Code for the paper by M. M. Pizarro, M. J. Rufo, J. D. Hernández Guillén and D. F. Merino-Delgado.


REPOSITORY STRUCTURE
--------------------

Preprocessing/
    Signal preprocessing and feature extraction:
      - ExtractAcousticFeat.R: extraction of the acoustic features.
      - Cloud_Spec.R: construction of the point cloud (Takens' embedding) and the spectrogram.
      - ExtractTDACloud: topological features of the point cloud.
      - ExtractTDASpec: topological features of the spectrogram.

Classification/
    Initial.R
        Common parameters, shared functions, lasso selection and model definitions
        (Logistic Regression, Random Forest and SVM).
    Nested_Patient_CV.R
        Execution of the models with nested patient-level cross-validation.
    Metrics.R
        Computation of the performance metrics.
    Comparation.R
        Statistical tests (DeLong and McNemar) and intraclass correlation coefficient (ICC).
    Cross-Dataset.R
        External validation (UEX -> PC-GITA and PC-GITA -> UEX).


SUGGESTED EXECUTION ORDER
-------------------------

1. Preprocessing/Cloud_Spec.R
2. Preprocessing/ExtractAcousticFeat.R, ExtractTDACloud.R, ExtractTDASpec.R
3. Classification/Initial.R
4. Classification/Nested_Patient_CV.R
5. Classification/Metrics.R
6. Classification/Comparation.R
7. Classification/Cross-Dataset.R


REQUIREMENTS
------------

R 4.6.2 with:
    tuneR 1.4.7, seewave 2.2.4, reticulate 1.47.0, tseriesChaos 0.1-13.1,
    nonlinearTseries 0.3.2, ripserr 1.0.0, TDAvec 0.1.41, doParallel 1.0.17,
    tidyverse 2.0.0, glmnet 5.2, ranger 0.18.0, e1071 1.7-17, pROC 1.19.1

Python 3.14.7 with:
    Parselmouth 0.4.7 (access to Praat)

Random seed: 2026


DATA
----

The UEX and PC-GITA recordings are not publicly available and are not included
in this repository. They were accessed under agreements with their respective
owners. To run the code, you need authorised access to the datasets.


CONTACT
-------

Mario M. Pizarro - mariomp@unex.es
