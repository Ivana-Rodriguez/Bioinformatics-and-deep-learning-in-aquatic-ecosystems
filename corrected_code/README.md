# Code of the case studies

| File | What it does |
|---|---|
| 00_prepare_data.R | Reads the data, recodes -999 as missing, applies quality control and aligns genotypes with phenotypes |
| 01_genomic_prediction.R | Heritabilities, genetic correlations, MCMC diagnostics and prediction (ST, MT, MT-aux) in ten 80/20 partitions |
| 02_gwas.R | GWAS (rrBLUP model in matrix form, checked against rrBLUP::GWAS) |
| 02b_convert_weights.py | Converts the ImageNet weights of EfficientNetB2 (EfficientNet-PyTorch, release 1.0 on GitHub) |
| 03_image_features.py | EfficientNetB2 features of the 400 frames |
| 04_image_classification.py | Random and blocked partitions |
| 05_gradcam.py | Grad-CAM and the test that hides the camera rod |
| 06_genomic_mlp.py | Neural network on the same partitions |
| 07_gwas_sex_check.R | Analysis of chromosome 23 in tilapia |
| 08_reproduce_original.R | Diagnostic only: reproduces the values of the first version and their causes |
| 09_independent_check.py | Independent check of heritability, single-trait prediction and GWAS by restricted maximum likelihood |

R: `DATA_SALMON=... DATA_TILAPIA=... Rscript 01_genomic_prediction.R salmon output` (or `tilapia`).
Python: set `DATA_IMG`, `WEIGHTS` and `OUT` (images) or `OUTG` (genomics, the output folder of 01).
Order: 01 before 06; 03 before 04; 04 before 05.
