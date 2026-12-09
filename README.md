# Childhood adversity and cardiovascular disease after age 60

[code_example.R](code_example.R) demonstrates the study’s core analyses of childhood adversity, midlife psychological and cardiometabolic burden, and subsequent cardiovascular disease. It uses [code_example_data.csv](code_example_data.csv), which contains 2,000 simulated participants from two example cohorts.

## Run the example

Use R 4.1 or later. Install the required packages once in R.

```r
install.packages(c("data.table", "lme4", "survival", "nnet"))
```

Keep both files in the same directory. Open a terminal in that directory and run

```sh
Rscript code_example.R
```

The script prints the result tables to the console. The comments at the beginning describe the variables, and the comments at the end show the expected output.

## Data access

The simulated results illustrate the methods and do not reproduce the paper’s estimates. The original HRS, ELSA, SHARE, MHAS and CHARLS data are subject to each study’s access requirements and are not distributed here.
