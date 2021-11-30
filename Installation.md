

### :question: About RStudio

`RStudio` is one of the best Integrated Development Environments (IDE) in R programming. If you're struggling in R-GUI, it is recommanded to turn to [RStudio](https://www.rstudio.com/).

### :+1: Install `GSClassifier`

For installation, please run these commands in an R environment: 

```R
# Install "devtools" package
if (!requireNamespace("devtools", quietly = TRUE))
    install.packages("devtools")

# Install "luckyBase" package with useful tiny R functions
if (!requireNamespace("luckyBase", quietly = TRUE))
    devtools::install_github("huangwb8/luckyBase")

# Install the "GSClassifier" package
if (!requireNamespace("GSClassifier", quietly = TRUE))
    devtools::install_github("huangwb8/GSClassifier")
```
