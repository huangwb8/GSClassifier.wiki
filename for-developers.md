# About

+ The book `R packages` is a straightaway and useful reference book for R developers. The free-access website of `R packages` is [https://r-pkgs.org/](https://r-pkgs.org/). As a developer of R, if you haven't hear about it, it's strongly recommanded to just read it. Hadley Wickham, the main author of the book, is an active R developer and have led some master works like `ggplot2` and `plyr`.

+ With `GSClassifier` package, it could be easy for users to build their models, only with certain gene sets and transcriptomics data. If you are interesting in model sharing, `GSClassifier` also provide a simple plaform for this vision. Let's see how to achieve it!

# `GSClassifier_Data()` function

With `GSClassifier_Data()`, all models supported in the current `GSClassifier` package would showed.


```r
library(GSClassifier)
GSClassifier_Data()
```

```
## Available data:
```

```
##   general-gene-annotation.rds 
##   ImmuneSubtype.rds 
##   PAD.train_20200110.rds
```

```
## Usage example:
```

```
##   PAD <- readRDS(system.file("extdata", "PAD.train_20200110.rds", package = "GSClassifier")) 
##   ImmuneSubtype <- readRDS(system.file("extdata", "ImmuneSubtype.rds", package = "GSClassifier"))
```

For more advanced usage of `GSClassifier_Data`, just:

```
?GSClassifier_Data
```

Set `model=F`, all `.rds` data would be showed:


```r
GSClassifier_Data(model = F)
```

```
## Available data:
```

```
##   general-gene-annotation.rds 
##   ImmuneSubtype.rds 
##   PAD.train_20200110.rds 
##   testData.rds
```

```
## Usage example:
```

```
##   PAD <- readRDS(system.file("extdata", "PAD.train_20200110.rds", package = "GSClassifier")) 
##   ImmuneSubtype <- readRDS(system.file("extdata", "ImmuneSubtype.rds", package = "GSClassifier"))
```



# Submit a GSClassifier model

Currently, the models and related product environment had been integrated into a `list` object. Let's take `PAD.train_20210110`(also called `PADi`) as an example.


```r
PADi <- readRDS(system.file("extdata", "PAD.train_20200110.rds", package = "GSClassifier")) 
```


This picture shows the sub-objects of `PADi`:

![](https://raw.githubusercontent.com/wiki/huangwb8/GSClassifier/GSClassifier-model.jpg)

As shown, a typical `GSClassifier` model is consist of several parts (with different colors in the picture):

+ `ens`: 
  + `Repeat`: productive parameters of `GSClassifier` models
  + `Model`: `GSClassifier` models. Here, `PADi` had 20 models from different subs of the training cohorts
+ `scaller`: 
  + `Repeat`: productive parameters of the `scaller` model, which was used for `BestCall` calling
  + `Model`: the `scaller` model
+ `geneAnnotation`: a data frame containing gene annotation information
+ `geneSet`: a list contains several gene sets

You could assemble your model like:

```
model <- list()

# bootstrap models based on the training cohort
model[['ens']] <- <Your model for subtypes calling>

# Scaller model
model[['scaller']] <- <Your scaller for BestCall calling>

# a data frame contarining gene annotation for IDs convertion
model[['geneAnnotation']] <- <Your gene annotation>

# Your gene sets
model[['geneSet']] <- <Your gene sets>

saveRDS(model, 'your-model.rds')

```

More information of model establishment, please go to [here](https://github.com/huangwb8/GSClassifier/wiki/Model-establishment) or [here](http://htmlpreview.github.io/?https://raw.githubusercontent.com/wiki/huangwb8/GSClassifier/Model-establishment.html).

If you want to summit it to `GSClassifier`, you would become a contributor of the project. Then, just put the model (`.rds`) in the `inst/extdata` path of `GSClassifier`. After audit, your model would be available for the users.

The quality control of the model (used field, prediction capacity, et al) should be carefully considered, although without some strict rules. Some basic information have better being integrated when summiting a new model. For users, they have to noticed that `GSClassifier` just provide more choices for them, not some gold standards.


# Gene ID convertion

For convenience, we provided a general gene annotation for different genomics:


```r
gga <- readRDS(system.file("extdata", "general-gene-annotation.rds", package = "GSClassifier"))
names(gga)
```

```
## [1] "hg38" "hg19" "mm10"
```
Have a look of `hg38`:


```r
hg38 <- gga$hg38
head(hg38)
```

```
##           ENSEMBL       SYMBOL  ENTREZID
## 1 ENSG00000223972      DDX11L1 100287102
## 3 ENSG00000227232       WASH7P      <NA>
## 4 ENSG00000278267    MIR6859-1 102466751
## 5 ENSG00000243485 RP11-34P13.3      <NA>
## 6 ENSG00000284332    MIR1302-2 100302278
## 7 ENSG00000237613      FAM138A    645520
```

With this kind of data, it's simple to customize your own gene annotation (take `PADi` as examples):


```r
tGene <- as.character(unlist(PADi$geneSet))
geneAnnotation <- hg38[hg38$ENSEMBL %in% tGene, ]
dim(geneAnnotation)
```

```
## [1] 32  3
```

Have a check:


```r
head(geneAnnotation)
```

```
##              ENSEMBL SYMBOL ENTREZID
## 353  ENSG00000171608 PIK3CD     5293
## 1169 ENSG00000134686   PHC2     1912
## 2892 ENSG00000134247 PTGFRN     5738
## 3855 ENSG00000117090 SLAMF1     6504
## 3858 ENSG00000117091   CD48      962
## 4043 ENSG00000198821  CD247      919
```

Also, we provide a function called `convert` to do gene ID convertion.


```r
GSClassifier::convert(c('GAPDH','TP53'), 'SYMBOL', 'ENSEMBL', hg38)
```

```
## [1] "ENSG00000111640" "ENSG00000141510"
```


:cupid: Welcome your contributions!

<p align="center">
<a href="https://github.com/huangwb8/GSClassifier"><img src="https://github.com/huangwb8/test_file/blob/master/GSClassifier/backgroud_for_GS_2.jpg?raw=true" width="900"> </a>
</p>
