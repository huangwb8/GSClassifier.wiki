
## About

Sometimes, researchers might have their own gene signatures and know how many subtypes they want to call before (based on some knowledges). Gratifyingly, comprehensive functions were also provided in `GSClassifier`. In this section, we would show how to build a `GSClassifier` model like `PADi`.


## Data preparation

> Note: The test data is only for the demonstration of the modeling

Load packages: 


```r
library(GSClassifier)
library(plyr)
library(dplyr)
```

Load data: 


```r
testData <- readRDS(system.file("extdata", "testData.rds", package = "GSClassifier"))
expr <- testData$PanSTAD_expr_part
design <- testData$PanSTAD_phenotype_part
design$platform[is.na(design$platform)] <- 'RNA-Seq' # For TCGA-STAD
```

Select training and testing cohorts across different platforms and `PAD subtypes` from `PAD` function:


```r
modelInfo <- modelData(
    design,
    id.col = "ID",
    variable = c("platform", "PAD_subtype"),
    Prop = 0.7,
    seed = 145
  )
```

Check the result `modelInfo`: 


```r
names(modelInfo)
```

```
## [1] "Repeat" "Data"
```

```r
head(modelInfo$Data$Train)
```

```
##                    ID  Dataset PAD_subtype PIAM_subtype PIDG_subtype platform
## GSM1606509 GSM1606509 GSE65801       PAD-I         high         high GPL14550
## GSM1606517 GSM1606517 GSE65801       PAD-I         high         high GPL14550
## GSM1606503 GSM1606503 GSE65801       PAD-I         high         high GPL14550
## GSM1606525 GSM1606525 GSE65801       PAD-I         high         high GPL14550
## GSM1606511 GSM1606511 GSE65801       PAD-I         high         high GPL14550
## GSM1606527 GSM1606527 GSE65801       PAD-I         high         high GPL14550
```

```r
head(modelInfo$Data$Valid)
```

```
##                    ID  Dataset PAD_subtype PIAM_subtype PIDG_subtype platform
## GSM2235558 GSM2235558 GSE84437       PAD-I         high         high  GPL6947
## GSM2235561 GSM2235561 GSE84437      PAD-II         high          low  GPL6947
## GSM2235562 GSM2235562 GSE84437      PAD-IV          low          low  GPL6947
## GSM2235563 GSM2235563 GSE84437      PAD-IV          low          low  GPL6947
## GSM2235564 GSM2235564 GSE84437      PAD-IV          low          low  GPL6947
## GSM2235567 GSM2235567 GSE84437      PAD-IV          low          low  GPL6947
```

Get training data `Xs` and `Ys`: 


```r
Xs <- expr[,modelInfo$Data$Train$ID]
y <- modelInfo$Data$Train
y <- y[colnames(Xs),]
Ys <- ifelse(y$PAD_subtype == 'PAD-I',1,ifelse(y$PAD_subtype == 'PAD-II',2,ifelse(y$PAD_subtype == 'PAD-III',3,ifelse(y$PAD_subtype == 'PAD-IV',4,NA))))
```

Have a check:


```r
 table(Ys)/length(Ys)
```

```
## Ys
##         1         2         3         4 
## 0.1010169 0.2474576 0.1694915 0.4820339
```

Other parameteres for modeling:


```r
# build 20 models
n=20 

# In every model, 70% samples in the training cohort would be selected. 
sampSize=0.7

# Seed for sampling
sampSeed = 2020

# A vector for gene rank estimation
breakVec=c(0, 0.25, 0.5, 0.75, 1.0)
  
# Use 80% most variable gene & gene-pairs for modeling
ptail=0.8/2

# No. of CPU for parallel computing. The optimized value depends on your CPU and RAM
numCores = 20

# parameters for xGboost
params=list(max_depth = 5,
            eta = 0.5,
            nrounds = 100,
            nthread = 10,
            nfold=5)

# Caret process for automatic optimized parameter selection. Beta version and not used in the current package
caret.seed = 105
```


## Fitting models


First, select expression data based on \<Your gene sets\>: 

```
tGene = as.character(unlist(<Your gene sets>))
Xs = Xs[tGene,]

```

Here is the basic configuration of my linux server: 

```
Linux 5.4.0-050400-generic #201911242031 SMP Mon Nov 25 01:35:10 UTC 2019 x86_64 x86_64 x86_64 GNU/Linux

64G ECC RAM

48 cores  Intel(R) Xeon(R) CPU E5-2678 v3 @ 2.50GHz

```

In the practice of `PADi`, Setting `numCores=20` could have a satisfied speed of modeling. 


```
user   system  elapsed 
1.273  0.849   163.963

```


Next, modeling via the `fitEnsembleModel` function, which is always with parallel computing. This step is usually time-consuming and with lots of modeling information in the console: 

```
system.time(
  res <- fitEnsembleModel(Xs,
                          Ys,
                          geneSet = <Your gene sets>,
                          n = n,
                          sampSize = sampSize,
                          sampSeed = sampSeed ,
                          breakVec = breakVec,
                          params = params,
                          ptail = ptail,
                          caret.seed =  caret.seed,
                          numCores = numCores)
)

# You should save it for convenience
saveRDS(res,'<your path>/train_ens.rds')

```

Next, The Scaller for the training cohort (for `BestCall` based on the `probability matrix`). Here, `scaller=NULL` would cause an `NA` value of `BestCall` col. It's not a big deal, because the `probability matrix` is the information we need.


```
# Time-consuming modeling
resTrain <- parCallEnsemble(X = Xs,
                            ens = res$Model,
                            geneAnnotation = l$geneAnnotation,
                            geneSet = <Your gene sets>,
                            scaller = NULL,
                            geneids = "ensembl",
                            subtype = NULL,
                            numCores = numCores)

# xgboost via best interation
library(xgboost)
dtrain <- xgb.DMatrix(as.matrix(resTrain[4:7]), label = Ys-1)

cvRes <- xgb.cv(data = dtrain,
                nrounds=100,
                nthread=10,
                nfold=5,
                max_depth=5,
                eta=0.5,
                early_stopping_rounds=100,
                num_class = 4,
                objective = "multi:softmax")

# xgboost via best interation
bst <- xgboost(data = dtrain,
               max_depth=5,
               eta=0.5,
               nrounds = cvRes$best_iteration,
               nthread=10,
               num_class = 4,
               objective = "multi:softmax")
Ys_pred <- predict(bst, as.matrix(resTrain[4:7])) + 1
mean(Ys_pred == Ys) # Prediction rates

# Ensemble results
scaller.train <- list(
      Repeat = list(
        data = dtrain,
        max_depth=5,
        eta=0.5,
        nrounds = cvRes$best_iteration,
        nthread=10,
        num_class = 4,
        objective = "multi:softmax"
      ), 
      Model = bst
    )

```

Finaly, save the whole model:


> For more information of `geneAnnotation`, you could see [For developers_Gene ID convertion](https://github.com/huangwb8/GSClassifier/wiki/Advanced-development#Gene-ID-convertion) section for assistance.

```
l.train <- list()

# bootstrap models based on the training cohort
l.train[['ens']] <- res 

# Scaller model
l.train[['scaller']] <- scaller.train 

# a data frame contarining gene annotation for IDs convertion
l.train[['geneAnnotation']] <- <Your gene annotation>

# Your gene sets
l.train[['geneSet']] <- <Your gene sets>

# Save it for downstream analysis
saveRDS(l.train,'<Your path>/train.rds')
```

You can take a look at the `PAD.train_20200110` model (`PADi`). You have to make your model frame similar to the `PAD.train_20200110` model.


```r
l.train <- readRDS(system.file("extdata", "PAD.train_20200110.rds", package = "GSClassifier"))
names(l.train)
```

```
## [1] "ens"            "scaller"        "geneAnnotation" "geneSet"
```


## Calling subtypes

Supposed that you had got a `GSClassifier` model, next you want to use it for personalized subtype calling.

Just:


```
# Load your model
l <- readRDS('<Your path>/train.rds')

# subtype calling
res_i = callEnsemble(
  X,
  ens = l$ens$Model,
  geneAnnotation = l$geneAnnotation,
  geneSet = l$geneSet,
  scaller = l$scaller$Model,
  geneid = <ID type of your training data>,
  subtype = NULL,
  verbose = T
)

```

The usage of `parCallEnsemble` (for huge amount of samples) is similar.





