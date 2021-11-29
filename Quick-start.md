## About

-   Although the potential of pan-disease analysis,
    [GSClassifier](https://github.com/huangwb8/GSClassifier) was
    primarily developed for clinical-level immune subtypes of gastric
    cancer (GC). Currently, only the so-called `PAD` subtypes and `PADi`
    for GC were supported.
-   We would try to support more cancer types in the future as possible.
    More details in [Plans in the
    future](https://github.com/huangwb8/GSClassifier/wiki/plan) section.
-   Gibbs' six PanCancer immune subtypes based on five gene signatures
    (485 genes) could also be called in `GSClassifier`, with a
    pre-trained model from the
    [ImmuneSubtypeClassifier](https://github.com/CRI-iAtlas/ImmuneSubtypeClassifier)
    package. If you use their jobs, please cite their jobs (see
    [references](https://github.com/huangwb8/GSClassifier/wiki/Introduction#Reference)).

## Data

To lower the learning cost of `GSClassifier`, we provides some test
data.

    library(GSClassifier)
    testData <- readRDS(system.file("extdata", "testData.rds", package = "GSClassifier"))

Explore the `testData`:

    names(testData)
    
    ## [1] "Kim2018_3"              "PanSTAD_phenotype_part" "PanSTAD_expr_part"

## PAD

### Preparation of the test data :

load phenotype data

    design <- testData$PanSTAD_phenotype_part
    table(design$Dataset)
    
    ## 
    ##  GSE13861  GSE13911  GSE15459  GSE22377  GSE26899  GSE26901  GSE29272  GSE51105 
    ##        65        39       192        43        96       108       134        94 
    ##  GSE54129  GSE57303  GSE62254  GSE65801  GSE84437 TCGA-STAD 
    ##       111        70       300        32       433       372

load target sample IDs in a dataset from `GSE54129`:

    target_ID <- design$ID[design$Dataset %in% 'GSE54129']
    expr <- testData$PanSTAD_expr_part[,target_ID]
    head(expr[,1:10])
    
    ##                 GSM1308413 GSM1308414 GSM1308420 GSM1308423 GSM1308424
    ## ENSG00000122122   7.888349   7.623663   8.334037   7.583756   7.405307
    ## ENSG00000117091   7.051760   6.217445   6.617520   6.417768   6.283274
    ## ENSG00000163219   6.056472   5.681844   5.975842   5.758633   5.596009
    ## ENSG00000136167   9.322191   8.765794   9.118517   8.922665   9.108516
    ## ENSG00000005844   7.119594   6.023631   7.331588   6.131785   6.417568
    ## ENSG00000123338   7.204051   6.925328   7.050288   6.991061   6.919277
    ##                 GSM1308428 GSM1308430 GSM1308436 GSM1308443 GSM1308445
    ## ENSG00000122122   8.231221   7.854973   7.948815   7.252104   7.333047
    ## ENSG00000117091   5.748114   6.357693   6.853681   6.275581   5.945160
    ## ENSG00000163219   5.615433   5.876358   5.988309   5.687177   5.919989
    ## ENSG00000136167   7.793852   9.384929   9.165664   8.738851   8.946330
    ## ENSG00000005844   6.633554   6.760080   7.170302   6.350226   6.627745
    ## ENSG00000123338   7.049000   7.472114   7.162380   6.948979   6.892098

### Unsupervised clustering

    res_pad <- PAD(
      expr = expr,
      cluster.method = "ward.D2",
      extra.annot = NULL,
      plot.title = 'PAD test',
      subtype = "PAD.train_20200110",
      verbose = T
    )
    
    ## Use default PIAM... 
    ## Use default PIDG... 
    ## Gene match: 100%.

![](Quick-start_files/figure-markdown_strict/unnamed-chunk-5-1.png)

    ## Done!

### Of note

-   Although some methods to convert gene IDs, it’s strongly recommanded
    that the gene type of `expr` should be alway the same, such as
    ENSEMBL genes (ENSG00000111640 for GAPDH, for examples).

-   `PAD` function is only for datasets with lots of samples for its
    classification process depends on unsupervised clusting.

-   `PAD` is population-dependent and non-personalized.

-   You could try random forest classification based on the
    `randomForest` package or other methods in `stats::hclust`.

## PADi

-   In `GSClassifier`, `PADi` is a pre-trained out-of-the-box model for
    GC personalized PAD subtypes calling.

-   During the sutype calling, the gene rank relations based on
    individuals instead of the relative values across samples would be
    used. Thus, you don’t have to do batch normalization even though the
    data (the `X` input) come from multiple cohorts or platform.

-   More limitations were discussed in our paper that you had better
    know.

In this section, we would showed how to use `PADi` series: `PADi`,
`callEnsemble`, and `parCallEnsemble` functions.

### Preparation of the test data :

     X <- testData$Kim2018_3
     head(X)
    
    ##                   PB-16-002   PB-16-003   PB-16-004
    ## ENSG00000121410  0.07075272 -2.08976724 -1.43569557
    ## ENSG00000148584 -1.49631022 -0.23917056  0.94827471
    ## ENSG00000175899 -0.77315329  0.52163146  0.91264015
    ## ENSG00000166535 -0.28860715 -0.45964255 -0.38401295
    ## ENSG00000256069 -0.25034243  0.06863867  0.14429081
    ## ENSG00000184389  0.08215945 -0.05966481  0.04937924

### Method 1: use a specific function called `PADi`

    res_padi <- PADi(X = X, verbose = F)
    
    ##  Use PAD.train_20200110 classifier...
    
    ##  **************************************
    
    ##      Gene Match Error Report
    
    ## 
    
    ##    percent missing genes: 0
    
    ## 
    
    ##  **************************************
    
    ##  All done!

Check results:

    head(res_padi)
    
    ##   SampleIDs BestCall BestCall_Max           1          2          3         4
    ## 1 PB-16-002        4            4 0.023372779 0.02631794 0.04864784 0.3336484
    ## 2 PB-16-003        4            4 0.007271698 0.08650742 0.01974812 0.9530730
    ## 3 PB-16-004        4            4 0.011559768 0.02922151 0.09018894 0.8649045

Actually, `PADi` is exactly based on a general function called
`callEnsemble`.

### Method 2: use `callEnsemble`

    res_padi <- callEnsemble(
        X = X,
        ens = NULL,
        geneAnnotation = NULL,
        geneSet = NULL,
        scaller = NULL,
        geneid = "ensembl",
        subtype = "PAD.train_20200110",
        verbose = F
      )
    
    ##  Use PAD.train_20200110 classifier...
    
    ##  **************************************
    
    ##      Gene Match Error Report
    
    ## 
    
    ##    percent missing genes: 0
    
    ## 
    
    ##  **************************************
    
    ##  All done!

Check results:

    head(res_padi)
    
    ##   SampleIDs BestCall BestCall_Max           1          2          3         4
    ## 1 PB-16-002        4            4 0.023372779 0.02631794 0.04864784 0.3336484
    ## 2 PB-16-003        4            4 0.007271698 0.08650742 0.01974812 0.9530730
    ## 3 PB-16-004        4            4 0.011559768 0.02922151 0.09018894 0.8649045

### Method 3: Parallel strategy for PADi

-   Sometimes, the number of patients could be huge (hundreds or even
    tens of thousands). Thus, the parallel computing (Windows or Linux
    pass; not tested in Mac or other OS) was also developed in the
    current version.

-   the parameter `numCores` was used to control the No. of CPU for
    computing (depends on your CPU parameters).

<!-- -->

    # No run for the tiny test data. With errors.
    
    # Method 1:
    res_padi <- PADi(X = X, verbose = F, numCores = 4)
    
    # Method 2: 
    res_padi <- parCallEnsemble(
      X = X,
      ens = NULL,
      geneAnnotation = NULL,
      geneSet = NULL,
      scaller = NULL,
      geneids = 'ensembl',
      subtype = 'PAD.train_20200110',
      verbose = T,
      numCores = 4)

### Method 4: single sample subtype calling

In clinical practice, the single sample subtype calling might be one of
the most common application scenarios, which is also supported by the
`PADi` and `callEnsemble` function.

We produce the data of an individual

    X_ind <- X[,1]; names(X_ind) <- rownames(X)
    head(X_ind)
    
    ## ENSG00000121410 ENSG00000148584 ENSG00000175899 ENSG00000166535 ENSG00000256069 
    ##      0.07075272     -1.49631022     -0.77315329     -0.28860715     -0.25034243 
    ## ENSG00000184389 
    ##      0.08215945

It can also be another format:

    X_ind <- as.matrix(X[,1]); rownames(X_ind) <- rownames(X)
    head(X_ind)
    
    ##                        [,1]
    ## ENSG00000121410  0.07075272
    ## ENSG00000148584 -1.49631022
    ## ENSG00000175899 -0.77315329
    ## ENSG00000166535 -0.28860715
    ## ENSG00000256069 -0.25034243
    ## ENSG00000184389  0.08215945

Similar to multiples sample calling, just:

    res_padi <- PADi(X = X_ind, verbose = F)
    
    ##  **************************************
    
    ##      Gene Match Error Report
    
    ## 
    
    ##    percent missing genes: 0
    
    ## 
    
    ##  **************************************
    
    ##  All done!

check results:

    head(res_padi)
    
    ##   SampleIDs BestCall BestCall_Max          1          2          3         4
    ## 1    target        4            4 0.02337278 0.02631794 0.04864784 0.3336484

Alternative choice:

    res_padi <- callEnsemble(
        X = X_ind,
        ens = NULL,
        geneAnnotation = NULL,
        geneSet = NULL,
        scaller = NULL,
        geneid = "ensembl",
        subtype = "PAD.train_20200110",
        verbose = F
      )
    
    ##  **************************************
    
    ##      Gene Match Error Report
    
    ## 
    
    ##    percent missing genes: 0
    
    ## 
    
    ##  **************************************
    
    ##  All done!

Check the results

    head(res_padi)
    
    ##   SampleIDs BestCall BestCall_Max          1          2          3         4
    ## 1    target        4            4 0.02337278 0.02631794 0.04864784 0.3336484

### Of note

-   In the results of `PADi`, two types of subtypes (`BestCall` and
    `BestCall_Max`) were integrated. `BestCall` was predicted based on a
    xgboost-trained model based on prior knowlege of `PAD` subtypes and
    the possibility matrix (columns 4 to 7 of four-subtype calling, for
    example), while `BestCall_Max` was predicted via maximum strategy.
    You should use THE SAME ONE in a specific practice no matter which
    one you use.

-   `PADi` is individual-dependent and personalized, which means that
    the result of subtype calling doesn’t depend on the data of others.
