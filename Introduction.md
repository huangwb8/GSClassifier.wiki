# Basic information

+ [**GSClassifier**](https://github.com/huangwb8/GSClassifier) is an R-based Comprehensive Classification Tool for category subtypes modeling and personalized  calling based on pure transcriptomics.
+ **GSClassifier** originates from [ImmuneSubtypeClassifier](https://github.com/CRI-iAtlas/ImmuneSubtypeClassifier), an R package for classification of PanCancer immune subtypes based on the work of Thorsson et al. [1,2] Although core source codes are still retained, the frameworks of them had changed for engineering optimization.
+ As an optimized derivative, there are lots of surprising features in **GSClassifier** as following: 
  + Available for modeling and calling of brand-new `gene expression profiles (GEP)-based subtypes` in any diseases (cancers)
  + No limitation of the amount of `gene signatures` or `subtypes`
  + `Normalization insensitive` due to the use of the individual gene rank matrix
  + More ensemble and repeatable model establishment process
  + More compatibilities in input formats
  + More optimizations in the parallel computing
  + New useful functions as supplements

# License

**GSClassifier** is released under the Apache-2.0 license. See [LICENSE](https://github.com/huangwb8/GSClassifier/blob/master/license.txt) for details.

# Reference

1. Thorsson V, Gibbs D L, Brown S D, et al. The Immune Landscape of Cancer[J]. Immunity, 2018, 48(4): 812-830 e814.
2. Gibbs D L J B. Robust classification of Immune Subtypes in Cancer[J]. 2020

