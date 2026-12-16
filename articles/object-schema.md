# Carnation object schema

In this article, we describe the structure of objects compatible with
`carnation` and discuss some associated details and requirements.

`carnation` supports two forms of nested list objects: a raw and a
native form.

- *Raw object*: This is a simplified object that users can build
  programmatically. After loading into `carnation`, this is converted
  into the native format after some pre-processing and validation steps.

- *Native object*: This is a pre-processed version of a raw object used
  internally by `carnation`, containing some additional elements.

## Raw object

The raw carnation object is a nested list with the following required
elements:

- `res_list`: (required) nested R list with DE results.
- `dds_list`: (required) list of `DESeqDataSet` objects with counts.

Both the above are used for showing differential expression tables and
plots.

Below we show an example `res_list` object with 3 DE results and the
associated `dds_list` object with 2 counts matrices. For this and
subsequent examples, details are shown using output from the R function
[`str()`](https://rdrr.io/r/utils/str.html).

\
[`str`](https://rdrr.io/r/utils/str.html)`(``res_list``, max.level``=``2``)`

    ## List of 3
    ##  $ mutant_vs_wt          :List of 3
    ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
    ##   ..$ dds  : chr "main"
    ##   ..$ label: chr "mutant vs wild-type"
    ##  $ mutant_vs_wt_lfc2     :List of 3
    ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
    ##   ..$ dds  : chr "main"
    ##   ..$ label: chr "mutant vs wild-type, log2FoldChange > 2"
    ##  $ mutant_vs_wt_nooutlier:List of 3
    ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
    ##   ..$ dds  : chr "main_nooutlier"
    ##   ..$ label: chr "mutant vs wild-type"

\
[`str`](https://rdrr.io/r/utils/str.html)`(``dds_list``, max.level``=``2``)`

    ## List of 2
    ##  $ main          :Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##  $ main_nooutlier:Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots

*Notes:*

- Each element of the res_list object is a list with three elements:
  `res`, `dds`, `label`.

  - `res` can be a `DESeqResults` object (output by
    *[DESeq2](https://bioconductor.org/packages/3.20/DESeq2)*) or an R
    `data.frame` with results from
    *[DESeq2](https://bioconductor.org/packages/3.20/DESeq2)*,
    *[edgeR](https://bioconductor.org/packages/3.20/edgeR)*, or
    *[limma](https://bioconductor.org/packages/3.20/limma)*.
  - `dds` is a string that maps to `dds_list` names to associate the DE
    result with a counts matrix. This allows multiple contrasts to share
    the same DESeqDataSet object without duplicating data.
  - `label` is a human-readable label of the DE result.

The raw carnation object can also have the following optional elements:

- `enrich_list`: nested list containing functional enrichment (FE)
  results, with ‘comparison’, ‘effect/direction’ and ‘ontology’ layers.
  These are used in the functional enrichment module to generate tables
  and plots.

\
[`str`](https://rdrr.io/r/utils/str.html)`(``enrich_list``, max.level``=``3``)`

    ## List of 3
    ##  $ mutant_vs_wt          :List of 2
    ##   ..$ up  :List of 2
    ##   .. ..$ BP:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##   .. ..$ CC:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##   ..$ down:List of 2
    ##   .. ..$ BP:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##   .. ..$ CC:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##  $ mutant_vs_wt_nooutlier:List of 1
    ##   ..$ changed:List of 2
    ##   .. ..$ BP:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##   .. ..$ CC:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##  $ mutant_vs_wt_cluster2 :List of 2
    ##   ..$ res: chr "mutant_vs_wt"
    ##   ..$ up :List of 2
    ##   .. ..$ BP:Formal class 'enrichResult' [package "DOSE"] with 15 slots
    ##   .. ..$ CC:Formal class 'enrichResult' [package "DOSE"] with 15 slots

*Notes:*

- FE results stored in the ‘leaf’ ontology layer (e.g. ‘BP’, ‘CC’ above)
  can be `enrichResult` or `gseaResult` objects from
  *[clusterProfiler](https://bioconductor.org/packages/3.20/clusterProfiler)*
  or plain R `data.frame` objects containing the corresponding results
  table.

- The names of the ‘direction’ or ‘ontology’ levels can be arbitrary
  strings.

- Names of `enrich_list` can map directly to `res_list` names.
  Otherwise, the FE result must have a special ‘res’ key that maps to
  `res_list` names. This functionality allows many-to-one mappings of FE
  to DE results.

  - For instance, let’s say multiple FE results are derived from a
    single DE result ‘comparison_A’, e.g. from multiple co-expressed
    gene clusters ‘clusterX’, ‘clusterY’ or from different signficance
    thresholds, e.g. log2foldChange \> 1 or 0.

  - In this situation, FE results corresponding to each such gene set
    can be named accordingly, e.g. ‘comparison_A_clusterX’ or
    ‘comparison_A_lfc1’, etc, and the ‘res’ key for these should be set
    to ‘comparison_A’. As a consequence, fold-changes from
    ‘comparison_A’ will be used in FE plots for each of the associated
    FE results.

  - In the above example, *mutant_vs_wt_cluster2* and *mutant_vs_wt* FE
    results both come from the comparison ‘mutant_vs_wt’. So we set
    ‘res’ = ‘mutant_vs_wt’, and thereby link both these FE results to
    the same DE comparison (*’mutant_vs_wt*’).

- `degpatterns_list`: list containing pattern analysis results. This is
  used in the gene patterns module to display plots.

\
[`str`](https://rdrr.io/r/utils/str.html)`(``degpatterns_list``, max.level``=``2``, give.attr``=``FALSE``)`

    ## List of 1
    ##  $ main:List of 8
    ##   ..$ df        :'data.frame':   674 obs. of  2 variables:
    ##   ..$ pass      : int [1:8] 1 2 3 4 5 6 7 8
    ##   ..$ dend      : logi NA
    ##   ..$ hr        :List of 7
    ##   ..$ normalized:'data.frame':   5392 obs. of  51 variables:
    ##   ..$ summarise : tibble [64 × 6] (S3: tbl_df/tbl/data.frame)
    ##   ..$ raw       :'data.frame':   5392 obs. of  13 variables:
    ##   ..$ counts    : int [1:5392, 1:8] 1424 81 64 113 1815 494 4986 597 322 268 ...

*Notes:*

- Elements of the degpatterns_list object can be output from
  `degPatterns()` in
  *[DEGreport](https://bioconductor.org/packages/3.20/DEGreport)* (as
  above) or plain R `data.frame` objects with normalized counts and a
  *‘cluster’* column to group genes. Here is a minimal example of such a
  `data.frame`:

- Elements of `degpatterns_list` can be output from `degPatterns()` in
  *[DEGreport](https://bioconductor.org/packages/3.20/DEGreport)* or
  plain R data frames with gene symbols in ‘genes’, normalized counts in
  ‘value’ and a ‘cluster’ column or column names with ‘cutoff’ as a
  prefix. If the table includes a ‘sample’ column, its IDs must match
  sample IDs in `dds_list`. In the grouped example below, ‘value’
  supplies the y-axis and ‘cell’ and ‘dex’ are available for the x-axis
  and color.

\
`min_cols`` ``<-`` `[`c`](https://rdrr.io/r/base/c.html)`(``'genes'``, ``'merge'``, ``'value'``, ``'cell'``, ``'dex'``, ``'cluster'``)`\
[`head`](https://rdrr.io/r/utils/head.html)`(``degpatterns_list``[[``1``]``]``$``normalized``[``, ``min_cols``]``)`

    ##             genes       merge      value   cell   dex cluster
    ## 1 ENSG00000003402 untrtN61311 -0.8848694 N61311 untrt       1
    ## 2 ENSG00000004799 untrtN61311 -0.7378470 N61311 untrt       2
    ## 3 ENSG00000005471 untrtN61311  1.4457681 N61311 untrt       3
    ## 4 ENSG00000006283 untrtN61311  0.9101767 N61311 untrt       4
    ## 5 ENSG00000008256 untrtN61311 -0.8947261 N61311 untrt       1
    ## 6 ENSG00000008311 untrtN61311 -0.7980018 N61311 untrt       1

- `rld_list`: (optional) list containing normalized counts. This is used
  for some gene plots (when normalization is set to “vst”), PCA plots,
  and heatmaps.

\
[`str`](https://rdrr.io/r/utils/str.html)`(``rld_list``, max.level``=``2``)`

    ## List of 2
    ##  $ main          :Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots
    ##  $ main_nooutlier:Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots

*Notes:*

- `rld_list` names must directly match `dds_list`
- If not specified, carnation internally generates rld_list directly
  from `dds_list` using
  `DESeq2::varianceStabilizingTransformation(..., blind=TRUE)`
- Users can also supply normalized counts from an alternate source. For
  example, `rld_list` can contain normalized counts from *salmon*, while
  `dds_list` can contain counts from `featureCounts`. Then, users can
  compare the effect of count estimation methods in the gene plot by
  switching the normalization input from ‘library-size’ to ‘vst’ (Note
  that, these alternate sources will be still labeled “vst” in the
  “normalization” dropdown menu).

A full raw object can be built from the pieces described above using
[`validate_carnation_object()`](https://nichd-bspc.github.io/carnation/reference/validate_carnation_object.md):

\
`validated_obj`` ``<-`` ``carnation``::`[`validate_carnation_object`](https://nichd-bspc.github.io/carnation/reference/validate_carnation_object.md)`(`\
`  res_list``=``res_list``, ``# required`\
`  dds_list``=``dds_list``, ``# required`\
`  rld_list``=``rld_list``, ``#optional`\
`  enrich_list``=``enrich_list``, ``# optional`\
`  degpatterns``=``degpatterns_list`` ``# optional`\
`)`

And this is what it looks like:

\
[`str`](https://rdrr.io/r/utils/str.html)`(``validated_obj``, max.level``=``2``)`

    ## List of 7
    ##  $ res_list   :List of 3
    ##   ..$ mutant_vs_wt          :List of 3
    ##   ..$ mutant_vs_wt_lfc2     :List of 3
    ##   ..$ mutant_vs_wt_nooutlier:List of 3
    ##  $ dds_list   :List of 2
    ##   ..$ main          :Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##   ..$ main_nooutlier:Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##  $ rld_list   :List of 2
    ##   ..$ main          :Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots
    ##   ..$ main_nooutlier:Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots
    ##  $ labels     :List of 3
    ##   ..$ mutant_vs_wt          : chr "mutant vs wild-type"
    ##   ..$ mutant_vs_wt_lfc2     : chr "mutant vs wild-type, log2FoldChange > 2"
    ##   ..$ mutant_vs_wt_nooutlier: chr "mutant vs wild-type"
    ##  $ dds_mapping:List of 3
    ##   ..$ mutant_vs_wt          : chr "main"
    ##   ..$ mutant_vs_wt_lfc2     : chr "main"
    ##   ..$ mutant_vs_wt_nooutlier: chr "main_nooutlier"
    ##  $ enrich_list:List of 3
    ##   ..$ mutant_vs_wt          :List of 3
    ##   ..$ mutant_vs_wt_nooutlier:List of 2
    ##   ..$ mutant_vs_wt_cluster2 :List of 2
    ##  $ degpatterns:List of 1
    ##   ..$ main:'data.frame': 5392 obs. of  51 variables:

## Native object

Carnation internally uses a ‘native’ form of the above raw object,
pre-processed to make it easier to handle within the app context and
containing some additional elements. A raw object loaded into the app is
automatically converted into the native form and can be saved to disk
using the ‘Save object’ button in the app header panel.

A native object can also be generated beforehand by running
[`make_final_object()`](https://nichd-bspc.github.io/carnation/reference/make_final_object.md):

\
`native_obj`` ``<-`` ``carnation``::`[`make_final_object`](https://nichd-bspc.github.io/carnation/reference/make_final_object.md)`(``validated_obj``)`

    ## Warning in DESeqDataSet(se, design = design, ignoreRank): 1084 duplicate
    ## rownames were renamed by adding numbers

This is what the `native_obj` looks like:

\
[`str`](https://rdrr.io/r/utils/str.html)`(``native_obj``, max.level``=``2``)`

    ## List of 9
    ##  $ res        :List of 3
    ##   ..$ mutant_vs_wt          :'data.frame':   15272 obs. of  8 variables:
    ##   ..$ mutant_vs_wt_lfc2     :'data.frame':   15272 obs. of  8 variables:
    ##   ..$ mutant_vs_wt_nooutlier:'data.frame':   15272 obs. of  8 variables:
    ##  $ dds        :List of 2
    ##   ..$ main          :Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##   ..$ main_nooutlier:Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##  $ rld        :List of 2
    ##   ..$ main          :Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots
    ##   ..$ main_nooutlier:Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots
    ##  $ labels     :List of 3
    ##   ..$ mutant_vs_wt          : chr "mutant vs wild-type"
    ##   ..$ mutant_vs_wt_lfc2     : chr "mutant vs wild-type, log2FoldChange > 2"
    ##   ..$ mutant_vs_wt_nooutlier: chr "mutant vs wild-type"
    ##  $ dds_mapping:List of 3
    ##   ..$ mutant_vs_wt          : chr "main"
    ##   ..$ mutant_vs_wt_lfc2     : chr "main"
    ##   ..$ mutant_vs_wt_nooutlier: chr "main_nooutlier"
    ##  $ enrich     :List of 3
    ##   ..$ mutant_vs_wt          :List of 3
    ##   ..$ mutant_vs_wt_nooutlier:List of 2
    ##   ..$ mutant_vs_wt_cluster2 :List of 2
    ##  $ degpatterns:List of 1
    ##   ..$ main:'data.frame': 5392 obs. of  52 variables:
    ##  $ all_dds    :Formal class 'DESeqDataSet' [package "DESeq2"] with 8 slots
    ##  $ all_rld    :Formal class 'DESeqTransform' [package "DESeq2"] with 6 slots

The native carnation object contains the following elements:

- `res`: list of DE results (‘res’ elements of raw `res_list`)
- `labels`: list of strings with DE results labels (‘label’ elements of
  raw `res_list`)
- `dds_mapping`: list mapping DE results to dds_list objects (‘dds’
  elements of raw `res_list`)

*Notes:*

- The above three objects are the result of effectively ‘unrolling’ the
  raw res_list. Below we show the raw res_list from the example above
  and its corresponding native object components:

  *Raw object:*

  \
  [`str`](https://rdrr.io/r/utils/str.html)`(``res_list``, max.level``=``2``)`

      ## List of 3
      ##  $ mutant_vs_wt          :List of 3
      ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
      ##   ..$ dds  : chr "main"
      ##   ..$ label: chr "mutant vs wild-type"
      ##  $ mutant_vs_wt_lfc2     :List of 3
      ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
      ##   ..$ dds  : chr "main"
      ##   ..$ label: chr "mutant vs wild-type, log2FoldChange > 2"
      ##  $ mutant_vs_wt_nooutlier:List of 3
      ##   ..$ res  :Formal class 'DESeqResults' [package "DESeq2"] with 7 slots
      ##   ..$ dds  : chr "main_nooutlier"
      ##   ..$ label: chr "mutant vs wild-type"

  *Native object:*

  \
  [`str`](https://rdrr.io/r/utils/str.html)`(``native_obj``$``res``, max.level``=``1``)`

      ## List of 3
      ##  $ mutant_vs_wt          :'data.frame':    15272 obs. of  8 variables:
      ##  $ mutant_vs_wt_lfc2     :'data.frame':    15272 obs. of  8 variables:
      ##  $ mutant_vs_wt_nooutlier:'data.frame':    15272 obs. of  8 variables:

  \
  [`str`](https://rdrr.io/r/utils/str.html)`(``native_obj``$``labels``, max.level``=``2``)`

      ## List of 3
      ##  $ mutant_vs_wt          : chr "mutant vs wild-type"
      ##  $ mutant_vs_wt_lfc2     : chr "mutant vs wild-type, log2FoldChange > 2"
      ##  $ mutant_vs_wt_nooutlier: chr "mutant vs wild-type"

  \
  [`str`](https://rdrr.io/r/utils/str.html)`(``native_obj``$``dds_mapping``, max.level``=``2``)`

      ## List of 3
      ##  $ mutant_vs_wt          : chr "main"
      ##  $ mutant_vs_wt_lfc2     : chr "main"
      ##  $ mutant_vs_wt_nooutlier: chr "main_nooutlier"

- `dds`: identical to raw `dds_list`

- `rld`: identical to raw `rld_list`

- `enrich`: identical to raw `enrich_list`

- `genetonic`: 3 level nested list mirroring the `enrich_list` structure
  with the following primary differences:

  - The ‘ontology’ level contains objects for
    *[GeneTonic](https://bioconductor.org/packages/3.20/GeneTonic)*
    instead of FE objects from
    *[clusterProfiler](https://bioconductor.org/packages/3.20/clusterProfiler)*
    (`enrichResult`/`gseaResult`) or `data.frame` objects.

  - [`enrich_to_genetonic()`](https://nichd-bspc.github.io/carnation/reference/enrich_to_genetonic.md)
    converts FE objects from
    *[clusterProfiler](https://bioconductor.org/packages/3.20/clusterProfiler)*
    to objects for
    *[GeneTonic](https://bioconductor.org/packages/3.20/GeneTonic)*.

  - Conversion requires a matching DE result for each FE result.
    Carnation matches `enrich_list` names to `res_list` names or uses
    the ‘res’ key. The ‘res’ key is not saved in the `genetonic` list.

- `degpatterns`: identical to raw `degpatterns_list`

- `all_dds`: `DESeqDataSet` object containing the ‘full’ counts matrix.
  This is a single object not a list.

  - If `dds` contains only 1 object, that is copied to `all_dds`
  - If `dds` contains counts subsets, carnation attempts to combine them
    to generate a full matrix, by keeping common features (rows) and
    joining columns (effectively an inner-join operation).
  - If combining counts subsets is not successful, `all_dds` is `NULL`.

- `all_rld`: `DESeqTransform` object obtained by running
  `DESeq2::varianceStabilizingTransformation(all_dds, blind=TRUE)`.

  - If `all_dds` is `NULL`, `all_rld` is also `NULL`.

## sessionInfo

\
[`sessionInfo`](https://rdrr.io/r/utils/sessionInfo.html)`(``)`

    ## R version 4.4.3 (2025-02-28)
    ## Platform: x86_64-conda-linux-gnu
    ## Running under: Ubuntu 26.04.1 LTS
    ## 
    ## Matrix products: default
    ## BLAS/LAPACK: /home/runner/work/carnation/env/lib/libopenblasp-r0.3.34.so;  LAPACK version 3.12.0
    ## 
    ## locale:
    ##  [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8       
    ##  [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8   
    ##  [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C          
    ## [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C   
    ## 
    ## time zone: Etc/UTC
    ## tzcode source: system (glibc)
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] DESeq2_1.46.0               SummarizedExperiment_1.36.0
    ##  [3] Biobase_2.66.0              MatrixGenerics_1.18.0      
    ##  [5] matrixStats_1.5.0           GenomicRanges_1.58.0       
    ##  [7] GenomeInfoDb_1.42.0         IRanges_2.40.0             
    ##  [9] S4Vectors_0.44.0            BiocGenerics_0.52.0        
    ## [11] DOSE_4.0.0                 
    ## 
    ## loaded via a namespace (and not attached):
    ##   [1] fs_2.1.0                    bitops_1.1-0               
    ##   [3] enrichplot_1.26.1           webshot_0.5.5              
    ##   [5] httr_1.4.9                  RColorBrewer_1.1-3         
    ##   [7] doParallel_1.0.17           dynamicTreeCut_1.63-1      
    ##   [9] tippy_0.1.0                 tools_4.4.3                
    ##  [11] backports_1.5.1             R6_2.6.1                   
    ##  [13] DT_0.34.0                   lazyeval_0.2.3             
    ##  [15] mgcv_1.9-4                  GetoptLong_1.1.1           
    ##  [17] withr_3.0.3                 prettyunits_1.2.0          
    ##  [19] gridExtra_2.3.1             cli_3.6.6                  
    ##  [21] textshaping_1.1.0           logging_0.10-111           
    ##  [23] TSP_1.3.0                   labeling_0.4.3             
    ##  [25] sass_0.5.0                  topGO_2.58.0               
    ##  [27] bs4Dash_2.3.5               S7_1.0.1                   
    ##  [29] askpass_1.2.1               ggridges_0.5.7             
    ##  [31] goseq_1.58.0                pkgdown_2.2.1              
    ##  [33] Rsamtools_2.22.0            systemfonts_1.3.6          
    ##  [35] yulab.utils_0.2.7           gson_0.2.2                 
    ##  [37] txdbmaker_1.2.0             R.utils_2.13.0             
    ##  [39] limma_3.62.1                RSQLite_3.54.1             
    ##  [41] visNetwork_2.1.4            generics_0.1.4             
    ##  [43] gridGraphics_0.5-1          shape_1.4.6.1              
    ##  [45] BiocIO_1.16.0               dplyr_1.2.1                
    ##  [47] dendextend_1.19.1           GO.db_3.20.0               
    ##  [49] Matrix_1.7-6                abind_1.4-8                
    ##  [51] R.methodsS3_1.8.2           lifecycle_1.0.5            
    ##  [53] yaml_2.3.12                 edgeR_4.4.0                
    ##  [55] qvalue_2.38.0               SparseArray_1.6.0          
    ##  [57] BiocFileCache_2.14.0        grid_4.4.3                 
    ##  [59] blob_1.3.0                  promises_1.5.0             
    ##  [61] crayon_1.5.3                miniUI_0.1.2               
    ##  [63] ggtangle_0.1.6              lattice_0.23-1             
    ##  [65] billboarder_0.6.0           ComplexUpset_1.3.3         
    ##  [67] cowplot_1.2.0               GenomicFeatures_1.58.0     
    ##  [69] KEGGREST_1.46.0             pillar_1.11.1              
    ##  [71] knitr_1.52                  ComplexHeatmap_2.22.0      
    ##  [73] fgsea_1.32.2                rjson_0.2.23               
    ##  [75] codetools_0.2-20            fastmatch_1.1-8            
    ##  [77] glue_1.8.1                  ggfun_0.2.3                
    ##  [79] data.table_1.18.6.1         vctrs_0.7.3                
    ##  [81] png_0.1-9                   treeio_1.30.0              
    ##  [83] gtable_0.3.6                assertthat_0.2.1           
    ##  [85] cachem_1.1.0                xfun_0.61                  
    ##  [87] S4Arrays_1.6.0              mime_0.13                  
    ##  [89] ConsensusClusterPlus_1.70.0 seriation_1.5.8            
    ##  [91] shinythemes_1.2.0           iterators_1.0.14           
    ##  [93] statmod_1.5.2               nlme_3.1-170               
    ##  [95] ggtree_3.14.0               bit64_4.8.6                
    ##  [97] progress_1.2.3              filelock_1.0.3             
    ##  [99] rprojroot_2.1.1             bslib_0.12.0               
    ## [101] otel_0.2.0                  colorspace_2.1-3           
    ## [103] DBI_1.4.0                   mnormt_2.1.1               
    ## [105] tidyselect_1.2.1            bit_4.6.0                  
    ## [107] compiler_4.4.3              curl_8.3.0                 
    ## [109] httr2_1.3.0                 graph_1.84.0               
    ## [111] BiasedUrn_2.0.12            SparseM_1.84-2             
    ## [113] expm_1.0-0                  xml2_1.6.0                 
    ## [115] desc_1.4.3                  ggdendro_0.2.0             
    ## [117] GeneTonic_3.0.0             DelayedArray_0.32.0        
    ## [119] plotly_4.12.1               scrypt_0.1.6               
    ## [121] colourpicker_1.3.0          rtracklayer_1.66.0         
    ## [123] scales_1.4.0                psych_2.6.9                
    ## [125] mosdef_1.2.0                rappdirs_0.3.4             
    ## [127] stringr_1.6.0               digest_0.6.39              
    ## [129] shinyBS_0.65.0              rmarkdown_2.32             
    ## [131] ca_0.72                     XVector_0.46.0             
    ## [133] htmltools_0.5.9             pkgconfig_2.0.3            
    ## [135] learnr_0.11.6               dbplyr_2.6.0               
    ## [137] fastmap_1.2.0               rlang_1.3.0                
    ## [139] GlobalOptions_0.1.4         htmlwidgets_1.6.4          
    ## [141] UCSC.utils_1.2.0            shiny_1.14.0               
    ## [143] shinymanager_1.2.0          farver_2.1.2               
    ## [145] jquerylib_0.1.4             jsonlite_2.0.0             
    ## [147] BiocParallel_1.40.0         GOSemSim_2.32.0            
    ## [149] R.oo_1.27.1                 RCurl_1.98-1.19            
    ## [151] magrittr_2.0.5              GenomeInfoDbData_1.2.13    
    ## [153] ggplotify_0.1.4             patchwork_1.3.2            
    ## [155] Rcpp_1.1.2                  reticulate_1.47.0          
    ## [157] shinycssloaders_1.1.0       ape_5.8-1                  
    ## [159] viridis_0.6.5               stringi_1.8.9              
    ## [161] rintrojs_0.3.4              zlibbioc_1.52.0            
    ## [163] MASS_7.3-66                 plyr_1.8.9                 
    ## [165] DEGreport_1.42.0            parallel_4.4.3             
    ## [167] ggrepel_0.9.8               Biostrings_2.74.0          
    ## [169] splines_4.4.3               hms_1.1.4                  
    ## [171] geneLenDataBase_1.42.0      circlize_0.4.18            
    ## [173] locfit_1.5-9.12             igraph_2.3.4               
    ## [175] carnation_1.3.1             reshape2_1.4.5             
    ## [177] biomaRt_2.62.0              XML_3.99-0.25              
    ## [179] evaluate_1.0.5              BiocManager_1.30.27        
    ## [181] foreach_1.5.2               tweenr_2.0.3               
    ## [183] httpuv_1.6.17               backbone_2.1.5             
    ## [185] openssl_2.6.0               tidyr_1.3.2                
    ## [187] purrr_1.2.2                 polyclip_1.10-7            
    ## [189] heatmaply_1.6.0             reshape_0.8.10             
    ## [191] clue_0.3-68                 ggplot2_3.5.2              
    ## [193] ggforce_0.5.0               broom_1.0.13               
    ## [195] xtable_1.8-8                restfulr_0.0.16            
    ## [197] tidytree_0.5.0              later_1.4.8                
    ## [199] viridisLite_0.4.3           ragg_1.5.2                 
    ## [201] tibble_3.3.1                clusterProfiler_4.14.0     
    ## [203] aplot_0.3.2                 registry_0.5-1             
    ## [205] memoise_2.0.1               AnnotationDbi_1.68.0       
    ## [207] GenomicAlignments_1.42.0    cluster_2.1.8.3            
    ## [209] sortable_0.5.0              shinyWidgets_0.9.1         
    ## [211] shinyAce_0.4.4              BiocStyle_2.34.0
