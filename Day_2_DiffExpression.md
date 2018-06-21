## Differential expression analysis

To detect differentially expressed transcripts, we run sophisticated statistical analysis methods integrated into the R Bioconductor suite, such as edgeR or DESeq2. These are both integrated into the Trinity analysis framework to simplify execution.

Try running edgeR using our counts matrix:

    %  $TRINITY_HOME/Analysis/DifferentialExpression/run_DE_analysis.pl \
          --matrix Trinity_trans.isoform.counts.matrix \
          --samples_file samples.txt \
          --method edgeR \
          --output edgeR_trans


Examine the contents of the edgeR_trans/ directory.

    % ls -ltr edgeR_trans/

.

    -rw-rw-r-- 1 training training   1001 Oct  3 20:21 Trinity_trans.counts.matrix.GSNO_vs_ph8.GSNO.vs.ph8.EdgeR.Rscript
    -rw-rw-r-- 1 training training 734806 Oct  3 20:21 Trinity_trans.counts.matrix.GSNO_vs_ph8.edgeR.DE_results
    -rw-rw-r-- 1 training training 159075 Oct  3 20:22 Trinity_trans.counts.matrix.GSNO_vs_ph8.edgeR.DE_results.MA_n_Volcano.pdf
    -rw-rw-r-- 1 training training   1005 Oct  3 20:22 Trinity_trans.counts.matrix.GSNO_vs_wt37.GSNO.vs.wt37.EdgeR.Rscript
    -rw-rw-r-- 1 training training 736062 Oct  3 20:22 Trinity_trans.counts.matrix.GSNO_vs_wt37.edgeR.DE_results
    -rw-rw-r-- 1 training training 162921 Oct  3 20:22 Trinity_trans.counts.matrix.GSNO_vs_wt37.edgeR.DE_results.MA_n_Volcano.pdf
    -rw-rw-r-- 1 training training   1001 Oct  3 20:22 Trinity_trans.counts.matrix.ph8_vs_wt37.ph8.vs.wt37.EdgeR.Rscript
    -rw-rw-r-- 1 training training 740971 Oct  3 20:22 Trinity_trans.counts.matrix.ph8_vs_wt37.edgeR.DE_results
    -rw-rw-r-- 1 training training 163615 Oct  3 20:22 Trinity_trans.counts.matrix.ph8_vs_wt37.edgeR.DE_results.MA_n_Volcano.pdf


The files '*.DE_results' contain the output from running EdgeR to identify differentially expressed transcripts in each of the pairwise sample comparisons.  Examine the format of one of the files, such as the results from comparing GSNO to wt37:

    % head edgeR_trans/Trinity_trans.isoform.counts.matrix.GSNO_vs_wt37.edgeR.DE_results | column -t 

.

```
sampleA                  sampleB  logFC  logCPM             PValue            FDR
TRINITY_DN5022_c0_g2_i1  GSNO     wt37   -9.5075819664643   10.8166435091994  9.87443824426996e-288  7.34756949756127e-284
TRINITY_DN5038_c0_g1_i1  GSNO     wt37   -8.21187460099066  12.5816482648014  1.00992647012296e-259  3.75743143209248e-256
TRINITY_DN1623_c0_g1_i1  GSNO     wt37   -7.07554320850182  10.7239318847808  1.17961622484837e-258  2.92584144303223e-255
TRINITY_DN611_c0_g1_i1   GSNO     wt37   -6.99643455559953  10.3874752873329  2.02830649279111e-248  3.77315715321467e-245
TRINITY_DN1196_c0_g1_i1  GSNO     wt37   -7.66602375769727  9.6232736659079   3.11490051581025e-237  4.63559494762881e-234
TRINITY_DN235_c0_g1_i1   GSNO     wt37   6.84406709707      9.31902523703732  7.27351259231494e-231  9.02036786656924e-228
TRINITY_DN6470_c0_g1_i1  GSNO     wt37   7.52351913595771   7.02674868530741  1.19932467860986e-224  1.27488213336228e-221
TRINITY_DN348_c0_g1_i1   GSNO     wt37   8.34586872692435   7.20846507981453  3.35967571014985e-216  3.12491836990313e-213
TRINITY_DN2419_c0_g1_i1  GSNO     wt37   -7.87354118991312  8.47472826500118  1.16101509236986e-215  9.59901478036016e-213
```

These data include the log fold change (logFC), log counts per million (logCPM), P- value from an exact test, and false discovery rate (FDR).

The EdgeR analysis above generated both MA and Volcano plots based on these data (eg. 'edgeR_trans/Trinity_trans.isoform.counts.matrix.GSNO_vs_wt37.edgeR.DE_results.MA_n_Volcano.pdf').  View these in your browser.

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/MA_volcano_plot.png" width=450 />


The red data points correspond to all those features that were identified as being significant with an FDR <= 0.05.

Trinity facilitates analysis of these data, including scripts for extracting transcripts that are above some statistical significance (FDR threshold) and fold-change in expression, and generating figures such as heatmaps and other useful plots, as described below.


## Extracting differentially expressed transcripts and generating heatmaps

Now let's perform the following operations from within the edgeR_trans/ directory.  Enter the edgeR_trans/ dir like so:

     % cd edgeR_trans/


Extract those differentially expressed (DE) transcripts that are at least 4-fold differentially expressed at a significance of <= 0.001 in any 
of the pairwise sample comparisons:

    % $TRINITY_HOME/Analysis/DifferentialExpression/analyze_diff_expr.pl \
          --matrix ../Trinity_trans.isoform.TMM.EXPR.matrix \
          --samples ../samples.txt \
          -P 1e-3 -C 2 

The above generates several output files with a prefix diffExpr.P1e-3_C2', indicating the parameters chosen for filtering, where P (FDR actually) is set to 0.001, and fold change (C) is set to 2^(2)  or 4-fold. (These are default parameters for the above script).

Included among these files are:
‘diffExpr.P1e-3_C2.matrix’ : the subset  of the FPKM matrix corresponding to the DE transcripts identified at this threshold. The number of DE 
transcripts identified at the specified thresholds can be obtained by examining the number of lines in this file.

    % wc -l diffExpr.P1e-3_C2.matrix

.

    2160 diffExpr.P1e-3_C2.matrix

Note, the number of lines in this file includes the top line with column names, so there are actually 2159 DE transcripts at this 4-fold and 1e-3 FDR threshold cutoff.

Also included among these files is a heatmap 'diffExpr.P1e-3_C2.matrix.log2.centered.genes_vs_samples_heatmap.pdf' as shown below, with transcripts clustered along the vertical axis and samples clustered along the horizontal axis.

View this heatmap from within your browser.

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/DE_edgeR_trans_heatmap.png" width=450 />


The expression values are plotted in log2 space and mean-centered (mean expression value for each feature is subtracted from each of its expression values in that row), and shows upregulated expression as yellow and downregulated expression as purple. The data used to generate this heatmap is in file 'diffExpr.P1e-3_C2.matrix.log2.centered.dat' (note the very similar name to the heatmap pdf file). 

Using PtR, we can revise the heatmap view, adjusting the scaling to further brighten those features that are most highly differentially expressed:

    % $TRINITY_HOME/Analysis/DifferentialExpression/PtR  \
         -m diffExpr.P1e-3_C2.matrix.log2.centered.dat \
         -s ../samples.txt \
         --gene_dist euclidean --sample_dist euclidean \
          --heatmap --heatmap_scale_limits "-4,4"

Examine which files were just generated via 'ls -ltr' and view the most recently generated heatmap pdf file: 'diffExpr.P1e-3_C2.matrix.log2.centered.dat.genes_vs_samples_heatmap.pdf' (view it)


<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/DE_edgeR_trans_heatmap_brightened.png" width=450 />


Later we'll explore how we can identify the transcripts that cluster according to different expression profiles across these samples, and what biological functions they represent.


## Repeat the DE analysis at the GENE level

Now let's repeat the same operations to compute differentially expressed genes.

Change your directory back to your workspace:

    % cd ~/workspace

and verify your location:

    % pwd

.

    /home/training/workspace


Now run the differential expression analysis at the gene level, using the 'gene' counts matrix as input.

    %  $TRINITY_HOME/Analysis/DifferentialExpression/run_DE_analysis.pl \
          --matrix Trinity_trans.gene.counts.matrix \
          --samples_file samples.txt \
          --method edgeR \
          --output edgeR_genes

Analyze the differential expression results for the genes similarly as you did earlier with the transcript-level data:

    %   cd edgeR_genes/

    %  $TRINITY_HOME/Analysis/DifferentialExpression/analyze_diff_expr.pl \
          --matrix ../Trinity_trans.gene.TMM.EXPR.matrix \
          --samples ../samples.txt \
          -P 1e-3 -C 2 

Feel free to examine the various files generated here and visualize the various pdf files as before (hint: go to your apache view and click on the new pdf files).  Later, we'll be importing these data into our TrinotateWeb visualization tool for more interactive exploration.

At this point, you've completed all your identification of statistically significant differentially expressed transcripts and genes.  In the next section, we'll study these data by exploring the potential biological functions of these transcripts.
## Extract transcript clusters by expression profile by cutting the dendrogram

Let's revisit the edgeR_trans/ directory and further explore the patterns of differentially expressed transcripts.

    % cd ~/workspace/edgeR_trans

And take another look at the heatmap of clustered transcript expression profiles from within your browser (view file: "diffExpr.P1e-3_C2.matrix.log2.centered.dat.genes_vs_samples_heatmap.pdf")

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/DE_edgeR_trans_heatmap_brightened.png" width=450 />
 
The transcript expression profile clustering on the left side of the heatmap defines several large clusters of transcripts that have similar expression patterns across the different samples.

Extract clusters of transcripts with similar expression profiles by cutting the transcript cluster dendrogram at a given percent of its height (ex. 60%), like so:

    # Cut the tree into clusters:
    % $TRINITY_HOME/Analysis/DifferentialExpression/define_clusters_by_cutting_tree.pl \
           --Ptree 60 -R diffExpr.P1e-3_C2.matrix.RData

This creates a directory containing the individual transcript clusters, including a pdf file that summarizes expression values for each cluster according to individual charts.  From within your browser, visit the new subdirectory "diffExpr.P1e-3_C2.matrix.RData.clusters_fixed_P_60" and view the file "my_cluster_plots.pdf".

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/expression_clusters.part1.png" width=450 />

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/expression_clusters.part2.png" width=225 />

