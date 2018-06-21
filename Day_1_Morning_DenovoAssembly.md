# NGS read quality assessment, Transcriptome assembly, and reads mapping

The following details the steps involved in:

*   Read quality assessment, quality trimming, and in silico normalization
*   Generating a Trinity de novo RNA-Seq assembly
*   Evaluating the quality of the Trinity assembly
*   Quantifying transcript expression levels


## Data Overview

For this course we will be using the data from this paper : [“Defining the transcriptomic landscape of Candida glabrata by RNA-Seq”.  Linde et al. Nucleic Acids Res. 2015](http://www.ncbi.nlm.nih.gov/pubmed/?term=25586221)

The data exist on this directory:

    % ls ~/shared_ro/rnaseq_data/

    GSNO_rep1_1.fastq  ph8_rep1_1.fastq  wt37_rep1_1.fastq
    GSNO_rep1_2.fastq  ph8_rep1_2.fastq  wt37_rep1_2.fastq
    GSNO_rep2_1.fastq  ph8_rep2_1.fastq  wt37_rep2_1.fastq
    GSNO_rep2_2.fastq  ph8_rep2_2.fastq  wt37_rep2_2.fastq
    GSNO_rep3_1.fastq  ph8_rep3_1.fastq  wt37_rep3_1.fastq
    GSNO_rep3_2.fastq  ph8_rep3_2.fastq  wt37_rep3_2.fast

These are paired-end rna-seq data corresponding to 3 conditions for growing Candida glabrata:  Wildtype (wt), alkaline conditions (ph8) and nitrosative challenge (GSNO).  2M reads were sampled from the original data sets (containing >20M PE reads each).  Each of the three samples has three biological replicates. 

## Setting up your workspace

Before we begin any data processing, create a 'workspace' directory in your home area, and change to that directory like so:

    % mkdir workspace
    % cd workspace

Next, create shortcuts (symbolic links) to these fastq files for the sake of convenience:

    % ln -s ~/shared_ro/rnaseq_data/*fastq .

You can verify that the shortcuts were made by listing the files in long-mode:

    % ls -l 

.

    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep1_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep1_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep2_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep2_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep3_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 GSNO_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/GSNO_rep3_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep1_1.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep1_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep2_1.fastq 
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep2_2.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep3_1.fastq
    lrwxrwxrwx 1 training training 53 Oct  3 16:13 ph8_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/ph8_rep3_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep1_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep1_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep1_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep1_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep2_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep2_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep2_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep2_2.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep3_1.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep3_1.fastq
    lrwxrwxrwx 1 training training 54 Oct  3 16:13 wt37_rep3_2.fastq -> /home/training/shared_ro/rnaseq_data/wt37_rep3_2.fastq

For most of the workshop, we will be using these fastq files.


## Environment Setup

For convenience, we'll use a pre-set TRINITY_HOME environmental variable that points to the directory where Trinity is installed: 

    % echo $TRINITY_HOME

.

    /usr/local/src/trinityrnaseq-Trinity-v2.6.6


## Read Quality Assessment

Running FASTQC on the raw reads

    %  /usr/local/bin/fastqc  wt37_rep1_1.fastq

You can see the files generated as output like so, which lists the files according to their time stamps, and newest files will show up at the bottom of the list:

    % ls -ltr

.

    ...
    -rw-r--r-- 1 brian brian 405767 May 31 20:25 wt37_rep1_1_fastqc.zip
    -rw-r--r-- 1 brian brian 343555 May 31 20:25 wt37_rep1_1_fastqc.html

This generates an html file containing views into the quality of the reads.  From your apache browser link, visit your workspace/ directory and view the above html file that was generated.

You should see a report like so:  

<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/fastqc_report.png" width=600 />


## Quality trimming

In the event that quality trimming is required, we recommend using the Trimmomatic software. According to MacManes (2014), light trimming of reads at or below Phred=5 scores can improve upon the final transcriptome assembly.  For example purposes, simply to demonstrate the effects of trimming on this high quality data set, we'll restrict it to the high value of 36, which should remove those initial bases with quality values < 36 and we should see the results of this in a subsequent run of fastqc on the trimmed reads.

Just to get some experience in running Trimmomatic, try executing it on our sample data as follows:

      % java -jar $TRINITY_HOME/trinity-plugins/Trimmomatic/trimmomatic.jar \
          PE -phred33 wt37_rep1_1.fastq wt37_rep1_2.fastq  \
          wt37_1.P.qtrim wt37_1.U.qtrim \
          wt37_2.P.qtrim  wt37_2.U.qtrim \
          SLIDINGWINDOW:4:5 LEADING:36 TRAILING:36 MINLEN:25

.

    TrimmomaticPE: Started with arguments: -phred33 wt37_rep1_1.fastq wt37_rep1_2.fastq wt37_1.P.qtrim wt37_1.U.qtrim wt37_2.P.qtrim wt37_2.U.qtrim SLIDINGWINDOW:4:5 LEADING:36 TRAILING:36 MINLEN:25
    Multiple cores found: Using 16 threads
    Input Read Pairs: 2000000 Both Surviving: 1879345 (93.97%) Forward Only Surviving: 94153 (4.71%) Reverse Only Surviving:     18098 (0.90%) Dropped: 8404 (0.42%)
    TrimmomaticPE: Completed successfully


Running FASTQC on the quality-trimmed reads
Normally, after quality trimming, you would confirm the improved read quality statistics by running FASTQC on the quality-trimmed reads.  For example:

    % /usr/local/bin/fastqc wt37_1.P.qtrim


<img src="https://raw.githubusercontent.com/wiki/trinityrnaseq/BernWorkshop2016/images/fastqc_report_postTrimming.png" width=600 />


Note, in the context of running Trinity, it is not necessary that you manually run quality trimming on all of your reads.  Instead, there are options available in Trinity to include automated trimmomatic trimming as shown above (Trinity parameter --trimmomatic).



Resources to examine: 
*	FASTQC website: http://www.bioinformatics.babraham.ac.uk/projects/fastqc/  and manual
*	Trimmomatic website: http://www.usadellab.org/cms/?page=trimmomatic and manual.
*	MacManes (2014) “On the optimal trimming of high-throughput mRNA sequence data.	http://www.ncbi.nlm.nih.gov/pubmed/?term=24567737


##  In silico read normalization

Large rna-seq data sets will have a large excess of reads corresponding to moderately and highly expressed transcripts, and these are far more than what are needed for their assembly.  By removing the excess reads, we can lower memory consumption and speed up the assembly process. In silico normalization is an effective way of identifying and removing those excess reads. (link to diginorm).  We have a process integrated into Trinity to perform in silico normalization.  Try running it like so, just for example purposes.  

    % $TRINITY_HOME/util/insilico_read_normalization.pl \
       --seqType fq --JM 1G --max_cov 50 --left wt37_1.P.qtrim --right wt37_2.P.qtrim \
       --pairs_together --output insil_norm_ex

.

    1189570 / 1879312 = 63.30% reads selected during normalization.
    
    
    Normalization complete. See outputs: 
	/home/training/workspace/insil_norm_ex/wt37_1.P.qtrim.normalized_K25_C50_pctSD200.fq
	/home/training/workspace/insil_norm_ex/wt37_2.P.qtrim.normalized_K25_C50_pctSD200.fq

Even with this small 2M set of paired reads, ~40% of the reads were removed as 'excess'.  Note, this process only impacts the moderately and highly expressed transcripts. Any reads corresponding to lowly expressed transcripts should continue to exist in the normalized read sets.

Also note that normalization, like quality trimming, is - for the sake of convenience - integrated into Trinity itself, and normalization is on by default.  To turn it off, you would use '--no_normalize_reads' with Trinity (but best to leave it on in most circumstances).

# Running Trinity

When running Trinity on a set of RNA-Seq data involving multiple samples and replicates per sample, we aim to build a single assembly containing all reads.  Because Trinity requires a lot of RAM and can take hours to days to run on large data sets, we're only going to run Trinity here on a small set of data as a way of getting the 'Trinity experience'.  For downstream analysis (further below), you'll use a Trinity assembly provided to you that is based on having assembled all the reads and took 2 hours to complete.  Your assembly will take ~10 minutes or so.


Try assembling a small subset of 100k reads from the in silico normalized and quality-trimmed reads like so.

First, take the top 100k reads from each of the paired-ends of one of the samples. Note, since in fastq file format there are 4 lines / sequence record, we'll want to take the top 400k lines of each file to obtain the top 100k reads.

    % head -n400000 insil_norm_ex/left.norm.fq > left.100k.fastq

    % head -n400000 insil_norm_ex/right.norm.fq > right.100k.fastq

Now run Trinity to assemble those reads:

    % $TRINITY_HOME/Trinity --left left.100k.fastq --right right.100k.fastq \
       --CPU 2 --max_memory 1G --seqType fq --output test_trinity_outdir

Running Trinity on this data set may take ~10 minutes.  You'll see it progress through the various stages, starting with Jellyfish to generate the k-mer catalog, then followed by Inchworm to assemble 'draft' contigs, Chrysalis to cluster the contigs and build de Bruijn graphs, and finally Butterfly for tracing paths through the graphs and reconstructing the final isoform sequences. 

Running a typical Trinity job requires ~1 hour and ~1G RAM per ~1 million PE reads. You'd normally run it on a high-memory machine and let it churn for hours or days.

The assembled transcripts will be found at 'trinity_out_dir/Trinity.fasta'.

Just to look at the top few lines of the assembled transcript fasta file, you can run:

    % head test_trinity_outdir/Trinity.fasta 

and you can see the Fasta-formatted Trinity output:

    >TRINITY_DN889_c0_g1_i1 len=259 path=[473:0-258] [-1, 473, -2]
    GAACAATGTCTACACTGTCTTCAACTTGGATGACAAGGAACTTTCATTGGCTCAAGCTAA
    CTACAATTCATCTCTGAAACCAGATATTGAAGAAATCAAGGATACTGTCCCTAGCGCTGT
    GCTGGCTCCACAATACTACAACACATTCTCAGCTGACCCAACTGCCACTGCAGTCACTGG
    TAACATCTTTGCACCAGAGGCCACTATGTCCATGGCTGCTCCAGCTAATGCTTCTAGAAA
    CTCTTCATTAAACTCTCCT
    >TRINITY_DN810_c0_g1_i1 len=226 path=[407:0-225] [-1, 407, -2]
    GATGATATCAACAATGAGACTTGTGAACCAGGTGAAGAAAACTCTTTCTTTGTATGCGAC
    CTAGGTGAAATTGAAAGATTGTACGCTAACTGGTGGAAAGAACTACCAAGAGTTCAGCCA
    TTTTACGCTGTCAAGTGTAACCCAGATTTGAAGATAATAAGAAAATTGGCTGACCTCGGA

>Note, the sequences you see will likely be different, as the order of sequences in the output is not deterministic.

The FASTA sequence header for each of the transcripts contains the identifier for the transcript (eg. 'TRINITY_DN889_c0_g1_i1'), the length of the transcript, and then some information about how the path was reconstructed by the software by traversing nodes within the graph. 
 

It is often the case that multiple isoforms will be reconstructed for the same 'gene'.  Here, the 'gene' identifier corresponds to the prefix of the transcript identifier, such as 'TRINITY_DN506_c0_g1', and the different isoforms for that 'gene' will contain different isoform numbers in the suffix of the identifier (eg. TRINITY_DN506_c0_g1_i1 and TRINITY_DN506_c0_g1_i2 would be two different isoform sequences reconstructed for the single gene TRINITY_DN506_c0_g1).  It is useful to perform certain downstream analyses, such as differential expression, at both the 'gene' and at the 'isoform' level.


##  Switch to using a more complete assembly (provided)

Now that you've gotten the 'Trinity assembly experience', let's switch to using a more complete assembly that was generated using 18M total PE reads (2M per replicate * 3 samples * 3 replicates per sample).  

First, to avoid confusion, delete your 'test_trinity_outdir/' directory, recursively.

    % rm -rf test_trinity_outdir/

Then, copy over the following Trinity assembly to your workspace:

    % cp ~/shared_ro/Trinity.fasta .

We'll use this Trinity.fasta file for all further studies below.




## Using Bandage

The Bandage software provides a graphical interface for navigating the structures of assemblies and can be useful for exploring complex transcript isoform structures.

Try downloading Bandage from <https://rrwick.github.io/Bandage/>, and loading and viewing your Trinity.fasta file.




