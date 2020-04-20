# Output fasta file for coding sequence within locus

Here we will carry out an analysis on VCF data from (white pupa paper). The goal of the analysis is to output the sequences for genes within an introgressed region for downstream analysis.

Obviously directory/file names will need to be changed for your analysis.

First we will need to convert the VCF data to GDS format. This is required to carry out the analysis but also has the added benefit of using much less disk space.

```
library(SeqArray)

vcfName <- "AllSitesDorsalis_filtered.vcf.gz"
gdsName <- "AllSitesDorsalis_filtered.gds"

seqVCF2GDS(vcf.fn = vcfName,
           parallel = 6, out.fn = gdsName,
           fmt.import = c("GT"), storage.option = "ZIP_RA")

```

We will then construct loci for the analysis, in this case cds across the introgressed region. The introgressed region is:

* NW_011876398.1:3800000-5850278
* NW_011876372.1:0-730000

```
# We will construct a Grange object containing the introgressed locus
gr <- GRanges(seqnames = c("NW_011876398.1", "NW_011876372.1"), IRanges(start = c(3000000, 250000), end = c(4000000, 1200000)))

# We can then read in the cds within this region from the gff
cds <- makeFeatures("dorstalisAnnotation3.gff", feature = "gene:cds", longestIsoform = TRUE, nCores = 2, includeRange = gr)

```
We then open the GDS and use the sample names to construct a dataframe containing our population metadata. 

```
# open a connection to the GDS
GDS <- seqOpen(gdsName, allow.duplicate = TRUE)

# use SeqArray to query the GDS for sample names
samples <- SeqArray::seqGetData(gdsfile = GDS, var.name = "sample.id")

# construct the population metadata with 8 samples belonging to 4 populations
pops <- tibble::data_frame(Sample = samples[c(1:6,9,10)], Population = c("dorsalis", "dorsalis", "tryoni", "tryoni", "hybrid", "hybrid", "oleae", "oleae"))

```

For this analysis we want to carry out one task:

1. Write the coding sequence for each gene out to file


This will require us to construct three cogs:

* argCog: contains general arguments for the analysis
* outLociCog: contains arguments for the fasta output module

```
# general arguments for the analysis
## we will run the analysis with two cores where indels are removed and loci must contain 50% of genotypes (50kb genotypes for a 100kb window)
argCog <- makeCog(analysisType = "args", ploidy = 2, nCores = 2, minSites = 0.5, pairwiseDeletion = TRUE, removeIndels = TRUE)

# We want to output separate alleles (haplotypes) for each sample and remove indels
outDir <- "~/Desktop/Breakpoint1kbWindows/"
outLociCog <-  makeCog(analysisType = "outputLoci", outputDirectory = outDir, alleles = "seperate", removeIndels = TRUE)

```

We can then construct the geaR object and run the analysis.

```
gear100kb <- makeGear(loci, populations = pops, outgroup = "oleae", cogs = list(argCog, outLociCog))

gear100kb <- analyzeGear(GDS, gear = gear100kb)
```