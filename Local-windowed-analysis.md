# Local windowed analysis
Here we will carry out a local analysis on VCF data from (white pupa paper). The goal of the analysis is to identify the breakpoints of a introgressed locus.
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

We will then construct loci for the analysis, in this case 1kb tiled windows.
The loci of interest are:

* NW_011876398.1:3000000-4000000 
* NW_011876372.1:250000-1200000

```
# we will construct a Grange around the putative breakpoints on two scaffolds.
gr < - GRanges(seqnames = c("NW_011876398.1", "NW_011876372.1"), IRanges(start = c(3000000, 250000), end = c(4000000, 1200000)))


# Parameters
## we set a windowSize of 1kb, a stepSize of 0 and resolve across two cores.
loci <- windowMaker(gr, windowSize = 1000, stepSize = 0,  nCores = 2)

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

For this analysis we want to carry out three tasks:

1. Calculate dXY, pi and Fst across each window for the two loci
2. Calculate f4 and fd across each window for the two loci
3. Output each loci to fasta file to pass to RAxML downstream

This will require us to construct four cogs:

* argCog: contains general arguments for the analysis
* divCog: contains arguments specific to the diversity module
* admixCog: contains arguments specific to the admixture module
* outLociCog: contains arguments specific to fasta output module

```
# general arguments for the analysis
## we will run the analysis with two cores where indels are removed and windows must contain 50% of genotypes (50kb for a 100kb window)
argCog <- makeCog(analysisType = "args", ploidy = 2, nCores = 2, minSites = 0.5, pairwiseDeletion = TRUE, removeIndels = TRUE)

### set up diverstity analysis
divCog <- makeCog(analysisType = "diversityFULL", stats = "all")

# We want to identify regions of the genome introgressed from "dorsalis" into "hybrid" with "tryoni" as the ingroup and "oleae: as the outgroup.
admixCog <- makeCog(analysisType = "admixture", threePop = list(),
                    fourPop = list(c("tryoni", "hybrid", "dorsalis", "oleae")))

# We want to output separate alleles (haplotypes) for each sample and remove indels
outDir <- "~/Desktop/Breakpoint1kbWindows/"
outLociCog <-  makeCog(analysisType = "outputLoci", outputDirectory = outDir, alleles = "seperate", removeIndels = TRUE)

```

We can then construct the geaR object and run the analysis.

```
gear1kb <- makeGear(loci, populations = pops, outgroup = "oleae", cogs = list(argCog, admixCog, divCog, outLociCog))

gear1kb <- analyzeGear(GDS, gear = gear1kb)
```