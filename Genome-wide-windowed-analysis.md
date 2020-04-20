# Genome-wide windowed analysis
Here we will carry out a Genome-wide analysis on VCF data from (white pupa paper). The goal of the analysis is to identify regions of the genome introgressed from one species into another.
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

We will then construct loci for the analysis, in this case 100kb tiled windows.

```
# we can use the fasta index to determine the scaffold lengths
df <- readr::read_tsv("GCF_000789215.1_ASM78921v2_genomic.fna.fai", col_names = FALSE)

contigMD <- tibble::data_frame(ID = df[[1]], length = df[[2]])


# Parameters
## we set a windowSize of 100kb, a stepSize of 0 and resolve across two cores.
loci <- windowMaker(contigMD, windowSize = 100000, stepSize = 0,  nCores = 2)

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

For this analysis we want to carry out two tasks:

1. Calculate dXY, pi and Fst across each window for the whole genome 
2. Calculate f4 and fd across each window for the whole genome

This will require us to construct three cogs:

* argCog: contains general arguments for the analysis
* divCog: contains arguments specific to the diversity module
* admixCog: contains arguments specific to the admixture module

```
# general arguments for the analysis
## we will run the analysis with two cores where indels are removed and windows must contain 50% of genotypes (50kb for a 100kb window)
argCog <- makeCog(analysisType = "args", ploidy = 2, nCores = 2, minSites = 0.5, pairwiseDeletion = TRUE, removeIndels = TRUE)

### set up diverstity analysis
divCog <- makeCog(analysisType = "diversityFULL", stats = "all")

# We want to identify regions of the genome introgressed from "dorsalis" into "hybrid" with "tryoni" as the ingroup and "oleae: as the outgroup.
admixCog <- makeCog(analysisType = "admixture", threePop = list(),
                    fourPop = list(c("tryoni", "hybrid", "dorsalis", "oleae")))

```

We can then construct the geaR object and run the analysis.

```
gear100kb <- makeGear(loci, populations = pops, outgroup = "oleae", cogs = list(argCog, admixCog, divCog))

gear100kb <- analyzeGear(GDS, gear = gear100kb)
```