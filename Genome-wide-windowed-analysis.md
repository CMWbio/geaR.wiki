# Genome-wide windowed analysis
Here we will carry out a Genome-wide analysis on VCF data from (white pupa paper). Obviously directory/file names will need to be changed for your analysis.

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
df <- readr::read_tsv("GCF_000789215.1_ASM78921v2_genomic.fna.fai", col_names = FALSE)

contigMD <- tibble::data_frame(ID = df[[1]], length = df[[2]])


# Parameters
## we set a windowSize of 100kb, a stepSize of 0 and resolve across two cores.
loci <- windowMaker(contigMD, windowSize = 1000000, stepSize = 0,  nCores = 2)

```
